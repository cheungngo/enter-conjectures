"""Regression & forensic integrity tests for Suite jnpjAging (jnpjAging_ALL_R3_001_500, v149.0.0, DRIFT-141)."""

import ast
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "jnpjAging"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v147_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "156.0.0", f"Expected 147.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.140.0", f"Expected 2.131.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.140.0", f"Expected grader 2.131.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    _check("jnpjAging" in enter_conjectures.__suites__, "jnpjAging missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_10243.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_10243_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 10243, f"Expected 10243 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 10243, f"Expected 10243 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 152, f"Expected 152 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-141" for d in dr_list), "DRIFT-141 missing from drift audit")


def test_jnpjaging_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_10243_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_10243.json").read_text(encoding="utf-8"))
    ja_s = [s for s in sg["studies"] if s["suite"] == "jnpjAging"]
    ja_f = [f for f in fg["findings"] if f["suite"] == "jnpjAging"]

    _check(len(ja_s) == 500, f"Expected 500 jnpjAging studies, got {len(ja_s)}")
    _check(len(ja_f) == 500, f"Expected 500 jnpjAging findings, got {len(ja_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in ja_s), "All 500 jnpjAging studies must be S1_GOLD")

    tiers = Counter(f["finding_tier"] for f in ja_f)
    _check(tiers == {"A+": 305, "A": 105, "B": 17, "D": 73}, f"Unexpected jnpjAging tiers: {dict(tiers)}")

    by_id = {f["study_id"]: f["finding_tier"] for f in ja_f}
    for sid in (
        "jnpjAging100", "jnpjAging150", "jnpjAging250", "jnpjAging299", "jnpjAging300",
        "jnpjAging350", "jnpjAging396", "jnpjAging399", "jnpjAging400", "jnpjAging450",
        "jnpjAging488", "jnpjAging495", "jnpjAging497", "jnpjAging500",
    ):
        _check(by_id[sid] == "A", f"Decoupled capstone {sid} expected Tier A, got {by_id[sid]}")


def test_jnpjaging_forensic_hardening_and_rfc8259() -> None:
    src_dir = REPO / "src" / "suite_jnpjaging"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 python files in src/suite_jnpjaging, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt, f"/tmp/ leak found in {pf}")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pf}: {n_assert}")

    nb_txt = (REPO / "notebooks" / "jnpjAging_ALL_R3_001_500.ipynb").read_text(encoding="utf-8")
    _check("/tmp/" not in nb_txt, "/tmp/ leak found in jnpjAging notebook")

    study_files = sorted((RES / "studies").glob("jnpjAging*.json"))
    _check(len(study_files) == 500, f"Expected 500 per-study JSONs, got {len(study_files)}")
    for sf in (study_files[0], study_files[249], study_files[-1]):
        raw = sf.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {sf}")
        json.loads(raw)


def test_jnpjaging_claims_sqlite_and_merkle_manifest() -> None:
    claims_path = RES / "jnpjAging_enter_connections_claims.jsonl"
    lines = [ln for ln in claims_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 lines, got {len(lines)}")
    first = json.loads(lines[0])
    _check(first.get("schema") == "ENTER-KIS-CLAIM/2.0", f"Unexpected claim schema: {first.get('schema')}")

    kg_path = RES / "jnpjAging_ALL_R3_500_kg.sqlite"
    conn = sqlite3.connect(str(kg_path))
    try:
        n_st = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
        n_sc = conn.execute("SELECT COUNT(*) FROM subclaims_1500").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM geo27_cohorts").fetchone()[0]
        n_loc = conn.execute("SELECT COUNT(*) FROM longevity_30_loci").fetchone()[0]
    finally:
        conn.close()
    _check(n_st == 500, f"Expected 500 studies in SQLite KG, got {n_st}")
    _check(n_sc == 1500, f"Expected 1500 subclaims in SQLite KG, got {n_sc}")
    _check(n_geo == 27, f"Expected 27 GEO cohorts in SQLite KG, got {n_geo}")
    _check(n_loc == 30, f"Expected 30 longevity loci in SQLite KG, got {n_loc}")

    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "jnpjAging_SHA256_MANIFEST.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES / mn).read_text(encoding="utf-8"))
        _check(m["file_count"] == 512, f"Expected 512 sealed files in {mn}, got {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
    _check(len(roots) == 1, f"Quad-alias manifests diverged: {roots}")


def test_v147_enter_connections_kis_pass() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("all_passed") is True, f"KIS validation failed: {kis}")
    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v156.0.0", f"Expected v149.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")
