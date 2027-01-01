"""Regression & forensic integrity tests for Suite rChiMed (rChiMed_ALL_500_R2, v149.0.0, DRIFT-142)."""

import ast
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "rChiMed"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v148_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "159.0.0", f"Expected 148.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.143.0", f"Expected 2.132.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.143.0", f"Expected grader 2.132.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 159 suites, got {len(enter_conjectures.__suites__)}")
    _check("rChiMed" in enter_conjectures.__suites__, "rChiMed missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 11893, f"Expected 11893 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 11893, f"Expected 11893 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 155, f"Expected 155 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-142" for d in dr_list), "DRIFT-142 missing from drift audit")


def test_rchimed_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))
    rc_s = [s for s in sg["studies"] if s["suite"] == "rChiMed"]
    rc_f = [f for f in fg["findings"] if f["suite"] == "rChiMed"]

    _check(len(rc_s) == 500, f"Expected 500 rChiMed studies, got {len(rc_s)}")
    _check(len(rc_f) == 500, f"Expected 500 rChiMed findings, got {len(rc_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in rc_s), "All 500 rChiMed studies must be S1_GOLD")

    tiers = Counter(f["finding_tier"] for f in rc_f)
    _check(tiers == {"A+": 404, "A": 42, "D": 54}, f"Unexpected rChiMed tiers: {dict(tiers)}")

    by_id = {f["study_id"]: f["finding_tier"] for f in rc_f}
    for sid in (
        "rChiMed099", "rChiMed100", "rChiMed149", "rChiMed199", "rChiMed249",
        "rChiMed298", "rChiMed299", "rChiMed349", "rChiMed398", "rChiMed399",
        "rChiMed491", "rChiMed492", "rChiMed495", "rChiMed496", "rChiMed497",
        "rChiMed498", "rChiMed499",
    ):
        _check(by_id[sid] == "A", f"Decoupled capstone {sid} expected Tier A, got {by_id[sid]}")


def test_rchimed_forensic_hardening_and_rfc8259() -> None:
    src_dir = REPO / "src" / "suite_rchimed"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 python files in src/suite_rchimed, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt, f"/tmp/ leak found in {pf}")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pf}: {n_assert}")

    nb_txt = (REPO / "notebooks" / "rChiMed_ALL_500_R2_Unified_Pipeline.ipynb").read_text(encoding="utf-8")
    _check("/tmp/" not in nb_txt, "/tmp/ leak found in rChiMed notebook")

    study_files = sorted((RES / "studies").glob("rChiMed*.json"))
    _check(len(study_files) == 500, f"Expected 500 per-study JSONs, got {len(study_files)}")
    for sf in (study_files[0], study_files[249], study_files[-1]):
        raw = sf.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {sf}")
        json.loads(raw)


def test_rchimed_claims_sqlite_and_merkle_manifest() -> None:
    claims_path = RES / "rChiMed_enter_connections_claims.jsonl"
    lines = [ln for ln in claims_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 lines, got {len(lines)}")
    first = json.loads(lines[0])
    _check(first.get("schema") == "ENTER-KIS-CLAIM/2.0", f"Unexpected claim schema: {first.get('schema')}")

    kg_path = RES / "rChiMed_ALL_500_R2_kg.sqlite"
    conn = sqlite3.connect(str(kg_path))
    try:
        n_st = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
        n_ed = conn.execute("SELECT COUNT(*) FROM edges").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM geo_cohorts").fetchone()[0]
        n_col = conn.execute("SELECT COUNT(*) FROM coloc_loci").fetchone()[0]
    finally:
        conn.close()
    _check(n_st == 500, f"Expected 500 studies in SQLite KG, got {n_st}")
    _check(n_ed == 1753, f"Expected 1753 edges in SQLite KG, got {n_ed}")
    _check(n_geo == 7, f"Expected 7 GEO cohorts in SQLite KG, got {n_geo}")
    _check(n_col == 9, f"Expected 9 coloc loci in SQLite KG, got {n_col}")

    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "rChiMed_SHA256_MANIFEST.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES / mn).read_text(encoding="utf-8"))
        _check(m["file_count"] == 555, f"Expected 555 sealed files in {mn}, got {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
    _check(len(roots) == 1, f"Quad-alias manifests diverged: {roots}")


def test_v148_enter_connections_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("all_passed") is True, f"KIS validation failed: {kis}")
    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v159.0.0", f"Expected v149.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 159.0.0",
        "total_studies: 11893",
        "total_suites: 159",
        "s1_gold_studies: 11719",
        "tier_a_plus_findings: 7515",
        "## Suite `rChiMed`",
        "DRIFT-142",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")
