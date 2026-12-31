"""Regression & forensic integrity tests for Suite SymMap (SymMap_ALL_500_R2, v157.0.0, DRIFT-147)."""

import ast
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_symmap.verify_symmap_r2 import verify_symmap_suite

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "SymMap"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v153_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "157.0.0", f"Expected 157.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.141.0", f"Expected 2.141.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.141.0", f"Expected grader 2.141.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    _check("SymMap" in enter_conjectures.__suites__, "SymMap missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_10743.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_10743_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 10743, f"Expected 10743 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 10743, f"Expected 10743 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 153, f"Expected 153 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-147" for d in dr_list), "DRIFT-147 missing from drift audit")


def test_symmap_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_10743_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_10743.json").read_text(encoding="utf-8"))
    sm_s = [s for s in sg["studies"] if s["suite"] == "SymMap"]
    sm_f = [f for f in fg["findings"] if f["suite"] == "SymMap"]

    _check(len(sm_s) == 1000, f"Expected 500 SymMap studies, got {len(sm_s)}")
    _check(len(sm_f) == 1000, f"Expected 500 SymMap findings, got {len(sm_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in sm_s), "All 500 SymMap studies must be S1_GOLD")

    tiers = Counter(f["finding_tier"] for f in sm_f)
    _check(tiers == {"A+": 822, "A": 48, "D": 130}, f"Unexpected SymMap tiers: {dict(tiers)}")

    by_id = {f["study_id"]: f["finding_tier"] for f in sm_f}
    for sid in (
        "symmap100", "symmap200", "symmap300", "symmap400",
        "symmap491", "symmap492", "symmap493", "symmap494",
        "symmap496", "symmap497", "symmap500",
    ):
        _check(by_id[sid] == "A", f"Decoupled capstone {sid} expected Tier A, got {by_id[sid]}")


def test_symmap_forensic_hardening_and_rfc8259() -> None:
    src_dir = REPO / "src" / "suite_symmap"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 2, f"Expected 2 python files in src/suite_symmap, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt and "/dev/shm/" not in txt, f"Scratch path leak found in {pf}")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pf}: {n_assert}")

    nb_txt = (REPO / "notebooks" / "SymMap_ALL_500_R2_Reproducible_Notebook.ipynb").read_text(encoding="utf-8")
    _check("/tmp/" not in nb_txt and "/dev/shm/" not in nb_txt, "Scratch path leak found in SymMap notebook")

    sum_txt = (RES / "symmap_all500_r2_summary.json").read_text(encoding="utf-8")
    _check("/dev/shm/" not in sum_txt, "/dev/shm/ leak found in SymMap summary JSON")

    res = verify_symmap_suite(REPO)
    _check(res["status"] == "PASS" and res["studies_verified"] == 500, f"Verifier failed: {res}")


def test_symmap_claims_sqlite_and_merkle_manifest() -> None:
    claims_path = RES / "SymMap_enter_connections_claims.jsonl"
    lines = [ln for ln in claims_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 lines, got {len(lines)}")
    first = json.loads(lines[0])
    _check(first.get("schema") == "ENTER-KIS-CLAIM/2.0", f"Unexpected claim schema: {first.get('schema')}")

    kg_path = RES / "symmap_all500_r2_unified_500_kg.sqlite"
    conn = sqlite3.connect(str(kg_path))
    try:
        n_st = conn.execute("SELECT COUNT(*) FROM studies_master_500_r2").fetchone()[0]
        n_sub = conn.execute("SELECT COUNT(*) FROM subclaims_1500_r2").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM human_geo_6cohorts").fetchone()[0]
        n_mol = conn.execute("SELECT COUNT(*) FROM enter_mol_10gate_pareto87").fetchone()[0]
    finally:
        conn.close()
    _check(n_st == 500, f"Expected 500 studies in SQLite KG, got {n_st}")
    _check(n_sub == 1500, f"Expected 1500 subclaims in SQLite KG, got {n_sub}")
    _check(n_geo == 6, f"Expected 6 GEO cohorts in SQLite KG, got {n_geo}")
    _check(n_mol == 87, f"Expected 87 Pareto compounds in SQLite KG, got {n_mol}")

    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "SymMap_SHA256_MANIFEST.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES / mn).read_text(encoding="utf-8"))
        _check(m["file_count"] == 512, f"Expected 512 sealed files in {mn}, got {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
    _check(len(roots) == 1, f"Quad-alias manifests diverged: {roots}")


def test_v153_enter_connections_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("all_passed") is True, f"KIS validation failed: {kis}")
    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v157.0.0", f"Expected v157.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 157.0.0",
        "total_studies: 10743",
        "total_suites: 158",
        "s1_gold_studies: 10569",
        "tier_a_plus_findings: 6617",
        "## Suite `SymMap`",
        "DRIFT-147",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")
