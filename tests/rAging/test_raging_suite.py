"""Regression & forensic integrity tests for Suite rAging (rAging_ALL_R4_001_500, v151.0.0, DRIFT-145)."""

import ast
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_raging.verify_raging_r4 import verify_raging_suite

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "rAging"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v151_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "159.0.0", f"Expected 151.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.143.0", f"Expected 2.135.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.143.0", f"Expected grader 2.135.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 159 suites, got {len(enter_conjectures.__suites__)}")
    _check("rAging" in enter_conjectures.__suites__, "rAging missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 11893, f"Expected 11893 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 11893, f"Expected 11893 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 155, f"Expected 155 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-145" for d in dr_list), "DRIFT-145 missing from drift audit")


def test_raging_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))
    ra_s = [s for s in sg["studies"] if s["suite"] == "rAging"]
    ra_f = [f for f in fg["findings"] if f["suite"] == "rAging"]

    _check(len(ra_s) == 500, f"Expected 500 rAging studies, got {len(ra_s)}")
    _check(len(ra_f) == 500, f"Expected 500 rAging findings, got {len(ra_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in ra_s), "All 500 rAging studies must be S1_GOLD")

    tiers = Counter(f["finding_tier"] for f in ra_f)
    _check(tiers == {"A+": 140, "A": 174, "B": 139, "D": 47}, f"Unexpected rAging tiers: {dict(tiers)}")

    by_id = {f["study_id"]: f["finding_tier"] for f in ra_f}
    for sid in (
        "rAging099", "rAging100", "rAging150", "rAging195", "rAging197",
        "rAging250", "rAging295", "rAging296", "rAging300", "rAging396",
        "rAging495", "rAging496", "rAging499", "rAging500",
    ):
        _check(by_id[sid] == "A", f"Decoupled capstone {sid} expected Tier A, got {by_id[sid]}")


def test_raging_forensic_hardening_and_rfc8259() -> None:
    src_dir = REPO / "src" / "suite_raging"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 2, f"Expected 2 python files in src/suite_raging, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt, f"/tmp/ leak found in {pf}")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pf}: {n_assert}")

    nb_txt = (REPO / "notebooks" / "rAging_ALL_R4_001_500_EnterGenomics_EnterMol.ipynb").read_text(encoding="utf-8")
    _check("/tmp/" not in nb_txt, "/tmp/ leak found in rAging notebook")

    res = verify_raging_suite(REPO)
    _check(res["status"] == "PASS" and res["studies_verified"] == 500, f"Verifier failed: {res}")


def test_raging_claims_sqlite_and_merkle_manifest() -> None:
    claims_path = RES / "rAging_enter_connections_claims.jsonl"
    lines = [ln for ln in claims_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 lines, got {len(lines)}")
    first = json.loads(lines[0])
    _check(first.get("schema") == "ENTER-KIS-CLAIM/2.0", f"Unexpected claim schema: {first.get('schema')}")

    kg_path = RES / "rAging_ALL_R4_001_500_KnowledgeGraph.sqlite"
    conn = sqlite3.connect(str(kg_path))
    try:
        n_st = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
        n_sub = conn.execute("SELECT COUNT(*) FROM subclaims_2000").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM geo_cohorts_25").fetchone()[0]
        n_ch = conn.execute("SELECT COUNT(*) FROM chembl_expanded_targets").fetchone()[0]
        n_pdb = conn.execute("SELECT COUNT(*) FROM pdb_25_crystal_structures").fetchone()[0]
    finally:
        conn.close()
    _check(n_st == 500, f"Expected 500 studies in SQLite KG, got {n_st}")
    _check(n_sub == 2000, f"Expected 2000 subclaims in SQLite KG, got {n_sub}")
    _check(n_geo == 25, f"Expected 25 GEO cohorts in SQLite KG, got {n_geo}")
    _check(n_ch == 47, f"Expected 47 ChEMBL targets in SQLite KG, got {n_ch}")
    _check(n_pdb == 25, f"Expected 25 PDB crystal structures in SQLite KG, got {n_pdb}")

    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "rAging_SHA256_MANIFEST.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES / mn).read_text(encoding="utf-8"))
        _check(m["file_count"] == 505, f"Expected 505 sealed files in {mn}, got {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
    _check(len(roots) == 1, f"Quad-alias manifests diverged: {roots}")


def test_v151_enter_connections_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("all_passed") is True, f"KIS validation failed: {kis}")
    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v159.0.0", f"Expected v151.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 159.0.0",
        "total_studies: 11893",
        "total_suites: 159",
        "s1_gold_studies: 11719",
        "tier_a_plus_findings: 7515",
        "## Suite `rAging`",
        "DRIFT-145",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")
