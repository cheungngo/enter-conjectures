"""Regression & forensic integrity tests for Suite pttChiMed (pttChiMed_ALL_500_R2, v152.0.0, DRIFT-146)."""

import ast
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_pttchimed.verify_pttchimed_r2 import verify_pttchimed_suite

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "pttChiMed"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v152_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "155.0.0", f"Expected 152.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.139.0", f"Expected 2.136.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.139.0", f"Expected grader 2.136.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    _check("pttChiMed" in enter_conjectures.__suites__, "pttChiMed missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_10213.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_10213_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 10213, f"Expected 10213 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 10213, f"Expected 10213 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 151, f"Expected 151 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-146" for d in dr_list), "DRIFT-146 missing from drift audit")


def test_pttchimed_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_10213_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_10213.json").read_text(encoding="utf-8"))
    pt_s = [s for s in sg["studies"] if s["suite"] == "pttChiMed"]
    pt_f = [f for f in fg["findings"] if f["suite"] == "pttChiMed"]

    _check(len(pt_s) == 500, f"Expected 500 pttChiMed studies, got {len(pt_s)}")
    _check(len(pt_f) == 500, f"Expected 500 pttChiMed findings, got {len(pt_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in pt_s), "All 500 pttChiMed studies must be S1_GOLD")

    tiers = Counter(f["finding_tier"] for f in pt_f)
    _check(tiers == {"A+": 198, "A": 191, "B": 27, "D": 84}, f"Unexpected pttChiMed tiers: {dict(tiers)}")

    by_id = {f["study_id"]: f["finding_tier"] for f in pt_f}
    for sid in (
        "pttChiMed095", "pttChiMed096", "pttChiMed097", "pttChiMed099", "pttChiMed100",
        "pttChiMed149", "pttChiMed150", "pttChiMed192", "pttChiMed199", "pttChiMed200",
        "pttChiMed349", "pttChiMed350", "pttChiMed399", "pttChiMed400", "pttChiMed449",
        "pttChiMed450", "pttChiMed500",
    ):
        _check(by_id[sid] == "A", f"Decoupled capstone {sid} expected Tier A, got {by_id[sid]}")
    _check(by_id["pttChiMed408"] == "B", f"pttChiMed408 (COMPOSITION_CONFOUNDED) expected Tier B, got {by_id['pttChiMed408']}")


def test_pttchimed_forensic_hardening_and_rfc8259() -> None:
    src_dir = REPO / "src" / "suite_pttchimed"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 2, f"Expected 2 python files in src/suite_pttchimed, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt, f"/tmp/ leak found in {pf}")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pf}: {n_assert}")

    nb_txt = (REPO / "notebooks" / "pttChiMed_ALL_500_R2_Unified_001_500.ipynb").read_text(encoding="utf-8")
    _check("/tmp/" not in nb_txt, "/tmp/ leak found in pttChiMed notebook")

    res = verify_pttchimed_suite(REPO)
    _check(res["status"] == "PASS" and res["studies_verified"] == 500, f"Verifier failed: {res}")


def test_pttchimed_claims_sqlite_and_merkle_manifest() -> None:
    claims_path = RES / "pttChiMed_enter_connections_claims.jsonl"
    lines = [ln for ln in claims_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 lines, got {len(lines)}")
    first = json.loads(lines[0])
    _check(first.get("schema") == "ENTER-KIS-CLAIM/2.0", f"Unexpected claim schema: {first.get('schema')}")

    kg_path = RES / "pttChiMed_ALL_500_R2_kg.sqlite"
    conn = sqlite3.connect(str(kg_path))
    try:
        n_st = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
        n_sub = conn.execute("SELECT COUNT(*) FROM subclaims").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM geo_cohorts").fetchone()[0]
        n_cmp = conn.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
        n_str = conn.execute("SELECT COUNT(*) FROM structures").fetchone()[0]
    finally:
        conn.close()
    _check(n_st == 500, f"Expected 500 studies in SQLite KG, got {n_st}")
    _check(n_sub == 2000, f"Expected 2000 subclaims in SQLite KG, got {n_sub}")
    _check(n_geo == 49, f"Expected 49 GEO cohorts in SQLite KG, got {n_geo}")
    _check(n_cmp == 90, f"Expected 90 compounds in SQLite KG, got {n_cmp}")
    _check(n_str == 45, f"Expected 45 structures in SQLite KG, got {n_str}")

    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "pttChiMed_SHA256_MANIFEST.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES / mn).read_text(encoding="utf-8"))
        _check(m["file_count"] == 515, f"Expected 515 sealed files in {mn}, got {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
    _check(len(roots) == 1, f"Quad-alias manifests diverged: {roots}")


def test_v152_enter_connections_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("all_passed") is True, f"KIS validation failed: {kis}")
    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v155.0.0", f"Expected v152.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 155.0.0",
        "total_studies: 10213",
        "total_suites: 158",
        "s1_gold_studies: 10039",
        "tier_a_plus_findings: 6176",
        "## Suite `pttChiMed`",
        "DRIFT-146",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")
