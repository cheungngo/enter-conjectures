"""Regression & forensic integrity tests for Suite jGeroSci (jGeroSci_ALL_500_R4, v150.0.0, DRIFT-144)."""

import ast
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_jgerosci.verify_jgerosci_r4 import verify_jgerosci_suite

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "jGeroSci"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v150_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "159.0.0", f"Expected 150.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.143.0", f"Expected 2.134.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.143.0", f"Expected grader 2.134.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 159 suites, got {len(enter_conjectures.__suites__)}")
    _check("jGeroSci" in enter_conjectures.__suites__, "jGeroSci missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 11893, f"Expected 11893 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 11893, f"Expected 11893 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 155, f"Expected 155 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-144" for d in dr_list), "DRIFT-144 missing from drift audit")


def test_jgerosci_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))
    jg_s = [s for s in sg["studies"] if s["suite"] == "jGeroSci"]
    jg_f = [f for f in fg["findings"] if f["suite"] == "jGeroSci"]

    _check(len(jg_s) == 500, f"Expected 500 jGeroSci studies, got {len(jg_s)}")
    _check(len(jg_f) == 500, f"Expected 500 jGeroSci findings, got {len(jg_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in jg_s), "All 500 jGeroSci studies must be S1_GOLD")

    tiers = Counter(f["finding_tier"] for f in jg_f)
    _check(tiers == {"A+": 199, "A": 199, "B": 1, "D": 101}, f"Unexpected jGeroSci tiers: {dict(tiers)}")

    by_id = {f["study_id"]: f["finding_tier"] for f in jg_f}
    for sid in (
        "jGeroSci099", "jGeroSci199", "jGeroSci250", "jGeroSci300", "jGeroSci350",
        "jGeroSci396", "jGeroSci398", "jGeroSci399", "jGeroSci491", "jGeroSci495",
        "jGeroSci498",
    ):
        _check(by_id[sid] == "A", f"Decoupled capstone {sid} expected Tier A, got {by_id[sid]}")
    _check(by_id["jGeroSci023"] == "B", f"jGeroSci023 (DTHHRDY_ATTENUATED) expected Tier B, got {by_id['jGeroSci023']}")


def test_jgerosci_forensic_hardening_and_rfc8259() -> None:
    src_dir = REPO / "src" / "suite_jgerosci"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 2, f"Expected 2 python files in src/suite_jgerosci, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt, f"/tmp/ leak found in {pf}")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pf}: {n_assert}")

    nb_txt = (REPO / "notebooks" / "jGeroSci_ALL_500_R4_001_500.ipynb").read_text(encoding="utf-8")
    _check("/tmp/" not in nb_txt, "/tmp/ leak found in jGeroSci notebook")

    res = verify_jgerosci_suite(REPO)
    _check(res["status"] == "PASS" and res["studies_verified"] == 500, f"Verifier failed: {res}")


def test_jgerosci_claims_sqlite_and_merkle_manifest() -> None:
    claims_path = RES / "jGeroSci_enter_connections_claims.jsonl"
    lines = [ln for ln in claims_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 lines, got {len(lines)}")
    first = json.loads(lines[0])
    _check(first.get("schema") == "ENTER-KIS-CLAIM/2.0", f"Unexpected claim schema: {first.get('schema')}")

    kg_path = RES / "jGeroSci_ALL_500_R4_KG.sqlite"
    conn = sqlite3.connect(str(kg_path))
    try:
        n_st = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
        n_sub = conn.execute("SELECT COUNT(*) FROM subclaims_2000").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM geo_cohorts_30").fetchone()[0]
        n_gn = conn.execute("SELECT COUNT(*) FROM gene_gpl_dl30_atlas").fetchone()[0]
        n_cp = conn.execute("SELECT COUNT(*) FROM compound_bioassay_pareto").fetchone()[0]
    finally:
        conn.close()
    _check(n_st == 500, f"Expected 500 studies in SQLite KG, got {n_st}")
    _check(n_sub == 2000, f"Expected 2000 subclaims in SQLite KG, got {n_sub}")
    _check(n_geo == 30, f"Expected 30 GEO cohorts in SQLite KG, got {n_geo}")
    _check(n_gn == 245, f"Expected 245 genes in SQLite KG, got {n_gn}")
    _check(n_cp == 69, f"Expected 69 compounds in SQLite KG, got {n_cp}")

    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "jGeroSci_SHA256_MANIFEST.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES / mn).read_text(encoding="utf-8"))
        _check(m["file_count"] == 510, f"Expected 510 sealed files in {mn}, got {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
    _check(len(roots) == 1, f"Quad-alias manifests diverged: {roots}")


def test_v150_enter_connections_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("all_passed") is True, f"KIS validation failed: {kis}")
    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v159.0.0", f"Expected v150.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 159.0.0",
        "total_studies: 11893",
        "total_suites: 159",
        "s1_gold_studies: 11719",
        "tier_a_plus_findings: 7515",
        "## Suite `jGeroSci`",
        "DRIFT-144",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")
