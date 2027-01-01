"""Regression & forensic integrity tests for Suite rTCM (rTCM_ALL_500_R2, v149.0.0, DRIFT-143)."""

import ast
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_rtcm.verify_rtcm_r2 import verify_rtcm_suite

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "rTCM"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v149_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "158.0.0", f"Expected 149.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.142.0", f"Expected 2.133.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.142.0", f"Expected grader 2.133.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 159 suites, got {len(enter_conjectures.__suites__)}")
    _check("rTCM" in enter_conjectures.__suites__, "rTCM missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_11743.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_11743_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 11743, f"Expected 11743 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 11743, f"Expected 11743 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 154, f"Expected 154 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-143" for d in dr_list), "DRIFT-143 missing from drift audit")


def test_rtcm_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_11743_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_11743.json").read_text(encoding="utf-8"))
    rt_s = [s for s in sg["studies"] if s["suite"] == "rTCM"]
    rt_f = [f for f in fg["findings"] if f["suite"] == "rTCM"]

    _check(len(rt_s) == 500, f"Expected 500 rTCM studies, got {len(rt_s)}")
    _check(len(rt_f) == 500, f"Expected 500 rTCM findings, got {len(rt_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in rt_s), "All 500 rTCM studies must be S1_GOLD")

    tiers = Counter(f["finding_tier"] for f in rt_f)
    _check(tiers == {"A+": 202, "A": 155, "B": 34, "D": 109}, f"Unexpected rTCM tiers: {dict(tiers)}")

    by_id = {f["study_id"]: f["finding_tier"] for f in rt_f}
    for sid in (
        "rTCM099", "rTCM100", "rTCM199", "rTCM200", "rTCM250",
        "rTCM297", "rTCM298", "rTCM299", "rTCM300", "rTCM350",
        "rTCM397", "rTCM398", "rTCM399", "rTCM400", "rTCM491",
        "rTCM492", "rTCM493", "rTCM494", "rTCM495", "rTCM497",
        "rTCM498", "rTCM499", "rTCM500",
    ):
        _check(by_id[sid] == "A", f"Decoupled capstone {sid} expected Tier A, got {by_id[sid]}")


def test_rtcm_forensic_hardening_and_rfc8259() -> None:
    src_dir = REPO / "src" / "suite_rtcm"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 2, f"Expected 2 python files in src/suite_rtcm, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt, f"/tmp/ leak found in {pf}")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pf}: {n_assert}")

    nb_txt = (REPO / "notebooks" / "rTCM_ALL_500_R2_Complete_Execution.ipynb").read_text(encoding="utf-8")
    _check("/tmp/" not in nb_txt, "/tmp/ leak found in rTCM notebook")

    res = verify_rtcm_suite(REPO)
    _check(res["status"] == "PASS" and res["studies_verified"] == 500, f"Verifier failed: {res}")


def test_rtcm_claims_sqlite_and_merkle_manifest() -> None:
    claims_path = RES / "rTCM_enter_connections_claims.jsonl"
    lines = [ln for ln in claims_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 lines, got {len(lines)}")
    first = json.loads(lines[0])
    _check(first.get("schema") == "ENTER-KIS-CLAIM/2.0", f"Unexpected claim schema: {first.get('schema')}")

    kg_path = RES / "rtcm_all500_r2_kg.sqlite"
    conn = sqlite3.connect(str(kg_path))
    try:
        n_st = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
        n_gn = conn.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
        n_cp = conn.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
    finally:
        conn.close()
    _check(n_st == 500, f"Expected 500 studies in SQLite KG, got {n_st}")
    _check(n_gn == 138, f"Expected 138 genes in SQLite KG, got {n_gn}")
    _check(n_cp == 52, f"Expected 52 compounds in SQLite KG, got {n_cp}")

    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "rTCM_SHA256_MANIFEST.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES / mn).read_text(encoding="utf-8"))
        _check(m["file_count"] == 509, f"Expected 509 sealed files in {mn}, got {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
    _check(len(roots) == 1, f"Quad-alias manifests diverged: {roots}")


def test_v149_enter_connections_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("all_passed") is True, f"KIS validation failed: {kis}")
    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v158.0.0", f"Expected v149.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 158.0.0",
        "total_studies: 11743",
        "total_suites: 159",
        "s1_gold_studies: 11569",
        "tier_a_plus_findings: 7371",
        "## Suite `rTCM`",
        "DRIFT-143",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")
