"""Regression & forensic integrity tests for Suite SymMap 501-1000 R3 (symmap501..symmap1000, v157.0.0, DRIFT-153)."""

import ast
import json
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_symmap_501_1000.verify_symmap_501_1000_r3 import verify_symmap_501_1000_suite

REPO = Path(__file__).resolve().parents[2]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v157_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "158.0.0", f"Expected 157.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.142.0", f"Expected 2.141.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.142.0", f"Expected grader 2.141.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 159 suites, got {len(enter_conjectures.__suites__)}")

    sg = json.loads((REPO / "results/grader/study_grades_11743.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_11743_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 11743, f"Expected 11743 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 11743, f"Expected 11743 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 154, f"Expected 154 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-153" for d in dr_list), "DRIFT-153 missing from drift audit")


def test_symmap_millennium_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_11743_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_11743.json").read_text(encoding="utf-8"))

    sm_s = [s for s in sg["studies"] if s["suite"] == "SymMap"]
    sm_f = [f for f in fg["findings"] if f["suite"] == "SymMap"]
    _check(len(sm_s) == 1000, f"Expected 1000 cumulative SymMap studies, got {len(sm_s)}")
    _check(len(sm_f) == 1000, f"Expected 1000 cumulative SymMap findings, got {len(sm_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in sm_s), "Non-S1_GOLD rigor tier in SymMap")
    tiers = Counter(f["finding_tier"] for f in sm_f)
    exp = {"A+": 822, "A": 48, "D": 130}
    _check(dict(tiers) == exp, f"Unexpected cumulative SymMap tiers: {dict(tiers)} != {exp}")

    by_id = {f["study_id"]: f["finding_tier"] for f in sm_f}
    for cap in ("symmap600", "symmap700", "symmap800", "symmap900", "symmap1000"):
        _check(by_id[cap] == "A", f"Expected capstone {cap} decoupled to Tier A, got {by_id[cap]}")
    _check(by_id["symmap999"] == "D", f"Expected honest Tier D control symmap999, got {by_id['symmap999']}")


def test_symmap_501_1000_hardening_zero_asserts_zero_tmp_devshm() -> None:
    for pf in sorted((REPO / "src/suite_symmap_501_1000").glob("*.py")):
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(asserts) == 0, f"Bare assert found in {pf}")
        _check("/tmp/" not in src and "/dev/shm/" not in src, f"Temp path leak in {pf}")

    for tf in (
        REPO / "notebooks/SymMap_501_1000_R3_Analysis.ipynb",
        REPO / "docs/SymMap_501_1000_R3_Summary_Report.md",
    ):
        txt = tf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt and "/dev/shm/" not in txt, f"Temp path leak in {tf}")


def test_symmap_501_1000_verifier_and_quad_merkle_seals() -> None:
    res = verify_symmap_501_1000_suite(REPO)
    _check(res.get("status") == "PASS", f"SymMap 501-1000 verifier failed: {res}")
    _check(res.get("studies_verified") == 500, f"Expected 500 studies verified, got {res}")
    _check(res.get("sealed_files") == 516, f"Expected 516 sealed files, got {res}")

    aliases = [
        "SymMap_501_1000_R3_SHA256_MANIFEST.json",
        "ENTER_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "SHA256_MANIFEST.json",
    ]
    roots = []
    for aname in aliases:
        mpath = REPO / "results/SymMap_501_1000" / aname
        _check(mpath.is_file(), f"Missing manifest alias {aname}")
        m = json.loads(mpath.read_text(encoding="utf-8"))
        _check(m.get("file_count") == 516, f"Expected 516 file_count in {aname}, got {m.get('file_count')}")
        r = m.get("merkle_root_sha256")
        _check(isinstance(r, str) and len(r) == 64, f"Invalid merkle_root_sha256 in {aname}")
        roots.append(r)
    _check(len(set(roots)) == 1, f"Mismatched quad-alias Merkle roots: {roots}")


def test_symmap_501_1000_kg_kis_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("all_passed") is True and kis.get("passed_rules") == 30, f"KIS validation failed: {kis}")

    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v158.0.0", f"Expected v157.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")

    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 158.0.0",
        "total_studies: 11743",
        "total_suites: 159",
        "s1_gold_studies: 11569",
        "tier_a_plus_findings: 7371",
        "## Suite `SymMap` 501–1000",
        "DRIFT-153",
        "30/30",
    ):
        _check(anchor in readme, f"Missing anchor {anchor!r} in README.md")
