"""Regression & forensic integrity tests for Suites EMOL12, EMOL13, EMOL14 (v156.0.0, DRIFT-148..150)."""

import ast
import json
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_emol12.verify_emol12_r1 import verify_emol12_suite
from suite_emol13.verify_emol13_r1 import verify_emol13_suite
from suite_emol14.verify_emol14_r1 import verify_emol14_suite

REPO = Path(__file__).resolve().parents[2]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v154_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "156.0.0", f"Expected 156.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.140.0", f"Expected 2.140.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.140.0", f"Expected grader 2.140.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    for suite in ("EMOL12", "EMOL13", "EMOL14"):
        _check(suite in enter_conjectures.__suites__, f"{suite} missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_10243.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_10243_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 10243, f"Expected 10243 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 10243, f"Expected 10243 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 152, f"Expected 152 drift issues, got {len(dr_list)}")
    for did in ("DRIFT-148", "DRIFT-149", "DRIFT-150"):
        _check(any(d.get("issue_id") == did for d in dr_list), f"{did} missing from drift audit")


def test_emol12_emol14_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_10243_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_10243.json").read_text(encoding="utf-8"))

    expected = {
        "EMOL12": {"A+": 17, "A": 6, "D": 4},
        "EMOL13": {"A+": 18, "A": 5, "D": 4},
        "EMOL14": {"A+": 19, "A": 4, "D": 4},
    }
    for suite, exp_tiers in expected.items():
        s_rows = [s for s in sg["studies"] if s["suite"] == suite]
        f_rows = [f for f in fg["findings"] if f["suite"] == suite]
        _check(len(s_rows) == 27, f"Expected 27 {suite} studies, got {len(s_rows)}")
        _check(len(f_rows) == 27, f"Expected 27 {suite} findings, got {len(f_rows)}")
        _check(all(s["rigor_tier"] == "S1_GOLD" for s in s_rows), f"Non-S1_GOLD rigor tier in {suite}")
        tiers = Counter(f["finding_tier"] for f in f_rows)
        _check(dict(tiers) == exp_tiers, f"Unexpected {suite} tiers: {dict(tiers)} != {exp_tiers}")


def test_emol12_emol14_hardening_zero_asserts_zero_tmp_devshm() -> None:
    py_files = [
        REPO / "src/suite_emol12/verify_emol12_r1.py",
        REPO / "src/suite_emol13/verify_emol13_r1.py",
        REPO / "src/suite_emol14/verify_emol14_r1.py",
    ]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(asserts) == 0, f"Bare assert found in {pf}")
        _check("/tmp/" not in src and "/dev/shm/" not in src, f"Temp path leak in {pf}")

    text_files = [
        REPO / "notebooks/EMOL12_Master_Pipeline_R1.ipynb",
        REPO / "notebooks/EMOL13_Master_Pipeline_R1.ipynb",
        REPO / "notebooks/EMOL14_Master_Pipeline_R1.ipynb",
        REPO / "docs/EMOL13_Detailed_Summary_Report_R1.md",
        REPO / "docs/EMOL14_Detailed_Summary_Report_R1.md",
    ]
    for tf in text_files:
        txt = tf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt and "/dev/shm/" not in txt, f"Temp path leak in {tf}")


def test_emol12_emol14_verifiers_and_quad_merkle_seals() -> None:
    checks = [
        ("EMOL12", verify_emol12_suite, 35),
        ("EMOL13", verify_emol13_suite, 30),
        ("EMOL14", verify_emol14_suite, 30),
    ]
    for suite, fn, exp_files in checks:
        res = fn(REPO)
        _check(res.get("status") == "PASS", f"{suite} verifier failed: {res}")
        _check(res.get("sealed_files") == exp_files, f"Expected {exp_files} sealed files for {suite}, got {res}")

        aliases = [
            f"{suite}_SHA256_MANIFEST.json",
            "ENTER_SHA256_MANIFEST.json",
            "MANIFEST_SHA256.json",
            "SHA256_MANIFEST.json",
        ]
        roots = []
        for aname in aliases:
            mpath = REPO / "results" / suite / aname
            _check(mpath.is_file(), f"Missing manifest alias {aname} in {suite}")
            m = json.loads(mpath.read_text(encoding="utf-8"))
            _check(m.get("file_count") == exp_files, f"Expected {exp_files} file_count in {aname}, got {m.get('file_count')}")
            r = m.get("merkle_root_sha256")
            _check(isinstance(r, str) and len(r) == 64, f"Invalid merkle_root_sha256 in {aname}")
            roots.append(r)
        _check(len(set(roots)) == 1, f"Mismatched quad-alias Merkle roots in {suite}: {roots}")


def test_emol12_emol14_kg_kis_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("all_passed") is True and kis.get("passed_rules") == 30, f"KIS validation failed: {kis}")

    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v156.0.0", f"Expected v156.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")

    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 156.0.0",
        "total_studies: 10243",
        "total_suites: 158",
        "s1_gold_studies: 10069",
        "tier_a_plus_findings: 6198",
        "DRIFT-148",
        "DRIFT-150",
        "EMOL12",
        "EMOL13",
        "EMOL14",
        "30/30",
    ):
        _check(anchor in readme, f"Missing anchor {anchor!r} in README.md")
