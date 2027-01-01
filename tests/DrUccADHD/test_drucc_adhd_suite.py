"""Regression & forensic integrity tests for Suite DrUccADHD (DrUccADHD001..DrUccADHD1000, v158.0.0, DRIFT-154)."""

import ast
import json
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_drucc_adhd.verify_drucc_adhd_all_1000_r3 import verify_drucc_adhd_suite

REPO = Path(__file__).resolve().parents[2]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v158_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "159.0.0", f"Expected 158.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.143.0", f"Expected 2.142.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.143.0", f"Expected grader 2.142.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 159 suites, got {len(enter_conjectures.__suites__)}")

    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 11893, f"Expected 11893 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 11893, f"Expected 11893 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 155, f"Expected 155 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-154" for d in dr_list), "DRIFT-154 missing from drift audit")


def test_drucc_adhd_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))

    da_s = [s for s in sg["studies"] if s["suite"] == "DrUccADHD"]
    da_f = [f for f in fg["findings"] if f["suite"] == "DrUccADHD"]
    _check(len(da_s) == 1000, f"Expected 1000 DrUccADHD studies, got {len(da_s)}")
    _check(len(da_f) == 1000, f"Expected 1000 DrUccADHD findings, got {len(da_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in da_s), "Non-S1_GOLD rigor tier in DrUccADHD")
    tiers = Counter(f["finding_tier"] for f in da_f)
    exp = {"A+": 754, "A": 128, "B": 7, "D": 111}
    _check(dict(tiers) == exp, f"Unexpected DrUccADHD tiers: {dict(tiers)} != {exp}")

    by_id = {f["study_id"]: f["finding_tier"] for f in da_f}
    for cap in ("DrUccADHD100", "DrUccADHD200", "DrUccADHD991", "DrUccADHD997", "DrUccADHD999"):
        _check(by_id[cap] == "A", f"Expected governance/capstone {cap} decoupled to Tier A, got {by_id[cap]}")
    for fw in ("DrUccADHD300", "DrUccADHD500", "DrUccADHD1000"):
        _check(by_id[fw] == "D", f"Expected honest Tier D firewall {fw}, got {by_id[fw]}")


def test_drucc_adhd_hardening_zero_asserts_zero_tmp_devshm() -> None:
    for pf in sorted((REPO / "src/suite_drucc_adhd").glob("*.py")):
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(asserts) == 0, f"Bare assert found in {pf}")
        _check("/tmp/" not in src and "/dev/shm/" not in src, f"Temp path leak in {pf}")
        _check("/working_dir/c_bdf6fc9353a13c2f" not in src, f"Hardcoded container path leak in {pf}")

    for tf in (
        REPO / "notebooks/DrUccADHD_ALL_1000_R3_Colab.ipynb",
        REPO / "docs/DrUccADHD_ALL_1000_R3_Detailed_Summary.md",
    ):
        txt = tf.read_text(encoding="utf-8")
        _check("/tmp/" not in txt and "/dev/shm/" not in txt, f"Temp path leak in {tf}")


def test_drucc_adhd_verifier_and_quad_merkle_seals() -> None:
    res = verify_drucc_adhd_suite(REPO)
    _check(res.get("status") == "PASS", f"DrUccADHD verifier failed: {res}")
    _check(res.get("studies_verified") == 1000, f"Expected 1000 studies verified, got {res}")
    _check(res.get("subclaims_verified") == 6000, f"Expected 6000 subclaims verified, got {res}")
    _check(res.get("sealed_files") == 1016, f"Expected 1016 sealed files, got {res}")

    aliases = [
        "DrUccADHD_ALL_1000_R3_SHA256_MANIFEST.json",
        "ENTER_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "SHA256_MANIFEST.json",
    ]
    roots = []
    for aname in aliases:
        mpath = REPO / "results/DrUccADHD" / aname
        _check(mpath.is_file(), f"Missing manifest alias {aname}")
        m = json.loads(mpath.read_text(encoding="utf-8"))
        _check(m.get("file_count") == 1016, f"Expected 1016 file_count in {aname}, got {m.get('file_count')}")
        r = m.get("merkle_root_sha256")
        _check(isinstance(r, str) and len(r) == 64, f"Invalid merkle_root_sha256 in {aname}")
        roots.append(r)
    _check(len(set(roots)) == 1, f"Mismatched quad-alias Merkle roots: {roots}")


def test_drucc_adhd_kg_kis_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("all_passed") is True and kis.get("passed_rules") == 30, f"KIS validation failed: {kis}")

    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v159.0.0", f"Expected v158.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")

    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 159.0.0",
        "total_studies: 11893",
        "total_suites: 159",
        "s1_gold_studies: 11719",
        "tier_a_plus_findings: 7515",
        "## Suite `DrUccADHD`",
        "DRIFT-154",
        "30/30",
    ):
        _check(anchor in readme, f"Missing anchor {anchor!r} in README.md")
