"""Regression & forensic integrity tests for Suite ENeuro 71-250 R3 (ENeuro71..ENeuro250, v159.0.0, DRIFT-155)."""

import ast
import json
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from suite_eneuro_71_250.verify_eneuro_71_250_r3 import verify_eneuro_71_250_suite

REPO = Path(__file__).resolve().parents[2]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v159_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "159.0.0", f"Expected 159.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.143.0", f"Expected 2.143.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.143.0", f"Expected grader 2.143.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 159 suites, got {len(enter_conjectures.__suites__)}")

    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 11893, f"Expected 11893 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 11893, f"Expected 11893 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 155, f"Expected 155 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-155" for d in dr_list), "DRIFT-155 missing from drift audit")


def test_eneuro_quarter_millennium_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_11893.json").read_text(encoding="utf-8"))

    en_s = [s for s in sg["studies"] if s["suite"] == "ENeuro"]
    en_f = [f for f in fg["findings"] if f["suite"] == "ENeuro"]
    _check(len(en_s) == 250, f"Expected 250 cumulative ENeuro studies, got {len(en_s)}")
    _check(len(en_f) == 250, f"Expected 250 cumulative ENeuro findings, got {len(en_f)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in en_s), "Non-S1_GOLD rigor tier in ENeuro")
    tiers = Counter(f["finding_tier"] for f in en_f)
    exp = {"A+": 215, "A": 21, "B": 6, "D": 8}
    _check(dict(tiers) == exp, f"Unexpected cumulative ENeuro tiers: {dict(tiers)} != {exp}")

    by_id = {f["study_id"]: f["finding_tier"] for f in en_f}
    for cap in ("ENeuro100", "ENeuro130", "ENeuro160", "ENeuro180", "ENeuro190", "ENeuro200", "ENeuro219", "ENeuro220", "ENeuro249", "ENeuro250"):
        _check(by_id[cap] == "A", f"Expected capstone {cap} decoupled to Tier A, got {by_id[cap]}")
    _check(by_id["ENeuro91"] == "B", f"Expected ENeuro91 Tier B, got {by_id['ENeuro91']}")
    for fw in ("ENeuro92", "ENeuro106", "ENeuro133"):
        _check(by_id[fw] == "D", f"Expected honest Tier D {fw}, got {by_id[fw]}")


def test_eneuro_71_250_hardening_zero_asserts_zero_leaks() -> None:
    for pf in sorted((REPO / "src/suite_eneuro_71_250").glob("*.py")):
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(asserts) == 0, f"Bare assert found in {pf}")
        _check("/tmp/" not in src and "/dev/shm/" not in src, f"Temp path leak in {pf}")
        _check("c_ad3665db83e96d1a" not in src, f"Container path leak in {pf}")

    nb_txt = (REPO / "notebooks/ENeuro_ALL_71_250_R3_All_Studies.ipynb").read_text(encoding="utf-8")
    _check("c_ad3665db83e96d1a" not in nb_txt, "Container path leak in ENeuro R3 notebook")


def test_eneuro_71_250_verifier_and_quad_merkle_seals() -> None:
    res = verify_eneuro_71_250_suite(REPO)
    _check(res.get("status") == "PASS", f"ENeuro 71-250 verifier failed: {res}")
    _check(res.get("studies_verified") == 180, f"Expected 180 studies verified, got {res}")
    _check(res.get("claims_verified") == 720, f"Expected 720 claims verified, got {res}")
    _check(res.get("sealed_files") == 202, f"Expected 202 sealed files, got {res}")

    aliases = [
        "ENeuro_ALL_71_250_R3_SHA256_MANIFEST.json",
        "ENTER_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "SHA256_MANIFEST.json",
    ]
    roots = []
    for aname in aliases:
        mpath = REPO / "results/ENeuro_71_250" / aname
        _check(mpath.is_file(), f"Missing manifest alias {aname}")
        m = json.loads(mpath.read_text(encoding="utf-8"))
        _check(m.get("file_count") == 202, f"Expected 202 file_count in {aname}, got {m.get('file_count')}")
        r = m.get("merkle_root_sha256")
        _check(isinstance(r, str) and len(r) == 64, f"Invalid merkle_root_sha256 in {aname}")
        roots.append(r)
    _check(len(set(roots)) == 1, f"Mismatched quad-alias Merkle roots: {roots}")


def test_eneuro_71_250_kg_kis_and_readme_convergence() -> None:
    kis = json.loads((REPO / "connections/knowledge/kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("all_passed") is True and kis.get("passed_rules") == 30, f"KIS validation failed: {kis}")

    prov = json.loads((REPO / "connections/knowledge/provenance/source_manifest.json").read_text(encoding="utf-8"))
    _check(prov.get("source_release") == "v159.0.0", f"Expected v159.0.0, got {prov.get('source_release')}")
    _check(len(prov.get("discrepancies", [])) == 3, f"Expected 3 upstream discrepancies, got {len(prov.get('discrepancies', []))}")

    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 159.0.0",
        "total_studies: 11893",
        "total_suites: 159",
        "s1_gold_studies: 11719",
        "tier_a_plus_findings: 7515",
        "## Suite `ENeuro` 71–250 R3",
        "DRIFT-155",
        "30/30",
    ):
        _check(anchor in readme, f"Missing anchor {anchor!r} in README.md")
