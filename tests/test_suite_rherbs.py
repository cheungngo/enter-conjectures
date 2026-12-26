"""Dual-mode (-O safe) integration tests for Programme EC-2026 Suite rHerbs (v118.0.0, DRIFT-112)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

import enter_conjectures
from enter_conjectures.suite_rherbs import EXPECTED_STUDIES, verify_artifacts


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_suite_rherbs_metadata_and_wrapper():
    _check(enter_conjectures.__version__ == "120.0.0", f"Expected 118.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.104.0", f"Expected 2.102.0, got {enter_conjectures.__grader_version__}")
    _check("rHerbs" in enter_conjectures.__suites__, "rHerbs missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 106, f"Expected 106 suites, got {len(enter_conjectures.__suites__)}")
    _check(len(EXPECTED_STUDIES) == 100, f"Expected 100 rHerbs studies, got {len(EXPECTED_STUDIES)}")
    res = verify_artifacts(REPO_ROOT)
    _check(res["status"] == "VERIFIED" and res["n_manifest_entries"] == 111, f"Unexpected verify_artifacts: {res}")


def test_suite_rherbs_grader_integration():
    sg_p = REPO_ROOT / "results" / "grader" / "study_grades_2527.json"
    fg_p = REPO_ROOT / "results" / "grader" / "finding_grades_all_2527_studies.json"
    _check(sg_p.is_file() and fg_p.is_file(), "Missing v2.102.0 grader 2527-study outputs")
    sg = json.loads(sg_p.read_text(encoding="utf-8"))
    fg = json.loads(fg_p.read_text(encoding="utf-8"))
    rows_sg = sg["studies"] if isinstance(sg, dict) and "studies" in sg else sg
    rows_fg = fg["findings"] if isinstance(fg, dict) and "findings" in fg else fg
    rh_sg = [r for r in rows_sg if r.get("suite") == "rHerbs"]
    rh_fg = [r for r in rows_fg if r.get("suite") == "rHerbs"]
    _check(len(rh_sg) == 100 and len(rh_fg) == 100, f"Expected 100 graded rHerbs studies, got {len(rh_sg)}/{len(rh_fg)}")
    _check(all(r["rigor_tier"] == "S1_GOLD" for r in rh_sg), "Not all rHerbs studies achieved S1_GOLD")

    drift = json.loads((REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    issues = drift["issues"] if isinstance(drift, dict) and "issues" in drift else drift
    d112 = [i for i in issues if i.get("issue_id") == "DRIFT-112"]
    _check(len(d112) == 1 and d112[0].get("severity") == "RESOLVED", "DRIFT-112 missing or not RESOLVED")
