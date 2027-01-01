"""Dual-mode (-O safe) verification tests for Programme EC-2026 Suite EMOL07 (EMOL07_R1, v130.0.0, DRIFT-124)."""

from __future__ import annotations

import ast
import json
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

import enter_conjectures
from enter_conjectures.suite_emol07 import EXPECTED_STUDIES, verify_artifacts

RESULTS_DIR = REPO_ROOT / "results" / "EMOL07"
PKG_DIR = REPO_ROOT / "src" / "suite_emol07"
NOTEBOOK = REPO_ROOT / "notebooks" / "EMOL07v0_EMOL07vZ_EnterMol_EnterGenomics_Suite.ipynb"
LEAK_PATTERNS = (
    "/working" + "_dir/",
    "/content" + "/drive",
    "/tmp" + "/emol07",
    "/tmp" + "/ronc_repos",
    "/tmp" + "/pydeps",
    "ttl=" + "63d/",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_emol07_metadata_and_manifest_verification():
    _check(enter_conjectures.__version__ == "158.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.142.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check("EMOL07" in enter_conjectures.__suites__, "EMOL07 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 132 suites, got {len(enter_conjectures.__suites__)}")
    _check(len(EXPECTED_STUDIES) == 27, f"Expected 27 EMOL07 studies, got {len(EXPECTED_STUDIES)}")
    res = verify_artifacts(REPO_ROOT)
    _check(res["n_studies"] == 27, f"Expected 27 studies, got {res['n_studies']}")
    _check(res["n_claims"] == 27, f"Expected 27 claims, got {res['n_claims']}")
    _check(res["n_sealed_files"] >= 31, f"Expected >= 31 sealed files, got {res['n_sealed_files']}")


def test_emol07_zero_bare_asserts_and_zero_path_leaks():
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) >= 4, f"Expected >= 4 python files in {PKG_DIR}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        bare = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(not bare, f"Bare asserts in {pf.name}: {bare}")
        for pat in LEAK_PATTERNS:
            _check(pat not in txt, f"Path leak {pat!r} in {pf.name}")

    nb_txt = NOTEBOOK.read_text(encoding="utf-8")
    for pat in LEAK_PATTERNS:
        _check(pat not in nb_txt, f"Path leak {pat!r} in notebook")


def test_emol07_decoupled_grading_and_drift_124():
    sg = json.loads((REPO_ROOT / "results/grader/study_grades_11743.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO_ROOT / "results/grader/finding_grades_all_11743_studies.json").read_text(encoding="utf-8"))
    _check(sg["n_studies"] == 11743, f"Expected 10743 studies, got {sg['n_studies']}")
    em7_s = [s for s in sg["studies"] if s["suite"] == "EMOL07"]
    em7_f = [f for f in fg["findings"] if f["suite"] == "EMOL07"]
    _check(len(em7_s) == 27 and len(em7_f) == 27, "EMOL07 count != 27 in grader output")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in em7_s), "Expected 27/27 S1_GOLD for EMOL07")
    fc = Counter(f["finding_tier"] for f in em7_f)
    _check(fc == Counter({"A+": 18, "A": 4, "B": 5}), f"Unexpected EMOL07 finding tiers: {fc}")
    for b_sid in ("EMOL07vC", "EMOL07vE", "EMOL07vM", "EMOL07vO", "EMOL07vQ"):
        row = next(f for f in em7_f if f["study_id"] == b_sid)
        _check(row["finding_tier"] == "B", f"Expected {b_sid} grounded at Tier B, got {row['finding_tier']}")
    drift = json.loads((REPO_ROOT / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    ids = {x["issue_id"] for x in drift["issues"]}
    _check("DRIFT-124" in ids, "DRIFT-124 missing from legacy_drift_audit.json")
