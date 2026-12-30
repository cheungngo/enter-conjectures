"""Dual-mode (-O safe) verification tests for Programme EC-2026 Capstone Suite EMOL09 (EMOL09_R1, v132.0.0, DRIFT-126)."""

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
from enter_conjectures.suite_emol09 import EXPECTED_STUDIES, verify_artifacts

RESULTS_DIR = REPO_ROOT / "results" / "EMOL09"
PKG_DIR = REPO_ROOT / "src" / "suite_emol09"
NOTEBOOK = REPO_ROOT / "notebooks" / "EMOL09v0_EMOL09vZ_EnterMol_EnterGenomics_Suite.ipynb"
LEAK_PATTERNS = (
    "/working" + "_dir/",
    "/content" + "/drive",
    "/tmp" + "/emol09",
    "/tmp" + "/ronc_repos",
    "/tmp" + "/pydeps",
    "ttl=" + "63d/",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_emol09_metadata_and_manifest_verification():
    _check(enter_conjectures.__version__ == "155.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.139.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check("EMOL09" in enter_conjectures.__suites__, "EMOL09 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 132 suites, got {len(enter_conjectures.__suites__)}")
    _check(len(EXPECTED_STUDIES) == 27, f"Expected 27 EMOL09 studies, got {len(EXPECTED_STUDIES)}")
    res = verify_artifacts(REPO_ROOT)
    _check(res["n_studies"] == 27, f"Expected 27 studies, got {res['n_studies']}")
    _check(res["n_claims"] == 27, f"Expected 27 claims, got {res['n_claims']}")
    _check(res["n_sealed_files"] >= 31, f"Expected >= 31 sealed files, got {res['n_sealed_files']}")


def test_emol09_zero_bare_asserts_and_zero_path_leaks():
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) >= 3, f"Expected >= 3 python files in {PKG_DIR}")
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


def test_emol09_decoupled_grading_and_drift_126():
    sg = json.loads((REPO_ROOT / "results/grader/study_grades_10213.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO_ROOT / "results/grader/finding_grades_all_10213_studies.json").read_text(encoding="utf-8"))
    _check(sg["n_studies"] == 10213, f"Expected 10213 studies, got {sg['n_studies']}")
    em9_s = [s for s in sg["studies"] if s["suite"] == "EMOL09"]
    em9_f = [f for f in fg["findings"] if f["suite"] == "EMOL09"]
    _check(len(em9_s) == 27 and len(em9_f) == 27, "EMOL09 count != 27 in grader output")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in em9_s), "Expected 27/27 S1_GOLD for EMOL09")
    fc = Counter(f["finding_tier"] for f in em9_f)
    _check(fc == Counter({"A+": 20, "A": 4, "B": 3}), f"Unexpected EMOL09 finding tiers: {fc}")
    for b_sid in ("EMOL09vA", "EMOL09vK", "EMOL09vL"):
        row = next(f for f in em9_f if f["study_id"] == b_sid)
        _check(row["finding_tier"] == "B", f"Expected {b_sid} grounded at Tier B, got {row['finding_tier']}")
    drift = json.loads((REPO_ROOT / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    ids = {x["issue_id"] for x in drift["issues"]}
    _check("DRIFT-126" in ids, "DRIFT-126 missing from legacy_drift_audit.json")
