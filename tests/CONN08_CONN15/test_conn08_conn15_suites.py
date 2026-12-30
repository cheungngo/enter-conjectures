"""Dual-mode (-O safe) verification tests for Programme EC-2026 Suites CONN08-CONN15 (56 studies, v149.0.0, DRIFT-127)."""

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
from enter_conjectures.suite_conn08_conn15 import EXPECTED_STUDIES, SUITES, verify_artifacts

PKG_DIR = REPO_ROOT / "src" / "suite_conn08_conn15"
NOTEBOOK = REPO_ROOT / "notebooks" / "Programme_CONN08_CONN15_56Studies.ipynb"
LEAK_PATTERNS = (
    "/working" + "_dir/",
    "/content" + "/drive",
    "/tmp" + "/conn08",
    "/tmp" + "/ronc_repos",
    "/tmp" + "/pydeps",
    "ttl=" + "63d/",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_conn08_conn15_metadata_and_manifest_verification():
    _check(enter_conjectures.__version__ == "156.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.140.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    for s in SUITES:
        _check(s in enter_conjectures.__suites__, f"{s} missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 132 suites, got {len(enter_conjectures.__suites__)}")
    _check(len(EXPECTED_STUDIES) == 56, f"Expected 56 CONN08-CONN15 studies, got {len(EXPECTED_STUDIES)}")
    res = verify_artifacts(REPO_ROOT)
    _check(res["n_studies"] == 56, f"Expected 56 studies, got {res['n_studies']}")
    _check(res["n_claims"] == 56, f"Expected 56 claims, got {res['n_claims']}")
    _check(res["n_sealed_files"] >= 73, f"Expected >= 73 sealed files, got {res['n_sealed_files']}")


def test_conn08_conn15_zero_bare_asserts_and_zero_path_leaks():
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


def test_conn08_conn15_decoupled_grading_and_drift_127():
    sg = json.loads((REPO_ROOT / "results/grader/study_grades_10243.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO_ROOT / "results/grader/finding_grades_all_10243_studies.json").read_text(encoding="utf-8"))
    _check(sg["n_studies"] == 10243, f"Expected 10243 studies, got {sg['n_studies']}")
    cs = [s for s in sg["studies"] if s["suite"] in SUITES]
    cf = [f for f in fg["findings"] if f["suite"] in SUITES]
    _check(len(cs) == 56 and len(cf) == 56, f"Expected 56 CONN08-CONN15 entries, got {len(cs)}/{len(cf)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in cs), "Expected 56/56 S1_GOLD for CONN08-CONN15")
    fc = Counter(f["finding_tier"] for f in cf)
    _check(fc["D"] == 2, f"Expected 2 Tier D falsifications (CONN15vB/vC), got {fc}")
    for d_sid in ("CONN15vB", "CONN15vC"):
        row = next(f for f in cf if f["study_id"] == d_sid)
        _check(row["finding_tier"] == "D", f"Expected {d_sid} grounded at Tier D, got {row['finding_tier']}")
    drift = json.loads((REPO_ROOT / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    ids = {x["issue_id"] for x in drift["issues"]}
    _check("DRIFT-127" in ids, "DRIFT-127 missing from legacy_drift_audit.json")
