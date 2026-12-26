"""Dual-mode (-O safe) integration tests for Programme EC-2026 Suite rNutr (v118.0.0, DRIFT-108)."""

from __future__ import annotations

import ast
import json
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

import enter_conjectures
from enter_conjectures.suite_rnutr import EXPECTED_STUDIES, verify_artifacts


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_suite_rnutr_metadata_and_wrapper():
    _check(enter_conjectures.__version__ == "119.0.0", f"Expected 116.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.103.0", f"Expected 2.100.0, got {enter_conjectures.__grader_version__}")
    _check("rNutr" in enter_conjectures.__suites__, "rNutr missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 106, f"Expected 103 suites, got {len(enter_conjectures.__suites__)}")
    _check(len(EXPECTED_STUDIES) == 100, f"Expected 100 rNutr studies, got {len(EXPECTED_STUDIES)}")
    res = verify_artifacts(REPO_ROOT)
    _check(res["status"] == "VERIFIED", f"Verification failed: {res}")
    _check(res["n_studies"] == 100, f"Unexpected study count: {res['n_studies']}")
    _check(res["n_manifest_entries"] >= 110, f"Unexpected manifest count: {res['n_manifest_entries']}")


def test_suite_rnutr_source_zero_bare_asserts_and_zero_path_leaks():
    pkg_dir = REPO_ROOT / "src" / "suite_rnutr"
    for pyf in sorted(pkg_dir.glob("*.py")):
        src = pyf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pyf))
        bare = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(not bare, f"Bare assert found in {pyf.name}: lines {bare}")
        for leak in ("/working_dir/", "/content/drive", "/tmp/enter-conjectures", "ttl=63d/intermediate/repo"):
            _check(leak not in src, f"Hardcoded path leak {leak!r} in {pyf.name}")


def test_suite_rnutr_claims_jsonl_and_grader_integration():
    claims_p = REPO_ROOT / "results" / "rNutr" / "rNutr_enter_connections_claims.jsonl"
    _check(claims_p.is_file(), "Missing rNutr_enter_connections_claims.jsonl")
    lines = [json.loads(l) for l in claims_p.read_text(encoding="utf-8").splitlines() if l.strip()]
    _check(len(lines) == 100, f"Expected 100 ENTER-KIS 2.0 claims, got {len(lines)}")
    for c in lines:
        _check(c.get("suite_id") == "rNutr", f"Wrong suite_id: {c.get('suite_id')}")
        _check(c.get("kis_version") == "2.0", f"Wrong kis_version: {c.get('kis_version')}")

    g_dir = REPO_ROOT / "results" / "grader"
    s_raw = json.loads((g_dir / "study_grades_2526.json").read_text(encoding="utf-8"))
    f_raw = json.loads((g_dir / "finding_grades_all_2526_studies.json").read_text(encoding="utf-8"))
    d_raw = json.loads((g_dir / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    studies = next(v for v in s_raw.values() if isinstance(v, list) and len(v) == 2526) if isinstance(s_raw, dict) else s_raw
    findings = next(v for v in f_raw.values() if isinstance(v, list) and len(v) == 2526) if isinstance(f_raw, dict) else f_raw
    drifts = d_raw if isinstance(d_raw, list) else next(v for v in d_raw.values() if isinstance(v, list))

    rnutr_s = [s for s in studies if s["suite"] == "rNutr"]
    rnutr_f = [f for f in findings if f["suite"] == "rNutr"]
    _check(len(rnutr_s) == 100, f"Expected 100 graded rNutr studies, got {len(rnutr_s)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in rnutr_s), "Expected 100/100 S1_GOLD on rNutr")
    fc = Counter(f["finding_tier"] for f in rnutr_f)
    _check(fc == {"A+": 29, "B": 15, "C": 14, "D": 42}, f"Unexpected rNutr empirical tier distribution: {dict(fc)}")
    _check(any(d.get("issue_id") == "DRIFT-108" for d in drifts), "DRIFT-108 missing from legacy_drift_audit.json")


def test_suite_rnutr_readme_and_docs():
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("## Suite `rNutr`" in readme, "Missing ## Suite `rNutr` heading in README.md")
    _check("version: 119.0.0" in readme, "Missing version: 117.0.0 in README.md")
    _check("total_studies: 2526" in readme, "Missing total_studies: 2526 in README.md")
    _check("total_suites: 106" in readme, "Missing total_suites: 105 in README.md")
    _check((REPO_ROOT / "docs" / "AUDIT_rNutr_R1_v114.md").is_file(), "Missing docs/AUDIT_rNutr_R1_v114.md")
    _check((REPO_ROOT / "docs" / "Suite_rNutr_R1_Master_Summary.md").is_file(), "Missing docs/Suite_rNutr_R1_Master_Summary.md")
    _check((REPO_ROOT / "notebooks" / "rNutr_R1_001_100_Pipeline.ipynb").is_file(), "Missing notebook")
