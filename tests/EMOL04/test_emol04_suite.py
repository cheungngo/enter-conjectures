"""Dual-mode (-O safe) verification tests for Programme EC-2026 Suite EMOL04 (EMOL04_R1, v149.0.0, DRIFT-121)."""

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
from enter_conjectures.suite_emol04 import EXPECTED_STUDIES, verify_artifacts

RESULTS_DIR = REPO_ROOT / "results" / "EMOL04"
PKG_DIR = REPO_ROOT / "src" / "suite_emol04"
NOTEBOOK = REPO_ROOT / "notebooks" / "EMOL04v0_EMOL04vZ_EnterMol_EnterGenomics_Suite.ipynb"
LEAK_PATTERNS = (
    "/working" + "_dir/",
    "/content" + "/drive",
    "/tmp" + "/emol04_work",
    "/tmp" + "/ronc_repos",
    "/tmp" + "/pydeps",
    "ttl=" + "63d/",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_emol04_metadata_and_manifest_verification():
    _check(enter_conjectures.__version__ == "154.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.138.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check("EMOL04" in enter_conjectures.__suites__, "EMOL04 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 157, f"Expected 132 suites, got {len(enter_conjectures.__suites__)}")
    _check(len(EXPECTED_STUDIES) == 27, f"Expected 27 EMOL04 studies, got {len(EXPECTED_STUDIES)}")

    res = verify_artifacts(REPO_ROOT)
    _check(res["status"] == "VERIFIED", f"verify_artifacts failed: {res}")
    _check(res["n_studies"] == 27, f"Expected 27 studies, got {res['n_studies']}")
    _check(res["n_manifest_entries"] == 44, f"Expected 44 manifest entries, got {res['n_manifest_entries']}")


def test_emol04_kg_claims_and_decoupled_grading():
    kg_json = RESULTS_DIR / "ENTER_KIS_40_EMOL04_KG.json"
    _check(kg_json.is_file(), "Missing ENTER_KIS_40_EMOL04_KG.json")
    kg = json.loads(kg_json.read_text(encoding="utf-8"))
    _check(isinstance(kg, dict) and len(kg) > 0, "Empty EMOL04 KG JSON")

    claims_p = RESULTS_DIR / "EMOL04_enter_connections_claims.jsonl"
    claims = [json.loads(l) for l in claims_p.read_text(encoding="utf-8").splitlines() if l.strip()]
    _check(len(claims) == 27, f"Expected 27 normalized claims, got {len(claims)}")
    _check({c["source_study"] for c in claims} == set(EXPECTED_STUDIES), "Claim study coverage mismatch")

    g_dir = REPO_ROOT / "results" / "grader"
    s_raw = json.loads((g_dir / "study_grades_10143.json").read_text(encoding="utf-8"))
    f_raw = json.loads((g_dir / "finding_grades_all_10143_studies.json").read_text(encoding="utf-8"))
    d_raw = json.loads((g_dir / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    studies = s_raw["studies"] if isinstance(s_raw, dict) else s_raw
    findings = f_raw["findings"] if isinstance(f_raw, dict) else f_raw
    drifts = d_raw if isinstance(d_raw, list) else next(v for v in d_raw.values() if isinstance(v, list))

    s_emol04 = [s for s in studies if s["suite"] == "EMOL04"]
    f_emol04 = [f for f in findings if f["suite"] == "EMOL04"]
    _check(len(s_emol04) == 27 and len(f_emol04) == 27, "Expected 27 graded EMOL04 studies")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in s_emol04), "Expected 27/27 S1_GOLD")
    fc = Counter(f["finding_tier"] for f in f_emol04)
    _check(fc == {"A+": 20, "A": 4, "B": 3}, f"Unexpected EMOL04 finding tiers: {dict(fc)}")
    f_map = {f["study_id"]: f["finding_tier"] for f in f_emol04}
    for b_sid in ("EMOL04vP", "EMOL04vQ", "EMOL04vV"):
        _check(f_map[b_sid] == "B", f"Expected {b_sid} at Tier B, got {f_map[b_sid]}")
    _check(any(d.get("issue_id") == "DRIFT-121" for d in drifts), "DRIFT-121 missing from drift ledger")


def test_emol04_zero_bare_asserts_and_zero_path_leaks():
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) >= 6, f"Expected >=6 files in src/suite_emol04, got {len(py_files)}")
    for pyf in py_files:
        src = pyf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pyf))
        bare = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(not bare, f"Bare assert found in {pyf.name}: lines {bare}")
        for pat in LEAK_PATTERNS:
            _check(pat not in src, f"Path leak {pat!r} in {pyf.name}")

    _check(NOTEBOOK.is_file(), "Missing EMOL04 notebook")
    nb_raw = NOTEBOOK.read_text(encoding="utf-8")
    json.loads(nb_raw)
    for pat in LEAK_PATTERNS:
        _check(pat not in nb_raw, f"Path leak {pat!r} in EMOL04 notebook")
    _check((REPO_ROOT / "docs" / "Suite_EMOL04_R1_Master_Summary.md").is_file(), "Missing EMOL04 summary doc")
    _check((REPO_ROOT / "docs" / "AUDIT_EMOL04_R1_v127.md").is_file(), "Missing v127 audit doc")
