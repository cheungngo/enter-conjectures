"""Dual-mode (-O safe) verification tests for Programme EC-2026 Suite EMOL02 (EMOL02_R1, v149.0.0, DRIFT-120)."""

from __future__ import annotations

import ast
import json
import sqlite3
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

import enter_conjectures
from enter_conjectures.suite_emol02 import EXPECTED_STUDIES, verify_artifacts

RESULTS_DIR = REPO_ROOT / "results" / "EMOL02"
PKG_DIR = REPO_ROOT / "src" / "suite_emol02"
NOTEBOOK = REPO_ROOT / "notebooks" / "EMOL02v0_EMOL02vZ_EnterMol_EnterGenomics_Suite.ipynb"
LEAK_PATTERNS = (
    "/working" + "_dir/",
    "/content" + "/drive",
    "/tmp" + "/emol02_work",
    "/tmp" + "/pydeps",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_emol02_metadata_and_manifest_verification():
    _check(enter_conjectures.__version__ == "159.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.143.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check("EMOL02" in enter_conjectures.__suites__, "EMOL02 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 159, f"Expected 109 suites, got {len(enter_conjectures.__suites__)}")
    _check(len(EXPECTED_STUDIES) == 27, f"Expected 27 EMOL02 studies, got {len(EXPECTED_STUDIES)}")

    res = verify_artifacts(REPO_ROOT)
    _check(res["status"] == "VERIFIED", f"verify_artifacts failed: {res}")
    _check(res["n_studies"] == 27, f"Expected 27 studies, got {res['n_studies']}")
    _check(res["n_manifest_entries"] == 58, f"Expected 58 manifest entries, got {res['n_manifest_entries']}")


def test_emol02_kg_claims_and_decoupled_grading():
    kg_sqlite = RESULTS_DIR / "kis" / "emol02_knowledge_graph.sqlite"
    kg_graphml = RESULTS_DIR / "kis" / "emol02_knowledge_graph.graphml"
    _check(kg_sqlite.is_file() and kg_graphml.is_file(), "Missing EMOL02 KG files")
    conn = sqlite3.connect(str(kg_sqlite))
    try:
        tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
        _check(len(tables) >= 2, f"Expected >=2 KG tables, got {tables}")
    finally:
        conn.close()

    claims_p = RESULTS_DIR / "EMOL02_enter_connections_claims.jsonl"
    claims = [json.loads(l) for l in claims_p.read_text(encoding="utf-8").splitlines() if l.strip()]
    _check(len(claims) == 27, f"Expected 27 normalized claims, got {len(claims)}")
    _check({c["source_study"] for c in claims} == set(EXPECTED_STUDIES), "Claim study coverage mismatch")

    g_dir = REPO_ROOT / "results" / "grader"
    s_raw = json.loads((g_dir / "study_grades_11893.json").read_text(encoding="utf-8"))
    f_raw = json.loads((g_dir / "finding_grades_all_11893_studies.json").read_text(encoding="utf-8"))
    d_raw = json.loads((g_dir / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    studies = s_raw["studies"] if isinstance(s_raw, dict) else s_raw
    findings = f_raw["findings"] if isinstance(f_raw, dict) else f_raw
    drifts = d_raw if isinstance(d_raw, list) else next(v for v in d_raw.values() if isinstance(v, list))

    s_emol02 = [s for s in studies if s["suite"] == "EMOL02"]
    f_emol02 = [f for f in findings if f["suite"] == "EMOL02"]
    _check(len(s_emol02) == 27 and len(f_emol02) == 27, "Expected 27 graded EMOL02 studies")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in s_emol02), "Expected 27/27 S1_GOLD")
    fc = Counter(f["finding_tier"] for f in f_emol02)
    _check(fc == {"A+": 20, "A": 5, "B": 1, "D": 1}, f"Unexpected EMOL02 finding tiers: {dict(fc)}")
    f_map = {f["study_id"]: f["finding_tier"] for f in f_emol02}
    _check(f_map["EMOL02vP"] == "D", f"Expected EMOL02vP at Tier D, got {f_map['EMOL02vP']}")
    _check(f_map["EMOL02vN"] == "B", f"Expected EMOL02vN at Tier B, got {f_map['EMOL02vN']}")
    _check(any(d.get("issue_id") == "DRIFT-120" for d in drifts), "DRIFT-120 missing from drift ledger")


def test_emol02_zero_bare_asserts_and_zero_path_leaks():
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) >= 4, f"Expected >=4 files in src/suite_emol02, got {len(py_files)}")
    for pyf in py_files:
        src = pyf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pyf))
        bare = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(not bare, f"Bare assert found in {pyf.name}: lines {bare}")
        for pat in LEAK_PATTERNS:
            _check(pat not in src, f"Path leak {pat!r} in {pyf.name}")

    _check(NOTEBOOK.is_file(), "Missing EMOL02 notebook")
    nb_raw = NOTEBOOK.read_text(encoding="utf-8")
    json.loads(nb_raw)
    for pat in LEAK_PATTERNS:
        _check(pat not in nb_raw, f"Path leak {pat!r} in EMOL02 notebook")
    _check((REPO_ROOT / "docs" / "Suite_EMOL02_R1_Master_Summary.md").is_file(), "Missing EMOL02 summary doc")
    _check((REPO_ROOT / "docs" / "AUDIT_EMOL02_EMOL03_R1_v126.md").is_file(), "Missing v126 audit doc")
