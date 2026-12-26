"""Repo-level -O-safe pytest verification for Programme EC-2026 Suite rBH (rBH-ALL-R3, v3.0.0 -> enter-conjectures v118.0.0)."""

from __future__ import annotations

import ast
import json
import sqlite3
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader
from enter_conjectures.suite_rbh import verify_artifacts

REPO_ROOT = Path(__file__).resolve().parents[1]


def _check(cond: bool, msg: str = "Assertion failed") -> None:
    if not cond:
        raise RuntimeError(msg)


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def test_repo_and_grader_versions_v112():
    _check(enter_conjectures.__version__ == "118.0.0", f"Unexpected version: {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.102.0", f"Unexpected grader version: {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.102.0", f"Unexpected grader pkg version: {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 106, f"Expected 102 suites, got {len(enter_conjectures.__suites__)}")
    _check("rBH" in enter_conjectures.__suites__, "rBH missing from __suites__")


def test_suite_rbh_artifacts_and_manifest_verified():
    res = verify_artifacts(REPO_ROOT)
    _check(res["status"] == "VERIFIED", f"Unexpected status: {res['status']}")
    _check(res["n_studies"] == 61, f"Expected 61 studies, got {res['n_studies']}")
    _check(res["n_s1_gold"] == 61, f"Expected 61 S1_GOLD, got {res['n_s1_gold']}")
    _check(res["n_manifest_entries"] == 101, f"Expected 101 manifest entries, got {res['n_manifest_entries']}")
    _check(res["n_claims"] == 122, f"Expected 122 claims, got {res['n_claims']}")
    _check(res["n_bridges"] == 18, f"Expected 18 bridges, got {res['n_bridges']}")


def test_suite_rbh_zero_path_leaks_and_zero_bare_asserts():
    for rel in [
        "src/suite_rbh/run_rbh_all_r3_suite.py",
        "src/enter_conjectures/suite_rbh/__init__.py",
        "studies/rBH_run_suite.py",
        "tests/rBH/test_rbh_all_r3_suite.py",
    ]:
        p = REPO_ROOT / rel
        txt = p.read_text(encoding="utf-8")
        _check("/working_dir/" not in txt, f"Hardcoded /working_dir/ found in {rel}")
        _check("/tmp/" not in txt, f"Hardcoded /tmp/ found in {rel}")
        tree = ast.parse(txt, filename=str(p))
        bare = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(bare) == 0, f"Bare assert(s) in {rel}: {bare}")

    nb = (REPO_ROOT / "notebooks" / "rBH000_rBH060_R3_EnterGenomics_Suite.ipynb").read_text(encoding="utf-8")
    _check("/working_dir/" not in nb, "Hardcoded /working_dir/ found in notebook")
    _check("/tmp/" not in nb, "Hardcoded /tmp/ found in notebook")
    json.loads(nb, parse_constant=_reject_constant)


def test_grader_outputs_and_drift106():
    sg = json.loads((REPO_ROOT / "results" / "grader" / "study_grades_2506.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    fg = json.loads((REPO_ROOT / "results" / "grader" / "finding_grades_all_2506_studies.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    da = json.loads((REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)

    _check(len(sg["studies"]) == 2506, f"Expected 2506 studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 2506, f"Expected 2506 findings, got {len(fg['findings'])}")
    rbh_s = [s for s in sg["studies"] if s["suite"] == "rBH"]
    rbh_f = [f for f in fg["findings"] if f["suite"] == "rBH"]
    _check(len(rbh_s) == 61, f"Expected 61 rBH studies, got {len(rbh_s)}")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in rbh_s), "Not all rBH studies are S1_GOLD")
    _check(sum(1 for f in rbh_f if f["finding_tier"] == "A+") == 60, "Expected 60 A+ in rBH")
    _check(sum(1 for f in rbh_f if f["study_id"] == "rBH055" and f["finding_tier"] == "B") == 1, "Expected rBH055 grounded B")

    items = da.get("issues") or da.get("drift_issues") or da
    _check(len(items) == 112, f"Expected 109 drift issues, got {len(items)}")
    _check(any(x.get("issue_id") == "DRIFT-107" for x in items), "DRIFT-107 missing from legacy_drift_audit.json")


def test_enter_connections_v2_and_kis_validation():
    kis = json.loads((REPO_ROOT / "connections" / "knowledge" / "kis_validation_report.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(kis.get("all_passed") is True, "KIS validation did not pass")
    _check(kis.get("passed_rules") == 30 and kis.get("total_rules") == 30, f"Expected 30/30 KIS rules, got {kis.get('passed_rules')}/{kis.get('total_rules')}")

    kg_db = REPO_ROOT / "connections" / "databases" / "build" / "enter_kg.sqlite"
    conn = sqlite3.connect(str(kg_db))
    n_fts = conn.execute("SELECT COUNT(*) FROM claims_fts WHERE claims_fts MATCH 'rBH'").fetchone()[0]
    conn.close()
    _check(n_fts >= 61, f"Expected >= 61 rBH FTS5 claim hits in enter_kg.sqlite, got {n_fts}")

    studies_jsonl = REPO_ROOT / "connections" / "knowledge" / "studies.jsonl"
    rbh_rows = [json.loads(l) for l in studies_jsonl.read_text(encoding="utf-8").splitlines() if l.strip() and '"rBH"' in l]
    rbh_exact = [r for r in rbh_rows if r.get("suite") == "rBH"]
    _check(len(rbh_exact) == 61, f"Expected 61 rBH studies in connections/knowledge/studies.jsonl, got {len(rbh_exact)}")
