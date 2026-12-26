"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN03B (CONN03B-R1 v1.0.0, v94.0.0)."""
from __future__ import annotations

import ast
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "CONN03B"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn03b"
FORBIDDEN_RE = re.compile(r"/tmp/|/content/|/working_dir/")


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def test_conn03b_01_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "116.0.0", f"Expected repo v94.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.100.0", f"Expected grader v2.78.0, got {grader_version}")
    _check("CONN03B" in enter_conjectures.__suites__, "CONN03B missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 104, f"Expected 87 suites, got {len(enter_conjectures.__suites__)}")


def test_conn03b_02_nine_strict_rfc8259_study_jsons() -> None:
    study_ids = [
        "CONN03Bv0", "CONN03BvA", "CONN03BvB", "CONN03BvC", "CONN03BvD",
        "CONN03BvE", "CONN03BvF", "CONN03BvG", "CONN03BvH",
    ]
    total_bm = 0
    for sid in study_ids:
        p = RES_DIR / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study JSON: {p}")
        raw = p.read_text(encoding="utf-8")
        for bad in ("NaN", "Infinity", "-Infinity"):
            _check(bad not in raw, f"Non-RFC-8259 token {bad} in {p.name}")
        d = json.loads(raw)
        _check(d.get("study_id") == sid, f"study_id mismatch in {p.name}")
        _check(d.get("status") == "SUPPORTED", f"Unexpected status in {p.name}: {d.get('status')}")
        total_bm += int(d.get("bot_MISS_count", 0) or 0)
    _check(total_bm == 5, f"Expected 5 total bot_MISS tokens across CONN03B, got {total_bm}")


def test_conn03b_03_dual_schema_sha256_manifest_47_files() -> None:
    m1 = json.loads((RES_DIR / "SHA256_MANIFEST_CONN03B.json").read_text(encoding="utf-8"))
    m2 = json.loads((RES_DIR / "sha256_manifest.json").read_text(encoding="utf-8"))
    _check(m1 == m2, "SHA256_MANIFEST_CONN03B.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    by_path = m1.get("sha256_by_path", {})
    _check(by_path == m1.get("checksums") == m1.get("files"), "Dual-schema manifest maps out of sync")
    _check(len(by_path) == 45, f"Expected 45 sealed files, got {len(by_path)}")
    for rel, expected in by_path.items():
        fp = RES_DIR / rel
        _check(fp.is_file(), f"Missing sealed file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch on {rel}")


def test_conn03b_04_tables_figures_kg_and_kis11_claims() -> None:
    csvs = list((RES_DIR / "tables").glob("*.csv"))
    pngs = list((RES_DIR / "figures").glob("*.png"))
    svgs = list((RES_DIR / "figures").glob("*.svg"))
    _check(len(csvs) == 10, f"Expected 10 CSV tables, got {len(csvs)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}/{len(svgs)}")
    _check((RES_DIR / "CONN03B_knowledge_graph.graphml").is_file(), "Missing CONN03B_knowledge_graph.graphml")
    claims = [
        json.loads(l)
        for l in (RES_DIR / "CONN03B_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines()
        if l.strip()
    ]
    _check(len(claims) == 8, f"Expected 8 KIS-1.1 claims, got {len(claims)}")
    for c in claims:
        for k in ("claim_id", "suite_id", "study_id", "predicate", "verdict", "status", "statement"):
            _check(k in c and c[k], f"Missing KIS-1.1 key {k} in {c}")
        _check(c["suite_id"] == "CONN03B", f"Wrong suite_id: {c['suite_id']}")


def test_conn03b_05_hardened_package_ast_and_zero_forbidden_paths() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn03b, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src)
        _check(not FORBIDDEN_RE.search(src), f"Forbidden path found in {pf.name}")
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}")


def test_conn03b_06_scrubbed_notebook_rfc8259() -> None:
    nb_p = REPO_ROOT / "notebooks" / "Programme_CONN03B_9Studies.ipynb"
    _check(nb_p.is_file(), "Missing Programme_CONN03B_9Studies.ipynb")
    raw = nb_p.read_text(encoding="utf-8")
    _check(not FORBIDDEN_RE.search(raw), "Forbidden path found in Programme_CONN03B_9Studies.ipynb")
    nb = json.loads(raw)
    _check(len(nb.get("cells", [])) == 12, f"Expected 12 notebook cells, got {len(nb.get('cells', []))}")


def test_conn03b_07_cli_verify_and_summary() -> None:
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN03B_run_suite.py"), "--verify", "--summary"],
        capture_output=True, text=True, check=False,
    )
    _check(res.returncode == 0, f"CONN03B CLI failed: {res.stderr}")
    _check("Verified 9 studies and 45 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn03b_08_grader_v278_and_drift_88() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2306.csv")
    _check(len(df_s) == 2306, f"Expected 1805 graded studies, got {len(df_s)}")
    c2 = df_s[df_s["suite"] == "CONN03B"]
    _check(len(c2) == 9, f"Expected 9 CONN03B rows, got {len(c2)}")
    _check((c2["rigor_tier"] == "S1_GOLD").all(), "Expected 9/9 S1_GOLD for CONN03B")
    drifts = json.loads((REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    items = drifts if isinstance(drifts, list) else drifts.get("issues", drifts.get("drift_issues", []))
    _check(len(items) == 110, f"Expected 88 drift records, got {len(items)}")
    _check(any(x.get("issue_id") == "DRIFT-88" for x in items), "DRIFT-88 missing from legacy_drift_audit.json")


def test_conn03b_09_connections_v1_live_indexing() -> None:
    prov = json.loads((REPO_ROOT / "connections" / "knowledge" / "provenance.json").read_text(encoding="utf-8"))
    _check(prov["counts"]["studies"] == 2306, f"Expected 1805 indexed studies, got {prov['counts']['studies']}")
    _check(prov["counts"]["suites"] == 104, f"Expected 85 indexed suites, got {prov['counts']['suites']}")
    kis = json.loads((REPO_ROOT / "connections" / "knowledge" / "kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("all_passed") is True and kis.get("passed_rules") == 30, f"ENTER-KIS 1.0 validation failed: {kis}")


def test_conn03b_10_docs_readme_and_lockfile_v94() -> None:
    _check((REPO_ROOT / "docs" / "Suite_CONN03B_Master_Summary.md").is_file(), "Missing Suite_CONN03B_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN03B_v94.md").is_file(), "Missing AUDIT_CONN03B_v94.md")
    lock = json.loads((REPO_ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
    _check(lock.get("enter_conjectures_version") == "116.0.0", f"Lockfile version != 96.0.0: {lock.get('enter_conjectures_version')}")
    _check(lock.get("total_studies") == 2306 and lock.get("total_suites") == 104, f"Lockfile counts mismatch: {lock}")
    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 116.0.0" in rm and "total_studies: 2306" in rm and "total_suites: 104" in rm, "README frontmatter mismatch")
    _check("## Suite `CONN03B`" in rm, "README missing Suite CONN03B section")
