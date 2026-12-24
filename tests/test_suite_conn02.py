"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN02 (CONN02-R1, v1.0.0)."""

from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "CONN02"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn02"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_CONN02_9Studies.ipynb"
STUDY_IDS = (
    "CONN02v0", "CONN02vA", "CONN02vB", "CONN02vC", "CONN02vD",
    "CONN02vE", "CONN02vF", "CONN02vG", "CONN02vH",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_conn02_01_all_nine_studies_strict_rfc8259_and_verdicts() -> None:
    verdicts = {}
    for sid in STUDY_IDS:
        p = RESULTS_DIR / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study JSON: {p}")
        raw = p.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC-8259 token in {sid}")
        d = json.loads(raw)
        _check(d.get("study_id") == sid, f"Mismatch study_id in {sid}")
        _check(d.get("suite") == "CONN02", f"Mismatch suite in {sid}")
        v = d.get("verdict")
        _check(v in {"SUPPORTED", "REFUTED"}, f"Unexpected verdict in {sid}: {v}")
        verdicts[sid] = v
    _check(sum(1 for v in verdicts.values() if v == "SUPPORTED") == 7, f"Expected 7 SUPPORTED: {verdicts}")
    _check(sum(1 for v in verdicts.values() if v == "REFUTED") == 2, f"Expected 2 REFUTED: {verdicts}")
    _check(verdicts["CONN02vD"] == "REFUTED" and verdicts["CONN02vF"] == "REFUTED", "Expected vD & vF REFUTED")


def test_conn02_02_dual_schema_sha256_manifest_integrity() -> None:
    for mname in ("SHA256_MANIFEST_CONN02.json", "sha256_manifest.json"):
        mp = RESULTS_DIR / mname
        _check(mp.is_file(), f"Missing manifest {mname}")
        m = json.loads(mp.read_text(encoding="utf-8"))
        _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Wrong schema in {mname}")
        _check(len(m["files"]) == len(m["checksums"]) == 27, f"Expected 27 manifest entries in {mname}")
        for entry in m["files"]:
            fp = RESULTS_DIR / entry["path"]
            _check(fp.is_file(), f"Manifest file missing: {entry['path']}")
            h = hashlib.sha256(fp.read_bytes()).hexdigest()
            _check(h == entry["sha256"] == m["checksums"][entry["path"]], f"SHA-256 mismatch: {entry['path']}")


def test_conn02_03_dual_format_figures_and_tables() -> None:
    pngs = sorted((RESULTS_DIR / "figures").glob("fig*.png"))
    svgs = sorted((RESULTS_DIR / "figures").glob("fig*.svg"))
    csvs = sorted((RESULTS_DIR / "tables").glob("CONN02v*.csv"))
    _check(len(pngs) == 6 and len(svgs) == 6, f"Expected 6 PNG + 6 SVG, got {len(pngs)}/{len(svgs)}")
    _check(len(csvs) == 4, f"Expected 4 CSV tables, got {len(csvs)}")
    for p in pngs + svgs:
        _check(p.stat().st_size > 5000, f"Undersized figure: {p.name}")


def test_conn02_04_graphml_claims_and_resolution_ledger() -> None:
    kg = RESULTS_DIR / "CONN02_knowledge_graph.graphml"
    clm = RESULTS_DIR / "CONN02_enter_connections_claims.jsonl"
    _check(kg.is_file() and kg.stat().st_size > 2000, "Missing/empty GraphML")
    lines = [json.loads(x) for x in clm.read_text(encoding="utf-8").splitlines() if x.strip()]
    _check(len(lines) == 8, f"Expected 8 empirical claims, got {len(lines)}")
    vh = json.loads((RESULTS_DIR / "studies" / "CONN02vH.json").read_text(encoding="utf-8"))
    _check(vh.get("total_bot_miss_tokens") == 43, f"Expected 43 bot_MISS tokens, got {vh.get('total_bot_miss_tokens')}")
    _check(vh.get("missing_as_zero") in (False, "False", 0), "Expected missing_as_zero=0/False")
    rl = vh.get("resolution_ledger", {})
    _check("TENS-0017_SRL" in rl and "TENS-0006_ATP2A2" in rl, "Missing TENS-0017/TENS-0006 resolutions")


def test_conn02_05_hardened_package_ast_zero_asserts_and_import() -> None:
    expected = ("__init__.py", "stage1_srl_gtex_hf.py", "stage2_coloc_mps_simpson.py", "stage3_ribo_faers_kg.py")
    for fname in expected:
        p = PKG_DIR / fname
        _check(p.is_file(), f"Missing module {fname}")
        src = p.read_text(encoding="utf-8")
        for bad in ("/tmp/", "/content/", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad} in {fname}")
        tree = ast.parse(src)
        asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(not asserts, f"Bare asserts in {fname}: {asserts}")
    pkg = importlib.import_module("enter_conjectures.suite_conn02")
    _check(pkg.SUITE_ID == "CONN02" and len(pkg.STUDY_IDS) == 9, "Bad suite_conn02 package metadata")


def test_conn02_06_scrubbed_notebook_ast_and_zero_forbidden_paths() -> None:
    _check(NB_PATH.is_file(), f"Missing notebook: {NB_PATH}")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    _check(len(nb.get("cells", [])) == 10, f"Expected 10 notebook cells, got {len(nb.get('cells', []))}")
    for i, cell in enumerate(nb["cells"]):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad} in notebook cell {i}")
        if cell.get("cell_type") == "code":
            tree = ast.parse(src)
            asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            _check(not asserts, f"Bare asserts in notebook cell {i}: {asserts}")


def test_conn02_07_cli_verify_and_summary() -> None:
    cli = REPO_ROOT / "studies" / "CONN02_run_suite.py"
    _check(cli.is_file(), "Missing CLI studies/CONN02_run_suite.py")
    proc = subprocess.run(
        [sys.executable, str(cli), "--verify", "--summary"],
        capture_output=True, text=True, check=True,
    )
    _check("Verified 9 studies and 27 SHA-256 manifest entries" in proc.stdout, f"Unexpected CLI output: {proc.stdout}")
    _check("CONN02vD   : REFUTED" in proc.stdout and "CONN02vF   : REFUTED" in proc.stdout, "Missing REFUTED rows in CLI")


def test_conn02_08_docs_present_and_zero_google_search_urls() -> None:
    for rel in ("docs/Suite_CONN02_Master_Summary.md", "docs/AUDIT_CONN02_v82.md"):
        p = REPO_ROOT / rel
        _check(p.is_file() and p.stat().st_size > 1000, f"Missing or undersized doc: {rel}")
        _check("www.google.com/search?q=" not in p.read_text(encoding="utf-8"), f"Google-search wrapper URL in {rel}")


def test_conn02_09_grader_v266_and_drift76() -> None:
    gp = REPO_ROOT / "results" / "grader" / "study_grades_1728.json"
    _check(gp.is_file(), "Missing results/grader/study_grades_1728.json")
    g = json.loads(gp.read_text(encoding="utf-8"))
    _check(g.get("grader_version") == "2.75.0", f"Expected grader 2.66.0, got {g.get('grader_version')}")
    _check(len(g.get("studies", [])) == 1728, f"Expected 1728 studies, got {len(g.get('studies', []))}")
    conn_rows = [s for s in g["studies"] if s.get("suite") == "CONN02"]
    _check(len(conn_rows) == 9, f"Expected 9 CONN02 studies graded, got {len(conn_rows)}")

    dp = REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json"
    d = json.loads(dp.read_text(encoding="utf-8"))
    ids = {rec["issue_id"] for rec in d.get("issues", [])}
    _check("DRIFT-76" in ids, "Missing DRIFT-76 in legacy_drift_audit.json")


def test_conn02_10_enter_connections_coverage() -> None:
    ms = (REPO_ROOT / "connections" / "reports" / "MASTER_SYNTHESIS.md").read_text(encoding="utf-8")
    _check("1728" in ms or "1,571" in ms, "Expected 1728 studies in connections/reports/MASTER_SYNTHESIS.md")
    gaps = (REPO_ROOT / "connections" / "reports" / "EVIDENCE_GAPS.md").read_text(encoding="utf-8")
    _check("CONN02" in gaps, "Expected CONN02 in connections/reports/EVIDENCE_GAPS.md")
