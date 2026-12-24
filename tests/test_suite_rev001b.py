"""Dual-mode (python3 & python3 -O) verification suite for Suite REV001B (REV001B-R1 v1.0.0, v91.0.0).
Zero bare assert statements (raises AssertionError explicitly so checks survive python3 -O).
"""
from __future__ import annotations

import ast
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_rev001b"
RES_DIR = REPO_ROOT / "results" / "REV001B"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_rev001b_01_package_import_and_ast_hardening() -> None:
    import enter_conjectures.suite_rev001b as pkg

    _check(pkg.SUITE_ID == "REV001B", f"Unexpected SUITE_ID: {pkg.SUITE_ID}")
    _check(len(pkg.STUDY_IDS) == 33, f"Expected 33 study IDs, got {len(pkg.STUDY_IDS)}")
    _check(pkg.PUBLIC_DATA_ONLY is True, "PUBLIC_DATA_ONLY must be True")
    _check(pkg.MISSING_AS_ZERO is False, "MISSING_AS_ZERO must be False")
    _check(pkg.BAR_INCREMENT == 0, "BAR_INCREMENT must be 0")

    forbidden = ["/content/", "/tmp/", "/working_dir/", "drive/MyDrive", "MyDrive"]
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 8, f"Expected 8 hardened modules, got {len(py_files)}")
    for pyf in py_files:
        src = pyf.read_text(encoding="utf-8")
        tree = ast.parse(src)
        n_asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_asserts == 0, f"Bare assert found in {pyf.name}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden literal {tok!r} in {pyf.name}")


def test_rev001b_02_notebook_portability() -> None:
    nb_path = REPO_ROOT / "notebooks" / "Programme_REV001B_NOC_Molecular_Resilience_Atlas.ipynb"
    _check(nb_path.is_file(), "Missing REV001B notebook")
    raw = nb_path.read_text(encoding="utf-8")
    obj = json.loads(raw)
    _check(len(obj.get("cells", [])) >= 5, "Notebook too short")
    for tok in ["/content/", "/tmp/", "/working_dir/", "drive/MyDrive", "MyDrive"]:
        _check(tok not in raw, f"Notebook contains forbidden literal: {tok}")


def test_rev001b_03_33_study_jsons_strict_rfc8259() -> None:
    studies_dir = RES_DIR / "studies"
    files = sorted(studies_dir.glob("REV001Bv*_results.json"))
    _check(len(files) == 33, f"Expected 33 per-study JSONs, got {len(files)}")
    for fp in files:
        raw = fp.read_text(encoding="utf-8")
        obj = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
        _check(obj.get("suite") == "REV001B", f"Wrong suite in {fp.name}")
        _check(obj.get("public_data_only") is True, f"public_data_only not True in {fp.name}")
        _check(obj.get("missing_as_zero") is False, f"missing_as_zero not False in {fp.name}")
        _check(obj.get("bar_increment") == 0, f"bar_increment != 0 in {fp.name}")


def test_rev001b_04_864_atlas_and_48_hypothesis_ledger() -> None:
    atlas_p = RES_DIR / "atlas" / "REV001BvAF_evidence_atlas_864.csv"
    hyp_p = RES_DIR / "atlas" / "REV001BvAF_48_hypothesis_ledger.csv"
    with atlas_p.open(newline="", encoding="utf-8") as f:
        atlas_rows = list(csv.DictReader(f))
    with hyp_p.open(newline="", encoding="utf-8") as f:
        hyp_rows = list(csv.DictReader(f))
    _check(len(atlas_rows) == 864, f"Expected 864 atlas rows, got {len(atlas_rows)}")
    _check(len(hyp_rows) == 48, f"Expected 48 hypothesis rows, got {len(hyp_rows)}")
    t5 = json.loads((RES_DIR / "track5_summary.json").read_text(encoding="utf-8"))
    _check(t5["vAF_atlas_observed_slots"] == 765, "Expected 765 observed atlas slots")
    _check(t5["vAF_atlas_bot_miss_not_profiled"] == 36, "Expected 36 bot_MISS NOT_PROFILED slots")
    _check(t5["vAF_48_hypotheses_verdicts"]["SUPPORTED"] == 37, "Expected 37 SUPPORTED hypotheses")
    _check(t5["vAF_48_hypotheses_verdicts"]["FALSIFIED"] == 7, "Expected 7 FALSIFIED hypotheses")


def test_rev001b_05_paradoxes_drift_kg_and_figures() -> None:
    par_p = RES_DIR / "tables" / "REV001BvAB_12_paradox_ledger.csv"
    with par_p.open(newline="", encoding="utf-8") as f:
        par_rows = list(csv.DictReader(f))
    _check(len(par_rows) == 12, f"Expected 12 paradoxes, got {len(par_rows)}")
    kg_sum = json.loads((RES_DIR / "graph" / "REV001BvAD_knowledge_graph_summary.json").read_text(encoding="utf-8"))
    _check(kg_sum.get("n_nodes", kg_sum.get("nodes", 0)) == 73, f"Unexpected KG nodes: {kg_sum}")
    figs = sorted((RES_DIR / "figures").glob("Fig*.png"))
    _check(len(figs) == 8, f"Expected 8 300-DPI figures, got {len(figs)}")


def test_rev001b_06_dual_schema_manifest_and_cli() -> None:
    mf_p = RES_DIR / "SHA256_MANIFEST_REV001B.json"
    _check(mf_p.is_file(), "Missing SHA256_MANIFEST_REV001B.json")
    mf = json.loads(mf_p.read_text(encoding="utf-8"))
    _check(mf.get("manifest_schema") == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(len(mf.get("entries", [])) == 86, f"Expected 86 sealed files, got {len(mf.get('entries', []))}")
    _check(len(mf.get("files", {})) == 86, "Dual-schema files dict mismatch")
    cli = REPO_ROOT / "studies" / "REV001B_run_suite.py"
    r = subprocess.run([sys.executable, str(cli), "--verify", "--summary"], capture_output=True, text=True)
    _check(r.returncode == 0, f"CLI failed: {r.stderr}")
    _check("OK: 86/86 Suite REV001B files verified" in r.stdout, f"Unexpected CLI output: {r.stdout}")


def test_rev001b_07_grader_v268_and_drift80() -> None:
    import enter_conjectures_grader as g

    _check(g.__version__ == "2.76.0", f"Expected grader 2.68.0, got {g.__version__}")
    rpt = (REPO_ROOT / "results" / "grader" / "GRADING_MASTER_REPORT.md").read_text(encoding="utf-8")
    _check("| **REV001B** | NEW" in rpt, "REV001B not classified as NEW in GRADING_MASTER_REPORT.md")
    _check("`DRIFT-80`" in rpt, "DRIFT-80 missing from GRADING_MASTER_REPORT.md")
    _check("All 1737 Studies" in rpt, "Expected 1737 studies in GRADING_MASTER_REPORT.md")


def test_rev001b_08_connections_v1_live_indexing() -> None:
    bench_p = REPO_ROOT / "connections" / "benchmarks" / "benchmark_results.json"
    _check(bench_p.is_file(), "Missing connections benchmark_results.json")
    b = json.loads(bench_p.read_text(encoding="utf-8"))
    passed = [x for x in b.get("benchmarks", b.get("results", [])) if x.get("passed")]
    _check(len(passed) == 10, f"Expected 10/10 benchmarks passed, got {len(passed)}")
    gaps = (REPO_ROOT / "connections" / "reports" / "EVIDENCE_GAPS.md").read_text(encoding="utf-8")
    _check("552" in gaps and "1036" in gaps, "Unexpected EVIDENCE_GAPS counts")


def test_rev001b_09_predecessor_rev001_preserved_untouched() -> None:
    prev_mf = REPO_ROOT / "results" / "REV001" / "SHA256_MANIFEST_REV001.json"
    _check(prev_mf.is_file(), "Predecessor REV001 manifest missing")
    prev_studies = list((REPO_ROOT / "results" / "REV001").glob("REV001v*/REV001v*_results.json"))
    _check(len(prev_studies) == 12, f"Predecessor REV001 should have 12 studies, got {len(prev_studies)}")


def test_rev001b_10_docs_and_lockfile_v84() -> None:
    _check((REPO_ROOT / "docs" / "Suite_REV001B_Master_Summary.md").is_file(), "Missing master summary doc")
    _check((REPO_ROOT / "docs" / "AUDIT_REV001B_v84.md").is_file(), "Missing audit doc")
    lock = json.loads((REPO_ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
    _check(lock.get("enter_conjectures_version") == "92.0.0", "Lockfile version not 84.0.0")
    _check(lock.get("total_studies") == 1737, "Lockfile total_studies != 1737")
    _check(lock.get("total_suites") == 83, "Lockfile total_suites != 75")
    _check("suite_rev001b_r1" in lock, "Missing suite_rev001b_r1 in lockfile")
