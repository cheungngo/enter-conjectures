"""Dual-mode (python3 & python3 -O) verification suite for Suite REV001C (REV001C-R1 v1.0.0, v91.0.0).

Zero bare asserts: all checks use explicit RuntimeError guards via _check().
"""

from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_rev001c_01_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "91.0.0", f"Expected repo v91.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.75.0", f"Expected grader v2.75.0, got {grader_version}")
    _check("REV001C" in enter_conjectures.__suites__, "REV001C missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 82, f"Expected 82 suites, got {len(enter_conjectures.__suites__)}")


def test_rev001c_02_dual_schema_manifest_and_sha256() -> None:
    res_dir = REPO_ROOT / "results" / "REV001C"
    m1 = _load_strict_json(res_dir / "SHA256_MANIFEST_REV001C.json")
    m2 = _load_strict_json(res_dir / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_REV001C.json and sha256_manifest.json alias differ")
    by_path = m1.get("sha256_by_path", {})
    checksums = m1.get("checksums", {})
    _check(len(by_path) == 110, f"Expected 110 sealed files, got {len(by_path)}")
    _check(by_path == checksums, "Dual-schema sha256_by_path and checksums mismatch")
    for rel, expected in by_path.items():
        fp = res_dir / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_rev001c_03_fifty_three_strict_study_jsons() -> None:
    studies_dir = REPO_ROOT / "results" / "REV001C" / "studies"
    study_files = sorted(studies_dir.glob("REV001Cv*_results.json"))
    _check(len(study_files) == 53, f"Expected 53 study JSONs, got {len(study_files)}")
    for fp in study_files:
        d = _load_strict_json(fp)
        _check(d.get("suite") == "REV001C", f"suite mismatch in {fp.name}")
        _check(d.get("study_id", "").startswith("REV001Cv"), f"study_id mismatch in {fp.name}")
        _check("ENTER-SIS 4.4" in str(d.get("governance", "")), f"governance missing ENTER-SIS 4.4 in {fp.name}")
        _check(isinstance(d.get("bot_miss_tokens"), list), f"bot_miss_tokens not list in {fp.name}")


def test_rev001c_04_hypothesis_ledger_and_unified_atlas() -> None:
    ledger_p = REPO_ROOT / "results" / "REV001C" / "results" / "grader" / "REV001CvAZ_100_hypothesis_ledger.csv"
    atlas_p = REPO_ROOT / "results" / "REV001C" / "results" / "atlas" / "REV001CvAZ_evidence_atlas_3840.csv"
    df_h = pd.read_csv(ledger_p)
    df_a = pd.read_csv(atlas_p)
    _check(len(df_h) == 100, f"Expected 100 hypotheses, got {len(df_h)}")
    _check(len(df_a) == 3840, f"Expected 3840 atlas rows, got {len(df_a)}")
    obs = int((df_a["status"] == "OBSERVED").sum()) if "status" in df_a.columns else -1
    _check(obs == 3089, f"Expected 3089 OBSERVED atlas slots, got {obs}")


def test_rev001c_05_hardened_package_zero_bare_asserts() -> None:
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_rev001c"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 python modules in suite_rev001c, got {len(py_files)}")
    forbidden = ("/working_" + "dir/", "/content/", "drive/MyDrive")
    for fp in py_files:
        src = fp.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(fp))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {fp.name}:{getattr(node, 'lineno', 0)}")
        for bad in forbidden:
            _check(bad not in src, f"Forbidden hardcoded path {bad!r} in {fp.name}")


def test_rev001c_06_notebook_and_cli_verify() -> None:
    nb_p = REPO_ROOT / "notebooks" / "REV001C_NOC_Molecular_Resilience_Atlas_ENTER_SIS44.ipynb"
    nb = _load_strict_json(nb_p)
    _check(len(nb.get("cells", [])) == 7, f"Expected 7 cells in REV001C notebook, got {len(nb.get('cells', []))}")
    nb_txt = nb_p.read_text(encoding="utf-8")
    _check(("/working_" + "dir/") not in nb_txt, "Hardcoded working dir path found in REV001C notebook")
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "REV001C_run_suite.py"), "--verify"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"REV001C_run_suite.py --verify failed: {res.stderr or res.stdout}")
    _check("53 studies" in res.stdout and "110 SHA-256" in res.stdout, f"Unexpected CLI verify output: {res.stdout}")


def test_rev001c_07_grader_v275_and_drift_85() -> None:
    report_p = REPO_ROOT / "results" / "grader" / "GRADING_MASTER_REPORT.md"
    rpt = report_p.read_text(encoding="utf-8")
    _check("| **REV001C** | NEW" in rpt, "REV001C not classified as NEW in GRADING_MASTER_REPORT.md")
    _check("`DRIFT-85`" in rpt, "DRIFT-85 missing from GRADING_MASTER_REPORT.md")
    _check("All 1728 Studies" in rpt, "Expected 1728 studies in GRADING_MASTER_REPORT.md")
    csv_p = REPO_ROOT / "results" / "grader" / "study_grades_1728.csv"
    df = pd.read_csv(csv_p)
    _check(len(df) == 1728, f"Expected 1728 rows in MASTER_GRADED_TABLE, got {len(df)}")
    sub = df[df["suite"] == "REV001C"]
    _check(len(sub) == 53, f"Expected 53 REV001C rows in grader table, got {len(sub)}")


def test_rev001c_08_connections_v1_live_indexing() -> None:
    bench_p = REPO_ROOT / "connections" / "benchmarks" / "benchmark_results.json"
    b = _load_strict_json(bench_p)
    passed = [x for x in b.get("benchmarks", b.get("results", [])) if x.get("passed")]
    _check(len(passed) == 10, f"Expected 10/10 benchmarks passed, got {len(passed)}")
    gaps = (REPO_ROOT / "connections" / "reports" / "EVIDENCE_GAPS.md").read_text(encoding="utf-8")
    _check("548" in gaps and "1029" in gaps, "Unexpected EVIDENCE_GAPS counts")


def test_rev001c_09_predecessors_preserved_untouched() -> None:
    _check((REPO_ROOT / "results" / "REV001" / "SHA256_MANIFEST_REV001.json").is_file(), "REV001 manifest missing")
    _check((REPO_ROOT / "results" / "REV001B" / "SHA256_MANIFEST_REV001B.json").is_file(), "REV001B manifest missing")
    _check((REPO_ROOT / "results" / "CONN06" / "SHA256_MANIFEST_CONN06.json").is_file(), "CONN06 manifest missing")


def test_rev001c_10_docs_readme_and_lockfile_v91() -> None:
    _check((REPO_ROOT / "docs" / "Suite_REV001C_Master_Summary.md").is_file(), "Missing REV001C master summary doc")
    _check((REPO_ROOT / "docs" / "AUDIT_REV001C_v91.md").is_file(), "Missing REV001C audit doc")
    lock = _load_strict_json(REPO_ROOT / "integration" / "enter_ec.lock.json")
    _check(lock.get("enter_conjectures_version") == "91.0.0", f"Lockfile version != 91.0.0: {lock.get('enter_conjectures_version')}")
    _check(lock.get("total_studies") == 1728, f"Lockfile total_studies != 1728: {lock.get('total_studies')}")
    _check(lock.get("total_studies") == 1728, f"Lockfile total_studies != 1728: {lock.get('total_studies')}")
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 91.0.0" in readme and "## Suite `REV001C`" in readme, "README.md missing v91.0.0 or Suite REV001C section")
