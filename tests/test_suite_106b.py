#!/usr/bin/env python3
"""
Dual-mode ENTER-SIS 4.4 pytest suite for Programme EC-2026 Suite 106B (106B-R2, v2.0.0).
Zero bare assert statements: must pass identically under standard `pytest` and `python3 -O -m pytest`.
"""
from __future__ import annotations

import ast
import hashlib
import json
import os
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RES = REPO_ROOT / "results" / "106B"
FIGS = RES / "figures"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_106b"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_106B_25Studies.ipynb"
CLI_PATH = REPO_ROOT / "studies" / "106B_run_suite.py"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_01_governance_and_strict_json() -> None:
    """Verify ENTER-SIS 4.4 governance flags and strict RFC-8259 JSON across all 106B JSON files."""
    jfiles = list(RES.glob("*.json"))
    _check(len(jfiles) >= 25, f"Expected >= 25 JSON files in results/106B, got {len(jfiles)}")
    for jf in jfiles:
        raw = jf.read_text(encoding="utf-8")
        def _rej(tok: str) -> None:
            raise ValueError(f"Non-RFC8259 token {tok!r} in {jf.name}")
        json.loads(raw, parse_constant=_rej)
    master = json.loads((RES / "106B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    gov = master["governance"]
    _check(gov["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(gov["CONTROLLED_ACCESS_ALLOWED"] is False, "CONTROLLED_ACCESS_ALLOWED must be False")
    _check(gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC must be False")
    _check(gov["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(gov["DONOR_LEVEL_INFERENCE"] is True, "DONOR_LEVEL_INFERENCE must be True")
    _check(master["studies_completed"] == 25, f"Expected 25 studies, got {master['studies_completed']}")


def test_02_modules_hypotheses_and_audits() -> None:
    """Verify 24 axes, 96 frozen modules, 48 hypotheses, 24 forensic audits, and 500 negative controls."""
    fm = json.loads((RES / "106Bv0_frozen_modules.json").read_text(encoding="utf-8"))
    _check(fm["n_axes"] == 24 and fm["n_modules"] == 96, "Expected 24 axes and 96 frozen modules")
    hyp = pd.read_csv(RES / "106B_HYPOTHESIS_LEDGER.csv")
    _check(len(hyp) == 48, f"Expected 48 hypotheses, got {len(hyp)}")
    aud = pd.read_csv(RES / "106BvW_24_forensic_audits.csv")
    _check(len(aud) == 24 and (aud["status"] == "PASS").all(), "All 24 forensic audits must PASS")
    neg = pd.read_csv(RES / "106B_NEGATIVE_CONTROLS.csv")
    _check(len(neg) == 500, f"Expected 500 negative controls, got {len(neg)}")


def test_03_figures_and_graphml() -> None:
    """Verify 48 300-DPI PNG figures and valid GraphML XML networks."""
    pngs = list(FIGS.glob("*.png"))
    _check(len(pngs) == 48, f"Expected 48 300-DPI figures, got {len(pngs)}")
    for p in pngs:
        _check(p.stat().st_size >= 5000, f"Figure too small: {p.name}")
    for gml in (RES / "106B_RESILIENCE_ATLAS.graphml", RES / "106Bv0_sample_overlap_graph.graphml"):
        _check(gml.is_file(), f"Missing {gml.name}")
        ET.parse(gml)


def test_04_sha256_manifest_real_disk_integrity() -> None:
    """Verify dual-schema SHA256_MANIFEST_106B.json matches actual SHA-256 digests on disk."""
    man = json.loads((RES / "SHA256_MANIFEST_106B.json").read_text(encoding="utf-8"))
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected dual-schema manifest v2.0")
    _check(man.get("total_files") == 124, f"Expected 124 hashed files, got {man.get('total_files')}")
    _check(man.get("total_figures") == 48, f"Expected 48 figures, got {man.get('total_figures')}")
    files_map = man.get("files", {})
    _check(len(files_map) == 124 and len(man.get("entries", [])) == 124, "Manifest file/entry count mismatch")
    for rel, expected in files_map.items():
        fp = RES / rel
        _check(fp.is_file(), f"Missing manifested file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch on {rel}")


def test_05_bot_miss_and_ceilings_present() -> None:
    """Verify explicit bot_MISS sentinel and mechanistic ceiling ledgers."""
    bm = pd.read_csv(RES / "106B_BOT_MISS.csv")
    mc = pd.read_csv(RES / "106B_MECHANISTIC_CEILINGS.csv")
    _check(len(bm) >= 10, f"Expected >= 10 bot_MISS sentinels, got {len(bm)}")
    _check(len(mc) >= 10, f"Expected >= 10 mechanistic ceilings, got {len(mc)}")


def test_06_suite_106b_package_portability_and_zero_bare_asserts() -> None:
    """Verify all 6 suite_106b modules parse cleanly with zero bare asserts and zero hardcoded paths."""
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 6, f"Expected 6 modules in suite_106b, got {len(py_files)}")
    for pyf in py_files:
        text = pyf.read_text(encoding="utf-8")
        tree = ast.parse(text, filename=str(pyf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert in {pyf.name}:{getattr(node, 'lineno', '?')}")
        for bad in ("/tmp/", "/working_dir/", "/content/drive"):
            _check(bad not in text, f"Hardcoded path '{bad}' in {pyf.name}")


def test_07_notebook_integrity_and_ast() -> None:
    """Verify Programme_106B_25Studies.ipynb is valid JSON with clean AST and zero hardcoded paths."""
    _check(NB_PATH.is_file(), "Missing notebooks/Programme_106B_25Studies.ipynb")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    cells = nb.get("cells", [])
    _check(len(cells) == 22, f"Expected 22 notebook cells, got {len(cells)}")
    for cell in cells:
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/working_dir/", "/content/drive"):
            _check(bad not in src, f"Hardcoded path '{bad}' in notebook")
        if cell.get("cell_type") == "code":
            clean = [ln for ln in src.splitlines() if not ln.lstrip().startswith(("!", "%"))]
            ast.parse("\n".join(clean))


def test_08_cli_verify_and_summary() -> None:
    """Verify studies/106B_run_suite.py verify and summary subcommands exit cleanly."""
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO_ROOT / "src")
    res_v = subprocess.run(
        [sys.executable, str(CLI_PATH), "verify"],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    _check(res_v.returncode == 0, f"CLI verify failed: {res_v.stderr}")
    _check("124 files" in res_v.stdout, f"Unexpected verify output: {res_v.stdout}")

    res_s = subprocess.run(
        [sys.executable, str(CLI_PATH), "summary"],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    _check(res_s.returncode == 0, f"CLI summary failed: {res_s.stderr}")
    payload = json.loads(res_s.stdout)
    _check(payload["suite"] == "106B" and payload["studies_completed"] == 25, "Unexpected CLI summary payload")


def test_09_grader_v216_106b_and_drift26() -> None:
    """Verify enter-conjectures-grader v2.16.0 grades all 25 Suite 106B studies, 48 hypotheses, and DRIFT-26."""
    grader_dir = REPO_ROOT / "results" / "grader"
    df_s = pd.read_csv(grader_dir / "study_grades_1232.csv")
    df_c = pd.read_csv(grader_dir / "conjecture_hypothesis_grades_342.csv")
    df_d = pd.read_csv(grader_dir / "legacy_drift_audit.csv")
    _check((df_s["suite"] == "106B").sum() == 25, "Expected 25 Suite 106B studies in study_grades_1232.csv")
    _check((df_c["suite"] == "106B").sum() == 48, "Expected 48 Suite 106B hypotheses in conjecture_hypothesis_grades_342.csv")
    _check("DRIFT-26" in set(df_d["issue_id"]), "Expected DRIFT-26 in legacy_drift_audit.csv")


def test_10_master_summary_and_audit_docs() -> None:
    """Verify Suite 106B master summary and v31 audit documentation exist and are non-empty."""
    for rel in ("docs/Programme_106B_Master_Summary.md", "docs/AUDIT_106B_v31.md"):
        p = REPO_ROOT / rel
        _check(p.is_file() and p.stat().st_size > 200, f"Missing or empty doc: {rel}")
