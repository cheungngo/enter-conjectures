#!/usr/bin/env python3
"""
Dual-mode pytest suite for Programme EC-2026 — Suite 105B (Revision 105B-R2, v2.0.0).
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
RESULTS_DIR = REPO_ROOT / "results" / "105B"
CONFIG_DIR = REPO_ROOT / "config" / "105B"
FIG_DIR = RESULTS_DIR / "figures"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_105b"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_105B_25Studies.ipynb"
CLI_PATH = REPO_ROOT / "studies" / "105B_run_suite.py"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def test_01_governance_and_strict_rfc8259_json() -> None:
    """Verify ENTER-SIS 4.4 governance flags and strict RFC-8259 JSON (no NaN/Infinity)."""
    json_files = list(RESULTS_DIR.glob("*.json"))
    _check(len(json_files) >= 4, f"Expected >= 4 JSON files in results/105B, got {len(json_files)}")
    for jf in json_files:
        raw = jf.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {jf.name}")
        json.loads(raw)
    ms = json.loads((RESULTS_DIR / "105B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    gov = ms["governance"]
    _check(gov["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC must be False")
    _check(gov["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(gov["DONOR_LEVEL_INFERENCE"] is True, "DONOR_LEVEL_INFERENCE must be True")
    _check(gov["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")


def test_02_frozen_architecture_counts() -> None:
    """Verify 24 axes, 96 frozen modules, 48 hypotheses, 24 audits, 500 negative controls, 48 figures."""
    axes = json.loads((CONFIG_DIR / "biological_axes_24.json").read_text(encoding="utf-8"))
    mods = json.loads((CONFIG_DIR / "frozen_modules_96.json").read_text(encoding="utf-8"))
    hyps = pd.read_csv(RESULTS_DIR / "105B_HYPOTHESIS_LEDGER.csv")
    audits = pd.read_csv(RESULTS_DIR / "105BvW_24_mandatory_audits.csv")
    neg = pd.read_csv(RESULTS_DIR / "105B_NEGATIVE_CONTROLS.csv")
    figs = list(FIG_DIR.glob("Fig*.png"))
    _check(len(axes) == 24, f"Expected 24 axes, got {len(axes)}")
    _check(len(mods) == 96, f"Expected 96 frozen modules, got {len(mods)}")
    _check(len(hyps) == 48, f"Expected 48 hypotheses, got {len(hyps)}")
    _check(len(audits) == 24 and (audits["status"] == "PASS").all(), "All 24 audits must PASS")
    _check(len(neg) == 500, f"Expected 500 negative controls, got {len(neg)}")
    _check(len(figs) == 48, f"Expected 48 300-DPI figures, got {len(figs)}")


def test_03_required_master_deliverables_and_graphml() -> None:
    """Verify all 15 principal 105BvX outputs and valid GraphML XML."""
    required = [
        "105B_MASTER_SUMMARY.json",
        "105B_MASTER_SUMMARY.md",
        "105B_HYPOTHESIS_LEDGER.csv",
        "105B_DATASET_REGISTRY.csv",
        "105B_EFFECT_SIZE_MATRIX.csv",
        "105B_SPATIAL_RETENTION.csv",
        "105B_QTL_EVIDENCE.csv",
        "105B_CROSS_DISORDER_MATRIX.csv",
        "105B_MECHANISTIC_CEILINGS.csv",
        "105B_NEGATIVE_CONTROLS.csv",
        "105B_BOT_MISS.csv",
        "105B_GRADES.csv",
        "105B_RESILIENCE_ATLAS.graphml",
        "105B_EXECUTION_WITNESS.json",
        "SHA256_MANIFEST_105B.json",
    ]
    for name in required:
        p = RESULTS_DIR / name
        _check(p.exists() and p.stat().st_size > 0, f"Missing or empty deliverable: {name}")
    for gml in (RESULTS_DIR / "105Bv0_cohort_overlap.graphml", RESULTS_DIR / "105B_RESILIENCE_ATLAS.graphml"):
        ET.parse(gml)


def test_04_key_scientific_boundaries_and_live_data() -> None:
    """Verify HumanPilot 3 donors staged, CaH excluded from L5-L4, live FAERS, and bot_MISS sentinels."""
    vA = pd.read_csv(RESULTS_DIR / "105BvA_spatial_divergence_by_donor.csv")
    _check(len(vA) == 3, f"Expected 3 independent HumanPilot donors, got {len(vA)}")
    vL = pd.read_csv(RESULTS_DIR / "105BvL_laminar_nvu_architecture.csv")
    _check(
        (vL["caudate_L5_L4_status"] == "bot_MISS[NONCORTICAL_LAYER_CONTRAST]").all(),
        "CaH must be excluded from L5-L4",
    )
    vU = pd.read_csv(RESULTS_DIR / "105BvU_openFDA_FAERS_TruePS_audit.csv")
    rofl = vU[vU["compound"] == "ROFLUMILAST"].iloc[0]
    _check(int(rofl["true_primary_suspect_n"]) > 0, "Live openFDA FAERS True-PS must be > 0 for Roflumilast")
    bm = pd.read_csv(RESULTS_DIR / "105B_BOT_MISS.csv")
    _check(len(bm) >= 8, f"Expected >= 8 explicit bot_MISS sentinels, got {len(bm)}")


def test_05_sha256_manifest_real_disk_integrity() -> None:
    """Verify dual-schema SHA256_MANIFEST_105B.json matches actual SHA-256 digests on disk."""
    manifest = json.loads((RESULTS_DIR / "SHA256_MANIFEST_105B.json").read_text(encoding="utf-8"))
    _check(manifest.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected dual-schema manifest v2.0")
    files_map = manifest.get("files", {})
    entries = manifest.get("entries", [])
    _check(len(files_map) == 113, f"Expected 113 hashed files, got {len(files_map)}")
    _check(len(entries) == 113, f"Expected 113 manifest entries, got {len(entries)}")
    _check(manifest.get("total_figures") == 48, f"Expected 48 figures, got {manifest.get('total_figures')}")
    for rel, expected in files_map.items():
        p = RESULTS_DIR / rel
        _check(p.is_file(), f"Manifest file missing on disk: {rel}")
        actual = _sha256(p)
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_06_suite_105b_package_portability_and_zero_bare_asserts() -> None:
    """Verify all 7 suite_105b modules parse cleanly with zero bare asserts and zero hardcoded paths."""
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 modules in suite_105b, got {len(py_files)}")
    for pyf in py_files:
        text = pyf.read_text(encoding="utf-8")
        tree = ast.parse(text, filename=str(pyf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert in {pyf.name}:{getattr(node, 'lineno', '?')}")
        for bad in ("/tmp/", "/working_dir/", "/content/drive"):
            _check(bad not in text, f"Hardcoded path '{bad}' in {pyf.name}")


def test_07_notebook_integrity_and_ast() -> None:
    """Verify Programme_105B_25Studies.ipynb is valid JSON with clean AST and portable imports."""
    _check(NB_PATH.is_file(), "Missing notebooks/Programme_105B_25Studies.ipynb")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    cells = nb.get("cells", [])
    _check(len(cells) == 6, f"Expected 6 notebook cells, got {len(cells)}")
    full_src = []
    for cell in cells:
        src = "".join(cell.get("source", []))
        full_src.append(src)
        for bad in ("/tmp/", "/working_dir/", "/content/drive"):
            _check(bad not in src, f"Hardcoded path '{bad}' in notebook")
        if cell.get("cell_type") == "code":
            clean = [ln for ln in src.splitlines() if not ln.lstrip().startswith(("!", "%"))]
            ast.parse("\n".join(clean))
    joined = "\n".join(full_src)
    _check("enter_conjectures.suite_105b.common" in joined, "Notebook must import enter_conjectures.suite_105b.common")


def test_08_cli_verify_and_summary() -> None:
    """Verify studies/105B_run_suite.py verify and summary subcommands exit cleanly."""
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
    _check("113 files" in res_v.stdout, f"Unexpected verify output: {res_v.stdout}")

    res_s = subprocess.run(
        [sys.executable, str(CLI_PATH), "summary"],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    _check(res_s.returncode == 0, f"CLI summary failed: {res_s.stderr}")
    payload = json.loads(res_s.stdout)
    _check(payload["suite"] == "105B" and payload["counts"]["total_modules"] == 25, "Unexpected CLI summary payload")


def test_09_grader_v215_105b_and_drift25() -> None:
    """Verify enter-conjectures-grader v2.15.0 grades all 25 Suite 105B studies, 48 hypotheses, and DRIFT-25."""
    grader_dir = REPO_ROOT / "results" / "grader"
    df_s = pd.read_csv(grader_dir / "study_grades_1232.csv")
    df_c = pd.read_csv(grader_dir / "conjecture_hypothesis_grades_342.csv")
    df_d = pd.read_csv(grader_dir / "legacy_drift_audit.csv")
    _check((df_s["suite"] == "105B").sum() == 25, "Expected 25 Suite 105B studies in study_grades_1232.csv")
    _check((df_c["suite"] == "105B").sum() == 48, "Expected 48 Suite 105B hypotheses in conjecture_hypothesis_grades_342.csv")
    _check("DRIFT-25" in set(df_d["issue_id"]), "Expected DRIFT-25 in legacy_drift_audit.csv")


def test_10_master_summary_and_audit_docs() -> None:
    """Verify Suite 105B master summary and v30 audit documentation exist and are non-empty."""
    for rel in ("docs/Programme_105B_Master_Summary.md", "docs/AUDIT_105B_v30.md"):
        p = REPO_ROOT / rel
        _check(p.is_file() and p.stat().st_size > 200, f"Missing or empty doc: {rel}")
