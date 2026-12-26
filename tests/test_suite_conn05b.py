"""Dual-mode (python3 & python3 -O) verification tests for Suite CONN05B (v98.0.0, DRIFT-92)."""
from __future__ import annotations

import ast
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES_DIR = REPO / "results" / "CONN05B"
PKG_DIR = REPO / "src" / "enter_conjectures" / "suite_conn05b"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_conn05b_01_all_9_studies_strict_rfc8259() -> None:
    studies = sorted((RES_DIR / "studies").glob("CONN05Bv*.json"))
    _check(len(studies) == 9, f"Expected 9 study JSONs, got {len(studies)}")
    for sp in studies:
        data = json.loads(
            sp.read_text(encoding="utf-8"),
            parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant {c} in {sp.name}")),
        )
        _check(isinstance(data, dict), f"Study JSON not object: {sp.name}")


def test_conn05b_02_dual_schema_manifest_and_cli() -> None:
    mf_p = RES_DIR / "SHA256_MANIFEST_CONN05B.json"
    _check(mf_p.is_file(), "Missing SHA256_MANIFEST_CONN05B.json")
    mf = json.loads(mf_p.read_text(encoding="utf-8"))
    _check(mf.get("manifest_schema") == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(len(mf.get("entries", [])) == 45, f"Expected 45 entries, got {len(mf.get('entries', []))}")
    _check(len(mf.get("files", {})) == 45, "Dual-schema files dict mismatch")
    proc = subprocess.run(
        [sys.executable, str(REPO / "studies" / "CONN05B_run_suite.py"), "--verify"],
        capture_output=True,
        text=True,
        check=False,
    )
    _check(proc.returncode == 0, f"CLI --verify failed: {proc.stderr}")


def test_conn05b_03_zero_bare_asserts_and_forbidden_paths() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 5, f"Expected 5 package files, got {len(py_files)}")
    forb = re.compile(r"/content/|/working_dir/|/tmp/conn05b|/root/|/home/spark")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src)
        asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(asserts) == 0, f"Bare assert found in {pf.name}: {asserts}")
        _check(forb.search(src) is None, f"Forbidden path found in {pf.name}")


def test_conn05b_04_figures_tables_claims_kg() -> None:
    pngs = sorted((RES_DIR / "figures").glob("Fig*.png"))
    svgs = sorted((RES_DIR / "figures").glob("Fig*.svg"))
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG+SVG pairs, got {len(pngs)}/{len(svgs)}")
    csvs = sorted((RES_DIR / "tables").glob("CONN05B*.csv"))
    _check(len(csvs) == 9, f"Expected 9 CSV tables, got {len(csvs)}")
    claims = [json.loads(l) for l in (RES_DIR / "CONN05B_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    _check(len(claims) == 8, f"Expected 8 claims, got {len(claims)}")
    _check((RES_DIR / "CONN05B_SexBioenergetics_Vascular_KG.graphml").is_file(), "Missing GraphML KG")


def test_conn05b_05_notebook_docs_and_grader_integration() -> None:
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    _check(ec.__version__ == "113.0.0", f"Expected v98.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.97.0", f"Expected grader v2.82.0, got {ecg.__version__}")
    nb_txt = (REPO / "notebooks" / "Programme_CONN05B_9Studies.ipynb").read_text(encoding="utf-8")
    _check("/tmp/conn05b" not in nb_txt, "Hardcoded /tmp/conn05b in notebook")
    _check((REPO / "docs" / "Suite_CONN05B_Master_Summary.md").is_file(), "Missing master summary doc")
    _check((REPO / "docs" / "AUDIT_CONN05B_v98.md").is_file(), "Missing audit doc")
    sg = json.loads((REPO / "results" / "grader" / "study_grades_1924.json").read_text(encoding="utf-8"))
    c5b = [s for s in sg["studies"] if s["suite"] == "CONN05B"]
    _check(len(c5b) == 9, f"Expected 9 graded CONN05B studies, got {len(c5b)}")
