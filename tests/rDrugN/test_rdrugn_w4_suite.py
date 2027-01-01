"""Dual-mode (-O safe) verification tests for Suite rDrugN Wave-4 (rDrugN041-rDrugN052, 53-Study Unified Atlas, DRIFT-117)."""

from __future__ import annotations

import ast
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = REPO_ROOT / "results" / "rDrugN"
STUDIES_DIR = RES_DIR / "studies"
FIG_DIR = RES_DIR / "figures"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def test_01_w4_all_12_new_studies_strict_json():
    for i in range(41, 53):
        sid = f"rDrugN{i:03d}"
        sp = STUDIES_DIR / f"{sid}.json"
        _check(sp.is_file(), f"Missing W4 study JSON: {sid}.json")
        d = json.loads(sp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(d.get("study_id") == sid, f"study_id mismatch in {sid}.json")
        _check(d.get("rigor_tier") == "S1_GOLD", f"{sid} rigor_tier != S1_GOLD")
        pkgs = d.get("enter_genomics_packages") or []
        _check(len(pkgs) >= 1, f"{sid} missing enter_genomics_packages")


def test_02_w4_figures_sqlite_kg_and_53study_bundle():
    for i in range(1, 13):
        pngs = list(FIG_DIR.glob(f"Fig{i:02d}_rDrugN0{40+i}_*.png"))
        svgs = list(FIG_DIR.glob(f"Fig{i:02d}_rDrugN0{40+i}_*.svg"))
        _check(len(pngs) == 1 and len(svgs) == 1, f"Missing Fig{i:02d} PNG/SVG pair")

    db_p = RES_DIR / "enter_kg_rdrugn.sqlite"
    _check(db_p.is_file() and db_p.stat().st_size > 10000, "Missing or empty enter_kg_rdrugn.sqlite")
    con = sqlite3.connect(str(db_p))
    try:
        tables = [r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
        _check(len(tables) > 0, "enter_kg_rdrugn.sqlite has no tables")
    finally:
        con.close()

    bundle = json.loads((RES_DIR / "cgr_v2_rdrugn_53study_bundle.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(isinstance(bundle, dict) and len(bundle) > 0, "Empty cgr_v2_rdrugn_53study_bundle.json")


def test_03_w4_src_rdrugn4_suite_zero_asserts_zero_path_leaks():
    pkg_dir = REPO_ROOT / "src" / "rdrugn4_suite"
    _check(pkg_dir.is_dir(), "Missing src/rdrugn4_suite/")
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 modules in src/rdrugn4_suite/, got {len(py_files)}")
    forbidden = ["/working_dir/", "/tmp/", "/content/", "drive/MyDrive", "file:///"]
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        ba = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(ba) == 0, f"Bare asserts in {pyf.name}: {ba}")
        for tok in forbidden:
            _check(tok not in txt, f"Path leak {tok!r} in {pyf.name}")


def test_04_w4_claims_manifest_and_decoupled_grader_53_studies():
    claims = [json.loads(ln, parse_constant=_reject_constant) for ln in (RES_DIR / "rDrugN_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(claims) == 97, f"Expected 97 unified claims, got {len(claims)}")

    m = json.loads((RES_DIR / "SHA256_MANIFEST_rDrugN_W4.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(m.get("file_count") == 245, f"Expected 245 sealed files, got {m.get('file_count')}")

    fg = json.loads((REPO_ROOT / "results" / "grader" / "finding_grades_all_11743_studies.json").read_text(encoding="utf-8"))
    rows_fg = fg["findings"] if isinstance(fg, dict) and "findings" in fg else fg
    rd_fg = [r for r in rows_fg if r.get("suite") == "rDrugN"]
    _check(len(rd_fg) == 53, f"Expected 53 graded rDrugN studies, got {len(rd_fg)}")
    _check(Counter(r["finding_tier"] for r in rd_fg) == Counter({"A+": 48, "D": 5}), "Unexpected rDrugN finding tiers")
    r045 = [r for r in rd_fg if r["study_id"] == "rDrugN045"]
    _check(len(r045) == 1 and r045[0]["finding_tier"] == "D", "Expected rDrugN045 grounded as Tier D")
