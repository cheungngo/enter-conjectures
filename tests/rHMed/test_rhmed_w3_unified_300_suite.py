"""Dual-mode (-O safe) verification tests for Suite rHMed Wave-3 Unified 300 (rHMed001-rHMed300, v3.0.0, DRIFT-116)."""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = REPO_ROOT / "results" / "rHMed"
STUDIES_DIR = RES_DIR / "studies"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def test_01_w3_all_300_studies_strict_json_and_governance():
    files = sorted(p.name for p in STUDIES_DIR.glob("rHMed*.json"))
    _check(len(files) == 300, f"Expected 300 study JSONs, got {len(files)}")
    for i in range(1, 301):
        sid = f"rHMed{i:03d}"
        d = json.loads((STUDIES_DIR / f"{sid}.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(d.get("study_id") == sid, f"{sid} study_id mismatch: {d.get('study_id')}")
        _check(d.get("public_data_only") is True, f"{sid} public_data_only not True")
        _check(d.get("missing_as_zero") is False, f"{sid} missing_as_zero not False")
        _check(d.get("bar_increment") == 0, f"{sid} bar_increment != 0")
        pkgs = d.get("enter_genomics_packages_invoked") or d.get("packages_invoked") or []
        _check(len(pkgs) == 11, f"{sid} expected 11 enter-genomics packages, got {len(pkgs)}")


def test_02_w3_master_table_and_coloc_distribution():
    csv_p = RES_DIR / "rHMed_Unified_001_300_master_table.csv"
    _check(csv_p.is_file(), "Missing rHMed_Unified_001_300_master_table.csv")
    with csv_p.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 300, f"Expected 300 master rows, got {len(rows)}")
    bot_ids = [r["study_id"] for r in rows if r["coloc_pph4"] == "bot_MISS"]
    _check(bot_ids == ["rHMed255"], f"Expected only rHMed255 bot_MISS, got {bot_ids}")


def test_03_w3_figures_and_sqlite_kg():
    w2_figs = sorted((RES_DIR / "figures_w2_r2").glob("*.png"))
    w3_figs = sorted((RES_DIR / "figures_w3").glob("*.png"))
    _check(len(w2_figs) == 8, f"Expected 8 W2-R2 figures, got {len(w2_figs)}")
    _check(len(w3_figs) == 8, f"Expected 8 W3 figures, got {len(w3_figs)}")
    kg_db = RES_DIR / "rHMed_Unified_300_KG_W3.sqlite"
    _check(kg_db.is_file() and kg_db.stat().st_size > 10000, "Missing or empty rHMed_Unified_300_KG_W3.sqlite")
    con = sqlite3.connect(str(kg_db))
    try:
        tables = [r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
        _check(len(tables) > 0, "SQLite KG has no tables")
    finally:
        con.close()


def test_04_w3_quad_aliased_merkle_manifest_and_300_claims():
    claims_p = RES_DIR / "rHMed_enter_connections_claims.jsonl"
    rows = [json.loads(ln, parse_constant=_reject_constant) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(rows) == 300, f"Expected 300 claims, got {len(rows)}")
    for mname in ("ENTER_SHA256_MANIFEST.json", "SHA256_MANIFEST_rHMed.json", "SHA256_MANIFEST_rHMed_W3.json", "sha256_manifest.json"):
        mp = RES_DIR / mname
        _check(mp.is_file(), f"Missing manifest {mname}")
        m = json.loads(mp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Bad schema in {mname}")
        _check(len(m["sha256_by_path"]) == 365, f"Expected 365 entries in {mname}, got {len(m['sha256_by_path'])}")
        for rel, exp in m["sha256_by_path"].items():
            actual = hashlib.sha256((RES_DIR / rel).read_bytes()).hexdigest()
            _check(actual == exp, f"SHA-256 mismatch on {rel}")


def test_05_src_suite_rhmed_hardening_zero_asserts_zero_path_leaks():
    pkg_dir = REPO_ROOT / "src" / "suite_rhmed"
    _check(pkg_dir.is_dir(), "Missing src/suite_rhmed/")
    forbidden = ["/working_dir/", "/tmp/rhmed_run", "/content/", "drive/MyDrive", "file:///"]
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 scripts in src/suite_rhmed/, got {len(py_files)}")
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        bare_asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(bare_asserts) == 0, f"Bare asserts in {pyf.name}: {bare_asserts}")
        for tok in forbidden:
            _check(tok not in txt, f"Forbidden path token {tok!r} in {pyf.name}")


def test_06_w3_decoupled_grader_calibration_and_drift_116():
    sg = json.loads((REPO_ROOT / "results" / "grader" / "study_grades_2752.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO_ROOT / "results" / "grader" / "finding_grades_all_2752_studies.json").read_text(encoding="utf-8"))
    rows_sg = sg["studies"] if isinstance(sg, dict) and "studies" in sg else sg
    rows_fg = fg["findings"] if isinstance(fg, dict) and "findings" in fg else fg
    rh_sg = [r for r in rows_sg if r.get("suite") == "rHMed"]
    rh_fg = [r for r in rows_fg if r.get("suite") == "rHMed"]
    _check(len(rh_sg) == 300 and len(rh_fg) == 300, f"Expected 300 rHMed graded studies, got {len(rh_sg)}/{len(rh_fg)}")
    _check(all(r["rigor_tier"] == "S1_GOLD" for r in rh_sg), "Expected 300/300 S1_GOLD")
    tiers = Counter(r["finding_tier"] for r in rh_fg)
    _check(tiers == Counter({"A+": 236, "B": 63, "A": 1}), f"Unexpected decoupled rHMed finding tiers: {dict(tiers)}")
