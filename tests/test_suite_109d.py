"""Dual-mode pytest suite for Programme EC-2026 Suite 109D (109DvA-109DvL, v18.0.0).

Uses explicit pytest.fail(...) checks rather than bare assert statements so all tests
execute identically under both `python3 -m pytest` and `python3 -O -m pytest` (ENTER-SIS 4.4).
"""
from __future__ import annotations

import ast
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_109D = REPO_ROOT / "results" / "109D"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _reject_const(tok: str):
    raise ValueError(f"Non-RFC8259 JSON constant: {tok}")


def test_109d_01_sha256_manifest_and_strict_rfc8259_json() -> None:
    mf_path = RES_109D / "SHA256_MANIFEST_109D.json"
    _check(mf_path.is_file(), "Missing SHA256_MANIFEST_109D.json")
    mf = json.loads(mf_path.read_text(encoding="utf-8"), parse_constant=_reject_const)
    files = mf["files"]
    _check(len(files) == 56, f"Expected 56 sealed files in 109D manifest, got {len(files)}")
    for rel, meta in files.items():
        fp = RES_109D / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == meta["sha256"], f"SHA-256 mismatch for {rel}")
        if rel.endswith(".json"):
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject_const)


def test_109d_02_twelve_studies_and_thirty_ledgers_pass() -> None:
    ev_path = RES_109D / "ledgers" / "109D_MASTER_EVIDENCE_MATRIX.csv"
    with ev_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 12, f"Expected 12 studies in 109D evidence matrix, got {len(rows)}")
    expected_ids = {f"109Dv{chr(ord('A') + i)}" for i in range(12)}
    _check({r["study_id"] for r in rows} == expected_ids, "Mismatch in 109DvA-109DvL IDs")

    led_path = RES_109D / "ledgers" / "109D_30LEDGER_AUDIT.csv"
    with led_path.open("r", encoding="utf-8", newline="") as fh:
        lrows = list(csv.DictReader(fh))
    _check(len(lrows) == 30, f"Expected 30 audit ledgers, got {len(lrows)}")
    for r in lrows:
        status_val = str(r.get("status", r.get("result", ""))).upper()
        _check("PASS" in status_val, f"Non-PASS ledger row: {r}")


def test_109d_03_fix_d3_status_track_and_kich_bot_miss() -> None:
    f_json = json.loads((RES_109D / "study_json" / "109DvF.json").read_text(encoding="utf-8"), parse_constant=_reject_const)
    _check(f_json["status"] == "PARTIAL_LIVE_WITH_BOT_MISS", f"109DvF status must be PARTIAL_LIVE_WITH_BOT_MISS, got {f_json['status']}")

    for sid in ("109DvG", "109DvH", "109DvI", "109DvJ", "109DvK", "109DvL"):
        d = json.loads((RES_109D / "study_json" / f"{sid}.json").read_text(encoding="utf-8"), parse_constant=_reject_const)
        _check(not str(d.get("track", "")).startswith("Track_"), f"Unnormalized snake_case track in {sid}: {d.get('track')}")

    ox_path = RES_109D / "tables" / "109DvC_renal_oxphos_discordance.csv"
    with ox_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    kich_rows = [r for r in rows if r["cancer"] == "KICH"]
    _check(len(kich_rows) == 4, f"Expected 4 KICH rows, got {len(kich_rows)}")
    for r in kich_rows:
        _check(r.get("contrast_status") == "bot_MISS[SINGLE_GENOMIC_SAMPLE_N1]", f"Missing KICH bot_MISS annotation: {r}")
        _check(r.get("zero_imputed") == "False", f"zero_imputed must be False: {r}")


def test_109d_04_thirty_six_conjectures_and_eleven_bot_miss() -> None:
    with (RES_109D / "ledgers" / "109D_CONJECTURE_LEDGER.csv").open("r", encoding="utf-8", newline="") as fh:
        crows = list(csv.DictReader(fh))
    _check(len(crows) == 36, f"Expected 36 conjectures in 109D, got {len(crows)}")

    with (RES_109D / "ledgers" / "109D_BOT_MISS_REGISTRY.csv").open("r", encoding="utf-8", newline="") as fh:
        brows = list(csv.DictReader(fh))
    _check(len(brows) == 11, f"Expected 11 bot_MISS records in 109D, got {len(brows)}")


def test_109d_05_eight_figures_exist_and_nonempty() -> None:
    figs = sorted((RES_109D / "figures").glob("*.png"))
    _check(len(figs) == 8, f"Expected 8 PNG figures in 109D, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10_000, f"Figure too small: {f.name}")


def test_109d_06_package_clean_portability_and_imports() -> None:
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_109d"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 8, f"Expected 8 suite_109d modules, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ("/content/drive", "MyDrive", "/working_dir/", "/tmp/"):
            _check(bad not in txt, f"Hardcoded path '{bad}' found in {p.name}")
    import enter_conjectures.suite_109d.core_109d as core_109d
    _check(hasattr(core_109d, "Paths109D"), "Paths109D missing from core_109d")


def test_109d_07_portable_notebook_valid_json_and_ast() -> None:
    nb_path = REPO_ROOT / "notebooks" / "Programme_109D_12Studies_v2.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_109D_12Studies_v2.ipynb")
    raw = nb_path.read_text(encoding="utf-8")
    nb = json.loads(raw, parse_constant=_reject_const)
    for bad in ("/content/drive", "MyDrive", "/working_dir/", "/tmp/"):
        _check(bad not in raw, f"Hardcoded path '{bad}' in 109D notebook")
    for c in nb.get("cells", []):
        if c.get("cell_type") == "code":
            ast.parse("".join(c.get("source", [])))


def test_109d_08_cli_summary_and_verify_smoke() -> None:
    cli = REPO_ROOT / "studies" / "109D_run_suite.py"
    for cmd in ("summary", "verify"):
        proc = subprocess.run([sys.executable, str(cli), cmd], cwd=str(REPO_ROOT), capture_output=True, text=True)
        _check(proc.returncode == 0, f"109D_run_suite.py {cmd} failed: {proc.stderr}")
