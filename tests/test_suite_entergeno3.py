"""Dual-mode (python3 & python3 -O) verification suite for ENTERGENO3 (61 studies, v19.0.0)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "entergeno3"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _reject_const(tok: str):
    raise ValueError(f"Non-RFC8259 JSON constant: {tok}")


def test_entergeno3_01_master_summary_and_counts() -> None:
    master = json.loads((RES_DIR / "ENTERGENO3_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject_const)
    _check(master["series"] == "ENTERGENO-3", "Series must be ENTERGENO-3")
    _check(master["enter_genomics_version"] == "0.9.0", "Must use enter-genomics 0.9.0")
    _check(master["n_studies_total"] == 61, f"Expected 61 studies, got {master['n_studies_total']}")
    _check(master["n_track_a"] == 13, "Expected 13 Track A studies")
    _check(master["n_track_b"] == 28, "Expected 28 Track B studies")
    _check(master["n_track_c"] == 20, "Expected 20 Track C studies")
    _check(master["public_data_only"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(master["zero_imputed"] is False, "zero_imputed must be False")
    _check(master["bar_increment"] == 0, "BAR_INCREMENT must be 0")
    sfa = master["self_shared_fixture_audit"]
    _check(not sfa["shared_fixture_detected"], "Shared fixture detected in ENTERGENO-3")
    _check(sfa["n_unique_fingerprints"] == 61, "All 61 studies must have distinct fingerprints")


def test_entergeno3_02_all_61_studies_and_witnesses_strict_rfc8259() -> None:
    master = json.loads((RES_DIR / "ENTERGENO3_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject_const)
    for sid in master["study_ids"]:
        _check(sid.endswith("-entergeno"), f"Study ID missing -entergeno suffix: {sid}")
        s_path = RES_DIR / sid / f"{sid}_summary.json"
        w_path = RES_DIR / sid / f"{sid}_witness.json"
        _check(s_path.is_file(), f"Missing summary JSON: {s_path}")
        _check(w_path.is_file(), f"Missing witness JSON: {w_path}")
        s_obj = json.loads(s_path.read_text(encoding="utf-8"), parse_constant=_reject_const)
        w_obj = json.loads(w_path.read_text(encoding="utf-8"), parse_constant=_reject_const)
        json.dumps(s_obj, allow_nan=False)
        json.dumps(w_obj, allow_nan=False)
        _check(s_obj["zero_imputed"] is False, f"zero_imputed violated in {sid}")
        _check(w_obj["schema"] == "ENTER-EXECUTION-WITNESS/1.0", f"Invalid witness schema in {sid}")
        _check(w_obj["reproducibility_maturity"] in {"R5", "R6"}, f"Unexpected maturity in {sid}")


def test_entergeno3_03_sha256_manifest_integrity() -> None:
    manifest = json.loads((RES_DIR / "SHA256_MANIFEST_ENTERGENO3.json").read_text(encoding="utf-8"), parse_constant=_reject_const)
    sha_map = manifest["sha256"]
    _check(len(sha_map) == 129, f"Expected 129 sealed files, got {len(sha_map)}")
    for rel, expected_sha in sha_map.items():
        fp = REPO_ROOT / rel
        _check(fp.is_file(), f"Manifest file missing: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected_sha, f"SHA-256 mismatch for {rel}")


def test_entergeno3_04_four_figures_exist() -> None:
    figs = sorted((RES_DIR / "figures").glob("*.png"))
    _check(len(figs) == 4, f"Expected 4 PNG figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10_000, f"Figure too small: {f.name}")


def test_entergeno3_05_package_portability_and_notebook_ast() -> None:
    runner_p = REPO_ROOT / "src" / "enter_conjectures" / "suite_entergeno3" / "runner.py"
    _check(runner_p.is_file(), "Missing src/enter_conjectures/suite_entergeno3/runner.py")
    txt = runner_p.read_text(encoding="utf-8")
    ast.parse(txt)
    for bad in ("/working_dir/", "/content/drive", "MyDrive"):
        _check(bad not in txt, f"Hardcoded path '{bad}' in suite_entergeno3/runner.py")

    nb_p = REPO_ROOT / "notebooks" / "Programme_EC2026_ENTERGENO3_Upgrades.ipynb"
    _check(nb_p.is_file(), "Missing Programme_EC2026_ENTERGENO3_Upgrades.ipynb")
    nb = json.loads(nb_p.read_text(encoding="utf-8"), parse_constant=_reject_const)
    for c in nb.get("cells", []):
        if c.get("cell_type") == "code":
            cleaned = "\n".join(ln for ln in "".join(c.get("source", [])).splitlines() if not ln.lstrip().startswith(("!", "%")))
            ast.parse(cleaned)


def test_entergeno3_06_cli_summary_and_verify_smoke() -> None:
    cli = REPO_ROOT / "studies" / "entergeno3_run_suite.py"
    for cmd in ("summary", "verify"):
        proc = subprocess.run([sys.executable, str(cli), cmd], cwd=str(REPO_ROOT), capture_output=True, text=True)
        _check(proc.returncode == 0, f"entergeno3_run_suite.py {cmd} failed: {proc.stderr}")
