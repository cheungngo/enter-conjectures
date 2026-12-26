#!/usr/bin/env python3
"""
Dual-Mode Governance & Scientific Integrity Verification Suite for rDrugN_R2 (rDrugN021-rDrugN028).
Safe under both `python3 -m pytest` and `python3 -O -m pytest` (uses explicit exceptions, never bare assert).
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
ROOT_OUT = Path(os.environ.get("RDRUGN_RESULTS_DIR", str(REPO_ROOT / "results" / "rDrugN")))
SRC_DIR = REPO_ROOT / "src" / "rdrugn2_suite"

_ENTER_GENOMICS_AVAILABLE = importlib.util.find_spec("enter_core") is not None


def _fail_if(cond: bool, msg: str) -> None:
    if cond:
        raise RuntimeError(msg)


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


@pytest.mark.skipif(not _ENTER_GENOMICS_AVAILABLE, reason="Optional enter-genomics packages not installed in standalone repo environment")
def test_01_all_11_enter_genomics_packages_wired_and_bar_zero() -> None:
    from rdrugn2_suite.core_data import wire_all_11_enter_genomics

    eg = wire_all_11_enter_genomics()
    _fail_if(len(eg) != 11, f"Expected 11 enter-genomics packages, got {len(eg)}")
    for k, mod in eg.items():
        _fail_if(getattr(mod, "BAR_INCREMENT", None) != 0, f"{k} BAR_INCREMENT != 0")


def test_02_all_8_studies_completed_s1_gold() -> None:
    ms = json.loads((ROOT_OUT / "rDrugN_R2_Master_Summary.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _fail_if(ms["n_studies_completed"] != 8, "Expected 8 completed studies")
    _fail_if(ms["public_data_only"] is not True, "PUBLIC_DATA_ONLY must be True")
    _fail_if(ms["missing_as_zero"] is not False, "MISSING_AS_ZERO must be False")
    _fail_if(ms["bar_increment"] != 0, "BAR_INCREMENT must be 0")
    _fail_if(ms["n_enter_genomics_packages_applied"] != 11, "All 11 enter-genomics packages must be applied")
    for idx in range(21, 29):
        sid = f"rDrugN0{idx}"
        p = ROOT_OUT / "studies" / f"{sid}.json"
        _fail_if(not p.exists(), f"Missing {sid}.json")
        st = json.loads(p.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _fail_if(st["rigor_tier"] != "S1_GOLD", f"{sid} not S1_GOLD")
        _fail_if(st["bar_increment"] != 0, f"{sid} bar_increment != 0")


def test_03_strict_rfc8259_json_no_nan_or_inf() -> None:
    for p in ROOT_OUT.rglob("*.json"):
        raw = p.read_text(encoding="utf-8")
        json.loads(raw, parse_constant=_reject_constant)


def test_04_inv001_no_unscreened_htr2b_promoted_in_rdrugn024() -> None:
    df = pd.read_csv(ROOT_OUT / "tables" / "rDrugN024_080JvG_ki_twas_drug_rankings.csv")
    unscreened = df[df["safety_screen_status"].astype(str).str.startswith("bot_MISS")]
    _fail_if(len(unscreened) == 0, "Expected explicit bot_MISS quarantine for unscreened HTR2B compounds")
    _fail_if(unscreened["therapeutic_index_weighted"].notna().any(), "Unscreened HTR2B drug leaked into TI ranking")


def test_05_vpvnp_bridge0_hyprcoloc_pure_null_guard() -> None:
    s27 = json.loads((ROOT_OUT / "studies" / "rDrugN027.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _fail_if(float(s27["vpvnp_bridge0_null_hyprcoloc_pp"]) >= 0.05, "VPVNP-Bridge-0 pure-null HyPrColoc failed")


def test_06_shield_inv028_adr005_prs_quarantine() -> None:
    s28 = json.loads((ROOT_OUT / "studies" / "rDrugN028.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _fail_if("ADR-005" not in s28["quarantine_notice"], "ADR-005 quarantine missing on rDrugN028")
    _fail_if(s28["presynaptic_transport_prs_snps"] < 10, "Insufficient presynaptic PRS SNPs")


def test_07_enter_conjectures_connections_no_collisions_and_valid_kis2() -> None:
    lines = (ROOT_OUT / "rdrugn2_connections.jsonl").read_text(encoding="utf-8").strip().splitlines()
    _fail_if(len(lines) != 8, f"Expected 8 CONN-RDN edges, got {len(lines)}")
    ids = set()
    for l in lines:
        obj = json.loads(l, parse_constant=_reject_constant)
        cid = obj["connection_id"]
        _fail_if(cid in ids, f"Duplicate connection_id {cid}")
        ids.add(cid)
        prob = float(obj["kis2_calibrated_prob"])
        _fail_if(not (0.0 < prob < 1.0), f"Invalid KIS 2.0 probability {prob}")


def test_08_all_16_r2_publication_figures_non_empty() -> None:
    fig_dir = ROOT_OUT / "figures"
    pngs = sorted(fig_dir.glob("Fig0*_rDrugN02[1-8]_*.png"))
    svgs = sorted(fig_dir.glob("Fig0*_rDrugN02[1-8]_*.svg"))
    _fail_if(len(pngs) != 8 or len(svgs) != 8, f"Expected 8 PNG + 8 SVG R2 figures, got {len(pngs)} PNG, {len(svgs)} SVG")
    for p in pngs + svgs:
        _fail_if(p.stat().st_size < 15000, f"Figure too small: {p.name}")


def test_09_sha256_manifest_integrity() -> None:
    man = json.loads((ROOT_OUT / "ENTER_SHA256_MANIFEST.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _fail_if(man["schema"] != "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    sha_map = man["sha256_by_path"]
    _fail_if(len(sha_map) < 130, f"Expected >= 130 sealed files (R1+R2), got {len(sha_map)}")
    for rel, expected in sha_map.items():
        fp = ROOT_OUT / rel
        _fail_if(not fp.exists(), f"Manifest file missing: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _fail_if(actual != expected, f"SHA-256 mismatch on {rel}")


@pytest.mark.skipif(not _ENTER_GENOMICS_AVAILABLE, reason="Optional enter-genomics packages not installed in standalone repo environment")
def test_10_zero_silent_coercion_ast_lint() -> None:
    from rdrugn2_suite.core_data import wire_all_11_enter_genomics

    eg = wire_all_11_enter_genomics()
    scanner = eg["enter_twas"].scan_file_for_silent_coercions
    for pyf in sorted(SRC_DIR.glob("*.py")):
        findings = scanner(pyf)
        if findings:
            raise RuntimeError(f"Silent coercion AST violation in {pyf.name}: {findings}")
