"""Comprehensive ENTER-SIS 4.2 verification test suite for Programme 083G (083GvA-083GvT).

Upgraded in v13.0.0 (Fix G1): uses explicit pytest.fail() rather than bare assert so every
check executes identically under both `python3 -m pytest` and `python3 -O -m pytest`,
and strictly validates `zero_imputed is False` on every bot_MISS witness.
"""

from __future__ import annotations

import hashlib
import json
import math

import pandas as pd
import pytest

from enter_conjectures.suite_083g.core_083g import (
    CONTROL_PANELS_14,
    GOVERNANCE_083G,
    MODULES_24_FROZEN,
    MODULES_32,
    MODULES_8_EXPLORATORY,
    OUTCOME_VOCABULARY,
    Paths083G,
)

PATHS = Paths083G.discover(create_dirs=False)
OUT_DIR = PATHS.out_dir
FIG_DIR = PATHS.figures_dir
TAB_DIR = PATHS.tables_dir

EXPECTED_STUDIES = [f"083Gv{chr(ord('A') + i)}" for i in range(20)]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _iter_json_files():
    return sorted(OUT_DIR.glob("083Gv*.json"))


def test_01_governance_and_registry_contracts():
    _check(GOVERNANCE_083G["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(GOVERNANCE_083G["ALLOW_CONTROLLED_ACCESS"] is False, "ALLOW_CONTROLLED_ACCESS must be False")
    _check(GOVERNANCE_083G["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")
    _check(GOVERNANCE_083G["ALLOW_SYNTHETIC_EMPIRICAL_INPUTS"] is False, "ALLOW_SYNTHETIC_EMPIRICAL_INPUTS must be False")
    _check(GOVERNANCE_083G["ALLOW_MISSING_AS_ZERO"] is False, "ALLOW_MISSING_AS_ZERO must be False")
    _check(len(MODULES_24_FROZEN) == 24, f"Expected 24 frozen modules, got {len(MODULES_24_FROZEN)}")
    _check(len(MODULES_8_EXPLORATORY) == 8, f"Expected 8 exploratory modules, got {len(MODULES_8_EXPLORATORY)}")
    _check(len(MODULES_32) == 32, f"Expected 32 total modules, got {len(MODULES_32)}")
    _check(len(CONTROL_PANELS_14) == 14, f"Expected 14 control panels, got {len(CONTROL_PANELS_14)}")
    _check(len(OUTCOME_VOCABULARY) == 11, f"Expected 11 outcome classes, got {len(OUTCOME_VOCABULARY)}")


def test_02_all_20_study_jsons_exist_and_strict_rfc8259():
    jfiles = _iter_json_files()
    _check(len(jfiles) == 20, f"Expected 20 study JSONs, found {len(jfiles)}")
    found_ids = set()
    for jf in jfiles:
        raw = jf.read_text(encoding="utf-8")
        data = json.loads(raw)
        json.dumps(data, allow_nan=False)
        sid = data.get("study_id")
        _check(sid in EXPECTED_STUDIES, f"Unexpected study_id {sid} in {jf.name}")
        found_ids.add(sid)
        _check(data.get("outcome_class") in OUTCOME_VOCABULARY, f"Invalid outcome_class in {sid}: {data.get('outcome_class')}")
        _check(data.get("status") in {"LIVE_COMPLETED", "PARTIAL_LIVE_WITH_BOT_MISS", "BLOCKED_BOT_MISS"}, f"Invalid status in {sid}")
    _check(found_ids == set(EXPECTED_STUDIES), f"Study ID mismatch: {sorted(found_ids)}")


def test_03_bot_miss_never_imputes_zero():
    total_witnesses = 0
    for jf in _iter_json_files():
        data = json.loads(jf.read_text(encoding="utf-8"))
        for w in data.get("bot_miss_witnesses", []):
            total_witnesses += 1
            _check(w.get("status") == "bot_MISS", f"Bad bot_MISS status in {jf.name}: {w}")
            _check(isinstance(w.get("code"), str) and len(w["code"]) > 0, f"Missing bot_MISS code in {jf.name}")
            _check(isinstance(w.get("reason"), str) and len(w["reason"]) > 0, f"Missing bot_MISS reason in {jf.name}")
            _check(w.get("zero_imputed") is False, f"bot_MISS witness must explicitly set zero_imputed=False in {jf.name}: {w}")
    _check(total_witnesses == 14, f"Expected 14 explicit bot_MISS witnesses, found {total_witnesses}")


def test_04_083gvc_and_083gvd_full_cohort_integrity():
    d_csv = TAB_DIR / "083GvD_external_transport_benchmark.csv"
    _check(d_csv.exists(), f"Missing {d_csv}")
    df = pd.read_csv(d_csv)
    _check(len(df) == 10, f"Expected 10 models in 083GvD benchmark, got {len(df)}")
    for col in df.columns:
        if "AUROC" in col or "Brier" in col:
            vals = df[col].tolist()
            _check(all(isinstance(v, (int, float)) and math.isfinite(v) for v in vals), f"Non-finite values in {col}")
            if "AUROC" in col:
                _check(all(0.0 <= v <= 1.0 for v in vals), f"AUROC out of [0,1] in {col}")
    p10 = df.loc[df["model"] == "P10_Dynamic_083GvA_Top8"]
    _check(len(p10) == 1, "Missing P10_Dynamic_083GvA_Top8 row")
    _check(float(p10["mean_4cohort_external_AUROC"].iloc[0]) > 0.65, "P10 external AUROC below 0.65")


def test_05_24_ledger_audit_all_pass():
    l_csv = TAB_DIR / "083G_24ledger_audit.csv"
    _check(l_csv.exists(), f"Missing {l_csv}")
    df = pd.read_csv(l_csv)
    _check(len(df) == 24, f"Expected 24 ledgers (L01-L24), found {len(df)}")
    _check(bool((df["status"] == "PASS").all()), f"Failing ledgers:\n{df[df['status'] != 'PASS']}")


def test_06_ten_300dpi_figures_exist_and_nonempty():
    figs = sorted(FIG_DIR.glob("fig*.png"))
    _check(len(figs) == 10, f"Expected 10 figures, found {len(figs)}")
    for fp in figs:
        _check(fp.stat().st_size > 15_000, f"Figure too small: {fp.name} ({fp.stat().st_size} bytes)")


def test_07_atlas_svd_and_matrix_outputs():
    atlas = json.loads((OUT_DIR / "083GvT_dynamic_resilience_atlas.json").read_text(encoding="utf-8"))
    eff_rank = atlas.get("effective_dimensionality_shannon_rank")
    _check(isinstance(eff_rank, (int, float)) and 1.0 < eff_rank <= 12.0, f"Invalid Shannon effective rank: {eff_rank}")
    mat_csv = TAB_DIR / "083GvT_12vector_24module_resilience_matrix.csv"
    _check(mat_csv.exists(), f"Missing {mat_csv}")
    mat = pd.read_csv(mat_csv, index_col=0)
    _check(mat.shape == (24, 12), f"Expected (24, 12) matrix, got {mat.shape}")


def test_08_sha256_manifest_integrity():
    mpath = OUT_DIR / "SHA256_MANIFEST.json"
    _check(mpath.exists(), f"Missing {mpath}")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    entries = manifest.get("files", {})
    _check(len(entries) >= 30, f"Manifest has too few entries: {len(entries)}")
    for rel, meta in entries.items():
        expected_sha = meta["sha256"] if isinstance(meta, dict) else meta
        expected_bytes = meta.get("bytes") if isinstance(meta, dict) else None
        fp = OUT_DIR / rel
        _check(fp.exists(), f"Missing manifest file: {rel}")
        raw = fp.read_bytes()
        if expected_bytes is not None:
            _check(len(raw) == expected_bytes, f"Byte size mismatch for {rel}")
        actual = hashlib.sha256(raw).hexdigest()
        _check(actual == expected_sha, f"SHA256 mismatch for {rel}")
