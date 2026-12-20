"""Automated ENTER-SIS 4.2 & Cryptographic Provenance Verification Suite for Suite 108I (108IvA-108IvT)."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import pandas as pd
import pytest

WORK_ROOT = Path(__file__).resolve().parent.parent
RES_DIR = WORK_ROOT / "results" / "108I"
STUDY_IDS = [f"108Iv{chr(c)}" for c in range(ord("A"), ord("T") + 1)]


def _parse_strict_json(path: Path):
    def _reject_nan(val):
        raise ValueError(f"Non-RFC8259 JSON token found in {path.name}: {val}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_nan)


def test_all_20_study_summaries_exist_and_strict_rfc8259():
    for sid in STUDY_IDS:
        p = RES_DIR / f"{sid}_summary.json"
        assert p.exists(), f"Missing summary JSON: {p}"
        data = _parse_strict_json(p)
        assert data["study_id"] == sid
        assert "verdict" in data and isinstance(data["verdict"], str) and len(data["verdict"]) > 0


def test_master_summary_governance_contract():
    ms = _parse_strict_json(RES_DIR / "108I_MASTER_SUMMARY.json")
    gov = ms["governance"]
    assert gov["PUBLIC_DATA_ONLY"] is True
    assert gov["CONTROLLED_ACCESS_DATA"] is False
    assert gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False
    assert gov["DONOR_LEVEL_INFERENCE"] is True
    assert gov["BAR_INCREMENT"] == 0
    assert gov["STRICT_RFC8259_JSON"] is True
    assert ms["n_studies"] == 20


def test_bot_miss_ledger_integrity():
    bm = _parse_strict_json(RES_DIR / "108I_BOT_MISS_LEDGER.json")
    assert bm["n_bot_miss_boundaries"] == len(bm["boundaries"])
    for item in bm["boundaries"]:
        assert item["status"] == "bot_MISS"
        assert item["zero_imputed"] is False
        assert len(item["code"]) > 3
        assert len(item["reason"]) > 10


def test_sha256_manifest_matches_all_files():
    manifest = _parse_strict_json(RES_DIR / "SHA256_MANIFEST_108I.json")
    assert manifest["n_files"] >= 35
    for entry in manifest["files"]:
        fp = RES_DIR / entry["rel_path"]
        assert fp.exists(), f"Manifest file missing: {entry['rel_path']}"
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert h == entry["sha256"], f"SHA-256 mismatch on {entry['rel_path']}"


def test_six_300dpi_figures_exist_and_nonempty():
    figs = sorted((RES_DIR / "figures").glob("*.png"))
    assert len(figs) == 6
    for f in figs:
        assert f.stat().st_size > 20_000, f"Figure too small: {f.name}"


def test_108IvD_live_17382_gtex_coverage():
    d = _parse_strict_json(RES_DIR / "108IvD_summary.json")
    assert d["n_gtex_samples_analyzed"] == 17382
    assert d["n_tissues_ge80_donors"] >= 45
    assert "A28a_Cell_Cycle_Arrest" in d["meta_summary_by_module"]


def test_108IvJ_live_openfda_pareto_isolates_genistein():
    j = _parse_strict_json(RES_DIR / "108IvJ_summary.json")
    assert j["n_candidates_audited"] == 5
    assert "genistein" in j["pareto_survivors"]
    assert "trametinib" in j["eliminated_by_safety_guard"]
    assert "floxuridine" in j["eliminated_by_safety_guard"]


def test_108IvK_unified_rct_atlas_populated():
    k = _parse_strict_json(RES_DIR / "108IvK_summary.json")
    assert k["n_interventions_harmonized"] >= 5
    assert k["n_total_contrasts"] >= 20


def test_108IvT_atlas_v8_table_and_166_study_total():
    t = _parse_strict_json(RES_DIR / "108IvT_summary.json")
    assert t["total_programme_studies_v8"] == 166
    df = pd.read_csv(RES_DIR / "108IvT_MOLECULAR_RESILIENCE_ATLAS_V8.csv")
    assert len(df) >= 25
    assert "atlas_version" in df.columns


def test_enter_genomics_packages_importable():
    import enter_core, cgr_enter, enter_mr, enter_coloc, enter_cell, enter_spatial, enter_fmap, enter_prs
    assert enter_core.BAR_INCREMENT == 0
    assert cgr_enter.BAR_INCREMENT == 0
