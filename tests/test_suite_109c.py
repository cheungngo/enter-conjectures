"""Dual-mode ENTER-SIS 4.4 verification test gate for Programme EC-2026 Suite 109C.

Uses explicit pytest.fail(...) checks rather than bare assert statements so all tests
execute identically under both `python3 -m pytest` and `python3 -O -m pytest`.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "109C"
JSON_DIR = RES_DIR / "study_json"
TABLES_DIR = RES_DIR / "tables"
FIG_DIR = RES_DIR / "figures"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _reject_nan(tok: str) -> None:
    raise ValueError(f"Non-RFC8259 constant encountered: {tok}")


def test_01_all_24_studies_strict_rfc8259_json():
    files = sorted(JSON_DIR.glob("109Cv*.json"))
    _check(len(files) == 24, f"Expected 24 study JSONs, found {len(files)}")
    for p in files:
        raw = p.read_text(encoding="utf-8")
        d = json.loads(raw, parse_constant=_reject_nan)
        json.dumps(d, allow_nan=False)
        _check(d["status"] in ("LIVE_COMPLETED", "PARTIAL_LIVE_WITH_BOT_MISS"), f"Unexpected status in {p.name}")


def test_02_all_20_ledgers_L45_L64_pass():
    df = pd.read_csv(RES_DIR / "109C_LEDGER_AUDIT.csv")
    _check(len(df) == 20, f"Expected 20 ledgers (L45-L64), found {len(df)}")
    _check(bool((df["status"] == "PASS").all()), "Not all 109C ledgers passed")


def test_03_all_24_conjectures_audited():
    df = pd.read_csv(TABLES_DIR / "109CvX_CONJECTURE_LEDGER.csv")
    _check(len(df) == 24, f"Expected 24 conjectures (109C-H01..H24), found {len(df)}")
    _check(bool(df["empirical_outcome_class"].notna().all()), "Missing conjecture empirical_outcome_class")


def test_04_bot_miss_never_imputed_as_zero_and_c3_remediated():
    df = pd.read_csv(RES_DIR / "109C_BOT_MISS_REGISTRY.csv")
    _check(len(df) >= 12, f"Expected >= 12 bot_MISS witnesses (incl. C3a), got {len(df)}")
    _check(bool((df["imputed_as_zero"] == False).all()), "Found imputed_as_zero != False")  # noqa: E712
    _check(bool((df["biological_absence_inferred"] == False).all()), "Found biological_absence_inferred != False")  # noqa: E712
    _check(bool((df["eligible_for_primary_inference"] == False).all()), "Found eligible_for_primary_inference != False")  # noqa: E712

    # Verify Fix C3a: 109CvP single-arm collinearity remediated
    p_json = json.loads((JSON_DIR / "109CvP_longitudinal_host_epigenetic_recovery.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    _check(p_json.get("gse53840_hiv_contrast_identifiable") is False, "109CvP must mark single-arm HIV contrast non-identifiable")
    _check(p_json.get("gse53840_cpgs_fdr05_hiv") == 0, "109CvP collinear HIV FDR hits must be 0")
    _check(p_json.get("gse53840_cpgs_fdr05_age") == 33, "109CvP age FDR hits must be preserved at 33")

    # Verify Fix C3b: 109CvM single-cell contrast explicitly annotated
    df_m = pd.read_csv(TABLES_DIR / "109CvM_sc_compartment_shifts.csv")
    _check("contrast_status" in df_m.columns, "109CvM_sc_compartment_shifts.csv missing contrast_status")
    _check(bool((df_m["zero_imputed"] == False).all()), "109CvM_sc_compartment_shifts.csv zero_imputed must be False")  # noqa: E712


def test_05_15_publication_figures_and_30_csvs_valid():
    pngs = sorted(FIG_DIR.glob("fig*.png"))
    _check(len(pngs) == 15, f"Expected 15 figures (fig01-fig15), found {len(pngs)}")
    for p in pngs:
        _check(p.stat().st_size > 15_000, f"Figure too small: {p.name}")

    csvs = sorted(RES_DIR.rglob("*.csv"))
    _check(len(csvs) == 30, f"Expected 30 CSVs under results/109C/, found {len(csvs)}")
    for c in csvs:
        df = pd.read_csv(c)
        _check(len(df) >= 1, f"Empty CSV: {c.name}")


def test_06_key_empirical_invariants():
    s = json.loads((JSON_DIR / "109CvS_evolutionary_annotation_reliability.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    _check(s["xenopus_laevis_exact_vs_resolved"]["rescued_by_homeolog_suffix"] >= 40, "109CvS Xenopus homeolog rescue < 40")
    j = json.loads((JSON_DIR / "109CvJ_proliferation_adjusted_repair_residuals.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    _check(j["total_tumors_analyzed"] >= 2500, "109CvJ tumors analyzed < 2500")
    v = json.loads((JSON_DIR / "109CvV_molecular_resilience_score_v3.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    _check(len(v["external_cohorts"]) >= 3, "109CvV external cohorts < 3")


def test_07_sha256_manifest_full_cryptographic_integrity():
    m = json.loads((RES_DIR / "SHA256_MANIFEST_109C.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    _check(m["n_files"] >= 70, f"Expected >= 70 manifest files, got {m['n_files']}")
    for rel, info in m["files"].items():
        p = RES_DIR / rel
        _check(p.is_file(), f"Missing manifest file: {rel}")
        raw = p.read_bytes()
        _check(len(raw) == info["bytes"], f"Size mismatch for {rel}")
        _check(hashlib.sha256(raw).hexdigest() == info["sha256"], f"SHA-256 mismatch for {rel}")
