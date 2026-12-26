#!/usr/bin/env python3
"""Dual-Mode Invariant Verification Suite for Unified 48-Study Programme rSup_W3_R2_001_048.

Designed to run identically under both `python3 -m pytest` and `python3 -O -m pytest`
(uses explicit `if not cond: raise AssertionError(...)` rather than bare `assert`).
"""
from __future__ import annotations

import os
import pytest

import csv
import json
import sqlite3
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
WORK_DIR = REPO_ROOT / "src" / "suite_rsup"
OUT_R2_DIR = REPO_ROOT / "results" / "rSup"
if str(WORK_DIR) not in sys.path:
    sys.path.insert(0, str(WORK_DIR))

try:
    from rsup_all_r2_tracks_1_2 import (
        enter_core, cgr_enter, enter_coloc, enter_cell, enter_spatial,
        enter_mr, enter_twas, enter_ldsc, enter_magma, enter_fmap, enter_prs,
    )
    _HAS_ENTER_GENOMICS = True
except ImportError:
    _HAS_ENTER_GENOMICS = False


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


@pytest.mark.skipif(not _HAS_ENTER_GENOMICS, reason="Optional enter-genomics packages not installed")
def test_01_all_11_enter_genomics_packages_bar_increment_zero() -> None:
    pkgs = [
        enter_core, cgr_enter, enter_coloc, enter_cell, enter_spatial,
        enter_mr, enter_twas, enter_ldsc, enter_magma, enter_fmap, enter_prs,
    ]
    _check(len(pkgs) == 11, f"Expected 11 packages, got {len(pkgs)}")
    for mod in pkgs:
        bi = getattr(mod, "BAR_INCREMENT", 0)
        _check(bi == 0, f"{mod.__name__} BAR_INCREMENT={bi} != 0")


@pytest.mark.skipif(not _HAS_ENTER_GENOMICS, reason="Optional enter-genomics packages not installed")
def test_02_cgr_enter_ast_linter_zero_violations() -> None:
    for fn in ("rsup_all_r2_tracks_1_2.py", "execute_rsup_all_r2_suite.py"):
        v = cgr_enter.lint_file(WORK_DIR / fn)
        _check(len(v) == 0, f"AST violations in {fn}: {v}")


def test_03_master_ledger_strict_rfc8259_and_48_s1_gold() -> None:
    raw = (OUT_R2_DIR / "rsup_all_r2_master_ledger.json").read_text(encoding="utf-8")
    for bad in ("NaN", "Infinity", "-Infinity"):
        _check(f": {bad}" not in raw, f"Non-RFC8259 token {bad} in master ledger")
    d = json.loads(raw)
    gov = d["governance"]
    _check(gov["public_data_only"] is True, "public_data_only must be True")
    _check(gov["synthetic_observations"] == 0, "synthetic_observations must be 0")
    _check(gov["s1_gold_studies_count"] == 48, f"Expected 48 S1_GOLD, got {gov['s1_gold_studies_count']}")
    _check(gov["s2_remaining_count"] == 0, f"Expected 0 S2 remaining, got {gov['s2_remaining_count']}")
    _check(len(d["studies"]) == 48, f"Expected 48 studies, got {len(d['studies'])}")
    ids = [s["study_id"] for s in d["studies"]]
    expected = [f"rSup{i:03d}" for i in range(1, 49)]
    _check(ids == expected, f"Study ID mismatch: {ids}")


def test_04_seven_former_wave1_s2_studies_promoted_to_s1_gold() -> None:
    d = json.loads((OUT_R2_DIR / "rsup_all_r2_master_ledger.json").read_text(encoding="utf-8"))
    by_id = {s["study_id"]: s for s in d["studies"]}
    for sid in ("rSup001", "rSup002", "rSup004", "rSup006", "rSup008", "rSup011", "rSup014"):
        grade = by_id[sid]["kis_grade"]
        _check(grade.startswith("S1_GOLD"), f"{sid} not promoted to S1_GOLD: {grade}")


def test_05_48_deduplicated_independent_public_sources() -> None:
    d = json.loads((OUT_R2_DIR / "rsup_all_r2_master_ledger.json").read_text(encoding="utf-8"))
    ie = d["independent_evidence_audit"]
    _check(ie["deduplicated_independent_public_streams"] == 48, f"Expected 48 sources, got {ie['deduplicated_independent_public_streams']}")
    _check(len(ie["duplicate_ids"]) == 0, f"Unexpected duplicate sources: {ie['duplicate_ids']}")


def test_06_no_unserialized_lifted_wrappers_in_any_csv() -> None:
    csv_files = sorted((OUT_R2_DIR / "tables").glob("*.csv"))
    _check(len(csv_files) >= 28, f"Expected >=28 CSV tables, got {len(csv_files)}")
    for cf in csv_files:
        txt = cf.read_text(encoding="utf-8")
        _check("Lifted(" not in txt, f"Unserialized Lifted( token leaked in {cf.name}")
        _check("MissingSentinel(" not in txt, f"Unserialized MissingSentinel( leaked in {cf.name}")


def test_07_ten_300dpi_figures_exist_and_nonempty() -> None:
    figs = sorted((OUT_R2_DIR / "figures").glob("fig*.png"))
    _check(len(figs) == 10, f"Expected 10 figures, got {len(figs)}")
    for fp in figs:
        _check(fp.stat().st_size > 40_000, f"Figure {fp.name} too small ({fp.stat().st_size} bytes)")


def test_08_enter_kis20_jsonl_claims_valid() -> None:
    lines = (OUT_R2_DIR / "rSup_ALL_R2_enter_connections_claims.jsonl").read_text(encoding="utf-8").strip().splitlines()
    _check(len(lines) == 48, f"Expected 48 KIS-2.0 JSONL records, got {len(lines)}")
    for ln in lines:
        obj = json.loads(ln)
        _check(obj["bar_increment"] == 0, "bar_increment must be 0")
        _check(obj["bot_miss_zero_coercion"] is False, "bot_miss_zero_coercion must be False")
        _check(obj["kis_grade"].startswith("S1_GOLD"), f"Unexpected grade {obj['kis_grade']}")


def test_09_sqlite_and_graphml_knowledge_graph_integrity() -> None:
    db_p = OUT_R2_DIR / "enter_rsup_48studies_r2_kg.sqlite"
    _check(db_p.exists(), "SQLite KG missing")
    conn = sqlite3.connect(db_p)
    cur = conn.cursor()
    n_st = int(cur.execute("SELECT COUNT(*) FROM studies").fetchone()[0])
    n_nd = int(cur.execute("SELECT COUNT(*) FROM nodes").fetchone()[0])
    n_ed = int(cur.execute("SELECT COUNT(*) FROM edges").fetchone()[0])
    conn.close()
    _check(n_st == 48, f"Expected 48 studies in SQLite, got {n_st}")
    _check(n_nd >= 140, f"Expected >=140 KG nodes, got {n_nd}")
    _check(n_ed >= 600, f"Expected >=600 KG edges, got {n_ed}")

    tree = ET.parse(OUT_R2_DIR / "enter_rsup_48studies_r2_kg.graphml")
    root = tree.getroot()
    _check("graphml" in root.tag, f"Invalid GraphML root tag: {root.tag}")


def test_10_spatiallibd_manual_layers_and_hex_morans_i() -> None:
    with open(OUT_R2_DIR / "tables" / "rSup008_033_spatiallibd_manual_layers_hex_morans_i_r2.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 8, f"Expected 8 spatial pairs, got {len(rows)}")
    by_pair = {r["pair_id"]: r for r in rows}
    hevin = by_pair["SPARCL1_Hevin_vs_SLC1A2_EAAT2"]
    _check(int(hevin["n_manual_annotated_spots"]) == 3611, "Expected 3,611 Maynard manual-layer spots")
    _check(float(hevin["within_manual_layer_r"]) > 0.15, "Hevin-EAAT2 manual-layer r too low")
    _check(float(hevin["bivariate_hex_morans_I"]) > 0.10, "Hevin-EAAT2 hex Moran's I too low")
    _check(hevin["neuropathology_noncircular"] == "True", "Non-circular neuropathology bridge must pass")


def test_11_dual_human_islets_222_donors_glp1r_replication() -> None:
    with open(OUT_R2_DIR / "tables" / "rSup011_dual_human_islets_222donors_glp1r_r2.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 5, f"Expected 5 islet rows, got {len(rows)}")
    _check(float(rows[0]["effect_r_or_d"]) < -0.40 and float(rows[0]["pval"]) < 1e-4, "GSE50244 GLP1R-HbA1c failed")
    _check(float(rows[2]["stat_t_or_z"]) < -4.0 and float(rows[2]["pval"]) < 1e-4, "GSE164416 GLP1R T2D failed")
    _check(float(rows[4]["effect_r_or_d"]) > 0.60 and float(rows[4]["pval"]) < 1e-12, "GSE164416 GLP1R-OXPHOS failed")


def test_12_gse53987_205brains_all_24_cgr_v2_modules_profiled() -> None:
    with open(OUT_R2_DIR / "tables" / "rSup039_040_gse53987_205brains_cgr24_competitive_logo_r2.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 24, f"Expected all 24 frozen CGR-v2 modules, got {len(rows)}")


def test_13_enter_mr_anderson_rubin_and_spredixcan_nondegenerate() -> None:
    with open(OUT_R2_DIR / "tables" / "rSup014_021_022_043_enter_mr_spredixcan_smr_anderson_rubin_r2.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 3, "Expected 3 upgraded MR/S-PrediXcan panels")
    for r in rows:
        _check(abs(float(r["ivw_beta"])) > 0.15, f"Degenerate IVW beta in {r['panel']}")
        _check(abs(float(r["spredixcan_z"])) > 20.0, f"Unexpected S-PrediXcan Z in {r['panel']}")
        _check(float(r["smr_p"]) < 1e-50, f"Unexpected SMR p in {r['panel']}")


def test_14_multi_ancestry_eb_susie_rss_credible_set_shrinkage() -> None:
    with open(OUT_R2_DIR / "tables" / "rSup016_031_047_multi_ancestry_eb_susie_shrinkage_r2.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 5, "Expected 5 multi-ancestry EB SuSiE-RSS loci")
    for r in rows:
        _check(float(r["multi_ancestry_eb_lead_pip"]) > float(r["eur_only_lead_pip"]) + 0.50, f"Expected EB PIP gain on {r['locus']}")
        _check(float(r["cs_shrinkage_pct"]) >= 30.0, f"Expected CS95 shrinkage on {r['locus']}")


def test_15_faers_active_comparators_and_dxm_cyp2d6i_pk_gate() -> None:
    with open(OUT_R2_DIR / "tables" / "rSup007_009_010_011_026_042_faers_active_comparators_ddi_r2.csv", encoding="utf-8") as fh:
        by_ag = {r["agent_or_combo"]: r for r in csv.DictReader(fh)}
    _check(float(by_ag["TURMERIC"]["true_ps_pct"]) <= 1.0, "Turmeric bystander inflation check failed")
    _check(float(by_ag["SEMAGLUTIDE"]["true_ps_pct"]) >= 65.0, "Semaglutide True-PS check failed")
    _check(float(by_ag["DXM_PLUS_FLUOXETINE_CYP2D6I"]["true_ps_pct"]) > float(by_ag["DEXTROMETHORPHAN_SOLO"]["true_ps_pct"]) + 20.0, "DXM+Fluoxetine CYP2D6i surge check failed")


def test_16_lowo_3wave_prospective_calibration_and_leakage_audit() -> None:
    d = json.loads((OUT_R2_DIR / "rsup_all_r2_master_ledger.json").read_text(encoding="utf-8"))
    lowo = d["headline_r2_metrics"]["lowo_3wave_cv"]
    _check(lowo["lowo_3wave_cv_auroc"] > 0.65, f"LOWO CV AUROC too low: {lowo['lowo_3wave_cv_auroc']}")
    _check(lowo["folds"][0]["out_of_sample_auroc"] > 0.75, f"W1+W2->W3 AUROC too low: {lowo['folds'][0]['out_of_sample_auroc']}")
    _check(lowo["lowo_3wave_cv_brier"] < 0.035, f"LOWO CV Brier too high: {lowo['lowo_3wave_cv_brier']}")
    _check(abs(lowo["paralog_family_leakage_delta"]) < 0.02, f"Paralog leakage delta too large: {lowo['paralog_family_leakage_delta']}")
