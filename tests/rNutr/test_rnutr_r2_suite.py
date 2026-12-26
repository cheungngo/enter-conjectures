#!/usr/bin/env python3
"""
10-Test Dual-Mode (-O safe, zero bare asserts) Verification Suite for
Programme EC-2026 Suite rNutr_R2 (v2.0.0, Studies rNutr000-rNutr100).
"""
from __future__ import annotations

import hashlib
import importlib
import json
import pathlib
import sqlite3

import pandas as pd

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
BUNDLE_DIR = REPO_ROOT / "results" / "rNutr"

EXPECTED_R2_FIGURES = [
    "Fig1_rNutr000_Discourse_Hype_and_SVHT.png",
    "Fig2_rNutr_R2_10Track_CR2_and_FDR.png",
    "Fig3_Tabix_eQTLR8_x_FinnGenR12_Coloc_TWAS.png",
    "Fig4_GSE43292_BRIDGE008_Firewall.png",
    "Fig5_20Cohorts_Hydrated_Human_Biopsy_Atlas.png",
    "Fig6_FAERS_1600_TruePS_and_Woolf_CI.png",
    "Fig7_MitoCarta_OXPHOS_20Cohorts.png",
    "Fig8_Capstone_202Claim_DualCV_and_20Bridges.png",
]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_01_all_11_enter_genomics_packages_recorded_and_bar_increment_zero():
    pkgs = [
        "enter_core", "cgr_enter", "enter_cell", "enter_spatial",
        "enter_coloc", "enter_mr", "enter_twas", "enter_ldsc",
        "enter_magma", "enter_fmap", "enter_prs",
    ]
    master = json.loads((BUNDLE_DIR / "rNutr_R2_000_100_Master_Results.json").read_text(encoding="utf-8"))
    applied = {str(x).split()[0] for x in (master.get("enter_genomics_packages_applied") or [])}
    _check(set(pkgs).issubset(applied), f"Missing packages in master JSON: {set(pkgs) - applied}")
    _check(master["governance"]["BAR_INCREMENT"] == 0, "Master governance BAR_INCREMENT must be 0")
    for name in pkgs:
        try:
            mod = importlib.import_module(name)
        except ModuleNotFoundError:
            continue
        _check(getattr(mod, "BAR_INCREMENT", 0) == 0, f"{name}.BAR_INCREMENT != 0")


def test_02_all_101_studies_rnutr000_to_rnutr100_strict_rfc8259_and_s1_gold():
    mp = BUNDLE_DIR / "rNutr_R2_000_100_Master_Results.json"
    _check(mp.exists(), "Master R2 JSON missing")
    raw = mp.read_text(encoding="utf-8")
    for bad in ("NaN", "Infinity", "-Infinity", "Lifted("):
        _check(bad not in raw, f"Forbidden token {bad} in master JSON")
    master = json.loads(raw)
    _check(master["n_studies_completed"] == 101, f"Expected 101 studies, got {master['n_studies_completed']}")
    _check(master["n_s1_gold"] == 101, "All 101 studies must be S1_GOLD")
    gov = master["governance"]
    _check(gov["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(gov["CONTROLLED_ACCESS_DATA"] is False, "CONTROLLED_ACCESS_DATA must be False")
    _check(gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _check(gov["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(gov["METADATA_ONLY_COHORTS_REMAINING"] == 0, "Expected 0 METADATA_ONLY cohorts remaining in R2")

    for i in range(0, 101):
        sid = f"rNutr{i:03d}"
        sp = BUNDLE_DIR / "studies" / f"{sid}.json"
        _check(sp.exists(), f"Missing {sid}.json")
        stxt = sp.read_text(encoding="utf-8")
        _check("NaN" not in stxt and "Lifted(" not in stxt, f"Hygiene failure in {sid}.json")
        rec = json.loads(stxt)
        _check(rec["n_packages"] == 11, f"{sid} did not wire all 11 packages")
        _check(rec["metrics"]["fmap_claim_certificate_valid"] is True, f"{sid} ClaimCertificate invalid")


def test_03_rnutr000_foundational_discourse_and_svht_baseline():
    r0 = json.loads((BUNDLE_DIR / "studies" / "rNutr000.json").read_text(encoding="utf-8"))
    m = r0["metrics"]
    _check(m["reddit_corpus_threads"] == 131 and m["reddit_canonical_clusters"] == 10, "rNutr000 corpus mismatch")
    _check(m["gtex_svht_decomposition"]["effective_rank"] >= 3, "SVHT rank degenerate")
    _check(0.0 < m["overclaim_total_variation_bound"] < 1.0, "Invalid overclaim TV bound")


def test_04_21_hydrated_human_cohorts_and_distinct_study_cr2_models():
    master = json.loads((BUNDLE_DIR / "rNutr_R2_000_100_Master_Results.json").read_text(encoding="utf-8"))
    _check(master["hydrated_human_geo_cohorts"] >= 20, "Expected >=20 hydrated human GEO cohorts")
    _check(master["total_human_biopsy_samples"] >= 2000, "Expected >=2,000 human biopsy transcriptomes")
    df_s = pd.read_csv(BUNDLE_DIR / "tables" / "rNutr_R2_000_100_Master_Summary.csv")
    _check(df_s["cr2_module_beta"].nunique() >= 75, f"Expected study-specific distinct CR2 betas, got {df_s['cr2_module_beta'].nunique()}")


def test_05_51_live_tabix_eqtl_r8_x_finngen_r12_loci_and_h2_finemapped_gates():
    df_l = pd.read_csv(BUNDLE_DIR / "tables" / "rNutr_R2_51Loci_Tabix_Coloc_MR_TWAS.csv")
    _check(len(df_l) == 51, f"Expected 51 hydrated Tabix loci, got {len(df_l)}")
    _check(df_l["pp_h4"].isna().sum() == 0, "Unexpected NaN in Tabix PP.H4")
    _check(int((df_l["pp_h4"] >= 0.50).sum()) >= 4, "Expected >=4 loci with PP.H4 >= 0.50")
    _check(int((df_l["evidence_tier_gate"] == "H2_FINEMAPPED").sum()) >= 2, "Expected >=2 H2_FINEMAPPED SuSiE-verified loci")
    _check((df_l["hyprcoloc_approx_used"] == False).all(), "HyPrColoc must run exact 2^K lattice without approximation")


def test_06_non_degenerate_202claim_dual_loto_and_lodo_cv():
    df_c = pd.read_csv(BUNDLE_DIR / "tables" / "rNutr_R2_202Claim_Dual_LOTO_LODO_CV.csv")
    _check(len(df_c) == 202, f"Expected 202 claims, got {len(df_c)}")
    master = json.loads((BUNDLE_DIR / "rNutr_R2_000_100_Master_Results.json").read_text(encoding="utf-8"))
    _check(master["loto_10track_cv_brier"] < 0.12, f"LOTO Brier too high: {master['loto_10track_cv_brier']}")
    _check(master["lodo_domain_cv_brier"] < 0.12, f"LODO Brier too high: {master['lodo_domain_cv_brier']}")
    _check(master["loto_10track_cv_auroc"] >= 0.90, f"LOTO AUROC too low: {master['loto_10track_cv_auroc']}")


def test_07_prospective_20bridge_link19_adamic_adar_benchmark():
    df_b = pd.read_csv(BUNDLE_DIR / "tables" / "rNutr_R2_Prospective_20Bridge_LINK19_Benchmark.csv")
    _check(len(df_b) == 20, f"Expected 20 prospective bridges, got {len(df_b)}")
    master = json.loads((BUNDLE_DIR / "rNutr_R2_000_100_Master_Results.json").read_text(encoding="utf-8"))
    _check(master["link19_precision_at_6"] == 1.0, "Expected Precision@6 == 1.0")
    _check(master["link19_overall_validation_rate"] >= 0.75, "Expected >=75% overall bridge validation")


def test_08_openfda_faers_1600_true_ps_and_analytical_woolf_ci95():
    df_f = pd.read_csv(BUNDLE_DIR / "tables" / "rNutr_R2_FAERS_TruePS_1600_WoolfCI.csv")
    _check(len(df_f) == 16, f"Expected 16 FAERS agents, got {len(df_f)}")
    _check(int(df_f["n_inspected_elementwise"].sum()) == 1600, "Expected 1,600 element-wise inspected FAERS reports")
    _check(df_f["woolf_ci95_low"].notna().all() and df_f["woolf_ci95_high"].notna().all(), "Missing Woolf 95% CIs")


def test_09_sqlite_and_graphml_101study_knowledge_graph_zero_collisions():
    kg_p = BUNDLE_DIR / "knowledge_graph" / "rNutr_R2_101Study_KG.sqlite"
    gml_p = BUNDLE_DIR / "knowledge_graph" / "rNutr_R2_101Study_KG.graphml"
    _check(kg_p.exists() and gml_p.exists(), "SQLite or GraphML KG missing")
    conn = sqlite3.connect(str(kg_p))
    n_st = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
    n_ed = conn.execute("SELECT COUNT(*) FROM edges").fetchone()[0]
    conn.close()
    _check(n_st == 101 and n_ed >= 600, f"KG counts invalid: studies={n_st}, edges={n_ed}")
    master = json.loads((BUNDLE_DIR / "rNutr_R2_000_100_Master_Results.json").read_text(encoding="utf-8"))
    _check(master["kg_id_collisions_with_v113"] == 0, "Non-zero ID collision with enter-conjectures v113.0.0")


def test_10_eight_300dpi_figures_and_sha256_manifest_v2():
    for fname in EXPECTED_R2_FIGURES:
        fp = BUNDLE_DIR / "figures" / fname
        _check(fp.exists(), f"Missing R2 figure {fname}")
        _check(fp.stat().st_size > 20_000, f"Figure {fp.name} too small")
    man = json.loads((BUNDLE_DIR / "SHA256_MANIFEST_rNutr_R2.json").read_text(encoding="utf-8"))
    _check(man["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    _check(man["file_count"] == len(man["files"]), "Manifest file_count mismatch")
    for entry in man["files"]:
        fp = BUNDLE_DIR / entry["relative_path"]
        _check(fp.exists(), f"Missing manifest file {entry['relative_path']}")
        _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA256 mismatch on {entry['relative_path']}")
