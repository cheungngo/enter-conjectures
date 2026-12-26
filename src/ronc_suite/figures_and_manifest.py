#!/usr/bin/env python3
"""
Publication-Grade 300-DPI Multi-Panel Figures (PNG + SVG, Fig01-Fig08),
Master Summary JSON, and Cryptographic Tri-Aliased ENTER-SHA256-MANIFEST/2.0 Generator
for Programme EC-2026 Suite rOnc_R1 (rOnc000-rOnc020).
Zero hardcoded container paths and zero bare assert statements.
"""
from __future__ import annotations

from datetime import datetime, timezone
import json
import math
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core_io import GOVERNANCE_SPEC, SUITE_REVISION, unwrap_val, write_strict_json

PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "gold": "#E6AB02",
    "purple": "#7570B3",
    "crimson": "#B22222",
    "slate": "#5C6B73",
}


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.85,
        "axes.grid": True,
        "grid.alpha": 0.24,
        "grid.linestyle": "--",
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "figure.facecolor": "white",
        "axes.facecolor": "#FAFCFF",
    })


def _save_fig(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=1.35)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def generate_all_figures(out_dir: Path) -> List[str]:
    _setup_style()
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "tables"
    std_dir = out_dir / "studies"
    generated: List[str] = []

    # ------------------------------------------------------------------
    # Fig01: Track A — 6-Cohort ICB BRIDGE-014 & Single-Cell CR2 Firewall
    # ------------------------------------------------------------------
    df1 = pd.read_csv(tbl_dir / "rOnc001_6cohort_icb_bridge014_adjudication.csv")
    s001 = json.loads((std_dir / "rOnc001.json").read_text(encoding="utf-8"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.8))
    y = np.arange(len(df1))
    ax1.barh(y - 0.17, df1["auroc_raw"], height=0.33, color=PALETTE["slate"], alpha=0.8, label="Raw IL7R-PDCD1 AUROC")
    ax1.barh(y + 0.17, df1["auroc_confounder_adjusted"], height=0.33, color=PALETTE["teal"], alpha=0.9, label="Confounder/CR2-Adjusted AUROC")
    ax1.axvline(0.50, color=PALETTE["crimson"], linestyle="--", linewidth=1.1)
    ax1.set_yticks(y)
    ax1.set_yticklabels([str(c)[:26] for c in df1["cohort"]], fontsize=8)
    ax1.set_xlim(0.35, 0.90)
    ax1.set_xlabel("Predictive AUROC (ICB Response)")
    ax1.set_title("A. BRIDGE-014 Across 5 Bulk Cohorts vs CD8+ scRNA (rOnc001)")
    ax1.legend(loc="lower right", fontsize=8)

    lp_naive = -math.log10(max(float(s001["gse120575_naive_cell_p"]), 1e-35))
    lp_cr2 = -math.log10(max(float(s001["gse120575_cr2_p"]), 1e-35))
    ax2.bar(["Naive Cell-Level\n(Pseudoreplicated)", "Patient-Clustered\nCR2 OLS (enter_cell)"], [lp_naive, lp_cr2], color=[PALETTE["crimson"], PALETTE["navy"]], width=0.48)
    ax2.axhline(-math.log10(0.05), color="#334155", linestyle="--", linewidth=1.1, label="p = 0.05")
    ax2.set_ylabel("-log10(p-value)")
    ax2.set_title(f"B. GSE120575 CD8+ T-Cell CR2 Firewall ({s001['gse120575_naive_vs_cr2_log10p_inflation']:.2f}x Inflation Blocked)")
    ax2.legend(fontsize=8)
    stem1 = "Fig01_TrackA_ICB_BRIDGE014_and_CD8_CR2_Firewall"
    _save_fig(fig, fig_dir, stem1)
    generated.extend([f"figures/{stem1}.png", f"figures/{stem1}.svg"])

    # ------------------------------------------------------------------
    # Fig02: Track A — MSS-CRC Kitagawa Decomposition & Solid CAR-T GTEx Firewall
    # ------------------------------------------------------------------
    df_kita = pd.read_csv(tbl_dir / "rOnc002_gse132465_kitagawa_crc_decomposition.csv")
    df_cart = pd.read_csv(tbl_dir / "rOnc003_gtex54_cart_vital_organ_firewall.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.8))
    xk = np.arange(len(df_kita))
    ax1.bar(xk - 0.18, df_kita["epithelial_paired_diff"], width=0.35, color=PALETTE["navy"], label="Epithelial Intrinsic Shift")
    ax1.bar(xk + 0.18, df_kita["myeloid_paired_diff"], width=0.35, color=PALETTE["coral"], label="Myeloid Compartment Shift")
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xticks(xk)
    ax1.set_xticklabels(df_kita["axis"], rotation=25, ha="right")
    ax1.set_ylabel("Paired Tumor-vs-Normal Module Z-Shift")
    ax1.set_title("A. GSE132465 (63,689 CRC Cells) Compartment Split (rOnc002)")
    ax1.legend(fontsize=8)

    yc = np.arange(len(df_cart))
    c_cols = [PALETTE["crimson"] if bf else PALETTE["teal"] for bf in df_cart["vital_organ_backfire_flag"]]
    ax2.barh(yc, np.log2(df_cart["gtex_max_vital_organ_tpm"] + 1.0), color=c_cols, alpha=0.88)
    ax2.axvline(math.log2(25.0 + 1.0), color=PALETTE["crimson"], linestyle="--", linewidth=1.2, label="25 TPM Vital-Organ Backfire Gate")
    ax2.set_yticks(yc)
    ax2.set_yticklabels(df_cart["gene_symbol"] + " (" + df_cart["target_class"].str.replace("_", " ").str[:14] + ")", fontsize=7.8)
    ax2.set_xlabel("GTEx v8 Max Vital-Organ Expression log2(TPM + 1)")
    ax2.set_title("B. CAR-T Vital-Organ On-Target/Off-Tumor Firewall (rOnc003)")
    ax2.legend(loc="lower right", fontsize=8)
    stem2 = "Fig02_TrackA_MSS_CRC_Kitagawa_and_CART_GTEx_Firewall"
    _save_fig(fig, fig_dir, stem2)
    generated.extend([f"figures/{stem2}.png", f"figures/{stem2}.svg"])

    # ------------------------------------------------------------------
    # Fig03: Track B — Ageing Iron/Ferroptosis/TPE-OLD & DepMap OXPHOS vs Warburg
    # ------------------------------------------------------------------
    df_age = pd.read_csv(tbl_dir / "rOnc005_ageing_iron_slc7a11_tpe_old_9cohorts.csv")
    df_ox = pd.read_csv(tbl_dir / "rOnc006_depmap24q4_oxphos_vs_warburg_lineages.csv").head(14)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 4.9))
    xa = np.arange(len(df_age))
    ax1.bar(xa - 0.22, df_age["partial_r_age_vs_nupr1_iron_insufficiency"], width=0.22, color=PALETTE["coral"], label="Age vs NUPR1-Iron")
    ax1.bar(xa, df_age["partial_r_age_vs_slc7a11_ferroptosis"], width=0.22, color=PALETTE["navy"], label="Age vs SLC7A11")
    ax1.bar(xa + 0.22, df_age["partial_r_age_vs_1p36_tpe_old"], width=0.22, color=PALETTE["teal"], label="Age vs 1p36 TPE-OLD")
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xticks(xa)
    ax1.set_xticklabels(df_age["cohort"].str.replace("TCGA_", ""), rotation=30, ha="right")
    ax1.set_ylabel("Partial r (Epithelial & Proliferation Adjusted)")
    ax1.set_title("A. Pan-Cancer Ageing Metabolic Shifts Across 9 TCGA Cohorts (rOnc005)")
    ax1.legend(fontsize=7.8)

    yo = np.arange(len(df_ox))
    ax2.barh(yo - 0.17, df_ox["median_oxphos_core_chronos"], height=0.33, color=PALETTE["navy"], label="OXPHOS I-V Core Chronos")
    ax2.barh(yo + 0.17, df_ox["median_control_chronos"], height=0.33, color=PALETTE["slate"], alpha=0.75, label="500 Decile Controls")
    ax2.axvline(-0.50, color=PALETTE["crimson"], linestyle="--", linewidth=1.1, label="Essentiality (-0.50)")
    ax2.set_yticks(yo)
    ax2.set_yticklabels(df_ox["lineage"], fontsize=8)
    ax2.set_xlabel("Median DepMap 24Q4 CRISPR Chronos Score")
    ax2.set_title("B. Falsifying Warburg-Only: AML & Solid OXPHOS Essentiality (rOnc006)")
    ax2.legend(loc="lower left", fontsize=7.8)
    stem3 = "Fig03_TrackB_Ageing_Iron_and_DepMap_OXPHOS_Warburg_Falsification"
    _save_fig(fig, fig_dir, stem3)
    generated.extend([f"figures/{stem3}.png", f"figures/{stem3}.svg"])

    # ------------------------------------------------------------------
    # Fig04: Track B — PARPi DNA_REPAIR-OXPHOS & GLP1R Expression/FAERS Wall
    # ------------------------------------------------------------------
    s007 = json.loads((std_dir / "rOnc007.json").read_text(encoding="utf-8"))
    s008 = json.loads((std_dir / "rOnc008.json").read_text(encoding="utf-8"))
    df_glp = pd.read_csv(tbl_dir / "rOnc008_glp1r_expression_mr_coloc_faers_firewall.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 4.8))
    lbl7 = ["BRCA1-BARD1\nCRISPR r", "DDR-OXPHOS\nRaw Expr r", "DDR-OXPHOS\nProlif-Adj r", "GSE235980 OlRes\nOXPHOS Adj d"]
    val7 = [s007["depmap_brca1_bard1_crispr_r"], s007["depmap_ddr_oxphos_raw_r"], s007["depmap_ddr_oxphos_prolif_adj_r"], s007["gse235980_olres_oxphos_prolif_adj_d"]]
    ax1.bar(np.arange(4), val7, color=[PALETTE["navy"], PALETTE["slate"], PALETTE["teal"], PALETTE["coral"]], width=0.52)
    ax1.axhline(0.0, color="#334155", linewidth=0.9)
    ax1.set_xticks(np.arange(4))
    ax1.set_xticklabels(lbl7, fontsize=8.2)
    ax1.set_ylabel("Correlation (r) or Standardized Shift (d)")
    ax1.set_title("A. Proliferation-Firewalled DNA_REPAIR-OXPHOS & PARPi (rOnc007)")

    xg = np.arange(len(df_glp))
    g_cols = [PALETTE["teal"] if d in {"semaglutide", "tirzepatide", "liraglutide"} else PALETTE["coral"] for d in df_glp["drug"]]
    ax2.bar(xg, df_glp["true_ps_ror"], color=g_cols, width=0.52)
    ax2.axhline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Null ROR = 1.0")
    ax2.set_xticks(xg)
    ax2.set_xticklabels(df_glp["drug"], rotation=25, ha="right")
    ax2.set_ylabel("OpenFDA FAERS True-PS ROR (Pancreatic/Ovarian)")
    ax2.set_title(f"B. GLP1R Firewall (Visium OV GLP1R+={s008['visium_ovarian_pct_glp1r_pos_spots']:.1f}%, rOnc008)")
    ax2.legend(fontsize=8)
    stem4 = "Fig04_TrackB_PARPi_OXPHOS_Rewiring_and_GLP1R_Firewall"
    _save_fig(fig, fig_dir, stem4)
    generated.extend([f"figures/{stem4}.png", f"figures/{stem4}.svg"])

    # ------------------------------------------------------------------
    # Fig05: Track C — KRAS Proliferation Firewall, ADC Spatial Gini & NEPC LMNA
    # ------------------------------------------------------------------
    df_kras = pd.read_csv(tbl_dir / "rOnc009_kras_polyamine_hypusination_cct_depmap.csv").head(10)
    s010 = json.loads((std_dir / "rOnc010.json").read_text(encoding="utf-8"))
    df_nepc = pd.read_csv(tbl_dir / "rOnc012_nepc_lmna_erad_su2c_tcga_cptac.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.7))
    xk = np.arange(len(df_kras))
    ax1.bar(xk - 0.18, df_kras["kras_mut_vs_wt_raw_d"], width=0.35, color=PALETTE["slate"], label="Raw KRAS-Mut vs WT d")
    ax1.bar(xk + 0.18, df_kras["kras_mut_vs_wt_prolif_adj_d"], width=0.35, color=PALETTE["coral"], label="Prolif-Adjusted d")
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xticks(xk)
    ax1.set_xticklabels(df_kras["gene_symbol"], rotation=35, ha="right")
    ax1.set_ylabel("Chronos Selectivity (Cohen's d)")
    ax1.set_title("A. KRAS vs Hypusination/CCT (rOnc009)")
    ax1.legend(fontsize=7.5)

    ax2.bar(
        ["ADC Targets\nGini", "Housekeep\nGini", "T-DXd ILD\nTrue-PS", "Levothyrox.\nNegCtrl"],
        [s010["adc_targets_mean_spatial_gini"], s010["housekeeping_mean_spatial_gini"], math.log2(max(s010["tdxd_ild_true_ps_ror"], 0.1) + 1.0) / 5.0, math.log2(max(s010["levothyroxine_negctrl_true_ps_ror"], 0.1) + 1.0) / 5.0],
        color=[PALETTE["coral"], PALETTE["navy"], PALETTE["crimson"], PALETTE["teal"]], width=0.52,
    )
    ax2.set_ylabel("Spatial Gini / Scaled log2(True-PS ROR)")
    ax2.set_title("B. ADC Spatial Gini & FAERS ILD (rOnc010)")

    yn = np.arange(len(df_nepc))
    ax3.barh(yn - 0.17, df_nepc["lamina_vs_neuroendocrine_purity_adj_r"], height=0.33, color=PALETTE["purple"], label="LMNA/Lamina vs NEPC r")
    ax3.barh(yn + 0.17, df_nepc["erad_vs_neuroendocrine_purity_adj_r"], height=0.33, color=PALETTE["gold"], label="FOXRED2/ERAD vs NEPC r")
    ax3.axvline(0.0, color="#334155", linewidth=0.8)
    ax3.set_yticks(yn)
    ax3.set_yticklabels([str(c)[:22] for c in df_nepc["cohort"]], fontsize=7.5)
    ax3.set_xlabel("Partial Correlation r (CNA/Purity Adj)")
    ax3.set_title("C. NEPC Lamina & ERAD (rOnc012)")
    ax3.legend(fontsize=7.3)
    stem5 = "Fig05_TrackC_KRAS_Hypusination_ADC_Spatial_Gini_and_NEPC_LMNA"
    _save_fig(fig, fig_dir, stem5)
    generated.extend([f"figures/{stem5}.png", f"figures/{stem5}.svg"])

    # ------------------------------------------------------------------
    # Fig06: Track D — MCED Stage-I Shedding Boundary, GDC WGS & 5-Ancestry LD
    # ------------------------------------------------------------------
    df_mced = pd.read_csv(tbl_dir / "rOnc013_mced_cfdna_stage_shedding_and_5hmc_sensitivity.csv")
    df_gdc = pd.read_csv(tbl_dir / "rOnc015_gdc_8project_actionability_rates.csv").sort_values("panel_ssm_fraction", ascending=True)
    df_ld = pd.read_csv(tbl_dir / "rOnc015_gdc_wgs_actionability_and_5ancestry_ld.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.7))
    ax1.plot(np.arange(len(df_mced)), df_mced["empirical_sensitivity_at_99pct_spec"] * 100.0, marker="o", linewidth=2.3, color=PALETTE["crimson"])
    ax1.axhline(40.0, color=PALETTE["navy"], linestyle="--", linewidth=1.1, label="40% Early-Stage Falsification Gate")
    ax1.set_xticks(np.arange(len(df_mced)))
    ax1.set_xticklabels([s.replace("_", "\n")[:16] for s in df_mced["clinical_regime"]], fontsize=7.5)
    ax1.set_ylabel("Sensitivity at 99% Healthy Specificity (%)")
    ax1.set_title("A. cfDNA MCED Stage-I Shedding Wall (rOnc013)")
    ax1.legend(fontsize=7.5)

    ax2.barh(df_gdc["project_id"], df_gdc["panel_ssm_fraction"] * 100.0, color=PALETTE["teal"], alpha=0.88)
    ax2.set_xlabel("Open GDC Cases with Panel Driver SSM (%)")
    ax2.set_title("B. Tumor-Type Actionability Skew (rOnc015)")

    anc_means = [df_ld["mean_r2_EUR"].mean(), df_ld["mean_r2_EAS"].mean(), df_ld["mean_r2_AMR"].mean(), df_ld["mean_r2_SAS"].mean(), df_ld["afr_vs_eur_tag_portability_ratio"].mean()]
    ax3.bar(["EUR\nr2", "EAS\nr2", "AMR\nr2", "SAS\nr2", "AFR/EUR\nTag Ratio"], anc_means, color=[PALETTE["navy"], PALETTE["teal"], PALETTE["purple"], PALETTE["gold"], PALETTE["coral"]], width=0.54)
    ax3.axhline(0.80, color=PALETTE["crimson"], linestyle="--", linewidth=1.1, label="0.80 Portability Gate")
    ax3.set_ylabel("Mean LD r2 / AFR Tag Retention")
    ax3.set_title("C. 5-Ancestry 1000G LD Portability (rOnc015)")
    ax3.legend(fontsize=7.5)
    stem6 = "Fig06_TrackD_MCED_Shedding_Wall_GDC_Actionability_and_5Ancestry_LD"
    _save_fig(fig, fig_dir, stem6)
    generated.extend([f"figures/{stem6}.png", f"figures/{stem6}.svg"])

    # ------------------------------------------------------------------
    # Fig07: Track D/E — GBM Visium ER-Ca2+ Niches, Paclitaxel NfL & Cardiotoxicity
    # ------------------------------------------------------------------
    df_gbm = pd.read_csv(tbl_dir / "rOnc016_glioma_visium_zones_and_benchmark.csv")
    df_nfl = pd.read_csv(tbl_dir / "rOnc017_gse315782_paclitaxel_cipn_nfl_proteomics.csv")
    s018 = json.loads((std_dir / "rOnc018.json").read_text(encoding="utf-8"))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.7))
    xg = np.arange(len(df_gbm))
    ax1.bar(xg - 0.18, df_gbm["G_ATP2A2"], width=0.35, color=PALETTE["teal"], label="ATP2A2 (SERCA2)")
    ax1.bar(xg + 0.18, df_gbm["HYPOXIA_GLYCOLYSIS"], width=0.35, color=PALETTE["coral"], label="Hypoxia/Glycolysis")
    ax1.set_xticks(xg)
    ax1.set_xticklabels(df_gbm["spatial_zone"].str.replace("_", "\n"), fontsize=7.8)
    ax1.set_ylabel("Mean Spot Expression / Z-Score")
    ax1.set_title("A. 10x Visium GBM ER-Ca2+ Niches (rOnc016)")
    ax1.legend(fontsize=7.5)

    xn = np.arange(len(df_nfl))
    ax2.bar(xn - 0.18, df_nfl["on_paclitaxel_vs_pre_cohens_d"], width=0.35, color=PALETTE["navy"], label="On-Paclitaxel vs Pre d")
    ax2.bar(xn + 0.18, df_nfl["cipn_vs_non_cipn_ontx_cohens_d"], width=0.35, color=PALETTE["crimson"], label="CIPN vs non-CIPN d")
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xticks(xn)
    ax2.set_xticklabels(df_nfl["protein_analyte"], rotation=35, ha="right")
    ax2.set_ylabel("Plasma Proteomic Shift (Cohen's d)")
    ax2.set_title("B. GSE315782 Paclitaxel CIPN NfL Surge (rOnc017)")
    ax2.legend(fontsize=7.5)

    ax3.bar(
        ["Dox 1uM\nOXPHOS d", "Dox 1uM\nCa2+/SRL d", "DOXTOX vs Tol\nCa2+/SRL d", "Trastuzumab\nOXPHOS d"],
        [s018["gse76314_oxphos_1um_vs_0um_d"], s018["gse76314_ca_srl_1um_vs_0um_d"], s018["gse76314_doxtox_vs_tolerant_ca_d"], s018["gse264120_cardiotox_vs_ctrl_oxphos_d"]],
        color=[PALETTE["crimson"], PALETTE["coral"], PALETTE["purple"], PALETTE["navy"]], width=0.52,
    )
    ax3.axhline(0.0, color="#334155", linewidth=0.8)
    ax3.set_ylabel("Patient hiPSC-CM Shift (Cohen's d)")
    ax3.set_title("C. Dox vs Trastuzumab hiPSC-CM Split (rOnc018)")
    stem7 = "Fig07_TrackDE_GBM_Ca_Niches_CIPN_NfL_and_hiPSC_Cardiotoxicity"
    _save_fig(fig, fig_dir, stem7)
    generated.extend([f"figures/{stem7}.png", f"figures/{stem7}.svg"])

    # ------------------------------------------------------------------
    # Fig08: Track E — Cachexia OXPHOS Collapse, AnAge Peto Allometry & ENTER-KIS 2.0
    # ------------------------------------------------------------------
    df_cac = pd.read_csv(tbl_dir / "rOnc019_cachexia_oxphos_and_anage_peto_conservation.csv")
    s019 = json.loads((std_dir / "rOnc019.json").read_text(encoding="utf-8"))
    df_kis = pd.read_csv(tbl_dir / "rOnc020_enter_kis2_prospective_connections.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.6, 4.9))
    xc = np.arange(len(df_cac))
    ax1.bar(xc - 0.18, df_cac["oxphos_d"], width=0.35, color=PALETTE["teal"], label="OXPHOS / Lead miRNA d")
    ax1.bar(xc + 0.18, df_cac["atrogene_d"], width=0.35, color=PALETTE["crimson"], label="FBXO32/TRIM63 Atrogene d")
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xticks(xc)
    ax1.set_xticklabels(["GSE246122\nC26 Muscle", "GSE183833\nDiaphragm/Limb", "GSE75473\nHuman Muscle"], fontsize=8)
    ax1.set_ylabel("Effect Size (Cohen's d)")
    ax1.set_title("A. 3-Cohort Cancer Cachexia Collapse (rOnc019)")
    ax1.legend(fontsize=7.5)

    ax2.bar(
        ["Telomerase &\nChromothripsis\nMedian LOEUF", "500 Decile\nControls\nMedian LOEUF", "AnAge Mammal\nMass-Longevity\nScaling r"],
        [s019["telomerase_chromothripsis_median_loeuf"], s019["controls_median_loeuf"], s019["anage_mass_longevity_r"]],
        color=[PALETTE["navy"], PALETTE["slate"], PALETTE["gold"]], width=0.52,
    )
    ax2.set_ylabel("gnomAD v4.1 LOEUF / Allometric r")
    ax2.set_title(f"B. Peto's Paradox & Checkpoint Constraint (p={s019['telomerase_chromothripsis_loeuf_mwu_p']:.2e})")

    yk = np.arange(len(df_kis))
    ax3.barh(yk, df_kis["v2_calibrated_prob"], color=PALETTE["navy"], alpha=0.9)
    ax3.axvline(0.80, color=PALETTE["teal"], linestyle="--", linewidth=1.1)
    ax3.set_yticks(yk)
    ax3.set_yticklabels(df_kis["connection_id"], fontsize=7.6)
    ax3.set_xlim(0.0, 1.05)
    ax3.set_xlabel("ENTER-KIS 2.0 Calibrated Probability")
    ax3.set_title("C. 16 Prospective CONN-RONC-* Edges (rOnc020)")
    stem8 = "Fig08_TrackE_Cachexia_AnAge_Peto_and_ENTER_KIS2_Master_KG"
    _save_fig(fig, fig_dir, stem8)
    generated.extend([f"figures/{stem8}.png", f"figures/{stem8}.svg"])

    return generated


def build_master_summary_and_sha256_manifest(
    all_studies: List[Dict[str, Any]],
    generated_figs: List[str],
    eg: Dict[str, Any],
    out_dir: Path,
) -> Dict[str, Any]:
    cgr = eg["cgr_enter"]
    efmap = eg["enter_fmap"]

    all_pkgs = sorted({p for s in all_studies for p in s.get("packages_used", [])})
    tier_counts: Dict[str, int] = {}
    for s in all_studies:
        ft = str(s.get("finding_tier", "Tier A+"))
        tier_counts[ft] = tier_counts.get(ft, 0) + 1

    master = {
        "programme": "Programme EC-2026 (r/Oncology 2024-2026 x cheungngo/enter-conjectures v110.0.0 x cheungngo/enter-genomics)",
        "suite_id": SUITE_REVISION,
        "governance_standard": GOVERNANCE_SPEC,
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "missing_as_zero": False,
        "bar_increment": 0,
        "n_studies_planned": 21,
        "n_studies_completed": len(all_studies),
        "n_rigor_s1_gold": sum(1 for s in all_studies if s.get("rigor_tier") == "S1_GOLD"),
        "finding_tier_distribution": tier_counts,
        "n_enter_genomics_packages_applied": len(all_pkgs),
        "enter_genomics_packages": all_pkgs,
        "n_figures_generated": len(generated_figs),
        "studies_index": [
            {
                "study_id": s["study_id"],
                "title": s["title"],
                "track": s["track"],
                "rigor_tier": s["rigor_tier"],
                "finding_tier": s["finding_tier"],
                "status": s["status"],
                "packages_used": s["packages_used"],
                "datasets_used": s["datasets_used"],
                "bot_miss_tags": s["bot_miss_tags"],
                "verdict": s["verdict"],
            }
            for s in all_studies
        ],
    }
    write_strict_json(out_dir / "rOnc_R1_Master_Summary.json", master)

    manifest_path = out_dir / "ENTER_SHA256_MANIFEST.json"
    entries: List[Dict[str, Any]] = []
    files_map: Dict[str, Dict[str, Any]] = {}
    artifacts_map: Dict[str, str] = {}
    for fp in sorted(out_dir.rglob("*")):
        if not fp.is_file() or fp.name == "ENTER_SHA256_MANIFEST.json" or "__pycache__" in fp.parts or ".pytest_cache" in fp.parts:
            continue
        rel = fp.relative_to(out_dir).as_posix()
        digest = str(unwrap_val(cgr.sha256_file(fp)))
        sz = int(fp.stat().st_size)
        entries.append({"path": rel, "sha256": digest, "bytes": sz})
        files_map[rel] = {"sha256": digest, "bytes": sz}
        artifacts_map[rel] = digest

    tree_digest = str(unwrap_val(efmap.sha256_json(entries)))
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite_id": SUITE_REVISION,
        "governance": GOVERNANCE_SPEC,
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_files": len(entries),
        "bar_increment": 0,
        "tree_digest_sha256": tree_digest,
        "entries": entries,
        "files": files_map,
        "artifacts": artifacts_map,
    }
    write_strict_json(manifest_path, manifest)
    return manifest
