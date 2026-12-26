#!/usr/bin/env python3
"""
Publication-Grade 300-DPI Multi-Panel Figures (PNG + SVG, FigW2_01 - FigW2_08),
Wave-2 + Unified 41-Study Master Summary JSON, and Cryptographic Tri-Aliased
ENTER-SHA256-MANIFEST/2.0 Generator for Programme EC-2026 Suite rOnc_W2_R1 (rOnc021-rOnc040).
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

from .core_io import GOVERNANCE_SPEC, unwrap_val, write_strict_json
from .studies_w3 import W2_SUITE_REVISION

PALETTE = {
    "navy": "#1B365D",
    "teal": "#007A78",
    "coral": "#D95F02",
    "gold": "#D49B00",
    "purple": "#6A51A3",
    "crimson": "#B22222",
    "slate": "#5C6B73",
}


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 8.8,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.85,
        "axes.grid": True,
        "grid.alpha": 0.24,
        "grid.linestyle": "--",
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "figure.facecolor": "white",
        "axes.facecolor": "#FAFCFF",
    })


def _save_fig(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=1.4)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def generate_all_w2_figures(out_dir: Path) -> List[str]:
    _setup_style()
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "tables"
    std_dir = out_dir / "studies"
    generated: List[str] = []

    def _s(sid: str) -> Dict[str, Any]:
        return json.loads((std_dir / f"{sid}.json").read_text(encoding="utf-8"))

    # ------------------------------------------------------------------
    # FigW2_01: Track F — MM BCMAxCD3 & Elderly Frailty (rOnc021) + Dual PD-1/VEGF (rOnc022)
    # ------------------------------------------------------------------
    df21 = pd.read_csv(tbl_dir / "rOnc021_mm_bcma_imid_elderly_frailty_audit.csv")
    df22 = pd.read_csv(tbl_dir / "rOnc022_dual_pd1_vegf_5fu_and_7q22_coloc.csv")
    s21 = _s("rOnc021")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    y21 = np.arange(len(df21))
    ax1.barh(y21 - 0.17, df21["fatal_frac_18_to_64"] * 100.0, height=0.33, color=PALETTE["teal"], label="18-64y FAERS Fatality %")
    ax1.barh(y21 + 0.17, df21["fatal_frac_75_plus"] * 100.0, height=0.33, color=PALETTE["crimson"], label=">=75y Elderly Fatality %")
    ax1.set_yticks(y21)
    ax1.set_yticklabels([str(d)[:22] for d in df21["drug"]], fontsize=8)
    ax1.set_xlabel("Fatal Report Share (%)")
    ax1.set_title(f"A. Elderly (>=75y) Myeloma Toxicity & {s21['openfda_bystander_flattening_inflation_mean']:.2f}x Bystander Firewall (rOnc021)")
    ax1.legend(loc="lower right", fontsize=7.8)

    x22 = np.arange(len(df22))
    c22 = [PALETTE["navy"], PALETTE["teal"], PALETTE["coral"], PALETTE["purple"], PALETTE["gold"]][:len(df22)]
    ax2.bar(x22, df22["stat"].astype(float), color=c22, width=0.52)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xticks(x22)
    ax2.set_xticklabels(["MSS-CRC\nBRIDGE-014", "MSS-CRC\nNVU Angio", "HCC n=84\nNVU-CD8 r", "HCC n=84\nMET-MHC1 r", "Visium CRC\nVEGFA-SPP1"][:len(df22)], fontsize=7.6)
    ax2.set_ylabel("Paired Shift / Partial r")
    ax2.set_title("B. Dual PD-1/VEGF + 5-FU Vascular-Immune Coupling (rOnc022)")
    st1 = "FigW2_01_TrackF_MM_Elderly_Frailty_and_Dual_PD1_VEGF_Remodeling"
    _save_fig(fig, fig_dir, st1)
    generated.extend([f"figures/{st1}.png", f"figures/{st1}.svg"])

    # ------------------------------------------------------------------
    # FigW2_02: Track F — PRISM 24Q2 SLFN11 ADC Collateral (rOnc023) + mRNA/HPV OAS1 Priming (rOnc024)
    # ------------------------------------------------------------------
    df23 = pd.read_csv(tbl_dir / "rOnc023_tdxd_dsr3_and_prism24q2_collateral_atlas.csv").head(10)
    df24 = pd.read_csv(tbl_dir / "rOnc024_viral_mrna_vaccine_oas1_mhc1_priming.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    y23 = np.arange(len(df23))
    cols23 = [PALETTE["crimson"] if r < 0 else PALETTE["teal"] for r in df23["partial_r_slfn11_viability"]]
    ax1.barh(y23, df23["partial_r_slfn11_viability"], color=cols23, alpha=0.9)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_yticks(y23)
    ax1.set_yticklabels([str(d)[:22] for d in df23["drug_name"]], fontsize=7.8)
    ax1.set_xlabel("Partial r (SLFN11 vs PRISM Viability; MKI67-Adj)")
    ax1.set_title("A. PRISM 24Q2 (919 Lines) SLFN11 Payload Dependence (rOnc023)")

    x24 = np.arange(len(df24))
    ax2.bar(x24, df24["effect"].astype(float), color=[PALETTE["navy"], PALETTE["teal"], PALETTE["coral"], PALETTE["purple"]], width=0.50)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xticks(x24)
    ax2.set_xticklabels(["BNT162b2 mRNA\nPost-Boost ΔZ", "HNSCC Pembro+\nHPV-Vac ΔZ", "NK Oncolytic\nActivation d", "TCGA-HNSC\nSurvival C"], fontsize=7.8)
    ax2.set_ylabel("Effect Size (Paired ΔZ / d / C-index)")
    ax2.set_title("B. Human mRNA & HPV Vaccine OAS1/MHC-I Priming (rOnc024)")
    st2 = "FigW2_02_TrackF_PRISM_SLFN11_Collateral_and_Vaccine_OAS1_Priming"
    _save_fig(fig, fig_dir, st2)
    generated.extend([f"figures/{st2}.png", f"figures/{st2}.svg"])

    # ------------------------------------------------------------------
    # FigW2_03: Track G — ecDNA High-Copy Dependencies (rOnc025) + TTFields Spindle/T-Cell Sparing (rOnc026)
    # ------------------------------------------------------------------
    df25 = pd.read_csv(tbl_dir / "rOnc025_ecdna_highcopy_nup_chk1_dependencies.csv").head(10)
    df26 = pd.read_csv(tbl_dir / "rOnc026_ttfields_spindle_septin_and_tcell_sparing.csv").head(10)
    s26 = _s("rOnc026")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    y25 = np.arange(len(df25))
    ax1.barh(y25 - 0.17, df25["cohens_d_cn8_vs_diploid_raw"], height=0.33, color=PALETTE["slate"], label="Raw CN>=8 vs Diploid d")
    ax1.barh(y25 + 0.17, df25["cohens_d_mki67_adjusted"], height=0.33, color=PALETTE["navy"], label="MKI67-Adjusted d")
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_yticks(y25)
    ax1.set_yticklabels(df25["dependency_gene"], fontsize=8)
    ax1.set_xlabel("CRISPR Chronos Shift (Negative = Selective Lethality)")
    ax1.set_title("A. DepMap 24Q4 ecDNA-Class (CN>=8) Dependencies (rOnc025)")
    ax1.legend(loc="lower left", fontsize=7.6)

    x26 = np.arange(len(df26))
    ax2.bar(x26, df26["median_chronos_gbm_pdac"], color=PALETTE["crimson"], alpha=0.88, width=0.55, label="GBM/PDAC Median Chronos")
    ax2.axhline(-0.5, color=PALETTE["navy"], linestyle="--", linewidth=1.0, label="Essentiality Gate (-0.5)")
    ax2.set_xticks(x26)
    ax2.set_xticklabels(df26["gene_symbol"], rotation=30, ha="right")
    ax2.set_ylabel("DepMap 24Q4 Chronos Score")
    ax2.set_title(f"B. TTFields Targets & Patient GBM T-Cell Sparing d={s26['gse193525_tcell_quiescence_sparing_d']:.2f} (rOnc026)")
    ax2.legend(fontsize=7.6)
    st3 = "FigW2_03_TrackG_ecDNA_Dependencies_and_TTFields_Tcell_Sparing"
    _save_fig(fig, fig_dir, st3)
    generated.extend([f"figures/{st3}.png", f"figures/{st3}.svg"])

    # ------------------------------------------------------------------
    # FigW2_04: Track G — Bladder chrX XCI Escapees (rOnc027) + BeatAML2 Therapy-Related TP53/PPM1D (rOnc028)
    # ------------------------------------------------------------------
    df27 = pd.read_csv(tbl_dir / "rOnc027_blca_chrx_xci_escape_and_kdm6a_arid1a.csv")
    df28 = pd.read_csv(tbl_dir / "rOnc028_noc_carcinogen_and_beataml2_therapy_related_tp53.csv")
    s28 = _s("rOnc028")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    y27 = np.arange(len(df27))
    ax1.barh(y27, df27["female_vs_male_dosage_cohens_d"], color=[PALETTE["purple"] if d > 0.3 else PALETTE["slate"] for d in df27["female_vs_male_dosage_cohens_d"]])
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_yticks(y27)
    ax1.set_yticklabels(df27["gene_symbol"], fontsize=8)
    ax1.set_xlabel("Female vs Male Expression (Cohen's d)")
    ax1.set_title("A. TCGA-BLCA Non-PAR chrX XCI Escapee Dosage Excess (rOnc027)")

    x28 = np.arange(len(df28))
    ax2.bar(x28 - 0.17, df28["tp53_ppm1d_mut_frac"] * 100.0, width=0.33, color=PALETTE["crimson"], label="TP53 / PPM1D Mutant %")
    ax2.bar(x28 + 0.17, df28["dnmt3a_tet2_asxl1_frac"] * 100.0, width=0.33, color=PALETTE["navy"], label="DNMT3A/TET2/ASXL1 %")
    ax2.set_xticks(x28)
    ax2.set_xticklabels(["Therapy-Related AML\n(Prior Solid Malig)", "De Novo / Other AML\n(BeatAML2)"])
    ax2.set_ylabel("Somatic Mutation Prevalence (%)")
    ax2.set_title(f"B. BeatAML2 t-AML TP53/PPM1D Selection (OR={s28['beataml2_tp53_ppm1d_or']:.2f}, rOnc028)")
    ax2.legend(fontsize=7.8)
    st4 = "FigW2_04_TrackG_Bladder_XCI_Escapees_and_BeatAML2_Therapy_TP53"
    _save_fig(fig, fig_dir, st4)
    generated.extend([f"figures/{st4}.png", f"figures/{st4}.svg"])

    # ------------------------------------------------------------------
    # FigW2_05: Track H — FinaleDB cfDNA Fragmentomics Stacking (rOnc029) + SCAN-B/METABRIC De-Escalation (rOnc030)
    # ------------------------------------------------------------------
    s29 = _s("rOnc029")
    s30 = _s("rOnc030")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    mods29 = ["FinaleDB WGS\nFragmentomics", "GSE81314\nCHIP-Adj 5hmC", "Stacked Multi-Modal\n(enter_prs)"]
    aucs29 = [s29["fragmentomics_depth_adjusted_auroc"], s29["gse81314_5hmc_chip_adj_auroc"], s29["stacked_fragmentomics_5hmc_auroc"]]
    s99_29 = [s29["fragmentomics_sens_at_99spec"], s29["gse81314_5hmc_sens_at_99spec"], s29["stacked_sens_at_99spec"]]
    x29 = np.arange(3)
    ax1.bar(x29 - 0.17, aucs29, width=0.33, color=PALETTE["navy"], label="Detection AUROC")
    ax1.bar(x29 + 0.17, s99_29, width=0.33, color=PALETTE["teal"], label="Sensitivity @ 99% Spec")
    ax1.set_xticks(x29)
    ax1.set_xticklabels(mods29, fontsize=8)
    ax1.set_ylim(0.0, 1.05)
    ax1.set_ylabel("AUROC / Sensitivity Fraction")
    ax1.set_title(f"A. FinaleDB ({s29['finaledb_plasma_runs_n']} Plasma Runs) + 5hmC Stacking (rOnc029)")
    ax1.legend(fontsize=7.8)

    bars30_lbl = ["SCAN-B\nNaive SASP C", "SCAN-B Clean\nDormancy C", "METABRIC\nFrozen C", "LowRisk Endo\nSurvival", "LowRisk Chemo\nSurvival"]
    bars30_val = [
        s30["scanb_naive_sasp_c_index"], s30["scanb_clean_risk_c_index"], s30["metabric_frozen_weight_c_index"],
        s30["scanb_lowrisk_endocrine_only_survival"], s30["scanb_lowrisk_chemo_endo_survival"],
    ]
    ax2.bar(bars30_lbl, bars30_val, color=[PALETTE["slate"], PALETTE["navy"], PALETTE["purple"], PALETTE["teal"], PALETTE["coral"]], width=0.52)
    ax2.axhline(0.50, color="#334155", linestyle="--", linewidth=0.9)
    ax2.set_ylim(0.40, 1.05)
    ax2.set_ylabel("Harrell C-Index / Observed Survival Rate")
    ax2.set_title(f"B. DTHHRDY-Filtered Breast De-Escalation (SCAN-B n={s30['scanb_er_pos_her2_neg_n']}, rOnc030)")
    st5 = "FigW2_05_TrackH_FinaleDB_Fragmentomics_and_SCANB_METABRIC_DeEscalation"
    _save_fig(fig, fig_dir, st5)
    generated.extend([f"figures/{st5}.png", f"figures/{st5}.svg"])

    # ------------------------------------------------------------------
    # FigW2_06: Track H — Rectal nCRT & Testicular Einhorn Paradox (rOnc031) + Orphan DSRCT & Thyroid (rOnc032)
    # ------------------------------------------------------------------
    s31 = _s("rOnc031")
    df32 = pd.read_csv(tbl_dir / "rOnc032_orphan_dsrct_and_thyroid_redifferentiation_atlas.csv").head(9)
    s32 = _s("rOnc032")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    ax1.bar(
        ["Rectal nCRT\npCR AUROC", "TCGA-TGCT\nWT-TP53 Frac", "2102EP Cisplatin\np53/DDR d/5", "Survivor EPIC\nDrift Frac"],
        [
            s31["gse303720_ncrt_response_auroc"],
            s31["tcga_tgct_tp53_wt_fraction"],
            min(abs(s31["gse278498_cisplatin_ddr_d"]) / 5.0, 1.05),
            s31["gse303824_hypervariable_cpgs_n"] / 1500.0,
        ],
        color=[PALETTE["teal"], PALETTE["navy"], PALETTE["coral"], PALETTE["purple"]], width=0.50,
    )
    ax1.set_ylim(0.0, 1.12)
    ax1.set_ylabel("AUROC / Fraction / Scaled Effect")
    ax1.set_title("A. Rectal nCRT (n=102) & Testicular Cisplatin Paradox (rOnc031)")

    y32 = np.arange(len(df32))
    ax2.barh(y32, df32["tumor_vs_vital_log2_window"], color=[PALETTE["teal"] if v > 1.0 else PALETTE["slate"] for v in df32["tumor_vs_vital_log2_window"]])
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_yticks(y32)
    ax2.set_yticklabels(df32["gene_symbol"], fontsize=8)
    ax2.set_xlabel("MSK DSRCT Tumor minus GTEx Vital-Organ log2 Window")
    ax2.set_title(f"B. Orphan DSRCT Windows & BRAF Thyroid TDS d={s32['tcga_thca_braf_tds_collapse_d']:.2f} (rOnc032)")
    st6 = "FigW2_06_TrackH_Rectal_TGCT_Einhorn_and_Orphan_DSRCT_Thyroid"
    _save_fig(fig, fig_dir, st6)
    generated.extend([f"figures/{st6}.png", f"figures/{st6}.svg"])

    # ------------------------------------------------------------------
    # FigW2_07: Track I — PDAC CAF SMC Firewall (rOnc033), Xenium Brain-Met/Glioma (rOnc034), BeatAML2 Ven/DFX (rOnc035) & Exerkine (rOnc036)
    # ------------------------------------------------------------------
    df33 = pd.read_csv(tbl_dir / "rOnc033_pdac_caf_gemcitabine_trogocytosis_and_orai1_firewall.csv").head(10)
    df34 = pd.read_csv(tbl_dir / "rOnc034_xenium_8section_brain_met_vs_glioma_and_glass_abat.csv")
    df35 = pd.read_csv(tbl_dir / "rOnc035_beataml2_venetoclax_and_deferasirox_iron_rescue.csv")
    s36 = _s("rOnc036")
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.0, 8.8))

    y33 = np.arange(len(df33))
    c33 = [PALETTE["crimson"] if "BLOCKED" in str(g) else PALETTE["teal"] for g in df33["vascular_smc_backfire_gate_25tpm"]]
    ax1.barh(y33, np.log2(df33["gtex_max_vascular_smooth_muscle_tpm"] + 1.0), color=c33)
    ax1.axvline(math.log2(26.0), color=PALETTE["crimson"], linestyle="--", linewidth=1.1, label="25 TPM Arterial SMC Gate")
    ax1.set_yticks(y33)
    ax1.set_yticklabels(df33["gene_symbol"], fontsize=7.8)
    ax1.set_xlabel("GTEx Max Arterial/Muscularis log2(TPM+1)")
    ax1.set_title("A. PDAC CAF Targets vs Arterial SMC Firewall (rOnc033)")
    ax1.legend(fontsize=7.4)

    x34 = np.arange(len(df34))
    ax2.bar(x34 - 0.17, (df34["t_lymphocyte_frac"] + df34["myeloid_tam_frac"]) * 100.0, width=0.33, color=PALETTE["coral"], label="Immune (T+TAM) %")
    ax2.bar(x34 + 0.17, df34["gaba_neuronal_frac"] * 100.0, width=0.33, color=PALETTE["navy"], label="GAD1+ Neuronal %")
    ax2.set_xticks(x34)
    ax2.set_xticklabels(df34["xenium_section"].str.replace("_BrainMet", " Met").str.replace("_", " "), rotation=28, ha="right", fontsize=7.4)
    ax2.set_ylabel("Spatial Cell Compartment (%)")
    ax2.set_title("B. 8-Section Human 10x Xenium Brain-Met vs Glioma (rOnc034)")
    ax2.legend(fontsize=7.4)

    y35 = np.arange(len(df35))
    ax3.barh(y35, df35["partial_r_with_venetoclax_resistance_auc"], color=[PALETTE["crimson"] if r > 0 else PALETTE["teal"] for r in df35["partial_r_with_venetoclax_resistance_auc"]])
    ax3.axvline(0.0, color="#334155", linewidth=0.8)
    ax3.set_yticks(y35)
    ax3.set_yticklabels(df35["axis"].str.replace("_", " "), fontsize=7.6)
    ax3.set_xlabel("Partial r with BeatAML2 Venetoclax Resistance AUC")
    ax3.set_title("C. BeatAML2 Primary AML Venetoclax Escape Axes (rOnc035)")

    ax4.bar(
        ["SCAN-B Exerkine\nBottom Quartile\nMortality %", "SCAN-B Exerkine\nTop Quartile\nMortality %", "SCAN-B Protective\nC-Index x100", "TCGA-PRAD PFI\nC-Index x100"],
        [s36["scanb_q1_mortality_frac"] * 100.0, s36["scanb_q4_mortality_frac"] * 100.0, s36["scanb_protective_c_index"] * 100.0, s36["tcga_prad_pfi_protective_c_index"] * 100.0],
        color=[PALETTE["crimson"], PALETTE["teal"], PALETTE["navy"], PALETTE["purple"]], width=0.50,
    )
    ax4.set_ylabel("Mortality (%) / Concordance (x100)")
    ax4.set_title(f"D. 109A-B Exerkine-NK Survival in SCAN-B (OR={s36['scanb_q4_vs_q1_mortality_or']:.2f}, rOnc036)")
    st7 = "FigW2_07_TrackI_PDAC_CAF_Xenium_BrainMet_BeatAML2_and_Exerkine"
    _save_fig(fig, fig_dir, st7)
    generated.extend([f"figures/{st7}.png", f"figures/{st7}.svg"])

    # ------------------------------------------------------------------
    # FigW2_08: Track J — Human DRG CIPN (rOnc037), eQTL R8 sQTL (rOnc038), Falsification (rOnc039) & Unified 41-Study KG (rOnc040)
    # ------------------------------------------------------------------
    df37 = pd.read_csv(tbl_dir / "rOnc037_human_drg_visium_and_neuron_sarm1_ctr1_cipn_atlas.csv")
    df38 = pd.read_csv(tbl_dir / "rOnc038_eqtl_catalogue_r8_susie_sqtl_vs_eqtl_dominance.csv")
    s39 = _s("rOnc039")
    s40 = _s("rOnc040")
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.0, 8.8))

    sub37 = df37[df37["gene_symbol"].isin(["NEFL", "TUBB3", "SCN9A", "PIEZO2", "SARM1", "NMNAT2", "SLC31A1", "SLC22A2"])]
    x37 = np.arange(len(sub37))
    ax1.bar(x37 - 0.17, sub37["drg_visium_spot_mean"], width=0.33, color=PALETTE["navy"], label="Human DRG Visium")
    ax1.bar(x37 + 0.17, sub37["human_drg_neurons_n234_mean_log2"], width=0.33, color=PALETTE["coral"], label="234 DRG Neurons")
    ax1.set_xticks(x37)
    ax1.set_xticklabels(sub37["gene_symbol"], rotation=28, ha="right", fontsize=7.8)
    ax1.set_ylabel("Mean Normalized Expression")
    ax1.set_title("A. Human DRG SARM1/NMNAT2 & CTR1 >> OCT2 (rOnc037)")
    ax1.legend(fontsize=7.4)

    x38 = np.arange(len(df38))
    ax2.bar(x38 - 0.17, df38["max_pip_ge_eqtl"], width=0.33, color=PALETTE["slate"], label="ge cis-eQTL Max PIP")
    ax2.bar(x38 + 0.17, df38["max_pip_leafcutter_txrev_sqtl"], width=0.33, color=PALETTE["teal"], label="LeafCutter/txrev sQTL Max PIP")
    ax2.set_xticks(x38)
    ax2.set_xticklabels(df38["gene_symbol"], rotation=28, ha="right", fontsize=7.8)
    ax2.set_ylabel("SuSiE Fine-Mapping Max PIP")
    ax2.set_title("B. eQTL Catalogue R8 cis-sQTL vs cis-eQTL PIP (rOnc038)")
    ax2.legend(fontsize=7.4)

    ax3.bar(
        ["1,000 Random Panels\nUnadjusted p<0.05 %", "1,000 Random Panels\nMKI67-Adj p<0.05 %", "ClinicalTrials.gov\nECOG 0-1 Gate %"],
        [
            s39["unadjusted_random_panel_nominal_p05_frac"] * 100.0,
            s39["proliferation_adjusted_random_panel_p05_frac"] * 100.0,
            s39["clinicaltrials_mean_ecog_0_1_gate_frac"] * 100.0,
        ],
        color=[PALETTE["crimson"], PALETTE["teal"], PALETTE["purple"]], width=0.48,
    )
    ax3.axhline(5.0, color="#334155", linestyle="--", linewidth=1.0, label="5% Nominal Null Rate")
    ax3.set_ylabel("Percentage (%)")
    ax3.set_title("C. Random-Panel Proliferation Trap & Trial Gate (rOnc039)")
    ax3.legend(fontsize=7.4)

    ax4.bar(
        ["Wave-1 Studies\n(rOnc000-020)", "Wave-2 Studies\n(rOnc021-040)", "Unified S1_GOLD\n(rOnc000-040)", "Cumulative\nCONN-RONC Edges"],
        [s40["wave1_studies_integrated_n"], s40["wave2_studies_integrated_n"], s40["unified_total_studies_n"], s40["cumulative_conn_ronc_edges_n"]],
        color=[PALETTE["slate"], PALETTE["teal"], PALETTE["navy"], PALETTE["gold"]], width=0.50,
    )
    ax4.set_ylabel("Verified Count")
    ax4.set_title(f"D. Unified 41-Study KG (2-Wave LOWO Brier={s40['lowo_cv_brier_unified']:.4f}, rOnc040)")
    st8 = "FigW2_08_TrackJ_Human_DRG_eQTLR8_Falsification_and_Unified_41Study_KG"
    _save_fig(fig, fig_dir, st8)
    generated.extend([f"figures/{st8}.png", f"figures/{st8}.svg"])

    return generated


def build_w2_master_summary_and_sha256_manifest(
    w2_studies: List[Dict[str, Any]],
    generated_figs: List[str],
    eg: Dict[str, Any],
    out_dir: Path,
) -> Dict[str, Any]:
    cgr = eg["cgr_enter"]
    efmap = eg["enter_fmap"]

    all_pkgs = sorted({p for s in w2_studies for p in s.get("packages_used", [])})
    tier_counts: Dict[str, int] = {}
    for s in w2_studies:
        ft = str(s.get("finding_tier", "Tier A+"))
        tier_counts[ft] = tier_counts.get(ft, 0) + 1

    s40 = next((s for s in w2_studies if s["study_id"] == "rOnc040"), {})
    master = {
        "programme": "Programme EC-2026 Wave-2 (r/Oncology 2024-2026 x cheungngo/enter-conjectures v110.0.0 x cheungngo/enter-genomics)",
        "suite_id": W2_SUITE_REVISION,
        "governance_standard": GOVERNANCE_SPEC,
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "missing_as_zero": False,
        "bar_increment": 0,
        "n_wave2_studies_planned": 20,
        "n_wave2_studies_completed": len(w2_studies),
        "n_wave2_rigor_s1_gold": sum(1 for s in w2_studies if s.get("rigor_tier") == "S1_GOLD"),
        "unified_programme_total_studies": int(s40.get("unified_total_studies_n", len(w2_studies))),
        "cumulative_public_datasets_n": int(s40.get("cumulative_deduplicated_public_datasets_n", 0)),
        "lowo_cv_brier_unified": s40.get("lowo_cv_brier_unified", 0.0),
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
            for s in w2_studies
        ],
    }
    write_strict_json(out_dir / "rOnc_W2_Master_Summary.json", master)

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
        "suite_id": W2_SUITE_REVISION,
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
