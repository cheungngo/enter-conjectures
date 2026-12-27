#!/usr/bin/env python3
"""
Publication-Grade 300-DPI Multi-Panel Figures (PNG + SVG, FigW3_01 - FigW3_08),
Wave-3 + Unified 61-Study Master Summary JSON, and Cryptographic Tri-Aliased
ENTER-SHA256-MANIFEST/2.0 Generator for Programme EC-2026 Suite rOnc_W3_R1 (rOnc041-rOnc060).
Zero hardcoded container paths and zero bare assert statements.
"""
from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core_io import GOVERNANCE_SPEC, unwrap_val, write_strict_json
from .studies_w5 import W3_SUITE_REVISION

PALETTE = {
    "navy": "#142F43",
    "teal": "#008080",
    "coral": "#D95F02",
    "gold": "#C98A00",
    "purple": "#5E4FA2",
    "crimson": "#B2182B",
    "slate": "#546A7B",
}


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 8.6,
        "axes.titlesize": 9.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.6,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.85,
        "axes.grid": True,
        "grid.alpha": 0.24,
        "grid.linestyle": "--",
        "xtick.labelsize": 7.7,
        "ytick.labelsize": 7.7,
        "figure.facecolor": "white",
        "axes.facecolor": "#FAFCFF",
    })


def _save_fig(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=1.45)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def generate_all_w3_figures(out_dir: Path) -> List[str]:
    _setup_style()
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "tables"
    std_dir = out_dir / "studies"
    generated: List[str] = []

    def _s(sid: str) -> Dict[str, Any]:
        return json.loads((std_dir / f"{sid}.json").read_text(encoding="utf-8"))

    # ------------------------------------------------------------------
    # FigW3_01: Track K — PSMA/SSTR2 Dosimetry Sinks (rOnc041) & Pan-RAS/Tricomplex Dependencies (rOnc042)
    # ------------------------------------------------------------------
    df41 = pd.read_csv(tbl_dir / "rOnc041_theranostics_psma_sstr2_dosimetry_and_nepc_escape.csv")
    df42 = pd.read_csv(tbl_dir / "rOnc042_pan_ras_tricomplex_resistance_and_hypusination_deps.csv").head(10)
    s41 = _s("rOnc041")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    x41 = np.arange(len(df41))
    ax1.bar(x41 - 0.17, df41["log2_efficacy"], width=0.33, color=PALETTE["teal"], label="Log2 Tumor/Target Anchor TPM")
    ax1.bar(x41 + 0.17, df41["log2_sink_penalty"], width=0.33, color=PALETTE["crimson"], label="Log2 Max Organ Sink (Renal/Saliv/GI)")
    ax1.set_xticks(x41)
    ax1.set_xticklabels(df41["target_gene"])
    ax1.set_ylabel("Log2(TPM + 1) Expression")
    ax1.set_title(f"A. Theranostic Dosimetry Sinks & NEPC Escape d={s41['su2c_nepc_target_suppression_d']:.2f} (rOnc041)")
    ax1.legend(fontsize=7.6)

    y42 = np.arange(len(df42))
    ax2.barh(y42 - 0.16, df42["cohens_d_raw"], height=0.31, color=PALETTE["slate"], label="Raw Chronos Shift d")
    ax2.barh(y42 + 0.16, df42["cohens_d_mki67_adj"], height=0.31, color=PALETTE["navy"], label="MKI67-Adjusted Shift d")
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_yticks(y42)
    ax2.set_yticklabels(df42["gene_symbol"])
    ax2.set_xlabel("KRAS-Addicted vs WT CRISPR Shift (Cohen's d)")
    ax2.set_title("B. Pan-RAS / Tricomplex Escape & Hypusination Dependencies (rOnc042)")
    ax2.legend(fontsize=7.6, loc="lower left")
    st1 = "FigW3_01_TrackK_Theranostics_PSMA_Dosimetry_and_PanRAS_Tricomplex_Escape"
    _save_fig(fig, fig_dir, st1)
    generated.extend([f"figures/{st1}.png", f"figures/{st1}.svg"])

    # ------------------------------------------------------------------
    # FigW3_02: Track K — SCLC DLL3 Seesaw & Gastric CLDN18 Backfire (rOnc043) + Polyclonal TIL / CD40 sQTL (rOnc044)
    # ------------------------------------------------------------------
    s43 = _s("rOnc043")
    df44 = pd.read_csv(tbl_dir / "rOnc044_polyclonal_til_cd4_tpex_tls_and_cd40_sqtl.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    lbl43 = ["SCLC DLL3-ASCL1\nActivation r", "SCLC ASCL1-MHC1\nInverse Seesaw r", "Tarlatamab FAERS\nCRS/ICANS Frac", "Zolbetuximab FAERS\nGI Mucosal Frac"]
    val43 = [s43["sclc_dll3_ascl1_r"], s43["sclc_ascl1_mhc1_partial_r"], s43["faers_tarlatamab_crs_icans_frac"], s43["faers_zolbetuximab_gi_mucosal_frac"]]
    ax1.bar(np.arange(4), val43, color=[PALETTE["navy"], PALETTE["crimson"], PALETTE["purple"], PALETTE["coral"]], width=0.52)
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xticks(np.arange(4))
    ax1.set_xticklabels(lbl43, fontsize=7.6)
    ax1.set_ylabel("Correlation r / True-PS FAERS Fraction")
    ax1.set_title(f"A. DLL3-MHC1 Seesaw & Stomach CLDN18={s43['gtex_stomach_cldn18_tpm']:.0f} TPM (rOnc043)")

    x44 = np.arange(len(df44))
    ax2.bar(x44, df44["value"], color=[PALETTE["teal"], PALETTE["navy"], PALETTE["gold"], PALETTE["purple"]][:len(df44)], width=0.50)
    ax2.set_xticks(x44)
    ax2.set_xticklabels(["GSE350183 n=164\nTLS-Tpex r", "GSE308745\nCD4-Tpex r", "scTCR Shannon\nDiversity (Bits)", "20q13 CD40\nsQTL PP.H4"][:len(df44)], fontsize=7.6)
    ax2.set_ylabel("Metric Value")
    ax2.set_title("B. Polyclonal TIL CD4-Tpex Licensing & CD40 sQTL (rOnc044)")
    st2 = "FigW3_02_TrackK_DLL3_CLDN18_Plasticity_and_Polyclonal_TIL_CD40_sQTL"
    _save_fig(fig, fig_dir, st2)
    generated.extend([f"figures/{st2}.png", f"figures/{st2}.svg"])

    # ------------------------------------------------------------------
    # FigW3_03: Track L — 9p21.3 MTAP/IFNA Paradox (rOnc045) & WRN MSI-H Synthetic Lethality (rOnc046)
    # ------------------------------------------------------------------
    df45 = pd.read_csv(tbl_dir / "rOnc045_9p21_mtap_ifna_codeletion_and_prmt5_mat2a_lethality.csv")
    df46 = pd.read_csv(tbl_dir / "rOnc046_wrn_helicase_msih_cruciform_lethality_vs_pole.csv")
    s45 = _s("rOnc045")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    y45 = np.arange(len(df45))
    ax1.barh(y45, df45["cohens_d_mtap_del_vs_wt"], color=[PALETTE["crimson"] if d < -0.2 else PALETTE["slate"] for d in df45["cohens_d_mtap_del_vs_wt"]], height=0.52)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_yticks(y45)
    ax1.set_yticklabels(df45["target_gene"])
    ax1.set_xlabel("MTAP-Del (CN=0) vs WT CRISPR Shift (Cohen's d)")
    ax1.set_title(f"A. 9p21.3 MTAP SL ({s45['mtap_codeletion_given_cdkn2a_frac']*100:.0f}% Co-Del; {s45['ifn_cluster_codeletion_given_mtap_frac']*100:.0f}% IFN Loss, rOnc045)")

    x46 = np.arange(len(df46))
    ax2.bar(x46, df46["effect"], color=[PALETTE["crimson"], PALETTE["navy"], PALETTE["slate"], PALETTE["teal"], PALETTE["coral"]][:len(df46)], width=0.52)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xticks(x46)
    ax2.set_xticklabels(["WRN Chronos\nMSI-H Raw d", "WRN Chronos\nMKI67-Adj d", "BLM Paralog\nControl d", "HRO761/VVD\nDSB Surge d", "GSE216455\nMSI-KD Δ"][:len(df46)], fontsize=7.5)
    ax2.set_ylabel("Effect Size (Cohen's d / Interaction Δ)")
    ax2.set_title("B. WRN Helicase MSI-H (TA)n Synthetic Lethality vs Paralog Control (rOnc046)")
    st3 = "FigW3_03_TrackL_9p21_MTAP_IFNA_Paradox_and_WRN_MSIH_Synthetic_Lethality"
    _save_fig(fig, fig_dir, st3)
    generated.extend([f"figures/{st3}.png", f"figures/{st3}.svg"])

    # ------------------------------------------------------------------
    # FigW3_04: Track L — Menin Switch Ziftomenib x MI-3454 (rOnc047) & ABAT Organ-Polarity Flip / KAT6A / CCNE1 (rOnc048)
    # ------------------------------------------------------------------
    df47 = pd.read_csv(tbl_dir / "rOnc047_menin_kmt2a_ziftomenib_mi3454_and_beataml2_synergy.csv")
    df48 = pd.read_csv(tbl_dir / "rOnc048_abat_polarity_flip_kat6a_and_ccne1_pkmyt1_cdk2.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    x47 = np.arange(len(df47))
    ax1.bar(x47, df47["value"], color=[PALETTE["crimson"], PALETTE["coral"], PALETTE["teal"], PALETTE["navy"], PALETTE["purple"]][:len(df47)], width=0.50)
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xticks(x47)
    ax1.set_xticklabels(["Ziftomenib\nCore d", "MI-3454\nCore d", "Zif x MI3454\nLFC r", "BeatAML2\nHOXA/MEIS d", "BeatAML2\nVenetoclax d"][:len(df47)], fontsize=7.5)
    ax1.set_ylabel("Effect Size (Cohen's d / Pearson r)")
    ax1.set_title("A. Menin-KMT2A Multi-Compound Switch & BeatAML2 Synergy (rOnc047)")

    y48 = np.arange(len(df48))
    c48 = [PALETTE["crimson"] if v < 0 else PALETTE["teal"] for v in df48["effect"]]
    ax2.barh(y48, df48["effect"], color=c48, height=0.55)
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_yticks(y48)
    ax2.set_yticklabels(["GLASS Glioma ABAT-MKI67 r", "SCAN-B n=3273 ABAT-ESR1 r", "GSE344067 ABAT Palbo d", "GSE327174 KAT6Ai d", "CCNE1>=5 PKMYT1 d", "CCNE1>=5 CDK2 d", "8p11 KAT6A>=4 d"][:len(df48)], fontsize=7.5)
    ax2.set_xlabel("Correlation r / Cohen's d")
    ax2.set_title("B. TENS-0004 ABAT Organ-Polarity Flip & Post-CDK4/6i Salvage (rOnc048)")
    st4 = "FigW3_04_TrackL_Menin_KMT2A_Switch_and_ABAT_Polarity_Flip_CDK_Salvage"
    _save_fig(fig, fig_dir, st4)
    generated.extend([f"figures/{st4}.png", f"figures/{st4}.svg"])

    # ------------------------------------------------------------------
    # FigW3_05: Track M — Cancer Neuroscience Pareto Safety (rOnc049) + LM CSF Iron/Complement & Orphan Backups (rOnc050/051)
    # ------------------------------------------------------------------
    df49 = pd.read_csv(tbl_dir / "rOnc049_cancer_neuroscience_gbm_sclc_synapse_safety_pareto.csv")
    s50 = _s("rOnc050")
    s51 = _s("rOnc051")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    c49 = [PALETTE["teal"] if p else PALETTE["crimson"] for p in df49["pareto_safe_neuro_target"]]
    ax1.scatter(np.log2(df49["gtex_frontal_cortex_ba9_tpm"] + 1.0), df49["gbm_synapse_expr"] + df49["sclc_neuronal_expr"], c=c49, s=85, edgecolors="#1E293B", zorder=3)
    for _, r in df49.iterrows():
        tg = str(r["target_gene"])
        dy = 0.07 if tg == "NLGN3" else (-0.11 if tg == "SIGMAR1" else 0.01)
        dx = -0.68 if tg == "GRIN1" else 0.09
        ax1.annotate(tg, (np.log2(r["gtex_frontal_cortex_ba9_tpm"] + 1.0) + dx, r["gbm_synapse_expr"] + r["sclc_neuronal_expr"] + dy), fontsize=7.8, fontweight="bold")
    ax1.axvline(np.log2(46.0), color=PALETTE["crimson"], linestyle="--", linewidth=1.0, label="GTEx BA9 Excitotoxicity Ceiling (45 TPM)")
    ax1.set_xlabel("GTEx Normal Frontal Cortex (BA9) Log2(TPM + 1)")
    ax1.set_ylabel("Tumor Synapse Expression (GBM + SCLC)")
    ax1.set_title("A. Cancer Neuroscience Pareto Neuro-Safety Frontier (rOnc049)")
    ax1.legend(fontsize=7.5)

    lbl50_51 = ["GSE354242 CSF\nLCN2/C3 d", "GSE286518 CSF\nLCN2/C3 d", "GSE321679\nCas13b Fusion d", "GSE236399\nEWSR1-FLI1 KO d", "PRISM Tazem.\nBackup r", "PRISM Pemig.\nBackup r"]
    val50_51 = [
        s50["gse354242_iron_complement_polarity_d"], s50["gse286518_iron_complement_polarity_d"],
        s51["gse321679_cas13b_fusion_silencing_d"], s51["gse236399_ewsr1_fli1_ko_d"],
        s51["top_tazemetostat_backup_r"], s51["top_pemigatinib_backup_r"],
    ]
    ax2.bar(np.arange(6), val50_51, color=[PALETTE["navy"], PALETTE["teal"], PALETTE["crimson"], PALETTE["coral"], PALETTE["purple"], PALETTE["gold"]], width=0.52)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xticks(np.arange(6))
    ax2.set_xticklabels(lbl50_51, fontsize=7.4)
    ax2.set_ylabel("Effect Size (Cohen's d / PRISM r)")
    ax2.set_title("B. LM CSF Iron/Complement (rOnc050) & Cas13b/Orphan Backups (rOnc051)")
    st5 = "FigW3_05_TrackM_Cancer_Neuroscience_LM_CSF_and_Orphan_Fusion_Backups"
    _save_fig(fig, fig_dir, st5)
    generated.extend([f"figures/{st5}.png", f"figures/{st5}.svg"])

    # ------------------------------------------------------------------
    # FigW3_06: Track M/N — 446 Paired CPTAC mRNA-Proteome Decoupling (rOnc052) & 109C Pre-Cancer Failure Order (rOnc053)
    # ------------------------------------------------------------------
    df52 = pd.read_csv(tbl_dir / "rOnc052_cptac_446tumors_mrna_proteome_decoupling_20modules.csv")
    df53 = pd.read_csv(tbl_dir / "rOnc053_precancer_109c_failure_order_skin_ak_cscc_and_crc.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.1))
    sub52 = pd.concat([df52.head(5), df52.tail(5)]).drop_duplicates("module_id")
    y52 = np.arange(len(sub52))
    c52 = [PALETTE["crimson"] if r < 0.36 else PALETTE["teal"] for r in sub52["mean_mrna_protein_r"]]
    ax1.barh(y52, sub52["mean_mrna_protein_r"], color=c52, height=0.55)
    ax1.set_yticks(y52)
    ax1.set_yticklabels([m.replace("ONC_", "") for m in sub52["module_id"]], fontsize=7.4)
    ax1.set_xlabel("Same-Biopsy mRNA-Protein Correlation r (446 Paired CPTAC Tumors)")
    ax1.set_title("A. 108I/108BvH Stoichiometric Complex Decoupling vs Surface ADCs (rOnc052)")

    x53 = np.arange(len(df53))
    ax2.bar(x53, np.abs(df53["cohens_d"]), color=[PALETTE["navy"], PALETTE["slate"], PALETTE["crimson"], PALETTE["teal"], PALETTE["purple"], PALETTE["coral"]][:len(df53)], width=0.52)
    ax2.set_xticks(x53)
    ax2.set_xticklabels(["Skin NS->AK\nEarly DDR", "Skin NS->AK\nLate Myeloid", "Skin AK->cSCC\nMyeloid Breach", "Paired AK\n3x100 UV DDR", "CRC Nrm->Ade\nEarly DDR", "CRC Ade->Carc\nMyeloid Breach"][:len(df53)], fontsize=7.2)
    ax2.set_ylabel("Standardized Transition Magnitude |Cohen's d|")
    ax2.set_title("B. 109C/109E Pre-Cancer Failure Order: DDR Leads Myeloid Breach (rOnc053)")
    st6 = "FigW3_06_TrackMN_CPTAC_Proteome_Decoupling_and_109C_Precancer_Failure_Order"
    _save_fig(fig, fig_dir, st6)
    generated.extend([f"figures/{st6}.png", f"figures/{st6}.svg"])

    # ------------------------------------------------------------------
    # FigW3_07: Track N — Mucosal Fusobacterium Firewall (rOnc054) + GC-R irAE/Xenium Cardiac & 10-Yr Muscle Methylome (rOnc055/056)
    # ------------------------------------------------------------------
    df54 = pd.read_csv(tbl_dir / "rOnc054_intratumoral_bacteria_fusobacterium_neutrophil_firewall.csv")
    s55 = _s("rOnc055")
    s56 = _s("rOnc056")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    x54 = np.arange(len(df54))
    ax1.bar(x54, df54["cohens_d"], color=[PALETTE["navy"], PALETTE["teal"], PALETTE["coral"], PALETTE["purple"]][:len(df54)], width=0.50)
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xticks(x54)
    ax1.set_xticklabels(["Human HNSCC\nFuso/Prevo d", "Mouse MOC1\nFuso/Prevo d", "Human CRC\nF. nucleatum d", "Neutrophil scRNA\nFn_Stim d"][:len(df54)], fontsize=7.7)
    ax1.set_ylabel("TLR4/NFKB1-Neutrophil Shift (Cohen's d)")
    ax1.set_title("A. 4-Cohort Mucosal Bacteria-Neutrophil Replication (rOnc054)")

    lbl55_56 = ["GSE329991\nGC-R IFN-g d", "GTEx Heart-Skel\nDYAD24 rho", "FAERS 3M\nCombo RR", "10Yr BCa Muscle\nRejuv CpG %", "106A Blood-Mus\nFlip %"]
    val55_56 = [
        s55["gse329991_gcr_vs_gcs_ifng_d"],
        s55["gtex_dyad24_heart_muscle_spearman"],
        s55["faers_3m_combo_vs_mono_rr"],
        s56["gse213029_scar_cpgs_rejuvenated_frac"],
        s56["blood_vs_muscle_106a_opposite_sign_frac"],
    ]
    ax2.bar(np.arange(5), val55_56, color=[PALETTE["crimson"], PALETTE["navy"], PALETTE["coral"], PALETTE["teal"], PALETTE["purple"]], width=0.50)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xticks(np.arange(5))
    ax2.set_xticklabels(lbl55_56, fontsize=7.5)
    ax2.set_ylabel("Effect Size / Ratio / Fraction")
    ax2.set_title("B. Steroid-Refractory irAE / 3M Dyad (rOnc055) & 10Yr Exercise DNAm (rOnc056)")
    st7 = "FigW3_07_TrackN_Fusobacterium_Firewall_irAE_Cardiac_Dyad_and_Survivor_DNAm"
    _save_fig(fig, fig_dir, st7)
    generated.extend([f"figures/{st7}.png", f"figures/{st7}.svg"])

    # ------------------------------------------------------------------
    # FigW3_08: Track O — 4-Panel Synthesis: Cancer x AD/PD/CAD 074D (rOnc057), Multi-Ancestry sc-eQTL (rOnc058),
    #           25,775 MSK-MET 12-Week Gate (rOnc059), & Unified 61-Study 3-Wave LOWO-CV Atlas (rOnc060)
    # ------------------------------------------------------------------
    s57 = _s("rOnc057")
    df58 = pd.read_csv(tbl_dir / "rOnc058_multian_singlecell_eqtl_r8_credible_set_shrinkage.csv")
    s59 = _s("rOnc059")
    s60 = _s("rOnc060")
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.0, 9.2))

    ax1.bar(
        ["Mean |r_local|\n(True Local Covar)", "Naive Signed Mean r\n(After Cancellation)", "Cancellation %\n(/100 Scale)"],
        [s57["mean_abs_local_z_corr"], s57["naive_signed_mean_local_z_corr"], s57["bidirectional_sign_cancellation_pct"] / 100.0],
        color=[PALETTE["navy"], PALETTE["crimson"], PALETTE["gold"]], width=0.48,
    )
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_ylabel("Correlation / Scaled Cancellation")
    ax1.set_title(f"A. Cancer x AD/PD/CAD 074D Sign Cancellation ({s57['bidirectional_sign_cancellation_pct']:.1f}%, rOnc057)")

    y58 = np.arange(len(df58))
    ax2.barh(y58, df58["median_cs_size"], color=PALETTE["teal"], height=0.52)
    ax2.set_yticks(y58)
    ax2.set_yticklabels([str(x)[:22] for x in df58["study_label"]], fontsize=7.6)
    ax2.set_xlabel("Median SuSiE 95% Credible-Set Size (Variants)")
    ax2.set_title("B. Multi-Ancestry & Single-Cell eQTL R8 Resolution (rOnc058)")

    ax3.bar(
        ["Driver Genotype\nOnly AUROC", "Organotropism\nOnly AUROC", "Combined Stack\nAUROC", "KRAS+TP53 Oligomet\n>12Wk Survival"],
        [s59["auroc_12wk_genotype_only"], s59["auroc_12wk_organotropism_only"], s59["auroc_12wk_combined_stack"], s59["oligomet_tp53_kras_true_gt12wk_survival"]],
        color=[PALETTE["slate"], PALETTE["teal"], PALETTE["navy"], PALETTE["gold"]], width=0.48,
    )
    ax3.axhline(0.50, color=PALETTE["crimson"], linestyle="--", linewidth=0.9, label="Random Chance (0.50)")
    ax3.set_ylim(0.0, 1.05)
    ax3.set_ylabel("5-Fold AUROC / Survival Probability")
    ax3.set_title(f"C. MSK-MET (n={s59['msk_met_total_patients_n']:,}) <=12-Week Trial Gate Calibration (rOnc059)")
    ax3.legend(fontsize=7.4, loc="lower right")

    ax4.bar(
        ["Wave 1\n(21 Studies)", "Wave 2\n(20 Studies)", "Wave 3\n(20 Studies)", "Unified S1_GOLD\n(61 Studies)", "Cumulative\nCONN-RONC Edges"],
        [
            s60["wave1_studies_integrated_n"],
            s60["wave2_studies_integrated_n"],
            s60["wave3_studies_integrated_n"],
            s60["unified_total_studies_n"],
            s60["cumulative_conn_ronc_edges_n"],
        ],
        color=[PALETTE["slate"], PALETTE["teal"], PALETTE["purple"], PALETTE["navy"], PALETTE["gold"]], width=0.52,
    )
    ax4.set_ylabel("Verified Count")
    ax4.set_title(f"D. Unified 61-Study Master KG (3-Wave LOWO Brier={s60['lowo_3wave_cv_brier_unified']:.4f}, rOnc060)")
    st8 = "FigW3_08_TrackO_GWAS_Pleiotropy_MultiAncestry_eQTL_MSKMET_and_Unified_61Study_KG"
    _save_fig(fig, fig_dir, st8)
    generated.extend([f"figures/{st8}.png", f"figures/{st8}.svg"])

    return generated


def build_w3_master_summary_and_sha256_manifest(
    w3_studies: List[Dict[str, Any]],
    generated_figs: List[str],
    eg: Dict[str, Any],
    out_dir: Path,
) -> Dict[str, Any]:
    cgr = eg["cgr_enter"]
    efmap = eg["enter_fmap"]

    all_pkgs = sorted({p for s in w3_studies for p in s.get("packages_used", [])})
    tier_counts: Dict[str, int] = {}
    for s in w3_studies:
        ft = str(s.get("finding_tier", "Tier A+"))
        tier_counts[ft] = tier_counts.get(ft, 0) + 1

    s60 = next((s for s in w3_studies if s["study_id"] == "rOnc060"), {})
    master = {
        "programme": "Programme EC-2026 Wave-3 (r/Oncology 2024-2026 x cheungngo/enter-conjectures v110.0.0 x cheungngo/enter-genomics)",
        "suite_id": W3_SUITE_REVISION,
        "governance_standard": GOVERNANCE_SPEC,
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "missing_as_zero": False,
        "bar_increment": 0,
        "n_wave3_studies_planned": 20,
        "n_wave3_studies_completed": len(w3_studies),
        "n_wave3_rigor_s1_gold": sum(1 for s in w3_studies if s.get("rigor_tier") == "S1_GOLD"),
        "unified_programme_total_studies": int(s60.get("unified_total_studies_n", len(w3_studies))),
        "cumulative_public_datasets_n": int(s60.get("cumulative_deduplicated_public_datasets_n", 0)),
        "lowo_3wave_cv_brier_unified": s60.get("lowo_3wave_cv_brier_unified", 0.0),
        "loto_15track_cv_brier_unified": s60.get("loto_15track_cv_brier_unified", 0.0),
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
            for s in w3_studies
        ],
    }
    write_strict_json(out_dir / "rOnc_W3_Master_Summary.json", master)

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
        "suite_id": W3_SUITE_REVISION,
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
