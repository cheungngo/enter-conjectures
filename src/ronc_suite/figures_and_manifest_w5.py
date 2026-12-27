#!/usr/bin/env python3
"""
Publication-Grade 300-DPI Multi-Panel Figures (PNG + SVG, FigW5_01 - FigW5_08),
Wave-5 + Unified 101-Study Century Master Summary JSON, and Cryptographic Tri-Aliased
ENTER-SHA256-MANIFEST/2.0 Generator for Programme EC-2026 Suite rOnc_W5_R1 (rOnc081-rOnc100).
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
from .studies_w9 import W5_SUITE_REVISION

PALETTE = {
    "navy": "#0F172A",
    "teal": "#0F766E",
    "coral": "#C2410C",
    "gold": "#B45309",
    "indigo": "#4338CA",
    "crimson": "#9F1239",
    "slate": "#475569",
    "emerald": "#047857",
}


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.3,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.4,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.85,
        "axes.grid": True,
        "grid.alpha": 0.23,
        "grid.linestyle": "--",
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 7.6,
        "figure.facecolor": "white",
        "axes.facecolor": "#F8FAFC",
    })


def _save_fig(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=1.50)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def generate_all_w5_figures(out_dir: Path) -> List[str]:
    _setup_style()
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "tables"
    std_dir = out_dir / "studies"
    generated: List[str] = []

    def _s(sid: str) -> Dict[str, Any]:
        return json.loads((std_dir / f"{sid}.json").read_text(encoding="utf-8"))

    # FigW5_01: Track U Part 1 — Nuclear Pore/XPO1 Essentiality & Selinexor (rOnc081) + BARD1/PARG & MEDIOLA Biopsies (rOnc082)
    df81 = pd.read_csv(tbl_dir / "rOnc081_nup93_xpo1_selinexor_and_lmna_cd40_bridge.csv")
    s82 = _s("rOnc082")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    cols81 = [PALETTE["crimson"] if v < -1.0 else (PALETTE["coral"] if v < -0.5 else PALETTE["slate"]) for v in df81["median_chronos"]]
    ax1.barh(df81["gene"], df81["median_chronos"], color=cols81, height=0.60)
    ax1.axvline(-0.50, color=PALETTE["gold"], linestyle="--", linewidth=1.0, label="Pan-Lethal Barrier (-0.50)")
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xlabel("DepMap 24Q4 Median CRISPR Chronos Score")
    ax1.set_title("A. Nuclear Pore / XPO1 Pan-Essential Barrier vs Lamina (rOnc081)")
    ax1.legend(fontsize=7.4, loc="lower left")

    lbl82 = ["DepMap BRCA1-BARD1\nCo-Essential r", "TCGA-OV BRCA1-BARD1\nmRNA r", "MEDIOLA OT1\nOlaparib STING d", "MEDIOLA OT2\nOlap+Durva STING d"]
    val82 = [
        s82["depmap_brca1_bard1_coessentiality_r"],
        s82["tcga_ov_brca1_bard1_expr_r"],
        s82["mediola_ot1_olaparib_sting_mhci_d"],
        s82["mediola_ot2_olaparib_durva_sting_mhci_d"],
    ]
    ax2.bar(lbl82, val82, color=[PALETTE["indigo"], PALETTE["navy"], PALETTE["teal"], PALETTE["emerald"]], width=0.52)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_ylabel("Correlation r or Cohen's d")
    ax2.set_title(f"B. BARD1 BRIDGE-018 & MEDIOLA n={s82['mediola_gse341672_total_biopsies_n']} Serial Biopsies (rOnc082)")
    st1 = "FigW5_01_TrackU_NuclearPore_XPO1_and_BARD1_MEDIOLA_Serial_Biopsies"
    _save_fig(fig, fig_dir, st1)
    generated.extend([f"figures/{st1}.png", f"figures/{st1}.svg"])

    # FigW5_02: Track U Part 2 — NAMPT/NAPRT Synthetic Lethality (rOnc083) + SWI/SNF & Valemetostat/HDAC1 (rOnc084)
    s83 = _s("rOnc083")
    s84 = _s("rOnc084")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    lbl83 = ["NAMPT Median\nChronos", "NAPRT Median\nChronos", "NAPRT-Low vs Intact\nFK866 Kill d", "OT-82 NAMPTi\nTPE/DDR d", "GTEx Liver/Brain\nNAPRT Ratio / 25"]
    ratio_lb = float(s83["gtex_liver_naprt_tpm"]) / max(float(s83["gtex_brain_median_naprt_tpm"]), 0.1) / 25.0
    val83 = [
        s83["depmap_nampt_median_chronos"],
        s83["depmap_naprt_median_chronos"],
        s83["prism_naprt_silenced_vs_intact_fk866_d"],
        s83["gse319723_ot82_tpe_ddr_d"],
        ratio_lb,
    ]
    ax1.bar(lbl83, val83, color=[PALETTE["crimson"], PALETTE["slate"], PALETTE["coral"], PALETTE["navy"], PALETTE["teal"]], width=0.52)
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_ylabel("Chronos / Cohen's d / Scaled Organ Ratio")
    ax1.set_title("A. NAMPT-NAPRT Preiss-Handler Rescue & OT-82 Collapse (rOnc083)")

    lbl84 = [
        "SMARCA4-Mut ->\nSMARCA2 Chronos d",
        "ARID1A-Mut ->\nARID1B Chronos d",
        "Valemetostat\nEZH1/2i MHC-I d",
        "Tazemetostat\nEZH2i MHC-I d",
        "HYP-EC-0034 HDAC1\nvs MHC-I Adj r",
    ]
    val84 = [
        s84["depmap_smarca4_to_smarca2_chronos_d"],
        s84["depmap_arid1a_to_arid1b_chronos_d"],
        s84["gse359002_valemetostat_mhci_d"],
        s84["gse335381_tazemetostat_mhci_d"],
        s84["hyp_ec_0034_hdac1_mhci_mki67_adj_r"],
    ]
    ax2.barh(lbl84, val84, color=[PALETTE["crimson"] if v < 0 else PALETTE["teal"] for v in val84], height=0.56)
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xlabel("Cohen's d or Proliferation-Adjusted Partial r")
    ax2.set_title("B. SWI/SNF Paralog Lethality, Valemetostat & HYP-EC-0034 (rOnc084)")
    st2 = "FigW5_02_TrackU_NAMPT_NAPRT_PreissHandler_and_SWISNF_Valemetostat_Epigenetics"
    _save_fig(fig, fig_dir, st2)
    generated.extend([f"figures/{st2}.png", f"figures/{st2}.svg"])

    # FigW5_03: Track V Part 1 — LAG-3 vs TIGIT/CD226 Hierarchy (rOnc085) & ECHO-301 IL4I1/TDO2-AHR Escape (rOnc086)
    s85 = _s("rOnc085")
    s86 = _s("rOnc086")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    lbl85 = [
        "SKCM LAG3-CD8\nIFNG r",
        "LUAD TIGIT-FOXP3\nCD8-Adj r",
        "PVR/CD226 Theft\nLUAD vs SKCM d",
        "HCC Anti-TIGIT\nMono d",
        "HCC Dual PD1+\nTIGIT d",
    ]
    val85 = [
        s85["tcga_skcm_lag3_cd8_ifng_r"],
        s85["tcga_luad_tigit_foxp3_cd8_adj_r"],
        s85["pvr_over_cd226_luad_vs_skcm_d"],
        s85["gse265769_tigit_mono_d"],
        s85["gse265769_pd1_plus_tigit_d"],
    ]
    ax1.barh(lbl85, val85, color=[PALETTE["teal"], PALETTE["coral"], PALETTE["crimson"], PALETTE["slate"], PALETTE["emerald"]], height=0.56)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xlabel("Correlation r or Cohen's d")
    ax1.set_title("A. LAG-3 vs TIGIT-CD226-PVR Costimulatory Theft Hierarchy (rOnc085)")

    lbl86 = [
        "SKCM IFNG->\nIL4I1 r",
        "SKCM IL4I1->AHR\n(IDO1-Adj r)",
        "SKCM TDO2->AHR\n(IDO1-Adj r)",
        "DFCI IL4I1->AHR\n(IDO1-Adj r)",
        "AT0174 Dual\nTDO2/IDO1i d",
    ]
    val86 = [
        s86["tcga_skcm_ifng_il4i1_r"],
        s86["tcga_skcm_il4i1_ahr_ido1_controlled_r"],
        s86["tcga_skcm_tdo2_ahr_ido1_controlled_r"],
        s86["dfci_melanoma_il4i1_ahr_ido1_controlled_r"],
        s86["gse253238_at0174_dual_tdo2_ido1_d"],
    ]
    ax2.bar(lbl86, val86, color=[PALETTE["crimson"], PALETTE["coral"], PALETTE["gold"], PALETTE["indigo"], PALETTE["teal"]], width=0.52)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_ylabel("Partial r or Cohen's d")
    ax2.set_title("B. ECHO-301 Post-Mortem: IL4I1 & TDO2 Bypass IDO1 Blockade (rOnc086)")
    st3 = "FigW5_03_TrackV_LAG3_vs_TIGIT_Hierarchy_and_ECHO301_IL4I1_AHR_Escape"
    _save_fig(fig, fig_dir, st3)
    generated.extend([f"figures/{st3}.png", f"figures/{st3}.svg"])

    # FigW5_04: Track V Part 2 — Gamma-Delta / MAIT B2M-Null Rescue (rOnc087) & Spatial GeoMx TLS / HYP-EC-0026 Complement (rOnc088)
    s87 = _s("rOnc087")
    s88 = _s("rOnc088")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    lbl87 = [
        "CRC B2M-Null\nB2M Collapse d",
        "B2M-Null BTN3A1+\nMR1 Retention d",
        "Human Vd2 gdT\nVenetoclax FAO d",
        "HYP-EC-0035 IL7R\nMemory r x 4",
        "HYP-EC-0046 CD40-\nNDUFS1 r x 4",
    ]
    val87 = [
        s87["tcga_crc_b2m_collapse_d"],
        s87["tcga_crc_btn3a1_mr1_retention_in_b2m_null_d"],
        s87["gse306605_venetoclax_gammadelta_fao_d"],
        s87["hyp_ec_0035_il7r_memory_partial_r"] * 4.0,
        s87["hyp_ec_0046_cd40_ndufs1_partial_r"] * 4.0,
    ]
    ax1.barh(lbl87, val87, color=[PALETTE["crimson"] if v < -0.5 else PALETTE["teal"] for v in val87], height=0.56)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xlabel("Cohen's d or Scaled Partial r (x 4)")
    ax1.set_title("A. BTN3A1/MR1 Retention in B2M-Deficient CRC & gdT FAO (rOnc087)")

    lbl88 = [
        "GeoMx CD20+ TLS\nvs Tumor d",
        "GeoMx CD20+ TLS\nvs CD45+ Non-B d",
        "Spatial B-to-Tumor\nGradient r x 3",
        "HYP-EC-0026 SARC\nC4A/TLS->CD8 r x 3",
    ]
    val88 = [
        s88["geomx_cd20_tls_vs_tumor_d"],
        s88["geomx_cd20_tls_vs_cd45pos_d"],
        s88["spatial_gradient_r"] * 3.0,
        s88["hyp_ec_0026_sarc_tls_c4a_to_cd8_r"] * 3.0,
    ]
    ax2.bar(lbl88, val88, color=[PALETTE["indigo"], PALETTE["navy"], PALETTE["teal"], PALETTE["gold"]], width=0.52)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_ylabel("Cohen's d or Scaled r (x 3)")
    ax2.set_title(f"B. {s88['geomx_total_spatial_aois_n']} Human Lung Spatial GeoMx AOIs & HYP-EC-0026 C4A TLS (rOnc088)")
    st4 = "FigW5_04_TrackV_GammaDelta_B2M_Rescue_and_GeoMx_Spatial_TLS_Complement"
    _save_fig(fig, fig_dir, st4)
    generated.extend([f"figures/{st4}.png", f"figures/{st4}.svg"])

    # FigW5_05: Track W — Bone Met (rOnc089), Perineural Schwann & ACC NOTCH1 (rOnc090), CPTAC NBR1 (rOnc091) & 2,636-Sample TEP Audit (rOnc092)
    s89 = _s("rOnc089")
    s90 = _s("rOnc090")
    s91 = _s("rOnc091")
    s92 = _s("rOnc092")
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.0, 8.8))

    lbl89 = ["SU2C Bone vs Visc\n083F Calcium d", "SU2C Bone vs Visc\nT-Cell Desert d", "GSE147322 Met vs\nPrimary d", "Breast TGFB/BMP\nOsteotropism d"]
    val89 = [
        s89["su2c_bone_vs_visceral_083f_osteo_calcium_d"],
        s89["su2c_bone_vs_visceral_tcell_exclusion_d"],
        s89["gse147322_met_vs_primary_d"],
        s89["gse336681_tgfb_bmp_osteotropism_d"],
    ]
    ax1.bar(lbl89, val89, color=[PALETTE["coral"], PALETTE["crimson"], PALETTE["navy"], PALETTE["gold"]], width=0.52)
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_ylabel("Cohen's d")
    ax1.set_title("A. Bone Metastasis 083F Calcium Niche & T-Cell Desert (rOnc089)")

    lbl90 = ["PDAC Schwann PNI\nGSE303707 d", "PAAD PNI-STMN2\nBRIDGE-016 r x 3", "ACC n=1,049 NOTCH1\nSurvival Collapse d", "ACC Organoid vs\nPrimary MYB d"]
    val90 = [
        s90["gse303707_schwann_pni_perturbation_d"],
        s90["tcga_paad_pni_bridge016_stmn2_partial_r"] * 3.0,
        s90["acc_2019_notch1_vs_wt_os_d"],
        s90["gse319175_acc_organoid_vs_tumor_d"],
    ]
    ax2.barh(lbl90, val90, color=[PALETTE["teal"], PALETTE["indigo"], PALETTE["crimson"], PALETTE["slate"]], height=0.55)
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_title("B. Perineural Schwann STMN2 Bridge & ACC NOTCH1 Collapse (rOnc090)")

    lbl91 = ["MAPKi+HCQ/VPS34i\nMitotic d", "MAPKi+HCQ/VPS34i\nMHC-I/STING d", "CPTAC NBR1 vs\nMHC-I Protein r x 3", "HYP-EC-0027 C9orf72\nSTING Protein r x 3"]
    val91 = [
        s91["gse275078_mapki_hcq_mitotic_collapse_d"],
        s91["gse275078_mapki_hcq_mhci_sting_d"],
        s91["cptac_paad_nbr1_vs_mhci_protein_residual_r"] * 3.0,
        s91["hyp_ec_0027_c9orf72_sting_protein_r"] * 3.0,
    ]
    ax3.barh(lbl91, val91, color=[PALETTE["crimson"] if v < 0 else PALETTE["teal"] for v in val91], height=0.55)
    ax3.axvline(0.0, color="#334155", linewidth=0.8)
    ax3.set_title("C. CPTAC Mass-Spec NBR1 MHC-I Regulation & MAPKi+HCQ (rOnc091)")

    lbl92 = [
        "GSE68086\nDiscovery AUROC",
        "GSE183635 vs\nHealthy AUROC",
        "GSE183635 vs\nInflam AUROC",
        "Spec@80%Sens\nHealthy",
        "Spec@80%Sens\nInflammatory",
    ]
    val92 = [
        s92["gse68086_discovery_auroc"] * 100.0,
        s92["gse183635_out_of_cohort_vs_healthy_auroc"] * 100.0,
        s92["gse183635_out_of_cohort_vs_inflammatory_auroc"] * 100.0,
        s92["specificity_at_80sens_healthy"] * 100.0,
        s92["specificity_at_80sens_inflammatory"] * 100.0,
    ]
    ax4.bar(lbl92, val92, color=[PALETTE["navy"], PALETTE["teal"], PALETTE["coral"], PALETTE["emerald"], PALETTE["crimson"]], width=0.52)
    ax4.axhline(50.0, color="#334155", linestyle="--", linewidth=0.8)
    ax4.set_ylabel("AUROC or Specificity (%)")
    ax4.set_title(f"D. {s92['total_human_tep_samples_n']}-Sample TEP Audit: Non-Cancer Inflammatory Drop (rOnc092)")
    st5 = "FigW5_05_TrackW_BoneMet_Perineural_CPTAC_NBR1_and_2636Sample_TEP_Audit"
    _save_fig(fig, fig_dir, st5)
    generated.extend([f"figures/{st5}.png", f"figures/{st5}.svg"])

    # FigW5_06: Track X — Endocrine ACC/PCPG/PanNET (rOnc093), GIST 1,151 (rOnc094), Mesothelioma Seesaw (rOnc095) & Endometrial Ancestry/CCNE1 (rOnc096)
    s93 = _s("rOnc093")
    s94 = _s("rOnc094")
    s95 = _s("rOnc095")
    s96 = _s("rOnc096")
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.0, 8.8))

    lbl93 = ["TCGA-ACC Steroid\nvs CD8 r x 4", "H295R DFO\nSteroid/FDX1 d", "PCPG Cluster 1 vs 2\nEPAS1/HIF2A d", "GTEx GPR139 Peak\nTPM x 5"]
    val93 = [
        s93["tcga_acc_steroid_vs_cd8_wnt_adj_r"] * 4.0,
        s93["gse344889_h295r_dfo_steroid_fdx1_d"],
        s93["tcga_pcpg_cluster1_vs_cluster2_epas1_d"],
        s93["hyp_ec_0033_gtex_gpr139_neuroendocrine_peak_tpm"] * 5.0,
    ]
    ax1.bar(lbl93, val93, color=[PALETTE["crimson"], PALETTE["slate"], PALETTE["teal"], PALETTE["indigo"]], width=0.52)
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_title("A. Adrenocortical Steroid Desert, PCPG HIF-2a & GPR139 (rOnc093)")

    lbl94 = ["KIT Mutant\nPatients", "PDGFRA Mutant\nPatients", "SDH/NF1/BRAF\nWT-GIST", "Polyclonal\nMulti-KIT", "ATP-Pocket +\nA-Loop Calls"]
    val94 = [
        s94["kit_mutant_patients_n"],
        s94["pdgfra_mutant_patients_n"],
        s94["sdh_nf1_braf_patients_n"],
        s94["polyclonal_multi_kit_patients_n"],
        s94["secondary_atp_pocket_v654_t670_calls_n"] + s94["secondary_activation_loop_d816_a829_calls_n"],
    ]
    ax2.barh(lbl94, val94, color=[PALETTE["navy"], PALETTE["teal"], PALETTE["gold"], PALETTE["coral"], PALETTE["crimson"]], height=0.56)
    ax2.set_xlabel(f"Deduplicated MSK GIST Patients / Calls (n={s94['msk_gist_094i_deduplicated_patients_n']})")
    ax2.set_title(f"B. GIST KITxPDGFRA Mutex (OR={s94['kit_x_pdgfra_fisher_or']:.3f}) & Polyclonal Escape (rOnc094)")

    lbl95 = ["DepMap NF2/LATS2->\nTEAD/YAP Chronos d", "sgNF2 De Novo\nPyrimidine/YAP d", "Epithelioid\nMSLN/TROP2 ADC d", "Sarcomatoid/Biphasic\nPD-L1/YAP IO d"]
    val95 = [
        s95["depmap_nf2_to_tead_yap_chronos_d"],
        s95["gse295651_sgnf2_pyrimidine_yap_d"],
        s95["tcga_meso_epithelioid_msln_trop2_d"],
        s95["tcga_meso_sarcomatoid_pdl1_yap_d"],
    ]
    ax3.barh(lbl95, val95, color=[PALETTE["crimson"], PALETTE["coral"], PALETTE["teal"], PALETTE["indigo"]], height=0.56)
    ax3.axvline(0.0, color="#334155", linewidth=0.8)
    ax3.set_title("C. Mesothelioma NF2-TEAD Lethality & Histologic ADC/IO Seesaw (rOnc095)")

    lbl96 = ["Black UCEC\np53abn (%)", "White UCEC\np53abn (%)", "CCNE1->CDK2\nChronos |r| x100", "CCNE1->PKMYT1\nChronos |r| x100", "CPTAC CCNE1\nmRNA-Prot r x100"]
    val96 = [
        s96["msk_ucec_black_p53abn_frac"] * 100.0,
        s96["msk_ucec_white_p53abn_frac"] * 100.0,
        abs(s96["depmap_ccne1_cn_to_cdk2_chronos_r"]) * 100.0,
        abs(s96["depmap_ccne1_cn_to_pkmyt1_chronos_r"]) * 100.0,
        s96["cptac_ucec_ccne1_mrna_protein_r"] * 100.0,
    ]
    ax4.bar(lbl96, val96, color=[PALETTE["crimson"], PALETTE["slate"], PALETTE["navy"], PALETTE["indigo"], PALETTE["teal"]], width=0.52)
    ax4.set_ylabel("Prevalence (%) or |r| x 100")
    ax4.set_title(f"D. Endometrial Ancestry p53abn OR={s96['msk_ucec_black_vs_white_p53abn_or']:.2f} & CCNE1-CDK2/PKMYT1 (rOnc096)")
    st6 = "FigW5_06_TrackX_Endocrine_GIST1151_Mesothelioma_and_Endometrial_Ancestry"
    _save_fig(fig, fig_dir, st6)
    generated.extend([f"figures/{st6}.png", f"figures/{st6}.svg"])

    # FigW5_07: Track Y Part 1 — DTP Drug-Holiday Hysteresis (rOnc097), 5-Ancestry PGx (rOnc098) & 3D HiChIP / STAG2 Cohesin (rOnc099)
    s97 = _s("rOnc097")
    df98 = pd.read_csv(tbl_dir / "rOnc098_5ancestry_1000g_dpyd_ugt1a1_nudt15_tpmt_and_faers.csv")
    s99 = _s("rOnc099")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.2, 4.8))

    lbl97 = ["PC9 Osimertinib\nMitotic Arrest d", "PC9 Osimertinib\nPersister Scar d", "AXL-YAP1->\nAPOBEC3A r x 3", "6-Thio-dG DTP\nMitotic LFC"]
    val97 = [
        s97["gse335846_osimertinib_mitotic_arrest_d"],
        s97["gse335846_osimertinib_persister_surge_d"],
        s97["gse333379_axl_yap1_apobec3a_r"] * 3.0,
        s97["gse308782_6thiodg_dtp_mitotic_lfc"],
    ]
    ax1.barh(lbl97, val97, color=[PALETTE["teal"] if v < 0 else PALETTE["coral"] for v in val97], height=0.55)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_title("A. 083G DTP Hysteresis & APOBEC3A (rOnc097)")

    pops = list(df98["superpopulation"])
    x98 = np.arange(len(pops))
    ax2.bar(x98 - 0.18, df98["nudt15_star3_af"] * 100.0, width=0.35, color=PALETTE["crimson"], label="NUDT15*3 AF (%)")
    ax2.bar(x98 + 0.18, df98["tpmt_star3c_af"] * 100.0, width=0.35, color=PALETTE["navy"], label="TPMT*3C AF (%)")
    ax2.set_xticks(x98)
    ax2.set_xticklabels(pops)
    ax2.set_ylabel("1000G Phase 3 Allele Frequency (%)")
    ax2.set_title("B. 5-Ancestry Thiopurine PGx Inversion (rOnc098)")
    ax2.legend(fontsize=7.3)

    lbl99 = ["HiChIP WT\nLoops / 2000", "HiChIP Rad21\nLoops / 2000", "STAG2-Mut ->\nSTAG1 Chronos d", "Bladder STAG2-KO\nShift d", "STAG2 Ewing\nHDAC8i d"]
    val99 = [
        s99["hichip_wt_3d_loops_n"] / 2000.0,
        s99["hichip_rad21_3d_loops_n"] / 2000.0,
        s99["depmap_stag2_to_stag1_chronos_d"],
        s99["gse328993_stag2ko_d"],
        s99["gse327191_hdac8_ewing_d"],
    ]
    ax3.barh(lbl99, val99, color=[PALETTE["indigo"], PALETTE["navy"], PALETTE["crimson"], PALETTE["teal"], PALETTE["coral"]], height=0.55)
    ax3.axvline(0.0, color="#334155", linewidth=0.8)
    ax3.set_title("C. 3D CTCF-HiChIP & STAG2->STAG1 Lethality (rOnc099)")
    st7 = "FigW5_07_TrackY_DTP_Hysteresis_5Ancestry_PGx_and_3D_HiChIP_STAG2_Cohesin"
    _save_fig(fig, fig_dir, st7)
    generated.extend([f"figures/{st7}.png", f"figures/{st7}.svg"])

    # FigW5_08: Century-Milestone Capstone — 101-Study Programme rOnc Master Atlas (rOnc100)
    s100 = _s("rOnc100")
    df_cv = pd.read_csv(tbl_dir / "rOnc100_unified_101study_5wave_lowo_25track_loto_summary.csv")
    df_xw = pd.read_csv(tbl_dir / "rOnc100_complete_53hyp_20bridge_oncology_crosswalk.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.4, 4.9))

    ax1.bar(
        ["Studies\n(W1-W5)", "Public Data\nStreams", "CONN-RONC\nEdges", "TENS-RONC\nTensions", "HYP-EC\nClosed"],
        [
            s100["unified_total_studies_n"],
            s100["cumulative_deduplicated_public_datasets_n"],
            s100["cumulative_conn_ronc_edges_n"],
            s100["cumulative_tens_ronc_contradictions_n"],
            s100["hyp_ec_adjudicated_n"],
        ],
        color=[PALETTE["navy"], PALETTE["teal"], PALETTE["indigo"], PALETTE["coral"], PALETTE["emerald"]],
        width=0.54,
    )
    ax1.set_ylabel("Verified Cumulative Count")
    ax1.set_title("A. Unified 101-Study Master KG Scale (rOnc000-rOnc100)")

    cv_lbls = ["W1", "W2", "W3", "W4", "W5", "5-Wave\nLOWO", "25-Track\nLOTO"]
    cv_vals = list(df_cv["brier_score"] * 1000.0)
    ax2.bar(cv_lbls[:len(cv_vals)], cv_vals, color=[PALETTE["slate"]] * 5 + [PALETTE["navy"], PALETTE["teal"]], width=0.54)
    ax2.set_ylabel("Out-of-Fold Brier Score (x 10^-3)")
    ax2.set_title(f"B. ENTER-KIS 2.0 Calibration (5W LOWO={s100['lowo_5wave_cv_brier_unified']:.5f})")

    vc = df_xw["oncology_empirical_outcome"].apply(lambda s: str(s).split(":")[0][:22]).value_counts().head(5)
    ax3.barh(list(vc.index), list(vc.values), color=[PALETTE["teal"], PALETTE["indigo"], PALETTE["coral"], PALETTE["crimson"], PALETTE["gold"]][:len(vc)], height=0.55)
    ax3.set_xlabel("Adjudicated Upstream Hypotheses (n / 53)")
    ax3.set_title("C. 53/53 HYP-EC Oncology Crosswalk Outcomes")
    st8 = "FigW5_08_Century_Capstone_Unified_101Study_Master_KG_5Wave_LOWO_and_53HYPEC"
    _save_fig(fig, fig_dir, st8)
    generated.extend([f"figures/{st8}.png", f"figures/{st8}.svg"])

    return generated


def build_w5_master_summary_and_sha256_manifest(
    w5_studies: List[Dict[str, Any]],
    generated_figs: List[str],
    eg: Dict[str, Any],
    out_dir: Path,
) -> Dict[str, Any]:
    cgr = eg["cgr_enter"]
    efmap = eg["enter_fmap"]

    all_pkgs = sorted({p for s in w5_studies for p in s.get("packages_used", [])})
    tier_counts: Dict[str, int] = {}
    for s in w5_studies:
        ft = str(s.get("finding_tier", "Tier A+"))
        tier_counts[ft] = tier_counts.get(ft, 0) + 1

    s100 = next((s for s in w5_studies if s["study_id"] == "rOnc100"), {})
    master = {
        "programme": "Programme EC-2026 Century-Milestone Wave-5 (r/Oncology 2024-2026 x cheungngo/enter-conjectures v120.0.0 x cheungngo/enter-genomics)",
        "suite_id": W5_SUITE_REVISION,
        "governance_standard": GOVERNANCE_SPEC,
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "missing_as_zero": False,
        "bar_increment": 0,
        "n_wave5_studies_planned": 20,
        "n_wave5_studies_completed": len(w5_studies),
        "n_wave5_rigor_s1_gold": sum(1 for s in w5_studies if s.get("rigor_tier") == "S1_GOLD"),
        "unified_programme_total_studies": int(s100.get("unified_total_studies_n", len(w5_studies))),
        "unified_programme_total_tracks": int(s100.get("unified_total_tracks_n", 25)),
        "cumulative_public_datasets_n": int(s100.get("cumulative_deduplicated_public_datasets_n", 0)),
        "hyp_ec_adjudicated_n": int(s100.get("hyp_ec_adjudicated_n", 53)),
        "scientific_bridges_adjudicated_n": int(s100.get("scientific_bridges_adjudicated_n", 20)),
        "lowo_5wave_cv_brier_unified": s100.get("lowo_5wave_cv_brier_unified", 0.0),
        "loto_25track_cv_brier_unified": s100.get("loto_25track_cv_brier_unified", 0.0),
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
            for s in w5_studies
        ],
    }
    write_strict_json(out_dir / "rOnc_W5_Master_Summary.json", master)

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
        "suite_id": W5_SUITE_REVISION,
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
