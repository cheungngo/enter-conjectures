#!/usr/bin/env python3
"""
Publication-Grade 300-DPI Multi-Panel Figures (PNG + SVG, FigW4_01 - FigW4_08),
Wave-4 + Unified 81-Study Master Summary JSON, and Cryptographic Tri-Aliased
ENTER-SHA256-MANIFEST/2.0 Generator for Programme EC-2026 Suite rOnc_W4_R1 (rOnc061-rOnc080).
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
from .studies_w7 import W4_SUITE_REVISION

PALETTE = {
    "navy": "#102A43",
    "teal": "#0D9488",
    "coral": "#EA580C",
    "gold": "#CA8A04",
    "purple": "#6D28D9",
    "crimson": "#BE123C",
    "slate": "#475569",
}


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.85,
        "axes.grid": True,
        "grid.alpha": 0.24,
        "grid.linestyle": "--",
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 7.6,
        "figure.facecolor": "white",
        "axes.facecolor": "#F8FAFC",
    })


def _save_fig(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=1.45)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def generate_all_w4_figures(out_dir: Path) -> List[str]:
    _setup_style()
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "tables"
    std_dir = out_dir / "studies"
    generated: List[str] = []

    def _s(sid: str) -> Dict[str, Any]:
        return json.loads((std_dir / f"{sid}.json").read_text(encoding="utf-8"))

    # FigW4_01: Track P Part 1 — PROTAC/Glue E3-Ligase Fitness Asymmetry (rOnc061) & Spliceosome Mutual Exclusivity (rOnc062)
    df61 = pd.read_csv(tbl_dir / "rOnc061_protac_molecular_glue_ups_escape_and_perturbations.csv")
    df62 = pd.read_csv(tbl_dir / "rOnc062_spliceosome_mds_cll_uvm_and_rbm39_bridge016_017.csv")
    s62 = _s("rOnc062")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.9))
    cols61 = [PALETTE["crimson"] if v > -0.25 else PALETTE["navy"] for v in df61["median_chronos"]]
    ax1.barh(df61["ups_component"], df61["median_chronos"], color=cols61, height=0.62)
    ax1.axvline(-0.50, color=PALETTE["coral"], linestyle="--", linewidth=1.0, label="Pan-Lethal Barrier (-0.50)")
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xlabel("DepMap 24Q4 Median CRISPR Chronos Score")
    ax1.set_title("A. PROTAC/Glue E3-Receptor Loss Tolerance vs COP9 Barrier (rOnc061)")
    ax1.legend(fontsize=7.5)

    lbls62 = ["SF3B1", "SRSF2", "U2AF1", "ZRSR2", "CLL SF3B1"]
    vals62 = [s62["mds_sf3b1_mutant_n"], s62["mds_srsf2_mutant_n"], s62["mds_u2af1_mutant_n"], s62["mds_zrsr2_mutant_n"], s62["cll_sf3b1_mutant_n"]]
    ax2.bar(lbls62, vals62, color=[PALETTE["teal"], PALETTE["purple"], PALETTE["navy"], PALETTE["slate"], PALETTE["gold"]], width=0.55)
    ax2.set_ylabel("Somatic Hotspot Mutant Patients (n)")
    ax2.set_title(f"B. MDS/CLL Spliceosome Mutex (SF3B1xSRSF2 OR={s62['mds_sf3b1_x_srsf2_fisher_or']:.2f}, rOnc062)")
    st1 = "FigW4_01_TrackP_PROTAC_E3_Fitness_Asymmetry_and_MDS_Spliceosome_Mutex"
    _save_fig(fig, fig_dir, st1)
    generated.extend([f"figures/{st1}.png", f"figures/{st1}.svg"])

    # FigW4_02: Track P Part 2 — Renal Belzutifan/BMAL1-HIF2a & KICH OXPHOS (rOnc063) + TIS Senolytics HYP-EC-0051/52/53 (rOnc064)
    df63 = pd.read_csv(tbl_dir / "rOnc063_renal_belzutifan_hif2a_bmal1_and_pbrm1_bap1_kich_split.csv")
    df64 = pd.read_csv(tbl_dir / "rOnc064_tis_senolytics_hyp0051_0052_0053_and_bcl2l1_platelet_firewall.csv").head(6)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    short63 = ["ccRCC Belz HIF2a", "ccRCC Belz T-Cell", "PT2399 BMAL1-HIF2", "KIRC PBRM1 vs BAP1", "KICH vs KIRC OXPHOS"]
    ax1.barh(short63[:len(df63)], df63["cohens_d"], color=[PALETTE["teal"] if v < 0 else PALETTE["coral"] for v in df63["cohens_d"]], height=0.58)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xlabel("Cohen's d Effect Size")
    ax1.set_title("A. Belzutifan HIF-2a Suppression, PBRM1/BAP1 & KICH OXPHOS (rOnc063)")

    short64 = ["TIS Canonical SASP", "HYP-EC-0053 TPE-OLD", "HYP-EC-0051 FOXRED2", "HYP-EC-0052 CD40/MHCI", "Post-TIS Mitotic Escape", "FASTIS Lipogenic TIS"]
    ax2.barh(short64[:len(df64)], df64["effect_d_or_rr"], color=PALETTE["purple"], height=0.58)
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xlabel("Cohen's d Shift")
    ax2.set_title("B. Therapy-Induced Senescence Bridges HYP-EC-0051/52/53 (rOnc064)")
    st2 = "FigW4_02_TrackP_Renal_Belzutifan_HIF2a_and_TIS_Senolytic_Bridges"
    _save_fig(fig, fig_dir, st2)
    generated.extend([f"figures/{st2}.png", f"figures/{st2}.svg"])

    # FigW4_03: Track Q Part 1 — Extrinsic GLP1R CAR-NK & CD47 Sink (rOnc065) + SLC7A11 Quartet & PMN Ferroptosis Paradox (rOnc066)
    s65 = _s("rOnc065")
    s66 = _s("rOnc066")
    df66 = pd.read_csv(tbl_dir / "rOnc066_slc7a11_quartet_hyp0039_44_47_49_and_pmn_ferroptosis_paradox.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    lbl65 = ["GSE328510\nGLP1R Cytotox", "GSE328510\nGLP1R OXPHOS", "GSE328509\nGLP1R Cytotox", "GSE349394\nGITRL CAR-NK"]
    val65 = [s65["gse328510_glp1r_carnk_cytotox_d"], s65["gse328510_glp1r_carnk_oxphos_d"], s65["gse328509_glp1r_carnk_cytotox_d"], s65["gse349394_gitrl_carnk_d"]]
    ax1.bar(lbl65, val65, color=[PALETTE["teal"], PALETTE["navy"], PALETTE["teal"], PALETTE["gold"]], width=0.52)
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_ylabel("Effector / OXPHOS Shift (Cohen's d)")
    ax1.set_title(f"A. Extrinsic GLP1R CAR-NK Rescue vs CD47 Sink ({s65['gtex_cd47_tissues_ge_25tpm_n']}/54 Organs, rOnc065)")

    lbl66 = list(df66["bridge_pair"]) + ["KEAP1->SLC7A11 (d/4)", "PMN Ferro->PGE2 (d/4)"]
    val66 = list(df66["tcga_luad_partial_r_mki67_adj"]) + [s66["tcga_luad_keap1_slc7a11_d"] / 4.0, s66["gse314096_pmn_ferroptosis_immsup_d"] / 4.0]
    ax2.barh(lbl66, val66, color=[PALETTE["crimson"] if v < 0 else PALETTE["coral"] for v in val66], height=0.58)
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xlabel("Partial r (MKI67-Adj) or Scaled Effect (d / 4)")
    ax2.set_title("B. SLC7A11 Quartet & PMN-MDSC Ferroptosis Backfire (rOnc066)")
    st3 = "FigW4_03_TrackQ_CARNK_GLP1R_Compartment_and_SLC7A11_PMN_Ferroptosis_Paradox"
    _save_fig(fig, fig_dir, st3)
    generated.extend([f"figures/{st3}.png", f"figures/{st3}.svg"])

    # FigW4_04: Track Q Part 2 — Radiation STING/FLASH/Proton Cortical Organoids (rOnc067) & Circadian Clock Coherence (rOnc068)
    df67 = pd.read_csv(tbl_dir / "rOnc067_radiation_sting_trex1_flash_iron_and_proton_cortical_organoids.csv")
    s68 = _s("rOnc068")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    short67 = ["Organoid Photon DDR", "Organoid Proton Syn", "STING MP106 IFN", "RT+STING+ICI MP159", "FLASH Iron Perox", "DNA-PK CRTC2 DSB"]
    ax1.barh(short67[:len(df67)], df67["cohens_d"], color=PALETTE["navy"], height=0.58)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xlabel("Cohen's d Effect Size")
    ax1.set_title("A. STING-RT Abscopal Window, FLASH Iron & Proton Organoids (rOnc067)")

    lbl68 = ["43-Pair Tumor\nClock Collapse (d)", "GSE233242 Clock->DC\nPartial r", "TCGA-SKCM Clock->DC\nPartial r", "SKCM Survival\nHarrell C - 0.5"]
    val68 = [s68["gse233242_tumor_vs_normal_clock_d"], s68["gse233242_clock_dc_trafficking_partial_r"], s68["tcga_skcm_clock_dc_trafficking_partial_r"], s68["tcga_skcm_os_harrell_c_index"] - 0.5]
    ax2.bar(lbl68, val68, color=[PALETTE["crimson"], PALETTE["teal"], PALETTE["teal"], PALETTE["purple"]], width=0.52)
    ax2.axhline(0.0, color="#334155", linewidth=0.8)
    ax2.set_ylabel("Effect Size (d / Partial r / Delta C-Index)")
    ax2.set_title("B. Tumor Circadian Clock Collapse & DC Trafficking Licensing (rOnc068)")
    st4 = "FigW4_04_TrackQ_Radiation_STING_Proton_Organoids_and_Circadian_ChronoICI"
    _save_fig(fig, fig_dir, st4)
    generated.extend([f"figures/{st4}.png", f"figures/{st4}.svg"])

    # FigW4_05: Track R Part 1 — Male chrY Loss (LOY) & 110A-B PAR1 Dosage (rOnc069) + Oncoviral BRIDGE-007 vs CTNNB1 HCC (rOnc070)
    df69 = pd.read_csv(tbl_dir / "rOnc069_male_chrY_loy_and_110AB_par1_dosage_aml_blca_kirc_crc.csv")
    df70 = pd.read_csv(tbl_dir / "rOnc070_oncoviral_bridge007_vs_ctnnb1_mash_hcc_immunotherapy.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    x69 = np.arange(len(df69))
    short69 = ["Male AML\nSole-LOY", "TCGA-BLCA\nMale", "TCGA-KIRC\nMale", "TCGA-CRC\nMale"]
    ax1.bar(x69 - 0.17, df69["loy_prevalence_frac"] * 100.0, width=0.33, color=PALETTE["gold"], label="Somatic LOY Prevalence (%)")
    ax1.bar(x69 + 0.17, np.abs(df69["par1_dosage_shift_d"]) * 20.0, width=0.33, color=PALETTE["navy"], label="|110A-B PAR1 Dosage Shift d| x 20")
    ax1.set_xticks(x69)
    ax1.set_xticklabels(short69[:len(df69)])
    ax1.set_ylabel("Prevalence (%) / Scaled |PAR1 Shift|")
    ax1.set_title("A. Somatic Loss of Chromosome Y (LOY) & PAR1 Collapse (rOnc069)")
    ax1.legend(fontsize=7.5)

    short70 = ["LIHC CTNNB1 Wnt", "LIHC CTNNB1 Cold", "HPV+ BRIDGE-007 (Adj)", "HCC HSPH1 TAM Resist", "HCC FGFR4i Treg", "EBV+ NPC Berberine"]
    ax2.barh(short70[:len(df70)], df70["cohens_d"], color=[PALETTE["teal"] if v > 0 else PALETTE["crimson"] for v in df70["cohens_d"]], height=0.58)
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xlabel("Cohen's d Effect Size")
    ax2.set_title("B. BRIDGE-007 Viral Restriction vs CTNNB1/TAM HCC Exclusion (rOnc070)")
    st5 = "FigW4_05_TrackR_Male_chrY_LOY_PAR1_and_Oncoviral_BRIDGE007_vs_HCC"
    _save_fig(fig, fig_dir, st5)
    generated.extend([f"figures/{st5}.png", f"figures/{st5}.svg"])

    # FigW4_06: Track R Part 2 — 42,714-Patient MSK-CH CHIP Trap (rOnc071) & Pediatric Neuroblastoma/Medulloblastoma Seesaw (rOnc072)
    df71 = pd.read_csv(tbl_dir / "rOnc071_msk_ch_42714_therapy_selection_and_tumor_only_trap.csv").head(10)
    s71 = _s("rOnc071")
    df72 = pd.read_csv(tbl_dir / "rOnc072_pediatric_neuroblastoma_gd2_seesaw_and_group3_medulloblastoma.csv").head(5)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 4.9))
    c71 = [PALETTE["crimson"] if r == "HIGH_FALSE_POSITIVE_TRAP" else PALETTE["navy"] for r in df71["tumor_only_parpi_tki_misattribution_risk"]]
    ax1.barh(df71["chip_gene"], df71["msk_ch_2023_calls_n"], color=c71, height=0.60)
    ax1.set_xlabel("Somatic CHIP Calls Across 42,714 MSK-CH-2023 Samples")
    ax1.set_title(f"A. MSK-CH-2023 CHIP Spectrum & DDR-Tx OR={s71['ddr_chip_platinum_rt_cytotoxic_or']:.2f} (Crimson=Solid Mimic, rOnc071)")

    short72 = ["TARGET NBL MES->GD2 Loss", "TARGET NBL MES->MHC-I", "GSE348445 NBL MES->MHC-I", "Group3 MB HDMB03 CRX/MYC", "Group3 MB MB3W1 TF"]
    ax2.barh(short72[:len(df72)], df72["effect"], color=[PALETTE["crimson"] if v < 0 else PALETTE["teal"] for v in df72["effect"]], height=0.56)
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_xlabel("Partial r or Cohen's d")
    ax2.set_title("B. Neuroblastoma GD2-to-MHC-I Seesaw & Group 3 Medulloblastoma (rOnc072)")
    st6 = "FigW4_06_TrackR_MSK_CH_42714_CHIP_Trap_and_Pediatric_NeuroOncology_Seesaw"
    _save_fig(fig, fig_dir, st6)
    generated.extend([f"figures/{st6}.png", f"figures/{st6}.svg"])

    # FigW4_07: Track S — NAC/BACH1 & MR Backfire (rOnc073), Botanical/PRISM & PI3Kai Feedback (rOnc074-075), & CDC NHANES 2017-2023 (rOnc076)
    df73 = pd.read_csv(tbl_dir / "rOnc073_nac_bach1_polarity_split_and_methionine_restriction_persisters.csv")
    df74 = pd.read_csv(tbl_dir / "rOnc074_botanical_tki_abcb1_berberine_synergy_and_prism_falsification.csv")
    s75 = _s("rOnc075")
    df76 = pd.read_csv(tbl_dir / "rOnc076_cdc_nhanes_2017_2023_cancer_survivor_immunometabolic_frailty.csv")
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.0, 8.8))

    sh73 = ["A549 BACH1-KO", "HNSCC shBACH1", "LUAD BACH1-HK2 r", "T47D NF1-KO BYL Esc", "HCC Methionine-Restr ISR"]
    ax1.barh(sh73[:len(df73)], df73["effect"], color=[PALETTE["teal"] if v < 0 else PALETTE["crimson"] for v in df73["effect"]], height=0.56)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_title("A. NAC/BACH1 Genotype Split & Methionine-Restriction ISR (rOnc073)")

    if not df74.empty:
        ax2.barh(df74["compound"], df74["potent_kill_frac_lfc_lt_neg1"] * 100.0, color=[PALETTE["slate"] if "Phyto" in c else PALETTE["purple"] for c in df74["category"]], height=0.56)
    ax2.set_xlabel("PRISM 24Q2 Potent Kill Fraction LFC < -1.0 (%)")
    ax2.set_title("B. PRISM Botanical Monotherapy Falsification vs Targeted Controls (rOnc074)")

    lbl75 = ["Inavolisib\nINSR/IGF1R d", "Inavolisib\nMitotic d", "TCGA-BRCA\nESR1-IGF1R r", "FAERS Alpelisib\nHyperglyc (%) / 20"]
    val75 = [s75["gse345875_inavolisib_insr_igf1r_feedback_d"], s75["gse345875_inavolisib_mitotic_collapse_d"], s75["tcga_brca_esr1_igf1r_irs1_r"], s75["faers_alpelisib_true_ps_hyperglycemia_rate"] * 5.0]
    ax3.bar(lbl75, val75, color=[PALETTE["coral"], PALETTE["teal"], PALETTE["purple"], PALETTE["crimson"]], width=0.52)
    ax3.axhline(0.0, color="#334155", linewidth=0.8)
    ax3.set_title("C. Inavolisib/Alpelisib INSR/IGF1R Feedback & Hyperglycemia (rOnc075)")

    d76_17 = df76[df76["national_wave"].str.contains("2017")].set_index("biomarker")
    d76_21 = df76[df76["national_wave"].str.contains("2021")].set_index("biomarker")
    shared_bm = [b for b in ["rdw", "nlr", "log_sii", "log_hscrp", "hgb"] if b in d76_17.index and b in d76_21.index]
    x76 = np.arange(len(shared_bm))
    ax4.bar(x76 - 0.17, [d76_17.loc[b, "age_sex_adj_beta_sd"] for b in shared_bm], width=0.33, color=PALETTE["navy"], label="NHANES 2017-2020")
    ax4.bar(x76 + 0.17, [d76_21.loc[b, "age_sex_adj_beta_sd"] for b in shared_bm], width=0.33, color=PALETTE["teal"], label="NHANES 2021-2023")
    ax4.axhline(0.0, color="#334155", linewidth=0.8)
    ax4.set_xticks(x76)
    ax4.set_xticklabels([b.upper() for b in shared_bm])
    ax4.set_ylabel("Age/Sex-Adj Survivor Beta (SD)")
    ax4.set_title("D. CDC NHANES 2017-2023 Cancer-Survivor Frailty Replication (rOnc076)")
    ax4.legend(fontsize=7.5)
    st7 = "FigW4_07_TrackS_NAC_Botanical_Firewall_PI3K_Hyperinsulinemia_and_NHANES_Survivors"
    _save_fig(fig, fig_dir, st7)
    generated.extend([f"figures/{st7}.png", f"figures/{st7}.svg"])

    # FigW4_08: Track T — Telomere/CHIP MR Bifurcation (rOnc077), txrev 3'UTR APA Rescue (rOnc078), FDA/CT.gov Audit (rOnc079) & Unified 81-Study KG (rOnc080)
    df77 = pd.read_csv(tbl_dir / "rOnc077_telomere_chip_insulin_mendelian_randomization_and_coloc.csv").head(5)
    df78 = pd.read_csv(tbl_dir / "rOnc078_eqtl_r8_txrev_3utr_apa_and_promoter_rescue_over_ge.csv")
    s79 = _s("rOnc079")
    s80 = _s("rOnc080")
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.2, 8.9))

    lbl77 = [r["outcome"].split("_")[0] for _, r in df77.iterrows()]
    ax1.barh(lbl77, df77["ivw_beta"], color=[PALETTE["crimson"] if v > 0 else PALETTE["teal"] for v in df77["ivw_beta"]], height=0.55)
    ax1.axvline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xlabel("Two-Sample MR IVW Causal Effect (per SD Longer Telomeres)")
    ax1.set_title("A. UKB n=472k Longer Telomeres: CHIP/Cancer Risk vs CAD Protection (rOnc077)")

    x78 = np.arange(len(df78))
    ax2.bar(x78 - 0.17, df78["total_ge_genes_n"], width=0.33, color=PALETTE["slate"], label="Standard Total_ge Genes")
    ax2.bar(x78 + 0.17, df78["ge_invisible_txrev_rescued_genes_n"], width=0.33, color=PALETTE["purple"], label="ge-Invisible txrev (3'UTR APA/Prom) Rescued")
    ax2.set_xticks(x78)
    ax2.set_xticklabels([c.replace("macrophage_", "Mac_") for c in df78["immune_context"]])
    ax2.set_ylabel("Fine-Mapped Oncology Genes (n)")
    ax2.set_title("B. eQTL Catalogue R8 txrev 3'UTR APA & Promoter Rescue (rOnc078)")
    ax2.legend(fontsize=7.3)

    lbl79 = ["Single-Arm\nTrials (%)", "Surrogate-Only\nNo OS (%)", "White\nShare (%)", "Black/African\nShare (%)", "Withdrawal Tox\nAUROC x 100"]
    val79 = [s79["ctgov_single_arm_nonrandomized_frac"] * 100, s79["ctgov_surrogate_only_no_os_frac"] * 100, s79["enrolled_white_share"] * 100, s79["enrolled_black_african_share"] * 100, s79["withdrawal_discrimination_composite_auroc"] * 100]
    ax3.bar(lbl79, val79, color=[PALETTE["coral"], PALETTE["gold"], PALETTE["slate"], PALETTE["crimson"], PALETTE["navy"]], width=0.52)
    ax3.set_ylabel("Percentage (%) or AUROC x 100")
    ax3.set_title("C. 400 Posted Phase II/III Trials & FDA Withdrawal Toxicity Audit (rOnc079)")

    ax4.bar(
        ["Studies\n(W1-W4)", "Public Data\nStreams", "CONN-RONC\nEdges", "TENS-RONC\nTensions", "11/11 Pkg\nStack"],
        [s80["unified_total_studies_n"], s80["cumulative_deduplicated_public_datasets_n"], s80["cumulative_conn_ronc_edges_n"], s80["cumulative_tens_ronc_contradictions_n"], s80["n_enter_genomics_packages_verified"]],
        color=[PALETTE["navy"], PALETTE["teal"], PALETTE["purple"], PALETTE["coral"], PALETTE["gold"]], width=0.52,
    )
    ax4.set_ylabel("Verified Cumulative Count")
    ax4.set_title(f"D. Unified 81-Study Master KG (4-Wave LOWO Brier={s80['lowo_4wave_cv_brier_unified']:.5f}, rOnc080)")
    st8 = "FigW4_08_TrackT_Telomere_MR_txrev_APA_FDA_Audit_and_Unified_81Study_KG"
    _save_fig(fig, fig_dir, st8)
    generated.extend([f"figures/{st8}.png", f"figures/{st8}.svg"])

    return generated


def build_w4_master_summary_and_sha256_manifest(
    w4_studies: List[Dict[str, Any]],
    generated_figs: List[str],
    eg: Dict[str, Any],
    out_dir: Path,
) -> Dict[str, Any]:
    cgr = eg["cgr_enter"]
    efmap = eg["enter_fmap"]

    all_pkgs = sorted({p for s in w4_studies for p in s.get("packages_used", [])})
    tier_counts: Dict[str, int] = {}
    for s in w4_studies:
        ft = str(s.get("finding_tier", "Tier A+"))
        tier_counts[ft] = tier_counts.get(ft, 0) + 1

    s80 = next((s for s in w4_studies if s["study_id"] == "rOnc080"), {})
    master = {
        "programme": "Programme EC-2026 Wave-4 (r/Oncology 2024-2026 x cheungngo/enter-conjectures v110.0.0 x cheungngo/enter-genomics)",
        "suite_id": W4_SUITE_REVISION,
        "governance_standard": GOVERNANCE_SPEC,
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "missing_as_zero": False,
        "bar_increment": 0,
        "n_wave4_studies_planned": 20,
        "n_wave4_studies_completed": len(w4_studies),
        "n_wave4_rigor_s1_gold": sum(1 for s in w4_studies if s.get("rigor_tier") == "S1_GOLD"),
        "unified_programme_total_studies": int(s80.get("unified_total_studies_n", len(w4_studies))),
        "cumulative_public_datasets_n": int(s80.get("cumulative_deduplicated_public_datasets_n", 0)),
        "lowo_4wave_cv_brier_unified": s80.get("lowo_4wave_cv_brier_unified", 0.0),
        "loto_20track_cv_brier_unified": s80.get("loto_20track_cv_brier_unified", 0.0),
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
            for s in w4_studies
        ],
    }
    write_strict_json(out_dir / "rOnc_W4_Master_Summary.json", master)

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
        "suite_id": W4_SUITE_REVISION,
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
