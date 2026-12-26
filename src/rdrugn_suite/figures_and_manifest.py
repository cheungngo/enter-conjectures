#!/usr/bin/env python3
"""
Publication-Grade 300-DPI Multi-Panel Figures (PNG + SVG, Fig01-Fig08)
and Cryptographic Dual-Schema ENTER-SHA256-MANIFEST/2.0 Generator for Suite rDrugN.
"""
from __future__ import annotations

import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core_io import unwrap_val, write_strict_json

PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "gold": "#E6AB02",
    "purple": "#7570B3",
    "crimson": "#B22222",
    "slate": "#5C6B73",
    "light_bg": "#F8FAFC",
}


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.8,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "figure.facecolor": "white",
        "axes.facecolor": "#FAFCFF",
    })


def _save_fig(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=1.4)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def generate_all_figures(out_dir: Path) -> List[str]:
    _setup_style()
    fig_dir = out_dir / "figures"
    tbl_dir = out_dir / "tables"
    generated: List[str] = []

    # ------------------------------------------------------------------
    # Fig01: Track A — GPCR Heteromer Laminar Visium & CR2 Stoichiometry
    # ------------------------------------------------------------------
    df_lam = pd.read_csv(tbl_dir / "rDrugN001_visium_cortical_layer_profiles.csv")
    df_het = pd.read_csv(tbl_dir / "rDrugN001_heteromer_laminar_stoichiometry.csv")
    s001 = json.loads((out_dir / "studies" / "rDrugN001.json").read_text())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8))
    layers_order = [l for l in ["L1", "L2_3", "L4", "L5", "L6", "WM"] if l in set(df_lam["layer"])]
    df_lam = df_lam.set_index("layer").reindex(layers_order).reset_index()
    for g, col, mk in [("HTR2A", PALETTE["coral"], "o"), ("GRM2", PALETTE["navy"], "s"), ("HTR7", PALETTE["teal"], "^"), ("NTRK2", PALETTE["purple"], "D")]:
        if g in df_lam.columns:
            vals = df_lam[g].values
            z_vals = (vals - vals.mean()) / max(vals.std(), 1e-6)
            ax1.plot(df_lam["layer"], z_vals, marker=mk, linewidth=2.0, label=g, color=col)
    ax1.set_title("A. Human dlPFC Visium Laminar Z-Profiles (48,551 Spots)")
    ax1.set_xlabel("Cortical Layer (GSE307403)")
    ax1.set_ylabel("Standardized Mean Expression (Z)")
    ax1.legend(frameon=True, fontsize=8.5)

    y_pos = np.arange(len(df_het))
    colors_h = [PALETTE["teal"] if ok else PALETTE["slate"] for ok in df_het["survives_heteromer_stoichiometry_gate"]]
    ax2.barh(y_pos, df_het["gse80655_cr2_beta"], xerr=1.96 * df_het["gse80655_cr2_se"], color=colors_h, alpha=0.88, capsize=3)
    ax2.axvline(s001["null_500_brain_gpcr_pairs_p95_r"], color=PALETTE["crimson"], linestyle="--", linewidth=1.4, label="95th-pct 500 Brain-GPCR Null")
    ax2.axvline(0.0, color="#334155", linewidth=0.8)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(df_het["pair"])
    ax2.set_xlabel("Donor-Clustered CR2 Beta (GSE80655 N=281)")
    ax2.set_title("B. Psychiatric Cortex Heteromer CR2 Coupling vs GPCR Null")
    ax2.legend(loc="lower right", fontsize=8)
    stem1 = "Fig01_TrackA_GPCR_Heteromer_Visium_and_CR2"
    _save_fig(fig, fig_dir, stem1)
    generated.extend([f"figures/{stem1}.png", f"figures/{stem1}.svg"])

    # ------------------------------------------------------------------
    # Fig02: Track A — NAADP-TPCN1/2 Ca2+ Triad & chrX HTR2C vs XCI
    # ------------------------------------------------------------------
    df_triad = pd.read_csv(tbl_dir / "rDrugN002_pfc_snrna_lineage_ca_triad.csv")
    s003 = json.loads((out_dir / "studies" / "rDrugN003.json").read_text())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8))
    t_cols = [c for c in ["HTR2A", "CD38", "TPCN1", "TPCN2", "ORAI1", "ATP2A2", "ITPR1"] if c in df_triad.columns]
    mat_t = df_triad[t_cols].values.astype(float)
    mat_z = (mat_t - mat_t.mean(axis=0, keepdims=True)) / np.maximum(mat_t.std(axis=0, keepdims=True), 1e-6)
    im = ax1.imshow(mat_z, aspect="auto", cmap="RdBu_r", vmin=-2.0, vmax=2.0)
    ax1.set_xticks(np.arange(len(t_cols)))
    ax1.set_xticklabels(t_cols, rotation=35, ha="right")
    ax1.set_yticks(np.arange(len(df_triad)))
    ax1.set_yticklabels(df_triad["cell_type"])
    ax1.set_title("A. Human PFC snRNA (61,472 Nuclei) Ca2+ Triad Partition")
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04, label="Lineage Z-Score")

    bars_lbl = ["XCI Escapees\n(Female vs Male EX d)", "HTR2C (Xq23)\n(Female vs Male EX d)", "HTR2C--ADARB1\n(GSE80655 r)", "HTR1A--ARRB2\n(GSE80655 r)"]
    bars_val = [s003["ex_xci_female_vs_male_d"], s003["ex_htr2c_female_vs_male_d"], s003["gse80655_htr2c_adarb1_r"], s003["gse80655_htr1a_arrb2_r"]]
    b_cols = [PALETTE["coral"], PALETTE["navy"], PALETTE["teal"], PALETTE["purple"]]
    ax2.bar(np.arange(4), bars_val, color=b_cols, width=0.55, alpha=0.9)
    ax2.axhline(0.0, color="#334155", linewidth=0.9)
    ax2.set_xticks(np.arange(4))
    ax2.set_xticklabels(bars_lbl, fontsize=8.3)
    ax2.set_ylabel("Effect Size (Cohen's d or Pearson r)")
    ax2.set_title("B. HTR2C chrX Dosage Compensation & ADARB1 Co-Expression")
    stem2 = "Fig02_TrackA_NAADP_Lysosomal_Ca_Triad_and_chrX_HTR2C"
    _save_fig(fig, fig_dir, stem2)
    generated.extend([f"figures/{stem2}.png", f"figures/{stem2}.svg"])

    # ------------------------------------------------------------------
    # Fig03: Track B — Kwan Zenodo 19666128 Psilo vs Ket & GSE283929 CR2
    # ------------------------------------------------------------------
    df_kwan = pd.read_csv(tbl_dir / "rDrugN005_zenodo_19666128_psilo_vs_ket_degs.csv")
    df_inf = pd.read_csv(tbl_dir / "rDrugN005_gse283929_naive_vs_cr2_inflation.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.0))
    tps = ["1h", "2h", "4h", "24h", "72h"]
    for drug, col, mk in [("Psilo", PALETTE["coral"], "o"), ("Ket", PALETTE["navy"], "s")]:
        sub_d = df_kwan[(df_kwan["treatment_drug"] == drug) & (df_kwan["control_time"] == "0h")]
        by_tp = sub_d.groupby("treatment_time")["n_fdr05"].sum().reindex(tps).fillna(0)
        ax1.plot(tps, by_tp.values, marker=mk, linewidth=2.2, color=col, label=f"{drug} (16-Subtype Sum FDR<0.05)")
    ax1.set_title("A. Kwan Lab mPFC snRNA-seq DEG Trajectory (Zenodo 19666128)")
    ax1.set_xlabel("Post-Dose Timepoint (vs 0h Control)")
    ax1.set_ylabel("Total Pseudobulk DEGs (BH-FDR < 0.05)")
    ax1.legend(frameon=True)

    if not df_inf.empty:
        x_i = np.arange(len(df_inf))
        n_lp = -np.log10(np.maximum(df_inf["naive_cell_p"].values, 1e-20))
        c_lp = -np.log10(np.maximum(df_inf["animal_cr2_p"].values, 1e-20))
        ax2.bar(x_i - 0.18, n_lp, width=0.35, color=PALETTE["crimson"], alpha=0.85, label="Naive Cell-Level Test")
        ax2.bar(x_i + 0.18, c_lp, width=0.35, color=PALETTE["teal"], alpha=0.9, label="Animal-Clustered CR2 OLS")
        ax2.axhline(-math.log10(0.05), color="#334155", linestyle="--", linewidth=1.1, label="p = 0.05")
        ax2.set_xticks(x_i)
        ax2.set_xticklabels(df_inf["cell_type"], rotation=35, ha="right")
    ax2.set_ylabel("-log10(p-value)")
    ax2.set_title("B. Single-Cell Pseudoreplication Firewall (GSE283929, 39,435 Cells)")
    ax2.legend(fontsize=8)
    stem3 = "Fig03_TrackB_Kwan_Psilo_vs_Ket_snRNA_and_CR2_Inflation"
    _save_fig(fig, fig_dir, stem3)
    generated.extend([f"figures/{stem3}.png", f"figures/{stem3}.svg"])

    # ------------------------------------------------------------------
    # Fig04: Track B — Purinergic-OXPHOS, TOST Decay & Sensory/X02 Firewall
    # ------------------------------------------------------------------
    df_tost = pd.read_csv(tbl_dir / "rDrugN007_multi_timepoint_tost_decay_curve.csv")
    df_reg = pd.read_csv(tbl_dir / "rDrugN008_gse284065_5region_glucocorticoid_firewall.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 4.8))
    ps_t = df_tost[df_tost["drug"].isin(["Psilo", "Psilocybin", "DOI"])]
    ax1.plot(np.arange(len(ps_t)), ps_t["genome_tost_equiv_frac"].values * 100.0, marker="o", linewidth=2.2, color=PALETTE["teal"])
    ax1.set_xticks(np.arange(len(ps_t)))
    ax1.set_xticklabels([f"{r['drug']}\n{r['window']}" for _, r in ps_t.iterrows()], rotation=30, ha="right", fontsize=8)
    ax1.set_ylabel("Genome-Wide TOST Equivalent Genes (%)")
    ax1.set_title("A. Transcriptomic Equivalence Return-to-Baseline (|log2FC|<0.25)")

    xr = np.arange(len(df_reg))
    ax2.bar(xr - 0.18, df_reg["x02_glucocorticoid_stouffer_z"], width=0.35, color=PALETTE["coral"], label="X02 Glucocorticoid Z")
    ax2.bar(xr + 0.18, df_reg["ieg_plasticity_mean_stat"], width=0.35, color=PALETTE["navy"], label="IEG Plasticity Mean Z")
    ax2.axhline(1.96, color=PALETTE["crimson"], linestyle="--", linewidth=1.0)
    ax2.axhline(-1.96, color=PALETTE["crimson"], linestyle="--", linewidth=1.0)
    ax2.set_xticks(xr)
    ax2.set_xticklabels(df_reg["region"])
    ax2.set_ylabel("Z-Statistic (GSE284065 5-Region Rat Atlas)")
    ax2.set_title("B. Regional X02 Glucocorticoid Stress vs IEG Plasticity")
    ax2.legend(fontsize=8)
    stem4 = "Fig04_TrackB_Purinergic_OXPHOS_TOST_and_Sensory_Firewall"
    _save_fig(fig, fig_dir, stem4)
    generated.extend([f"figures/{stem4}.png", f"figures/{stem4}.svg"])

    # ------------------------------------------------------------------
    # Fig05: Track C — LSD Anti-Ageing Deconvolution, Sex XCI & LOEUF
    # ------------------------------------------------------------------
    df_age = pd.read_csv(tbl_dir / "rDrugN009_lsd_anti_ageing_adjudication.csv")
    df_xci = pd.read_csv(tbl_dir / "rDrugN010_sex_xci_oxphos_7lineages.csv")
    s011 = json.loads((out_dir / "studies" / "rDrugN011.json").read_text())

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.0, 4.6))
    ax1.bar(["Ageing\nRaw", "Ageing\nDeconv", "AD 6-Reg\nGSE5281"], df_age["reversal_score"], color=[PALETTE["navy"], PALETTE["coral"], PALETTE["teal"]], width=0.52)
    ax1.axhline(0.0, color="#334155", linewidth=0.9)
    ax1.set_ylabel("enter_twas L1000 Reversal Score")
    ax1.set_title("A. LSD Anti-Ageing Deconvolution (rDrugN009)")

    xx = np.arange(len(df_xci))
    ax2.bar(xx - 0.18, df_xci["xci_female_vs_male_d"], width=0.35, color=PALETTE["purple"], label="Female vs Male XCI d")
    ax2.bar(xx + 0.18, df_xci["within_female_xci_oxphos_r"], width=0.35, color=PALETTE["gold"], label="Within-Female XCI-OXPHOS r")
    ax2.set_xticks(xx)
    ax2.set_xticklabels(df_xci["lineage"], rotation=35, ha="right")
    ax2.set_title("B. 7-Lineage XCI vs OXPHOS (rDrugN010)")
    ax2.legend(fontsize=7.5)

    ax3.bar(
        ["Neuroplastogen\nTargets", "500 Brain-Decile\nControls", "Brain-GPCR\nControls"],
        [s011["neuroplastogen_median_loeuf"], s011["brain_decile_control_median_loeuf"], s011["brain_gpcr_control_median_loeuf"]],
        color=[PALETTE["teal"], PALETTE["slate"], PALETTE["navy"]], width=0.52,
    )
    ax3.set_ylabel("Median gnomAD v4 LOEUF (Lower = More Constrained)")
    ax3.set_title(f"C. Constraint vs Brain Controls (p={s011['mwu_p_vs_brain_gpcr_controls']:.3g})")
    stem5 = "Fig05_TrackC_LSD_Ageing_Deconvolution_XCI_and_AnAge_LOEUF"
    _save_fig(fig, fig_dir, stem5)
    generated.extend([f"figures/{stem5}.png", f"figures/{stem5}.svg"])

    # ------------------------------------------------------------------
    # Fig06: Track D — GABRA5/KCC2 Pareto, Trehalose ERAD & Racetams
    # ------------------------------------------------------------------
    df_par = pd.read_csv(tbl_dir / "rDrugN012_gabra5_kcc2_pareto_backfire_strata.csv")
    df_tre = pd.read_csv(tbl_dir / "rDrugN013_trehalose_autophagy_erad_413brains.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 4.8))
    p_cols = [PALETTE["teal"] if ok else PALETTE["crimson"] for ok in df_par["pareto_optimal_safe_for_gabra5_nam"]]
    ax1.barh(np.arange(len(df_par)), df_par["net_cgr_score"], color=p_cols, alpha=0.88)
    ax1.set_yticks(np.arange(len(df_par)))
    ax1.set_yticklabels(df_par["cortical_stratum"], fontsize=8.3)
    ax1.set_xlabel("Net CGR-v2 Efficacy-Minus-Backfire Score (Teal=Pareto Safe, Red=Cl- Backfire)")
    ax1.set_title("A. GABRA5 NAM Chloride-Reversal Firewall (rDrugN012)")

    xt = np.arange(len(df_tre))
    ax2.bar(xt - 0.18, df_tre["autophagy_erad_r"], width=0.35, color=PALETTE["navy"], label="TFEB Autophagy -- FOXRED2/TXNDC16 ERAD r")
    ax2.bar(xt + 0.18, df_tre["autophagy_htr1a_r"], width=0.35, color=PALETTE["coral"], label="TFEB Autophagy -- HTR1A r")
    ax2.set_xticks(xt)
    ax2.set_xticklabels(["GSE80655\n(N=281)", "GSE101521\n(N=59)", "GSE68719\n(N=73)"])
    ax2.set_ylabel("Pearson Correlation (r)")
    ax2.set_title("B. 413-Brain Trehalose Proteostasis vs HTR1A (rDrugN013)")
    ax2.legend(fontsize=8)
    stem6 = "Fig06_TrackD_GABRA5_KCC2_Pareto_Trehalose_ERAD_and_Racetams"
    _save_fig(fig, fig_dir, stem6)
    generated.extend([f"figures/{stem6}.png", f"figures/{stem6}.svg"])

    # ------------------------------------------------------------------
    # Fig07: Track E — Striatal Opioids, APAP Organoids/Liver & SN GLP1R Wall
    # ------------------------------------------------------------------
    df_apap = pd.read_csv(tbl_dir / "rDrugN016_apap_cortical_organoids_vs_hepatocytes.csv")
    df_sn = pd.read_csv(tbl_dir / "rDrugN017_human_sn_snrna_glp1r_maob_audit.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 4.8))
    org_sub = df_apap[df_apap["system"] == "Human_Cortical_Organoids_GSE335920"].set_index("gene_symbol")
    hep_sub = df_apap[df_apap["system"] == "Human_Hepatocytes_GSE74000"].set_index("gene_symbol")
    shared_ag = [g for g in ["DAGLA", "CNR1", "NFE2L2", "HMOX1", "GCLC", "SLC7A11", "CYP2E1"] if g in org_sub.index and g in hep_sub.index]
    xa = np.arange(len(shared_ag))
    ax1.bar(xa - 0.18, org_sub.loc[shared_ag, "dose_100uM_cr2_beta"], width=0.35, color=PALETTE["teal"], label="Cortical Organoids CR2 Beta (GSE335920)")
    ax1.bar(xa + 0.18, hep_sub.loc[shared_ag, "apap_vs_ctrl_cohens_d"], width=0.35, color=PALETTE["coral"], label="Human Hepatocytes Cohen's d (GSE74000)")
    ax1.axhline(0.0, color="#334155", linewidth=0.8)
    ax1.set_xticks(xa)
    ax1.set_xticklabels(shared_ag, rotation=30, ha="right")
    ax1.set_ylabel("Effect Size (APAP Exposure)")
    ax1.set_title("A. APAP CNS Endocannabinoid vs Hepatic DILI Split (rDrugN016)")
    ax1.legend(fontsize=8)

    xs = np.arange(len(df_sn))
    ax2.bar(xs - 0.22, df_sn["mean_pct_TH_pos"] * 100.0, width=0.22, color=PALETTE["navy"], label="% TH+ (DA Marker)")
    ax2.bar(xs, df_sn["mean_pct_MAOB_pos"] * 100.0, width=0.22, color=PALETTE["gold"], label="% MAOB+")
    ax2.bar(xs + 0.22, df_sn["mean_pct_GLP1R_pos"] * 100.0, width=0.22, color=PALETTE["crimson"], label="% GLP1R+ (<2% Wall!)")
    ax2.set_xticks(xs)
    ax2.set_xticklabels(df_sn["lineage"], rotation=30, ha="right")
    ax2.set_ylabel("% Positive Nuclei (GSE184950 Human SN)")
    ax2.set_title("B. Human Substantia Nigra GLP1R Expression Wall (rDrugN017)")
    ax2.legend(fontsize=8)
    stem7 = "Fig07_TrackE_Striatal_Opioid_APAP_DAGLA_and_Human_SN_GLP1R_Wall"
    _save_fig(fig, fig_dir, stem7)
    generated.extend([f"figures/{stem7}.png", f"figures/{stem7}.svg"])

    # ------------------------------------------------------------------
    # Fig08: Track F — ChEMBL HTR2B Firewall, 5-Ancestry LD & ENTER-KIS 2.0
    # ------------------------------------------------------------------
    df_valv = pd.read_csv(tbl_dir / "rDrugN018_chembl34_htr2a_htr2b_valvulopathy_firewall.csv")
    df_ld = pd.read_csv(tbl_dir / "rDrugN019_5ancestry_1000g_ld_portability.csv")
    df_kis = pd.read_csv(tbl_dir / "rDrugN020_enter_kis2_prospective_connections.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.8))
    both_v = df_valv[df_valv["pchembl_HTR2A"].notna() & df_valv["pchembl_HTR2B"].notna()].copy()
    if not both_v.empty:
        c_v = [PALETTE["crimson"] if f else PALETTE["teal"] for f in both_v["htr2b_valvulopathy_risk_flag"]]
        ax1.scatter(both_v["pchembl_HTR2B"], both_v["pchembl_HTR2A"], c=c_v, s=52, alpha=0.88, edgecolors="#1E293B", linewidths=0.6)
        ax1.axvline(7.5, color=PALETTE["crimson"], linestyle="--", linewidth=1.1, label="HTR2B pChEMBL=7.5")
        for _, r in both_v.head(8).iterrows():
            ax1.annotate(str(r["molecule"])[:10], (r["pchembl_HTR2B"], r["pchembl_HTR2A"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax1.set_xlim(5.8, 9.6)
    ax1.set_xlabel("ChEMBL v34 HTR2B pChEMBL")
    ax1.set_ylabel("ChEMBL v34 HTR2A pChEMBL")
    ax1.set_title("A. HTR2A vs HTR2B Valvulopathy Plane (rDrugN018)")

    pops_cols = [c for c in ["median_r2_of_EUR_tagset_in_EUR", "median_r2_of_EUR_tagset_in_EAS", "median_r2_of_EUR_tagset_in_AMR", "median_r2_of_EUR_tagset_in_SAS", "median_r2_of_EUR_tagset_in_AFR"] if c in df_ld.columns]
    pop_means = [df_ld[c].mean() for c in pops_cols]
    ax2.bar(["EUR", "EAS", "AMR", "SAS", "AFR"][:len(pop_means)], pop_means, color=[PALETTE["navy"], PALETTE["teal"], PALETTE["purple"], PALETTE["gold"], PALETTE["coral"]][:len(pop_means)], width=0.55)
    ax2.axhline(0.30, color=PALETTE["crimson"], linestyle="--", linewidth=1.1, label="Fragility Threshold (r2=0.30)")
    ax2.set_ylabel("Mean Retained r2 of EUR High-LD Tagset")
    ax2.set_title("B. 5-Ancestry 1000G LD Portability (rDrugN019)")
    ax2.legend(fontsize=7.5)

    yk = np.arange(len(df_kis))
    ax3.barh(yk, df_kis["kis2_calibrated_prob"], color=PALETTE["navy"], alpha=0.9)
    ax3.axvline(0.80, color=PALETTE["teal"], linestyle="--", linewidth=1.1)
    ax3.set_yticks(yk)
    ax3.set_yticklabels(df_kis["bridge_or_tension"], fontsize=8.3)
    ax3.set_xlim(0.0, 1.05)
    ax3.set_xlabel("ENTER-KIS 2.0 Calibrated Probability")
    ax3.set_title("C. Prospective Master KG Calibration (rDrugN020)")
    stem8 = "Fig08_TrackF_PDB_S546A_HTR2B_5Ancestry_LD_FAERS_and_KIS2_Atlas"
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

    master = {
        "programme": "Programme EC-2026 (cheungngo/enter-conjectures x cheungngo/enter-genomics x cgr-v2.grok.me)",
        "suite_id": "rDrugN_R1",
        "governance_standard": "ENTER-SIS 4.4 + ENTER-KIS 2.0",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "missing_as_zero": False,
        "bar_increment": 0,
        "n_studies_planned": 21,
        "n_studies_completed": len(all_studies),
        "n_enter_genomics_packages_applied": 11,
        "enter_genomics_packages": [
            "enter_core", "cgr_enter", "enter_cell", "enter_spatial", "enter_coloc",
            "enter_mr", "enter_twas", "enter_ldsc", "enter_magma", "enter_fmap", "enter_prs",
        ],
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
                "verdict": s["verdict"],
            }
            for s in all_studies
        ],
    }
    write_strict_json(out_dir / "rDrugN_R1_Master_Summary.json", master)

    # Hash every file in out_dir (except ENTER_SHA256_MANIFEST.json itself)
    manifest_path = out_dir / "ENTER_SHA256_MANIFEST.json"
    entries = []
    files_map = {}
    for fp in sorted(out_dir.rglob("*")):
        if not fp.is_file() or fp.name == "ENTER_SHA256_MANIFEST.json" or "__pycache__" in fp.parts or ".pytest_cache" in fp.parts:
            continue
        rel = fp.relative_to(out_dir).as_posix()
        digest = cgr.sha256_file(fp)
        sz = int(fp.stat().st_size)
        entries.append({"path": rel, "sha256": digest, "bytes": sz})
        files_map[rel] = {"sha256": digest, "bytes": sz}

    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite_id": "rDrugN_R1",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_files": len(entries),
        "bar_increment": 0,
        "entries": entries,
        "files": files_map,
    }
    manifest["tree_digest_sha256"] = efmap.sha256_json(entries)
    write_strict_json(manifest_path, manifest)
    return manifest
