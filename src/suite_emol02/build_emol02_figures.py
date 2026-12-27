#!/usr/bin/env python3
"""Generate 6 publication-grade 300-DPI PNG + SVG figures from live EMOL02 outputs."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE_DIR = Path("<repo_root>/results/EMOL02")
STUDIES_DIR = BASE_DIR / "results" / "studies"
TABLES_DIR = BASE_DIR / "tables"
FIGURES_DIR = BASE_DIR / "figures"
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
})


def load_study(sid: str) -> dict:
    return json.loads((STUDIES_DIR / f"{sid}.json").read_text())


def save_fig(fig: plt.Figure, stem: str) -> None:
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES_DIR / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    # Fig 1: EMOL02vA (CORE Score high-ipTM failure) + EMOL02vB (Multi-state PDB Kabsch RMSD)
    sA = load_study("EMOL02vA")
    sB = load_study("EMOL02vB")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    metrics_a = [
        ("Overall PB Pass", float(sA["overall_posebusters_pass_rate"]) * 100.0),
        ("High-ipTM (>=0.8)\nPB Fail", float(sA["high_iptm_posebusters_fail_rate"]) * 100.0),
        ("High-ipTM (>=0.8)\nRMSD>=2A Fail", float(sA["high_iptm_rmsd_ge_2A_fail_rate"]) * 100.0),
        ("ipTM AUROC\n(x100)", float(sA["auroc_iptm_predicting_correct"]) * 100.0),
    ]
    axes[0].bar([m[0] for m in metrics_a], [m[1] for m in metrics_a], color=["#2b6cb0", "#c53030", "#dd6b20", "#2f855a"])
    axes[0].set_ylabel("Percentage / Score x100")
    axes[0].set_title(f"EMOL02vA: CORE Score Audit (N={sA['n_poses_audited']:,} Poses)")
    for i, (_, v) in enumerate(metrics_a):
        axes[0].text(i, v + 1.5, f"{v:.1f}", ha="center", fontsize=9, fontweight="bold")
    axes[0].set_ylim(0, 110)

    drifts = sB.get("multi_state_alignments", [])
    axes[1].barh([d["pair"] for d in drifts], [d["kabsch_ca_rmsd_A"] for d in drifts],
                 color=["#c53030" if d["exceeds_2p5A_drift"] else "#3182ce" for d in drifts])
    axes[1].axvline(2.5, color="#742a2a", linestyle="--", linewidth=1.2, label="2.5 A SEP-006 Gate")
    axes[1].set_xlabel("Kabsch C-alpha RMSD (Angstrom)")
    axes[1].set_title("EMOL02vB: Experimental Multi-State Pocket Drift")
    axes[1].legend(frameon=False)
    save_fig(fig, "fig_EMOL02_1_corescore_multistate")

    # Fig 2: EMOL02vE (VIEW leakage R2 drop) + EMOL02vF (SIE Fibre Cliffs)
    df_leak = pd.read_csv(TABLES_DIR / "emol02_table1_view_leakage_audit.csv")
    df_sie = pd.read_csv(TABLES_DIR / "emol02_table2_sie_identifiability_fibres.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    x = np.arange(len(df_leak))
    w = 0.27
    axes[0].bar(x - w, df_leak["r2_random"], width=w, label="Random", color="#718096")
    axes[0].bar(x, df_leak["r2_cold_murcko"], width=w, label="Cold Murcko", color="#2b6cb0")
    axes[0].bar(x + w, df_leak["r2_temporal"], width=w, label="Temporal", color="#dd6b20")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(df_leak["target"], rotation=45, ha="right", fontsize=8)
    axes[0].set_ylabel("Holdout R^2")
    axes[0].set_title("EMOL02vE: Multi-Axis Leakage Decomposition (VIEW)")
    axes[0].legend(frameon=False, fontsize=8)

    axes[1].barh(df_sie["target"], df_sie["max_d_cert"], color="#805ad5", alpha=0.85, label="Max D_cert (EQ-0105)")
    axes[1].barh(df_sie["target"], df_sie["minimax_lb_Df_half"], color="#38a169", alpha=0.45, label="Minimax D_f/2 (EQ-0104)")
    axes[1].set_xlabel("pChEMBL Uncertainty / Cliff Lower Bound")
    axes[1].set_title("EMOL02vF: SIE Exact Fibre Minimax & D_cert")
    axes[1].legend(frameon=False, fontsize=8)
    save_fig(fig, "fig_EMOL02_2_view_leakage_sie")

    # Fig 3: EMOL02vK (FreeSolv CNS Desolvation Barrier Atlas)
    df_desolv = pd.read_csv(TABLES_DIR / "emol02_table3_freesolv_desolvation_atlas.csv")
    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    colors = ["#c53030" if b else "#2b6cb0" for b in df_desolv["high_desolvation_barrier"]]
    ax.scatter(df_desolv["tpsa"], df_desolv["pred_dG_hyd_kcal"], c=colors, s=85, edgecolors="black", linewidth=0.6)
    for _, row in df_desolv.iterrows():
        ax.annotate(row["compound"], (row["tpsa"], row["pred_dG_hyd_kcal"]), xytext=(5, 3), textcoords="offset points", fontsize=8)
    ax.axvline(90.0, color="#742a2a", linestyle="--", linewidth=1.0, label="TPSA = 90 A^2 CNS Gate")
    ax.set_xlabel("Topological Polar Surface Area (TPSA, A^2)")
    ax.set_ylabel("Predicted Hydration Free Energy dG_hyd (kcal/mol)")
    ax.set_title("EMOL02vK: FreeSolv-Calibrated CNS Desolvation Barrier Atlas")
    ax.legend(frameon=False)
    save_fig(fig, "fig_EMOL02_3_freesolv_desolvation")

    # Fig 4: EMOL02vN + EMOL02vP (GTEx v10 Brain vs Whole Blood Asymmetry & Falsification)
    df_gtex = pd.read_csv(TABLES_DIR / "emol02_table4_gtex_v10_cns_vs_blood_asymmetry.csv").sort_values("log2_brain_vs_blood")
    sP = load_study("EMOL02vP")
    fig, ax = plt.subplots(figsize=(8.8, 4.8))
    cols = ["#2f855a" if v > 1.0 else ("#c53030" if v < -1.0 else "#718096") for v in df_gtex["log2_brain_vs_blood"]]
    ax.barh(df_gtex["gene"], df_gtex["log2_brain_vs_blood"], color=cols)
    ax.axvline(0.0, color="black", linewidth=0.9)
    ax.set_xlabel("log2((Brain Median TPM + 0.05) / (Whole Blood TPM + 0.05))")
    ax.set_title(f"EMOL02vN/vP: GTEx v10 Brain-vs-Blood Asymmetry (Blood-Proxy rho={sP['spearman_blood_vs_brain_tpm']}, p={sP['spearman_p_value']})")
    save_fig(fig, "fig_EMOL02_4_gtex_blood_brain_falsification")

    # Fig 5: EMOL02vQ (Conformal ADMET Coverage) + EMOL02vS (FAERS True-PS Bystander Inflation)
    df_adm = pd.read_csv(TABLES_DIR / "emol02_table5_conformal_admet_coverage.csv")
    df_faers = pd.read_csv(TABLES_DIR / "emol02_table7_faers_true_ps_audit.csv")
    df_faers_obs = df_faers[df_faers["status"] == "OBSERVED_LIVE_FAERS"].dropna(subset=["bystander_inflation_x"]).sort_values("bystander_inflation_x", ascending=True).tail(12)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    axes[0].bar(df_adm["endpoint"], df_adm["conformal_90_coverage"] * 100, color="#2b6cb0")
    axes[0].axhline(90.0, color="#c53030", linestyle="--", linewidth=1.2, label="Nominal 90% Target")
    axes[0].set_ylabel("Empirical Coverage (%)")
    axes[0].set_xticks(range(len(df_adm)))
    axes[0].set_xticklabels(df_adm["endpoint"], rotation=30, ha="right", fontsize=8)
    axes[0].set_ylim(0, 108)
    axes[0].set_title("EMOL02vQ: Cold-Murcko Split-Conformal Coverage")
    axes[0].legend(frameon=False)

    axes[1].barh(df_faers_obs["drug"], df_faers_obs["bystander_inflation_x"], color="#dd6b20")
    axes[1].axvline(1.0, color="black", linestyle=":", linewidth=1.0)
    axes[1].set_xlabel("Document-Level Bystander Inflation Factor (x)")
    axes[1].set_title("EMOL02vS: OpenFDA FAERS True-PS Inflation Stripped")
    save_fig(fig, "fig_EMOL02_5_conformal_admet_faers")

    # Fig 6: EMOL02vU (Modality-Stratified 4-Axis Pareto Frontier)
    df_par = pd.read_csv(TABLES_DIR / "emol02_table8_modality_stratified_pareto.csv")
    fig, ax = plt.subplots(figsize=(9.2, 5.0))
    mod_colors = {
        "Orthosteric_SM": "#2b6cb0",
        "Allosteric_Covalent_SM": "#dd6b20",
        "Degrader_PROTAC_PPI": "#805ad5",
        "Splice_ASO_Biologic": "#2f855a",
    }
    for mod, grp in df_par.groupby("modality"):
        opt = grp[grp["pareto_optimal_in_stratum"] == True]
        dom = grp[grp["pareto_optimal_in_stratum"] == False]
        ax.scatter(dom["axis1_ot_disease"], dom["axis3_clinical_norm"], color=mod_colors.get(mod, "gray"), alpha=0.35, s=45)
        ax.scatter(opt["axis1_ot_disease"], opt["axis3_clinical_norm"], color=mod_colors.get(mod, "gray"), edgecolors="black", linewidth=1.1, s=110, label=f"{mod} (Pareto)")
        for _, r in opt.iterrows():
            ax.annotate(r["gene"], (r["axis1_ot_disease"], r["axis3_clinical_norm"]), xytext=(4, 3), textcoords="offset points", fontsize=8, fontweight="bold")
    ax.set_xlabel("Axis 1: Open Targets Top Disease Score")
    ax.set_ylabel("Axis 3: Normalized ClinicalTrials.gov v2 Depth")
    ax.set_title("EMOL02vU: Modality-Stratified 4-Axis Lifted[T] Pareto Frontier")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    save_fig(fig, "fig_EMOL02_6_modality_pareto_kg")
    print("Generated 6 PNG + 6 SVG figures successfully.")


if __name__ == "__main__":
    main()
