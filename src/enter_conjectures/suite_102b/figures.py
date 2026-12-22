"""Publication-Quality 300-DPI Figures for Study 102B vNext (5 Arms)."""
from __future__ import annotations

from pathlib import Path
from typing import Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
    }
)


def generate_all_figures(results_dir: Path, fig_dir: Path) -> Dict[str, str]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    out: Dict[str, str] = {}

    # Fig 1: 102BvB v3.0 — GTEx v10 SuSiE cis-eQTL/sQTL vs Open Targets 4-Disorder Backbone
    bb = pd.read_csv(results_dir / "102BvB_v3_gene_causal_backbone.csv")
    top_bb = bb[bb["n_credible_sets"] > 0].head(18).iloc[::-1]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 5.2))
    ax1.barh(top_bb["gene"], top_bb["ot_mean_4dis"], color="#2b5c8f", alpha=0.88)
    ax1.set_xlabel("Open Targets Mean 4-Disorder Score (MDD/BIP/SCZ/OCD)")
    ax1.set_title("Top 18 SuSiE-Backed CGR Causal Anchors")
    ax1.grid(axis="x", alpha=0.25)

    ax2.barh(top_bb["gene"], top_bb["max_susie_pip"].fillna(0), color="#d95f02", alpha=0.88)
    ax2.axvline(0.5, color="black", ls="--", lw=0.8, label="PIP = 0.50")
    ax2.set_xlabel("Max GTEx v10 Brain SuSiE PIP")
    ax2.set_title("Fine-Mapped Posterior Inclusion Probability (5 Brain Datasets)")
    ax2.legend(frameon=False, loc="lower right")
    ax2.grid(axis="x", alpha=0.25)
    fig.suptitle("102BvB v3.0: Live GTEx v10 SuSiE cis-eQTL/sQTL × Open Targets 4-Disorder Causal Backbone", fontweight="bold", y=1.02)
    fig.tight_layout()
    p1 = fig_dir / "fig1_102BvB_susie_opentargets.png"
    fig.savefig(p1, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out["fig1_102BvB"] = p1.name

    # Fig 2: 102BvBp2 v2.0 — SuSiE Fine-Mapping Credible-Set Landscape (PIP vs CS Size)
    leads = pd.read_csv(results_dir / "102BvB_v3_eqtl_susie_leads.csv")
    fig, ax = plt.subplots(figsize=(8.0, 5.0))
    ds_colors = {
        "BA9_PFC_ge": "#1f77b4",
        "BA9_PFC_sQTL": "#d62728",
        "Hippocampus_ge": "#2ca02c",
        "Amygdala_ge": "#9467bd",
        "ACC_BA24_ge": "#ff7f0e",
    }
    for ds, grp in leads.groupby("dataset"):
        ax.scatter(np.log10(np.maximum(grp["cs_size"], 1)), grp["pip"], s=32, alpha=0.75, label=ds, color=ds_colors.get(ds, "#333"))
    top_hi = leads.sort_values("pip", ascending=False).drop_duplicates("gene").head(12)
    for r in top_hi.itertuples():
        ax.annotate(r.gene, (np.log10(max(r.cs_size, 1)), r.pip), fontsize=7.5, xytext=(4, 2), textcoords="offset points")
    ax.axhline(0.5, color="gray", ls="--", lw=0.8)
    ax.set_xlabel("log10(SuSiE Credible-Set Size) [Smaller = Sharper Fine-Mapping]")
    ax.set_ylabel("Lead Variant SuSiE PIP")
    ax.set_title("102BvBp2 v2.0: Live GTEx v10 Multi-Region Brain SuSiE Fine-Mapping Across 159 CGR Anchors")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    p2 = fig_dir / "fig2_102BvBp2_susie_finemap.png"
    fig.savefig(p2, dpi=300)
    plt.close(fig)
    out["fig2_102BvBp2"] = p2.name

    # Fig 3: 102BvC v6.0 — Greedy CGR-Lite Pruning Curve & Permutation Z-Scores
    prune = pd.read_csv(results_dir / "102BvC_v6_greedy_pruning_curve.csv")
    perm = pd.read_csv(results_dir / "102BvC_v6_permutation_null_pk.csv").dropna(subset=["z_score"]).sort_values("z_score")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.6))
    ax1.plot(prune["k_remaining"], prune["pct_of_full"], marker="o", color="#2166ac", lw=2.0)
    for r in prune.itertuples():
        if r.k_remaining in (12, 6, 4, 3, 2, 1):
            ax1.annotate(f"k={r.k_remaining}\n({r.pct_of_full:.1f}%)", (r.k_remaining, r.pct_of_full), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=7.5)
    ax1.invert_xaxis()
    ax1.set_xlabel("CGR Components Retained (k)")
    ax1.set_ylabel("% of Full 12-Component Coverage")
    ax1.set_title("Greedy Backward CGR-Lite Pruning (PK-Gated)")
    ax1.grid(alpha=0.25)

    cols = ["#1b9e77" if (q < 0.05 and z > 0) else ("#7570b3" if (p < 0.05 and z > 0) else "#999999") for z, p, q in zip(perm["z_score"], perm["p_value"], perm["q_bh"])]
    ax2.barh(perm["component"], perm["z_score"], color=cols)
    ax2.axvline(0, color="black", lw=0.8)
    ax2.axvline(1.96, color="#d95f02", lw=0.9, ls="--", label="Z = +1.96")
    ax2.set_xlabel("Degree-Matched Permutation Z (1,000 Perms)")
    ax2.set_title("Component Irreplaceability (Green = FDR < 0.05)")
    ax2.legend(frameon=False, fontsize=8)
    ax2.grid(axis="x", alpha=0.25)
    fig.suptitle("102BvC v6.0: Live ChEMBL + Open Targets + STRING v12 Network Pruning & Irreplaceability", fontweight="bold", y=1.02)
    fig.tight_layout()
    p3 = fig_dir / "fig3_102BvC_pruning_perm.png"
    fig.savefig(p3, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out["fig3_102BvC"] = p3.name

    # Fig 4: 102BvD v8.0 — 3-Cohort Pan-Brain Psychiatric CGR Synapse Ledger
    df_d = pd.read_csv(results_dir / "102BvD_v8_panbrain_synapse_ledger.csv")
    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    y = np.arange(len(df_d))
    h = 0.25
    ax.barh(y + h, df_d["gandal_pan_z"], height=h, color="#1f77b4", label="Gandal 2018 (Pan-Psychiatric)")
    ax.barh(y, df_d["der13_pan_z"], height=h, color="#d62728", label="PsychENCODE DER-13 (Signed Hypergeom)")
    ax.barh(y - h, df_d["gse53987_BA46_pan_camZ"], height=h, color="#2ca02c", label="GSE53987 BA46 (CAMERA-VIF)")
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels(df_d["module"], fontsize=8.5)
    ax.set_xlabel("Module Dysregulation Z-Score (Negative = Synaptic Downregulation)")
    ax.set_title("102BvD v8.0: Live 3-Cohort Pan-Brain CGR 6-Module Synapse Ledger")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    p4 = fig_dir / "fig4_102BvD_panbrain_ledger.png"
    fig.savefig(p4, dpi=300)
    plt.close(fig)
    out["fig4_102BvD"] = p4.name

    # Fig 5: 102BvE v8.0 — Live LINCS L1000 3-Cohort Disease Reversal Benchmark
    df_e = pd.read_csv(results_dir / "102BvE_v8_lincs_3cohort_benchmark.csv").sort_values("stouffer_3cohort_comp_z")
    cat_colors = {
        "CGR_Stack": "#e74c3c",
        "CGR_Core_CYP2D6i": "#2980b9",
        "CGR_Core": "#2980b9",
        "CGR_cAMP": "#2980b9",
        "CGR_Senolytic_TrkB": "#2980b9",
        "CYP2D6i_Comparator": "#f39c12",
        "FDA_CNS_Benchmark": "#7f8c8d",
    }
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    cols_e = [cat_colors.get(c, "#7f8c8d") for c in df_e["category"]]
    ax.barh(df_e["agent"], df_e["stouffer_3cohort_comp_z"], color=cols_e, alpha=0.9)
    ax.axvline(0, color="black", lw=0.8)
    ax.axvline(1.96, color="#27ae60", ls="--", lw=0.9, label="Z = +1.96 (Competitive Null)")
    ax.set_xlabel("3-Cohort Competitive-Null Stouffer Reversal Z (Gandal + GSE53987 + GSE12649)")
    ax.set_title("102BvE v8.0: Live LINCS L1000 3-Cohort Cortical Reversal Benchmark (Red=CGR Stack, Blue=CGR, Orange=CYP2D6i)")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    p5 = fig_dir / "fig5_102BvE_lincs_reversal.png"
    fig.savefig(p5, dpi=300)
    plt.close(fig)
    out["fig5_102BvE"] = p5.name

    return out
