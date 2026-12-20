"""
Programme 083H — Publication-Grade 300-DPI Figure Generator (Fig1-Fig6)
All values strictly read from live empirical CSV/JSON outputs of 083HvA-083HvX.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

PAL = {
    "navy": "#1B365D",
    "teal": "#008080",
    "amber": "#D97706",
    "coral": "#DC2626",
    "slate": "#475569",
    "mint": "#059669",
    "violet": "#6D28D9",
}


def generate_all_figures(results_dir: str | Path) -> List[str]:
    res = Path(results_dir)
    fig_dir = res / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    saved: List[str] = []

    # ------------------------------------------------------------------
    # Fig 1: Axis I — Glial Circadian Amplitude & OXPHOS-GSH Coupling (083HvA & 083HvC)
    # ------------------------------------------------------------------
    cos_df = pd.read_csv(res / "083HvC" / "083HvC_glial_circadian_cosinor.csv")
    a_df = pd.read_csv(res / "083HvA" / "083HvA_glial_oxphos_gsh_coupling.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    piv = cos_df.pivot(index="module", columns="cell_type", values="circadian_amplitude_sd").fillna(0.0)
    y_pos = np.arange(len(piv))
    h = 0.36
    axes[0].barh(y_pos - h / 2, piv.get("Aged_Astrocyte", 0), height=h, color=PAL["teal"], label="Aged Astrocyte (n=11)")
    axes[0].barh(y_pos + h / 2, piv.get("Aged_Microglia", 0), height=h, color=PAL["amber"], label="Aged Microglia (n=11)")
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([m.replace("_", " ") for m in piv.index], fontsize=8.5)
    axes[0].set_xlabel("24h Circadian Cosinor Amplitude (SD)")
    axes[0].set_title("A. Glial Circadian Maintenance Amplitude (083HvC)")
    axes[0].legend(frameon=False, fontsize=8.5)

    x_pos = np.arange(len(a_df))
    yerr_lo = np.maximum(0.0, a_df["r_OXPHOS_GSH"].values - a_df["ci_lo"].fillna(a_df["r_OXPHOS_GSH"]).values)
    yerr_hi = np.maximum(0.0, a_df["ci_hi"].fillna(a_df["r_OXPHOS_GSH"]).values - a_df["r_OXPHOS_GSH"].values)
    axes[1].bar(x_pos, a_df["r_OXPHOS_GSH"], color=[PAL["teal"], PAL["amber"]], width=0.5, yerr=[yerr_lo, yerr_hi], capsize=5)
    axes[1].axhline(0, color=PAL["slate"], lw=0.8, ls="--")
    axes[1].set_xticks(x_pos)
    axes[1].set_xticklabels(a_df["cell_type"].str.replace("_", "\n"))
    axes[1].set_ylabel("OXPHOS–GSH Pearson r (95% CI)")
    axes[1].set_title("B. Glial OXPHOS–GSH Coupling Contrast (083HvA)")
    axes[1].set_ylim(-1.05, 1.05)
    fig.tight_layout()
    p1 = fig_dir / "Fig1_083HvA_HvC_Glial_Redox_Circadian.png"
    fig.savefig(p1, dpi=300, bbox_inches="tight")
    plt.close(fig)
    saved.append(str(p1))

    # ------------------------------------------------------------------
    # Fig 2: Axis II — Translational Buffering (083HvD) & Complex Dispersion (083HvF)
    # ------------------------------------------------------------------
    hvd = pd.read_csv(res / "083HvD" / "083HvD_translational_buffering_atlas.csv")
    hvf = pd.read_csv(res / "083HvF" / "083HvF_complex_stoichiometry_dispersion.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))
    liv = hvd[hvd["tissue"] == "liver"].sort_values("beta_age_x_ribo")
    y_pos = np.arange(len(liv))
    axes[0].errorbar(
        liv["beta_age_x_ribo"], y_pos,
        xerr=1.96 * liv["se_interaction"], fmt="o", color=PAL["navy"], ecolor=PAL["slate"], capsize=3
    )
    axes[0].axvline(0, color=PAL["coral"], ls="--", lw=1.0)
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([m.replace("_", " ") for m in liv["module"]], fontsize=8.2)
    axes[0].set_xlabel("Age × Ribo Interaction (log2CPM/yr, 95% CI)")
    axes[0].set_title("A. Liver Translational Buffering (083HvD, GSE123981)")

    sub_f = hvf[hvf["cohort"] == "GSE123981_liver"].pivot(index="complex", columns="modality", values="beta_dispersion_per_year").fillna(0.0)
    yf = np.arange(len(sub_f))
    axes[1].barh(yf - 0.18, sub_f.get("RNA", 0), height=0.35, color=PAL["teal"], label="RNA Dispersion Slope")
    axes[1].barh(yf + 0.18, sub_f.get("RIBO", 0), height=0.35, color=PAL["coral"], label="Ribo Dispersion Slope")
    axes[1].axvline(0, color=PAL["slate"], ls="--", lw=0.8)
    axes[1].set_yticks(yf)
    axes[1].set_yticklabels([c.replace("_", " ") for c in sub_f.index], fontsize=8.5)
    axes[1].set_xlabel("Complex MAD Dispersion Slope (SD/yr)")
    axes[1].set_title("B. Complex Stoichiometry Drift: RNA vs Ribo (083HvF)")
    axes[1].legend(frameon=False, fontsize=8.5)
    fig.tight_layout()
    p2 = fig_dir / "Fig2_083HvD_HvF_Translational_Buffering_Stoichiometry.png"
    fig.savefig(p2, dpi=300, bbox_inches="tight")
    plt.close(fig)
    saved.append(str(p2))

    # ------------------------------------------------------------------
    # Fig 3: Axis III — Subtelomeric Enrichment (083HvI) & Senescence Mimicry (083HvJ)
    # ------------------------------------------------------------------
    hvi = pd.read_csv(res / "083HvI" / "083HvI_subtelomeric_genomic_enrichment.csv")
    hvj = pd.read_csv(res / "083HvJ" / "083HvJ_senescence_specificity_decomposition.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    order_b = ["Subtelomeric_<1Mb", "Subtelomeric_1_5Mb", "Internal_>5Mb"]
    hvi_o = hvi.set_index("region_bin").reindex([b for b in order_b if b in hvi["region_bin"].values]).reset_index()
    axes[0].bar(range(len(hvi_o)), hvi_o["mean_abs_age_slope"], color=[PAL["coral"], PAL["amber"], PAL["navy"]], width=0.55)
    axes[0].set_xticks(range(len(hvi_o)))
    axes[0].set_xticklabels([f"{b}\n(n={n})" for b, n in zip(hvi_o["region_bin"], hvi_o["n_genes"])], fontsize=8.5)
    axes[0].set_ylabel("Mean |Age Slope| (log2FPKM / decade)")
    axes[0].set_title("A. Subtelomeric vs Internal Aging Instability (083HvI)")

    lbls = [f"{r['cohort'].split('_')[0]}\n{r['signature'].split('_')[0]}" for _, r in hvj.iterrows()]
    x = np.arange(len(hvj))
    axes[1].bar(x, hvj["r2_joint_confounders"], color=PAL["coral"], label="Explained by Proliferation (A27) + Inflam (A26)")
    axes[1].bar(x, hvj["residual_senescence_specific_frac"], bottom=hvj["r2_joint_confounders"], color=PAL["teal"], label="Residual Senescence-Specific Variance")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(lbls, fontsize=8.5)
    axes[1].set_ylabel("Fraction of Signature Variance")
    axes[1].set_ylim(0, 1.08)
    axes[1].set_title("B. Senescence Signature Specificity Audit (083HvJ)")
    axes[1].legend(frameon=False, fontsize=8.0, loc="upper right")
    fig.tight_layout()
    p3 = fig_dir / "Fig3_083HvI_HvJ_Subtelomeric_Senescence_Specificity.png"
    fig.savefig(p3, dpi=300, bbox_inches="tight")
    plt.close(fig)
    saved.append(str(p3))

    # ------------------------------------------------------------------
    # Fig 4: Axis IV — Evolutionary Aging-Longevity Opposition (083HvM)
    # ------------------------------------------------------------------
    hvm = pd.read_csv(res / "083HvM" / "083HvM_aging_longevity_opposition_modules.csv")
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    ax.axhline(0, color=PAL["slate"], ls="--", lw=0.8)
    ax.axvline(0, color=PAL["slate"], ls="--", lw=0.8)
    colors = [PAL["mint"] if (a < 0 and l > 0) else (PAL["coral"] if (a > 0 and l < 0) else PAL["navy"])
              for a, l in zip(hvm["mean_A_aging"], hvm["mean_L_longevity"])]
    ax.scatter(hvm["mean_A_aging"], hvm["mean_L_longevity"], c=colors, s=60, alpha=0.88, edgecolors="white", lw=0.6)
    top_lbl = hvm.reindex(hvm["opposition_product_neg_AL"].abs().sort_values(ascending=False).index).head(10)
    for _, r in top_lbl.iterrows():
        ax.annotate(r["module"].split("_", 1)[0], (r["mean_A_aging"], r["mean_L_longevity"]),
                    xytext=(4, 3), textcoords="offset points", fontsize=8.0)
    ax.set_xlabel("Within-Species Mouse Liver Aging Slope A_g (GSE123981)")
    ax.set_ylabel("Between-Species Mammalian Longevity Slope L_g (GSE227359+AnAge)")
    ax.set_title("Evolutionary Aging–Longevity Opposition Across 30 Modules (083HvM)")
    fig.tight_layout()
    p4 = fig_dir / "Fig4_083HvM_Evolutionary_Aging_Longevity_Opposition.png"
    fig.savefig(p4, dpi=300, bbox_inches="tight")
    plt.close(fig)
    saved.append(str(p4))

    # ------------------------------------------------------------------
    # Fig 5: Axis VI — Locked MRS v2 External AUROC (083HvQ) & RNA-Protein Concordance (083HvR)
    # ------------------------------------------------------------------
    hvq = pd.read_csv(res / "083HvQ" / "083HvQ_locked_mrs_v2_external_validation.csv")
    hvr = pd.read_csv(res / "083HvR" / "083HvR_human_muscle_rna_protein_discordance.csv").dropna(subset=["gse164471_rna_r_age", "pxd011967_muscle_prot_r"])
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))
    cohorts_q = hvq["cohort"].unique()
    sub_q = hvq[hvq["cohort"] == cohorts_q[0]].copy()
    yq = np.arange(len(sub_q))
    axes[0].barh(yq, sub_q["auroc"], color=PAL["navy"], alpha=0.88)
    axes[0].axvline(0.5, color=PAL["coral"], ls="--", lw=1.0)
    axes[0].set_yticks(yq)
    axes[0].set_yticklabels(sub_q["model"].str.replace("_", " "), fontsize=8.5)
    axes[0].set_xlim(0.35, 1.0)
    axes[0].set_xlabel("External AUROC (Zero-Refit Locked Score)")
    axes[0].set_title(f"A. Locked MRS v2 Transport ({cohorts_q[0].split('_')[0]})")

    axes[1].scatter(hvr["gse164471_rna_r_age"], hvr["pxd011967_muscle_prot_r"], c=PAL["teal"], s=65, edgecolors="white")
    axes[1].axhline(0, color=PAL["slate"], ls="--", lw=0.8)
    axes[1].axvline(0, color=PAL["slate"], ls="--", lw=0.8)
    for _, r in hvr.iterrows():
        axes[1].annotate(r["module"].split("_")[0], (r["gse164471_rna_r_age"], r["pxd011967_muscle_prot_r"]),
                         xytext=(4, 3), textcoords="offset points", fontsize=8.0)
    axes[1].set_xlabel("Human Muscle RNA Age Correlation r (GSE164471)")
    axes[1].set_ylabel("Human Muscle Proteome Age Correlation r (PXD011967)")
    axes[1].set_title("B. Human Muscle RNA vs Proteome Concordance (083HvR)")
    fig.tight_layout()
    p5 = fig_dir / "Fig5_083HvQ_HvR_Locked_MRS_Validation_and_RNA_Protein.png"
    fig.savefig(p5, dpi=300, bbox_inches="tight")
    plt.close(fig)
    saved.append(str(p5))

    # ------------------------------------------------------------------
    # Fig 6: Axis VIII — Coordination Breakdown (083HvV) & Latent States BIC (083HvW)
    # ------------------------------------------------------------------
    hvv = pd.read_csv(res / "083HvV" / "083HvV_coordination_breakdown_4cohorts.csv")
    hvv_ok = hvv[hvv["status"] == "OK"].copy()
    hvw_bic = pd.read_csv(res / "083HvW" / "083HvW_gmm_bic_model_selection.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    xv = np.arange(len(hvv_ok))
    w = 0.26
    axes[0].bar(xv - w, hvv_ok["auroc_mean_expr_only"], width=w, color=PAL["slate"], label="Mean Expression Only")
    axes[0].bar(xv, hvv_ok["auroc_pure_coord_only"], width=w, color=PAL["teal"], label="Pure Coordination (Mean+Var Removed)")
    axes[0].bar(xv + w, hvv_ok["auroc_d2_raw"], width=w, color=PAL["navy"], label="Full Ledoit-Wolf D²")
    axes[0].axhline(0.5, color=PAL["coral"], ls="--", lw=0.9)
    axes[0].set_xticks(xv)
    axes[0].set_xticklabels([c.split("_")[0] for c in hvv_ok["cohort"]], fontsize=8.8)
    axes[0].set_ylabel("Age-Group Discrimination AUROC")
    axes[0].set_ylim(0.35, 1.05)
    axes[0].set_title("A. Coordination Breakdown Across 4 Human Cohorts (083HvV)")
    axes[0].legend(frameon=False, fontsize=7.8)

    axes[1].plot(range(len(hvw_bic)), hvw_bic["BIC"], marker="o", lw=2.2, color=PAL["violet"])
    axes[1].set_xticks(range(len(hvw_bic)))
    axes[1].set_xticklabels(hvw_bic["model"])
    axes[1].set_ylabel("Gaussian Mixture BIC (Lower = Better)")
    axes[1].set_xlabel("Number of Discrete Latent Resilience States")
    axes[1].set_title("B. Continuous vs Discrete Latent States BIC (083HvW)")
    fig.tight_layout()
    p6 = fig_dir / "Fig6_083HvV_HvW_Coordination_Breakdown_and_Latent_States.png"
    fig.savefig(p6, dpi=300, bbox_inches="tight")
    plt.close(fig)
    saved.append(str(p6))

    return saved
