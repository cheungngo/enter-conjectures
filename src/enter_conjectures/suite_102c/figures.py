"""Publication-quality 300-DPI figures for Study 102C vNext."""
from __future__ import annotations

import pathlib
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_102cvd(res_d: Dict[str, Any], out_png: pathlib.Path) -> pathlib.Path:
    df53 = pd.DataFrame(res_d["all_gse53987_rows"])
    df80 = pd.DataFrame(res_d["all_gse80655_rows"])

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.0), dpi=300)

    # Panel A: GSE53987 SCZ Tier2 CAMERA t-stat across 3 regions for top 12 sets
    ax = axes[0]
    sub53 = df53[(df53["contrast"] == "SCZ_vs_CTRL") & (df53["tier"] == "Tier2_Cov")]
    piv = sub53.pivot_table(index="gene_set", columns="region", values="t_camera")
    if not piv.empty:
        piv["max_abs"] = piv.abs().max(axis=1)
        piv = piv.sort_values("max_abs", ascending=False).head(12).drop(columns=["max_abs"])
        regs = [r for r in ["PFC_BA46", "HIP", "STR"] if r in piv.columns]
        piv = piv[regs]
        y = np.arange(len(piv))
        h = 0.26
        colors = ["#1f77b4", "#ff7f0e", "#2ca02c"]
        for i, r in enumerate(regs):
            ax.barh(y + (i - 1) * h, piv[r].fillna(0).values, height=h, label=r, color=colors[i], alpha=0.88)
        ax.axvline(0, color="#333", lw=0.8)
        ax.set_yticks(y)
        ax.set_yticklabels([s.replace("V2_KEGG_", "KEGG: ").replace("V2_GOBP_", "GOBP: ").replace("CGR_", "CGR: ")[:32] for s in piv.index], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel("CAMERA-VIF t-statistic (SCZ vs CTRL, Tier 2 Covariate-Adjusted)", fontsize=9)
        ax.set_title("A. GSE53987 3-Region Insight-Circuit CAMERA-VIF", fontsize=10.5, fontweight="bold")
        ax.legend(frameon=False, fontsize=8)
        ax.grid(axis="x", ls="--", alpha=0.35)

    # Panel B: Cross-cohort replication scatter (GSE53987 PFC_BA46 vs GSE80655 DLPFC)
    ax2 = axes[1]
    a = df53[(df53["region"] == "PFC_BA46") & (df53["contrast"] == "SCZ_vs_CTRL") & (df53["tier"] == "Tier2_Cov")].set_index("gene_set")["t_camera"].dropna()
    b = df80[(df80["region"] == "DLPFC") & (df80["contrast"] == "SCZ_vs_CTRL") & (df80["tier"] == "Tier2_Cov")].set_index("gene_set")["t_camera"].dropna()
    shared = a.index.intersection(b.index)
    if len(shared) >= 3:
        xa, xb = a.loc[shared].values, b.loc[shared].values
        ax2.scatter(xa, xb, c="#2b5c8f", s=55, edgecolor="white", lw=0.6, alpha=0.9)
        ax2.axhline(0, color="#666", lw=0.7, ls=":")
        ax2.axvline(0, color="#666", lw=0.7, ls=":")
        m, c = np.polyfit(xa, xb, 1)
        xs = np.linspace(xa.min(), xa.max(), 50)
        ax2.plot(xs, m * xs + c, color="#d62728", lw=1.4, ls="--")
        # Label top 6 extreme sets
        order = np.argsort(np.abs(xa) + np.abs(xb))[::-1][:6]
        for idx in order:
            lbl = shared[idx].replace("V2_KEGG_", "").replace("V2_GOBP_", "").replace("CGR_", "")[:20]
            ax2.annotate(lbl, (xa[idx], xb[idx]), fontsize=7.5, xytext=(4, 3), textcoords="offset points")
        repl_txt = ""
        for r in res_d.get("cross_cohort_replication", []):
            if r["gse53987_region"] == "PFC_BA46" and r["gse80655_region"] == "DLPFC":
                repl_txt = f"r = {r['pearson_r']:.3f}, rho = {r['spearman_rho']:.3f}, sign = {r['sign_concordance']*100:.0f}%"
        ax2.set_xlabel("GSE53987 PFC_BA46 CAMERA t (Microarray)", fontsize=9)
        ax2.set_ylabel("GSE80655 DLPFC CAMERA t (RNA-seq)", fontsize=9)
        ax2.set_title(f"B. Cross-Cohort Cortical Replication\n({repl_txt})", fontsize=10.5, fontweight="bold")
        ax2.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png


def plot_102cve(res_e: Dict[str, Any], out_png: pathlib.Path) -> pathlib.Path:
    df = pd.DataFrame(res_e["drug_audit_table"])
    df_r = pd.DataFrame(res_e["triple_stack_rescue"])

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 6.2), dpi=300)

    # Panel A: Drug PPD Cosine Forest (Top 10 Rescue vs Top 10 Dysphoria/Risk-aligned)
    ax = axes[0]
    df_s = df.sort_values("ppd_cosine")
    show = pd.concat([df_s.head(10), df_s.tail(10)]).drop_duplicates("drug")
    y = np.arange(len(show))
    colors = [
        "#2ca02c" if c.startswith(("CGR_", "Glutamatergic_"))
        else ("#d62728" if c.startswith(("FGA", "SGA")) else ("#1f77b4" if c.startswith("Adjunct_") else "#7f7f7f"))
        for c in show["drug_class"]
    ]
    ax.barh(y, show["ppd_cosine"].values, color=colors, alpha=0.88, height=0.72)
    ax.errorbar(
        show["ppd_cosine"].values, y,
        xerr=[show["ppd_cosine"].values - show["ppd_ci95_lo"].values, show["ppd_ci95_hi"].values - show["ppd_cosine"].values],
        fmt="none", ecolor="#222", elinewidth=0.9, capsize=2,
    )
    ax.axvline(0, color="#222", lw=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['drug']} ({r['drug_class'].split('_')[0]})" for _, r in show.iterrows()], fontsize=8)
    ax.set_xlabel("Signed Cosine vs 097DvC PPD Axis (<0 = Rescue, >0 = Dysphoria/Risk)", fontsize=9)
    ax.set_title("A. LINCS L1000 Antipsychotics vs CGR/Adjuncts (95% Boot CI)", fontsize=10.5, fontweight="bold")
    ax.grid(axis="x", ls="--", alpha=0.35)

    # Panel B: Triple-Stack Rescue Delta Cosine
    ax2 = axes[1]
    if not df_r.empty:
        y2 = np.arange(len(df_r))
        c2 = ["#1b9e77" if d < 0 else "#d95f02" for d in df_r["delta_ppd_cos"]]
        ax2.barh(y2, df_r["delta_ppd_cos"].values, color=c2, alpha=0.88, height=0.68)
        ax2.axvline(0, color="#222", lw=0.9)
        ax2.set_yticks(y2)
        ax2.set_yticklabels(df_r["stack_label"].values, fontsize=8.2)
        ax2.invert_yaxis()
        ax2.set_xlabel("Delta PPD Cosine vs Antipsychotic Centroid (<0 = Reversal)", fontsize=9)
        ax2.set_title("B. Triple-Stack Rescue Simulations (AP + 2-Agent Stack)", fontsize=10.5, fontweight="bold")
        ax2.grid(axis="x", ls="--", alpha=0.35)

    plt.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png


def plot_102cvg(res_g: Dict[str, Any], out_png: pathlib.Path) -> pathlib.Path:
    lam = res_g["lambda_gc_audit"]
    mods = pd.DataFrame(res_g["cgr_module_enrichment"])
    clf = res_g["cross_cohort_classifier"]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8), dpi=300)

    # Panel A: Genomic Inflation Lambda_GC Before vs After Deep Confounder Adjustment
    ax = axes[0]
    labels = ["GSE152026\nM0 Unadj", "GSE152026\nM2 DeepAdj", "GSE152027\nM0 Unadj", "GSE152027\nM2 DeepAdj", "Meta M2\n(IVW FE)"]
    vals = [
        lam["GSE152026_M0_unadjusted_lambda_bg"],
        lam["GSE152026_M2_deep_adj_lambda_bg"],
        lam["GSE152027_M0_unadjusted_lambda_bg"],
        lam["GSE152027_M2_deep_adj_lambda_bg"],
        lam["Meta_M2_FE_lambda_bg"],
    ]
    cols = ["#d62728", "#2ca02c", "#d62728", "#2ca02c", "#1f77b4"]
    ax.bar(range(len(labels)), vals, color=cols, alpha=0.88, width=0.62)
    ax.axhline(1.0, color="#222", ls="--", lw=1.0)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.03, f"{v:.2f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Genomic Inflation Factor (lambda_GC)", fontsize=9)
    ax.set_title("A. Smoking + 6-Lineage Confounder Control", fontsize=10, fontweight="bold")
    ax.grid(axis="y", ls="--", alpha=0.35)

    # Panel B: CGR Module Methylation Mean |Z| (Full vs No-MHC)
    ax2 = axes[1]
    if not mods.empty:
        y = np.arange(len(mods))
        ax2.barh(y - 0.18, mods["full_mean_abs_z"].fillna(0).values, height=0.34, label="Full Genome", color="#1f77b4", alpha=0.88)
        ax2.barh(y + 0.18, mods["no_mhc_mean_abs_z"].fillna(0).values, height=0.34, label="Excl. ext-MHC", color="#ff7f0e", alpha=0.88)
        ax2.set_yticks(y)
        ax2.set_yticklabels([m.replace("CGR_", "") for m in mods["module"]], fontsize=8)
        ax2.invert_yaxis()
        ax2.set_xlabel("Gene-Level Mean |Z| (Meta M2)", fontsize=9)
        ax2.set_title("B. CGR 9-Module Enrichment (Full vs No-MHC)", fontsize=10, fontweight="bold")
        ax2.legend(frameon=False, fontsize=8)
        ax2.grid(axis="x", ls="--", alpha=0.35)

    # Panel C: Strict Cross-Cohort FEP Classifier AUCs
    ax3 = axes[2]
    d1 = clf["train_GSE152026_test_GSE152027"]
    d2 = clf["train_GSE152027_test_GSE152026"]
    x = np.arange(3)
    w = 0.34
    v1 = [d1["auc_base_cov_only"], d1["auc_plus_non_mhc"], d1["auc_plus_full_panel"]]
    v2 = [d2["auc_base_cov_only"], d2["auc_plus_non_mhc"], d2["auc_plus_full_panel"]]
    ax3.bar(x - w / 2, v1, width=w, label="Train 26 -> Test 27", color="#2b5c8f", alpha=0.9)
    ax3.bar(x + w / 2, v2, width=w, label="Train 27 -> Test 26", color="#1b9e77", alpha=0.9)
    for i in range(3):
        ax3.text(x[i] - w / 2, v1[i] + 0.01, f"{v1[i]:.3f}", ha="center", va="bottom", fontsize=7.5)
        ax3.text(x[i] + w / 2, v2[i] + 0.01, f"{v2[i]:.3f}", ha="center", va="bottom", fontsize=7.5)
    ax3.set_xticks(x)
    ax3.set_xticklabels(["Base Covs\n(Smk+Leuk+Sex)", "+ Non-MHC\nPanel", "+ Full Panel\n(incl. MHC)"], fontsize=8)
    ax3.set_ylim(0.5, 1.0)
    ax3.set_ylabel("Cross-Cohort ROC-AUC", fontsize=9)
    ax3.set_title("C. Strict Cross-Cohort FEP Classification", fontsize=10, fontweight="bold")
    ax3.legend(frameon=False, fontsize=8)
    ax3.grid(axis="y", ls="--", alpha=0.35)

    plt.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png
