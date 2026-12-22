"""Publication-Quality 300-DPI Figures for Study 107A vNext (6 Arms)."""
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

    # ------------------------------------------------------------------
    # Fig 1: 107AvA v8.0 — GTEx v10 Multi-Tissue cis-eQTL & sQTL Heatmap
    # ------------------------------------------------------------------
    df_a = pd.read_csv(results_dir / "107AvA_v8_eqtl_sqtl_audit.csv")
    df_a_ok = df_a[df_a["status"] == "OK"].copy()
    df_a_ok["neg_log10_p"] = -np.log10(np.clip(df_a_ok["pvalue"].astype(float), 1e-300, 1.0))
    piv = df_a_ok.pivot_table(index="gene", columns="dataset_key", values="neg_log10_p", aggfunc="first").fillna(0.0)
    col_order = [c for c in ["brain_frontal_cortex_ge", "brain_hippocampus_ge", "brain_amygdala_ge", "brain_frontal_cortex_leafcutter", "ovary_ge"] if c in piv.columns]
    piv = piv[col_order]
    piv = piv.loc[piv.max(axis=1).sort_values(ascending=False).index]

    fig, ax = plt.subplots(figsize=(7.6, 5.8))
    im = ax.imshow(piv.to_numpy(), aspect="auto", cmap="viridis")
    ax.set_yticks(range(len(piv.index)))
    ax.set_yticklabels(piv.index, fontsize=8.5)
    ax.set_xticks(range(len(col_order)))
    short_labels = {
        "brain_frontal_cortex_ge": "BA9 PFC\n(ge, n=268)",
        "brain_hippocampus_ge": "Hippocampus\n(ge, n=254)",
        "brain_amygdala_ge": "Amygdala\n(ge, n=180)",
        "brain_frontal_cortex_leafcutter": "BA9 PFC\n(sQTL, n=268)",
        "ovary_ge": "Ovary\n(ge, n=191)",
    }
    ax.set_xticklabels([short_labels.get(c, c) for c in col_order], fontsize=8.5)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            val = piv.iloc[i, j]
            if val > 0.1:
                ax.text(j, i, f"{val:.1f}", ha="center", va="center", color="white" if val < piv.to_numpy().max() * 0.6 else "black", fontsize=7.5)
    cbar = fig.colorbar(im, ax=ax, shrink=0.82)
    cbar.set_label("-log10(lead cis-QTL p-value)")
    ax.set_title("107AvA v8.0: Live GTEx v10 (eQTL Catalogue R8) Multi-Tissue cis-eQTL & sQTL Landscape")
    fig.tight_layout()
    p1 = fig_dir / "fig1_107AvA_eqtl_landscape.png"
    fig.savefig(p1, dpi=300)
    plt.close(fig)
    out["fig1_107AvA"] = p1.name

    # ------------------------------------------------------------------
    # Fig 2: 107AvB v11.0 — GSE53987 Sex-Stratified Tonic Bypass Ratio
    # ------------------------------------------------------------------
    df_b = pd.read_csv(results_dir / "107AvB_v11_tonic_bypass_ratio.csv")
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 4.0), sharey=True)
    regions = ["BA46_PFC", "Hippocampus", "Assoc_Striatum"]
    disorders = ["MDD", "BD", "SCZ"]
    sex_colors = {"ALL": "#1f77b4", "F": "#d62728", "M": "#2ca02c"}
    x = np.arange(len(disorders))
    w = 0.25
    for ax, reg in zip(axes, regions):
        sub = df_b[df_b["region"] == reg]
        for idx_s, sx in enumerate(["ALL", "F", "M"]):
            s2 = sub[sub["sex_stratum"] == sx].set_index("disorder").reindex(disorders)
            vals = s2["tbr_exact_g"].to_numpy(dtype=float)
            errs = 1.96 * s2["tbr_exact_se"].to_numpy(dtype=float)
            ax.bar(x + (idx_s - 1) * w, vals, width=w, yerr=errs, capsize=2.5, label=sx, color=sex_colors[sx], alpha=0.88)
        ax.axhline(0, color="black", lw=0.8, ls="--")
        ax.set_xticks(x)
        ax.set_xticklabels(disorders)
        ax.set_title(reg.replace("_", " "))
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("Tonic Bypass Ratio Hedges' g (95% CI)")
    axes[2].legend(title="Stratum", frameon=False, loc="upper right")
    fig.suptitle("107AvB v11.0: Live GSE53987 (n=205) Sex-Stratified Tonic Bypass Ratio", fontweight="bold", y=1.02)
    fig.tight_layout()
    p2 = fig_dir / "fig2_107AvB_tbr_sex_stratified.png"
    fig.savefig(p2, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out["fig2_107AvB"] = p2.name

    # ------------------------------------------------------------------
    # Fig 3: 107AvC v7.0 — Luteal Replication & PCOS Meta-Analysis
    # ------------------------------------------------------------------
    df_lut = pd.read_csv(results_dir / "107AvC_v7_luteal_withdrawal.csv")
    df_pcos = pd.read_csv(results_dir / "107AvC_v7_pcos_meta.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.5))
    sub_c = df_lut[["gene", "gse4888_mse_vs_pe_g", "gse6364_mse_vs_pe_g"]].dropna()
    ax1.scatter(sub_c["gse4888_mse_vs_pe_g"], sub_c["gse6364_mse_vs_pe_g"], s=28, alpha=0.75, color="#2b5c8f")
    ax1.axhline(0, color="gray", lw=0.7, ls="--")
    ax1.axvline(0, color="gray", lw=0.7, ls="--")
    for _, row in sub_c.iterrows():
        if row["gene"] in {"IL1B", "PTGS2", "PER2", "CLOCK", "ABAT", "ALDH5A1", "HDAC4", "CYP17A1", "LHCGR"}:
            ax1.annotate(row["gene"], (row["gse4888_mse_vs_pe_g"], row["gse6364_mse_vs_pe_g"]), fontsize=7.5, xytext=(3, 3), textcoords="offset points")
    ax1.set_xlabel("GSE4888 Mid-Secretory vs Proliferative (Hedges' g)")
    ax1.set_ylabel("GSE6364 Normal MSE vs PE (Hedges' g)")
    ax1.set_title("Luteal Endometrial Replication (95-Gene Panel)")
    ax1.grid(alpha=0.25)

    top_pcos = df_pcos.dropna(subset=["meta_dl_g"]).sort_values("meta_dl_p").head(12).iloc[::-1]
    y_pos = np.arange(len(top_pcos))
    cols = ["#c0392b" if g > 0 else "#2980b9" for g in top_pcos["meta_dl_g"]]
    ax2.barh(y_pos, top_pcos["meta_dl_g"], xerr=1.96 * top_pcos["meta_dl_se"], color=cols, alpha=0.85, capsize=2.5)
    ax2.axvline(0, color="black", lw=0.8, ls="--")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([f"{r.gene} ({r.module.split('_')[0]})" for r in top_pcos.itertuples()], fontsize=8)
    ax2.set_xlabel("DerSimonian-Laird Pooled Hedges' g (95% CI)")
    ax2.set_title("PCOS Granulosa Meta-Analysis (GSE10946 + GSE34526)")
    ax2.grid(axis="x", alpha=0.25)
    fig.suptitle("107AvC v7.0: Luteal-Withdrawal Endometrium & PCOS Ovarian Meta-Analysis", fontweight="bold", y=1.02)
    fig.tight_layout()
    p3 = fig_dir / "fig3_107AvC_luteal_pcos.png"
    fig.savefig(p3, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out["fig3_107AvC"] = p3.name

    # ------------------------------------------------------------------
    # Fig 4: 107AvD v6.0 — STRING v12 ZSR-RWR Pareto Frontier
    # ------------------------------------------------------------------
    df_d = pd.read_csv(results_dir / "107AvD_v6_pareto_pruning.csv")
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    pareto = df_d[df_d["is_pareto_optimal"]]
    non_p = df_d[~df_d["is_pareto_optimal"]]
    ax.scatter(non_p["z_safety_max"], non_p["z_ther"], s=65, color="#7f8c8d", alpha=0.8, label="Dominated")
    ax.scatter(pareto["z_safety_max"], pareto["z_ther"], s=95, color="#e74c3c", edgecolors="black", zorder=5, label="Pareto-Optimal")
    p_sorted = pareto.sort_values("z_safety_max")
    ax.plot(p_sorted["z_safety_max"], p_sorted["z_ther"], color="#e74c3c", ls="--", lw=1.3)
    for r in df_d.itertuples():
        ax.annotate(r.candidate.replace("_", " "), (r.z_safety_max, r.z_ther), fontsize=7.5, xytext=(4, 4), textcoords="offset points")
    ax.axvline(0, color="gray", lw=0.7, ls=":")
    ax.axhline(0, color="gray", lw=0.7, ls=":")
    ax.set_xlabel("Max Safety Proximity Z-Score: max(Z_NTD, Z_PCOS) [Lower = Safer]")
    ax.set_ylabel("Therapeutic Module Proximity Z-Score (Z_ther) [Higher = Better]")
    ax.set_title("107AvD v6.0: Live STRING v12 Zero-Self-Return RWR Pareto Safety Frontier")
    ax.legend(frameon=False, loc="lower right")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    p4 = fig_dir / "fig4_107AvD_pareto_rwr.png"
    fig.savefig(p4, dpi=300)
    plt.close(fig)
    out["fig4_107AvD"] = p4.name

    # ------------------------------------------------------------------
    # Fig 5: 107AvE v5.0 — Roadmap ChromHMM Fetal Poising vs Adult Active
    # ------------------------------------------------------------------
    df_e = pd.read_csv(results_dir / "107AvE_v5_module_chromatin_rates.csv")
    df_e = df_e.sort_values("fetal_any_poised_repr_rate", ascending=True)
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    y = np.arange(len(df_e))
    h = 0.35
    ax.barh(y + h / 2, df_e["adult_dlpfc_active_rate"] * 100, height=h, color="#2980b9", label="Adult DLPFC Active (E073 TssA/Enh)")
    ax.barh(y - h / 2, df_e["fetal_any_poised_repr_rate"] * 100, height=h, color="#d35400", label="Fetal Brain Poised/Repr (E081/E082 Biv/ReprPC)")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.module} (n={r.n_genes})" for r in df_e.itertuples()], fontsize=8.5)
    ax.set_xlabel("Percentage of Module Genes at TSS ±2 kb (%)")
    ax.set_title("107AvE v5.0: Live Roadmap 15-State ChromHMM Adult Active vs Fetal Poised/Repressed")
    ax.legend(frameon=False, loc="lower right")
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    p5 = fig_dir / "fig5_107AvE_chromhmm_poising.png"
    fig.savefig(p5, dpi=300)
    plt.close(fig)
    out["fig5_107AvE"] = p5.name

    # ------------------------------------------------------------------
    # Fig 6: 107AvF v5.0 — FAERS Female 15-49 True-PS & ROR Comparison
    # ------------------------------------------------------------------
    df_f = pd.read_csv(results_dir / "107AvF_v5_faers_f1549_audit.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.5))

    ps_df = df_f[["drug", "true_element_ps_rate", "naive_ps_inflation_x"]].drop_duplicates().sort_values("true_element_ps_rate")
    ax1.barh(ps_df["drug"], ps_df["true_element_ps_rate"] * 100, color="#16a085", alpha=0.88)
    for i, r in enumerate(ps_df.itertuples()):
        ax1.text(r.true_element_ps_rate * 100 + 1.2, i, f"{r.true_element_ps_rate*100:.0f}% ({r.naive_ps_inflation_x:.2f}x naive)", va="center", fontsize=7.8)
    ax1.set_xlim(0, 105)
    ax1.set_xlabel("True Element-Level Primary-Suspect Rate (%)")
    ax1.set_title("FAERS Female 15–49 True-PS vs Naive Doc-Level Inflation")
    ax1.grid(axis="x", alpha=0.25)

    piv_ror = df_f.pivot_table(index="drug", columns="event", values="ror_any", aggfunc="first")
    piv_log = np.log2(np.clip(piv_ror.to_numpy(dtype=float), 1e-3, 1e3))
    im2 = ax2.imshow(piv_log, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3)
    ax2.set_yticks(range(len(piv_ror.index)))
    ax2.set_yticklabels(piv_ror.index, fontsize=8.5)
    ax2.set_xticks(range(len(piv_ror.columns)))
    ax2.set_xticklabels([c.replace("_", "\n") for c in piv_ror.columns], fontsize=7.8)
    for i in range(piv_ror.shape[0]):
        for j in range(piv_ror.shape[1]):
            ax2.text(j, i, f"{piv_ror.iloc[i, j]:.1f}", ha="center", va="center", fontsize=7.5, color="black")
    cbar2 = fig.colorbar(im2, ax=ax2, shrink=0.82)
    cbar2.set_label("log2(Haldane ROR)")
    ax2.set_title("Female 15–49 Reporting Odds Ratios (8 Drugs × 5 Endpoints)")
    fig.suptitle("107AvF v5.0: Live OpenFDA FAERS Female 15–49 (n=2,258,432) Safety Landscape", fontweight="bold", y=1.02)
    fig.tight_layout()
    p6 = fig_dir / "fig6_107AvF_faers_portfolio.png"
    fig.savefig(p6, dpi=300, bbox_inches="tight")
    plt.close(fig)
    out["fig6_107AvF"] = p6.name

    return out
