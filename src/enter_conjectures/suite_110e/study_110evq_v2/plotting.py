"""Publication-grade 300-DPI visual suite (6 figures) for 110EvQ v2.0.0."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List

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
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def generate_all_figures(
    figures_dir: Path,
    dataset_manifest: pd.DataFrame,
    baseline: Dict[str, Any],
    gene_census: pd.DataFrame,
    polarity_df: pd.DataFrame,
    polarity_summary: Dict[str, Any],
    mr_sqtl: pd.DataFrame,
    gene_mr_sqtl: pd.DataFrame,
    coloc_df: pd.DataFrame,
    module_df: pd.DataFrame,
) -> List[Path]:
    figures_dir.mkdir(parents=True, exist_ok=True)
    saved: List[Path] = []

    # ── Fig 01: 110E-R2 vs 110EvQ v2.0.0 Expansion & 15-Dataset CS Yield ──
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.0, 1.35]})
    r2 = baseline["r2_9_datasets_35_targets"]
    metrics = ["CNS sQTL\nDatasets", "Genes\nQueried", "Genes w/\nCNS sQTL", "sQTL-beyond-\neQTL Genes"]
    r2_vals = [r2["n_datasets"], r2["n_targets_queried"], r2["n_targets_with_sqtl"], r2["n_targets_sqtl_beyond_ge"]]
    v2_vals = [15, len(gene_census), int(gene_census["has_cns_sqtl"].sum()), int(gene_census["sqtl_beyond_ge"].sum())]
    x = np.arange(len(metrics))
    w = 0.36
    b1 = axes[0].bar(x - w / 2, r2_vals, w, label="110E-R2 (Original)", color="#94A3B8", edgecolor="#334155")
    b2 = axes[0].bar(x + w / 2, v2_vals, w, label="110EvQ v2.0.0 (110E-R3)", color="#0F766E", edgecolor="#134E4A")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            axes[0].text(bar.get_x() + bar.get_width() / 2, h + 3, f"{int(h)}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(metrics)
    axes[0].set_ylabel("Count")
    axes[0].set_title("A. Scope Expansion: 110E-R2 vs 110EvQ v2.0.0")
    axes[0].legend(frameon=False, loc="upper right")

    sqtl_m = dataset_manifest[dataset_manifest["category"] == "CNS_sQTL"].sort_values("target228_unique_cs", ascending=True)
    qm_colors = {"leafcutter": "#0F766E", "exon": "#2563EB", "txrev": "#D97706"}
    colors = [qm_colors.get(q, "#64748B") for q in sqtl_m["quant_method"]]
    labels = [f"{r.dataset_id} ({r.study} {r.context}, {r.quant_method})" for r in sqtl_m.itertuples()]
    axes[1].barh(range(len(sqtl_m)), sqtl_m["target228_unique_cs"], color=colors, edgecolor="#1E293B", linewidth=0.5)
    axes[1].set_yticks(range(len(sqtl_m)))
    axes[1].set_yticklabels(labels, fontsize=8)
    axes[1].set_xlabel("Unique 95% SuSiE Credible Sets (228-Gene Panel)")
    axes[1].set_title("B. Fine-Mapped Yield Across 15 CNS sQTL Datasets")
    for i, v in enumerate(sqtl_m["target228_unique_cs"]):
        axes[1].text(v + 1.5, i, str(int(v)), va="center", fontsize=8)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c, label=k) for k, c in qm_colors.items()]
    axes[1].legend(handles=handles, title="Quant Method", frameon=False, loc="lower right", fontsize=8)

    fig.tight_layout()
    p1 = figures_dir / "fig01_r2_vs_v2_expansion_and_datasets.png"
    fig.savefig(p1, bbox_inches="tight")
    plt.close(fig)
    saved.append(p1)

    # ── Fig 02: sQTL vs eQTL Architecture & Top 25 Genes ──
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.6), gridspec_kw={"width_ratios": [0.95, 1.45]})
    both = int((gene_census["has_cns_sqtl"] & gene_census["has_cns_ge"]).sum())
    sqtl_only = int(gene_census["sqtl_beyond_ge"].sum())
    ge_only = int((~gene_census["has_cns_sqtl"] & gene_census["has_cns_ge"]).sum())
    neither = int((~gene_census["has_cns_sqtl"] & ~gene_census["has_cns_ge"]).sum())

    cats = ["Both CNS\nsQTL & eQTL", "sQTL-beyond-\neQTL Only", "CNS eQTL\nOnly", "Neither\n(No CS)"]
    vals = [both, sqtl_only, ge_only, neither]
    cols = ["#0F766E", "#D97706", "#3B82F6", "#CBD5E1"]
    bars = axes[0].bar(cats, vals, color=cols, edgecolor="#1E293B", linewidth=0.7)
    for b, v in zip(bars, vals):
        axes[0].text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v}\n({100*v/len(gene_census):.1f}%)", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    axes[0].set_ylabel("Number of Genes (228-Gene Panel)")
    axes[0].set_title("A. CNS sQTL vs Matched CNS eQTL Architecture")
    axes[0].set_ylim(0, max(vals) * 1.22)

    top25 = gene_census.head(25).iloc[::-1]
    y = np.arange(len(top25))
    c_top = [
        "#D97706" if r.sqtl_beyond_ge else ("#0F766E" if r.cns_specific_sqtl else "#2563EB")
        for r in top25.itertuples()
    ]
    axes[1].barh(y, top25["n_cns_sqtl_cs"], color=c_top, edgecolor="#1E293B", linewidth=0.5)
    lbls = [
        f"{r.gene}{'*' if r.in_priority_35 else ''}{' [DH]' if r.double_hit_somatic_x_sqtl else ''}"
        for r in top25.itertuples()
    ]
    axes[1].set_yticks(y)
    axes[1].set_yticklabels(lbls, fontsize=8.5)
    axes[1].set_xlabel("Total Fine-Mapped CNS sQTL Credible Sets (15 Datasets)")
    axes[1].set_title("B. Top 25 ALS/CGR Genes by CNS sQTL Burden (*P35, [DH]=110EvM)")
    for i, v in enumerate(top25["n_cns_sqtl_cs"]):
        axes[1].text(v + 0.8, i, str(int(v)), va="center", fontsize=8)
    leg = [
        plt.Rectangle((0, 0), 1, 1, color="#D97706", label="sQTL-beyond-eQTL"),
        plt.Rectangle((0, 0), 1, 1, color="#0F766E", label="CNS-specific sQTL (+eQTL)"),
        plt.Rectangle((0, 0), 1, 1, color="#2563EB", label="Blood-shared sQTL (+eQTL)"),
    ]
    axes[1].legend(handles=leg, frameon=False, loc="lower right", fontsize=8)

    fig.tight_layout()
    p2 = figures_dir / "fig02_sqtl_vs_eqtl_and_blood_specificity.png"
    fig.savefig(p2, bbox_inches="tight")
    plt.close(fig)
    saved.append(p2)

    # ── Fig 03: CNS vs Blood sQTL Polarity Audit ──
    fig, ax = plt.subplots(figsize=(7.2, 6.0))
    if len(polarity_df) > 0:
        conc = polarity_df[polarity_df["same_sign"]]
        flip = polarity_df[polarity_df["sign_flipped"]]
        ax.scatter(conc["blood_beta"], conc["beta"], s=28, alpha=0.72, color="#0F766E", edgecolors="#134E4A", linewidth=0.4, label=f"Same sign (n={len(conc)})")
        if len(flip) > 0:
            ax.scatter(flip["blood_beta"], flip["beta"], s=42, alpha=0.9, color="#DC2626", edgecolors="#7F1D1D", linewidth=0.6, marker="D", label=f"Sign-flipped (n={len(flip)})")
            for _, r in flip.drop_duplicates(subset=["gene"]).head(10).iterrows():
                ax.annotate(str(r["gene"]), (r["blood_beta"], r["beta"]), xytext=(5, 4), textcoords="offset points", fontsize=7.5, color="#991B1B", fontweight="bold")
        lim = max(abs(polarity_df["blood_beta"]).max(), abs(polarity_df["beta"]).max()) * 1.12
        ax.plot([-lim, lim], [-lim, lim], ls="--", color="#64748B", lw=1.0, alpha=0.7)
        ax.axhline(0, color="#94A3B8", lw=0.8)
        ax.axvline(0, color="#94A3B8", lw=0.8)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        r_val = polarity_summary.get("exact_pearson_r") or polarity_summary.get("gene_variant_pearson_r")
        c_rate = polarity_summary.get("exact_concordance_rate") or polarity_summary.get("gene_variant_concordance_rate")
        r_txt = f"r = {r_val:.3f}" if r_val is not None else "r = NA"
        c_txt = f"Concordance = {100*c_rate:.1f}%" if c_rate is not None else ""
        ax.set_title(f"Same-Variant CNS vs GTEx Blood LeafCutter sQTL Polarity Audit\n({r_txt}, {c_txt})")
        ax.legend(frameon=False, loc="upper left")
    else:
        ax.text(0.5, 0.5, "No overlapping CNS-Blood leafcutter variants", ha="center", va="center")
        ax.set_title("CNS vs Blood sQTL Polarity Audit")
    ax.set_xlabel("GTEx Whole Blood LeafCutter sQTL Beta (QTD000360)")
    ax.set_ylabel("CNS LeafCutter sQTL Beta (Same Variant, Same ALT Allele)")
    fig.tight_layout()
    p3 = figures_dir / "fig03_cns_vs_blood_sqtl_polarity.png"
    fig.savefig(p3, bbox_inches="tight")
    plt.close(fig)
    saved.append(p3)

    # ── Fig 04: Live enter_mr Volcano & Top-15 Forest Plot ──
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.6), gridspec_kw={"width_ratios": [1.05, 1.25]})
    if len(mr_sqtl) > 0:
        mlogp = -np.log10(np.clip(mr_sqtl["wald_p"].to_numpy(dtype=float), 1e-300, 1.0))
        beta = mr_sqtl["wald_beta"].to_numpy(dtype=float)
        sig = (mr_sqtl["wald_fdr"] < 0.05).to_numpy()
        nom = (~sig) & (mr_sqtl["wald_p"] < 0.01).to_numpy()
        bg = ~(sig | nom)

        axes[0].scatter(beta[bg], mlogp[bg], s=14, alpha=0.45, color="#94A3B8", label="FDR >= 0.05")
        axes[0].scatter(beta[nom], mlogp[nom], s=24, alpha=0.75, color="#F59E0B", label="Nominal p < 0.01")
        axes[0].scatter(beta[sig], mlogp[sig], s=40, alpha=0.92, color="#DC2626", edgecolors="#7F1D1D", lw=0.5, label=f"BH FDR < 0.05 (n={int(sig.sum())} CS)")
        axes[0].axvline(0, color="#64748B", lw=0.8, ls="--")
        axes[0].set_xlabel("enter_mr Wald Ratio Beta (ALS log-OR per sQTL SD)")
        axes[0].set_ylabel(r"$-\log_{10}(p_{\mathrm{Wald}})$")
        axes[0].set_title("A. Live enter_mr 1.0.0: CNS sQTL -> ALS (GCST90027164)")
        axes[0].legend(frameon=False, loc="upper left", fontsize=8)

        labeled = set()
        for _, r in mr_sqtl.head(25).iterrows():
            g = str(r["gene"])
            if g in labeled or len(labeled) >= 10:
                continue
            labeled.add(g)
            yp = -np.log10(max(float(r["wald_p"]), 1e-300))
            axes[0].annotate(g, (float(r["wald_beta"]), yp), xytext=(4, 3), textcoords="offset points", fontsize=8, fontweight="bold")

    if len(gene_mr_sqtl) > 0:
        top15 = gene_mr_sqtl.head(15).iloc[::-1]
        y = np.arange(len(top15))
        b = top15["best_wald_beta"].to_numpy(dtype=float)
        se = top15["best_wald_se"].to_numpy(dtype=float)
        cols = ["#DC2626" if q < 0.05 else "#2563EB" for q in top15["best_wald_fdr"]]
        axes[1].axvline(0, color="#64748B", lw=0.9, ls="--")
        for i in range(len(top15)):
            axes[1].errorbar(b[i], y[i], xerr=1.96 * se[i], fmt="o", color=cols[i], ecolor=cols[i], elinewidth=1.4, capsize=3, markersize=5.5)
        lbls = [f"{r.gene} ({r.best_context}, F={r.best_f_stat:.0f})" for r in top15.itertuples()]
        axes[1].set_yticks(y)
        axes[1].set_yticklabels(lbls, fontsize=8)
        axes[1].set_xlabel("Best CNS sQTL Wald Ratio Beta +/- 95% CI (ALS log-OR / SD)")
        axes[1].set_title("B. Top 15 Genes in CNS sQTL -> ALS MR (Red: FDR < 0.05)")

    fig.tight_layout()
    p4 = figures_dir / "fig04_enter_mr_als_volcano_and_forest.png"
    fig.savefig(p4, bbox_inches="tight")
    plt.close(fig)
    saved.append(p4)

    # ── Fig 05: Live enter_coloc CS-Scoped ABF Screen & Module Burden ──
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.8), gridspec_kw={"width_ratios": [1.0, 1.35]})
    if len(coloc_df) > 0:
        h4 = coloc_df["pp_h4"].to_numpy(dtype=float)
        h3 = coloc_df["pp_h3"].to_numpy(dtype=float)
        pass80 = h4 >= 0.80
        pass50 = (h4 >= 0.50) & (~pass80)
        low = h4 < 0.50
        axes[0].scatter(h3[low], h4[low], s=18, alpha=0.5, color="#94A3B8", label="PP.H4 < 0.50")
        axes[0].scatter(h3[pass50], h4[pass50], s=36, alpha=0.85, color="#F59E0B", edgecolors="#92400E", lw=0.5, label=f"0.50 <= PP.H4 < 0.80 (n={int(pass50.sum())})")
        axes[0].scatter(h3[pass80], h4[pass80], s=50, alpha=0.95, color="#0F766E", edgecolors="#134E4A", lw=0.6, label=f"PP.H4 >= 0.80 (n={int(pass80.sum())})")
        axes[0].axhline(0.80, color="#0F766E", ls="--", lw=0.9)
        axes[0].axhline(0.50, color="#D97706", ls=":", lw=0.9)
        seen_g = set()
        for _, r in coloc_df[coloc_df["pp_h4"] >= 0.50].iterrows():
            g = str(r["gene"])
            if g in seen_g:
                continue
            seen_g.add(g)
            axes[0].annotate(f"{g} ({r['pp_h4']:.2f})", (float(r["pp_h3"]), float(r["pp_h4"])), xytext=(5, -3), textcoords="offset points", fontsize=8, fontweight="bold")
        axes[0].set_xlim(-0.04, 1.04)
        axes[0].set_ylim(-0.04, 1.06)
        axes[0].legend(frameon=False, loc="center right", fontsize=8)
    axes[0].set_xlabel("PP.H3 (Distinct Causal Variants)")
    axes[0].set_ylabel("PP.H4 (Shared Causal Variant — CS-Scoped ABF)")
    axes[0].set_title("A. Live enter_coloc 3.1.0 CS-Scoped ABF Screen")

    mod_plot = module_df.sort_values("pct_cns_sqtl", ascending=True)
    y = np.arange(len(mod_plot))
    m_cols = ["#0F766E" if f == "ALS20" else "#7C3AED" for f in mod_plot["module_family"]]
    axes[1].barh(y, mod_plot["pct_cns_sqtl"], color=m_cols, alpha=0.85, edgecolor="#1E293B", lw=0.4)
    axes[1].set_yticks(y)
    axes[1].set_yticklabels([f"{r.module_id}: {r.module_name[:24]}" for r in mod_plot.itertuples()], fontsize=7.2)
    axes[1].set_xlabel("% of Module Genes Carrying Fine-Mapped CNS sQTLs")
    axes[1].set_title("B. ALS01-ALS20 (Teal) & CGR01-CGR12 (Purple) CNS sQTL Coverage")
    axes[1].set_xlim(0, 112)
    for i, r in enumerate(mod_plot.itertuples()):
        axes[1].text(r.pct_cns_sqtl + 1.2, i, f"{r.n_with_cns_sqtl}/{r.n_genes}", va="center", fontsize=7)

    fig.tight_layout()
    p5 = figures_dir / "fig05_enter_coloc_cs_screen_and_modules.png"
    fig.savefig(p5, bbox_inches="tight")
    plt.close(fig)
    saved.append(p5)

    # ── Fig 06: 110EvM (GSE116622) x 110EvQ Double-Hit Triangulation ──
    fig, ax = plt.subplots(figsize=(8.4, 5.8))
    dh = gene_census[gene_census["double_hit_somatic_x_sqtl"]].copy()
    if len(dh) > 0:
        mr_p_map = gene_mr_sqtl.set_index("gene")["best_wald_p"].to_dict() if len(gene_mr_sqtl) else {}
        dh["mlogp_mr"] = [
            -np.log10(max(float(mr_p_map[g]), 1e-30)) if g in mr_p_map else 0.0
            for g in dh["gene"]
        ]
        sizes = 30.0 + 18.0 * dh["mlogp_mr"].to_numpy(dtype=float)
        cols = ["#D97706" if b else "#0F766E" for b in dh["sqtl_beyond_ge"]]
        ax.scatter(
            dh["n_cns_sqtl_cs"],
            dh["max_abs_dpsi_gse116622"],
            s=sizes,
            c=cols,
            alpha=0.82,
            edgecolors="#1E293B",
            lw=0.6,
        )
        # Label priority or top Double-Hit genes
        dh["rank_score"] = dh["n_cns_sqtl_cs"] * dh["max_abs_dpsi_gse116622"] + 5.0 * dh["mlogp_mr"]
        for _, r in dh.sort_values("rank_score", ascending=False).head(16).iterrows():
            ax.annotate(
                str(r["gene"]),
                (float(r["n_cns_sqtl_cs"]), float(r["max_abs_dpsi_gse116622"])),
                xytext=(5, 3),
                textcoords="offset points",
                fontsize=8,
                fontweight="bold",
            )
        leg = [
            plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#D97706", markeredgecolor="#1E293B", markersize=8, label="Double-Hit + sQTL-beyond-eQTL"),
            plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#0F766E", markeredgecolor="#1E293B", markersize=8, label="Double-Hit (sQTL + eQTL)"),
        ]
        ax.legend(handles=leg, frameon=False, loc="upper right", fontsize=8.5)
    ax.set_xlabel("Germline CNS sQTL Credible Sets (110EvQ v2.0.0, 15 CNS Datasets)")
    ax.set_ylabel(r"Post-Mortem ALS-FTD Splicing $\max|\Delta\Psi|$ (110EvM, GSE116622)")
    ax.set_title(f"Double-Hit Splicing Triangulation: 110EvM (Somatic) x 110EvQ (Germline)\n(n={len(dh)} Double-Hit Genes; Bubble Size ~ -log10 MR p)")
    fig.tight_layout()
    p6 = figures_dir / "fig06_double_hit_110evm_x_110evq_triangulation.png"
    fig.savefig(p6, bbox_inches="tight")
    plt.close(fig)
    saved.append(p6)

    return saved
