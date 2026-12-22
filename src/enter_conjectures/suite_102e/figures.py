"""Publication-quality 300-DPI figures for Study 102E vNext (102EvA v3.0 + 102EvB v9.0)."""

from __future__ import annotations

from pathlib import Path
from typing import List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _style() -> None:
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 300,
            "savefig.dpi": 300,
        }
    )


def make_fig1_arm_a(out_dir: Path, fig_dir: Path) -> Path:
    """Figure 1: 102EvA v3.0 — 4-Region SEA-AD Dual-Concordance & 6-Region Postmortem Psych Replication."""
    _style()
    dual = pd.read_csv(out_dir / "102EvA_v3_seaad_4region_audit.csv")
    psych = pd.read_csv(out_dir / "102EvA_v3_psych_6region_meta.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.6))

    # Panel A: Top 15 SEA-AD 4-region MixedLM hits colored by Tier
    ax = axes[0]
    q_col = "q_lmm_frac"
    z_col = "z_lmm_frac"
    top = dual.sort_values(q_col).head(15).iloc[::-1]
    labels = [f"{r['subclass']} | {r['gene_set']}" for _, r in top.iterrows()]
    vals = top[z_col].to_numpy(dtype=float)
    tiers = top["concordance_tier"].astype(str).tolist()
    colors = [
        "#B91C1C" if ("Tier1" in t or "Tier2" in t) else ("#2563EB" if v < 0 else "#059669")
        for t, v in zip(tiers, vals)
    ]
    ax.barh(range(len(labels)), vals, color=colors, edgecolor="#1F2937", linewidth=0.5)
    ax.axvline(0, color="#111827", linewidth=0.8)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_xlabel("Fraction-Adjusted 4-Region MixedLM z-score (CPS)")
    ax.set_title("A. SEA-AD 4-Region (MTG/AnG/FI/HIP) Top LMM Hits\n(Red = Dual-Concordant Tier 1/2)")

    # Panel B: Live 6-Region Postmortem Psychiatric Replication Heatmap
    ax = axes[1]
    gs_col = "gene_set"
    dx_col = "disorder"
    mz_col = "z_meta" 

    if not psych.empty:
        piv = psych.pivot_table(index=gs_col, columns=dx_col, values=mz_col, aggfunc="mean")
        cols = [c for c in ["SCZ", "BD", "MDD"] if c in piv.columns] or list(piv.columns)
        piv = piv[cols].dropna(how="all")
        piv = piv.loc[piv.abs().max(axis=1).sort_values(ascending=False).index]
        im = ax.imshow(piv.to_numpy(dtype=float), cmap="RdBu_r", vmin=-3.5, vmax=3.5, aspect="auto")
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels(cols, fontweight="bold")
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels(piv.index, fontsize=7.5)
        for i in range(len(piv.index)):
            for j in range(len(cols)):
                v = piv.iloc[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7, color="#111827")
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="DerSimonian-Laird Meta-z")
        ax.set_title("B. Live 6-Region Postmortem Replication\n(GSE53987 + GSE80655; 18 CGR Gene Sets)")
    else:
        ax.text(0.5, 0.5, "No psychiatric replication data", ha="center", va="center")

    fig.suptitle(
        "Study 102EvA v3.0 — Multi-Region SEA-AD & Transdiagnostic Brain Replication (ENTER-SIS 4.4)",
        fontsize=11.5,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_path = fig_dir / "fig1_102EvA_multiregion_lmm_and_psych.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path


def make_fig2_visium(out_dir: Path, fig_dir: Path) -> Path:
    """Figure 2: 102EvB v9.0 Track 1 — Live 14-Section Visium Moran's I vs ENTER M1 Huber-Voronoi."""
    _style()
    vsum = pd.read_csv(out_dir / "102EvB_v9_visium_summary.csv")
    vdon = pd.read_csv(out_dir / "102EvB_v9_visium_donor_level.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4))

    ax = axes[0]
    dfp = vsum.iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(dfp))
    short_lbl = [p.replace("__vs__", " vs\n").replace("DeconvResid", "Resid") for p in dfp["pair"]]

    ax.errorbar(
        dfp["ols_moran_delta_ad_vs_ctrl"],
        y_pos + 0.14,
        xerr=1.96 * dfp["ols_moran_se"],
        fmt="o",
        color="#1D4ED8",
        ecolor="#93C5FD",
        elinewidth=1.6,
        capsize=2.5,
        label="Bivariate Moran's I (OLS Δ ± 95% CI)",
    )
    ax.errorbar(
        dfp["ols_hv_delta_ad_vs_ctrl"],
        y_pos - 0.14,
        xerr=1.96 * dfp["ols_hv_se"],
        fmt="s",
        color="#B91C1C",
        ecolor="#FCA5A5",
        elinewidth=1.6,
        capsize=2.5,
        label="ENTER M1 Huber-Voronoi (OLS Δ ± 95% CI)",
    )
    ax.axvline(0, color="#111827", linestyle="--", linewidth=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(short_lbl, fontsize=7.5)
    ax.set_xlabel("Cohort-Adjusted Donor-Level Δ (AD vs Control, n = 9 donors)")
    ax.set_title("A. Live 14-Section Visium Spatial Coupling\n(GSE220442 + GSE226663, 6-Lineage NNLS)")
    ax.legend(loc="lower left", fontsize=7.5, frameon=False)

    ax = axes[1]
    focus_pairs = ["GENE_SLC7A11__vs__GENE_SLC1A2", "GENE_SLC7A11_DeconvResid__vs__GENE_SLC1A2_DeconvResid"]
    cat_order = ["control", "AD", "PD"]
    cat_colors = {"control": "#2563EB", "AD": "#DC2626", "PD": "#D97706"}
    x_offsets = {-0.18: focus_pairs[0], 0.18: focus_pairs[1]}

    for i, cat in enumerate(cat_order):
        for dx, pname in x_offsets.items():
            sub = vdon[(vdon["pair"] == pname) & (vdon["category"] == cat)]
            if sub.empty:
                continue
            vals = sub["moran_i"].to_numpy(dtype=float)
            marker = "o" if dx < 0 else "^"
            lbl = f"{cat} ({'Raw' if dx < 0 else 'DeconvResid'})"
            ax.scatter(
                np.full(len(vals), i + dx) + np.linspace(-0.04, 0.04, len(vals)),
                vals,
                color=cat_colors[cat],
                marker=marker,
                s=55,
                alpha=0.9,
                edgecolor="#111827",
                linewidth=0.5,
                label=lbl if i == 0 else None,
            )
            ax.hlines(float(np.mean(vals)), i + dx - 0.1, i + dx + 0.1, color=cat_colors[cat], linewidth=2.0)

    ax.axhline(0, color="#6B7280", linestyle=":", linewidth=0.8)
    ax.set_xticks(range(len(cat_order)))
    ax.set_xticklabels(["Control\n(n=5 donors)", "AD\n(n=4 donors)", "PD (v8/v9 Fix)\n(n=1 donor)"])
    ax.set_ylabel("Donor-Level Bivariate Moran's I (SLC7A11 vs SLC1A2)")
    ax.set_title("B. SLC7A11–SLC1A2 Coupling & Deconvolution Attenuation\n(Circles = Raw; Triangles = 6-Lineage NNLS Residual)")
    ax.legend(loc="upper right", fontsize=7.5, frameon=False)

    fig.suptitle(
        "Study 102EvB v9.0 Track 1 — Human Cortex Visium & ENTER M1 Huber-Voronoi Audit",
        fontsize=11.5,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_path = fig_dir / "fig2_102EvB_visium_ad_pd_huber_voronoi.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path


def make_fig3_merfish_libd(out_dir: Path, fig_dir: Path) -> Path:
    """Figure 3: 102EvB v9.0 Tracks 2 & 3 — 27-Donor MERFISH Multi-Radius Decay & LIBD SCZ Laminar Bridge."""
    _style()
    multi = pd.read_csv(out_dir / "102EvB_v9_merfish_multiradius_audit.csv").sort_values("radius_um")
    libd = pd.read_csv(out_dir / "102EvB_v9_libd_scz_module_enrichment.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))

    ax = axes[0]
    radii = multi["radius_um"].to_numpy(dtype=float)
    beta = multi["beta_cps_ols"].to_numpy(dtype=float)
    ci_lo = multi["boot2000_ci_lo"].to_numpy(dtype=float)
    ci_hi = multi["boot2000_ci_hi"].to_numpy(dtype=float)
    huber_b = multi["beta_cps_huber"].to_numpy(dtype=float)

    ax.fill_between(radii, ci_lo, ci_hi, color="#BFDBFE", alpha=0.55, label="2,000-Resample Donor Bootstrap 95% CI")
    ax.plot(radii, beta, "-o", color="#1D4ED8", linewidth=2.0, markersize=6, label="Donor-Level OLS β (CPS)")
    ax.plot(radii, huber_b, "--s", color="#B91C1C", linewidth=1.6, markersize=5, label="Huber IRLS β (CPS)")
    ax.axhline(0, color="#111827", linestyle=":", linewidth=0.9)
    for r, b, p in zip(radii, beta, multi["p_cps_ols"].to_numpy(dtype=float)):
        ax.annotate(f"p={p:.3f}", (r, b), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=7.5)
    ax.set_xticks(radii)
    ax.set_xlabel("Spatial Neighborhood Radius (μm)")
    ax.set_ylabel("CPS Slope β on Toroidal Proximity Excess")
    ax.set_title("A. SEA-AD MTG MERFISH Multi-Radius Decay\n(Micro-PVM_3-SEAAD → Astro_1, Pyramidal L2/3+L5, n=26 donors)")
    ax.legend(loc="lower left", fontsize=7.5, frameon=False)

    ax = axes[1]
    sp09 = libd[libd["resolution"] == "Sp09"].sort_values("fisher_p").head(14).iloc[::-1]
    if not sp09.empty:
        lbls = [f"{r['domain']} | {r['module']}" for _, r in sp09.iterrows()]
        neglogp = -np.log10(np.maximum(sp09["fisher_p"].to_numpy(dtype=float), 1e-12))
        fdr_sig = sp09["fisher_fdr"].to_numpy(dtype=float) < 0.05
        cols = ["#B91C1C" if s else "#64748B" for s in fdr_sig]
        ax.barh(range(len(lbls)), neglogp, color=cols, edgecolor="#1F2937", linewidth=0.5)
        ax.axvline(-np.log10(0.05), color="#111827", linestyle="--", linewidth=0.8, label="Nominal p = 0.05")
        ax.set_yticks(range(len(lbls)))
        ax.set_yticklabels(lbls, fontsize=7.5)
        ax.set_xlabel(r"$-\log_{10}(\mathrm{Fisher}\ p)$")
        ax.set_title("B. Live LIBD spatialDLPFC_SCZ (Sp09) CGR Enrichment\n(Red = BH-FDR < 0.05; Kwon et al. 2026)")
        ax.legend(loc="lower right", fontsize=7.5, frameon=False)
    else:
        ax.text(0.5, 0.5, "No Sp09 enrichment rows", ha="center", va="center")

    fig.suptitle(
        "Study 102EvB v9.0 Tracks 2 & 3 — MERFISH Cellular Proximity & LIBD SCZ Laminar Bridge",
        fontsize=11.5,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_path = fig_dir / "fig3_102EvB_merfish_multiradius_and_libd_scz.png"
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path


def generate_all_figures(out_dir: Path, fig_dir: Path) -> List[str]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    paths = [
        make_fig1_arm_a(out_dir, fig_dir),
        make_fig2_visium(out_dir, fig_dir),
        make_fig3_merfish_libd(out_dir, fig_dir),
    ]
    return [str(p.name) for p in paths]
