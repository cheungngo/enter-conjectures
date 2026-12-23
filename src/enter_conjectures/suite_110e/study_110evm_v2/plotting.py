"""Publication-grade 300-DPI figure generation for Study 110EvM v2.0.0."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Any, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def generate_all_figures(
    gse116_res: Dict[str, Any],
    gse67_res: Dict[str, Any],
    figures_dir: Path,
) -> List[str]:
    figures_dir.mkdir(parents=True, exist_ok=True)
    generated: List[str] = []

    # ------------------------------------------------------------------
    # Fig01: GSE116622 LeafCutter Sign-Flip Forensics & True Concordance
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))
    sf_df = pd.DataFrame(gse116_res["signflip_audit"])
    sf_plot = sf_df[sf_df["published_column"].isin(["ALShigh", "C9", "FTD"])].copy()
    colors_sf = ["#D62728" if inv else "#2CA02C" for inv in sf_plot["alphabetical_contrast_inverted"]]
    axes[0].barh(sf_plot["published_column"], sf_plot["spearman_raw_vs_published_nz"], color=colors_sf, edgecolor="#222")
    axes[0].axvline(0, color="#333", lw=1)
    axes[0].set_xlim(-1.12, 1.12)
    axes[0].set_xlabel("Spearman rho: Raw (Case - Control) vs Published Table")
    axes[0].set_title("A. LeafCutter Alphabetical Contrast Sign-Flip Proof")
    for i, row in enumerate(sf_plot.itertuples()):
        val = row.spearman_raw_vs_published_nz
        lbl = f"{val:+.3f} ({'INVERTED' if row.alphabetical_contrast_inverted else 'STANDARD'})"
        ha = "left" if val < 0 else "right"
        offset = 0.03 if val < 0 else -0.03
        axes[0].text(offset, i, lbl, va="center", ha=ha, fontsize=8.5, fontweight="bold")

    conc = gse116_res["concordance_table"]
    pairs_show = [
        ("ALShigh", "FTD"), ("C9", "FTD"), ("ALShigh", "C9"),
        ("ALShigh", "ALSlow"), ("C9", "SOD1"), ("FTD", "SOD1"),
    ]
    sub_c = conc[conc.apply(lambda r: (r["group_a"], r["group_b"]) in pairs_show, axis=1)].copy()
    sub_c["pair_label"] = sub_c["group_a"] + " vs " + sub_c["group_b"]
    y_pos = np.arange(len(sub_c))
    h = 0.36
    axes[1].barh(y_pos + h / 2, sub_c["raw_spearman_rho_all"], height=h, color="#1F77B4", label="110EvM v2.0 Raw (Case - CTL)")
    pub_vals = sub_c["published_naive_rho_all"].fillna(0.0)
    has_pub = sub_c["published_naive_rho_all"].notna()
    axes[1].barh(
        y_pos[has_pub] - h / 2,
        pub_vals[has_pub],
        height=h,
        color="#FF7F0E",
        alpha=0.85,
        label="110E-R2 Published Naive",
    )
    axes[1].axvline(0, color="#333", lw=1)
    axes[1].set_yticks(y_pos)
    axes[1].set_yticklabels(sub_c["pair_label"])
    axes[1].set_xlim(-0.85, 1.05)
    axes[1].set_xlabel("Spearman rho across matched splice junctions")
    axes[1].set_title("B. True ALS-FTD Splicing Convergence & SOD1 Decoupling")
    axes[1].legend(frameon=False, fontsize=8, loc="lower right")
    fig.suptitle("GSE116622 Forensic Audit: Resolving the 110E-R2 Sign-Flip Artifact", fontsize=12.5, fontweight="bold", y=1.02)
    f1 = figures_dir / "Fig01_GSE116622_SignFlip_Forensics_and_Concordance.png"
    fig.savefig(f1)
    plt.close(fig)
    generated.append(f"figures/{f1.name}")

    # ------------------------------------------------------------------
    # Fig02: GSE116622 77-Sample Splicing Dysregulation Index (SDI)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), gridspec_kw={"width_ratios": [1.35, 1.0]})
    sm_df = gse116_res["sample_manifest"]
    grp_order = ["FTD", "C9", "ALShigh", "ungrouped FTD", "ungrouped ALS", "ALSlow", "SOD1", "Control"]
    palette = {
        "FTD": "#8B0000", "C9": "#D62728", "ALShigh": "#E6550D",
        "ungrouped FTD": "#9467BD", "ungrouped ALS": "#FD8D3C",
        "ALSlow": "#1F77B4", "SOD1": "#17BECF", "Control": "#2CA02C",
    }
    rng = np.random.default_rng(42)
    for i, g in enumerate(grp_order):
        vals = sm_df.loc[sm_df["sample_group"] == g, "splicing_dysregulation_index"].to_numpy()
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        axes[0].scatter(np.full(len(vals), i) + jitter, vals, color=palette[g], alpha=0.82, s=36, edgecolor="#222", lw=0.4)
        axes[0].hlines(np.mean(vals), i - 0.30, i + 0.30, color="#111", lw=2.2)
    axes[0].axhline(0, color="#666", ls="--", lw=0.9)
    axes[0].set_xticks(range(len(grp_order)))
    axes[0].set_xticklabels([f"{g}\n(n={int((sm_df['sample_group']==g).sum())})" for g in grp_order], fontsize=8)
    axes[0].set_ylabel("Splicing Dysregulation Index (mean signed dPSI)")
    axes[0].set_title("A. 77-Sample Cerebellar Splicing Dysregulation Spectrum")

    sdi_tbl = gse116_res["sdi_group_table"].set_index("group").loc[grp_order[:-1]].reset_index()
    y_g = np.arange(len(sdi_tbl))
    bar_cols = ["#D62728" if (r.cr2_fdr is not None and r.cr2_fdr < 0.05) else "#7F7F7F" for r in sdi_tbl.itertuples()]
    axes[1].barh(y_g, sdi_tbl["hedges_g_vs_ctl"], color=bar_cols, edgecolor="#222")
    axes[1].axvline(0, color="#333", lw=1)
    axes[1].set_yticks(y_g)
    axes[1].set_yticklabels(sdi_tbl["group"])
    axes[1].invert_yaxis()
    axes[1].set_xlabel("Hedges' g vs Control (Red = CR2 FDR < 0.05)")
    axes[1].set_title("B. Donor-Clustered CR2 Effect Size vs Control")
    for i, r in enumerate(sdi_tbl.itertuples()):
        star = "***" if r.cr2_fdr < 0.001 else ("**" if r.cr2_fdr < 0.01 else ("*" if r.cr2_fdr < 0.05 else "ns"))
        axes[1].text(r.hedges_g_vs_ctl + 0.08, i, f"g={r.hedges_g_vs_ctl:.2f} ({star})", va="center", fontsize=8)
    axes[1].set_xlim(min(-0.6, sdi_tbl["hedges_g_vs_ctl"].min() - 0.3), sdi_tbl["hedges_g_vs_ctl"].max() + 1.5)
    f2 = figures_dir / "Fig02_GSE116622_77Sample_SDI_Spectrum.png"
    fig.savefig(f2)
    plt.close(fig)
    generated.append(f"figures/{f2.name}")

    # ------------------------------------------------------------------
    # Fig03: ALS20 & CGR12 Module Splicing Burden + Top Junctions
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.4), gridspec_kw={"width_ratios": [1.0, 1.15]})
    ms_df = gse116_res["module_splicing_table"].sort_values("mean_max_abs_raw_dpsi", ascending=False).head(18)
    y_m = np.arange(len(ms_df))
    m_cols = ["#1F77B4" if fam == "ALS20" else "#9467BD" for fam in ms_df["family"]]
    axes[0].barh(y_m, ms_df["mean_max_abs_raw_dpsi"], color=m_cols, edgecolor="#222")
    axes[0].set_yticks(y_m)
    axes[0].set_yticklabels([f"{r.module_id}: {r.module_name[:26]}" for r in ms_df.itertuples()], fontsize=7.8)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Mean max |raw dPSI| across significant junctions")
    axes[0].set_title("A. Top 18 Spliced ALS20 (Blue) & CGR12 (Purple) Modules")

    tj = gse116_res["top_junctions_table"].head(16).copy()
    mat_j = tj[["raw_dpsi_ALShigh", "raw_dpsi_C9", "raw_dpsi_FTD", "raw_dpsi_SOD1"]].to_numpy(dtype=float)
    im = axes[1].imshow(mat_j, cmap="RdBu_r", vmin=-0.35, vmax=0.35, aspect="auto")
    axes[1].set_xticks(range(4))
    axes[1].set_xticklabels(["ALShigh\n- CTL", "C9\n- CTL", "FTD\n- CTL", "SOD1\n- CTL"], fontsize=8.5)
    axes[1].set_yticks(range(len(tj)))
    axes[1].set_yticklabels([f"{r.gene} ({r.coord.split(':')[0]}:{r.coord.split(':')[1]})" for r in tj.itertuples()], fontsize=7.8)
    axes[1].set_title("B. Top 16 ALS/CGR/Target-35 Junctions (True Raw dPSI)")
    cbar = fig.colorbar(im, ax=axes[1], fraction=0.046, pad=0.04)
    cbar.set_label("Raw dPSI (Case - Control)")
    f3 = figures_dir / "Fig03_ALS20_CGR12_Module_Splicing_and_Top_Junctions.png"
    fig.savefig(f3)
    plt.close(fig)
    generated.append(f"figures/{f3.name}")

    # ------------------------------------------------------------------
    # Fig04: GSE67196 Frontal Cortex & Cerebellum 32-Module Heatmap
    # ------------------------------------------------------------------
    de_df = gse67_res["module_de_table"]
    piv_g = de_df.pivot(index="module_id", columns=["region", "contrast"], values="hedges_g")
    piv_q = de_df.pivot(index="module_id", columns=["region", "contrast"], values="cr2_fdr")
    col_order = [
        ("FCX", "ALS_vs_Healthy"), ("FCX", "c9ALS_vs_Healthy"), ("FCX", "sALS_vs_Healthy"), ("FCX", "c9ALS_vs_sALS"),
        ("CER", "ALS_vs_Healthy"), ("CER", "c9ALS_vs_Healthy"), ("CER", "sALS_vs_Healthy"), ("CER", "c9ALS_vs_sALS"),
    ]
    mod_order = sorted(piv_g.index.tolist())
    mat_g = piv_g.loc[mod_order, col_order].to_numpy(dtype=float)
    mat_q = piv_q.loc[mod_order, col_order].to_numpy(dtype=float)

    fig, ax = plt.subplots(figsize=(10.5, 9.2))
    im4 = ax.imshow(mat_g, cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
    ax.set_xticks(range(len(col_order)))
    ax.set_xticklabels([f"{r}\n{c.replace('_vs_', ' vs ').replace('Healthy', 'CTL')}" for r, c in col_order], fontsize=8)
    ax.set_yticks(range(len(mod_order)))
    ax.set_yticklabels(mod_order, fontsize=8)
    ax.axvline(3.5, color="#111", lw=2.0)
    for i in range(mat_g.shape[0]):
        for j in range(mat_g.shape[1]):
            if np.isfinite(mat_q[i, j]) and mat_q[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", color="#111", fontsize=11, fontweight="bold")
    cbar4 = fig.colorbar(im4, ax=ax, fraction=0.03, pad=0.02)
    cbar4.set_label("Hedges' g (* = CR2 FDR < 0.05)")
    ax.set_title("GSE67196 Frontal Cortex (n=27) & Cerebellum (n=26): ALS20 + CGR12 Module Atlas")
    f4 = figures_dir / "Fig04_GSE67196_FCX_CER_ALS20_CGR12_Heatmap.png"
    fig.savefig(f4)
    plt.close(fig)
    generated.append(f"figures/{f4.name}")

    # ------------------------------------------------------------------
    # Fig05: Paired Within-Donor FCX vs CER Polarity (n=26) & Interaction
    # ------------------------------------------------------------------
    pn = gse67_res["paired_fcx_cer_table"].sort_values("mean_diff_fcx_minus_cer")
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 6.2), gridspec_kw={"width_ratios": [1.2, 1.0]})
    y_p = np.arange(len(pn))
    p_cols = ["#D62728" if (q is not None and q < 0.05 and d > 0) else ("#1F77B4" if (q is not None and q < 0.05 and d < 0) else "#999999")
              for d, q in zip(pn["mean_diff_fcx_minus_cer"], pn["exact_signflip_fdr"])]
    axes[0].barh(y_p, pn["mean_diff_fcx_minus_cer"], color=p_cols, edgecolor="#222", lw=0.4)
    axes[0].axvline(0, color="#222", lw=1)
    axes[0].set_yticks(y_p)
    axes[0].set_yticklabels(pn["module_id"], fontsize=7.5)
    axes[0].set_xlabel("Paired Within-Donor Delta (FCX - CER z-score, n=26)")
    axes[0].set_title("A. Paired Within-Donor Regional Polarity (Exact Sign-Flip FDR<0.05)")

    axes[1].scatter(
        pn["mean_diff_fcx_minus_cer"],
        pn["als_vs_ctl_delta_hedges_g"],
        c=["#D62728" if (p is not None and p < 0.05) else "#4C72B0" for p in pn["als_vs_ctl_delta_p"]],
        s=48, edgecolor="#222", lw=0.5,
    )
    axes[1].axhline(0, color="#666", ls="--", lw=0.8)
    axes[1].axvline(0, color="#666", ls="--", lw=0.8)
    for r in pn.itertuples():
        if r.als_vs_ctl_delta_p is not None and r.als_vs_ctl_delta_p < 0.05:
            axes[1].annotate(r.module_id, (r.mean_diff_fcx_minus_cer, r.als_vs_ctl_delta_hedges_g), fontsize=8, fontweight="bold", xytext=(4, 3), textcoords="offset points")
    axes[1].set_xlabel("Baseline Paired Regional Polarity (FCX - CER)")
    axes[1].set_ylabel("Disease x Region Interaction Hedges' g (ALS vs CTL delta)")
    axes[1].set_title("B. ALS Disease x Region Shift (Red = nominal p < 0.05)")
    f5 = figures_dir / "Fig05_GSE67196_Paired_FCX_vs_CER_Polarity.png"
    fig.savefig(f5)
    plt.close(fig)
    generated.append(f"figures/{f5.name}")

    # ------------------------------------------------------------------
    # Fig06: Target-35 FCX/CER Atlas & 15-Gene LODO Sensitivity
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2))
    t35 = gse67_res["target35_table"]
    top_t35 = t35.sort_values("welch_p_als_vs_ctl").head(16).copy()
    top_t35["lbl"] = top_t35["region"] + " | " + top_t35["target_gene"]
    y_t = np.arange(len(top_t35))
    t_cols = ["#D62728" if g > 0 else "#1F77B4" for g in top_t35["hedges_g_als_vs_ctl"]]
    axes[0].barh(y_t, top_t35["hedges_g_als_vs_ctl"], color=t_cols, edgecolor="#222")
    axes[0].axvline(0, color="#222", lw=1)
    axes[0].set_yticks(y_t)
    axes[0].set_yticklabels(top_t35["lbl"], fontsize=8)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Hedges' g (ALS vs Healthy)")
    axes[0].set_title("A. Top 16 Suite 110E Priority-35 Target Shifts (FCX & CER)")
    for i, r in enumerate(top_t35.itertuples()):
        star = "*" if (r.fdr_als_vs_ctl is not None and r.fdr_als_vs_ctl < 0.05) else ""
        off = 0.05 if r.hedges_g_als_vs_ctl >= 0 else -0.05
        ha = "left" if r.hedges_g_als_vs_ctl >= 0 else "right"
        axes[0].text(r.hedges_g_als_vs_ctl + off, i, f"{r.hedges_g_als_vs_ctl:+.2f}{star}", va="center", ha=ha, fontsize=7.5)

    lodo = gse67_res["lodo_15_table"]
    for reg, col, mk in [("FCX", "#D62728", "o"), ("CER", "#1F77B4", "s")]:
        sub_l = lodo[lodo["region"] == reg]
        axes[1].scatter(sub_l["hedges_g_full"], sub_l["hedges_g_lodo"], color=col, marker=mk, s=45, alpha=0.85, edgecolor="#222", lw=0.4, label=f"{reg} (n=15)")
    lim = max(abs(lodo["hedges_g_full"]).max(), abs(lodo["hedges_g_lodo"]).max()) + 0.2
    axes[1].plot([-lim, lim], [-lim, lim], ls="--", color="#555", lw=1)
    axes[1].axhline(0, color="#888", lw=0.6)
    axes[1].axvline(0, color="#888", lw=0.6)
    axes[1].set_xlabel("Full Module Hedges' g (ALS vs Healthy)")
    axes[1].set_ylabel("LODO Ablated Hedges' g")
    axes[1].set_title(f"B. 15-Gene LODO Ablation ({int(lodo['sign_preserved'].sum())}/{len(lodo)} Sign-Preserved)")
    axes[1].legend(frameon=False, fontsize=8.5)
    f6 = figures_dir / "Fig06_Target35_Atlas_and_LODO_Sensitivity.png"
    fig.savefig(f6)
    plt.close(fig)
    generated.append(f"figures/{f6.name}")

    return generated
