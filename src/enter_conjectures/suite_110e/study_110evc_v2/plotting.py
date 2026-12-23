"""Publication-grade 300-DPI figure generation for Study 110EvC v2.0."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from enter_conjectures.suite_110e.study_110evc_v2.io_stream import StreamedLumbarAtlas


def _style_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=8.5)


def generate_all_figures(
    atlas: StreamedLumbarAtlas,
    results: Dict[str, Any],
    figures_dir: Path,
) -> List[Path]:
    """Render 6 publication-grade 300-DPI PNG figures for 110EvC v2.0."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    generated: List[Path] = []
    manifest = atlas.donor_manifest.copy()

    # ------------------------------------------------------------------
    # Fig 01: 20-Donor Cell-Type Composition & Motor Neuron Dominance Audit
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.6), gridspec_kw={"width_ratios": [1.5, 1.0]})
    ct_cnt = atlas.obs_df.groupby(["donor", "cell_type"]).size().unstack(fill_value=0)
    order = manifest.sort_values(["level2", "donor"])["donor"].tolist()
    ct_props = ct_cnt.loc[order].div(ct_cnt.loc[order].sum(axis=1), axis=0)
    ct_cols = sorted(ct_props.columns, key=lambda c: -ct_cnt[c].sum())
    colors = plt.cm.tab10(np.linspace(0, 0.9, len(ct_cols)))

    bottom = np.zeros(len(order))
    x = np.arange(len(order))
    for col, c in zip(ct_cols, colors):
        vals = ct_props[col].to_numpy()
        ax1.bar(x, vals, bottom=bottom, label=col, color=c, width=0.82)
        bottom += vals

    xlabels = [
        f"{d}\n({manifest.set_index('donor').loc[d, 'level2'][0]})"
        for d in order
    ]
    ax1.set_xticks(x)
    ax1.set_xticklabels(xlabels, rotation=60, ha="right", fontsize=7.5)
    ax1.set_ylabel("Fraction of Lumbar Spinal Cord Nuclei", fontsize=9.5)
    ax1.set_title("A. 20-Donor Lumbar Cell-Type Composition (B=Bulbar, C=Control, L=Limb)", fontsize=10, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.2, ncol=2, frameon=True)
    _style_ax(ax1)

    # Panel B: Motor Neuron donor dominance bar chart
    mn_df = manifest.sort_values("motor_neuron_nuclei", ascending=True)
    bar_colors = [
        "#c0392b" if d == results["cell_type_dominance"]["Motor Neurons"]["top_donor"]
        else ("#2980b9" if l1 == "ALS" else "#7f8c8d")
        for d, l1 in zip(mn_df["donor"], mn_df["level1"])
    ]
    ax2.barh(mn_df["donor"], mn_df["motor_neuron_nuclei"], color=bar_colors)
    ax2.set_xlabel("Motor Neuron Nuclei Count (Total = 438)", fontsize=9.5)
    ax2.set_title("B. Motor Neuron Single-Donor Dominance (NY7149 = 75.3%)", fontsize=10, fontweight="bold")
    ax2.axvline(10, color="#2c3e50", linestyle="--", linewidth=1.0, label="Min pseudobulk threshold (n=10)")
    ax2.legend(fontsize=8, loc="lower right")
    _style_ax(ax2)

    fig.tight_layout()
    p1 = figures_dir / "Fig01_Donor_Composition_and_MN_Dominance.png"
    fig.savefig(p1, dpi=300, bbox_inches="tight")
    plt.close(fig)
    generated.append(p1)

    # ------------------------------------------------------------------
    # Fig 02: CLR Subtype Compositional Shifts (ALS vs Control & Limb vs Bulbar)
    # ------------------------------------------------------------------
    comp_df = pd.DataFrame(results["compositional_shifts"])
    sub_df = comp_df[comp_df["granularity"] == "Cell_Subtype"].dropna(subset=["clr_hedges_g_als_vs_ctl"]).copy()
    sub_df = sub_df.sort_values("clr_hedges_g_als_vs_ctl")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.2))
    y = np.arange(len(sub_df))
    c_als = ["#d35400" if v > 0 else "#2471a3" for v in sub_df["clr_hedges_g_als_vs_ctl"]]
    ax1.barh(y, sub_df["clr_hedges_g_als_vs_ctl"], color=c_als, alpha=0.88)
    ax1.axvline(0, color="black", linewidth=0.8)
    ax1.set_yticks(y)
    ax1.set_yticklabels(sub_df["label"], fontsize=8)
    ax1.set_xlabel("CLR Hedges' g (ALS vs Control)", fontsize=9.5)
    ax1.set_title("A. 21 Lumbar Cell Subtypes: ALS vs Control (CLR)", fontsize=10, fontweight="bold")
    for idx_i, (_, row) in enumerate(sub_df.iterrows()):
        p_u = row.get("cr2_p_unadj")
        p_a = row.get("cr2_p_age_sex_pmi_adj")
        tag = ""
        if p_a is not None and p_a < 0.05:
            tag = " *adj"
        elif p_u is not None and p_u < 0.05:
            tag = " *"
        if tag:
            val = row["clr_hedges_g_als_vs_ctl"]
            ax1.text(val + (0.04 if val >= 0 else -0.04), idx_i, tag, va="center",
                     ha="left" if val >= 0 else "right", fontsize=7.5, fontweight="bold")
    _style_ax(ax1)

    sub_lb = sub_df.dropna(subset=["clr_hedges_g_limb_vs_bulbar"]).sort_values("clr_hedges_g_limb_vs_bulbar")
    y2 = np.arange(len(sub_lb))
    c_lb = ["#8e44ad" if v > 0 else "#16a085" for v in sub_lb["clr_hedges_g_limb_vs_bulbar"]]
    ax2.barh(y2, sub_lb["clr_hedges_g_limb_vs_bulbar"], color=c_lb, alpha=0.88)
    ax2.axvline(0, color="black", linewidth=0.8)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(sub_lb["label"], fontsize=8)
    ax2.set_xlabel("CLR Hedges' g (Limb ALS vs Bulbar ALS)", fontsize=9.5)
    ax2.set_title("B. Site-of-Onset Stratification: Limb (n=6) vs Bulbar (n=5)", fontsize=10, fontweight="bold")
    _style_ax(ax2)

    fig.tight_layout()
    p2 = figures_dir / "Fig02_CLR_Subtype_Shifts_Limb_vs_Bulbar.png"
    fig.savefig(p2, dpi=300, bbox_inches="tight")
    plt.close(fig)
    generated.append(p2)

    # ------------------------------------------------------------------
    # Fig 03: Kitagawa 2-Way Composition vs Intrinsic State Decomposition
    # ------------------------------------------------------------------
    kit_df = pd.DataFrame(results["kitagawa_decomposition"]).copy()
    kit_df["abs_total"] = kit_df["total_shift"].abs()
    kit_df = kit_df.sort_values("composition_share", ascending=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 7.5), gridspec_kw={"width_ratios": [1.3, 1.0]})
    yk = np.arange(len(kit_df))
    labels_k = [f"{r['module_id']}: {r['name'][:22]}" for _, r in kit_df.iterrows()]
    ax1.barh(yk - 0.18, kit_df["intrinsic_state_effect"], height=0.35, color="#1f77b4", label="Intrinsic Within-Cell State")
    ax1.barh(yk + 0.18, kit_df["composition_effect"], height=0.35, color="#e67e22", label="Cell-Type Composition Shift")
    ax1.axvline(0, color="black", linewidth=0.8)
    ax1.set_yticks(yk)
    ax1.set_yticklabels(labels_k, fontsize=7.5)
    ax1.set_xlabel("Kitagawa Effect Component (log1p CPM shift, ALS - Control)", fontsize=9)
    ax1.set_title("A. Kitagawa 2-Way Decomposition (ALS20 + CGR12)", fontsize=10, fontweight="bold")
    ax1.legend(fontsize=8, loc="lower right")
    _style_ax(ax1)

    c_share = ["#c0392b" if c else "#27ae60" for c in kit_df["composition_confounded"]]
    ax2.barh(yk, kit_df["composition_share"], color=c_share, alpha=0.85)
    ax2.axvline(0.50, color="black", linestyle="--", linewidth=1.1, label="Confound threshold (50%)")
    ax2.set_yticks(yk)
    ax2.set_yticklabels([""] * len(yk))
    ax2.set_xlim(0, 1.05)
    ax2.set_xlabel("Composition Share of Total Shift", fontsize=9)
    ax2.set_title("B. Composition Confounding Share (Red >= 50%)", fontsize=10, fontweight="bold")
    ax2.legend(fontsize=8, loc="lower right")
    _style_ax(ax2)

    fig.tight_layout()
    p3 = figures_dir / "Fig03_Kitagawa_Composition_vs_Intrinsic_State.png"
    fig.savefig(p3, dpi=300, bbox_inches="tight")
    plt.close(fig)
    generated.append(p3)

    # ------------------------------------------------------------------
    # Fig 04: ALS20 + CGR12 Donor-Level Pseudobulk Heatmap across Cell Types
    # ------------------------------------------------------------------
    pb_df = pd.DataFrame(results["pseudobulk_modules"])
    piv_g = pb_df.pivot(index="module_id", columns="cell_type", values="hedges_g_als_vs_ctl")
    piv_p = pb_df.pivot(index="module_id", columns="cell_type", values="cr2_p_unadj")
    mod_order = sorted(piv_g.index.tolist(), key=lambda m: (0 if m.startswith("ALS") else 1, int(m[3:])))
    piv_g = piv_g.loc[mod_order]
    piv_p = piv_p.loc[mod_order]

    fig, ax = plt.subplots(figsize=(10.5, 9.5))
    mat = piv_g.to_numpy(dtype=np.float64)
    vmax = max(1.5, float(np.nanmax(np.abs(mat)))) if np.any(np.isfinite(mat)) else 1.5
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(np.arange(len(piv_g.columns)))
    ax.set_xticklabels(piv_g.columns, rotation=35, ha="right", fontsize=8.5)
    ax.set_yticks(np.arange(len(piv_g.index)))
    ax.set_yticklabels(piv_g.index, fontsize=8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            pv = piv_p.iloc[i, j]
            if pd.notna(pv) and pv < 0.05:
                mark = "**" if pv < 0.01 else "*"
                ax.text(j, i, mark, ha="center", va="center", color="black", fontsize=8.5, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, shrink=0.75)
    cbar.set_label("Donor-Level Pseudobulk Hedges' g (ALS vs Control)", fontsize=9)
    ax.set_title("ALS20 & CGR12 Donor-Level Pseudobulk Shifts (* CR2 p<0.05, ** p<0.01)", fontsize=10.5, fontweight="bold")
    fig.tight_layout()
    p4 = figures_dir / "Fig04_ALS20_and_CGR12_Pseudobulk_Heatmap.png"
    fig.savefig(p4, dpi=300, bbox_inches="tight")
    plt.close(fig)
    generated.append(p4)

    # ------------------------------------------------------------------
    # Fig 05: Paired Within-Donor Glial Niche Contrasts & Ambient Soup Audit
    # ------------------------------------------------------------------
    niche_df = pd.DataFrame(results["paired_niche_contrasts"]).sort_values("mean_diff_a_minus_b")
    soup_df = pd.DataFrame(results["ambient_soup_audit"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.8), gridspec_kw={"width_ratios": [1.45, 1.0]})
    yn = np.arange(len(niche_df))
    n_labels = [
        f"{r['subtype_a'][:10]} vs {r['subtype_b'][:10]} | {r['module_id']}"
        for _, r in niche_df.iterrows()
    ]
    means = niche_df["mean_diff_a_minus_b"].to_numpy()
    lows = means - niche_df["boot_ci_low"].to_numpy()
    highs = niche_df["boot_ci_high"].to_numpy() - means
    c_n = ["#c0392b" if (q is not None and q < 0.05) else "#7f8c8d" for q in niche_df["exact_signflip_fdr"]]
    ax1.errorbar(means, yn, xerr=[np.maximum(lows, 0), np.maximum(highs, 0)], fmt="o", color="#2c3e50", ecolor="#95a5a6", capsize=3)
    ax1.scatter(means, yn, c=c_n, s=42, zorder=4)
    ax1.axvline(0, color="black", linestyle="--", linewidth=0.9)
    ax1.set_yticks(yn)
    ax1.set_yticklabels(n_labels, fontsize=7.6)
    ax1.set_xlabel("Paired Within-Donor Z-Score Difference (95% Bootstrap CI)", fontsize=9)
    ax1.set_title("A. Paired Within-Donor Glial Niche Contrasts (Red: Sign-Flip FDR<0.05)", fontsize=9.8, fontweight="bold")
    _style_ax(ax1)

    ys = np.arange(len(soup_df))
    c_s = ["#e74c3c" if f else "#2ecc71" for f in soup_df["asymmetric_soup_flag"]]
    ax2.barh(ys, soup_df["soup_hedges_g_als_vs_ctl"], color=c_s, alpha=0.85)
    ax2.axvline(0, color="black", linewidth=0.8)
    ax2.set_yticks(ys)
    ax2.set_yticklabels(soup_df["cell_type"], fontsize=8.5)
    ax2.set_xlabel("Ambient Neuronal RNA Soup Hedges' g (ALS vs Control)", fontsize=9)
    ax2.set_title("B. Non-Neuronal Ambient Soup Audit (Green: Symmetric)", fontsize=9.8, fontweight="bold")
    _style_ax(ax2)

    fig.tight_layout()
    p5 = figures_dir / "Fig05_Paired_Glial_Niche_and_Ambient_Soup.png"
    fig.savefig(p5, dpi=300, bbox_inches="tight")
    plt.close(fig)
    generated.append(p5)

    # ------------------------------------------------------------------
    # Fig 06: 35-Priority-Target Atlas & 15-Gene LODO Sensitivity
    # ------------------------------------------------------------------
    t_df = pd.DataFrame(results["target35_atlas"])
    piv_t = t_df.pivot(index="target_gene", columns="cell_type", values="hedges_g_als_vs_ctl")
    lodo_df = pd.DataFrame(results["lodo_15_sensitivity"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 8.2), gridspec_kw={"width_ratios": [1.35, 1.0]})
    tmat = piv_t.to_numpy(dtype=np.float64)
    tvmax = max(1.5, float(np.nanmax(np.abs(tmat)))) if np.any(np.isfinite(tmat)) else 1.5
    im2 = ax1.imshow(tmat, cmap="RdBu_r", vmin=-tvmax, vmax=tvmax, aspect="auto")
    ax1.set_xticks(np.arange(len(piv_t.columns)))
    ax1.set_xticklabels(piv_t.columns, rotation=35, ha="right", fontsize=8)
    ax1.set_yticks(np.arange(len(piv_t.index)))
    ax1.set_yticklabels(piv_t.index, fontsize=7.8)
    cbar2 = fig.colorbar(im2, ax=ax1, shrink=0.7)
    cbar2.set_label("Hedges' g (ALS vs Control)", fontsize=8.5)
    ax1.set_title("A. 35 Priority Targets x Lumbar Cell Types", fontsize=10, fontweight="bold")

    c_l = ["#27ae60" if p else "#c0392b" for p in lodo_df["sign_preserved"]]
    ax2.scatter(lodo_df["hedges_g_full"], lodo_df["hedges_g_lodo"], c=c_l, s=55, edgecolors="black", linewidths=0.5)
    lim = max(
        0.5,
        float(np.nanmax(np.abs(lodo_df["hedges_g_full"]))),
        float(np.nanmax(np.abs(lodo_df["hedges_g_lodo"]))),
    ) * 1.15
    ax2.plot([-lim, lim], [-lim, lim], linestyle="--", color="#7f8c8d", linewidth=1.0)
    ax2.axhline(0, color="black", linewidth=0.7)
    ax2.axvline(0, color="black", linewidth=0.7)
    for _, row in lodo_df.iterrows():
        ax2.annotate(
            f"{row['module_id']}(-{row['driver_removed']})",
            (row["hedges_g_full"], row["hedges_g_lodo"]),
            fontsize=6.8,
            xytext=(4, 2),
            textcoords="offset points",
        )
    ax2.set_xlim(-lim, lim)
    ax2.set_ylim(-lim, lim)
    ax2.set_xlabel("Full Module Hedges' g (Lumbar Bulk)", fontsize=9)
    ax2.set_ylabel("LODO Ablated Module Hedges' g", fontsize=9)
    n_ok = int(lodo_df["sign_preserved"].sum())
    ax2.set_title(f"B. 15-Gene LODO Sensitivity ({n_ok}/{len(lodo_df)} Sign Preserved)", fontsize=10, fontweight="bold")
    _style_ax(ax2)

    fig.tight_layout()
    p6 = figures_dir / "Fig06_Target35_Atlas_and_LODO_Sensitivity.png"
    fig.savefig(p6, dpi=300, bbox_inches="tight")
    plt.close(fig)
    generated.append(p6)

    return generated
