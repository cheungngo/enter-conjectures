"""Publication-quality 300-DPI figure generator for Programme EC-2026 Suite 104B v2.0."""
from __future__ import annotations

from pathlib import Path
from typing import List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from . import config

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

NAVY = "#1B365D"
TEAL = "#008080"
CORAL = "#D95F02"
SLATE = "#5C6B73"
GOLD = "#E6AB02"
CRIMSON = "#B2182B"


def generate_all_figures() -> List[Path]:
    config.FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    out_paths: List[Path] = []

    # ------------------------------------------------------------------
    # Fig 1: Cross-Syndrome MitoTransl Forest Plot & Compartment Quarantine (104BvD + 104BvF)
    # ------------------------------------------------------------------
    df_d = pd.read_csv(config.RESULTS_DIR / "104BvD/104BvD_MITO_TRANSL_REPLICATION.csv")
    df_f = pd.read_csv(config.RESULTS_DIR / "104BvF/104BvF_FRS1_EXTERNAL_VALIDATION.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)

    valid_d = df_d[df_d["core4_g_unadj"].notna()].copy()
    y_pos = np.arange(len(valid_d))
    colors = [NAVY if c == "WHOLE_BLOOD" else TEAL for c in valid_d["compartment"]]
    ax1.axvline(0, color="#888888", ls="--", lw=1)
    ax1.errorbar(
        valid_d["core4_g_unadj"], y_pos,
        xerr=[valid_d["core4_g_unadj"] - valid_d["core4_ci_lo"], valid_d["core4_ci_hi"] - valid_d["core4_g_unadj"]],
        fmt="o", color=NAVY, ecolor=SLATE, capsize=3, ms=6, lw=1.4, label="Core 4-gene (MRPL34/MRPS27/MRPL15/LARS2)",
    )
    ax1.scatter(valid_d["mc_transl_g_unadj"], y_pos + 0.18, marker="D", s=40, color=CORAL, zorder=5, label="MitoCarta 3.0 Translation (155 genes)")
    labels_d = [f"{r['cohort']}\n({r['compartment']}, n={int(r['n_case'])}/{int(r['n_ctrl'])})" for _, r in valid_d.iterrows()]
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels_d, fontsize=8)
    ax1.set_xlabel("Hedges' g (Case vs Control, 95% CI)")
    ax1.set_title("A. 104BvD: Compartment-Quarantined Replication")
    ax1.legend(loc="lower right", fontsize=7.5, frameon=True)
    ax1.text(0.98, 0.97, "GSE275334 (ME/CFS & LC): 0/4 core4\n[bot_MISS: 635-gene immune panel]", transform=ax1.transAxes, ha="right", va="top", fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="#FFF7E6", ec=GOLD))

    y_f = np.arange(len(df_f))
    cols_f = [NAVY if c == "WHOLE_BLOOD" else TEAL for c in df_f["compartment"]]
    ax2.axvline(0.5, color="#888888", ls="--", lw=1)
    ax2.barh(y_f, df_f["auroc"], color=cols_f, alpha=0.85, height=0.55)
    ax2.errorbar(
        df_f["auroc"], y_f,
        xerr=[df_f["auroc"] - df_f["auroc_ci_lo"], df_f["auroc_ci_hi"] - df_f["auroc"]],
        fmt="none", ecolor="black", capsize=3, lw=1.2,
    )
    ax2.set_yticks(y_f)
    ax2.set_yticklabels([f"{r['cohort']} ({r['compartment']})" for _, r in df_f.iterrows()], fontsize=8)
    ax2.set_xlim(0.2, 1.0)
    ax2.set_xlabel("Zero-Refit FRS 1.0 AUROC (95% Bootstrap CI)")
    ax2.set_title("B. 104BvF: Frozen FRS 1.0 External Validation")
    for i, r in df_f.iterrows():
        ax2.text(min(r["auroc_ci_hi"] + 0.02, 0.96), i, f"{r['auroc']:.2f}", va="center", fontsize=8)
    p1 = config.FIGURES_DIR / "Fig1_104BvD_104BvF_Replication_FRS1.png"
    fig.savefig(p1, dpi=300)
    plt.close(fig)
    out_paths.append(p1)

    # ------------------------------------------------------------------
    # Fig 2: Paired Human Perturbations (104BvE) & High-Altitude vs LPS (104BvK)
    # ------------------------------------------------------------------
    df_e = pd.read_csv(config.RESULTS_DIR / "104BvE/104BvE_PAIRED_EFFECTS.csv")
    df_k = pd.read_csv(config.RESULTS_DIR / "104BvK/104BvK_ALTITUDE_VS_LPS.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), constrained_layout=True)

    piv_e = df_e.pivot_table(index="module", columns="perturbation", values="dz")
    col_order = [c for c in ["ExVivo_LPS_6h", "Oral_Dexamethasone_Male", "NMN_Muscle_Basal_PrePost", "Placebo_Muscle_Basal_PrePost"] if c in piv_e.columns]
    piv_e = piv_e[col_order]
    im = ax1.imshow(piv_e.to_numpy(dtype=float), cmap="RdBu_r", vmin=-2.0, vmax=2.0, aspect="auto")
    ax1.set_xticks(range(len(col_order)))
    ax1.set_xticklabels(["LPS Blood\n(n=65 pairs)", "Oral Dex Blood\n(n=160 pairs)", "NMN Muscle\n(n=11 pairs)", "Placebo Muscle\n(n=12 pairs)"], fontsize=7.8)
    ax1.set_yticks(range(len(piv_e.index)))
    ax1.set_yticklabels(piv_e.index, fontsize=8)
    for i in range(piv_e.shape[0]):
        for j in range(piv_e.shape[1]):
            v = piv_e.iloc[i, j]
            if np.isfinite(v):
                ax1.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.8, color="white" if abs(v) > 1.1 else "black")
    fig.colorbar(im, ax=ax1, fraction=0.045, pad=0.03, label="Paired Cohen's dz")
    ax1.set_title("A. 104BvE: Tissue-Quarantined Paired Perturbations")

    yk = np.arange(len(df_k))
    ax2.axvline(0, color="#888888", ls="--", lw=1)
    ax2.barh(yk - 0.18, df_k["altitude_effect_dz"], height=0.35, color=TEAL, label="GSE46480 Acute Altitude PBMC (n=98 pairs)")
    ax2.barh(yk + 0.18, df_k["gse19738_lps_dz"], height=0.35, color=CORAL, label="GSE19738 Ex Vivo LPS Blood (n=65 pairs)")
    ax2.set_yticks(yk)
    ax2.set_yticklabels(df_k["module"], fontsize=8)
    ax2.set_xlabel("Paired Effect Size (Cohen's dz)")
    ax2.set_title("B. 104BvK: Acute Altitude vs LPS")
    ax2.legend(loc="lower right", fontsize=7.5, frameon=True)
    p2 = config.FIGURES_DIR / "Fig2_104BvE_104BvK_Perturbations_Altitude.png"
    fig.savefig(p2, dpi=300)
    plt.close(fig)
    out_paths.append(p2)

    # ------------------------------------------------------------------
    # Fig 3: Human Brain Lifespan Coupling (104BvI) & ChrX Ageing (104BvB)
    # ------------------------------------------------------------------
    df_i = pd.read_csv(config.RESULTS_DIR / "104BvI/104BvI_LIFESPAN_COUPLING.csv")
    df_b = pd.read_csv(config.RESULTS_DIR / "104BvB/104BvB_CHRX_SEX_AGE_EXPRESSION.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), constrained_layout=True)

    yi = np.arange(len(df_i))
    ax1.axvline(0, color="#888888", ls="--", lw=1)
    ax1.barh(yi - 0.18, df_i["rho_dev_lt18"], height=0.35, color=GOLD, label="Developmental (<18 yr, n=108)")
    ax1.barh(yi + 0.18, df_i["rho_adult_ge18"], height=0.35, color=NAVY, label="Adult (>=18 yr, n=161)")
    ax1.set_yticks(yi)
    ax1.set_yticklabels([f"{r['feature_a']} vs\n{r['feature_b']}" for _, r in df_i.iterrows()], fontsize=7.5)
    ax1.set_xlabel("Spearman rho (GSE30272 PFC, N=269)")
    ax1.set_title("A. 104BvI: Developmental vs Adult Cortical Coupling")
    ax1.legend(loc="lower right", fontsize=7.5, frameon=True)

    yb = np.arange(len(df_b))
    ax2.axvline(0, color="#888888", ls="--", lw=1)
    ax2.barh(yb - 0.18, df_b["g_male_vs_female_adult"].fillna(0), height=0.35, color=SLATE, label="Male vs Female Adult (Hedges' g)")
    ax2.barh(yb + 0.18, df_b["rho_age_adult"].fillna(0), height=0.35, color=TEAL, label="Adult Age Trajectory (Spearman rho)")
    ax2.set_yticks(yb)
    ax2.set_yticklabels(df_b["gene"], fontsize=8.5)
    ax2.set_xlabel("Effect Size (g or Spearman rho)")
    ax2.set_title("B. 104BvB: ChrX Sex vs Ageing (GSE30272)")
    ax2.legend(loc="lower right", fontsize=7.5, frameon=True)
    p3 = config.FIGURES_DIR / "Fig3_104BvI_104BvB_Lifespan_ChrX.png"
    fig.savefig(p3, dpi=300)
    plt.close(fig)
    out_paths.append(p3)

    # ------------------------------------------------------------------
    # Fig 4: CGR Synaptic-Mitochondrial Convergence (104BvM) & OPC/Myelin/Redox (104BvO)
    # ------------------------------------------------------------------
    df_m = pd.read_csv(config.RESULTS_DIR / "104BvM/104BvM_CONVERGENCE_CORRELATIONS.csv")
    df_o = pd.read_csv(config.RESULTS_DIR / "104BvO/104BvO_OPC_MYELIN_REDOX.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.5), constrained_layout=True)

    sub_m = df_m[df_m["mitochondrial_target"] == "MitoTransl_Core4"].pivot_table(index="axis", columns="cohort", values="rho")
    im1 = ax1.imshow(sub_m.to_numpy(dtype=float), cmap="RdBu_r", vmin=-0.8, vmax=0.8, aspect="auto")
    ax1.set_xticks(range(sub_m.shape[1]))
    ax1.set_xticklabels(sub_m.columns, fontsize=8.5)
    ax1.set_yticks(range(sub_m.shape[0]))
    ax1.set_yticklabels(sub_m.index, fontsize=8.5)
    for i in range(sub_m.shape[0]):
        for j in range(sub_m.shape[1]):
            v = sub_m.iloc[i, j]
            ax1.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8.5, color="white" if abs(v) > 0.45 else "black")
    fig.colorbar(im1, ax=ax1, fraction=0.045, pad=0.03, label="Spearman rho vs Core4")
    ax1.set_title("A. 104BvM: Cholinergic-Glutamatergic Convergence")

    sub_o = df_o[df_o["bioenergetic_module"] == "Bioenergetics_SIRT3_PGC1A"].pivot_table(index="lineage_module", columns="cohort", values="rho")
    im2 = ax2.imshow(sub_o.to_numpy(dtype=float), cmap="RdBu_r", vmin=-0.8, vmax=0.8, aspect="auto")
    ax2.set_xticks(range(sub_o.shape[1]))
    ax2.set_xticklabels(sub_o.columns, fontsize=8.5)
    ax2.set_yticks(range(sub_o.shape[0]))
    ax2.set_yticklabels(sub_o.index, fontsize=8.5)
    for i in range(sub_o.shape[0]):
        for j in range(sub_o.shape[1]):
            v = sub_o.iloc[i, j]
            ax2.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8.5, color="white" if abs(v) > 0.45 else "black")
    fig.colorbar(im2, ax=ax2, fraction=0.045, pad=0.03, label="Spearman rho vs Bioenergetics")
    ax2.set_title("B. 104BvO: OPC, Myelin & Redox Coupling")
    p4 = config.FIGURES_DIR / "Fig4_104BvM_104BvO_CGR_Convergence_OPC.png"
    fig.savefig(p4, dpi=300)
    plt.close(fig)
    out_paths.append(p4)

    # ------------------------------------------------------------------
    # Fig 5: OpenFDA FAERS True-PS Disproportionality (104BvL) & Proxy Robustness (104BvR + 104BvW)
    # ------------------------------------------------------------------
    df_l = pd.read_csv(config.RESULTS_DIR / "104BvL/104BvL_FAERS_DISPROPORTIONALITY.csv")
    df_w = pd.read_csv(config.RESULTS_DIR / "104BvW/104BvW_MATCHED_NULL_DISTRIBUTIONS.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), constrained_layout=True)

    piv_l = df_l.pivot_table(index="drug", columns="ae_term", values="ic025")
    im_l = ax1.imshow(piv_l.to_numpy(dtype=float), cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
    ax1.set_xticks(range(piv_l.shape[1]))
    ax1.set_xticklabels(["Fatigue", "Hepatotoxicity", "Suicidal Ideation"], fontsize=8.5)
    ax1.set_yticks(range(piv_l.shape[0]))
    ax1.set_yticklabels(piv_l.index, fontsize=8.5)
    for i in range(piv_l.shape[0]):
        for j in range(piv_l.shape[1]):
            v = piv_l.iloc[i, j]
            txt = f"{v:+.2f}" if np.isfinite(v) else "n=0"
            ax1.text(j, i, txt, ha="center", va="center", fontsize=8, color="white" if (np.isfinite(v) and abs(v) > 1.3) else "black")
    fig.colorbar(im_l, ax=ax1, fraction=0.045, pad=0.03, label="Bayesian IC025 (True-PS)")
    ax1.set_title("A. 104BvL: OpenFDA FAERS True-PS (N=21.1M)")

    yw = np.arange(len(df_w))
    ax2.axvline(0, color="#888888", ls="--", lw=1)
    ax2.errorbar(
        df_w["null_mean_g"], yw,
        xerr=[df_w["null_mean_g"] - df_w["null_p05"], df_w["null_p95"] - df_w["null_mean_g"]],
        fmt="s", color=SLATE, capsize=4, ms=6, lw=1.6, label="Matched Random 4-Gene Null (95% range, 1,000 draws)",
    )
    ax2.scatter(df_w["observed_core4_g"], yw, color=CRIMSON, s=65, zorder=6, label="Observed Core4 Hedges' g")
    ax2.set_yticks(yw)
    ax2.set_yticklabels([f"{r['cohort']}\n({r['compartment']}, p={r['empirical_p_two_sided']:.2f})" for _, r in df_w.iterrows()], fontsize=8)
    ax2.set_xlabel("Hedges' g (MDD vs Control)")
    ax2.set_title("B. 104BvW: Matched Random Gene-Set Falsification")
    ax2.legend(loc="lower right", fontsize=7.3, frameon=True)
    p5 = config.FIGURES_DIR / "Fig5_104BvL_104BvW_FAERS_Falsification.png"
    fig.savefig(p5, dpi=300)
    plt.close(fig)
    out_paths.append(p5)

    # ------------------------------------------------------------------
    # Fig 6: Integrated 26-Target Maca-CGR Molecular Resilience Atlas (104BvX)
    # ------------------------------------------------------------------
    df_x = pd.read_csv(config.RESULTS_DIR / "104B_EVIDENCE_ATLAS.csv")
    fig, ax = plt.subplots(figsize=(10.5, 6.2), constrained_layout=True)
    grade_colors = {"A": "#1B7837", "B": "#2166AC", "C": "#E6AB02", "D": "#D95F02", "M": "#888888"}
    for gr, grp in df_x.groupby("biological_evidence_grade"):
        ax.scatter(
            grp["gse98793_mdd_blood_g"].fillna(0),
            grp["gse30272_adult_pfc_age_rho"].fillna(0),
            c=grade_colors.get(gr, SLATE), s=75, alpha=0.9, edgecolors="white", lw=0.7,
            label=f"Grade {gr} (n={len(grp)})",
        )
    ax.axvline(0, color="#999999", ls="--", lw=0.9)
    ax.axhline(0, color="#999999", ls="--", lw=0.9)
    for _, r in df_x.iterrows():
        gx = r["gse98793_mdd_blood_g"] if pd.notna(r["gse98793_mdd_blood_g"]) else 0.0
        gy = r["gse30272_adult_pfc_age_rho"] if pd.notna(r["gse30272_adult_pfc_age_rho"]) else 0.0
        dx, dy = (-36, 5) if r["target"] == "MRPS27" else ((5, -9) if r["target"] == "NAMPT" else (4, 3))
        ax.annotate(r["target"], (gx, gy), xytext=(dx, dy), textcoords="offset points", fontsize=7.5)
    ax.set_xlabel("Whole-Blood MDD Effect (GSE98793 Hedges' g, N=192)")
    ax.set_ylabel("Adult Human PFC Ageing Trajectory (GSE30272 Spearman rho, N=161)")
    ax.set_title("104BvX: Integrated 26-Target Maca-CGR Molecular Resilience Evidence Atlas")
    ax.legend(loc="upper left", frameon=True, fontsize=8.5)
    ax.text(
        0.99, 0.02,
        "Direct human Maca transcriptomics: bot_MISS[DIRECT_HUMAN_MACA_TRANSCRIPTOMICS_NOT_IDENTIFIED]",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", fc="#FFF7E6", ec=GOLD),
    )
    p6 = config.FIGURES_DIR / "Fig6_104BvX_Integrated_Evidence_Atlas.png"
    fig.savefig(p6, dpi=300)
    plt.close(fig)
    out_paths.append(p6)

    # Stitched 3x2 contact sheet for visual critique
    imgs = [Image.open(p).convert("RGB") for p in out_paths]
    tw, th = 1200, 620
    sheet = Image.new("RGB", (tw * 2, th * 3), "white")
    for idx, im_obj in enumerate(imgs):
        im_r = im_obj.copy()
        im_r.thumbnail((tw - 20, th - 20))
        r_idx, c_idx = divmod(idx, 2)
        ox = c_idx * tw + (tw - im_r.width) // 2
        oy = r_idx * th + (th - im_r.height) // 2
        sheet.paste(im_r, (ox, oy))
    sheet_path = config.FIGURES_DIR / "104B_figures_contact_sheet.png"
    sheet.save(sheet_path)
    return out_paths + [sheet_path]


if __name__ == "__main__":
    paths = generate_all_figures()
    for p in paths:
        print("GENERATED:", p.resolve())
