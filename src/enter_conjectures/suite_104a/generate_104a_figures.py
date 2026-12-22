#!/usr/bin/env python3
"""
Generate 5 publication-grade 300-DPI figures (one per arm: 104AvA through 104AvE)
plus a stitched contact sheet for visual QA inspection.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

import os

_REPO_ROOT = Path(__file__).resolve().parents[3]
RES_DIR = Path(os.environ.get("EC2026_104A_RESULTS_DIR", str(_REPO_ROOT / "results" / "104A")))
FIG_DIR = Path(os.environ.get("EC2026_104A_FIGURES_DIR", str(RES_DIR / "figures")))


def ensure_fig_dir() -> Path:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    return FIG_DIR

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "amber": "#E69F00",
    "slate": "#5C6B73",
    "crimson": "#B2182B",
    "forest": "#2E7D32",
    "purple": "#6A51A3",
}


def make_fig1_104ava() -> Path:
    df_smr = pd.read_csv(RES_DIR / "104AvA/104AvA_v9_bryois_SMR_multiprior_coloc_fourgate.csv")
    df_twas = pd.read_csv(RES_DIR / "104AvA/104AvA_v9_adams_TWAS_reverified.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

    # Panel A: Top 8 Bryois SMR pairs multi-prior PP.H4 trajectory
    top8 = df_smr.head(8).copy()
    labels = [f"{r.gene} ({r.celltype[:5]})\n-> {r.trait[:12]}" for r in top8.itertuples()]
    y = np.arange(len(top8))
    h = 0.25
    ax1.barh(y + h, top8["PP_H4_p12_1e6"], height=h, color=PALETTE["slate"], label="p12 = 1e-6 (conservative)")
    ax1.barh(y, top8["PP_H4_p12_1e5"], height=h, color=PALETTE["navy"], label="p12 = 1e-5 (nominal)")
    ax1.barh(y - h, top8["PP_H4_p12_5e5"], height=h, color=PALETTE["coral"], label="p12 = 5e-5 (liberal)")
    ax1.axvline(0.80, color=PALETTE["crimson"], linestyle="--", linewidth=1.2, label="H2 Coloc Gate (0.80)")
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.5)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 1.05)
    ax1.set_xlabel("Colocalization Posterior Probability (PP.H4)")
    ax1.set_title("A. Bryois Cell-Type SMR Multi-Prior Sensitivity\n(0/1,020 Pass 4-Gate H2; 2 Prior-Sensitive)")
    ax1.legend(loc="lower right", fontsize=8, frameon=True, framealpha=0.9)

    # Panel B: Top 10 Adams 2024 TWAS hits by |Z|
    top_t = df_twas.reindex(df_twas["TWAS_Z"].abs().sort_values(ascending=False).index).head(10)
    t_labels = [f"{r.gene} | {r.symptom_twas.replace('twas_','')}" for r in top_t.itertuples()]
    colors = [
        PALETTE["crimson"] if r.FDR_TWAS_recalc < 0.05 else (PALETTE["teal"] if r.TWAS_Z < 0 else PALETTE["amber"])
        for r in top_t.itertuples()
    ]
    y2 = np.arange(len(top_t))
    ax2.barh(y2, top_t["TWAS_Z"], color=colors, edgecolor="#222222", linewidth=0.5)
    ax2.axvline(0, color="#333333", linewidth=0.9)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(t_labels, fontsize=8.5)
    ax2.invert_yaxis()
    ax2.set_xlabel("Adams 2024 Multi-Brain TWAS Z-Score")
    ax2.set_title("B. Top 10 Maca-Target Symptom TWAS Associations\n(Red = FDR < 0.05: ACHE -> MDD4a SleepProb)")
    for i, r in enumerate(top_t.itertuples()):
        offset = 0.12 if r.TWAS_Z >= 0 else -0.12
        ha = "left" if r.TWAS_Z >= 0 else "right"
        tag = f"FDR={r.FDR_TWAS_recalc:.3f}" if r.FDR_TWAS_recalc < 0.05 else f"Z={r.TWAS_Z:+.2f}"
        ax2.text(r.TWAS_Z + offset, i, tag, va="center", ha=ha, fontsize=8)
    ax2.set_xlim(-4.3, 5.4)

    fig.suptitle("Study 104AvA v9.0 — Human Genetic Target Validation & Multi-Prior Coloc Audit", fontsize=13, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig1_104AvA_v9_Genetics_MultiPrior_TWAS.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_fig2_104avb() -> Path:
    df_mech = pd.read_csv(RES_DIR / "104AvB/104AvB_v6_cns5_mechanism_summary.csv")
    df_hubs = pd.read_csv(RES_DIR / "104AvB/104AvB_v6_empirical_bridge_hubs_sig.csv").head(10)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

    # Panel A: Top 10 CNS5 mechanisms strict zero-overlap Guney Z
    top_m = df_mech.head(10)
    y1 = np.arange(len(top_m))
    cols1 = [PALETTE["navy"] if "Combo" in m else PALETTE["teal"] for m in top_m["mechanism"]]
    ax1.barh(y1, top_m["mean_guney_Z_strict"], color=cols1, edgecolor="#222222", linewidth=0.5)
    ax1.axvline(-1.96, color=PALETTE["crimson"], linestyle="--", linewidth=1.1, label="Z = -1.96")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(top_m["mechanism"], fontsize=8.5)
    ax1.invert_yaxis()
    ax1.set_xlabel("Mean Strict Zero-Overlap CNS5 Guney Proximity Z")
    ax1.set_title("A. Top 10 Mechanisms in CNS5 STRING v12 (700)\n(More Negative = Closer Zero-Overlap Proximity)")
    for i, r in enumerate(top_m.itertuples()):
        ax1.text(r.mean_guney_Z_strict + 0.10, i, f"{r.mean_guney_Z_strict:.2f} (η1={r.mean_wpm_eta1:.2f})",
                 va="center", ha="left", fontsize=7.8, color="white", fontweight="bold")
    ax1.set_xlim(-5.5, 0.2)
    ax1.legend(loc="lower left", fontsize=8.5)

    # Panel B: Top 10 Degree-Matched Empirical Bridge Hubs
    y2 = np.arange(len(df_hubs))
    ax2.barh(y2, df_hubs["bridge_Z_emp"], color=PALETTE["purple"], edgecolor="#222222", linewidth=0.5)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([f"{r.bridge_hub} (deg={r.degree_700})" for r in df_hubs.itertuples()], fontsize=8.5)
    ax2.invert_yaxis()
    ax2.set_xlabel("Empirical Degree-Matched Bridge Z-Score (FDR = 0.0133)")
    ax2.set_title("B. Top 10 Empirical CNS5 Network Bridge Hubs\n(Maca Targets <-> Disease Modules, Zero-Overlap)")
    for i, r in enumerate(df_hubs.itertuples()):
        ax2.text(r.bridge_Z_emp + 0.25, i, f"Z={r.bridge_Z_emp:.1f}", va="center", ha="left", fontsize=8)
    ax2.set_xlim(0, 16.0)

    fig.suptitle("Study 104AvB v6.0 — Strict Zero-Overlap STRING v12 Network Pharmacology (CAT(0) 50/50)", fontsize=13, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig2_104AvB_v6_STRING_Network_BridgeHubs.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_fig3_104avc() -> Path:
    df_mod = pd.read_csv(RES_DIR / "104AvC/104AvC_v6_regional_module_cell_attenuation.csv")
    df_dlpfc = pd.read_csv(RES_DIR / "104AvC/104AvC_v6_m3_two_cohort_dlPFC_MDD_meta.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

    # Panel A: Top 8 regional module contrasts (Base t vs Cell-Type-Adjusted t)
    top_m = df_mod.sort_values("p_val").head(8).copy()
    lbls = [f"{r.region} | {r.contrast}\n{r.module[:26]}" for r in top_m.itertuples()]
    y1 = np.arange(len(top_m))
    h = 0.34
    ax1.barh(y1 - h/2, top_m["t_stat"], height=h, color=PALETTE["navy"], label="Base Covariate OLS t")
    ax1.barh(y1 + h/2, top_m["t_cell_adj"], height=h, color=PALETTE["coral"], label="Cell-Type-Adjusted t")
    ax1.axvline(0, color="#333333", linewidth=0.9)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(lbls, fontsize=8)
    ax1.invert_yaxis()
    ax1.set_xlabel("OLS t-Statistic (GSE53987)")
    ax1.set_title("A. Top 8 Regional Brain Module Contrasts\n(Cell-Type Adjustment Attenuation Audit)")
    ax1.legend(loc="lower right", fontsize=8.5)

    # Panel B: Two-cohort dlPFC MDD Meta-Analysis (M3 Quarantined)
    df_ok = df_dlpfc[df_dlpfc["m3_cone_status"] == "CONCORDANT_POOLED"].copy()
    y2 = np.arange(len(df_ok))
    cols2 = [
        PALETTE["crimson"] if r.FDR_dlPFC_M3 < 0.05 else (PALETTE["amber"] if r.p_meta_dlPFC < 0.05 else PALETTE["slate"])
        for r in df_ok.itertuples()
    ]
    ax2.barh(y2, df_ok["Stouffer_Z_dlPFC"], color=cols2, edgecolor="#222222", linewidth=0.5)
    ax2.axvline(0, color="#333333", linewidth=0.9)
    ax2.axvline(-1.96, color=PALETTE["crimson"], linestyle="--", linewidth=1.0, alpha=0.7)
    ax2.axvline(1.96, color=PALETTE["crimson"], linestyle="--", linewidth=1.0, alpha=0.7)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([f"{r.gene} ({r.tier.split('_')[0]})" for r in df_ok.itertuples()], fontsize=9)
    ax2.invert_yaxis()
    ax2.set_xlabel("Two-Cohort dlPFC MDD Stouffer Z (GSE53987 + GSE101521)")
    ax2.set_title("B. M3-Quarantined dlPFC MDD Meta-Analysis\n(BDNF FDR=0.0186; TFAM Excluded as Cone-Discordant)")
    for i, r in enumerate(df_ok.itertuples()):
        off = -0.12 if r.Stouffer_Z_dlPFC < 0 else 0.12
        ha = "right" if r.Stouffer_Z_dlPFC < 0 else "left"
        ax2.text(r.Stouffer_Z_dlPFC + off, i, f"Z={r.Stouffer_Z_dlPFC:+.2f} (q={r.FDR_dlPFC_M3:.3f})",
                 va="center", ha=ha, fontsize=8)
    ax2.set_xlim(-5.5, 3.8)

    fig.suptitle("Study 104AvC v6.0 — Postmortem Brain 3-Region & Two-Cohort dlPFC Validation", fontsize=13, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig3_104AvC_v6_Postmortem_Brain_dlPFC.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_fig4_104avd() -> Path:
    df_gene = pd.read_csv(RES_DIR / "104AvD/104AvD_v6_5cohort_gene_NLR_attenuation.csv").head(8)
    df_lps = pd.read_csv(RES_DIR / "104AvD/104AvD_v6_GSE19738_LPS_module_lockdown.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

    # Panel A: 5-Cohort Per-Gene NLR Attenuation (Unadjusted DL Z vs Cell-Adjusted DL Z)
    y1 = np.arange(len(df_gene))
    h = 0.35
    ax1.barh(y1 - h/2, df_gene["Z_DL"], height=h, color=PALETTE["navy"], label="5-Cohort DL Z (Base)")
    ax1.barh(y1 + h/2, df_gene["Z_DL_cell_adj"], height=h, color=PALETTE["coral"], label="5-Cohort DL Z (NLR-Adjusted)")
    ax1.axvline(0, color="#333333", linewidth=0.9)
    ax1.axvline(1.96, color=PALETTE["slate"], linestyle="--", linewidth=0.9)
    ax1.axvline(-1.96, color=PALETTE["slate"], linestyle="--", linewidth=0.9)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(df_gene["gene"], fontsize=9.5)
    ax1.invert_yaxis()
    ax1.set_xlabel("5-Cohort DerSimonian-Laird Meta Z-Score")
    ax1.set_title("A. Peripheral Blood/PBMC NLR Attenuation Audit\n(MMP9 -58% & SIRT3 -54% Attenuate; TNF +2.92 Survives)")
    ax1.legend(loc="lower right", fontsize=8.5)

    # Panel B: GSE19738 Paired Ex Vivo LPS Lockdown Modules
    y2 = np.arange(len(df_lps))
    cols2 = [
        PALETTE["forest"] if (r.FDR_Dx_x_LPS < 0.05 and r.gene_polygenic_pass)
        else (PALETTE["amber"] if r.FDR_Dx_x_LPS < 0.05 else PALETTE["slate"])
        for r in df_lps.itertuples()
    ]
    ax2.barh(y2, df_lps["t_Dx_x_LPS"], color=cols2, edgecolor="#222222", linewidth=0.5)
    ax2.axvline(0, color="#333333", linewidth=0.9)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(df_lps["module"], fontsize=8.5)
    ax2.invert_yaxis()
    ax2.set_xlabel("Paired Ex Vivo LPS Interaction t-Statistic (n = 65 pairs)")
    ax2.set_title("B. GSE19738 Paired LPS Challenge Lockdown\n(Green = FDR < 0.05 + Polygenic Pass η1 = 0.198)")
    for i, r in enumerate(df_lps.itertuples()):
        off = 0.12 if r.t_Dx_x_LPS >= 0 else -0.12
        ha = "left" if r.t_Dx_x_LPS >= 0 else "right"
        ax2.text(r.t_Dx_x_LPS + off, i, f"t={r.t_Dx_x_LPS:+.2f} (q={r.FDR_Dx_x_LPS:.4f})",
                 va="center", ha=ha, fontsize=7.8)
    ax2.set_xlim(-4.6, 7.6)

    fig.suptitle("Study 104AvD v6.0 — 5-Cohort Blood/PBMC NLR Attenuation & Ex Vivo LPS Lockdown", fontsize=13, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig4_104AvD_v6_Blood_NLR_LPS_Lockdown.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_fig5_104ave() -> Path:
    df_stack = pd.read_csv(RES_DIR / "104AvE/104AvE_v6_optimized_stacks_simplex_IUT.csv").head(10)
    df_faers = pd.read_csv(RES_DIR / "104AvE/104AvE_v6_live_openfda_FAERS_true_PS_audit.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

    # Panel A: Top 10 Simplex-Minimax Stacks (Mean 6-Axis Z vs Simplex Worst-Axis Z)
    y1 = np.arange(len(df_stack))
    h = 0.35
    ax1.barh(y1 - h/2, df_stack["mean_Z_6Axis"], height=h, color=PALETTE["navy"], label="Mean 6-Axis Reversal Z")
    ax1.barh(y1 + h/2, df_stack["simplex_opt_worst_Z"], height=h, color=PALETTE["teal"], label="Simplex-Opt Worst-Axis Z")
    ax1.axvline(0, color="#333333", linewidth=0.9)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(df_stack["stack"], fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xlabel("LINCS L1000 Reversal Z-Score (More Negative = Stronger Rescue)")
    ax1.set_title("A. Top 10 6-Axis Simplex-Minimax Stacks\n(11/16 Achieve 6/6 Concordant Reversal, IUT FDR < 0.05)")
    ax1.legend(loc="lower left", fontsize=8.2)
    ax1.set_xlim(-0.88, 0.05)

    # Panel B: Live OpenFDA FAERS Neuropsychiatric AE Share (%) vs Element-Wise True-PS (%)
    df_f = df_faers.sort_values("ae_share_of_total_pct", ascending=True).reset_index(drop=True)
    y2 = np.arange(len(df_f))
    ax2.barh(y2, df_f["ae_share_of_total_pct"], color=PALETTE["coral"], edgecolor="#222222", linewidth=0.5, label="Neuropsych AE Share of All Reports (%)")
    ax2.set_yticks(y2)
    ax2.set_yticklabels([f"{r.drug}\n(N={r.total_reports:,})" for r in df_f.itertuples()], fontsize=8.8)
    ax2.set_xlabel("Neuropsychiatric AE Share of Total FAERS Reports (%)")
    ax2.set_title("B. LIVE OpenFDA FAERS Element-Wise True-PS Audit\n(Annotated with Element-Verified True-PS, n=100)")
    for i, r in enumerate(df_f.itertuples()):
        ax2.text(
            r.ae_share_of_total_pct + 0.4, i,
            f"{r.ae_share_of_total_pct:.2f}% | True-PS={r.true_ps_rate_pct:.0f}%",
            va="center", ha="left", fontsize=8.3, fontweight="bold", color=PALETTE["navy"],
        )
    ax2.set_xlim(0, 28.5)

    fig.suptitle("Study 104AvE v6.0 — 6-Axis LINCS L1000 Repurposing Stacks & Live OpenFDA FAERS Guardrail", fontsize=13, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig5_104AvE_v6_LINCS_Stacks_LiveFAERS.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def stitch_contact_sheet(fig_paths: list[Path]) -> Path:
    imgs = [Image.open(p).convert("RGB") for p in fig_paths]
    # 3 rows x 2 cols thumbnail grid (width 1200 per panel)
    tw = 1200
    thumbs = []
    for im in imgs:
        th = int(im.height * (tw / im.width))
        thumbs.append(im.resize((tw, th), Image.Resampling.LANCZOS))
    row_h = max(t.height for t in thumbs)
    pad = 24
    sheet = Image.new("RGB", (tw * 2 + pad * 3, row_h * 3 + pad * 4), (245, 246, 248))
    positions = [
        (pad, pad),
        (tw + pad * 2, pad),
        (pad, row_h + pad * 2),
        (tw + pad * 2, row_h + pad * 2),
        (pad + tw // 2, row_h * 2 + pad * 3),
    ]
    for thumb, pos in zip(thumbs, positions):
        sheet.paste(thumb, pos)
    out = FIG_DIR / "Study_104A_vNext_contact_sheet.png"
    sheet.save(out)
    return out


def main() -> None:
    ensure_fig_dir()
    paths = [
        make_fig1_104ava(),
        make_fig2_104avb(),
        make_fig3_104avc(),
        make_fig4_104avd(),
        make_fig5_104ave(),
    ]
    sheet = stitch_contact_sheet(paths)
    for p in paths:
        print("GENERATED:", p.resolve())
    print("CONTACT_SHEET:", sheet.resolve())


if __name__ == "__main__":
    main()
