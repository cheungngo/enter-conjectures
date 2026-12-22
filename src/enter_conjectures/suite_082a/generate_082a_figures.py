#!/usr/bin/env python3
"""
Generate 6 Publication-Grade 300-DPI Figures + 2x3 Stitched Contact Sheet for Study 082A vNext
Strictly grounded in freshly rerun ENTER-SIS 4.4 output CSVs in results/082A/.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

import os

_REPO_ROOT = Path(__file__).resolve().parents[3]
RES_DIR = Path(os.environ.get("STUDY_082A_OUT", str(_REPO_ROOT / "results" / "082A")))
FIG_DIR = Path(os.environ.get("STUDY_082A_FIG_DIR", str(RES_DIR / "figures")))


def ensure_fig_dir() -> Path:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    return FIG_DIR

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "#FAFBFD",
})

PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F43",
    "gold": "#D4A017",
    "slate": "#5B6C7D",
    "purple": "#6A4C93",
    "green": "#2E8B57",
}


def fig1_082AvB_coloc():
    df = pd.read_csv(RES_DIR / "082AvB_v10_acat_celltype_meta.csv")
    top = df.sort_values("max_PP_H4", ascending=False).head(12).iloc[::-1]
    labels = [f"{r['gene']} -> {r['trait'].replace('MDD', 'S')}" for _, r in top.iterrows()]
    fig, ax = plt.subplots(figsize=(7.6, 4.9), dpi=300)
    colors = [
        PALETTE["coral"] if v >= 0.80 else (PALETTE["teal"] if v >= 0.40 else PALETTE["slate"])
        for v in top["max_PP_H4"]
    ]
    bars = ax.barh(labels, top["max_PP_H4"], color=colors, edgecolor="white", height=0.68)
    ax.axvline(0.80, color=PALETTE["coral"], ls="--", lw=1.1, label="Tier-1 PP.H4 = 0.80")
    ax.axvline(0.40, color=PALETTE["teal"], ls=":", lw=1.1, label="Suggestive PP.H4 = 0.40")
    for b, (_, r) in zip(bars, top.iterrows()):
        ax.text(b.get_width() + 0.015, b.get_y() + b.get_height() / 2,
                f"{r['max_PP_H4']:.3f} ({r['top_celltype_PP_H4'].split('.')[0]})",
                va="center", fontsize=8, color="#222")
    ax.set_xlim(0, 1.32)
    ax.set_xlabel("Maximum Cell-Type Colocalization Posterior (PP.H4)")
    ax.set_title("Fig 1. 082AvB v10: Bryois Cell-Type Colocalization (3p21.31)")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    out = FIG_DIR / "Fig1_082AvB_v10_Bryois_Coloc.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig2_082AvC_snrna_vs_bulk():
    df = pd.read_csv(RES_DIR / "082AvC_v5_module_acat_audit.csv")
    df = df.sort_values("top_beta_snRNA")
    y = np.arange(len(df))
    h = 0.36
    fig, ax = plt.subplots(figsize=(7.6, 4.9), dpi=300)
    ax.barh(y - h / 2, df["top_beta_snRNA"], height=h, color=PALETTE["navy"], label="GSE213982 snRNA-seq (Top Cell Type)")
    ax.barh(y + h / 2, df["bulk_GSE101521_beta"], height=h, color=PALETTE["gold"], label="GSE101521 Bulk dlPFC (MDD-S vs CTRL)")
    ax.axvline(0, color="#333", lw=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{m}\n({ct})" for m, ct in zip(df["module"], df["top_celltype"])], fontsize=7.8)
    ax.set_xlabel("Standardized Module Effect Size (beta Z)")
    ax.set_title("Fig 2. 082AvC v5: Neuronal Collapse Masked in Bulk Cortex")
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, edgecolor="#DDD", fontsize=7.8, loc="lower right", bbox_to_anchor=(0.99, 0.14))
    fig.tight_layout()
    out = FIG_DIR / "Fig2_082AvC_v5_snRNA_vs_Bulk.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig3_082AvD_spatial():
    df = pd.read_csv(RES_DIR / "082AvD_v6_composite_spatial_audit.csv")
    mdd = df[df["disorder"] == "MDD"].sort_values("cohens_d")
    scz = df[(df["disorder"] == "SCZ") & (df["cohort"] == "GSE307403")].set_index("composite_axis")
    bd = df[(df["disorder"] == "BD") & (df["cohort"] == "GSE333974")].set_index("composite_axis")
    axes_names = list(mdd["composite_axis"])
    y = np.arange(len(axes_names))
    h = 0.25
    fig, ax = plt.subplots(figsize=(7.6, 4.9), dpi=300)
    ax.barh(y - h, mdd["cohens_d"].to_numpy(), height=h, color=PALETTE["coral"], label="MDD (GSE333974)")
    ax.barh(y, [bd.loc[a, "cohens_d"] if a in bd.index else 0.0 for a in axes_names], height=h, color=PALETTE["purple"], label="BD (GSE333974)")
    ax.barh(y + h, [scz.loc[a, "cohens_d"] if a in scz.index else 0.0 for a in axes_names], height=h, color=PALETTE["teal"], label="SCZ (GSE307403)")
    ax.axvline(0, color="#333", lw=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels(axes_names, fontsize=8.5)
    ax.set_xlabel("Donor-Level 1-Hop Spatial Coupling Shift (Cohen's d)")
    ax.set_title("Fig 3. 082AvD v6: Visium Spatial Coupling (MDD / BD / SCZ)")
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, edgecolor="#DDD", fontsize=8, loc="upper left")
    fig.tight_layout()
    out = FIG_DIR / "Fig3_082AvD_v6_Visium_Spatial.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig4_082AvE_mvmr_polarity():
    mvmr = pd.read_csv(RES_DIR / "082AvE_v8_mvmr_weak_iv_audit.csv")
    sig = mvmr[(mvmr["FDR_MVMR"] < 0.05) & (mvmr["cond_F_pass_ge10"])].sort_values("p_MVMR")
    sig = sig.drop_duplicates(subset=["exposure", "outcome"], keep="first").sort_values("b_MVMR")
    labels = [f"{r['exposure']} -> {r['outcome'].replace('MDD', 'S')}" for _, r in sig.iterrows()]
    fig, ax = plt.subplots(figsize=(7.6, 4.9), dpi=300)
    colors = [PALETTE["coral"] if v > 0 else PALETTE["teal"] for v in sig["b_MVMR"]]
    ax.errorbar(
        sig["b_MVMR"], np.arange(len(sig)),
        xerr=1.96 * sig["se_MVMR"], fmt="none", ecolor="#555", elinewidth=1.2, capsize=3.0
    )
    ax.scatter(sig["b_MVMR"], np.arange(len(sig)), c=colors, s=60, zorder=3)
    for idx, (_, r) in enumerate(sig.iterrows()):
        ax.text(r["b_MVMR"] + (1.96 * r["se_MVMR"]) + 0.04, idx,
                f"b={r['b_MVMR']:+.2f} (FDR={r['FDR_MVMR']:.3g})", va="center", fontsize=7.5, color="#222")
    ax.axvline(0, color="#333", lw=0.9, ls="--")
    ax.set_yticks(np.arange(len(sig)))
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.set_xlim(-0.85, 1.78)
    ax.set_xlabel("MVMR Causal Effect Size (beta ± 95% CI, F_cond >= 10)")
    ax.set_title("Fig 4. 082AvE v8: Distinct MVMR Metabolic-to-Symptom Effects")
    fig.tight_layout()
    out = FIG_DIR / "Fig4_082AvE_v8_MVMR_Polarity.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig5_082AvF_lps_lockdown():
    lps = pd.read_csv(RES_DIR / "082AvF_v6_lps_lockdown_audit.csv")
    lps = lps.sort_values("beta_Dx_x_LPS")
    y = np.arange(len(lps))
    fig, ax = plt.subplots(figsize=(7.6, 4.9), dpi=300)
    colors = [PALETTE["coral"] if f < 0.05 else PALETTE["slate"] for f in lps["FDR_Dx_x_LPS"]]
    bars = ax.barh(y, lps["beta_Dx_x_LPS"], color=colors, height=0.65)
    ax.axvline(0, color="#333", lw=0.9)
    for b, (_, r) in zip(bars, lps.iterrows()):
        star = "***" if r["FDR_Dx_x_LPS"] < 0.001 else ("**" if r["FDR_Dx_x_LPS"] < 0.01 else ("*" if r["FDR_Dx_x_LPS"] < 0.05 else ""))
        xpos = b.get_width() + 0.015 if b.get_width() >= 0 else b.get_width() - 0.10
        ax.text(xpos, b.get_y() + b.get_height() / 2, f"{r['beta_Dx_x_LPS']:+.2f}{star}", va="center", fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(lps["module"], fontsize=8.4)
    ax.set_xlim(-0.22, 0.65)
    ax.set_xlabel("Ex Vivo LPS Interaction (beta Dx x LPS, GSE19738 n=65 pairs)")
    ax.set_title("Fig 5. 082AvF v6: Peripheral Bioenergetic Lockdown Under LPS")
    fig.tight_layout()
    out = FIG_DIR / "Fig5_082AvF_v6_LPS_Lockdown.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig6_082AvG_repurposing_faers():
    faers = pd.read_csv(RES_DIR / "082AvG_v5_live_openfda_true_ps_audit.csv")
    faers = faers.sort_values("True_PS_NeuroPsych_Rate")
    fig, ax = plt.subplots(figsize=(7.6, 4.9), dpi=300)
    y = np.arange(len(faers))
    rates = faers["True_PS_NeuroPsych_Rate"].to_numpy() * 100.0
    colors = [
        PALETTE["coral"] if r >= 30 else (PALETTE["gold"] if r >= 15 else PALETTE["green"])
        for r in rates
    ]
    bars = ax.barh(y, rates, color=colors, height=0.62)
    for b, (_, r) in zip(bars, faers.iterrows()):
        ax.text(
            b.get_width() + 0.8, b.get_y() + b.get_height() / 2,
            f"{r['True_PS_NeuroPsych_Rate']*100:.1f}% ({int(r['True_PS_NeuroPsych_Reports'])}/{int(r['True_PS_Reports'])} True-PS)",
            va="center", fontsize=8
        )
    ax.set_yticks(y)
    ax.set_yticklabels(faers["Compound"], fontsize=8.8)
    ax.set_xlim(0, 60)
    ax.set_xlabel("Live OpenFDA FAERS True-PS NeuroPsych / Weight AE Rate (%)")
    ax.set_title("Fig 6. 082AvG v5: Live OpenFDA FAERS True-PS Audit (n=206)")
    fig.tight_layout()
    out = FIG_DIR / "Fig6_082AvG_v5_Live_FAERS_TruePS.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def stitch_contact_sheet(paths):
    imgs = [Image.open(p) for p in paths]
    tw, th = 1140, 735
    resized = [im.resize((tw, th), Image.Resampling.LANCZOS) for im in imgs]
    pad = 24
    cols, rows = 2, 3
    sheet = Image.new("RGB", (cols * tw + (cols + 1) * pad, rows * th + (rows + 1) * pad), "white")
    for idx, im in enumerate(resized):
        r, c = divmod(idx, cols)
        sheet.paste(im, (pad + c * (tw + pad), pad + r * (th + pad)))
    out = FIG_DIR / "Study_082A_vNext_Contact_Sheet.png"
    sheet.save(out)
    print(f"Contact sheet saved -> {out.resolve()}")
    return out


if __name__ == "__main__":
    ensure_fig_dir()
    p1 = fig1_082AvB_coloc()
    p2 = fig2_082AvC_snrna_vs_bulk()
    p3 = fig3_082AvD_spatial()
    p4 = fig4_082AvE_mvmr_polarity()
    p5 = fig5_082AvF_lps_lockdown()
    p6 = fig6_082AvG_repurposing_faers()
    stitch_contact_sheet([p1, p2, p3, p4, p5, p6])
    print("All 6 figures + contact sheet regenerated cleanly.")
