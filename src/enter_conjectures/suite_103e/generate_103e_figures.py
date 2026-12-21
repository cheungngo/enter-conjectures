#!/usr/bin/env python3
"""Generate 7 publication-grade 300-DPI figures (1 per Study 103E vNext arm) + stitched contact sheet."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

import os

_REPO_ROOT = Path(__file__).resolve().parents[3]
RES = Path(os.environ.get("EC2026_103E_RESULTS_DIR", str(_REPO_ROOT / "results" / "103E")))
FIG = Path(os.environ.get("EC2026_103E_FIGURES_DIR", str(RES / "figures")))


def ensure_fig_dir() -> Path:
    FIG.mkdir(parents=True, exist_ok=True)
    return FIG

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

PAL = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "slate": "#5C6B73",
    "amber": "#E69F00",
    "crimson": "#B2182B",
    "mint": "#2CA25F",
    "purple": "#7570B3",
}


def fig_A() -> Path:
    df = pd.read_csv(RES / "103EvA_v9/103EvA_v9_primary_prior_sensitivity_loto.csv")
    top = df.sort_values("PP_H4_p12_1e5", ascending=True).tail(10)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=300)
    y = np.arange(len(top))
    h = 0.26
    ax1.barh(y - h, top["PP_H4_p12_1e6"], height=h, color=PAL["slate"], label="p12 = 1e-6 (Strict)")
    ax1.barh(y, top["PP_H4_p12_1e5"], height=h, color=PAL["navy"], label="p12 = 1e-5 (Default)")
    ax1.barh(y + h, top["PP_H4_p12_5e5"], height=h, color=PAL["teal"], label="p12 = 5e-5 (Liberal)")
    ax1.axvline(0.70, color=PAL["crimson"], ls="--", lw=1.2, label="H1 Gate (PP.H4 >= 0.70)")
    ax1.set_yticks(y)
    ax1.set_yticklabels(top["gene"])
    ax1.set_xlabel("Posterior Probability of Shared Causal Signal (PP.H4)")
    ax1.set_title("A. Multi-Prior Colocalization Sensitivity (Top 10)")
    ax1.set_xlim(0, 0.98)
    ax1.legend(frameon=False, fontsize=8, loc="lower right")

    acat_log = -np.log10(np.clip(top["acat_full_q"].fillna(1.0).values, 1e-30, 1.0))
    colors = [PAL["coral"] if q < 0.05 else PAL["slate"] for q in top["acat_full_q"].fillna(1.0)]
    ax2.barh(y, acat_log, color=colors, height=0.6)
    ax2.axvline(-np.log10(0.05), color=PAL["crimson"], ls="--", lw=1.2, label="FDR q = 0.05")
    ax2.set_yticks(y)
    ax2.set_yticklabels(top["gene"])
    ax2.set_xlabel("-log10(Multitissue ACAT FDR q)")
    ax2.set_title("B. Multitissue ACAT Significance (114 Pairs)")
    ax2.legend(frameon=False, fontsize=8, loc="lower right")

    fig.suptitle("Study 103EvA v9.0: 19-Target cis-MR Prior Sensitivity & Multitissue ACAT (BAR_INCREMENT=0)", y=0.98, fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG / "fig_103EvA_v9_prior_sensitivity_acat.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig_B() -> Path:
    df = pd.read_csv(RES / "103EvB_v4/103EvB_v4_bulk_rnaseq_pde4_dominance.csv")
    df = df.set_index("gene").loc[["PDE4A", "PDE4B", "PDE4C", "PDE4D"]].reset_index()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5), dpi=300)
    x = np.arange(len(df))
    w = 0.26
    ax1.bar(x - w, df["median_CPM_HC"], width=w, color=PAL["slate"], label="Healthy Control")
    ax1.bar(x, df["median_CPM_AD_NL"], width=w, color=PAL["teal"], label="AD Non-Lesional")
    ax1.bar(x + w, df["median_CPM_AD_LS"], width=w, color=PAL["coral"], label="AD Lesional")
    ax1.set_xticks(x)
    ax1.set_xticklabels(df["gene"])
    ax1.set_ylabel("Median Expression (CPM, GSE121212)")
    ax1.set_title("A. Bulk RNA-seq PDE4 Paralog Abundance (385.8x PDE4B/4C)")
    ax1.legend(frameon=False, fontsize=8.5)

    cols = [PAL["coral"] if p < 0.05 else PAL["slate"] for p in df["p_mwu_LS_vs_HC"]]
    ax2.bar(x, df["lfc_log2CPM_LS_vs_HC"], color=cols, width=0.52)
    ax2.axhline(0, color="black", lw=0.8)
    for i, r in df.iterrows():
        ax2.text(i, r["lfc_log2CPM_LS_vs_HC"] + (0.04 if r["lfc_log2CPM_LS_vs_HC"] >= 0 else -0.13),
                 f"LFC={r['lfc_log2CPM_LS_vs_HC']:+.2f}\np={r['p_mwu_LS_vs_HC']:.1e}", ha="center", fontsize=8)
    ax2.set_xticks(x)
    ax2.set_xticklabels(df["gene"])
    ax2.set_ylabel("log2 Fold Change (AD Lesional vs HC)")
    ax2.set_ylim(-0.25, 1.05)
    ax2.set_title("B. AD Lesional Induction (PDE4B Dominant; PDE4C Null)")

    fig.suptitle("Study 103EvB v4.0: Tension-1 Forensic Audit — PDE4B Dominance & 206792_x_at (CIST1///PDE4C) Artifact", y=0.98, fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = FIG / "fig_103EvB_v4_pde4_forensic_dominance.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig_C() -> Path:
    df_att = pd.read_csv(RES / "103EvC_v7/103EvC_v7_visium_immune_attenuation.csv")
    df_perm = pd.read_csv(RES / "103EvC_v7/103EvC_v7_cis_chi2_perm10k_lolo.csv").sort_values("obs_mean_chi2", ascending=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8), dpi=300)

    short_pairs = [p.replace("__x__", " x ").replace("_", " ") for p in df_att["pair"]]
    y1 = np.arange(len(df_att))
    ax1.barh(y1 - 0.18, df_att["raw_logcp10k"], height=0.34, color=PAL["navy"], label="Raw logCP10k")
    ax1.barh(y1 + 0.18, df_att["immune_burden_residualized"], height=0.34, color=PAL["coral"], label="Immune-Burden Residualized")
    ax1.axvline(0, color="black", lw=0.8)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(short_pairs, fontsize=8)
    ax1.set_xlabel("DL Excess Moran's I (AD Lesional, k=6)")
    ax1.set_title("A. Visium Spatial Attenuation Under Immune Deconvolution")
    ax1.legend(frameon=False, fontsize=8, loc="lower left")

    y2 = np.arange(len(df_perm))
    ax2.barh(y2 - 0.18, df_perm["obs_mean_chi2"], height=0.34, color=PAL["teal"], label="All Autosomes")
    ax2.barh(y2 + 0.18, df_perm["mean_chi2_no_chr2_chr5"], height=0.34, color=PAL["amber"], label="LOLO (No 5q31 & 2q12)")
    ax2.axvline(1.0, color="gray", ls="--", lw=1)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(df_perm["compartment_geneset"], fontsize=8.5)
    ax2.set_xlabel("Compartment Mean GWAS cis-Chi2")
    ax2.set_title("B. Germline cis-Chi2 Perm10k & LOLO")
    ax2.legend(frameon=False, fontsize=8)

    fig.suptitle("Study 103EvC v7.0: Visium Spatial Attenuation & Germline-vs-Somatic Compartment Audit (CRLF2 PAR1 Resolved)", y=0.98, fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = FIG / "fig_103EvC_v7_visium_cis_chi2.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig_D() -> Path:
    df_m = pd.read_csv(RES / "103EvD_v10/103EvD_v10_cross_cohort_dl_meta.csv")
    df_eq = pd.read_csv(RES / "103EvD_v10/103EvD_v10_skin_eqtl_coloc_prior_sens.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    y1 = np.arange(len(df_m))
    cols = [PAL["coral"] if b > 0 else PAL["teal"] for b in df_m["beta_dl"]]
    ax1.barh(y1, df_m["beta_dl"], xerr=1.96 * df_m["se_dl"], color=cols, height=0.55, capsize=3)
    ax1.axvline(0, color="black", lw=0.8)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(df_m["feature"])
    ax1.set_xlabel("DerSimonian-Laird Pooled Effect (AD LS vs HC, +/-95% CI)")
    ax1.set_title("A. Cross-Cohort Barrier, AMP & cAMP Meta-Effects")

    labels = [f"{r['gene']}\n({r['label'].replace('GTEx_Skin_', '')})" for _, r in df_eq.iterrows()]
    y2 = np.arange(len(df_eq))
    ax2.barh(y2 - 0.18, df_eq["PP_H3"], height=0.34, color=PAL["crimson"], label="PP.H3 (Distinct Signals)")
    ax2.barh(y2 + 0.18, df_eq["PP_H4_1e5"], height=0.34, color=PAL["navy"], label="PP.H4 (Shared Causal, p12=1e-5)")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(labels, fontsize=8)
    ax2.set_xlim(0, 1.05)
    ax2.set_xlabel("Bayesian Colocalization Posterior Probability")
    ax2.set_title("B. Chr11q13.1 Skin eQTL Colocalization")
    ax2.legend(frameon=False, fontsize=8)

    fig.suptitle("Study 103EvD v10.0: Barrier/cAMP Cross-Cohort Meta-Analysis & Chr11q13.1 Skin eQTL Audit", y=0.98, fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = FIG / "fig_103EvD_v10_meta_chr11q13.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig_E() -> Path:
    df_inf = pd.read_csv(RES / "103EvE_v5/103EvE_v5_deconvolution_dl_meta.csv")
    df_bt = pd.read_csv(RES / "103EvE_v5/103EvE_v5_biopsy_vs_tapestrip_audit.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.7), dpi=300)

    pairs = [f"{r['axis_x']} vs\n{r['axis_y']}" for _, r in df_inf.iterrows()]
    y1 = np.arange(len(df_inf))
    ax1.barh(y1 - 0.18, df_inf["raw_rho_re"], height=0.34, color=PAL["navy"], label="Raw Bulk DL Meta rho")
    ax1.barh(y1 + 0.18, df_inf["nnls_adj_rho_re"], height=0.34, color=PAL["coral"], label="NNLS-Deconvolved DL Meta rho")
    ax1.axvline(0, color="black", lw=0.8)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(pairs, fontsize=8)
    ax1.set_xlabel("Pooled Spearman rho (Fisher-z DL Random Effects)")
    ax1.set_title("A. Bulk Infiltrate Confounding Collapse (0/7 Survive q<0.05)")
    ax1.legend(frameon=False, fontsize=8)

    ax2.hist(df_bt["spearman_rho"].dropna(), bins=14, color=PAL["teal"], edgecolor="white", alpha=0.88)
    ax2.axvline(0, color=PAL["crimson"], ls="--", lw=1.3, label="Zero / Polarity Inversion")
    med = df_bt["spearman_rho"].median()
    ax2.axvline(med, color=PAL["navy"], ls="-", lw=1.4, label=f"Median rho = {med:.3f}")
    ax2.set_xlabel("Intra-Patient Biopsy vs Tape-Strip Spearman rho (56 Genes)")
    ax2.set_ylabel("Gene Count")
    ax2.set_title("B. Biopsy-vs-TapeStrip Concordance (22/56 Inverted)")
    ax2.legend(frameon=False, fontsize=8.5)

    fig.suptitle("Study 103EvE v5.0: NNLS Deconvolution Meta-Analysis & Biopsy-vs-TapeStrip Polarity Audit", y=0.98, fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = FIG / "fig_103EvE_v5_deconvolution_tapestrip.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig_F() -> Path:
    df_inf = pd.read_csv(RES / "103EvF_v4/103EvF_v4_gse152084_lambda_gc_audit.csv")
    df_ax = pd.read_csv(RES / "103EvF_v4/103EvF_v4_axis_scar_uvb_summary.csv")
    df_ax = df_ax[df_ax["axis"] != "BACKGROUND"].copy()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    x = np.arange(len(df_inf))
    w = 0.34
    ax1.bar(x - w/2, df_inf["lambda_gc_unadjusted"], width=w, color=PAL["crimson"], label="Unadjusted EWAS")
    ax1.bar(x + w/2, df_inf["lambda_gc_bg_pc_adjusted"], width=w, color=PAL["teal"], label="BG-PC Deconvolved")
    ax1.axhline(1.0, color="gray", ls="--", lw=1.0, label="Null lambda_GC = 1.0")
    for i, r in df_inf.iterrows():
        ax1.text(i - w/2, r["lambda_gc_unadjusted"] + 0.5, f"{r['lambda_gc_unadjusted']:.2f}", ha="center", fontsize=8.5, fontweight="bold")
        ax1.text(i + w/2, r["lambda_gc_bg_pc_adjusted"] + 0.5, f"{r['lambda_gc_bg_pc_adjusted']:.2f}", ha="center", fontsize=8.5, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(["AD vs HC\n(GSE152084 PBMC)", "Serum IgE\n(GSE152084 PBMC)"])
    ax1.set_ylabel("Genomic Inflation Factor (lambda_GC)")
    ax1.set_ylim(0, 25.0)
    ax1.set_title("A. PBMC EWAS Inflation Collapse (-94.8% Excess)")
    ax1.legend(frameon=False, fontsize=8)

    y2 = np.arange(len(df_ax))
    ax2.barh(y2 - 0.18, df_ax["n_uvb_reversed"], height=0.34, color=PAL["mint"], label="NB-UVB Reversed CpGs")
    ax2.barh(y2 + 0.18, df_ax["n_uvb_refractory"], height=0.34, color=PAL["coral"], label="NB-UVB Refractory Scars")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(df_ax["axis"], fontsize=8.5)
    ax2.set_xlabel("CpG Count in Stratum Axes (GSE63315)")
    ax2.set_title("B. NB-UVB Epigenetic Reversal vs Refractory Scars")
    ax2.legend(frameon=False, fontsize=8)

    fig.suptitle("Study 103EvF v4.0: Epigenetic Inflation Audit (lambda_GC) & NB-UVB Axis Reversal", y=0.98, fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = FIG / "fig_103EvF_v4_lambda_gc_uvb.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig_G() -> Path:
    df_ps = pd.read_csv(RES / "103EvG_v4/103EvG_v4_openfda_true_ps_element_audit.csv")
    df_deff = pd.read_csv(RES / "103EvG_v4/103EvG_v4_brainspan_deff_donor_sensitivity.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8), dpi=300)

    drugs = ["MONTELUKAST", "FLUTICASONE", "CETIRIZINE", "DUPILUMAB"]
    ped_vals = [float(df_ps[(df_ps["drug"] == d) & (df_ps["age_stratum"] == "PED_0_17")]["true_ps_np_share_pct"].iloc[0]) for d in drugs]
    adu_vals = [float(df_ps[(df_ps["drug"] == d) & (df_ps["age_stratum"] == "ADULT_18_64")]["true_ps_np_share_pct"].iloc[0]) for d in drugs]
    x = np.arange(len(drugs))
    w = 0.34
    ax1.bar(x - w/2, ped_vals, width=w, color=PAL["crimson"], label="Pediatric (0-17y) True-PS")
    ax1.bar(x + w/2, adu_vals, width=w, color=PAL["navy"], label="Adult (18-64y) True-PS")
    for i, (pv, av) in enumerate(zip(ped_vals, adu_vals)):
        ax1.text(i - w/2, pv + 1.5, f"{pv:.1f}%", ha="center", fontsize=8.5, fontweight="bold")
        ax1.text(i + w/2, av + 1.5, f"{av:.1f}%", ha="center", fontsize=8.5)
    ax1.set_xticks(x)
    ax1.set_xticklabels(drugs, fontsize=9)
    ax1.set_ylabel("Neuropsychiatric AE Share Among True-PS (%)")
    ax1.set_ylim(0, 72)
    ax1.set_title("A. Live OpenFDA Element-Wise True-PS Audit (9.46x Ped/Adult)")
    ax1.legend(frameon=False, fontsize=8.5)

    for circ, grp in df_deff.groupby("circuit"):
        ax2.plot(grp["icc"], -np.log10(np.clip(grp["gpr17_p_deff_adj"], 1e-20, 1.0)),
                 marker="o", lw=1.8, label=circ)
    ax2.axhline(-np.log10(0.05), color=PAL["crimson"], ls="--", lw=1.2, label="p = 0.05")
    ax2.set_xlabel("Assumed Intra-Donor Correlation (ICC) for BrainSpan DEFF")
    ax2.set_ylabel("DEFF-Adjusted -log10(p) for Pediatric GPR17")
    ax2.set_title("B. BrainSpan Donor-Pseudoreplication Sensitivity")
    ax2.legend(frameon=False, fontsize=7.5, loc="upper right")

    fig.suptitle("Study 103EvG v4.0: Live OpenFDA True-PS Audit & BrainSpan Donor-DEFF Sensitivity", y=0.98, fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    out = FIG / "fig_103EvG_v4_faers_true_ps_brainspan_deff.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_contact_sheet(paths: list[Path]) -> Path:
    imgs = [Image.open(p).convert("RGB") for p in paths]
    tw, th = 900, 380
    cols = 2
    rows = (len(imgs) + 1) // 2
    sheet = Image.new("RGB", (cols * tw + 30, rows * th + 30), "white")
    for idx, im in enumerate(imgs):
        r, c = divmod(idx, cols)
        im_r = im.resize((tw - 10, th - 10), Image.Resampling.LANCZOS)
        sheet.paste(im_r, (15 + c * tw, 15 + r * th))
    out = FIG / "study_103E_vNext_figures_contact_sheet.png"
    sheet.save(out)
    return out


if __name__ == "__main__":
    ensure_fig_dir()
    paths = [fig_A(), fig_B(), fig_C(), fig_D(), fig_E(), fig_F(), fig_G()]
    cs = make_contact_sheet(paths)
    print("Generated 7 figures + contact sheet:", cs.resolve())
