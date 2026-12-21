#!/usr/bin/env python3
"""Generate 5 publication-grade 300-DPI figures + stitched contact sheet for Study 105A vNext."""
from __future__ import annotations

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

_REPO_ROOT = Path(__file__).resolve().parents[3]
RES_DIR = Path(os.environ.get("STUDY_105A_OUT_DIR", str(_REPO_ROOT / "results" / "105A")))
CACHE_DIR = Path(os.environ.get("STUDY_105A_CACHE_DIR", str(_REPO_ROOT / "data" / "105A_cache")))
FIG_DIR = Path(os.environ.get("STUDY_105A_FIG_DIR", str(RES_DIR / "figures")))
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def make_fig1():
    df_logo = pd.read_csv(RES_DIR / "105AvA_v7_LOGO_and_conditional_enrichment.csv")
    df_ortho = pd.read_csv(RES_DIR / "105AvA_v7_cross_trait_spatial_orthogonality.csv")
    df_r2 = pd.read_csv(RES_DIR / "105AvA_v7_MERFISH_intrinsic_vs_niche_R2.csv")

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=300)

    # Panel A: Tier1_Polygenic bifurcation (t_competitive)
    focus = df_logo[df_logo["annotation"].isin([
        "Microglial_Chemotaxis_Barrier", "CGR_LTP_TrkB_mTOR_Core", "Astrocytic_Glu_Redox_Coupling"
    ])].copy()
    piv = focus.pivot(index="trait", columns="annotation", values="t_competitive").reindex(
        ["AD_Bellenguez", "BIP_2025", "SCZ_PGC3", "MDD_2025", "CDG_2025"]
    )
    x = np.arange(len(piv))
    w = 0.25
    colors = ["#0F766E", "#1D4ED8", "#94A3B8"]
    labels = ["Microglial Chemotaxis", "CGR LTP/TrkB/mTOR", "Astrocytic Glu-Redox"]
    for i, (col, c, lbl) in enumerate(zip(
        ["Microglial_Chemotaxis_Barrier", "CGR_LTP_TrkB_mTOR_Core", "Astrocytic_Glu_Redox_Coupling"], colors, labels
    )):
        axes[0].bar(x + (i - 1) * w, piv[col].values, width=w, color=c, label=lbl, edgecolor="white")
    axes[0].axhline(0, color="#475569", lw=0.8)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(["AD", "BIP", "SCZ", "MDD", "CDG"], fontsize=9.5, fontweight="bold")
    axes[0].set_ylabel("Competitive Enrichment t-statistic", fontsize=10)
    axes[0].set_title("A. Polygenic Bifurcation (AD vs Psych)", fontsize=11, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=8, loc="upper right")

    # Panel B: Spatial orthogonality off-diagonal pairs
    off = df_ortho[df_ortho["pair_class"].isin(["AD_vs_Psych", "Psych_vs_Psych"])].copy()
    off["pair_lbl"] = off["trait_1"].str.replace("_Bellenguez", "").str.replace("_PGC3", "").str.replace("_2025", "") + " vs " + \
                      off["trait_2"].str.replace("_Bellenguez", "").str.replace("_PGC3", "").str.replace("_2025", "")
    off = off.sort_values("mean_spatial_rho")
    bar_c = ["#DC2626" if c == "AD_vs_Psych" else "#2563EB" for c in off["pair_class"]]
    axes[1].barh(off["pair_lbl"], off["mean_spatial_rho"], color=bar_c, edgecolor="white")
    axes[1].axvline(0, color="#334155", lw=0.9)
    axes[1].set_xlabel("Mean Donor Spatial Spearman rho", fontsize=10)
    axes[1].set_title("B. MTG Visium Spatial Orthogonality", fontsize=11, fontweight="bold")

    # Panel C: MERFISH k=0 vs k=18 intrinsic R2
    y = np.arange(len(df_r2))
    axes[2].barh(y - 0.18, df_r2["R2_cell_intrinsic_k0"], height=0.34, color="#0F766E", label="k=0 (Cell-Intrinsic)")
    axes[2].barh(y + 0.18, df_r2["R2_cell_intrinsic_k18"], height=0.34, color="#93C5FD", label="k=18 (Smoothed)")
    axes[2].set_yticks(y)
    axes[2].set_yticklabels(df_r2["trait"].str.replace("_Bellenguez", "").str.replace("_PGC3", "").str.replace("_2025", ""), fontweight="bold")
    axes[2].set_xlabel("Variance Explained (R^2)", fontsize=10)
    axes[2].set_title("C. MERFISH k=0 vs k=18 Intrinsic R^2", fontsize=11, fontweight="bold")
    axes[2].legend(frameon=False, fontsize=8.5, loc="lower right")

    fig.suptitle("Study 105AvA v7.0 — Cross-Disorder Spatial Heritability & Orthogonality (ENTER-SIS 4.4)", fontsize=13, fontweight="bold", y=1.01)
    plt.tight_layout()
    out = FIG_DIR / "fig1_105AvA_v7_heritability_orthogonality.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig2():
    df_omni = pd.read_csv(RES_DIR / "105AvB_v5_pooled_157donor_psychiatric_omnibus.csv")
    df_meta = pd.read_csv(RES_DIR / "105AvB_v5_shared_ctrl_corrected_meta.csv")

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2), dpi=300)

    k18 = df_omni[df_omni["scale"] == "k18_MesoNiche"].sort_values("t_omnibus_ols")
    short_names = [p.replace("GENE_", "").replace("__vs__", " vs ").replace("_", " ") for p in k18["pair"]]
    colors = ["#DC2626" if p < 0.05 else "#64748B" for p in k18["p_omnibus_ols"]]
    axes[0].barh(short_names, k18["t_omnibus_ols"], color=colors, edgecolor="white")
    axes[0].axvline(0, color="#334155", lw=0.9)
    axes[0].axvline(-1.96, color="#DC2626", lw=0.8, ls="--", alpha=0.6)
    axes[0].set_xlabel("Pooled 157-Donor Psychiatric Omnibus t-statistic (k=18)", fontsize=10)
    axes[0].set_title("A. Live k=18 Meso-Niche Spatial Uncoupling", fontsize=11, fontweight="bold")
    axes[0].tick_params(axis="y", labelsize=8.5)

    # Panel B: Kost/Strube shared-control-corrected vs naive Z
    top_meta = df_meta.dropna(subset=["Z_corr_equal", "Z_naive_equal"]).head(12)
    axes[1].scatter(top_meta["Z_naive_equal"], top_meta["Z_corr_equal"], s=65, color="#1D4ED8", alpha=0.85, edgecolor="white")
    lims = [min(top_meta["Z_naive_equal"].min(), top_meta["Z_corr_equal"].min()) - 0.3,
            max(top_meta["Z_naive_equal"].max(), top_meta["Z_corr_equal"].max()) + 0.3]
    axes[1].plot(lims, lims, "--", color="#94A3B8", lw=1.0, label="Identity (No Inflation)")
    axes[1].set_xlabel("Naive Stouffer Z (Ignores Shared Controls)", fontsize=10)
    axes[1].set_ylabel("Kost/Strube Shared-Control-Corrected Z", fontsize=10)
    axes[1].set_title("B. Shared-Control Meta-Z Inflation Audit", fontsize=11, fontweight="bold")
    axes[1].legend(frameon=False, fontsize=8.5)

    fig.suptitle("Study 105AvB v5.0 — Live 157-Donor Psychiatric dlPFC Visium Spatial Uncoupling", fontsize=13, fontweight="bold", y=1.01)
    plt.tight_layout()
    out = FIG_DIR / "fig2_105AvB_v5_visium_uncoupling.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig3():
    df_coloc = pd.read_csv(RES_DIR / "105AvC_v6_celltype_coloc_SMR_LD_HEIDI.csv")
    df_homer = pd.read_csv(RES_DIR / "105AvC_v6_HOMER1_antagonistic_pleiotropy.csv")

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2), dpi=300)

    top_c = df_coloc.sort_values("PP_H4_shared", ascending=False).head(10).copy()
    top_c["lbl"] = top_c["gene"] + " (" + top_c["cell_type"].str[:4] + " | " + top_c["trait"].str.replace("_PGC3", "").str.replace("_2025", "").str.replace("_Bellenguez", "") + ")"
    top_c = top_c.iloc[::-1]
    c_map = {"PASS_PLEIOTROPY_UNLIKELY": "#0F766E", "FAIL_LD_LINKAGE": "#DC2626"}
    cols = [c_map.get(s, "#94A3B8") for s in top_c["heidi_status"]]
    axes[0].barh(top_c["lbl"], top_c["PP_H4_shared"], color=cols, edgecolor="white")
    axes[0].axvline(0.5, color="#475569", lw=0.9, ls="--")
    axes[0].set_xlabel("Bayesian Colocalization PP.H4", fontsize=10)
    axes[0].set_title("A. Top Cell-Type cis-eQTL Colocalizations & LD-HEIDI", fontsize=11, fontweight="bold")
    axes[0].tick_params(axis="y", labelsize=8.5)

    # Panel B: HOMER1 Excitatory Antagonistic Pleiotropy
    homer_ex = df_coloc[(df_coloc["gene"] == "HOMER1") & (df_coloc["cell_type"] == "Excitatory")].dropna(subset=["b_SMR"])
    homer_ex = homer_ex.sort_values("b_SMR")
    hc = ["#DC2626" if b > 0 else "#2563EB" for b in homer_ex["b_SMR"]]
    axes[1].barh(homer_ex["trait"], homer_ex["b_SMR"], xerr=1.96 * homer_ex["se_SMR"], color=hc, capsize=4, edgecolor="white")
    axes[1].axvline(0, color="#334155", lw=0.9)
    axes[1].set_xlabel("Excitatory HOMER1 SMR Effect (b_SMR +/- 95% CI)", fontsize=10)
    scz_mdd = df_homer[(df_homer["trait_1"] == "SCZ_PGC3") & (df_homer["trait_2"] == "MDD_2025")].iloc[0]
    axes[1].set_title(f"B. HOMER1 Antagonistic Pleiotropy (SCZ vs MDD Z={scz_mdd['Z_diff']:+.2f})", fontsize=11, fontweight="bold")

    fig.suptitle("Study 105AvC v6.0 — Cell-Type cis-eQTL Causal Anchoring & LD-HEIDI Governance", fontsize=13, fontweight="bold", y=1.01)
    plt.tight_layout()
    out = FIG_DIR / "fig3_105AvC_v6_causal_anchoring_homer1.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig4():
    df_head = pd.read_csv(RES_DIR / "105AvD_v7_headline_robustness_and_tiers.csv")
    df_med = pd.read_csv(CACHE_DIR / "105AvD_v6_L5IT_CGR_mediation.csv")

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.0), dpi=300)

    df_h = df_head.copy()
    df_h["neglog10_ols"] = -np.log10(df_h["p_ols"].clip(lower=1e-12))
    df_h["neglog10_loo"] = -np.log10(df_h["max_p_LOO"].clip(lower=1e-12))
    y = np.arange(len(df_h))
    axes[0].barh(y - 0.18, df_h["neglog10_ols"], height=0.34, color="#0F766E", label="OLS -log10(p)")
    axes[0].barh(y + 0.18, df_h["neglog10_loo"], height=0.34, color="#F59E0B", label="Worst-Donor LOO -log10(p)")
    axes[0].axvline(-np.log10(0.05), color="#DC2626", lw=0.9, ls="--", label="p = 0.05")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(df_h["headline_model"], fontsize=8.8)
    axes[0].set_xlabel("-log10(p-value)", fontsize=10)
    axes[0].set_title("A. Headline Robustness vs Worst-Donor LOO", fontsize=11, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=8)

    # Panel B: L5 IT CGR -> (L5-L4) mediation proportion
    med_lbls = [p.split("->")[1].strip() for p in df_med["pathway"]]
    axes[1].bar(med_lbls, df_med["prop_mediated"] * 100.0, color=["#1D4ED8", "#0F766E", "#94A3B8"], edgecolor="white", width=0.55)
    for i, val in enumerate(df_med["prop_mediated"] * 100.0):
        axes[1].text(i, val + 1.5, f"{val:.1f}%", ha="center", fontsize=9.5, fontweight="bold")
    axes[1].set_ylabel("Proportion of L5 IT CGR -> (L5-L4) Mediated (%)", fontsize=9.5)
    axes[1].set_ylim(0, 72)
    axes[1].set_title("B. Epigenomic-to-Spatial Mediation (27 SEA-AD Donors)", fontsize=11, fontweight="bold")

    fig.suptitle("Study 105AvD v7.0 — MERFISH, Quantitative Neuropathology & snATAC-seq Bridge", fontsize=13, fontweight="bold", y=1.01)
    plt.tight_layout()
    out = FIG_DIR / "fig4_105AvD_v7_merfish_snatac_bridge.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig5():
    df_stab = pd.read_csv(RES_DIR / "105AvE_v7_transdiagnostic_stability_matrix.csv")
    df_faers = pd.read_csv(RES_DIR / "105AvE_v7_openfda_faers_true_ps_audit.csv")

    fig, axes = plt.subplots(1, 2, figsize=(15.0, 5.2), dpi=300)

    # Panel A: Cross-cohort Microarray vs RNA-seq Minimax scatter
    cc = df_stab.dropna(subset=["TransDiag_Minimax", "RNAseq_TransDiag_Minimax"])
    rep = cc[cc["CrossCohort_Pass"].astype(bool)]
    non = cc[~cc["CrossCohort_Pass"].astype(bool)]
    axes[0].scatter(non["TransDiag_Minimax"], non["RNAseq_TransDiag_Minimax"], s=28, color="#94A3B8", alpha=0.65, label="Non-Replicated")
    axes[0].scatter(rep["TransDiag_Minimax"], rep["RNAseq_TransDiag_Minimax"], s=65, color="#0F766E", edgecolor="white", zorder=5, label="Cross-Cohort Pass (8/8 Mem+Sulf)")
    axes[0].axvline(1.645, color="#475569", lw=0.8, ls="--")
    axes[0].axhline(1.645, color="#475569", lw=0.8, ls="--")
    axes[0].set_xlabel("Gandal 2018 Microarray Trans-Diagnostic Minimax Z", fontsize=10)
    axes[0].set_ylabel("PsychENCODE DER-13 RNA-seq Minimax Z", fontsize=10)
    axes[0].set_title("A. Cross-Cohort Repurposing Concordance (rho = 0.960)", fontsize=11, fontweight="bold")
    axes[0].legend(frameon=False, fontsize=8.5, loc="upper left")

    # Panel B: Live OpenFDA FAERS Element-Wise True-PS CNS Safety Profile
    f = df_faers.copy()
    x = np.arange(len(f))
    w = 0.2
    axes[1].bar(x - 1.5 * w, f["delirium_confusion_pct"], width=w, color="#DC2626", label="Delirium/Confusion")
    axes[1].bar(x - 0.5 * w, f["sedation_somnolence_pct"], width=w, color="#F59E0B", label="Sedation/Somnolence")
    axes[1].bar(x + 0.5 * w, f["suicidal_ideation_pct"], width=w, color="#7C3AED", label="Suicidal/Depression")
    axes[1].bar(x + 1.5 * w, f["metabolic_weight_pct"], width=w, color="#2563EB", label="Metabolic/Weight")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(f["agent"], rotation=30, ha="right", fontsize=9)
    axes[1].set_ylabel("% of True-PS Reports", fontsize=10)
    axes[1].set_title("B. LIVE OpenFDA FAERS Element-Wise True-PS Audit", fontsize=11, fontweight="bold")
    axes[1].legend(frameon=False, fontsize=8, ncol=2)

    fig.suptitle("Study 105AvE v7.0 — Dual-Axis Repurposing Concordance & Live FAERS True-PS Audit", fontsize=13, fontweight="bold", y=1.01)
    plt.tight_layout()
    out = FIG_DIR / "fig5_105AvE_v7_repurposing_faers_audit.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def build_contact_sheet(paths: list[Path]) -> Path:
    imgs = [Image.open(p).convert("RGB") for p in paths]
    target_w = 1200
    resized = []
    for im in imgs:
        h = int(im.height * (target_w / im.width))
        resized.append(im.resize((target_w, h), Image.Resampling.LANCZOS))
    total_h = sum(im.height for im in resized) + 30 * (len(resized) + 1)
    canvas = Image.new("RGB", (target_w + 40, total_h), "white")
    y = 30
    for im in resized:
        canvas.paste(im, (20, y))
        y += im.height + 30
    out = FIG_DIR / "105A_vNext_contact_sheet.png"
    canvas.save(out)
    return out


if __name__ == "__main__":
    p1 = make_fig1()
    p2 = make_fig2()
    p3 = make_fig3()
    p4 = make_fig4()
    p5 = make_fig5()
    cs = build_contact_sheet([p1, p2, p3, p4, p5])
    print("Generated figures:", [str(p.resolve()) for p in [p1, p2, p3, p4, p5, cs]])
