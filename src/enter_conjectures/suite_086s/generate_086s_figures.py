#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Generate 5 publication-grade 300-DPI figures + stitched contact sheet
for Study 086S-EnterTWAS vNext (ENTER-SIS 4.4).
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

RES_DIR = Path(os.environ.get("EC2026_086S_RESULTS_DIR", str(Path(__file__).resolve().parents[3] / "results" / "086S")))
FIG_DIR = Path(os.environ.get("EC2026_086S_FIGURES_DIR", str(RES_DIR / "figures")))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "#FAFBFD",
    "grid.color": "#E2E8F0",
    "grid.linewidth": 0.6,
})

PALETTE = {
    "navy": "#1E3A5F",
    "teal": "#0D9488",
    "amber": "#D97706",
    "crimson": "#DC2626",
    "slate": "#64748B",
    "indigo": "#4F46E5",
    "emerald": "#059669",
}


def fig1_086s_pathways() -> Path:
    df = pd.read_csv(RES_DIR / "086S_v4_pathway_priority_recompute.csv")
    top = df.head(12).iloc[::-1].copy()
    labels = [
        g.replace("REACTOME_", "").replace("GOBP_", "").replace("KEGG_", "").replace("_ALL", "")[:34]
        for g in top["geneset"]
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.2), dpi=300)
    colors = [PALETTE["teal"] if p >= 0.80 else PALETTE["navy"] for p in top["mean_towercut_PIP"]]
    ax1.barh(labels, top["mean_towercut_PIP"], color=colors, edgecolor="white", height=0.72)
    ax1.axvline(0.80, color=PALETTE["crimson"], ls="--", lw=1.1, label="PIP = 0.80 lock")
    ax1.set_xlabel("Mean TowerCut PIP (Tier 1 Core Psychiatric)")
    ax1.set_title("A. Top 12 Ageing Pathways by TowerCut PIP")
    ax1.set_xlim(0, 1.08)
    ax1.grid(axis="x", alpha=0.6)
    ax1.legend(loc="lower right", frameon=True, fontsize=8)

    # Panel B: ACAT -log10(p) vs n_disorders_p05
    df["neglog10_acat"] = -np.log10(np.clip(df["acat_p_v4"].fillna(1.0), 1e-30, 1.0))
    sig = df["acat_fdr_v4"] < 0.05
    ax2.scatter(
        df.loc[~sig, "n_disorders_p05"],
        df.loc[~sig, "neglog10_acat"],
        c=PALETTE["slate"], alpha=0.55, s=42, label="ACAT FDR >= 0.05"
    )
    ax2.scatter(
        df.loc[sig, "n_disorders_p05"],
        df.loc[sig, "neglog10_acat"],
        c=PALETTE["crimson"], edgecolor="white", s=78, zorder=4, label="ACAT FDR < 0.05"
    )
    for _, r in df.loc[sig].iterrows():
        lbl = r["geneset"].replace("REACTOME_", "").replace("KEGG_", "").replace("GOBP_", "").replace("_ALL", "")[:22]
        ax2.annotate(lbl, (r["n_disorders_p05"], r["neglog10_acat"]), xytext=(5, 3), textcoords="offset points", fontsize=7.8, fontweight="bold")
    ax2.set_xlabel("Number of Tier 1 Disorders with Nominal p < 0.05")
    ax2.set_ylabel("-log10(Tier 1 ACAT Meta-p)")
    ax2.set_title("B. Pan-Psychiatric ACAT Meta-Significance")
    ax2.grid(True, alpha=0.5)
    ax2.legend(loc="upper left", frameon=True, fontsize=8)

    fig.suptitle("Study 086S v4.0-EnterGenomics: Pan-Psychiatric Ageing-Pathway Enter-TWAS (32 PASS Traits, 51 Gene Sets)", fontsize=12, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig1_086S_v4_PanPsy_51Pathways_Priority.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig2_086svb_xqtl() -> Path:
    best = pd.read_csv(RES_DIR / "086SvB_v6_per_gene_summary.csv").sort_values("max_PPH4", ascending=True)
    cd40 = pd.read_csv(RES_DIR / "086SvBp2_v5_CD40_deepdive_audited.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.4), dpi=300)
    colors = [
        PALETTE["emerald"] if str(t).startswith("H2") else (PALETTE["amber"] if p >= 0.75 else PALETTE["navy"])
        for t, p in zip(best["best_tier"], best["max_PPH4"])
    ]
    ax1.barh(best["Gene"], best["max_PPH4"], color=colors, edgecolor="white", height=0.72)
    ax1.axvline(0.80, color=PALETTE["crimson"], ls="--", lw=1.1, label="PP.H4 = 0.80 Gate")
    ax1.set_xlabel("Maximum Brain cis-eQTL Colocalization PP.H4 (1,140 Pairs)")
    ax1.set_title("A. 19 Pleiotropic Anchors: Sole H2 Promotion at CD40")
    ax1.set_xlim(0, 1.08)
    ax1.grid(axis="x", alpha=0.6)
    ax1.legend(loc="lower right", frameon=True, fontsize=8)

    pph4_col = [c for c in cd40.columns if "h4" in c.lower()][0]
    cd40_top = cd40.dropna(subset=[pph4_col]).sort_values(pph4_col, ascending=False).head(12).iloc[::-1]
    lbls = [f"{r['Dataset'][:16]} | {r['Trait']}" for _, r in cd40_top.iterrows()]
    vals = pd.to_numeric(cd40_top[pph4_col], errors="coerce").to_numpy()
    c2 = [PALETTE["teal"] if v >= 0.80 else PALETTE["slate"] for v in vals]
    ax2.barh(lbls, vals, color=c2, edgecolor="white", height=0.72)
    ax2.axvline(0.80, color=PALETTE["crimson"], ls="--", lw=1.1)
    ax2.set_xlabel("CD40 Deep-Dive Colocalization PP.H4")
    ax2.set_title("B. CD40 Cell-Type/Isoform Coloc (PPFC=0.830)")
    ax2.set_xlim(0, 1.08)
    ax2.grid(axis="x", alpha=0.6)

    fig.suptitle("Study 086SvB v6.0-EnterGenomics: Brain xQTL SMR/HEIDI/Coloc & CD40 Deep-Dive (BAR_INCREMENT=0)", fontsize=12, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig2_086SvB_v6_xQTL_SMR_Coloc_Landscape.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig3_086svc_celltype() -> Path:
    bry = pd.read_csv(RES_DIR / "086SvC_v7_bryois_celltype_audited.csv")
    gates = pd.read_csv(RES_DIR / "086SvC_v7_split_gates_audited.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.2), dpi=300)
    ct_counts = bry.groupby("Cell_Type")["Strong_IV_F10_v7"].agg(["count", "sum"]).sort_values("sum", ascending=True)
    y = np.arange(len(ct_counts))
    ax1.barh(y - 0.18, ct_counts["count"], height=0.35, color=PALETTE["slate"], alpha=0.65, label="Total Bryois eQTLs")
    ax1.barh(y + 0.18, ct_counts["sum"], height=0.35, color=PALETTE["teal"], label="Strong IV (F >= 10)")
    ax1.set_yticks(y)
    ax1.set_yticklabels(ct_counts.index)
    ax1.set_xlabel("Number of 086SvB Anchor eQTL Pairs")
    ax1.set_title("A. Bryois 8-Cell-Type Brain eQTL Coverage (85 Pairs, 54 F>=10)")
    ax1.grid(axis="x", alpha=0.6)
    ax1.legend(loc="lower right", frameon=True, fontsize=8)

    # Panel B: MAPK3 & CD40 Z_eqtl by cell type
    sub = bry[bry["Gene"].isin(["MAPK3", "CD40"])].copy()
    sub["label"] = sub["Gene"] + " | " + sub["Cell_Type"]
    sub = sub.sort_values("Z_eqtl")
    c_bar = [PALETTE["crimson"] if z < 0 else PALETTE["indigo"] for z in sub["Z_eqtl"]]
    ax2.barh(sub["label"], sub["Z_eqtl"], color=c_bar, edgecolor="white", height=0.68)
    ax2.axvline(0.0, color="#1E293B", lw=0.9)
    ax2.set_xlabel("Bryois Cell-Type cis-eQTL Z-score")
    ax2.set_title("B. MAPK3 (Inh vs ExN) & CD40 Glial-NVU eQTLs")
    ax2.grid(axis="x", alpha=0.6)

    fig.suptitle("Study 086SvC v7.0-EnterGenomics: Bryois Cell-Type Resolution & Split-Gate Audit (3 SUPPORTED / 1 NULL / 1 EXPLORATORY)", fontsize=11.5, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig3_086SvC_v7_CellType_Bryois_VIF_Gates.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig4_086svd_pareto_faers() -> Path:
    pareto = pd.read_csv(RES_DIR / "086SvD_v4_geroprotector_pareto_audited.csv")
    faers = pd.read_csv(RES_DIR / "086SvD_v4_openfda_true_ps_audit.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.3), dpi=300)
    nd = pareto["Pareto_NonDominated_v4"].astype(bool)
    mtor = pareto["MTOR_Backfire_Flag"].astype(bool)
    ax1.scatter(
        pareto.loc[~nd & ~mtor, "Backfire_Penalty"],
        pareto.loc[~nd & ~mtor, "Target_Reversal_Score"],
        c=PALETTE["navy"], s=55, alpha=0.75, label="Other Candidates"
    )
    ax1.scatter(
        pareto.loc[mtor, "Backfire_Penalty"],
        pareto.loc[mtor, "Target_Reversal_Score"],
        c=PALETTE["crimson"], marker="X", s=85, label="mTOR High-Backfire (>=0.90)"
    )
    ax1.scatter(
        pareto.loc[nd, "Backfire_Penalty"],
        pareto.loc[nd, "Target_Reversal_Score"],
        c=PALETTE["emerald"], edgecolor="black", s=95, zorder=5, label="Pareto Non-Dominated"
    )
    for _, r in pareto.iterrows():
        if r["Pareto_NonDominated_v4"] or r["MTOR_Backfire_Flag"] or r["Compound"] in ("sulforaphane", "riluzole", "metformin"):
            dy = -9 if r["Compound"] == "parthenolide" else (5 if r["Compound"] == "minocycline" else 3)
            ax1.annotate(r["Compound"], (r["Backfire_Penalty"], r["Target_Reversal_Score"]), xytext=(5, dy), textcoords="offset points", fontsize=7.8)
    ax1.set_xlabel("Sub-Axis Backfire Penalty (Lower is Safer)")
    ax1.set_ylabel("Target Reversal Score (Higher is Better)")
    ax1.set_title("A. 18-Compound Geroprotector Anti-Backfire Pareto Frontier")
    ax1.grid(True, alpha=0.5)
    ax1.legend(loc="lower right", frameon=True, fontsize=7.8)

    faers_s = faers.sort_values("True_PS_Reports", ascending=True)
    y = np.arange(len(faers_s))
    ax2.barh(y - 0.18, faers_s["True_PS_Reports"], height=0.35, color=PALETTE["indigo"], label="True-PS Reports (of 50)")
    ax2.barh(y + 0.18, faers_s["True_PS_NeuroPsych_Reports"], height=0.35, color=PALETTE["amber"], label="True-PS NeuroPsych AEs")
    ax2.set_yticks(y)
    ax2.set_yticklabels(faers_s["Compound"])
    ax2.set_xlabel("Live OpenFDA FAERS Report Count (Element-Wise True-PS)")
    ax2.set_title("B. Live OpenFDA FAERS True-PS Audit (8/8 Clinical Drugs)")
    ax2.grid(axis="x", alpha=0.6)
    ax2.legend(loc="lower right", frameon=True, fontsize=8)

    fig.suptitle("Study 086SvD v4.0-EnterGenomics: Ageing Clocks, Geroprotector Pareto & Live OpenFDA FAERS True-PS Audit", fontsize=11.5, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig4_086SvD_v4_AgeingClocks_Pareto_LiveFAERS.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def fig5_086sve_denseld() -> Path:
    krig = pd.read_csv(RES_DIR / "086SvE_v8_kriging_reduction_audited.csv")
    m5 = pd.read_csv(RES_DIR / "086SvE_v8_34genes_priority_audited.csv").head(12).iloc[::-1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.2), dpi=300)
    lbls = [f"{r['Locus'][:7]}|{r['Trait'][:6]}|{r['Ancestry']}" for _, r in krig.iterrows()]
    x = np.arange(len(lbls))
    ax1.bar(x - 0.19, krig["eps_op_coupled_v4_TagSNP"], width=0.36, color=PALETTE["crimson"], alpha=0.82, label="v4 Tag-SNP LD")
    ax1.bar(x + 0.19, krig["eps_op_coupled_v7_GReX"], width=0.36, color=PALETTE["teal"], label="v7/v8 True GReX (W^T R W)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(lbls, rotation=32, ha="right", fontsize=7.8)
    ax1.set_ylabel("Coupled Kriging Discrepancy (eps_op)")
    ax1.set_title("A. Kriging eps_op Reduction: Tag-SNP vs True GReX (-57.2% Max)")
    ax1.grid(axis="y", alpha=0.6)
    ax1.legend(loc="upper right", frameon=True, fontsize=8)

    c_tier = [
        PALETTE["emerald"] if "TIER1_" in str(t) else (PALETTE["amber"] if "TIER1B" in str(t) else PALETTE["navy"])
        for t in m5["Priority_Tier"]
    ]
    ax2.barh(m5["Gene"] + " (" + m5["Locus"].str.replace("_LD_BLOCK", "") + ")", m5["MultiOmic_Score"], color=c_tier, edgecolor="white", height=0.72)
    ax2.set_xlabel("Unified Multi-Omic Priority Score")
    ax2.set_title("B. Top 12 Dense-LD Priority Genes (chr3p21 & MHC 6p21)")
    ax2.grid(axis="x", alpha=0.6)

    fig.suptitle("Study 086SvE v8.0-EnterGenomics: Dense-LD GReX Covariance & 34-Gene Multi-Omic Prioritization", fontsize=11.8, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = FIG_DIR / "Fig5_086SvE_v8_DenseLD_Kriging_34Genes_Extra3p21.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def build_contact_sheet(fig_paths: list[Path]) -> Path:
    imgs = [Image.open(p).convert("RGB") for p in fig_paths]
    tw, th = 900, 390
    resized = [im.resize((tw, th), Image.Resampling.LANCZOS) for im in imgs]
    cols, rows = 2, 3
    sheet = Image.new("RGB", (cols * tw + 30, rows * th + 40), (248, 250, 252))
    for idx, im in enumerate(resized):
        r, c = divmod(idx, cols)
        sheet.paste(im, (10 + c * (tw + 10), 10 + r * (th + 10)))
    out = FIG_DIR / "ContactSheet_086S_vNext.png"
    sheet.save(out)
    return out


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    paths = [
        fig1_086s_pathways(),
        fig2_086svb_xqtl(),
        fig3_086svc_celltype(),
        fig4_086svd_pareto_faers(),
        fig5_086sve_denseld(),
    ]
    cs = build_contact_sheet(paths)
    for p in paths + [cs]:
        print("GENERATED:", p.resolve(), p.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
