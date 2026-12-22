"""Publication-quality 300-DPI figures for Study 102D vNext."""
from __future__ import annotations

import pathlib
from typing import Any, Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_102dvc(res_c: Dict[str, Any], out_png: pathlib.Path) -> pathlib.Path:
    df_c = pd.DataFrame(res_c["track1a_compound_audit"])
    df_299 = pd.DataFrame(res_c["track1b_cns_rnaseq"]["GSE299277_CDP_Choline_iPSC_Neurons"]["module_results"])
    df_225 = pd.DataFrame(res_c["track1b_cns_rnaseq"]["GSE225718_NR_NAD_Brain_Organoids"]["module_results"])

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 6.0), dpi=300)

    # Panel A: LINCS Track 1A Cosine vs Piracetam & Dextrorphan
    ax = axes[0]
    df_s = df_c.sort_values("cos_vs_piracetam")
    y = np.arange(len(df_s))
    h = 0.36
    ax.barh(y - h / 2, df_s["cos_vs_piracetam"].values, height=h, label="Cosine vs Piracetam", color="#1f77b4", alpha=0.88)
    ax.barh(y + h / 2, df_s["cos_vs_dextrorphan"].values, height=h, label="Cosine vs Dextrorphan", color="#ff7f0e", alpha=0.88)
    ax.axvline(-0.25, color="#d62728", ls="--", lw=1.0, label="Opposition Gate (-0.25)")
    ax.axvline(0, color="#222", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['compound']} ({r['compound_class'].split('_')[-1]})" for _, r in df_s.iterrows()], fontsize=7.5)
    ax.set_xlabel("9-Super-Module Signed Cosine Similarity (LINCS L1000)", fontsize=9)
    ax.set_title("A. Track 1A: Metabolite-Deconvolved CGR Synergy / Cancellation", fontsize=10, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    ax.grid(axis="x", ls="--", alpha=0.35)

    # Panel B: Track 1B Live CNS RNA-seq (GSE299277 CDP-choline vs GSE225718 NR/NAD+)
    ax2 = axes[1]
    m299 = df_299.set_index("module")["mean_mod_t"]
    m225 = df_225.set_index("module")["mean_mod_t"]
    shared = m299.index.intersection(m225.index)
    y2 = np.arange(len(shared))
    ax2.barh(y2 - 0.18, m299.loc[shared].values, height=0.34, label="GSE299277: CDP-choline (iPSC Neurons, n=5v5)", color="#2ca02c", alpha=0.88)
    ax2.barh(y2 + 0.18, m225.loc[shared].values, height=0.34, label="GSE225718: NR/NAD+ (Brain Organoids, n=6v6)", color="#9467bd", alpha=0.88)
    ax2.axvline(0, color="#222", lw=0.8)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(shared, fontsize=8)
    ax2.invert_yaxis()
    ax2.set_xlabel("Mean Moderated t-statistic (Treated vs Vehicle)", fontsize=9)
    ax2.set_title("B. Track 1B: Direct Human CNS RNA-seq Module Shifts", fontsize=10, fontweight="bold")
    ax2.legend(frameon=False, fontsize=7.5, loc="lower right")
    ax2.grid(axis="x", ls="--", alpha=0.35)

    plt.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png


def plot_102dvd(res_d: Dict[str, Any], out_png: pathlib.Path) -> pathlib.Path:
    st_df = pd.DataFrame(res_d["stouffer_scz_all6"])
    cp_df = pd.DataFrame(res_d["mito_pc_coupling_meta"])

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.8), dpi=300)

    # Panel A: Stouffer Cross-Region Meta-Z (SCZ vs CTRL, 6 Regions, Blind k_sv=3)
    ax = axes[0]
    st_s = st_df.sort_values("stouffer_z")
    y = np.arange(len(st_s))
    cols = ["#7f7f7f" if c.startswith("NEG_") else ("#d62728" if z < 0 else "#1f77b4") for c, z in zip(st_s["cassette"], st_s["stouffer_z"])]
    ax.barh(y, st_s["stouffer_z"].values, color=cols, alpha=0.88, height=0.72)
    ax.axvline(0, color="#222", lw=0.8)
    ax.axvline(-1.96, color="#666", ls=":", lw=0.8)
    ax.axvline(1.96, color="#666", ls=":", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(st_s["cassette"].values, fontsize=7.8)
    ax.set_xlabel("Stouffer Meta-Z (6 Brain Regions, Blind SVA k=3, SCZ vs CTRL)", fontsize=9)
    ax.set_title("A. Multi-Region Postmortem Deficits & Negative Controls", fontsize=10, fontweight="bold")
    ax.grid(axis="x", ls="--", alpha=0.35)

    # Panel B: Mito-PC Co-Expression Coupling (CTRL vs SCZ Random-Effects Meta-r)
    ax2 = axes[1]
    y2 = np.arange(len(cp_df))
    lbls = [f"{r['axis_a'].replace('M7_', '').replace('CDP_', '')} <-> {r['axis_b'].replace('CDP_', '').replace('Core_CGR_', '')}" for _, r in cp_df.iterrows()]
    ax2.barh(y2 - 0.18, cp_df["meta_r_ctrl"].values, height=0.34, label="CTRL (6-Region DL Meta-r)", color="#2b5c8f", alpha=0.9)
    ax2.barh(y2 + 0.18, cp_df["meta_r_scz"].values, height=0.34, label="SCZ (6-Region DL Meta-r)", color="#e377c2", alpha=0.9)
    ax2.axvline(0, color="#222", lw=0.8)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(lbls, fontsize=8)
    ax2.invert_yaxis()
    ax2.set_xlabel("Covariate-Residualized Co-Expression Meta-r (Fisher-z DL)", fontsize=9)
    ax2.set_title("B. Mito-PC & CGR Co-Expression Coupling (CTRL vs SCZ)", fontsize=10, fontweight="bold")
    ax2.legend(frameon=False, fontsize=8)
    ax2.grid(axis="x", ls="--", alpha=0.35)

    plt.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_png
