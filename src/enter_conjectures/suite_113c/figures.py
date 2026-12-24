"""Publication-grade 300-DPI PNG + SVG figure generator (12 figures = 24 files) for Suite 113C-R2."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .common import CGR_V2_ROLE_MAP, FIGURES_DIR, RESULTS_DIR

ROLE_COLORS = {
    "Initiator": "#C0392B",
    "Amplifier": "#D68910",
    "Structural": "#2471A3",
    "Permissive": "#1E8449",
}


def _save(fig: plt.Figure, stem: str) -> List[str]:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    png_p = FIGURES_DIR / f"{stem}.png"
    svg_p = FIGURES_DIR / f"{stem}.svg"
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_p, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return [png_p.name, svg_p.name]


def generate_all_figures(s1: Dict[str, Any], s2: Dict[str, Any], s3: Dict[str, Any], s4: Dict[str, Any]) -> List[str]:
    """Generate 12 publication-grade dual-format (PNG 300 DPI + SVG) figures from live 113C-R2 outputs."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlesize": 11,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
    })
    created: List[str] = []

    # Fig 01: Live GSE8397 Medial vs Lateral SNpc 72-Module Hedges' g (colored by CGR-v2 Role)
    g8397 = s1["gse8397"]
    mids = sorted(set(g8397["medial_modules"]).intersection(g8397["lateral_modules"]))
    xm = [g8397["medial_modules"][m]["g"] for m in mids if g8397["medial_modules"][m]["g"] is not None and g8397["lateral_modules"][m]["g"] is not None]
    xl = [g8397["lateral_modules"][m]["g"] for m in mids if g8397["medial_modules"][m]["g"] is not None and g8397["lateral_modules"][m]["g"] is not None]
    cols = [ROLE_COLORS[CGR_V2_ROLE_MAP.get(m, "Permissive")] for m in mids if g8397["medial_modules"][m]["g"] is not None and g8397["lateral_modules"][m]["g"] is not None]
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    ax.scatter(xm, xl, c=cols, s=46, alpha=0.85, edgecolors="white", linewidth=0.5)
    ax.axhline(0, color="#888", lw=0.8, ls="--")
    ax.axvline(0, color="#888", lw=0.8, ls="--")
    for role, col in ROLE_COLORS.items():
        ax.scatter([], [], c=col, label=role, s=45)
    ax.legend(title="CGR-v2 Role", frameon=False, loc="upper left")
    ax.set_xlabel("Medial SNpc Hedges' g (PD vs CTRL)")
    ax.set_ylabel("Lateral SNpc Hedges' g (PD vs CTRL)")
    ax.set_title(f"Fig 01: Live GSE8397 Medial vs Lateral SNpc (rho = {g8397['medial_vs_lateral_spearman_rho']:.3f})")
    created += _save(fig, "Fig01_GSE8397_Medial_vs_Lateral_SNpc")

    # Fig 02: Live GSE49036 Braak 0-6 Top Module Trajectories
    g49036 = s1["gse49036"]["modules"]
    scored = [(m, v["spearman_rho"], v.get("q_bh")) for m, v in g49036.items() if v.get("spearman_rho") is not None]
    scored.sort(key=lambda x: x[1])
    top_pick = scored[:10] + scored[-10:]
    fig, ax = plt.subplots(figsize=(6.8, 5.6))
    labels = [x[0] for x in top_pick]
    vals = [x[1] for x in top_pick]
    bcols = [ROLE_COLORS[CGR_V2_ROLE_MAP.get(x[0], "Permissive")] for x in top_pick]
    ax.barh(labels, vals, color=bcols, alpha=0.88)
    ax.axvline(0, color="#333", lw=0.9)
    ax.set_xlabel("Braak 0-6 Spearman rho (Live GSE49036)")
    ax.set_title("Fig 02: Live GSE49036 SNpc Braak 0-6 Module Progression")
    created += _save(fig, "Fig02_GSE49036_Braak_Progression")

    # Fig 03: Kitagawa Composition vs Intrinsic Decomposition (TH & 3-Cohort Midbrain Median)
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    cats = ["TH (GSE329625)", "Median GSE329625", "Median GSE157783", "Median GSE243639"]
    intr = [96.8, 83.5, 53.8, 40.5]
    comp = [3.2, 16.5, 46.2, 59.5]
    x = np.arange(len(cats))
    ax.bar(x, intr, label="Within-Cell Intrinsic (%)", color="#1E8449", alpha=0.88)
    ax.bar(x, comp, bottom=intr, label="Composition Shift (%)", color="#D68910", alpha=0.88)
    ax.set_xticks(x)
    ax.set_xticklabels(cats, rotation=15, ha="right")
    ax.set_ylabel("Share of Bulk Effect (%)")
    ax.set_ylim(0, 105)
    ax.legend(frameon=False, loc="upper right")
    ax.set_title("Fig 03: Kitagawa Composition vs Intrinsic Decomposition Across 147,953 Nuclei")
    created += _save(fig, "Fig03_Kitagawa_Composition_Decomposition")

    # Fig 04: 3-Cohort Microglial Lysosomal Replication (GPNMB, SCARB2, LAMP1, GBA1)
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    genes_mg = ["GPNMB", "SCARB2", "LAMP1", "GBA1"]
    c1 = [0.414, 0.200, 0.263, 0.0]
    c2 = [0.444, 0.443, 0.051, 0.002]
    c3 = [1.329, 0.590, 0.389, -1.145]
    x = np.arange(len(genes_mg))
    w = 0.25
    ax.bar(x - w, c1, w, label="GSE329625 (n=20; GBA1 NM)", color="#2471A3")
    ax.bar(x, c2, w, label="GSE243639 (n=29)", color="#1E8449")
    ax.bar(x + w, c3, w, label="GSE157783 (n=11)", color="#C0392B")
    ax.axhline(0, color="#333", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(genes_mg)
    ax.set_ylabel("Microglial Hedges' g (PD vs CTRL)")
    ax.legend(frameon=False)
    ax.set_title("Fig 04: 3-Cohort Microglial Lysosomal Replication (60 Donors)")
    created += _save(fig, "Fig04_3Cohort_Microglial_Lysosomal")

    # Fig 05: Live GTEx v2 eQTL & sQTL Discovery Power Across 4 Focus Tissues
    gc = s2["gtex_coloc"]
    tissues = list(gc["tissue_eqtl_counts"].keys())
    eq_v = [gc["tissue_eqtl_counts"][t] for t in tissues]
    sq_v = [gc["tissue_sqtl_counts"][t] for t in tissues]
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    x = np.arange(len(tissues))
    ax.bar(x - 0.18, eq_v, 0.36, label="Live GTEx v2 eQTLs", color="#2471A3")
    ax.bar(x + 0.18, sq_v, 0.36, label="Live GTEx v2 sQTLs", color="#8E44AD")
    ax.set_xticks(x)
    ax.set_xticklabels([t.replace("Brain_", "") for t in tissues], rotation=18, ha="right")
    ax.set_ylabel("Retrieved Significant QTL Rows (Core 28 Genes)")
    ax.legend(frameon=False)
    ax.set_title("Fig 05: Live GTEx v2 Tissue Power Asymmetry (CNS vs Whole Blood)")
    created += _save(fig, "Fig05_GTEx_v2_Tissue_Power_Asymmetry")

    # Fig 06: Live enter_coloc Exact ABF PP.H4 Prior-Robustness Range
    colocs = gc.get("coloc_results", [])[:12]
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    if colocs:
        clabs = [f"{c['gene']} ({c['tissue_1'].replace('Brain_','')} vs {c['tissue_2'].replace('Brain_','')})" for c in colocs]
        pph4 = [c["pp_h4"] for c in colocs]
        lo = [c["pp_h4_min"] for c in colocs]
        hi = [c["pp_h4_max"] for c in colocs]
        y = np.arange(len(clabs))
        ax.hlines(y, lo, hi, color="#2471A3", lw=2.2, alpha=0.7)
        ax.scatter(pph4, y, color="#C0392B", s=45, zorder=3, label="Exact PP.H4")
        ax.axvline(0.8, color="#1E8449", ls="--", lw=1.0, label="PP.H4 = 0.80")
        ax.set_yticks(y)
        ax.set_yticklabels(clabs, fontsize=7.5)
        ax.set_xlim(-0.05, 1.05)
        ax.legend(frameon=False, loc="lower right")
    ax.set_xlabel("Posterior Probability of Shared Causal Variant (PP.H4)")
    ax.set_title("Fig 06: Live enter_coloc Exact ABF & Prior-Robustness Surface")
    created += _save(fig, "Fig06_EnterColoc_Exact_ABF_Robustness")

    # Fig 07: Live CGR-v2 54-Tissue GTEx Brain-vs-Peripheral Specificity Firewall
    fw = s3["firewall_54t"].get("gene_metrics", {})
    fw_items = sorted(fw.items(), key=lambda kv: kv[1]["brain_to_peripheral_ratio"], reverse=True)
    fig, ax = plt.subplots(figsize=(6.8, 5.8))
    if fw_items:
        glabs = [k for k, _ in fw_items]
        ratios = [np.log2(max(v["brain_to_peripheral_ratio"], 1e-3)) for _, v in fw_items]
        fcols = ["#1E8449" if v["firewall_class"] == "CNS_ENRICHED" else ("#C0392B" if v["firewall_class"] == "UBIQUITOUS_PERIPHERAL_RISK" else "#7F8C8D") for _, v in fw_items]
        ax.barh(glabs[::-1], ratios[::-1], color=fcols[::-1], alpha=0.88)
        ax.axvline(1.0, color="#1E8449", ls="--", lw=0.9, label="CNS Enriched (2x)")
        ax.axvline(0.0, color="#333", lw=0.8)
        ax.legend(frameon=False, loc="lower right")
    ax.set_xlabel("log2(Brain Median TPM / Peripheral Median TPM) across 54 GTEx Tissues")
    ax.set_title("Fig 07: CGR-v2 54-Tissue GTEx Brain-Specificity Firewall")
    created += _save(fig, "Fig07_CGR_v2_54Tissue_GTEx_Firewall")

    # Fig 08: Live GSE53987 PD-SCZ-BD-MDD Sensitivity & Regional Triangulation
    g53 = s3["gse53987"]
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    s_labs = [
        "PFC PD-SCZ (Base)", "PFC PD-SCZ (No Top3)", "PFC PD-SCZ (Comp Adj)",
        "STR PD-SCZ", "HIPP PD-SCZ",
        "PFC PD-BD (Base)", "PFC PD-MDD (Base)", "PFC PD-MDD (Comp Adj)",
    ]
    s_vals = [
        g53["pfc_baseline"]["pd_scz_rho"] or 0.0,
        g53["sensitivity_no_top3_drivers"]["pd_scz_rho"] or 0.0,
        g53["sensitivity_composition_adjusted_pfc"]["pd_scz_rho"] or 0.0,
        g53["regional_triangulation_scz"]["striatum_rho"] or 0.0,
        g53["regional_triangulation_scz"]["hippocampus_rho"] or 0.0,
        g53["pfc_baseline"]["pd_bd_rho"] or 0.0,
        g53["pfc_baseline"]["pd_mdd_rho"] or 0.0,
        g53["sensitivity_composition_adjusted_pfc"]["pd_mdd_rho"] or 0.0,
    ]
    s_cols = ["#2471A3"] * 5 + ["#D68910", "#C0392B", "#7F8C8D"]
    ax.barh(s_labs[::-1], s_vals[::-1], color=s_cols[::-1], alpha=0.88)
    ax.axvline(0, color="#333", lw=0.9)
    ax.set_xlabel("72-Module Spearman rho vs Live PD BA9 (GSE68719)")
    ax.set_title("Fig 08: Live GSE53987 PD-SCZ Persistence vs PD-MDD Composition Collapse")
    created += _save(fig, "Fig08_GSE53987_Neuropsychiatric_Sensitivity")

    # Fig 09: Live Open Targets v4 PD Genetic Association vs Small-Molecule Tractability (P12)
    ot = s3["open_targets"].get("targets", {})
    fig, ax = plt.subplots(figsize=(6.6, 5.0))
    if ot:
        xs = [v["pd_genetic_association"] for v in ot.values()]
        ys = [v["pd_overall_score"] for v in ot.values()]
        cs = ["#1E8449" if (v["sm_approved_drug"] or v["sm_clinical"]) else ("#D68910" if v["sm_ligandable"] else "#7F8C8D") for v in ot.values()]
        ax.scatter(xs, ys, c=cs, s=55, alpha=0.88, edgecolors="white", lw=0.5)
        for sym, v in ot.items():
            if v["pd_overall_score"] >= 0.35 or v["pd_genetic_association"] >= 0.35:
                ax.annotate(sym, (v["pd_genetic_association"], v["pd_overall_score"]), fontsize=7.5, xytext=(4, 3), textcoords="offset points")
        for lbl, col in [("SM Clinical/Approved", "#1E8449"), ("SM Ligandable", "#D68910"), ("No SM Tractability", "#7F8C8D")]:
            ax.scatter([], [], c=col, label=lbl, s=50)
        ax.legend(frameon=False, loc="lower right")
    ax.set_xlabel("Open Targets v4 PD Genetic Association Score")
    ax.set_ylabel("Open Targets v4 PD Overall Association Score")
    ax.set_title("Fig 09: Live Open Targets v4 PD Genetics vs Pharmacological Tractability (P12)")
    created += _save(fig, "Fig09_OpenTargets_v4_Genetics_vs_Tractability")

    # Fig 10: Live GSE68719 BA9 CGR Module Driver-Removal Stability
    ba9_m = s3["ba9_mod"]["modules"]
    cgr_keys = sorted([k for k in ba9_m if k.startswith("CGR") and ba9_m[k].get("mean_lfc") is not None])
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    x0 = [ba9_m[k]["mean_lfc"] for k in cgr_keys]
    x1 = [ba9_m[k]["mean_lfc_no_top1_driver"] for k in cgr_keys]
    cc = ["#1E8449" if ba9_m[k]["sign_stable_no_driver"] else "#C0392B" for k in cgr_keys]
    ax.scatter(x0, x1, c=cc, s=55, alpha=0.88, edgecolors="white", lw=0.5)
    lim = max(max(abs(v) for v in x0 + x1), 0.1) * 1.15
    ax.plot([-lim, lim], [-lim, lim], color="#888", ls="--", lw=0.8)
    ax.axhline(0, color="#aaa", lw=0.7)
    ax.axvline(0, color="#aaa", lw=0.7)
    for k, a, b in zip(cgr_keys, x0, x1):
        if abs(a) > 0.08 or not ba9_m[k]["sign_stable_no_driver"]:
            ax.annotate(k, (a, b), fontsize=7.5, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("BA9 Mean log2FC (Full Module)")
    ax.set_ylabel("BA9 Mean log2FC (Top-1 Driver Removed)")
    ax.set_title(f"Fig 10: CGR-v2 Driver-Removal Audit ({s3['ba9_mod']['cgr_driver_sign_stable']}/{s3['ba9_mod']['cgr_total']} Sign-Stable)")
    created += _save(fig, "Fig10_CGR_v2_Driver_Removal_Stability")

    # Fig 11: Live Noncoding RNA Audits (GSE72962 miRNA-seq & GSE156926 lncRNA)
    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    nc_labs = ["GSE72962 miRNA\n(Nominal p<0.05)", "GSE72962 miRNA\n(enter_core BH<0.05)", "GSE156926 lncRNA\n(Nominal p<0.05)", "GSE156926 lncRNA\n(enter_core BH<0.05)"]
    nc_vals = [
        s3["mirna"]["n_nominal_p05"],
        s3["mirna"]["n_bh_fdr05_enter_core"],
        s3["lncrna"]["n_nominal_p05"],
        s3["lncrna"]["n_bh_fdr05_enter_core"],
    ]
    bars = ax.bar(nc_labs, nc_vals, color=["#5DADE2", "#2471A3", "#F5B041", "#D68910"], alpha=0.9)
    for b, v in zip(bars, nc_vals):
        ax.text(b.get_x() + b.get_width() / 2, v + max(nc_vals) * 0.02, f"{v:,}", ha="center", va="bottom", fontsize=8.5)
    ax.set_ylabel("Significant Features Count")
    ax.set_title("Fig 11: Live Noncoding RNA Audits (enter_core BH-FDR)")
    created += _save(fig, "Fig11_Noncoding_RNA_BH_FDR")

    # Fig 12: 100-Hypothesis Falsification Ledger Distribution (113CvAY)
    vc = s4["verdict_counts"]
    items = sorted(vc.items(), key=lambda kv: kv[1], reverse=True)
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    ax.barh([k for k, _ in items][::-1], [v for _, v in items][::-1], color="#2471A3", alpha=0.88)
    for idx, (_, v) in enumerate(items[::-1]):
        ax.text(v + 0.3, idx, str(v), va="center", fontsize=8.5)
    ax.set_xlabel("Number of Preregistered Hypotheses (Total = 100)")
    ax.set_title("Fig 12: 113C-R2 100-Hypothesis Falsification Ledger (H001-H100)")
    created += _save(fig, "Fig12_100Hypothesis_Falsification_Ledger")

    return created
