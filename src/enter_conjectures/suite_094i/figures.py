"""Generate 6 publication-grade 300-DPI figures from live 094I empirical results."""
from __future__ import annotations

import pathlib
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def generate_all_figures(results: Dict[str, Any], fig_dir: pathlib.Path) -> List[str]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    written: List[str] = []

    # Fig 01: 094IvC — DEX 50nM vs 0nM Induction & 3-Cohort Paule-Mandel Meta-Analysis
    res_c = results.get("094IvC", {})
    dex_df = pd.DataFrame(res_c.get("dex_module_results", []))
    meta_df = pd.DataFrame(res_c.get("meta_module_results", []))
    if not dex_df.empty and not meta_df.empty:
        fig, axes = plt.subplots(1, 2, figsize=(13, 6.2))
        dtop = dex_df.sort_values("dex_mean_delta_50v0").tail(12)
        colors_d = ["#1b9e77" if q < 0.05 else "#7f8c8d" for q in dtop["dex_q_bh"]]
        axes[0].barh(dtop["module"], dtop["dex_mean_delta_50v0"], xerr=1.96 * dtop["dex_se"], color=colors_d, alpha=0.9)
        axes[0].axvline(0, color="black", lw=0.8, ls="--")
        axes[0].set_title("A. GSE217320 PBMC DEX Response (50 vs 0 nM, n=38 donors)", fontsize=10, fontweight="bold")
        axes[0].set_xlabel("Mean Module Z-Score Delta (95% CI)")

        mtop = meta_df.dropna(subset=["beta_pm"]).sort_values("beta_pm")
        colors_m = ["#d95f02" if (q is not None and q < 0.05) else "#386cb0" if (p is not None and p < 0.05) else "#95a5a6"
                    for p, q in zip(mtop["p_pm"], mtop["q_bh_pm"])]
        axes[1].barh(mtop["module"], mtop["beta_pm"], xerr=1.96 * mtop["se_pm"], color=colors_m, alpha=0.9)
        axes[1].axvline(0, color="black", lw=0.8, ls="--")
        axes[1].set_title("B. 3-Cohort Paule-Mandel PTSD Meta-Analysis (094I-24)", fontsize=10, fontweight="bold")
        axes[1].set_xlabel("Pooled Effect (Z-Score Diff, 95% CI)")
        axes[1].tick_params(axis="y", labelsize=7.5)
        fig.suptitle("Programme 094IvC: Glucocorticoid Sensitivity & Multi-Cohort PTSD Transcriptomics", fontsize=12, fontweight="bold", y=1.01)
        p1 = fig_dir / "fig01_094IvC_dex_and_meta.png"
        fig.savefig(p1)
        plt.close(fig)
        written.append(p1.name)

    # Fig 02: 094IvD + 094IvE — Multi-Tissue cis-eQTL ACAT & Neurocardiac Brain-Heart Expression
    res_d = results.get("094IvD", {})
    res_e = results.get("094IvE", {})
    eq_df = pd.DataFrame(res_d.get("locus_results", []))
    nc_df = pd.DataFrame(res_e.get("neurocardiac_loci", []))
    if not eq_df.empty and not nc_df.empty:
        fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
        eq_valid = eq_df.dropna(subset=["acat_multi_tissue_p"]).copy()
        eq_valid["neg_log10_p"] = -np.log10(np.clip(eq_valid["acat_multi_tissue_p"].astype(float), 1e-300, 1.0))
        eq_valid = eq_valid.sort_values("neg_log10_p")
        axes[0].barh(eq_valid["gene_symbol"], eq_valid["neg_log10_p"], color="#2c7fb8")
        axes[0].axvline(-np.log10(0.05), color="red", ls="--", lw=0.9, label="p=0.05")
        axes[0].set_title("A. 094IvD: GTEx v8 Brain+Blood cis-eQTL ACAT (-log10 p)", fontsize=10, fontweight="bold")
        axes[0].set_xlabel("-log10(ACAT Multi-Tissue P-value)")

        nc_plot = nc_df.dropna(subset=["brain_mean_tpm", "heart_mean_tpm"])
        if not nc_plot.empty:
            axes[1].scatter(
                np.log10(nc_plot["brain_mean_tpm"].astype(float) + 1.0),
                np.log10(nc_plot["heart_mean_tpm"].astype(float) + 1.0),
                s=90, c="#e7298a", edgecolors="black", alpha=0.85,
            )
            for _, row in nc_plot.iterrows():
                axes[1].annotate(
                    row["gene_symbol"],
                    (np.log10(float(row["brain_mean_tpm"]) + 1.0), np.log10(float(row["heart_mean_tpm"]) + 1.0)),
                    xytext=(4, 4), textcoords="offset points", fontsize=8,
                )
            axes[1].set_title("B. 094IvE: Neurocardiac Brain vs Heart Expression (GTEx v8)", fontsize=10, fontweight="bold")
            axes[1].set_xlabel("log10(Brain Mean TPM + 1)")
            axes[1].set_ylabel("log10(Heart Mean TPM + 1)")
        fig.suptitle("Programme 094IvD & 094IvE: Multi-Tissue eQTL Prioritization & Neurocardiac Axis", fontsize=12, fontweight="bold", y=1.01)
        p2 = fig_dir / "fig02_094IvD_vE_eqtl_neurocardiac.png"
        fig.savefig(p2)
        plt.close(fig)
        written.append(p2.name)

    # Fig 03: 094IvG — Trans-Ancestry 1000G Phase 3 Superpopulation Allele Frequency Heatmap
    res_g = results.get("094IvG", {})
    snps = [r for r in res_g.get("sentinel_snp_results", []) if r.get("af_by_superpop")]
    if snps:
        pops = ["AFR", "AMR", "EAS", "EUR", "SAS"]
        mat = np.array([[r["af_by_superpop"].get(p, np.nan) for p in pops] for r in snps])
        ylabels = [f"{r['gene']} ({r['rsid']})" for r in snps]
        fig, ax = plt.subplots(figsize=(7.5, 4.8))
        im = ax.imshow(mat, cmap="YlGnBu", vmin=0.0, vmax=1.0, aspect="auto")
        ax.set_xticks(range(len(pops)))
        ax.set_xticklabels(pops, fontweight="bold")
        ax.set_yticks(range(len(ylabels)))
        ax.set_yticklabels(ylabels, fontsize=9)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                if np.isfinite(mat[i, j]):
                    ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", color="white" if mat[i, j] > 0.55 else "black", fontsize=8.5)
        plt.colorbar(im, ax=ax, label="1000G Phase 3 Minor Allele Frequency")
        ax.set_title("Programme 094IvG: Trans-Ancestry Sentinel Allele Frequency Divergence", fontsize=11, fontweight="bold")
        p3 = fig_dir / "fig03_094IvG_ancestry_af.png"
        fig.savefig(p3)
        plt.close(fig)
        written.append(p3.name)

    # Fig 04: 094IvH — Bioenergetics & Ledoit-Wolf Coordination Delta
    res_h = results.get("094IvH", {})
    h_df = pd.DataFrame(res_h.get("module_results", []))
    if not h_df.empty:
        fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
        hs = h_df.sort_values("diff_case_vs_ctrl")
        cols_h = ["#d95f02" if q < 0.05 else "#7570b3" for q in hs["q_bh"]]
        axes[0].barh(hs["module"], hs["diff_case_vs_ctrl"], color=cols_h)
        axes[0].axvline(0, color="black", lw=0.8, ls="--")
        axes[0].set_title("A. Maintenance & MitoCarta Modules (GSE97356 Current vs Never)", fontsize=9.5, fontweight="bold")
        axes[0].set_xlabel("Module Z-Score Difference (PTSD - Never)")

        hd = h_df.dropna(subset=["delta_lw_coord"]).sort_values("delta_lw_coord")
        axes[1].barh(hd["module"], hd["delta_lw_coord"], color=["#1b9e77" if v > 0 else "#e7298a" for v in hd["delta_lw_coord"]])
        axes[1].axvline(0, color="black", lw=0.8, ls="--")
        axes[1].set_title("B. Ledoit-Wolf Network Coordination Delta (Case - Control)", fontsize=9.5, fontweight="bold")
        axes[1].set_xlabel("Delta Mean |r| (Shrinkage Correlation)")
        fig.suptitle("Programme 094IvH: Bioenergetics, GenAge Longevity & Network Coordination", fontsize=12, fontweight="bold", y=1.01)
        p4 = fig_dir / "fig04_094IvH_bioenergetics_lw.png"
        fig.savefig(p4)
        plt.close(fig)
        written.append(p4.name)

    # Fig 05: 094IvJ + 094IvK — M0->M4 Cell-Composition Attenuation & OpenFDA FAERS True-PS ROR
    res_j = results.get("094IvJ", {})
    res_k = results.get("094IvK", {})
    j_df = pd.DataFrame(res_j.get("m0_to_m4_module_results", []))
    k_df = pd.DataFrame([r for r in res_k.get("openfda_faers_true_ps", []) if r.get("ror") is not None])
    if not j_df.empty and not k_df.empty:
        fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
        axes[0].scatter(j_df["beta_M0_unadjusted"], j_df["beta_M4_cell_adjusted"], c="#386cb0", s=55, alpha=0.85, edgecolors="black")
        lim = max(abs(j_df["beta_M0_unadjusted"]).max(), abs(j_df["beta_M4_cell_adjusted"]).max()) * 1.15
        axes[0].plot([-lim, lim], [-lim, lim], ls="--", color="gray", lw=0.9, label="No attenuation (y=x)")
        axes[0].axhline(0, color="black", lw=0.5)
        axes[0].axvline(0, color="black", lw=0.5)
        axes[0].set_title("A. 094IvJ: M0 Unadjusted vs M4 Cell-Adjusted Effect (GSE97356)", fontsize=9.5, fontweight="bold")
        axes[0].set_xlabel("Beta M0 (Unadjusted)")
        axes[0].set_ylabel("Beta M4 (Adjusted for 5 Leukocyte Proxies)")
        axes[0].legend(fontsize=8)

        k_df["label"] = k_df["drug"] + "\n(" + k_df["reaction"] + ")"
        k_df = k_df.sort_values("ror")
        axes[1].barh(k_df["label"], np.log2(np.maximum(k_df["ror"].astype(float), 0.05)), color="#e6ab02")
        axes[1].axvline(0, color="red", ls="--", lw=0.9, label="ROR = 1.0")
        axes[1].set_title("B. 094IvK: OpenFDA FAERS True-PS Disproportionality (log2 ROR)", fontsize=9.5, fontweight="bold")
        axes[1].set_xlabel("log2(Reporting Odds Ratio, True-PS)")
        axes[1].tick_params(axis="y", labelsize=8)
        fig.suptitle("Programme 094IvJ & 094IvK: Cell Attenuation & Pharmacovigilance Audit", fontsize=12, fontweight="bold", y=1.01)
        p5 = fig_dir / "fig05_094IvJ_vK_attenuation_faers.png"
        fig.savefig(p5)
        plt.close(fig)
        written.append(p5.name)

    # Fig 06: 094IvL — Cross-Cohort Predictive Transport & 13-Study ENTER-SIS 4.4 Scorecard
    res_l = results.get("094IvL", {})
    if res_l:
        fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
        w2m = res_l.get("wtc_to_mrs_transport", {})
        m2w = res_l.get("mrs_to_wtc_transport", {})
        labels = ["WTC 5-Fold\nInternal CV", "WTC -> MRS\nExternal", "MRS 5-Fold\nInternal CV", "MRS -> WTC\nExternal"]
        vals = [
            w2m.get("cv_auroc", 0.5),
            w2m.get("ext_auroc", 0.5),
            m2w.get("cv_auroc", 0.5),
            m2w.get("ext_auroc", 0.5),
        ]
        bars = axes[0].bar(labels, vals, color=["#1b9e77", "#d95f02", "#386cb0", "#e7298a"], width=0.55)
        axes[0].axhline(0.5, color="black", ls="--", lw=0.9, label="Chance (0.50)")
        axes[0].set_ylim(0.0, 1.0)
        axes[0].set_ylabel("AUROC")
        axes[0].set_title("A. Leakage-Free Internal CV vs External Cross-Cohort Transport", fontsize=9.5, fontweight="bold")
        for b, v in zip(bars, vals):
            axes[0].text(b.get_x() + b.get_width() / 2.0, v + 0.02, f"{v:.3f}", ha="center", fontsize=8.5, fontweight="bold")

        grades = res_l.get("two_axis_grade_registry", {})
        s_ids = sorted(grades.keys())
        exec_map = {"S1_GOLD": 5, "S2_SILVER": 4, "S3_BRONZE": 3, "S4_EXPLORATORY": 2, "S5_STAGED_ONLY": 1, "S6_BLOCKED": 0}
        y_vals = [exec_map.get(grades[s].get("execution_grade", ""), 0) for s in s_ids]
        e_colors = ["#1b9e77" if v >= 5 else "#386cb0" if v >= 4 else "#f39c12" for v in y_vals]
        axes[1].barh(s_ids, y_vals, color=e_colors)
        axes[1].set_xlim(0, 6)
        axes[1].set_xticks([1, 2, 3, 4, 5])
        axes[1].set_xticklabels(["S5\nStaged", "S4", "S3", "S2\nSilver", "S1\nGold"], fontsize=8)
        for i, s in enumerate(s_ids):
            ev = grades[s].get("evidence_grade", "")
            axes[1].text(y_vals[i] + 0.12, i, f"Evid: {ev}", va="center", fontsize=8, fontweight="bold")
        axes[1].set_title("B. 13-Study Two-Axis ENTER-SIS 4.4 Scorecard", fontsize=9.5, fontweight="bold")
        fig.suptitle("Programme 094IvL: Cross-Cohort Generalization & Governance Synthesis", fontsize=12, fontweight="bold", y=1.01)
        p6 = fig_dir / "fig06_094IvL_transport_scorecard.png"
        fig.savefig(p6)
        plt.close(fig)
        written.append(p6.name)

    return written
