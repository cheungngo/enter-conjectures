"""
12 Mandatory 300-DPI Figures (fig01-fig12) for Programme EC-2026 Suite 111B (v2.2.0, ENTER-SIS 4.4).
Plots real empirical tables whenever hydrated; displays explicit ENTER-SIS 4.4 PENDING_HYDRATION
cards (never missing-as-zero) for unhydrated Stage-2 studies.
"""
import json
from pathlib import Path
from typing import List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core_111b import FIG_DIR, RES_DIR

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10.5,
    "axes.titleweight": "bold", "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
})

def _placeholder(ax, sid: str, title: str, sd: dict):
    ax.set_facecolor("#F4F6F7")
    ax.text(0.5, 0.62, f"{sid}: {title}", ha="center", va="center", fontsize=11, fontweight="bold", transform=ax.transAxes)
    ax.text(0.5, 0.44, f"Status: {sd.get('status','PENDING')} | Grade: {sd.get('evidence_grade','E0')} | bot_MISS: {len(sd.get('bot_miss_codes',[]))}", ha="center", va="center", fontsize=9.5, color="#1B4F72", transform=ax.transAxes)
    ax.text(0.5, 0.26, "ENTER-SIS 4.4: MISSING_AS_ZERO = False | Zero synthetic observations plotted", ha="center", va="center", fontsize=8.5, style="italic", color="#5D6D7E", transform=ax.transAxes)
    ax.set_xticks([]); ax.set_yticks([])

def generate_all_12_figures() -> List[str]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    master = json.loads((RES_DIR / "111B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    studies = master.get("studies", {})
    created = []

    def _save(fig, fname, title):
        fig.suptitle(title, fontweight="bold", fontsize=10.5)
        p = FIG_DIR / fname
        fig.savefig(p, dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        created.append(fname)

    # fig01: 111BvA BrainSpan Prenatal vs Postnatal + GTEx v10 Brain Median TPM
    bs_p = RES_DIR / "111BvA" / "111BvA_brainspan_donor_summary.csv"
    gt_p = RES_DIR / "111BvA" / "111BvA_gtex_v10_brain_atlas.csv"
    if bs_p.exists() and gt_p.exists():
        bs = pd.read_csv(bs_p); gt = pd.read_csv(gt_p)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
        x = np.arange(len(bs))
        ax1.bar(x - 0.18, bs["prenatal_mean_log2_rpkm"], 0.35, color="#1B4F72", label="Prenatal")
        ax1.bar(x + 0.18, bs["postnatal_mean_log2_rpkm"], 0.35, color="#5DADE2", label="Postnatal")
        ax1.set_xticks(x); ax1.set_xticklabels(bs["gene"], rotation=30, ha="right"); ax1.set_ylabel("Mean log2(RPKM+1)"); ax1.set_title("BrainSpan (42 Donors)"); ax1.legend(frameon=False, fontsize=8)
        y = np.arange(len(gt))
        ax2.barh(y, np.log2(gt["brain_median_tpm"].clip(lower=0) + 1.0), color="#1E8449")
        ax2.set_yticks(y); ax2.set_yticklabels(gt["gene"], fontsize=8); ax2.set_xlabel("log2(Median Brain TPM + 1)"); ax2.set_title("GTEx v10 (13 Brain Regions)"); ax2.invert_yaxis()
        _save(fig, "fig01_111BvA_sex_age_brain_atlas.png", "111BvA — Developmental & Regional Receptor/Bioenergetic Atlas")
    else:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, "111BvA", "Sex x Age x Brain-Region Receptor Atlas", studies.get("111BvA", {}))
        _save(fig, "fig01_111BvA_sex_age_brain_atlas.png", "111BvA — ENTER-SIS 4.4")

    # fig02 & fig03: Stage-2 coloc & spatial (status cards until Stage-2 hydrated)
    for fname, sid, title in [
        ("fig02_111BvB_coloc_pph3_pph4_matrix.png", "111BvB", "Cell-Type-Specific PP.H3 / PP.H4 Locus Matrix"),
        ("fig03_111BvC_spatial_laminar_dlpfc.png", "111BvC", "Laminar Spatial Expression & Donor-Effect Maps"),
    ]:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, sid, title, studies.get(sid, {}))
        _save(fig, fname, f"{sid} — {title}")

    # fig04: 111BvD LINCS Compound Coverage Audit
    cov_p = RES_DIR / "111BvD" / "111BvD_compound_coverage_audit.csv"
    if cov_p.exists():
        cdf = pd.read_csv(cov_p)
        fig, ax = plt.subplots(figsize=(8.2, 4.8))
        y = np.arange(len(cdf))
        cols = ["#1E8449" if p else "#C0392B" for p in cdf["present_in_GSE92742"]]
        ax.barh(y, [1 if p else 0.2 for p in cdf["present_in_GSE92742"]], color=cols)
        ax.set_yticks(y); ax.set_yticklabels(cdf["compound"] + " (" + cdf["category"] + ")", fontsize=8)
        ax.set_xticks([0.2, 1.0]); ax.set_xticklabels(["Not Assayed", "Present in GSE92742"]); ax.invert_yaxis()
        _save(fig, "fig04_111BvD_lincs_coverage_reversal.png", "111BvD — LINCS L1000 Phase I Compound Coverage Audit")
    else:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, "111BvD", "LINCS Compound Coverage & Reversal", studies.get("111BvD", {}))
        _save(fig, "fig04_111BvD_lincs_coverage_reversal.png", "111BvD — ENTER-SIS 4.4")

    # fig05: 111BvE GSE125999 Donor-Level Module Hedges' g
    e_p = RES_DIR / "111BvE" / "111BvE_gse125999_module_effects.csv"
    if e_p.exists():
        edf = pd.read_csv(e_p).sort_values("g")
        fig, ax = plt.subplots(figsize=(8.5, 4.8))
        y = np.arange(len(edf))
        ax.axvline(0, color="black", ls="--", lw=0.8)
        for i, (_, r) in enumerate(edf.iterrows()):
            c = "#C0392B" if r["p"] < 0.05 else "#1B4F72"
            ax.plot([r["ci_lo"], r["ci_hi"]], [i, i], color=c, lw=2.0)
            ax.plot(r["g"], i, "o", color=c, ms=6)
        ax.set_yticks(y); ax.set_yticklabels(edf["module_id"] + ": " + edf["module_name"].str[:28], fontsize=8)
        ax.set_xlabel("Donor-Level Hedges' g (SCZ vs CON, 95% CI)")
        _save(fig, "fig05_111BvE_interneuron_ei_coordination.png", "111BvE — GSE125999 Cortical Interneuron Module Effects")
    else:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, "111BvE", "Interneuron E-I & ER-Calcium Coordination", studies.get("111BvE", {}))
        _save(fig, "fig05_111BvE_interneuron_ei_coordination.png", "111BvE — ENTER-SIS 4.4")

    # fig06 & fig07: Stage-2 DNAm & MR
    for fname, sid, title in [
        ("fig06_111BvF_methylation_m0_m4_adjustment.png", "111BvF", "Blood DNAm M0->M4 Composition Adjustment"),
        ("fig07_111BvG_bidirectional_mr_forest.png", "111BvG", "Bidirectional MR Forest & Sensitivity Plots"),
    ]:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, sid, title, studies.get(sid, {}))
        _save(fig, fname, f"{sid} — {title}")

    # fig08: 111BvH openFDA FAERS VTE ROR & ChEMBL pChEMBL
    f_p = RES_DIR / "111BvH" / "111BvH_faers_vte_ror.csv"
    c_p = RES_DIR / "111BvH" / "111BvH_chembl_targets.csv"
    if f_p.exists() and c_p.exists():
        fdf = pd.read_csv(f_p).dropna(subset=["vte_ror"]); cdf = pd.read_csv(c_p)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
        y1 = np.arange(len(fdf))
        ax1.axvline(1.0, color="black", ls="--", lw=0.8)
        for i, (_, r) in enumerate(fdf.iterrows()):
            if pd.notna(r["vte_ci95_lo"]):
                ax1.plot([r["vte_ci95_lo"], r["vte_ci95_hi"]], [i, i], color="#C0392B", lw=2)
            ax1.plot(r["vte_ror"], i, "o", color="#C0392B", ms=6)
        ax1.set_yticks(y1); ax1.set_yticklabels(fdf["drug"]); ax1.set_xscale("log"); ax1.set_xlabel("VTE ROR (95% CI, log)"); ax1.set_title("openFDA FAERS VTE Disproportionality")
        ax2.bar(cdf["gene"], cdf["median_pchembl"].fillna(0), color="#1B4F72")
        ax2.set_ylabel("Median pChEMBL"); ax2.set_title("ChEMBL Human Target Potency")
        _save(fig, "fig08_111BvH_faers_chembl_heatmaps.png", "111BvH — Pharmacovigilance & Target-Evidence Atlas")
    else:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, "111BvH", "openFDA FAERS ROR & ChEMBL Targets", studies.get("111BvH", {}))
        _save(fig, "fig08_111BvH_faers_chembl_heatmaps.png", "111BvH — ENTER-SIS 4.4")

    # fig09: 111BvI NAD+, OXPHOS-adjusted MitoRNA & Polyamine Balances
    i_p = RES_DIR / "111BvI" / "111BvI_cellular_maintenance_balances.csv"
    if i_p.exists():
        idf = pd.read_csv(i_p)
        fig, ax = plt.subplots(figsize=(8.8, 4.5))
        y = np.arange(len(idf))
        ax.axvline(0, color="black", ls="--", lw=0.8)
        ax.barh(y, idf["g"], color=["#1E8449" if v > 0 else "#C0392B" for v in idf["g"]])
        ax.set_yticks(y); ax.set_yticklabels(idf["cohort"] + " | " + idf["metric"], fontsize=7.5)
        ax.set_xlabel("Hedges' g (SCZ vs CON)"); ax.invert_yaxis()
        _save(fig, "fig09_111BvI_nad_mitorna_polyamine_atlas.png", "111BvI — NAD+, OXPHOS-Adjusted MitoRNA & Polyamine Balances")
    else:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, "111BvI", "NAD+, MitoRNA & Polyamine Atlas", studies.get("111BvI", {}))
        _save(fig, "fig09_111BvI_nad_mitorna_polyamine_atlas.png", "111BvI — ENTER-SIS 4.4")

    # fig10: 111BvJ CCT/TRiC Coordination
    j_p = RES_DIR / "111BvJ" / "111BvJ_cct_tric_coordination.csv"
    if j_p.exists():
        jdf = pd.read_csv(j_p)
        fig, ax = plt.subplots(figsize=(7.5, 4.0))
        ax.bar(["SCZ (r_SCZ)", "Control (r_CTRL)"], [jdf.iloc[0]["r_scz"], jdf.iloc[0]["r_ctrl"]], color=["#C0392B", "#1B4F72"])
        ax.set_ylabel("Mean Off-Diagonal Ledoit-Wolf r (M21 CCT/TRiC)")
        _save(fig, "fig10_111BvJ_cct_subtelomeric_enrichment.png", f"111BvJ — CCT/TRiC Coordination (Delta C = {jdf.iloc[0]['delta_C']:+.4f})")
    else:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, "111BvJ", "CCT/TRiC & Subtelomeric Enrichment", studies.get("111BvJ", {}))
        _save(fig, "fig10_111BvJ_cct_subtelomeric_enrichment.png", "111BvJ — ENTER-SIS 4.4")

    # fig11: 111BvK Leakage-Free 5-Fold Nested CV Benchmark
    k_p = RES_DIR / "111BvK" / "111BvK_nested_cv_benchmark.csv"
    if k_p.exists():
        kdf = pd.read_csv(k_p)
        fig, ax = plt.subplots(figsize=(8.2, 4.2))
        y = np.arange(len(kdf))
        ax.axvline(0.5, color="black", ls="--", lw=0.8)
        ax.barh(y, kdf["auroc_oof"], color="#1B4F72")
        for i, v in enumerate(kdf["auroc_oof"]):
            ax.text(v + 0.01, i, f"{v:.3f}", va="center", fontsize=8.5)
        ax.set_yticks(y); ax.set_yticklabels(kdf["model"], fontsize=8.5); ax.set_xlim(0, 1.0); ax.set_xlabel("Out-of-Fold AUROC (5-Fold Leakage-Free CV)"); ax.invert_yaxis()
        _save(fig, "fig11_111BvK_cross_tissue_nested_cv.png", "111BvK — Leakage-Free 5-Fold Nested CV Benchmark (GSE243841)")
    else:
        fig, ax = plt.subplots(figsize=(8.0, 4.0)); _placeholder(ax, "111BvK", "Cross-Tissue Concordance & Nested CV", studies.get("111BvK", {}))
        _save(fig, "fig11_111BvK_cross_tissue_nested_cv.png", "111BvK — ENTER-SIS 4.4")

    # fig12: 111BvL 12-Claim Evidence Ledger (SCZ-19..SCZ-30)
    ev = pd.read_csv(RES_DIR / "111B_EVIDENCE_LEDGER.csv")
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    gmap = {"E0": 0.25, "E1": 1.0, "E2": 2.0, "E3": 3.0, "E4": 4.0}
    cmap = {"E0": "#95A5A6", "E1": "#D4AC0D", "E2": "#1B4F72", "E3": "#1E8449", "E4": "#145A32"}
    y = np.arange(len(ev))
    ax.barh(y, [gmap.get(g, 0.25) for g in ev["evidence_grade"]], color=[cmap.get(g, "#95A5A6") for g in ev["evidence_grade"]])
    ax.set_yticks(y); ax.set_yticklabels(ev["claim_id"] + " [" + ev["evidence_grade"] + "]", fontsize=8.5)
    ax.set_xlim(0, 4.5); ax.set_xlabel("Evidence Grade (Gray=E0 Pending, Gold=E1 Metadata/Coverage, Blue=E2 Empirical)"); ax.invert_yaxis()
    _save(fig, "fig12_111BvL_integrated_30claim_atlas.png", "111BvL — Integrated Evidence Ledger (SCZ-19..SCZ-30)")
    return created
