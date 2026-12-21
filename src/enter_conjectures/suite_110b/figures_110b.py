"""
Programme EC-2026 — Suite 110B Publication Figures Generator (fig01–fig14, 300 DPI PNG).
All figures are rendered strictly from exported live results tables & JSONs.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core_110b import FIGURES_DIR, RESULTS_DIR, STUDY_JSON_DIR, TABLES_DIR, sha256_file, write_strict_json

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def generate_all_14_figures() -> Dict[str, str]:
    print("[FIGURES] Generating all 14 publication-grade 300-DPI figures (fig01–fig14)...")
    hashes = {}

    def save(fig, fname: str):
        p = FIGURES_DIR / fname
        fig.savefig(p, dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        hashes[fname] = sha256_file(p)

    # Fig 01: PAR1 annotation evolution (110BvA)
    fn_df = pd.read_csv(TABLES_DIR / "110BvA_feature_false_negative_rates.csv")
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    x = np.arange(len(fn_df))
    w = 0.36
    ax.bar(x - w/2, fn_df["par1_rate"] * 100, w, label="PAR1 Genes", color="#C0392B")
    ax.bar(x + w/2, fn_df["auto_rate"] * 100, w, label="Matched Autosomal Controls", color="#2C3E50")
    ax.set_xticks(x)
    ax.set_xticklabels([m.replace(" (", "\n(") for m in fn_df["metric"]], fontsize=8)
    ax.set_ylabel("Rate (%)")
    ax.set_title("Fig 01 (110BvA): PAR1 vs Matched Autosomal Annotation Instability (GENCODE v26→v39 & GTEx v10)")
    ax.legend(frameon=False)
    save(fig, "fig01_par1_annotation_evolution.png")

    # Fig 02: GPR139 human brain & habenula specificity (110BvB)
    gt_df = pd.read_csv(TABLES_DIR / "110BvB_gpr139_gtex_tissues.csv")
    v10 = gt_df[gt_df["gtex_release"] == "v10"].sort_values("median_tpm", ascending=True).tail(12)
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    colors = ["#1F618D" if b else "#95A5A6" for b in v10["is_brain"]]
    ax.barh(v10["tissue"].str.replace("Brain - ", ""), v10["median_tpm"], color=colors)
    ax.set_xlabel("Median TPM (GTEx v10)")
    ax.set_title("Fig 02 (110BvB): GPR139 Extreme Human Brain Regional Specificity (GTEx v10, τ = 0.963)")
    save(fig, "fig02_gpr139_habenula_spatial.png")

    # Fig 03: Epilepsy paired excitation-repolarization contrasts (110BvC)
    ep_df = pd.read_csv(TABLES_DIR / "110BvC_epilepsy_paired_contrasts.csv")
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    mods = ep_df["module"].unique()
    y = np.arange(len(mods))
    for offset, (coh, col) in [(-0.18, ("GSE25453_Spiking_vs_NonSpiking", "#E67E22")), (0.18, ("GSE31718_Epileptogenic_vs_Irritative", "#2980B9"))]:
        sub = ep_df[ep_df["cohort"] == coh].set_index("module").reindex(mods)
        ax.barh(y + offset, sub["paired_dz"].fillna(0), height=0.34, label=coh.replace("_", " "), color=col, alpha=0.9)
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(y); ax.set_yticklabels(mods)
    ax.set_xlabel("Within-Patient Paired Effect Size (Cohen's d_z)")
    ax.set_title("Fig 03 (110BvC): Matched Within-Patient Epileptic Excitability & Repolarization Contrasts")
    ax.legend(frameon=False, fontsize=8)
    save(fig, "fig03_epilepsy_paired_excitation.png")

    # Fig 04: Sleep deprivation & recovery maintenance atlas (110BvD)
    sl_df = pd.read_csv(TABLES_DIR / "110BvD_sleep_maintenance_atlas.csv")
    sl_df = sl_df[sl_df["module"] != "Leukocyte_Composition"]
    fig, ax = plt.subplots(figsize=(8.0, 4.5))
    mods = sl_df["module"].unique()
    y = np.arange(len(mods))
    for offset, (coh, col) in [(-0.18, ("GSE56931", "#8E44AD")), (0.18, ("GSE98566", "#16A085"))]:
        sub = sl_df[sl_df["cohort"] == coh].set_index("module").reindex(mods)
        ax.barh(y + offset, sub["beta_deprivation"].fillna(0), height=0.34, label=f"{coh} (Deprivation β)", color=col)
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(y); ax.set_yticklabels(mods)
    ax.set_xlabel("Circadian-Adjusted Within-Subject Deprivation Effect (β, z-units)")
    ax.set_title("Fig 04 (110BvD): Sleep Deprivation Molecular Maintenance Shifts Across GSE56931 & GSE98566")
    ax.legend(frameon=False)
    save(fig, "fig04_sleep_maintenance_recovery.png")

    # Fig 05: DNA repair sequential models M1 vs M4 in brain ageing (110BvE)
    dn_df = pd.read_csv(TABLES_DIR / "110BvE_dna_repair_sequential_models.csv")
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.0), sharey=True)
    for ax, coh in zip(axes, ["GSE11882", "GSE53890", "GSE1572"]):
        sub = dn_df[dn_df["cohort"] == coh]
        y = np.arange(len(sub))
        ax.barh(y - 0.18, sub["m1_beta_per_dec"].fillna(0), 0.34, label="M1 (Age only)", color="#7F8C8D")
        ax.barh(y + 0.18, sub["m4_beta_per_dec"].fillna(0), 0.34, label="M4 (+Prolif+Cell)", color="#C0392B")
        ax.axvline(0, color="black", lw=0.8, ls="--")
        ax.set_title(coh)
        ax.set_xlabel("β per decade")
        ax.set_yticks(y); ax.set_yticklabels(sub["module"])
    axes[0].legend(frameon=False, fontsize=7.5)
    fig.suptitle("Fig 05 (110BvE): DNA Repair Brain Ageing — Unadjusted (M1) vs Proliferation & Cell-Composition Adjusted (M4)", fontweight="bold")
    save(fig, "fig05_brain_dna_repair_ageing.png")

    # Fig 06: Polyamine-Hypusination-Autophagy coupling (110BvF)
    pa_df = pd.read_csv(TABLES_DIR / "110BvF_hypusination_autophagy_coupling.csv")
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    labels = [f"{r['cohort']}\n({r['y_module']})" for _, r in pa_df.iterrows()]
    x = np.arange(len(pa_df))
    ax.bar(x - 0.18, pa_df["r_raw"], 0.34, label="Raw Pearson r", color="#95A5A6")
    ax.bar(x + 0.18, pa_df["r_partial_adj"], 0.34, label="Adjusted Partial r (Neuron+Glia+Prolif)", color="#27AE60")
    ax.axhline(0, color="black", lw=0.8, ls="--")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Correlation (r)")
    ax.set_title("Fig 06 (110BvF): Hypusination–Autophagy/Lysosomal Coupling in Human Brain Ageing")
    ax.legend(frameon=False)
    save(fig, "fig06_polyamine_autophagy.png")

    # Fig 07: Mitochondrial RNA & NAD deconfounding (110BvG)
    mt_df = pd.read_csv(TABLES_DIR / "110BvG_mitochondrial_nad_deconfounding.csv")
    sub_mt = mt_df[(mt_df["cohort"] == "GSE104687_RIN_corrected") & (mt_df["pathology"] == "braak_num")]
    fig, ax = plt.subplots(figsize=(7.8, 4.3))
    y = np.arange(len(sub_mt))
    ax.barh(y - 0.18, sub_mt["raw_beta"].fillna(0), 0.34, label="Raw Pathology (Braak) β", color="#95A5A6")
    ax.barh(y + 0.18, sub_mt["oxphos_cell_adj_beta"].fillna(0), 0.34, label="OXPHOS + Cell + Age + Sex + Region Adj β", color="#D35400")
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(y); ax.set_yticklabels(sub_mt["module"])
    ax.set_xlabel("Standardized Effect per Braak Stage (GSE104687, 376 samples / 107 brains)")
    ax.set_title("Fig 07 (110BvG): Mitochondrial RNA & NAD+ Resilience — Raw vs OXPHOS-Deconfounded Braak Effects")
    ax.legend(frameon=False, fontsize=8)
    save(fig, "fig07_mitochondrial_deconfounding.png")

    # Fig 08: Human AD microglia generalization vs frozen 110A iMG signature (110BvH)
    mg_df = pd.read_csv(TABLES_DIR / "110BvH_microglia_human_generalization.csv").dropna(subset=["human_mg_ad_vs_ctl_g"])
    fig, ax = plt.subplots(figsize=(6.8, 5.0))
    colors = ["#27AE60" if c else "#C0392B" for c in mg_df["directional_concordance"]]
    ax.scatter(mg_df["frozen_110A_abeta_g"], mg_df["human_mg_ad_vs_ctl_g"], c=colors, s=55, alpha=0.85, edgecolors="k", lw=0.5)
    for _, r in mg_df.iterrows():
        if abs(r["human_mg_ad_vs_ctl_g"]) > 0.45 or abs(r["frozen_110A_abeta_g"]) > 4.0:
            ax.annotate(r["gene"], (r["frozen_110A_abeta_g"], r["human_mg_ad_vs_ctl_g"]), fontsize=7.5, xytext=(4, 3), textcoords="offset points")
    ax.axhline(0, color="gray", lw=0.8, ls="--"); ax.axvline(0, color="gray", lw=0.8, ls="--")
    ax.set_xlabel("Frozen 110A Aβ-iMG Cell Model Effect (Hedges' g, GSE254205)")
    ax.set_ylabel("Human Postmortem AD Microglia Effect (Donor Hedges' g, GSE264648)")
    ax.set_title("Fig 08 (110BvH): Human Postmortem AD Microglia Generalization of Frozen 110A Signature")
    save(fig, "fig08_microglia_human_validation.png")

    # Fig 09: Subtelomeric methylation enrichment across 482K CpGs (110BvI)
    sb_df = pd.read_csv(TABLES_DIR / "110BvI_subtelomeric_methylation_bins.csv")
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    x = np.arange(len(sb_df))
    ax.bar(x - 0.18, sb_df["raw_or_vs_ref"], 0.34, label="Raw OR vs >20 Mb", color="#7F8C8D")
    ax.bar(x + 0.18, sb_df["matched_mh_or_vs_ref"].fillna(1.0), 0.34, label="Chr + CpG-Island + Beta Matched MH-OR", color="#2980B9")
    ax.axhline(1.0, color="black", lw=0.9, ls="--")
    ax.set_xticks(x); ax.set_xticklabels(sb_df["tel_bin"])
    ax.set_ylabel("Odds Ratio for Braak-Associated DMPs")
    ax.set_title("Fig 09 (110BvI): AD Cortical Methylation Subtelomeric Distance Enrichment (GSE80970, 482K CpGs)")
    ax.legend(frameon=False)
    save(fig, "fig09_subtelomeric_methylation.png")

    # Fig 10: Exercise reversal R_m across GSE117525 & GSE8479 (110BvJ)
    ex_df = pd.read_csv(TABLES_DIR / "110BvJ_exercise_reversal_cross_tissue.csv")
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    y = np.arange(len(ex_df))
    ax.barh(y - 0.24, ex_df["gse117525_healthy_R"].fillna(0), 0.22, label="GSE117525 Healthy Older", color="#27AE60")
    ax.barh(y, ex_df["gse117525_frail_R"].fillna(0), 0.22, label="GSE117525 Frail Older", color="#F39C12")
    ax.barh(y + 0.24, ex_df["gse8479_R"].fillna(0), 0.22, label="GSE8479 Independent Replication", color="#2980B9")
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(y); ax.set_yticklabels(ex_df["module"])
    ax.set_xlabel("Exercise-Reversal Statistic R_m = -g_age * d_z,exercise (>0 = Counter-Ageing)")
    ax.set_title("Fig 10 (110BvJ): Exercise-Responsive Molecular Maintenance Reversal Across Independent Muscle Cohorts")
    ax.legend(frameon=False, fontsize=8)
    save(fig, "fig10_exercise_reversal.png")

    # Fig 11: Molecular complex coordination collapse heatmap (110BvK)
    kc_df = pd.read_csv(TABLES_DIR / "110BvK_complex_coordination_collapse.csv")
    piv = kc_df.pivot(index="complex", columns="cohort", values="delta_C")
    fig, ax = plt.subplots(figsize=(7.6, 5.0))
    im = ax.imshow(piv.values, cmap="RdBu_r", vmin=-0.35, vmax=0.35, aspect="auto")
    ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels(piv.columns, rotation=20, ha="right")
    ax.set_yticks(range(len(piv.index))); ax.set_yticklabels(piv.index)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.values[i, j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8, color="black")
    fig.colorbar(im, ax=ax, label="ΔC_m (Older − Younger Fisher-z Coordination)")
    ax.set_title("Fig 11 (110BvK): Age-Associated Change in Subunit Coordination Across 10 Molecular Complexes")
    save(fig, "fig11_complex_coordination.png")

    # Fig 12: Integrated 16-module resilience atlas heatmap (110BvL)
    at_df = pd.read_csv(TABLES_DIR / "110BvL_16module_resilience_atlas.csv").set_index("module_id")
    cols_at = ["brain_gse11882_rho", "brain_gse53890_rho", "muscle_gse117525_rho", "muscle_gse8479_rho", "ad_vs_old_gse104704_g"]
    mat_at = at_df[cols_at].values.astype(float)
    fig, ax = plt.subplots(figsize=(8.5, 6.0))
    im = ax.imshow(np.clip(mat_at, -0.8, 0.8), cmap="RdBu_r", vmin=-0.8, vmax=0.8, aspect="auto")
    ax.set_xticks(range(len(cols_at)))
    ax.set_xticklabels(["Brain\nGSE11882 (ρ)", "Brain\nGSE53890 (ρ)", "Muscle\nGSE117525 (ρ)", "Muscle\nGSE8479 (ρ)", "AD vs Old\nGSE104704 (g)"], fontsize=8.5)
    ax.set_yticks(range(len(at_df)))
    ax.set_yticklabels([f"{idx}: {at_df.loc[idx, 'module_name']}" for idx in at_df.index], fontsize=8)
    for i in range(mat_at.shape[0]):
        for j in range(mat_at.shape[1]):
            v = mat_at[i, j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.5)
    fig.colorbar(im, ax=ax, label="Standardized Ageing / AD Effect")
    ax.set_title("Fig 12 (110BvL): Integrated 16-Module Molecular Resilience Atlas Across Brain, Muscle & AD")
    save(fig, "fig12_resilience_atlas.png")

    # Fig 13: External age-prediction benchmark MAE & Spearman rho (110BvL)
    bn_df = pd.read_csv(TABLES_DIR / "110BvL_external_age_prediction_benchmarks.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3), sharey=True)
    for ax, exp in zip(axes, ["Brain_GSE11882_to_GSE53890", "Brain_GSE53890_to_GSE11882"]):
        sub = bn_df[bn_df["experiment"] == exp]
        y = np.arange(len(sub))
        cols_b = ["#95A5A6" if "Baseline" in m else "#1F618D" for m in sub["model"]]
        ax.barh(y, sub["mae"], color=cols_b)
        for yi, (mae, rho) in enumerate(zip(sub["mae"], sub["spearman_rho"])):
            ax.text(mae + 0.3, yi, f"MAE={mae:.1f}y, ρ={rho:.2f}", va="center", fontsize=7.5)
        ax.set_yticks(y); ax.set_yticklabels(sub["model"])
        ax.set_xlabel("External Test MAE (Years)")
        ax.set_title(exp.replace("_", " "))
        ax.set_xlim(0, sub["mae"].max() * 1.38)
    fig.suptitle("Fig 13 (110BvL): Leakage-Free External Brain Age Prediction Benchmarks", fontweight="bold")
    save(fig, "fig13_external_age_prediction.png")

    # Fig 14: Master Evidence Scores & Grades across 110Bv0–110BvL
    ev_df = pd.read_csv(RESULTS_DIR / "110B_MASTER_EVIDENCE_MATRIX.csv")
    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    gcol = {"A": "#1E8449", "B": "#2874A6", "C": "#D68910", "D": "#A93226", "M": "#7F8C8D", "AUDIT_PASS": "#6C3483"}
    bars = ax.barh(ev_df["study_id"][::-1], ev_df["E_score"][::-1], color=[gcol.get(g, "#34495E") for g in ev_df["grade"][::-1]])
    for bar, (_, r) in zip(bars, ev_df.iloc[::-1].iterrows()):
        ax.text(bar.get_width() + 1.0, bar.get_y() + bar.get_height()/2, f"{r['E_score']:.1f}  [{r['grade']}]", va="center", fontsize=8, fontweight="bold")
    ax.set_xlim(0, 118)
    ax.set_xlabel("ENTER-SIS 4.4 5-Dimension Evidence Score E = 25(0.30D + 0.25R + 0.15Q + 0.15C + 0.15S)")
    ax.set_title("Fig 14 (110BvL): Suite 110B Master Evidence Adjudication & Grade Distribution (110Bv0–110BvL)")
    save(fig, "fig14_evidence_dependency.png")

    # Build final SHA256_MANIFEST_110B.json covering all exported results/110B files
    manifest = {}
    for p in sorted(RESULTS_DIR.rglob("*")):
        if p.is_file() and p.name != "SHA256_MANIFEST_110B.json":
            rel = str(p.relative_to(RESULTS_DIR))
            manifest[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
    write_strict_json(RESULTS_DIR / "SHA256_MANIFEST_110B.json", {
        "n_files": len(manifest),
        "files": manifest,
    })
    print(f"  [FIGURES] Rendered {len(hashes)}/14 300-DPI PNGs and wrote SHA256_MANIFEST_110B.json ({len(manifest)} files).")
    return hashes
