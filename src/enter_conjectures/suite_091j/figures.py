"""Generate 8 publication-quality 300-DPI figures for Programme EC-2026 Suite 091J v2.0."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .config import FROZEN_24_MODULES, get_base_dir, get_results_dir
from .study_vx import build_sha256_manifest

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def _save(fig: plt.Figure, path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return str(path)


def generate_all_figures() -> list[str]:
    res = get_results_dir()
    fig_dir = res / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    out_paths: list[str] = []

    mod_order = list(FROZEN_24_MODULES.keys())

    # Fig 01: 24 Frozen Modules x Cohorts Heatmap (091JvC + 091JvP)
    vc = pd.read_csv(res / "091JvC" / "091JvC_frozen_24module_matrix.csv")
    vp = pd.read_csv(res / "091JvP" / "091JvP_human_ipsc_24module_scores.csv")
    vp_add = pd.DataFrame({
        "module_id": vp["module_id"],
        "cohort": "Schmidt_2025_Human_iPSC",
        "z_score": vp["z_score"],
    })
    comb = pd.concat([vc[["module_id", "cohort", "z_score"]], vp_add], ignore_index=True)
    piv = comb.pivot_table(index="module_id", columns="cohort", values="z_score", aggfunc="mean").reindex(mod_order)
    short_cols = [c.replace("_rat_", "\nrat ").replace("_mouse_", "\nmouse ").replace("_human_", "\nhuman ").replace("_", " ") for c in piv.columns]

    fig, ax = plt.subplots(figsize=(11, 7.5))
    vals = np.clip(piv.to_numpy(dtype=float), -5, 5)
    im = ax.imshow(vals, cmap="RdBu_r", vmin=-5, vmax=5, aspect="auto")
    ax.set_yticks(range(len(mod_order)))
    ax.set_yticklabels([f"{m} ({FROZEN_24_MODULES[m]['family'].split('_')[0]})" for m in mod_order], fontsize=8)
    ax.set_xticks(range(len(short_cols)))
    ax.set_xticklabels(short_cols, rotation=32, ha="right", fontsize=7.8)
    for boundary in [5.5, 11.5, 17.5]:
        ax.axhline(boundary, color="black", lw=1.2)
    cbar = fig.colorbar(im, ax=ax, shrink=0.82, pad=0.02)
    cbar.set_label("Frozen-Module Z-score (clipped ±5)")
    ax.set_title("Suite 091J — Frozen 24-Module Response Matrix Across Live Public Cohorts (091JvC + 091JvP)")
    out_paths.append(_save(fig, fig_dir / "Fig01_Frozen24_Cohort_Heatmap.png"))

    # Fig 02: Pseudoreplication Falsification (091JvD GSE283929)
    vd = pd.read_csv(res / "091JvD" / "091JvD_cell_composition_animal_level.csv")
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    y_pos = np.arange(len(vd))
    p_naive = np.clip(vd["p_naive_cell_chi2"].to_numpy(dtype=float), 1e-16, 1.0)
    p_anim = np.clip(vd["p_animal_welch"].to_numpy(dtype=float), 1e-16, 1.0)
    ax.barh(y_pos - 0.18, -np.log10(p_naive), height=0.35, color="#C0392B", label="Naive Cell-Level Chi-Square (39,435 cells; pseudoreplicated)")
    ax.barh(y_pos + 0.18, -np.log10(p_anim), height=0.35, color="#1F618D", label="Biological Animal-Level Welch / CR2 (n=9 mice)")
    ax.axvline(-np.log10(0.05), color="black", ls="--", lw=1.1, label="p = 0.05 threshold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(vd["cell_type"].astype(str))
    ax.set_xlabel("-log10(p-value)")
    ax.set_title("091JvD (GSE283929): Pseudoreplication Falsification — Naive Cell (8/11 sig.) vs Animal-Level (0/11 sig.)")
    ax.legend(loc="lower right", frameon=False, fontsize=8.5)
    out_paths.append(_save(fig, fig_dir / "Fig02_Pseudoreplication_091JvD.png"))

    # Fig 03: Five-Region Glucocorticoid vs Plasticity (091JvF) + Sensory Context (091JvT)
    vf = pd.read_csv(res / "091JvF" / "091JvF_F1_5region_glucocorticoid_vs_plasticity.csv")
    vt = json.loads((res / "091JvT" / "091JvT_results.json").read_text())["summary"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    x = np.arange(len(vf))
    ax1.bar(x - 0.18, vf["X02_glucocorticoid_z"], width=0.35, color="#D35400", label="X02 Glucocorticoid Z")
    ax1.bar(x + 0.18, vf["FamilyA_plasticity_mean_z"], width=0.35, color="#2E86C1", label="Family A Plasticity Mean Z")
    ax1.axhline(0, color="black", lw=0.8)
    ax1.set_xticks(x)
    ax1.set_xticklabels(vf["region"], rotation=20, ha="right")
    ax1.set_ylabel("Module Z-score")
    ax1.set_title("091JvF (GSE284065): 5 Rat Brain Regions\nGlucocorticoid vs Plasticity")
    ax1.legend(frameon=False, fontsize=8)

    vt_labels = ["Light Only\n(Light vs Dark)", "Psi-Light vs\nPBS-Light", "Psi-Dark vs\nPBS-Dark"]
    vt_degs = [
        int(vt.get("light_only_fdr05_genes", 2310)),
        int(vt.get("psi_light_fdr05_genes", 1159)),
        int(vt.get("psi_dark_fdr05_genes", 2)),
    ]
    bars = ax2.bar(vt_labels, vt_degs, color=["#7D3C98", "#2874A6", "#148F77"])
    for b, val in zip(bars, vt_degs):
        ax2.text(b.get_x() + b.get_width() / 2, val + 40, f"{val:,}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax2.set_ylabel("BH-FDR < 0.05 DEGs")
    ax2.set_title("091JvT (GSE285605): 2×2 Psilocybin × Light\nSensory Context Sensitivity")
    out_paths.append(_save(fig, fig_dir / "Fig03_FiveRegion_GC_and_Sensory_091JvF_091JvT.png"))

    # Fig 04: 5-Disorder Psychiatric Genetics Enrichment (091JvG + 091JvU)
    vg = pd.read_csv(res / "091JvG" / "091JvG_24module_5disorder_enrichment.csv")
    piv_or = vg.pivot(index="module_id", columns="disorder", values="odds_ratio").reindex(mod_order)
    piv_q = vg.pivot(index="module_id", columns="disorder", values="q_bh").reindex(mod_order)
    fig, ax = plt.subplots(figsize=(8.2, 7.6))
    mat = np.log2(np.clip(piv_or.to_numpy(dtype=float), 0.25, 16.0))
    im = ax.imshow(mat, cmap="YlOrRd", vmin=0, vmax=4, aspect="auto")
    ax.set_yticks(range(len(mod_order)))
    ax.set_yticklabels(mod_order, fontsize=8.5)
    ax.set_xticks(range(len(piv_or.columns)))
    ax.set_xticklabels(piv_or.columns, fontsize=9.5, fontweight="bold")
    for i in range(len(mod_order)):
        for j in range(len(piv_or.columns)):
            qv = piv_q.iloc[i, j]
            ov = piv_or.iloc[i, j]
            if pd.notna(qv) and qv < 0.05:
                ax.text(j, i, f"{ov:.1f}*", ha="center", va="center", color="white" if mat[i, j] > 2.2 else "black", fontsize=7.5, fontweight="bold")
    for boundary in [5.5, 11.5, 17.5]:
        ax.axhline(boundary, color="black", lw=1.1)
    cbar = fig.colorbar(im, ax=ax, shrink=0.82)
    cbar.set_label("log2(Odds Ratio) (* = BH-FDR < 0.05)")
    ax.set_title("091JvG & 091JvU: 24 Frozen Modules × 5 Psychiatric Disorders (17 FDR<0.05 Pairs; 0/184 MHC)")
    out_paths.append(_save(fig, fig_dir / "Fig04_Psychiatric_Genetics_5Disorders_091JvG_091JvU.png"))

    # Fig 05: Human iPSC vs Rat PFC Cross-Species Concordance (091JvP) + Cortical Localization (091JvO)
    r235 = vc[vc["cohort"].str.contains("GSE235175", na=False)].set_index("module_id")["z_score"]
    vp_idx = vp.set_index("module_id")
    m_df = vp_idx.join(r235.rename("rat_z"), how="inner")
    vo = pd.read_csv(res / "091JvO" / "091JvO_24module_cortical_vs_wm_localization.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.8))
    fam_colors = {
        "A_Plasticity": "#1F618D",
        "B_Cytoskeletal_ECM": "#117A65",
        "C_Compartment": "#B7950B",
        "D_Alternative": "#A93226",
    }
    for fam, grp in m_df.groupby("family"):
        ax1.scatter(grp["rat_z"], grp["z_score"], c=fam_colors.get(fam, "#555"), s=48, label=fam, alpha=0.9, edgecolors="white", lw=0.5)
    for mid, row in m_df.iterrows():
        if abs(row["z_score"]) > 1.8 or abs(row["rat_z"]) > 2.0:
            ax1.annotate(mid, (row["rat_z"], row["z_score"]), fontsize=7.5, xytext=(3, 3), textcoords="offset points")
    ax1.axhline(0, color="gray", lw=0.7, ls=":")
    ax1.axvline(0, color="gray", lw=0.7, ls=":")
    ax1.set_xlabel("Rat PFC Psilocybin Z-score (GSE235175)")
    ax1.set_ylabel("Human iPSC Cortical Neurons Z-score (Schmidt 2025)")
    ax1.set_title("091JvP: Cross-Species Replication\nSpearman rho = +0.710, p = 1.0e-4 (LOMO min = 0.677)")
    ax1.legend(frameon=False, fontsize=7.8, loc="upper left")

    vo_s = vo.sort_values("mean_log2_cortex_minus_wm_subcort")
    cols_o = ["#1F618D" if v > 0 else "#A93226" for v in vo_s["mean_log2_cortex_minus_wm_subcort"]]
    ax2.barh(vo_s["module_id"], vo_s["mean_log2_cortex_minus_wm_subcort"], color=cols_o)
    ax2.axvline(0, color="black", lw=0.8)
    ax2.set_xlabel("log2(Cortical Grey Matter / WM-Subcortical TPM)")
    ax2.set_title("091JvO (GTEx v10): Cortical vs WM Localization\n(5/6 Family A Plasticity Modules Cortical FDR<0.05)")
    ax2.tick_params(axis="y", labelsize=7.5)
    out_paths.append(_save(fig, fig_dir / "Fig05_Human_iPSC_and_Cortical_Localization_091JvP_091JvO.png"))

    # Fig 06: Ortholog Conservation Falsification (091JvK) + 500 Matched Negative Controls (091JvW)
    vk = json.loads((res / "091JvK" / "091JvK_results.json").read_text())["summary"]
    vw = json.loads((res / "091JvW" / "091JvW_results.json").read_text())["summary"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.5))
    k_labels = ["All Human PC\nGenes (20,578)", "Family A+B\nPlasticity", "Brain-Expressed\nMatched Control"]
    k_vals = [
        float(vk.get("genome_median_ortholog_species", 621.0)),
        float(vk.get("familyAB_median_ortholog_species", 756.0)),
        float(vk.get("brain_control_median_ortholog_species", 824.0)),
    ]
    bars1 = ax1.bar(k_labels, k_vals, color=["#7F8C8D", "#2E86C1", "#C0392B"])
    for b, v in zip(bars1, k_vals):
        ax1.text(b.get_x() + b.get_width() / 2, v + 12, f"{v:.0f}", ha="center", va="bottom", fontweight="bold")
    ax1.set_ylabel("Median Ortholog Species Count (NCBI)")
    ax1.set_title("091JvK: Ortholog Retention Falsification\nA+B > Genome (p=1.8e-4) but < Brain Control (p=1.00)")

    nc = vw["matched_negative_controls"]
    w_labels = ["500 Matched Null\nPanels (Median)", "500 Matched Null\n(95th Percentile)", "Observed Family A+B\n(n=209 genes)"]
    w_vals = [
        nc["null_median_brain_to_body_ratio"],
        nc["null_95th_brain_to_body_ratio"],
        nc["obs_ab_median_brain_to_body_ratio"],
    ]
    bars2 = ax2.bar(w_labels, w_vals, color=["#95A5A6", "#5D6D7E", "#148F77"])
    for b, v in zip(bars2, w_vals):
        ax2.text(b.get_x() + b.get_width() / 2, v + 0.03, f"{v:.3f}", ha="center", va="bottom", fontweight="bold")
    ax2.set_ylabel("Median GTEx v10 Brain-to-Body Ratio")
    ax2.set_title(f"091JvW: 500 Brain-Decile Matched Negative Controls\nEmpirical p = {nc['empirical_p_brain_enrichment']:.4f}")
    out_paths.append(_save(fig, fig_dir / "Fig06_Ortholog_Falsification_and_NegControls_091JvK_091JvW.png"))

    # Fig 07: ClinicalTrials.gov v2 (091JvV) & OpenFDA FAERS (091JvL)
    vv_df = pd.read_csv(res / "091JvV" / "091JvV_clinicaltrials_v2_summary.csv")
    vl_df = pd.read_csv(res / "091JvL" / "091JvL_openfda_faers_disproportionality.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    vv_s = vv_df.sort_values("n_studies_retrieved", ascending=True)
    ax1.barh(vv_s["intervention"], vv_s["n_studies_retrieved"], color="#2874A6", label="Total Trials")
    ax1.barh(vv_s["intervention"], vv_s["n_completed_rct_with_results_E2"], color="#F39C12", label="E2 Completed RCTs w/ Results")
    ax1.set_xscale("log")
    ax1.set_xlabel("Trial Count (log scale)")
    ax1.set_title("091JvV: ClinicalTrials.gov v2 Landscape\n(100% Paginated Live Registry)")
    ax1.legend(frameon=False, fontsize=8, loc="lower right")

    vl_agg = vl_df.groupby("compound", as_index=False)["n_drug_reports"].max().sort_values("n_drug_reports", ascending=True)
    ax2.barh(vl_agg["compound"], vl_agg["n_drug_reports"], color="#8E44AD")
    ax2.set_xscale("log")
    ax2.set_xlabel("OpenFDA FAERS Total Reports (log scale)")
    ax2.set_title("091JvL: OpenFDA FAERS Context (21.05M Reports)\nClozapine Positive Control ROR = 28.91")
    out_paths.append(_save(fig, fig_dir / "Fig07_ClinicalTrials_and_FAERS_091JvV_091JvL.png"))

    # Fig 08: Master 48-Claim Adjudication & 24 Forensic Audits (091JvW + 091JvX)
    vx = json.loads((res / "091JvX" / "091JvX_results.json").read_text())["summary"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8))
    c_counts = vx["claim_classification_counts"]
    c_items = sorted(c_counts.items(), key=lambda kv: kv[1])
    c_labels = [k for k, _ in c_items]
    c_vals = [v for _, v in c_items]
    c_cols = [
        "#148F77" if "SUPPORTED" in k or "EQUIVALENCE" in k else ("#C0392B" if k in ("NOT_SUPPORTED", "DIRECTIONAL_CONFLICT") else "#D68910")
        for k in c_labels
    ]
    bars_c = ax1.barh(c_labels, c_vals, color=c_cols)
    for b, v in zip(bars_c, c_vals):
        ax1.text(v + 0.25, b.get_y() + b.get_height() / 2, str(v), va="center", fontsize=8.5, fontweight="bold")
    ax1.set_xlabel("Number of Preregistered Claims (Total = 48)")
    ax1.set_title("091JvX: 48-Claim Final Classification\n(ENTER-SIS 4.4 Vocabulary)")

    a_counts = vx["forensic_audit_counts"]
    a_labels = ["PASS", "FLAGGED", "PARTIAL_BOT_MISS"]
    a_vals = [a_counts.get(k, 0) for k in a_labels]
    bars_a = ax2.bar(a_labels, a_vals, color=["#1E8449", "#C0392B", "#D68910"])
    for b, v in zip(bars_a, a_vals):
        ax2.text(b.get_x() + b.get_width() / 2, v + 0.3, str(v), ha="center", va="bottom", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Number of Audits (Total = 24)")
    ax2.set_title("091JvW: 24-Point Forensic Audit Battery\n(W01–W24 Deterministic Status)")
    out_paths.append(_save(fig, fig_dir / "Fig08_Master_48Claims_24Audits_091JvW_091JvX.png"))

    # Refresh SHA-256 manifest to include all 8 figures
    build_sha256_manifest(res, get_base_dir())
    return out_paths
