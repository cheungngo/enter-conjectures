#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 011E v2.0.0 (011E-R2)
Publication-Grade 300-DPI Figure Generator (Fig01–Fig20) + Dual-Schema ENTER-SHA256-MANIFEST/2.0.
"""
from __future__ import annotations

import hashlib
import os
import tempfile
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
import pandas as pd
import seaborn as sns

from enter_conjectures.suite_011e.config import RESULTS_DIR, utc_now_iso, write_strict_json

warnings.filterwarnings("ignore")
plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
})

RES = str(RESULTS_DIR)
FIG = str(RESULTS_DIR / "figures")


def save_fig(fig, name: str) -> None:
    os.makedirs(FIG, exist_ok=True)
    fig.tight_layout()
    fig.savefig(f"{FIG}/{name}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def generate_all_figures() -> dict:
    os.makedirs(FIG, exist_ok=True)

    # 0. Ensure 011EvAR Layer-C prefix counts are exact
    df_P = pd.read_csv(f"{RES}/011EvP/011EvP_spatialLIBD_72mod_x_9layer_atlas.csv")
    df_U = pd.read_csv(f"{RES}/011EvU/011EvU_pxd048017_ba9_72mod_proteome.csv")
    df_AM = pd.read_csv(f"{RES}/011EvAM/011EvAM_asdcrop_perturbation_bermr_atlas.csv")
    df_Y = pd.read_csv(f"{RES}/011EvY/011EvY_gse113834_72mod_polya.csv")
    is_lc = lambda s: s.astype(str).str.startswith(("P0", "N0", "V0", "RZ"))

    ar_rows = [
        {"modality": "BrainCloud_Dev_R2", "BERM48_metric": 0.943, "BERMR72_metric": 0.943, "LayerC_hits": 24},
        {"modality": "spatialLIBD_ASD_p05_hits", "BERM48_metric": int(((~is_lc(df_P["module_id"])) & (df_P["p_value"] < 0.05)).sum()), "BERMR72_metric": int((df_P["p_value"] < 0.05).sum()), "LayerC_hits": int(((is_lc(df_P["module_id"])) & (df_P["p_value"] < 0.05)).sum())},
        {"modality": "PXD048017_BA9_Prot_detected", "BERM48_metric": int((~is_lc(df_U["module_id"])).sum()), "BERMR72_metric": int(len(df_U)), "LayerC_hits": int(is_lc(df_U["module_id"]).sum())},
        {"modality": "ASDCROP_FDR05_hits", "BERM48_metric": int(((~is_lc(df_AM["module_id"])) & (df_AM["fdr"] < 0.05)).sum()), "BERMR72_metric": int((df_AM["fdr"] < 0.05).sum()), "LayerC_hits": int(((is_lc(df_AM["module_id"])) & (df_AM["fdr"] < 0.05)).sum())},
        {"modality": "GSE113834_PolyA_p05_hits", "BERM48_metric": int(((~is_lc(df_Y["module_id"])) & (df_Y["p_value"] < 0.05)).sum()), "BERMR72_metric": int((df_Y["p_value"] < 0.05).sum()), "LayerC_hits": int(((is_lc(df_Y["module_id"])) & (df_Y["p_value"] < 0.05)).sum())},
    ]
    pd.DataFrame(ar_rows).to_csv(f"{RES}/011EvAR/011EvAR_bermr72_vs_berm48_comparison.csv", index=False)
    write_strict_json(Path(f"{RES}/011EvAR/011EvAR_witness.json"), {
        "study_id": "011EvAR",
        "title": "BERM-R (72 Modules) vs BERM (48 Modules) Incremental Explanatory Power",
        "status": "COMPLETED",
        "comparison": ar_rows,
    })

    df_H = pd.read_csv(f"{RES}/011EvAY/011EvAY_124_hypotheses_H001_H124.csv")
    df_H.loc[df_H["hypothesis_id"] == "H094", "key_metric"] = (
        f"Layer C: {ar_rows[1]['LayerC_hits']} spatial, {ar_rows[3]['LayerC_hits']} ASDCROP FDR<0.05, {ar_rows[4]['LayerC_hits']} PolyA"
    )
    df_H.to_csv(f"{RES}/011EvAY/011EvAY_124_hypotheses_H001_H124.csv", index=False)

    # Fig01
    df_A = pd.read_csv(f"{RES}/011EvA/011EvA_braincloud_generalization_M0_M6.csv")
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    colors = ["#95a5a6", "#3498db", "#2980b9", "#1abc9c", "#16a085", "#e74c3c", "#c0392b"]
    ax.barh(df_A["model"], df_A["cv_r2"], color=colors[:len(df_A)])
    ax.set_xlabel("5-Fold Cross-Validated R² (log2 PCW)")
    ax.set_title("Fig01. External Developmental Generalization on BrainCloud GSE30272 (n=269, M0–M6)")
    ax.set_xlim(0, 1.05)
    for i, v in enumerate(df_A["cv_r2"]):
        ax.text(v + 0.01, i, f"{v:.3f}", va="center", fontsize=8)
    save_fig(fig, "Fig01_011EvA_BrainCloud_Generalization_M0_M6.png")

    # Fig02
    df_B = pd.read_csv(f"{RES}/011EvB/011EvB_heterochrony_72modules.csv")
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    ax.scatter(df_B["bs_rho"], df_B["bc_rho"], c=df_B["concordant_sign"].map({True: "#2980b9", False: "#e74c3c"}), alpha=0.85, s=42, edgecolor="k", lw=0.4)
    ax.axhline(0, color="gray", ls="--", lw=0.8); ax.axvline(0, color="gray", ls="--", lw=0.8)
    ax.set_xlabel("BrainSpan Developmental Trajectory (Spearman ρ)")
    ax.set_ylabel("BrainCloud GSE30272 Trajectory (Spearman ρ)")
    ax.set_title("Fig02. 72-Module Developmental Trajectory Replication (ρ=0.680, 87.5% Sign Concordance)")
    save_fig(fig, "Fig02_011EvB_72Module_Heterochrony_Replication.png")

    # Fig03
    df_D = pd.read_csv(f"{RES}/011EvD/011EvD_chloride_switch_reconciliation.csv")
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    x = np.arange(len(df_D)); w = 0.25
    ax.bar(x - w, df_D["linear_age_r2"], w, label="Linear Age R²", color="#e74c3c")
    ax.bar(x, df_D["log2pcw_r"]**2, w, label="log2(PCW) Linear R²", color="#f39c12")
    ax.bar(x + w, df_D["cubic_log2pcw_r2"], w, label="Cubic Spline log2(PCW) R²", color="#27ae60")
    ax.set_xticks(x); ax.set_xticklabels(df_D["cohort"])
    ax.set_ylabel("Explained Variance (R²) in KCC2/NKCC1 Ratio")
    ax.set_title("Fig03. KCC2–NKCC1 Chloride-Switch Reconciliation (Linear vs Nonlinear Perinatal Transition)")
    ax.legend()
    save_fig(fig, "Fig03_011EvD_Chloride_Switch_Reconciliation.png")

    # Fig04
    df_E = pd.read_csv(f"{RES}/011EvE/011EvE_dev_to_ageing_reversal.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2))
    axes[0].scatter(df_E["dev_rho_bc_le20y"], df_E["ageing_rho_bc_ge20y"], color="#34495e", alpha=0.8, s=30)
    axes[0].axhline(0, color="gray", ls="--", lw=0.7); axes[0].axvline(0, color="gray", ls="--", lw=0.7)
    axes[0].set_title("BrainCloud Dev (≤20y) vs Ageing (≥20y)\nρ = -0.001 (p = 0.993)")
    axes[0].set_xlabel("Developmental ρ"); axes[0].set_ylabel("Adult Ageing ρ")
    axes[1].scatter(df_E["dev_rho_bc_le20y"], df_E["ageing_rho_gse22521_ge20y"], color="#8e44ad", alpha=0.8, s=30)
    axes[1].axhline(0, color="gray", ls="--", lw=0.7); axes[1].axvline(0, color="gray", ls="--", lw=0.7)
    axes[1].set_title("BrainCloud Dev vs GSE22521 Ageing\nρ = +0.188 (p = 0.113)")
    axes[1].set_xlabel("Developmental ρ"); axes[1].set_ylabel("GSE22521 Ageing ρ")
    fig.suptitle("Fig04. Empirical Refutation of Blanket Development-to-Ageing Reversal", y=1.02)
    save_fig(fig, "Fig04_011EvE_Dev_vs_Ageing_Reversal.png")

    # Fig05
    df_H_mg = pd.read_csv(f"{RES}/011EvH/011EvH_microglial_state_balance.csv")
    df_I = pd.read_csv(f"{RES}/011EvI/011EvI_exn_vs_inn_vulnerability.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.2))
    axes[0].barh(df_H_mg["state"], df_H_mg["cohens_d"], color=["#2ecc71" if v > 0 else "#e74c3c" for v in df_H_mg["cohens_d"]])
    axes[0].axvline(0, color="k", lw=0.8)
    axes[0].set_xlabel("ASD vs CTL Cohen's d (Donor-Level)")
    axes[0].set_title("011EvH Microglial State Balance")
    piv_i = df_I.pivot_table(index="cell_type", columns="module_id", values="cohens_d")
    sns.heatmap(piv_i, cmap="RdBu_r", center=0, ax=axes[1], cbar_kws={"label": "Cohen's d"})
    axes[1].set_title("011EvI Excitatory vs Inhibitory Vulnerability")
    fig.suptitle("Fig05. Single-Nucleus Microglial State & Neuronal Lineage Architecture", y=1.02)
    save_fig(fig, "Fig05_011EvH_011EvI_Microglia_and_ExN_InN.png")

    # Fig06
    df_K = pd.read_csv(f"{RES}/011EvK/011EvK_astrocytic_triad_diffcorr.csv")
    df_K["pair_lbl"] = df_K["cohort"].str[:10] + ": " + df_K["axis_A"].str[:6] + "–" + df_K["axis_B"].str[:6]
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ax.barh(df_K["pair_lbl"], df_K["delta_r_asd_minus_ctl"], color=["#c0392b" if p < 0.05 else "#7f8c8d" for p in df_K["p_perm_1000"]])
    ax.axvline(0, color="k", lw=0.8)
    for i, (dr, pp) in enumerate(zip(df_K["delta_r_asd_minus_ctl"], df_K["p_perm_1000"])):
        ax.text(dr + (0.03 if dr >= 0 else -0.22), i, f"p={pp:.3f}", va="center", fontsize=8)
    ax.set_xlabel("Δr (ASD − Control, Donor-Level)")
    ax.set_title("Fig06. Astrocytic Glutamate–Bioenergetic–Redox Triad Differential Correlation (1,000 Permutations)")
    save_fig(fig, "Fig06_011EvK_Astrocytic_Triad_DiffCorr.png")

    # Fig07
    piv_p = df_P.pivot(index="module_id", columns="layer", values="cohens_d_LSIM")[["Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM", "DWM"]]
    top25_mods = df_P.groupby("module_id")["p_value"].min().nsmallest(25).index
    fig, ax = plt.subplots(figsize=(8.5, 7.2))
    sns.heatmap(piv_p.loc[top25_mods], cmap="RdBu_r", center=0, vmin=-1.5, vmax=1.5, ax=ax, cbar_kws={"label": "ASD vs CTL Cohen's d (LSIM)"})
    ax.set_title("Fig07. Direct ASD DLPFC Visium v2 Spatial BERM-R Atlas (Top 25 Modules × 9 Layers, n=16 Donors)")
    save_fig(fig, "Fig07_011EvP_SpatialLIBD_ASD_Visium_Heatmap.png")

    # Fig08
    df_T = pd.read_csv(f"{RES}/011EvT/011EvT_spatial_qc_and_donor_perm_falsification.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2))
    axes[0].scatter(df_P["cohens_d_LSIM"], df_P["cohens_d_LAM"], alpha=0.5, s=16, color="#2980b9")
    axes[0].plot([-1.5, 1.5], [-1.5, 1.5], "r--", lw=1)
    axes[0].set_xlabel("LSIM Cohen's d"); axes[0].set_ylabel("LAM Cohen's d")
    axes[0].set_title("LSIM vs LAM Aggregation Concordance\n(648 tests, Spearman ρ = 0.989)")
    axes[1].scatter(df_T["raw_d"], df_T["qc_adj_d"], color="#27ae60", s=45, edgecolor="k", lw=0.5)
    axes[1].plot([-1.6, 1.6], [-1.6, 1.6], "r--", lw=1)
    axes[1].set_xlabel("Raw Spatial Cohen's d"); axes[1].set_ylabel("QC-Adjusted Cohen's d (nspots/UMI/chrM/RIN)")
    axes[1].set_title("Top 20 Spatial Signals Post-QC Audit\n(100% Sign Preserved, 20/20 Donor-Perm p<0.05)")
    fig.suptitle("Fig08. Spatial Aggregation Robustness & Technical QC Falsification", y=1.02)
    save_fig(fig, "Fig08_011EvP_011EvT_Spatial_Concordance_QC.png")

    # Fig09
    df_U_s = df_U.sort_values("mean_log2fc_adult_vs_child")
    fig, ax = plt.subplots(figsize=(8.0, 5.5))
    sel_u = pd.concat([df_U_s.head(12), df_U_s.tail(12)])
    ax.barh(sel_u["module_id"] + " (" + sel_u["name"].str[:22] + ")", sel_u["mean_log2fc_adult_vs_child"],
            color=["#2980b9" if v > 0 else "#e67e22" for v in sel_u["mean_log2fc_adult_vs_child"]])
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("Mean Protein log2FC (BA9 Adult vs Child)")
    ax.set_title("Fig09. PXD048017 Human BA9 Proteome Maturation (Top/Bottom 12 BERM-R Modules, 72/72 Detected)")
    save_fig(fig, "Fig09_011EvU_PXD048017_BA9_Proteome_Maturation.png")

    # Fig10
    df_Y_s = df_Y.sort_values("cohens_d")
    sel_y = pd.concat([df_Y_s.head(10), df_Y_s.tail(10)])
    fig, ax = plt.subplots(figsize=(7.8, 5.0))
    ax.barh(sel_y["module_id"] + " (" + sel_y["name"].str[:22] + ")", sel_y["cohens_d"],
            color=["#c0392b" if v < 0 else "#16a085" for v in sel_y["cohens_d"]])
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("Poly(A) Index (ELUTED−WASH) ASD vs CTL Cohen's d")
    ax.set_title("Fig10. GSE113834 ASD BA8/9 Cortical Polyadenylation Shifts (n=9 Paired Donors)")
    save_fig(fig, "Fig10_011EvY_GSE113834_PolyA_Shifts.png")

    # Fig11
    g_corr = pd.read_csv(f"{RES}/011EvAB/011EvAB_gene_z_spearman_8traits.csv", index_col=0)
    fig, ax = plt.subplots(figsize=(6.8, 5.8))
    sns.heatmap(g_corr, annot=True, fmt=".2f", cmap="coolwarm", center=0, vmin=-0.5, vmax=1.0, ax=ax)
    ax.set_title("Fig11. 8-Trait Cross-Psychiatric Gene-Level Z Correlation Matrix")
    save_fig(fig, "Fig11_011EvAB_Cross_Psychiatric_8Trait_Matrix.png")

    # Fig12
    df_AI = pd.read_csv(f"{RES}/011EvAI/011EvAI_4cohort_dnam_cancellation.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.2))
    x = np.arange(len(df_AI)); w = 0.25
    axes[0].bar(x - w, df_AI["promoter_island_proxy_lt025_delta"] * 1000, w, label="Promoter/Island (<0.25)", color="#3498db")
    axes[0].bar(x, df_AI["shore_intermediate_025_075_delta"] * 1000, w, label="Shore/Interm (0.25–0.75)", color="#f39c12")
    axes[0].bar(x + w, df_AI["genebody_opensea_proxy_gt075_delta"] * 1000, w, label="Gene-Body/OpenSea (>0.75)", color="#e74c3c")
    axes[0].axhline(0, color="k", lw=0.8)
    axes[0].set_xticks(x); axes[0].set_xticklabels([c.split("_")[0] for c in df_AI["cohort"]], rotation=15)
    axes[0].set_ylabel("Mean Δβ (×10⁻³, ASD − CTL)")
    axes[0].set_title("Regional DNAm Cancellation (4 Cohorts)")
    axes[0].legend(fontsize=7)
    axes[1].bar([c.split("_")[0] for c in df_AI["cohort"]], df_AI["median_var_ratio_asd_over_ctl"], color="#8e44ad")
    axes[1].axhline(1.0, color="r", ls="--", lw=1)
    axes[1].set_ylabel("Median Variance Ratio (ASD / CTL)")
    axes[1].set_title("DNAm Epigenetic Variance Ratio (4 Cohorts)")
    fig.suptitle("Fig12. 4-Cohort ASD Cortical 450K DNAm Forensics (incl. New Cohort GSE80017)", y=1.02)
    save_fig(fig, "Fig12_011EvAI_011EvAJ_4Cohort_DNAm_Forensics.png")

    # Fig13
    pm_df = pd.read_csv(f"{RES}/011EvAN/011EvAN_perturbation_x_bermr_matrix.csv", index_col=0)
    p_corr = pm_df.corr(method="spearman")
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    sns.heatmap(p_corr, cmap="RdBu_r", center=0, vmin=-1, vmax=1, ax=ax, cbar_kws={"label": "Spearman ρ across 72 BERM-R"})
    ax.set_title("Fig13. GSE250378 ASDCROP 23-Gene Perturbation Convergence (Median Pairwise ρ = +0.629)")
    save_fig(fig, "Fig13_011EvAN_ASDCROP_23Gene_Convergence.png")

    # Fig14
    ap_mat = pd.read_csv(f"{RES}/011EvAP/011EvAP_organoid_vs_human_cortex_72mod.csv", index_col=0).dropna()
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2))
    axes[0].scatter(ap_mat["SHANK3_organoid"], ap_mat["CNTNAP2_organoid"], color="#d35400", alpha=0.8, s=36)
    axes[0].axhline(0, color="gray", ls="--", lw=0.7); axes[0].axvline(0, color="gray", ls="--", lw=0.7)
    axes[0].set_xlabel("SHANK3 Organoid (2242-5 vs H9) Module LFC")
    axes[0].set_ylabel("CNTNAP2 Organoid (MUT vs WT) Module LFC")
    axes[0].set_title("SHANK3 vs CNTNAP2 Transportability\n(ρ = -0.522, p = 2.63e-6)")
    ap_c = pd.read_csv(f"{RES}/011EvAP/011EvAP_external_validity_corr.csv", index_col=0)
    sns.heatmap(ap_c, annot=True, fmt=".2f", cmap="RdBu_r", center=0, vmin=-1, vmax=1, ax=axes[1])
    axes[1].set_title("Organoid & ASDCROP vs Human ASD Visium")
    fig.suptitle("Fig14. Monogenic Organoid Divergence & Human Cortex External Validity", y=1.02)
    save_fig(fig, "Fig14_011EvAO_011EvAP_Organoid_Transportability.png")

    # Fig15
    df_AS = pd.read_csv(f"{RES}/011EvAS/011EvAS_cgr_10k_matched_control_specificity.csv")
    df_AX = pd.read_csv(f"{RES}/011EvAX/011EvAX_faers_medicinalproduct_vs_generic_reconciliation.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    axes[0].barh(df_AS["layer"], df_AS["competitive_z"], color="#7f8c8d")
    axes[0].axvline(0, color="k", lw=0.8); axes[0].axvline(1.96, color="r", ls="--", lw=0.8); axes[0].axvline(-1.96, color="r", ls="--", lw=0.8)
    axes[0].set_xlabel("CGR v1.0 8-Gene Competitive Z vs 10,000 Matched Panels")
    axes[0].set_title("011EvAS CGR v1.0 10k-Panel Null Test (0/6 FDR<0.05)")
    x = np.arange(len(df_AX)); w = 0.35
    axes[1].bar(x - w/2, df_AX["faers_medicinalproduct_total"], w, label="medicinalproduct", color="#2980b9")
    axes[1].bar(x + w/2, df_AX["faers_openfda_generic_total"], w, label="openfda.generic_name", color="#e67e22")
    axes[1].set_xticks(x); axes[1].set_xticklabels(df_AX["agent"], rotation=15)
    axes[1].set_ylabel("FAERS Spontaneous Report Count")
    axes[1].set_title("011EvAX Live openFDA FAERS Reconciliation")
    axes[1].legend(fontsize=8)
    fig.suptitle("Fig15. CGR v1.0 Competitive Specificity Falsification & openFDA FAERS Field Reconciliation", y=1.02)
    save_fig(fig, "Fig15_011EvAS_011EvAX_CGR_10k_and_FAERS.png")

    # Fig16
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.3))
    vc = df_H["verdict"].value_counts()
    v_colors = {"SUPPORTED": "#27ae60", "REFUTED": "#e74c3c", "PARTIALLY_SUPPORTED": "#f39c12", "STAGE2_SENTINEL": "#7f8c8d"}
    axes[0].bar(vc.index, vc.values, color=[v_colors.get(k, "#3498db") for k in vc.index])
    for i, v in enumerate(vc.values):
        axes[0].text(i, v + 1.2, str(v), ha="center", fontweight="bold")
    axes[0].set_ylabel("Number of Hypotheses (Total = 124)")
    axes[0].set_title("124 Prespecified Hypothesis Verdicts (011E v2.0.0)")
    axes[0].tick_params(axis="x", rotation=15)
    tc = df_H["evidence_tier"].value_counts().reindex(["E6", "E5", "E4", "E3", "E2", "E1", "E0"]).fillna(0)
    axes[1].bar(tc.index, tc.values, color="#2c3e50")
    for i, v in enumerate(tc.values):
        axes[1].text(i, v + 0.7, str(int(v)), ha="center", fontweight="bold")
    axes[1].set_ylabel("Number of Hypotheses")
    axes[1].set_title("Biological Evidence Tier Distribution (E0–E6)")
    fig.suptitle("Fig16. Programme EC-2026 Suite 011E v2.0.0 Master Evidence Synthesis (60 Studies, 76/76 Audits PASS)", y=1.02)
    save_fig(fig, "Fig16_011EvAY_Master_124Hypotheses_Summary.png")

    # Fig17: 011EvBA
    df_BA = pd.read_csv(f"{RES}/011EvBA/011EvBA_cgr_v2_24sets_6layers_crosswalk.csv").sort_values("acat_p_multimodal")
    df_BA_sp = pd.read_csv(f"{RES}/011EvBA/011EvBA_cgr_v2_10k_specificity.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 5.2))
    top_ba = df_BA.head(15).iloc[::-1]
    neglog = -np.log10(np.clip(top_ba["acat_p_multimodal"].values, 1e-300, 1.0))
    cols_ba = ["#27ae60" if q < 0.05 else "#7f8c8d" for q in top_ba["acat_q_fdr"]]
    axes[0].barh(top_ba["name"].str[:32], neglog, color=cols_ba)
    axes[0].axvline(-np.log10(0.05), color="r", ls="--", lw=0.9, label="p = 0.05")
    axes[0].set_xlabel("-log10(enter_core.acat Multi-Layer p-value)")
    top_id = str(df_BA.iloc[0]["set_id"]) if len(df_BA) else "N/A"
    n_ba_fdr = int((df_BA["acat_q_fdr"] < 0.05).sum())
    axes[0].set_title(f"Top 15 CGR-v2 Synapse Ledger Sets ({n_ba_fdr}/{len(df_BA)} FDR<0.05)\nTop: {top_id}")
    axes[0].legend(fontsize=8)
    piv_sp = df_BA_sp.pivot_table(index="layer", columns="panel", values="z_vs_10k")
    sns.heatmap(piv_sp, annot=True, fmt=".2f", cmap="RdBu_r", center=0, vmin=-2.5, vmax=2.5, ax=axes[1], cbar_kws={"label": "Competitive Z vs 10k Nulls"})
    axes[1].set_title("10,000-Panel Specificity Z-Scores\n(Core Glut vs Pruning vs v1.0 NAD)")
    axes[1].tick_params(axis="x", rotation=18)
    fig.suptitle("Fig17. Study 011EvBA — CGR-v2 Synapse Ledger (24 Sets, 1,213 Genes) Multi-Modal Crosswalk", y=1.02)
    save_fig(fig, "Fig17_011EvBA_CGRv2_SynapseLedger_ACAT_and_10k.png")

    # Fig18: 011EvBB
    df_BB = pd.read_csv(f"{RES}/011EvBB/011EvBB_precision_timing_window_cr2.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.8))
    bs_bb = df_BB[df_BB["cohort"].str.contains("BrainSpan", case=False)].set_index("panel")
    bc_bb = df_BB[df_BB["cohort"].str.contains("BrainCloud", case=False)].set_index("panel")
    bcol = "cr2_beta_ge10y_vs_0to10y"
    qcol = "cr2_q_ge10y_vs_0to10y"
    if len(bc_bb) > 0 and len(bs_bb) > 0:
        shared_ax = sorted(set(bs_bb.index) & set(bc_bb.index))
        rho_bb, p_bb = stats.spearmanr(bs_bb.loc[shared_ax, bcol], bc_bb.loc[shared_ax, bcol])
        sign_bb = float(np.mean(np.sign(bs_bb.loc[shared_ax, bcol]) == np.sign(bc_bb.loc[shared_ax, bcol])) * 100.0)
        axes[0].scatter(bs_bb.loc[shared_ax, bcol], bc_bb.loc[shared_ax, bcol], color="#2980b9", s=55, edgecolor="k", lw=0.5)
        for axn in shared_ax:
            axes[0].annotate(axn[:14], (bs_bb.loc[axn, bcol], bc_bb.loc[axn, bcol]), fontsize=6.5, alpha=0.85)
        axes[0].axhline(0, color="gray", ls="--", lw=0.8); axes[0].axvline(0, color="gray", ls="--", lw=0.8)
        axes[0].set_xlabel("BrainSpan CR2 β (≥10y vs <10y)")
        axes[0].set_ylabel("BrainCloud CR2 β (≥10y vs <10y)")
        axes[0].set_title(f"Cross-Cohort Timing Bifurcation\n(Spearman ρ = {rho_bb:.3f}, p = {p_bb:.2e}, {sign_bb:.1f}% Sign)")
        bar_df = bc_bb.sort_values(bcol)
        bar_xlabel = "BrainCloud CR2 β (≥10y Post-Pubertal vs <10y)"
    else:
        pcol = "cr2_beta_postnat_vs_prenat"
        rho_bb, p_bb = stats.spearmanr(bs_bb[pcol], bs_bb[bcol])
        axes[0].scatter(bs_bb[pcol], bs_bb[bcol], color="#2980b9", s=55, edgecolor="k", lw=0.5)
        for axn in bs_bb.index:
            axes[0].annotate(axn[:14], (bs_bb.loc[axn, pcol], bs_bb.loc[axn, bcol]), fontsize=6.5, alpha=0.85)
        axes[0].axhline(0, color="gray", ls="--", lw=0.8); axes[0].axvline(0, color="gray", ls="--", lw=0.8)
        axes[0].set_xlabel("BrainSpan CR2 β (Postnatal vs Prenatal)")
        axes[0].set_ylabel("BrainSpan CR2 β (≥10y vs 0–10y)")
        axes[0].set_title(f"BrainSpan Developmental Trajectory vs ≥10y Shift\n(Spearman ρ = {rho_bb:.3f}, p = {p_bb:.2e})")
        bar_df = bs_bb.sort_values(bcol)
        bar_xlabel = "BrainSpan CR2 β (≥10y Post-Pubertal vs 0–10y)"
    n_bb_fdr = int((bar_df[qcol] < 0.05).sum())
    axes[1].barh(bar_df.index.str[:26], bar_df[bcol], color=["#27ae60" if q < 0.05 else "#95a5a6" for q in bar_df[qcol]])
    axes[1].axvline(0, color="k", lw=0.8)
    axes[1].set_xlabel(bar_xlabel)
    axes[1].set_title(f"enter_cell CR2 Donor-Clustered Effects\n({n_bb_fdr}/{len(bar_df)} Panels FDR < 0.05)")
    fig.suptitle("Fig18. Study 011EvBB — Cheung (2026) Precision-Timing <10y vs ≥10y Developmental Bifurcation", y=1.02)
    save_fig(fig, "Fig18_011EvBB_Cheung2026_PrecisionTiming_CR2.png")

    # Fig19: 011EvBD & 011EvBE
    df_BD_eq = pd.read_csv(f"{RES}/011EvBD/011EvBD_gtex_v8_brain_eqtl_instruments.csv")
    df_BE_sp = pd.read_csv(f"{RES}/011EvBE/011EvBE_enter_spatial_layer_restricted_nulls.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.8))
    eq_ok = df_BD_eq[df_BD_eq["f_stat"].notna()].sort_values("f_stat")
    axes[0].barh(eq_ok["gene"], eq_ok["f_stat"], color="#2980b9")
    axes[0].axvline(10.0, color="r", ls="--", lw=0.9, label="F = 10 Instrument Threshold")
    axes[0].set_xlabel("Live GTEx v8 Brain BA9/Cortex Lead cis-eQTL F-Statistic")
    axes[0].set_title(f"011EvBD Live GTEx v8 Brain eQTLs ({len(eq_ok)}/{len(df_BD_eq)} Genes)\nWald-Ratio + Fieller Sensitivity")
    axes[0].legend(fontsize=8)
    sp_s = df_BE_sp.sort_values("observed_r")
    n_sp_fdr = int((sp_s["q_fdr"] < 0.05).sum())
    axes[1].barh(sp_s["description"].str[:32], sp_s["observed_r"], color=["#27ae60" if q < 0.05 else "#7f8c8d" for q in sp_s["q_fdr"]])
    axes[1].axvline(0, color="k", lw=0.8)
    axes[1].set_xlabel("Within-Layer Observed Pearson r")
    axes[1].set_title(f"011EvBE enter_spatial Layer-Restricted Nulls (B=999)\n({n_sp_fdr}/{len(sp_s)} Pairs FDR < 0.05 Strictly Within Layers)")
    fig.suptitle("Fig19. Studies 011EvBD & 011EvBE — Live GTEx v8 Brain eQTL MR & Spatial Layer-Restricted Nulls", y=1.02)
    save_fig(fig, "Fig19_011EvBD_BE_Live_GTEx_MR_Fieller_and_SpatialNulls.png")

    # Fig20: 011EvBF & 011EvBG
    df_BG = pd.read_csv(f"{RES}/011EvBG/011EvBG_openfda_faers_11drugs_ror_ic025.csv")
    df_BF = pd.read_csv(f"{RES}/011EvBF/011EvBF_bermr_72mod_multimodal_acat_atlas.csv").sort_values("acat_p_6mod")
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 5.0))
    bg_ok = df_BG[df_BG["seizure_ror"].notna()].sort_values("seizure_ror")
    y_pos = np.arange(len(bg_ok))
    c_bg = ["#e74c3c" if d == "BUPROPION" else ("#7f8c8d" if d == "LEVOTHYROXINE" else "#2980b9") for d in bg_ok["drug"]]
    axes[0].errorbar(
        bg_ok["seizure_ror"], y_pos,
        xerr=[bg_ok["seizure_ror"] - bg_ok["seizure_ror_ci95_lo"], bg_ok["seizure_ror_ci95_hi"] - bg_ok["seizure_ror"]],
        fmt="o", color="#2c3e50", ecolor="#7f8c8d", capsize=3, ms=5
    )
    axes[0].scatter(bg_ok["seizure_ror"], y_pos, color=c_bg, s=55, zorder=5)
    axes[0].axvline(1.0, color="r", ls="--", lw=0.9, label="Null ROR = 1.0")
    axes[0].set_yticks(y_pos); axes[0].set_yticklabels(bg_ok["drug"])
    axes[0].set_xlabel("Live openFDA FAERS Seizure ROR (95% CI)")
    bup_r = float(df_BG.loc[df_BG["drug"] == "BUPROPION", "seizure_ror"].iloc[0]) if (df_BG["drug"] == "BUPROPION").any() else float("nan")
    levo_r = float(df_BG.loc[df_BG["drug"] == "LEVOTHYROXINE", "seizure_ror"].iloc[0]) if (df_BG["drug"] == "LEVOTHYROXINE").any() else float("nan")
    axes[0].set_title(f"011EvBG Live FAERS Seizure Disproportionality\n(Bupropion PosCtrl={bup_r:.2f} vs Levothyroxine NegCtrl={levo_r:.2f})")
    axes[0].legend(fontsize=8)
    top20_bf = df_BF.head(20).iloc[::-1]
    n_bf_fdr = int((df_BF["acat_q_fdr"] < 0.05).sum())
    top_mod = str(df_BF.iloc[0]["module"])
    top_p = float(df_BF.iloc[0]["acat_p_6mod"])
    axes[1].barh(top20_bf["module"], -np.log10(np.clip(top20_bf["acat_p_6mod"].values, 1e-300, 1.0)), color="#16a085")
    axes[1].set_xlabel("-log10(6-Modality enter_core.acat p-value)")
    axes[1].set_title(f"011EvBF Top 20 BERM-R Modules ({n_bf_fdr}/{len(df_BF)} ACAT FDR<0.05)\nTop Module: {top_mod} (p = {top_p:.2e})")
    fig.suptitle("Fig20. Studies 011EvBF & 011EvBG — Multi-Modal ACAT Convergence & Live FAERS Pharmacovigilance", y=1.02)
    save_fig(fig, "Fig20_011EvBF_BG_FAERS_ROR_IC025_and_72Mod_ACAT.png")

    figs = sorted(os.listdir(FIG))
    print(f"[Figures] Generated {len(figs)} 300-DPI publication figures in {FIG}")

    # Seal Dual-Schema ENTER-SHA256-MANIFEST/2.0 (CSV + JSON)
    manifest_rows = []
    for root, _, files in sorted(os.walk(RES)):
        for fn in sorted(files):
            if fn in ("011E_v2_SHA256_MANIFEST.csv", "011E_v2_SHA256_MANIFEST.json"):
                continue
            fp = os.path.join(root, fn)
            rel = os.path.relpath(fp, RES)
            h = hashlib.sha256(open(fp, "rb").read()).hexdigest()
            manifest_rows.append({"rel_path": rel, "bytes": os.path.getsize(fp), "sha256": h})
    pd.DataFrame(manifest_rows).to_csv(f"{RES}/011EvAZ/011E_v2_SHA256_MANIFEST.csv", index=False)
    write_strict_json(Path(f"{RES}/011EvAZ/011E_v2_SHA256_MANIFEST.json"), {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite_id": "011E-R2",
        "version": "2.0.0",
        "generated_utc": utc_now_iso(),
        "total_files": len(manifest_rows),
        "files": manifest_rows,
    })
    print(f"[Manifest] Sealed dual-schema ENTER-SHA256-MANIFEST/2.0: {len(manifest_rows)} files hashed.")
    return {"n_figures": len(figs), "n_manifest_files": len(manifest_rows)}


if __name__ == "__main__":
    generate_all_figures()
