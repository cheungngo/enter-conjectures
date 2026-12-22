"""Publication-quality 300-DPI figure generator for Suite 087G (PNG + underlying CSV/JSON)."""
import os
from typing import Any, Dict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .governance import write_strict_json

plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def generate_all_figures(fig_dir: str, results: Dict[str, Any], mz_bundle: Dict[str, pd.DataFrame], mz_ftld: pd.DataFrame) -> Dict[str, str]:
    os.makedirs(fig_dir, exist_ok=True)
    paths: Dict[str, str] = {}

    # --- Fig01: 087GvA 6-Contrast Robustness & LOLO Sensitivity ---
    c_df = pd.DataFrame(results["087GvA"]["contrasts"])
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    y_pos = np.arange(len(c_df))
    labels = [c.replace("_GSE", "\nGSE").replace("_vs_", " vs ") for c in c_df["contrast"]]
    r_full = c_df["spearman_r"].values
    r_lolo = c_df["spearman_r_LOLO"].values
    ci_lo = c_df["ci95_low"].fillna(c_df["spearman_r"]).values
    ci_hi = c_df["ci95_high"].fillna(c_df["spearman_r"]).values
    ax.axvline(0, color="#666666", linestyle="--", linewidth=0.9)
    ax.errorbar(r_full, y_pos - 0.14, xerr=[r_full - ci_lo, ci_hi - r_full], fmt="o", color="#1f4e79", capsize=3, label="Full 42-Module (95% boot CI)")
    ax.scatter(r_lolo, y_pos + 0.14, marker="s", color="#d95f02", s=42, zorder=4, label="After 10-Locus LOLO Exclusion")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Cross-Disease 42-Module Spearman r")
    ax.set_title("Fig 01 | 087GvA: Cross-Disease Pathway Concordance & LOLO Sensitivity")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    plt.tight_layout()
    p1 = os.path.join(fig_dir, "Fig01_087GvA_Contrast_Robustness_LOLO.png")
    fig.savefig(p1)
    plt.close(fig)
    c_df.to_csv(p1.replace(".png", ".csv"), index=False)
    write_strict_json(p1.replace(".png", ".json"), {"figure": "Fig01", "study": "087GvA", "n_contrasts": len(c_df)})
    paths["Fig01"] = p1

    # --- Fig02: 42-Module Cross-Disease Z-Score Heatmap ---
    hm_cols = {
        "AF (GSE2240)": mz_bundle["AF_GSE2240"].set_index("module_id")["z_score"],
        "AF (GSE79768)": mz_bundle["AF_GSE79768"].set_index("module_id")["z_score"],
        "AD (GSE122063)": mz_bundle["AD_GSE122063"].set_index("module_id")["z_score"],
        "VaD (GSE122063)": mz_bundle["VaD_GSE122063"].set_index("module_id")["z_score"],
        "FTLD-U (GSE13162)": mz_ftld.set_index("module_id")["z_score"],
    }
    hm_df = pd.DataFrame(hm_cols).fillna(0.0)
    fig, ax = plt.subplots(figsize=(6.8, 9.5))
    im = ax.imshow(hm_df.values, cmap="RdBu_r", vmin=-5, vmax=5, aspect="auto")
    ax.set_xticks(np.arange(hm_df.shape[1]))
    ax.set_xticklabels(hm_df.columns, rotation=30, ha="right", fontsize=8.5)
    ax.set_yticks(np.arange(hm_df.shape[0]))
    ax.set_yticklabels(hm_df.index, fontsize=7.5)
    ax.set_title("Fig 02 | 087GvG-H: 087G-M42 Pathway Z-Scores Across Heart & Brain Cohorts")
    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label("Competitive Module Z-Score (clipped +/-5)")
    plt.tight_layout()
    p2 = os.path.join(fig_dir, "Fig02_087GvG_42Module_Heatmap.png")
    fig.savefig(p2)
    plt.close(fig)
    hm_df.to_csv(p2.replace(".png", ".csv"))
    write_strict_json(p2.replace(".png", ".json"), {"figure": "Fig02", "study": "087GvG/087GvH", "n_modules": int(len(hm_df))})
    paths["Fig02"] = p2

    # --- Fig03: 087GvE Live eQTL vs LeafCutter sQTL Divergence ---
    e_df = pd.DataFrame(results["087GvE"]["eqtl_vs_sqtl_table"])
    fig, ax = plt.subplots(figsize=(6.6, 5.0))
    colors = {"brain_frontal_cortex": "#1b9e77", "heart_atrial_appendage": "#d95f02", "artery_aorta": "#7570b3"}
    for tis, grp in e_df.groupby("tissue"):
        ax.scatter(grp["eqtl_neglog10p"], grp["sqtl_neglog10p"], label=tis.replace("_", " ").title(),
                   color=colors.get(tis, "#333333"), alpha=0.85, s=46, edgecolors="white", linewidth=0.5)
    lim = max(8.0, float(max(e_df["eqtl_neglog10p"].max(), e_df["sqtl_neglog10p"].max())) * 1.08)
    ax.plot([0, lim], [0, lim], linestyle="--", color="#888888", linewidth=0.9)
    ax.axhline(4.0, linestyle=":", color="#aaaaaa", linewidth=0.8)
    ax.axvline(4.0, linestyle=":", color="#aaaaaa", linewidth=0.8)
    for _, r in e_df.iterrows():
        if r["eqtl_neglog10p"] >= 4.0 or r["sqtl_neglog10p"] >= 4.0:
            ax.annotate(r["gene"], (r["eqtl_neglog10p"], r["sqtl_neglog10p"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("Total Expression cis-eQTL -log10(p) [GTEx v10 R8]")
    ax.set_ylabel("LeafCutter Splicing cis-sQTL -log10(p) [GTEx v10 R8]")
    ax.set_title("Fig 03 | 087GvE: Matched Tissue eQTL vs LeafCutter sQTL Divergence")
    ax.legend(frameon=False, fontsize=8)
    plt.tight_layout()
    p3 = os.path.join(fig_dir, "Fig03_087GvE_eQTL_vs_sQTL_Divergence.png")
    fig.savefig(p3)
    plt.close(fig)
    e_df.to_csv(p3.replace(".png", ".csv"), index=False)
    write_strict_json(p3.replace(".png", ".json"), {"figure": "Fig03", "study": "087GvE", "n_pairs": len(e_df)})
    paths["Fig03"] = p3

    # --- Fig04: 087GvI Focus Tissue Bioenergetics & NAD Balance ---
    t_df = pd.DataFrame(results["087GvI"]["focus_tissue_profiles"])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    ax1.scatter(t_df["OXPHOS_M13"], t_df["MitoRNA_M11"], color="#2b5c8f", s=55)
    for _, r in t_df.iterrows():
        short_t = r["tissue"].replace("Brain - ", "Br:").replace("Heart - ", "Ht:").replace("Artery - ", "Art:").replace("Muscle - ", "Mus:")
        ax1.annotate(short_t, (r["OXPHOS_M13"], r["MitoRNA_M11"]), fontsize=7, xytext=(3, 2), textcoords="offset points")
    r2_val = results["087GvI"]["between_tissue_coupling"]["OXPHOS_vs_MitoRNA_R2"]
    ax1.set_xlabel("OXPHOS (M13) Mean log2(TPM+1)")
    ax1.set_ylabel("MitoRNA Maintenance (M11) Mean log2(TPM+1)")
    ax1.set_title(f"OXPHOS vs MitoRNA (54-Tissue R² = {r2_val:.3f})")

    t_sorted = t_df.sort_values("NAD_balance_Z")
    bar_cols = ["#c0392b" if v < 0 else "#27ae60" for v in t_sorted["NAD_balance_Z"]]
    ax2.barh(np.arange(len(t_sorted)), t_sorted["NAD_balance_Z"], color=bar_cols, alpha=0.88)
    ax2.axvline(0, color="#444444", linewidth=0.8)
    ax2.set_yticks(np.arange(len(t_sorted)))
    ax2.set_yticklabels([x.replace(" - ", ": ") for x in t_sorted["tissue"]], fontsize=7.5)
    ax2.set_xlabel("NAD+ Transcriptional Balance Z (Biosynth - Consume)")
    ax2.set_title("NAD+ Transcriptional Proxy Across Focus Tissues")
    plt.suptitle("Fig 04 | 087GvI: Cross-Tissue Bioenergetic Coupling & NAD Transcriptional Proxy", fontweight="bold")
    plt.tight_layout()
    p4 = os.path.join(fig_dir, "Fig04_087GvI_OXPHOS_MitoRNA_NAD_Balance.png")
    fig.savefig(p4)
    plt.close(fig)
    t_df.to_csv(p4.replace(".png", ".csv"), index=False)
    write_strict_json(p4.replace(".png", ".json"), {"figure": "Fig04", "study": "087GvI", "r2_oxphos_mitorna": r2_val})
    paths["Fig04"] = p4

    # --- Fig05: 087GvK OpenFDA FAERS Naive Doc-PS vs True Element-PS ---
    f_df = pd.DataFrame(results["087GvK"]["faers_true_ps_audit"]).sort_values("true_element_ps_rate")
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    y = np.arange(len(f_df))
    naive_pct = (f_df["n_naive_doc_ps"] / f_df["n_any_role"].replace(0, np.nan)) * 100.0
    true_pct = f_df["true_element_ps_rate"] * 100.0
    ax.barh(y + 0.18, naive_pct, height=0.34, color="#bdbdbd", label="Naive Doc-Level AND (drugcharacterization:1)")
    ax.barh(y - 0.18, true_pct, height=0.34, color="#1f78b4", label="Verified Element-Wise True-PS (%)")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{d.capitalize()} ({c})" for d, c in zip(f_df["drug"], f_df["drug_class"])], fontsize=8)
    ax.set_xlabel("Proportion Classified as Primary Suspect (%)")
    ax.set_xlim(0, 108)
    ax.set_title("Fig 05 | 087GvK: OpenFDA FAERS Primary-Suspect Inflation Audit")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    plt.tight_layout()
    p5 = os.path.join(fig_dir, "Fig05_087GvK_FAERS_TruePS_Inflation.png")
    fig.savefig(p5)
    plt.close(fig)
    f_df.drop(columns=["any_role_rors"]).to_csv(p5.replace(".png", ".csv"), index=False)
    write_strict_json(p5.replace(".png", ".json"), {"figure": "Fig05", "study": "087GvK", "n_drugs": len(f_df)})
    paths["Fig05"] = p5

    # --- Fig06: 087GvK ChEMBL Tractability & ClinicalTrials.gov v2 Landscape ---
    ch_rows = [{"target": k, **v} for k, v in results["087GvK"]["chembl_10_targets"].items()]
    ch_df = pd.DataFrame(ch_rows).sort_values("total_activities", ascending=True)
    ct_rows = [{"disease": k, "total_studies": v["total_studies"]} for k, v in results["087GvK"]["clinicaltrials_7_diseases"].items()]
    ct_df = pd.DataFrame(ct_rows).sort_values("total_studies", ascending=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.3))
    ax1.barh(ch_df["target"], np.log10(ch_df["total_activities"].fillna(0) + 1), color="#2c7fb8")
    ax1.set_xlabel("log10(Total ChEMBL Bioactivities + 1)")
    ax1.set_title("ChEMBL Public Target Tractability (10 Anchors)")
    ax2.barh(ct_df["disease"], ct_df["total_studies"], color="#41ab5d")
    for idx_c, val in enumerate(ct_df["total_studies"]):
        ax2.text(val + 60, idx_c, f"{val:,}", va="center", fontsize=8)
    ax2.set_xlabel("Registered ClinicalTrials.gov v2 Studies")
    ax2.set_xlim(0, ct_df["total_studies"].max() * 1.18)
    ax2.set_title("ClinicalTrials.gov v2 7-Disease Coverage Gap")
    plt.suptitle("Fig 06 | 087GvK: Target Tractability & Clinical Evidence Coverage", fontweight="bold")
    plt.tight_layout()
    p6 = os.path.join(fig_dir, "Fig06_087GvK_ChEMBL_CTgov_Landscape.png")
    fig.savefig(p6)
    plt.close(fig)
    ch_df.to_csv(p6.replace(".png", "_chembl.csv"), index=False)
    ct_df.to_csv(p6.replace(".png", "_ctgov.csv"), index=False)
    write_strict_json(p6.replace(".png", ".json"), {"figure": "Fig06", "study": "087GvK"})
    paths["Fig06"] = p6

    # --- Fig07: 087GvL Leakage-Free Nested CV vs 500 Matched Null Panels ---
    ml_rows = []
    for tname, tval in results["087GvL"]["predictive_benchmarks"].items():
        if tval.get("status") == "EVALUATED":
            ml_rows.append({
                "task": tname.replace("_", " "),
                "obs_auroc": tval["observed_metrics"]["auroc"],
                "null_mean": tval["null_500_panels_auroc_mean"],
                "null_sd": tval["null_500_panels_auroc_sd"],
                "p_vs_null": tval["p_obs_gt_null_500"],
            })
        elif tval.get("status") == "EVALUATED_EXTERNAL_COHORT":
            ml_rows.append({
                "task": "ML05 External AF\n(GSE2240->GSE79768)",
                "obs_auroc": tval["auroc"],
                "null_mean": 0.5,
                "null_sd": 0.0,
                "p_vs_null": None,
            })
    ml_df = pd.DataFrame(ml_rows)
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    y = np.arange(len(ml_df))
    ax.axvline(0.5, linestyle="--", color="#888888", linewidth=0.9)
    ax.barh(y - 0.16, ml_df["obs_auroc"], height=0.30, color="#1f4e79", label="087G Flagship Panel AUROC")
    ax.barh(y + 0.16, ml_df["null_mean"], xerr=ml_df["null_sd"], height=0.30, color="#d9d9d9", edgecolor="#666666", capsize=2, label="500 Random Matched Panels (mean ± SD)")
    ax.set_yticks(y)
    ax.set_yticklabels(ml_df["task"], fontsize=8)
    ax.set_xlim(0.3, 1.05)
    ax.set_xlabel("Out-of-Fold / External AUROC (Zero Donor Leakage)")
    ax.set_title("Fig 07 | 087GvL: Leakage-Free Donor-Grouped Predictive Benchmarks")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    plt.tight_layout()
    p7 = os.path.join(fig_dir, "Fig07_087GvL_NestedCV_vs_Null500.png")
    fig.savefig(p7)
    plt.close(fig)
    ml_df.to_csv(p7.replace(".png", ".csv"), index=False)
    write_strict_json(p7.replace(".png", ".json"), {"figure": "Fig07", "study": "087GvL", "n_tasks": len(ml_df)})
    paths["Fig07"] = p7

    # --- Fig08: 087GvL Integrated 24-Hypothesis Adjudication Summary ---
    adj_counts = results["087GvL"]["adjudication_counts"]
    adj_s = pd.Series(adj_counts).sort_values(ascending=True)
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.barh(adj_s.index, adj_s.values, color="#3b6998", alpha=0.9)
    for i, v in enumerate(adj_s.values):
        ax.text(v + 0.12, i, str(v), va="center", fontsize=8.5, fontweight="bold")
    ax.set_xlabel("Number of Preregistered Hypotheses (Total = 24)")
    ax.set_xlim(0, adj_s.max() + 1.5)
    ax.set_title("Fig 08 | 087GvL: Integrated 24-Hypothesis Adjudication Distribution")
    plt.tight_layout()
    p8 = os.path.join(fig_dir, "Fig08_087GvL_24Hypothesis_Adjudication.png")
    fig.savefig(p8)
    plt.close(fig)
    adj_s.to_csv(p8.replace(".png", ".csv"), header=["count"])
    write_strict_json(p8.replace(".png", ".json"), {"figure": "Fig08", "study": "087GvL", "total_hypotheses": 24})
    paths["Fig08"] = p8

    return paths
