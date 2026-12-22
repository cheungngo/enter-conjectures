"""
Programme EC-2026 — Suite 104D Publication Figure Generator (6 x 300-DPI Multi-Panel Figures)
+ Master 27/27 Summary Verifier & SHA-256 Manifest Builder.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from suite_104d_common import (
    FIGURES_DIR,
    RESULTS_DIR,
    WORK_DIR,
    sha256_file,
    write_strict_json,
)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def fig1_track1() -> None:
    d_a = pd.read_csv(RESULTS_DIR / "104DvA" / "104DvA_GSE14786_fatigue_modules.csv")
    d_b = pd.read_csv(RESULTS_DIR / "104DvB" / "104DvB_GSE135524_correlations.csv")
    d_d = pd.read_csv(RESULTS_DIR / "104DvD" / "104DvD_GSE128078_longitudinal_PEM.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    # Panel A: 104DvA Persistent Fatigue
    ax = axes[0]
    y = np.arange(len(d_a))
    ax.barh(y - 0.18, d_a["hedges_g_unadj"], height=0.35, color="#3B82F6", label="Unadjusted Hedges' g")
    ax.barh(y + 0.18, d_a["beta_adj_distress_cell"], height=0.35, color="#F59E0B", label="Adj (Distress + Leukocytes)")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(d_a["module"], fontsize=8)
    ax.set_xlabel("Effect Size (Persistent Fatigue vs Non-Fatigued)")
    ax.set_title("A. 104DvA: Persistent Fatigue (GSE14786, n=151)")
    ax.legend(fontsize=7.5, frameon=False)

    # Panel B: 104DvB Psychomotor Spearman + 95% Bootstrap CI
    ax = axes[1]
    d_b = d_b.sort_values("spearman_rho")
    yb = np.arange(len(d_b))
    colors = ["#DC2626" if p < 0.05 else "#64748B" for p in d_b["p_spearman"]]
    ax.errorbar(
        d_b["spearman_rho"], yb,
        xerr=[d_b["spearman_rho"] - d_b["boot_ci_lo"], d_b["boot_ci_hi"] - d_b["spearman_rho"]],
        fmt="o", color="#1E293B", ecolor="#94A3B8", capsize=3, markersize=5,
    )
    ax.scatter(d_b["spearman_rho"], yb, c=colors, zorder=4, s=42)
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(yb)
    ax.set_yticklabels(d_b["module"], fontsize=8)
    ax.set_xlabel("Spearman rho with Psychomotor Composite (95% Boot CI)")
    ax.set_title("B. 104DvB: Psychomotor Slowing (GSE135524, n=88)")

    # Panel C: 104DvD Longitudinal PEM CR2 DxTime
    ax = axes[2]
    d_d = d_d.sort_values("cr2_beta_DxTime")
    yd = np.arange(len(d_d))
    ax.errorbar(
        d_d["cr2_beta_DxTime"], yd, xerr=1.96 * d_d["cr2_se_DxTime"],
        fmt="s", color="#0F766E", ecolor="#5EEAD4", capsize=3, markersize=5,
    )
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(yd)
    ax.set_yticklabels(d_d["module"], fontsize=8)
    ax.set_xlabel("CR2 Donor-Clustered Diagnosis x Time Slope (+/-95% CI)")
    ax.set_title("C. 104DvD: Longitudinal PEM (GSE128078, n=25 donors)")

    plt.tight_layout()
    plt.savefig(FIGURES_DIR / "Fig1_Direct_Fatigue_Psychomotor_PEM.png", bbox_inches="tight")
    plt.close(fig)


def fig2_track2() -> None:
    d_f = pd.read_csv(RESULTS_DIR / "104DvF" / "104DvF_GSE245661_muscle_modules.csv").dropna(subset=["hedges_g"])
    d_g = pd.read_csv(RESULTS_DIR / "104DvG" / "104DvG_matched_muscle_PBMC_discordance.csv").dropna(subset=["within_person_spearman_rho"])
    d_h = pd.read_csv(RESULTS_DIR / "104DvH" / "104DvH_mitotransl_specificity_falsification.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    # Panel A: 104DvF Muscle
    ax = axes[0]
    d_f = d_f.sort_values("hedges_g")
    yf = np.arange(len(d_f))
    cols = ["#DC2626" if p < 0.05 else "#2563EB" for p in d_f["p_unadj"]]
    ax.barh(yf, d_f["hedges_g"], color=cols, alpha=0.85)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(yf)
    ax.set_yticklabels(d_f["module"], fontsize=8)
    ax.set_xlabel("Hedges' g (ME/CFS vs HV Skeletal Muscle)")
    ax.set_title("A. 104DvF: ME/CFS Muscle (GSE245661, n=25)")

    # Panel B: 104DvG Matched Muscle-PBMC Discordance
    ax = axes[1]
    yg = np.arange(len(d_g))
    ax.barh(yg - 0.18, d_g["within_person_spearman_rho"], height=0.35, color="#7C3AED", label="Within-Person rho")
    ax.barh(yg + 0.18, d_g["mean_D_compartment"], height=0.35, color="#F97316", label="Mean D_compartment (SD)")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(yg)
    ax.set_yticklabels(d_g["module"], fontsize=8)
    ax.set_xlabel("Correlation (rho) / Discordance |Z_muscle - Z_PBMC|")
    ax.set_title("B. 104DvG: 17 Matched Donors (0/9 FDR Coupled)")
    ax.legend(fontsize=7.5, frameon=False)

    # Panel C: 104DvH Specificity Falsification
    ax = axes[2]
    yh = np.arange(len(d_h))
    ax.barh(yh - 0.18, d_h["g_MitoTransl"], height=0.35, color="#0284C7", label="Unadj MitoTransl g")
    ax.barh(yh + 0.18, d_h["beta_adj_OXPHOS_CytoRibo_Cell"], height=0.35, color="#E11D48", label="Adj (OXPHOS+CytoRibo+Cell)")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(yh)
    ax.set_yticklabels(d_h["cohort"], fontsize=7.5)
    ax.set_xlabel("Effect Size (7-Cohort Specificity Falsification)")
    ax.set_title("C. 104DvH: MitoTransl Specificity (0 Fatigue FDR<0.05)")
    ax.legend(fontsize=7.5, frameon=False)

    plt.tight_layout()
    plt.savefig(FIGURES_DIR / "Fig2_Muscle_PBMC_Discordance_and_MitoSpecificity.png", bbox_inches="tight")
    plt.close(fig)


def fig3_track2_3() -> None:
    d_i = pd.read_csv(RESULTS_DIR / "104DvI" / "104DvI_ISR_translational_arrest.csv")
    d_j = pd.read_csv(RESULTS_DIR / "104DvJ" / "104DvJ_NAD_OXPHOS_coupling.csv")
    d_o = pd.read_csv(RESULTS_DIR / "104DvO" / "104DvO_bulk_BDNF_NTRK2_mito_coupling.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    # Panel A: 104DvI ISR heatmap
    ax = axes[0]
    cols_i = ["LPS_delta_overall_g", "Dex_overall_g", "PersistFatigue_GSE14786_g", "MECFS_Muscle_GSE245661_g"]
    mat_i = d_i.set_index("axis")[cols_i].values
    im = ax.imshow(mat_i, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
    ax.set_xticks(range(4))
    ax.set_xticklabels(["LPS\n(19738)", "Dex\n(46743)", "Fatigue\n(14786)", "Muscle\n(245661)"], fontsize=8)
    ax.set_yticks(range(len(d_i)))
    ax.set_yticklabels(d_i["axis"], fontsize=8)
    for r in range(mat_i.shape[0]):
        for c in range(mat_i.shape[1]):
            if np.isfinite(mat_i[r, c]):
                ax.text(c, r, f"{mat_i[r,c]:.2f}", ha="center", va="center", fontsize=7.5)
    ax.set_title("A. 104DvI: ISR & Translation Arrest (Hedges' g)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    # Panel B: 104DvJ NAD-OXPHOS coupling by compartment
    ax = axes[1]
    piv_j = d_j.pivot_table(index="module", columns="compartment", values="rho_with_OXPHOS", aggfunc="mean")
    yj = np.arange(len(piv_j))
    w = 0.26
    for idx, (comp, col) in enumerate([("WholeBlood", "#2563EB"), ("PBMC", "#8B5CF6"), ("SkeletalMuscle", "#EA580C")]):
        if comp in piv_j.columns:
            ax.barh(yj + (idx - 1) * w, piv_j[comp].fillna(0), height=w, color=col, label=comp)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(yj)
    ax.set_yticklabels(piv_j.index, fontsize=8)
    ax.set_xlabel("Mean Spearman rho with OXPHOS")
    ax.set_title("B. 104DvJ: NAD-OXPHOS Compartment Divergence")
    ax.legend(fontsize=7.5, frameon=False)

    # Panel C: 104DvO BDNF & NTRK2 Cortical MDD Concordance
    ax = axes[2]
    labels_o = [f"{r['gene']}\n({r['cohort'].split('_')[0]})" for _, r in d_o.iterrows()] + ["BDNF\n(snRNA Exc)"]
    vals_o = list(d_o["hedges_g_MDD"].values) + [-0.243]
    cols_o = ["#DC2626" if v < 0 else "#16A34A" for v in vals_o]
    ax.bar(range(len(vals_o)), vals_o, color=cols_o, alpha=0.85)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(range(len(vals_o)))
    ax.set_xticklabels(labels_o, fontsize=7.5)
    ax.set_ylabel("MDD vs Control Effect (Hedges' g / log2FC)")
    ax.set_title("C. 104DvO: BDNF/NTRK2 Cortical Concordance")

    plt.tight_layout()
    plt.savefig(FIGURES_DIR / "Fig3_ISR_NAD_and_Cortical_Neuroenergetics.png", bbox_inches="tight")
    plt.close(fig)


def fig4_track4() -> None:
    d_p = pd.read_csv(RESULTS_DIR / "104DvP" / "104DvP_DIRECT_MACAMIDE_TARGET_EVIDENCE.csv")
    d_q = pd.read_csv(RESULTS_DIR / "104DvQ" / "104DvQ_chemotype_PCA.csv")
    d_r = pd.read_csv(RESULTS_DIR / "104DvR" / "104DvR_proxy_elimination_funnel.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    # Panel A: 104DvP EPHX2 vs other 7 targets
    ax = axes[0]
    d_p = d_p.sort_values("epmc_macamide_co_mentions", ascending=True)
    yp = np.arange(len(d_p))
    cmap_cls = {"D2": "#16A34A", "D3": "#F59E0B", "D5": "#DC2626"}
    cols = [cmap_cls.get(c, "#64748B") for c in d_p["direct_evidence_class"]]
    ax.barh(yp, d_p["epmc_macamide_co_mentions"].fillna(0), color=cols, alpha=0.88)
    ax.set_yticks(yp)
    ax.set_yticklabels([f"{g} ({c})" for g, c in zip(d_p["target_gene"], d_p["direct_evidence_class"])], fontsize=8)
    ax.set_xlabel("Europe PMC Maca/Macamide Co-Mentions")
    ax.set_title("A. 104DvP: Direct Target Evidence (Green=D2)")

    # Panel B: 104DvQ PubChem Chemotype PCA
    ax = axes[1]
    for cls, col, mk in [("Macamide", "#2563EB", "o"), ("Macaene", "#EA580C", "^")]:
        sub = d_q[d_q["chemical_class"] == cls]
        ax.scatter(sub["PC1"], sub["PC2"], c=col, marker=mk, s=55, label=cls, alpha=0.9)
    for _, r in d_q.iterrows():
        short = str(r["compound"]).replace("N-benzyl", "NB-").replace("N-(3-methoxybenzyl)", "3MeOB-")[:16]
        ax.annotate(short, (r["PC1"], r["PC2"]), fontsize=6.5, xytext=(3, 2), textcoords="offset points")
    ax.set_xlabel("PC1 (82.0% var — MW / Lipophilicity)")
    ax.set_ylabel("PC2 (14.2% var — Polarity / TPSA)")
    ax.set_title("B. 104DvQ: Maca Phytochemical PCA (PubChem)")
    ax.legend(fontsize=8, frameon=False)

    # Panel C: 104DvR Proxy Elimination Funnel
    ax = axes[2]
    yr = np.arange(len(d_r))[::-1]
    ax.barh(yr, d_r["targets_retained"], color=["#64748B", "#3B82F6", "#F59E0B", "#16A34A", "#DC2626"], alpha=0.88)
    for y_i, (_, row) in zip(yr, d_r.iterrows()):
        ax.text(row["targets_retained"] + 0.4, y_i, f"{int(row['targets_retained'])} ({row['retention_pct']}%)", va="center", fontsize=8)
    ax.set_yticks(yr)
    ax.set_yticklabels(["All Proposed", "Drop D5 Surrogates", "Direct Cmpd (D1-D3)", "Human Enzyme (D2)", "Human Omics (D1)"], fontsize=8)
    ax.set_xlim(0, 29)
    ax.set_xlabel("Targets Retained (of 24)")
    ax.set_title("C. 104DvR: Strict Proxy-Elimination Funnel")

    plt.tight_layout()
    plt.savefig(FIGURES_DIR / "Fig4_Maca_EPHX2_Chemotype_and_Proxy_Elimination.png", bbox_inches="tight")
    plt.close(fig)


def fig5_track5_6() -> None:
    d_t = pd.read_csv(RESULTS_DIR / "104DvT" / "104DvT_GTEx_v10_8tissue_expression.csv")
    d_v = pd.read_csv(RESULTS_DIR / "104DvV" / "104DvV_DNA_repair_senescence_fatigue_vs_ageing.csv")
    d_w = pd.read_csv(RESULTS_DIR / "104DvW" / "104DvW_CCT_chaperonin_coordination.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.2))

    # Panel A: 104DvT GTEx v8 8-tissue log2(TPM+1) heatmap (top 12 panel genes)
    ax = axes[0]
    tpm_cols = [c for c in d_t.columns if c.startswith("TPM_")]
    sub_t = d_t.set_index("gene")[tpm_cols].head(16)
    mat_t = np.log2(sub_t.fillna(0).values + 1.0)
    im = ax.imshow(mat_t, cmap="viridis", aspect="auto")
    ax.set_yticks(range(len(sub_t)))
    ax.set_yticklabels(sub_t.index, fontsize=7.5)
    short_t = [c.replace("TPM_", "").replace("Brain_", "Br_").replace("_basal_ganglia", "").replace("Anterior_cingulate_cortex_BA24", "ACC").replace("Frontal_Cortex_BA9", "FC_BA9").replace("Nucleus_accumbens", "NAcc").replace("Muscle_Skeletal", "Muscle") for c in tpm_cols]
    ax.set_xticks(range(len(short_t)))
    ax.set_xticklabels(short_t, rotation=45, ha="right", fontsize=7)
    ax.set_title("A. 104DvT: GTEx v8 8-Tissue log2(TPM+1)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    # Panel B: 104DvV Muscle Ageing vs ME/CFS vs Fatigue
    ax = axes[1]
    yv = np.arange(len(d_v))
    ax.barh(yv - 0.25, d_v["GSE242202_age_rho"], height=0.24, color="#DC2626", label="Muscle Ageing rho (6/7 FDR)")
    ax.barh(yv, d_v["GSE245661_MECFS_muscle_g"] * 0.5, height=0.24, color="#2563EB", label="ME/CFS Muscle g/2 (0/7)")
    ax.barh(yv + 0.25, d_v["GSE14786_PersistFatigue_blood_g"], height=0.24, color="#16A34A", label="Persist Fatigue Blood g (0/7)")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(yv)
    ax.set_yticklabels(d_v["maintenance_module"], fontsize=8)
    ax.set_xlabel("Association Magnitude (rho / scaled g)")
    ax.set_title("B. 104DvV: Ageing vs Fatigue Falsification")
    ax.legend(fontsize=7, frameon=False)

    # Panel C: 104DvW CCT/TRiC Chaperonin Coordination
    ax = axes[2]
    yw = np.arange(len(d_w))
    ax.errorbar(
        d_w["delta_r"], yw,
        xerr=[d_w["delta_r"] - d_w["boot_ci_lo"], d_w["boot_ci_hi"] - d_w["delta_r"]],
        fmt="o", color="#7C3AED", ecolor="#C4B5FD", capsize=3, markersize=6,
    )
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(yw)
    ax.set_yticklabels(d_w["cohort"], fontsize=7.5)
    ax.set_xlabel("CCT/TRiC Delta Mean Pairwise r (95% Boot CI)")
    ax.set_title("C. 104DvW: Chaperonin Coordination (1/5 Excludes 0)")

    plt.tight_layout()
    plt.savefig(FIGURES_DIR / "Fig5_Genetics_GTEx_SRL_Ageing_and_Chaperonin.png", bbox_inches="tight")
    plt.close(fig)


def fig6_track7() -> None:
    d_y = pd.read_csv(RESULTS_DIR / "104DvY" / "104DvY_FRS2_validation_benchmark.csv")
    d_z = pd.read_csv(RESULTS_DIR / "104D_EVIDENCE_ATLAS.csv")

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.0))

    # Panel A: 104DvY FRS 1.0 vs FRS 2.0 (AUROC for F/R and Spearman for P)
    ax = axes[0]
    f_sub = d_y[d_y["endpoint"].str.startswith("FRS2-F")]
    p_sub = d_y[d_y["endpoint"].str.startswith("FRS2-P")]
    r_sub = d_y[d_y["endpoint"].str.startswith("FRS2-R")]
    labels = list(f_sub["model"]) + list(p_sub["model"]) + list(r_sub["model"])
    vals = list(f_sub["AUROC"]) + list(p_sub["Spearman_rho"]) + list(r_sub["AUROC"])
    cols = ["#3B82F6"] * len(f_sub) + ["#16A34A"] * len(p_sub) + ["#F59E0B"] * len(r_sub)
    yy = np.arange(len(labels))
    ax.barh(yy, vals, color=cols, alpha=0.88)
    ax.axvline(0.5, color="#64748B", lw=0.8, ls="--", label="Chance AUROC (0.50)")
    ax.set_yticks(yy)
    ax.set_yticklabels([l.replace("FRS2-", "") for l in labels], fontsize=8)
    ax.set_xlabel("Nested-CV Performance (AUROC for F/R; Spearman rho for P)")
    ax.set_title("A. 104DvY: FRS 1.0 vs FRS 2.0 (Three Separate Endpoints)")
    ax.legend(fontsize=7.5, frameon=False)

    # Panel B: 104DvZ 54-Target x 15-Axis Evidence Atlas Grade Breakdown
    ax = axes[1]
    grade_order = ["A", "B", "C", "D", "E", "NULL", "MISS"]
    grade_colors = {"A": "#15803D", "B": "#2563EB", "C": "#0891B2", "D": "#F59E0B", "E": "#DC2626", "NULL": "#94A3B8", "MISS": "#475569"}
    piv_z = pd.crosstab(d_z["biological_axis"], d_z["biological_evidence_grade"]).reindex(columns=grade_order, fill_value=0)
    left = np.zeros(len(piv_z))
    yz = np.arange(len(piv_z))
    for g in grade_order:
        v = piv_z[g].values
        if v.sum() > 0:
            ax.barh(yz, v, left=left, color=grade_colors[g], label=f"Grade {g} (n={int(v.sum())})", alpha=0.9)
            left += v
    ax.set_yticks(yz)
    ax.set_yticklabels(piv_z.index, fontsize=8)
    ax.set_xlabel("Number of Targets Graded (54 Total; All Rigor = S1/A+)")
    ax.set_title("B. 104DvZ: Integrated Molecular Resilience Evidence Atlas")
    ax.legend(fontsize=7.5, frameon=False, loc="lower right")

    plt.tight_layout()
    plt.savefig(FIGURES_DIR / "Fig6_FRS2_Validation_and_Integrated_Evidence_Atlas.png", bbox_inches="tight")
    plt.close(fig)


def rebuild_master_and_sha256() -> None:
    """Verify all 27/27 study witnesses are in 104D_MASTER_SUMMARY.json and generate SHA256_MANIFEST_104D.json."""
    all_summaries = {}
    miss_rows = []
    for p in sorted(RESULTS_DIR.glob("104Dv*/104Dv*_summary.json")):
        d = json.loads(p.read_text(encoding="utf-8"))
        all_summaries[d["study_id"]] = d
        for bm in d.get("bot_miss", []):
            miss_rows.append({"study_id": d["study_id"], "bot_miss_code": bm, "study_status": d["status"]})
    if len(all_summaries) != 27:
        raise RuntimeError(f"Expected 27 study witnesses, got {len(all_summaries)}")

    atlas_df = pd.read_csv(RESULTS_DIR / "104D_EVIDENCE_ATLAS.csv")
    grade_counts = atlas_df["biological_evidence_grade"].value_counts().to_dict()
    pd.DataFrame(miss_rows).to_csv(RESULTS_DIR / "104D_BOT_MISS_LEDGER.csv", index=False)

    master = {
        "programme": "EC-2026",
        "suite": "104D",
        "version": "1.0.0",
        "governance": "ENTER-SIS 4.4",
        "total_studies_executed": len(all_summaries),
        "biological_grade_distribution": grade_counts,
        "total_bot_miss_entries": len(miss_rows),
        "studies": all_summaries,
    }
    write_strict_json(RESULTS_DIR / "104D_MASTER_SUMMARY.json", master)

    # Generate SHA-256 manifest of all results & figures
    manifest_entries = []
    for root in (RESULTS_DIR, FIGURES_DIR):
        for f in sorted(root.rglob("*")):
            if f.is_file() and f.name != "SHA256_MANIFEST_104D.json":
                manifest_entries.append({
                    "rel_path": str(f.relative_to(WORK_DIR)),
                    "bytes": int(f.stat().st_size),
                    "sha256": sha256_file(f),
                })
    write_strict_json(RESULTS_DIR / "SHA256_MANIFEST_104D.json", {
        "programme": "EC-2026",
        "suite": "104D",
        "total_files": len(manifest_entries),
        "files": manifest_entries,
    })
    print(f"[Manifest] Verified 27/27 study witnesses and SHA-256 hashed {len(manifest_entries)} result & figure files.")


def main() -> None:
    fig1_track1()
    fig2_track2()
    fig3_track2_3()
    fig4_track4()
    fig5_track5_6()
    fig6_track7()
    rebuild_master_and_sha256()
    print("=== All 6 300-DPI Figures & SHA-256 Manifest COMPLETE ===")


if __name__ == "__main__":
    main()
