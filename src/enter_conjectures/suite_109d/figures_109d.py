"""Publication-grade 300-DPI figure suite for Programme 109D (fig01..fig08 + contact sheet).

Reads exclusively from live verified CSV/JSON outputs in results/109D/.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from enter_conjectures.suite_109d.core_109d import Paths109D

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

PAL = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F02",
    "purple": "#7570B3",
    "green": "#1B9E77",
    "crimson": "#C0392B",
    "slate": "#5C6B73",
    "amber": "#E69F00",
}


def fig01_track1_evolution_renal(paths: Paths109D) -> Path:
    """Fig 01: Track 1 (109DvA TP53 confounding collapse + 109DvC VHL OXPHOS discordance)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    # Panel A: 109DvA TP53 raw vs proliferation+FGA adjusted across TCGA cohorts
    df_a = pd.read_csv(paths.tables / "109DvA_human_cancer_associations.csv")
    y_pos = np.arange(len(df_a))
    labels = [str(x).upper() for x in df_a["cancer"]]
    ax1.barh(y_pos + 0.18, pd.to_numeric(df_a["trunc_vs_wt_d03_g"], errors="coerce"), height=0.34, color=PAL["coral"], label="Unadjusted (Hedges' g)")
    ax1.barh(y_pos - 0.18, pd.to_numeric(df_a["adj_trunc_beta"], errors="coerce"), height=0.34, color=PAL["navy"], label="Prolif + FGA Adjusted (beta)")
    ax1.axvline(0, color="black", lw=0.8, ls="--")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.set_xlabel("Effect Size (TP53 Truncating vs WT on D03 DDR)")
    ax1.set_title("A. 109DvA: TP53-DDR Collapses After Prolif+FGA Control")
    ax1.legend(frameon=False, fontsize=8, loc="lower right")

    # Panel B: 109DvC TCGA-KIRC VHL genomic vs WT-low discordance on D08 Hypoxia & D09 OXPHOS
    df_c = pd.read_csv(paths.tables / "109DvC_renal_oxphos_discordance.csv")
    sub_c = df_c[df_c["cancer"].astype(str).str.contains("KIRC", case=False, na=False)].copy()
    x = np.arange(len(sub_c))
    w = 0.26
    ax2.bar(x - w, pd.to_numeric(sub_c["genomic_vs_wt_pres_g"], errors="coerce"), width=w, color=PAL["navy"], label="Genomic vs WT-Pres")
    ax2.bar(x, pd.to_numeric(sub_c["wt_low_vs_wt_pres_g"], errors="coerce"), width=w, color=PAL["teal"], label="WT-Low vs WT-Pres")
    ax2.bar(x + w, pd.to_numeric(sub_c["direct_discordance_genomic_vs_wt_low_g"], errors="coerce"), width=w, color=PAL["crimson"], label="Direct Discordance")
    ax2.axhline(0, color="black", lw=0.8, ls="--")
    ax2.set_xticks(x)
    ax2.set_xticklabels([str(m).replace("_", "\n") for m in sub_c["module"]], rotation=22, ha="right", fontsize=8)
    ax2.set_ylabel("Hedges' g (TCGA-KIRC)")
    ax2.set_title("B. 109DvC: KIRC VHL Genomic vs WT-Low OXPHOS Divergence")
    ax2.legend(frameon=False, fontsize=7.5, loc="upper right")

    fig.tight_layout()
    out = paths.figures / "fig01_track1_evolution_renal.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def fig02_track2_splicing_sle(paths: Paths109D) -> Path:
    """Fig 02: Track 2 (109DvD GTEx SRL/pan-tissue sQTL vs eQTL + 109DvE SLE k=2 replication)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    # Panel A: 109DvD regulatory class counts across 48 gene-tissue pairs
    df_d = pd.read_csv(paths.tables / "109DvD_pan_tissue_regulatory_classes.csv")
    if "regulatory_class" in df_d.columns:
        vc = df_d["regulatory_class"].value_counts()
        ax1.barh(range(len(vc)), vc.values, color=[PAL["navy"], PAL["teal"], PAL["amber"], PAL["slate"]][:len(vc)])
        ax1.set_yticks(range(len(vc)))
        ax1.set_yticklabels([str(x).replace("_", " ") for x in vc.index], fontsize=8.5)
        ax1.set_xlabel("Number of GTEx v8 Gene-Tissue Pairs (Total = 48)")
        ax1.set_title("A. 109DvD: GTEx v8 Pan-Tissue sQTL vs eQTL Classes")
        for i, v in enumerate(vc.values):
            ax1.text(v + 0.4, i, str(v), va="center", fontsize=8.5, fontweight="bold")

    # Panel B: 109DvE SLE D13 ISG replication (GSE112087 & GSE72509 raw vs composition-adjusted)
    df_e = pd.read_csv(paths.tables / "109DvE_host_expression_composition.csv")
    x = np.arange(len(df_e))
    ax2.bar(x - 0.18, df_e["raw_g"], width=0.34, color=PAL["coral"], label="Raw Hedges' g")
    ax2.bar(x + 0.18, df_e["comp_adj_beta"], width=0.34, color=PAL["teal"], label="Composition-Adjusted beta")
    ax2.axhline(0, color="black", lw=0.8)
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"{r['cohort']}\n(SLE={r['n_sle']}, HC={r['n_healthy']})" for _, r in df_e.iterrows()])
    ax2.set_ylabel("SLE vs Healthy Effect on D13 RNA/ISG")
    ax2.set_title("B. 109DvE: Replicated SLE D13 Elevation (Donor-Collapsed)")
    ax2.legend(frameon=False, fontsize=8.5)

    fig.tight_layout()
    out = paths.figures / "fig02_track2_splicing_sle.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def fig03_track2_proteomics_buffering(paths: Paths109D) -> Path:
    """Fig 03: 109DvF CCLE Proteome x DepMap 24Q4 RNA-seq Stoichiometric Buffering (370 lines, 10,982 genes)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    df_f = pd.read_csv(paths.tables / "109DvF_protein_complex_stoichiometry.csv")
    d_json = json.loads((paths.study_json / "109DvF.json").read_text())

    # Panel A: Complex vs Non-Complex mean RNA-Protein Spearman rho
    r0 = df_f.iloc[0]
    vals_f = [float(r0["complex_mean_rho"]), float(r0["noncomplex_mean_rho"]), float(r0["global_median_within_gene_rho"])]
    lbls_f = ["Multi-Subunit\nComplexes\n(n=55)", "Non-Complex\nModules\n(n=57)", "Global Median\n(10,982 Genes)"]
    ax1.bar([0, 1, 2], vals_f, color=[PAL["crimson"], PAL["teal"], PAL["navy"]], width=0.55)
    ax1.set_xticks([0, 1, 2])
    ax1.set_xticklabels(lbls_f, fontsize=8.5)
    ax1.set_ylabel("Within-Gene RNA-Protein Spearman rho")
    ax1.set_ylim(0, 0.68)
    ax1.set_title("A. 109DvF: Complex Stoichiometric Buffering (g = -1.66)")
    for i, v in enumerate(vals_f):
        ax1.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=9, fontweight="bold")

    # Panel B: Distribution of within-gene Spearman rho across all 10,982 genes
    df_det = pd.read_csv(paths.tables / "109DvF_detection_bias_analysis.csv")
    if "within_gene_spearman_rho" in df_det.columns:
        rhos = pd.to_numeric(df_det["within_gene_spearman_rho"], errors="coerce").dropna()
        ax2.hist(rhos, bins=35, color=PAL["navy"], alpha=0.82, edgecolor="white")
        med = float(rhos.median())
        ax2.axvline(med, color=PAL["coral"], lw=2.0, ls="--", label=f"Median rho = {med:.3f}")
        ax2.set_xlabel("Within-Gene RNA-Protein Spearman rho (370 Cell Lines)")
        ax2.set_ylabel("Gene Count")
        ax2.set_title("B. 109DvF: Global RNA-Protein Coupling (10,982 Genes)")
        ax2.legend(frameon=False, fontsize=8.5)

    fig.tight_layout()
    out = paths.figures / "fig03_track2_proteomics_buffering.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def fig04_track3_hiv_epigenetics(paths: Paths109D) -> Path:
    """Fig 04: 109DvG HIV Epigenetic Aging Attenuation (GSE53840) & Longitudinal ART Viral Drop (GSE217633)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    df_g = pd.read_csv(paths.tables / "109DvG_hiv_eaa_attenuation.csv")
    y_pos = np.arange(len(df_g))
    ax1.errorbar(
        df_g["log10_vl_beta_years"], y_pos, xerr=1.96 * df_g["log10_vl_se"],
        fmt="o", color=PAL["navy"], ecolor=PAL["slate"], capsize=4, markersize=7,
    )
    ax1.axvline(0, color="black", lw=0.8, ls="--")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([str(m).replace("_", " ") for m in df_g["model_id"]], fontsize=8.5)
    ax1.set_xlabel("log10(Viral Load) Effect on EAA (Years, 95% CI)")
    ax1.set_title("A. 109DvG: Leukocyte & CD38 Attenuation (GSE53840)")

    df_p = pd.read_csv(paths.tables / "109DvG_gse217633_longitudinal_pairs.csv")
    drops = pd.to_numeric(df_p["log10_vl_drop"], errors="coerce").dropna()
    ax2.hist(drops, bins=24, color=PAL["teal"], alpha=0.85, edgecolor="white")
    med_d = float(drops.median())
    ax2.axvline(med_d, color=PAL["coral"], lw=2.0, ls="--", label=f"Median drop = {med_d:.2f} log10")
    ax2.set_xlabel("96-Week ART Viral Load Drop (log10 copies/mL)")
    ax2.set_ylabel("Donor Pairs (n = 184)")
    ax2.set_title("B. 109DvG: ART Viral Drop (GSE217633, 85.2% <50)")
    ax2.legend(frameon=False, fontsize=8.5)

    fig.tight_layout()
    out = paths.figures / "fig04_track3_hiv_epigenetics.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def fig05_track3_senescence_xci(paths: Paths109D) -> Path:
    """Fig 05: 109DvH 3-Contrast Senescence Algebra & 109DvI 9-Model XCI Specification Curve."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), dpi=300)

    # Panel A: 109DvH H1-H6 counts (excluding H7 null for clarity)
    df_h = pd.read_csv(paths.tables / "109DvH_3contrast_H_classes.csv")
    df_h_sig = df_h[~df_h["H_class"].str.startswith("H7")].sort_values("n_genes", ascending=True)
    ax1.barh(range(len(df_h_sig)), df_h_sig["n_genes"], color=PAL["purple"])
    ax1.set_yticks(range(len(df_h_sig)))
    ax1.set_yticklabels([str(x).replace("_", " ") for x in df_h_sig["H_class"]], fontsize=8.2)
    ax1.set_xlabel("Gene Count (GSE268487, 59,486 Total)")
    ax1.set_title("A. 109DvH: Senescence vs Quiescence 3-Contrast Classes")
    for i, v in enumerate(df_h_sig["n_genes"]):
        ax1.text(v + 40, i, str(int(v)), va="center", fontsize=8)

    # Panel B: 109DvI 9-model specification curve (I0..I8)
    df_i = pd.read_csv(paths.tables / "109DvI_xci_specification_curve.csv")
    y_pos = np.arange(len(df_i))
    cols = [PAL["crimson"] if (pd.notna(v) and v > 5.0) else PAL["teal"] for v in df_i["max_vif"]]
    for i, (_, r) in enumerate(df_i.iterrows()):
        ax2.errorbar(
            r["xci_escape_beta"], i, xerr=1.96 * r["xci_escape_se"],
            fmt="o", color=cols[i], ecolor=cols[i], capsize=3, markersize=6,
        )
    ax2.axvline(0, color="black", lw=0.8, ls="--")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([str(s).replace("_", " ") for s in df_i["spec_id"]], fontsize=7.8)
    ax2.set_xlabel("XCI-Escape Beta on D13 ISG (Red = VIF > 5 Collinear)")
    ax2.set_title("B. 109DvI: 9-Model XCI Specification Curve (n = 2,692)")

    fig.tight_layout()
    out = paths.figures / "fig05_track3_senescence_xci.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def fig06_track4_coordination_cv(paths: Paths109D) -> Path:
    """Fig 06: 109DvJ Arm J1 Covariance Drift & Arm J2 Leakage-Free Nested CV."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    df_j1 = pd.read_csv(paths.tables / "109DvJ_armJ1_coordination_drift.csv")
    x = np.arange(len(df_j1))
    cols = [PAL["crimson"] if p < 0.05 else PAL["slate"] for p in df_j1["perm_p_frob"]]
    ax1.bar(x, df_j1["frob_drift"], color=cols, width=0.55)
    ax1.set_xticks(x)
    ax1.set_xticklabels([str(c).replace("_", "\n") for c in df_j1["cohort"]], fontsize=8.3)
    ax1.set_ylabel("Frobenius Covariance Drift ||Sigma_old - Sigma_young||_F")
    ax1.set_title("A. 109DvJ Arm J1: Aging Coordination Drift (500 Perms)")
    for i, (_, r) in enumerate(df_j1.iterrows()):
        ax1.text(i, r["frob_drift"] + 0.07, f"p = {r['perm_p_frob']:.3f}", ha="center", fontsize=8.5, fontweight="bold")

    df_j2 = pd.read_csv(paths.tables / "109DvJ_armJ2_leakage_free_cv.csv")
    cohorts = df_j2["cohort"].unique().tolist()
    models = ["J_means_only", "J_frozen_cov_deviation_only", "J_combined_means_plus_covdev"]
    model_labels = ["Means Only", "Frozen Cov-Dev Only", "Combined"]
    m_cols = [PAL["navy"], PAL["amber"], PAL["teal"]]
    x2 = np.arange(len(cohorts))
    w = 0.25
    for j, (m, ml, mc) in enumerate(zip(models, model_labels, m_cols)):
        vals = [float(df_j2[(df_j2["cohort"] == c) & (df_j2["model"] == m)]["auroc"].iloc[0]) for c in cohorts]
        ax2.bar(x2 + (j - 1) * w, vals, width=w, color=mc, label=ml)
    ax2.axhline(0.5, color="black", lw=0.8, ls="--")
    ax2.set_xticks(x2)
    ax2.set_xticklabels([str(c).replace("_", "\n") for c in cohorts], fontsize=8.3)
    ax2.set_ylim(0.35, 0.92)
    ax2.set_ylabel("Out-of-Fold AUROC (Leakage-Free 5-Fold CV)")
    ax2.set_title("B. 109DvJ Arm J2: Strictly Leakage-Free Aging Classification")
    ax2.legend(frameon=False, fontsize=8, loc="upper left")

    fig.tight_layout()
    out = paths.figures / "fig06_track4_coordination_cv.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def fig07_track4_healthspan_faers(paths: Paths109D) -> Path:
    """Fig 07: 109DvK Zenin Healthspan GWAS Loci & OpenFDA True-PS vs ClinicalTrials.gov v2."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    df_k = pd.read_csv(paths.tables / "109DvK_healthspan_gwas_loci.csv").sort_values("lead_neg_log10_p", ascending=True)
    cols = [PAL["crimson"] if gws else PAL["slate"] for gws in df_k["genome_wide_sig_5e8"]]
    ax1.barh(range(len(df_k)), df_k["lead_neg_log10_p"], color=cols)
    ax1.axvline(7.301, color="black", lw=1.0, ls="--", label="GWAS p = 5e-8")
    ax1.set_yticks(range(len(df_k)))
    ax1.set_yticklabels([f"{r['locus']} ({r['lead_snp']})" for _, r in df_k.iterrows()], fontsize=8.2)
    ax1.set_xlabel("-log10(p-value) in Zenin Healthspan GWAS")
    ax1.set_title("A. 109DvK: Live Healthspan GWAS Lead Loci (n = 8)")
    ax1.legend(frameon=False, fontsize=8, loc="lower right")

    df_d = pd.read_csv(paths.tables / "109DvK_faers_trueps_ctgov.csv")
    x = np.arange(len(df_d))
    ax2_t = ax2.twinx()
    ax2.bar(x - 0.18, df_d["faers_true_ps_fraction"] * 100.0, width=0.35, color=PAL["coral"], label="FAERS True-PS (%)")
    ax2_t.bar(x + 0.18, df_d["ctgov_aging_trial_count"], width=0.35, color=PAL["navy"], label="CT.gov v2 Aging Trials")
    ax2.set_xticks(x)
    ax2.set_xticklabels([d.capitalize() for d in df_d["drug"]], rotation=22, ha="right", fontsize=8.5)
    ax2.set_ylabel("OpenFDA FAERS True-PS (%)", color=PAL["coral"])
    ax2_t.set_ylabel("ClinicalTrials.gov v2 Aging Trials", color=PAL["navy"])
    ax2_t.spines["top"].set_visible(False)
    ax2.set_title("B. 109DvK: Element-Wise True-PS vs Aging Trials")

    fig.tight_layout()
    out = paths.figures / "fig07_track4_healthspan_faers.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def fig08_master_109d_atlas(paths: Paths109D) -> Path:
    """Fig 08: Programme 109D Integrated Master Evidence Matrix & 30-Ledger Governance Summary."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

    df_m = pd.read_csv(paths.ledgers / "109D_MASTER_EVIDENCE_MATRIX.csv")
    vc_out = df_m["outcome_class"].value_counts()
    o_colors = {"REPLICATED": PAL["green"], "SUPPORTED": PAL["teal"], "CONTEXT_DEPENDENT": PAL["amber"]}
    ax1.bar(range(len(vc_out)), vc_out.values, color=[o_colors.get(k, PAL["slate"]) for k in vc_out.index], width=0.55)
    ax1.set_xticks(range(len(vc_out)))
    ax1.set_xticklabels([str(k).replace("_", "\n") for k in vc_out.index], fontsize=9)
    ax1.set_ylabel("Number of Studies (Total = 12)")
    ax1.set_ylim(0, max(vc_out.values) + 1.5)
    ax1.set_title("A. Programme 109D Outcome Classification (All Grade A)")
    for i, v in enumerate(vc_out.values):
        ax1.text(i, v + 0.15, str(int(v)), ha="center", fontsize=9.5, fontweight="bold")

    # Panel B: bot_MISS boundaries per study across 109DvA-L
    y_pos = np.arange(len(df_m))
    cols2 = [PAL["teal"] if n == 0 else PAL["amber"] for n in df_m["n_bot_miss"]]
    ax2.barh(y_pos, df_m["n_bot_miss"], color=cols2)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(df_m["study_id"], fontsize=8.5)
    ax2.set_xlabel("Typed bot_MISS Boundaries Documented (0 = 100% Full Live)")
    ax2.set_title("B. ENTER-SIS 4.4 Boundary Transparency (30/30 Ledgers PASS)")
    ax2.invert_yaxis()

    fig.tight_layout()
    out = paths.figures / "fig08_master_109d_atlas.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def build_all_figures(paths: Paths109D) -> List[Path]:
    figs = [
        fig01_track1_evolution_renal(paths),
        fig02_track2_splicing_sle(paths),
        fig03_track2_proteomics_buffering(paths),
        fig04_track3_hiv_epigenetics(paths),
        fig05_track3_senescence_xci(paths),
        fig06_track4_coordination_cv(paths),
        fig07_track4_healthspan_faers(paths),
        fig08_master_109d_atlas(paths),
    ]
    # Build 4x2 contact sheet for fast visual QC
    imgs = [Image.open(p).convert("RGB") for p in figs]
    tw, th = 900, 380
    sheet = Image.new("RGB", (tw * 2, th * 4), (255, 255, 255))
    for i, im in enumerate(imgs):
        im_r = im.resize((tw, th), Image.Resampling.LANCZOS)
        sheet.paste(im_r, ((i % 2) * tw, (i // 2) * th))
    sheet.save(paths.figures / "contact_sheet_109d_qc.png")
    return figs


if __name__ == "__main__":
    p = Paths109D.discover()
    out_figs = build_all_figures(p)
    for f in out_figs:
        print("Rendered:", f.name, f"{f.stat().st_size / 1024:.1f} KB")
