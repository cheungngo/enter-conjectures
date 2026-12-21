"""
Publication-Grade 300-DPI Figure Generator (fig01-fig20) for Programme EC-2026 Suite 111A (111A-R2).
Strictly plots live empirical outputs from results/ CSV and JSON files.
"""
import json
import math
from pathlib import Path
from typing import List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core_111a import FIG_DIR, PRIMARY_RECEPTORS, RES_DIR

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

PALETTE = ["#1B4F72", "#C0392B", "#1E8449", "#D4AC0D", "#6C3483", "#2E86C1", "#CA6F1E", "#5D6D7E"]


def save_fig(fig, name: str) -> Path:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    p = FIG_DIR / name
    fig.savefig(p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return p


def generate_all_20_figures() -> List[str]:
    print("[Figures] Generating 20 publication-grade 300-DPI figures (fig01-fig20)...")
    created = []

    # fig01: Public-data provenance & biological-unit donor inventory (111Av0, 111AvL)
    inv = pd.read_csv(RES_DIR / "111Av0_donor_inventory.csv")
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    y = np.arange(len(inv))
    ax.barh(y - 0.18, np.log10(inv["n_geo_records"].clip(lower=1)), height=0.35, color="#85C1E9", label="GEO Records (log10)")
    ax.barh(y + 0.18, np.log10(inv["n_independent_units"].clip(lower=1)), height=0.35, color="#1B4F72", label="Independent Biological Units (log10)")
    ax.set_yticks(y); ax.set_yticklabels(inv["accession"] + " (" + inv["study"] + ")", fontsize=8)
    ax.set_xlabel("log10(Count)"); ax.set_title("Fig 01: Public-Data Biological-Unit Audit (111Av0)")
    ax.legend(frameon=False, fontsize=8); ax.invert_yaxis()
    created.append(save_fig(fig, "fig01_provenance_biological_units.png").name)

    # fig02: Prenatal-to-adult estrogen receptor expression trajectories (BrainSpan, 111AvA)
    bs = pd.read_csv(RES_DIR / "111AvA_brainspan_trajectories.csv")
    fig, ax = plt.subplots(figsize=(8.0, 4.5))
    bins_order = sorted(bs["dev_bin"].unique())
    for idx, g in enumerate(PRIMARY_RECEPTORS):
        sub = bs[bs["gene"] == g].set_index("dev_bin").reindex(bins_order)
        ax.plot(range(len(bins_order)), sub["mean_log2_rpkm"], marker="o", lw=2, color=PALETTE[idx], label=g)
    ax.set_xticks(range(len(bins_order))); ax.set_xticklabels([b.split("_", 1)[-1] for b in bins_order], rotation=25, ha="right")
    ax.set_ylabel("Donor Mean log2(RPKM + 1)"); ax.set_title("Fig 02: BrainSpan Prenatal-to-Adult Estrogen Receptor Trajectories (111AvA)")
    ax.legend(frameon=False)
    created.append(save_fig(fig, "fig02_brainspan_receptor_trajectories.png").name)

    # fig03: GTEx v10 & HPA regional estrogen receptor atlas (111AvA)
    gtex_b = pd.read_csv(RES_DIR / "111AvA_gtex_v10_brain_tpm.csv", index_col=0)
    hpa_b = pd.read_csv(RES_DIR / "111AvA_hpa_brain_ntpm.csv", index_col=0)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
    genes_show = [g for g in PRIMARY_RECEPTORS + ["ABCA8", "NR4A2", "ATP2A2", "ATP5MC3", "ENO1", "LDHB"] if g in gtex_b.index]
    im1 = ax1.imshow(np.log2(gtex_b.loc[genes_show].values + 1.0), aspect="auto", cmap="viridis")
    ax1.set_yticks(range(len(genes_show))); ax1.set_yticklabels(genes_show, fontsize=8)
    ax1.set_xticks(range(gtex_b.shape[1])); ax1.set_xticklabels([c.replace("Brain - ", "")[:14] for c in gtex_b.columns], rotation=45, ha="right", fontsize=7)
    ax1.set_title("GTEx v10 Brain Median log2(TPM+1)")
    plt.colorbar(im1, ax=ax1, fraction=0.04)
    genes_h = [g for g in genes_show if g in hpa_b.index]
    im2 = ax2.imshow(np.log2(hpa_b.loc[genes_h].values + 1.0), aspect="auto", cmap="magma")
    ax2.set_yticks(range(len(genes_h))); ax2.set_yticklabels(genes_h, fontsize=8)
    ax2.set_xticks(range(hpa_b.shape[1])); ax2.set_xticklabels([c[:14] for c in hpa_b.columns], rotation=45, ha="right", fontsize=7)
    ax2.set_title("HPA Brain Region log2(nTPM+1)")
    plt.colorbar(im2, ax=ax2, fraction=0.04)
    fig.suptitle("Fig 03: GTEx v10 & HPA Regional Estrogen & Bioenergetic Atlas (111AvA)", fontweight="bold")
    created.append(save_fig(fig, "fig03_gtex_hpa_regional_atlas.png").name)

    # fig04: GTEx v8-to-v10 concordance & donor overlap (111AvA)
    gc = pd.read_csv(RES_DIR / "111AvA_gtex_v8_v10_concordance.csv").dropna(subset=["v8_v10_log2_r"]).sort_values("v8_v10_log2_r")
    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    colors = ["#C0392B" if st else "#1B4F72" for st in gc["symbol_transition"]]
    ax.barh(range(len(gc)), gc["v8_v10_log2_r"], color=colors)
    ax.set_yticks(range(len(gc))); ax.set_yticklabels(gc["gene"], fontsize=7.5)
    ax.set_xlim(max(0.7, gc["v8_v10_log2_r"].min() - 0.05), 1.005)
    ax.set_xlabel("Cross-Release log2(TPM+1) Pearson r (GTEx v8 vs v10)")
    ax.set_title("Fig 04: GTEx v8-to-v10 Concordance (Red = Symbol Transition ATP5G3->ATP5MC3)")
    created.append(save_fig(fig, "fig04_gtex_v8_v10_concordance.png").name)

    # fig05: Estradiol response at 24h vs 7d in GSE355836 (111AvB)
    e2g = pd.read_csv(RES_DIR / "111AvB_candidate_genes.csv")
    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    p24 = e2g[e2g["timepoint"] == "24h"].set_index("gene")
    p7d = e2g[e2g["timepoint"] == "7d"].set_index("gene")
    common = [g for g in p7d.index if g in p24.index]
    x = np.arange(len(common))
    ax.bar(x - 0.18, p24.loc[common, "dz"], width=0.35, color="#5DADE2", label="24h E2 vs Veh (n=5 pairs, p_min=0.0625)")
    ax.bar(x + 0.18, p7d.loc[common, "dz"], width=0.35, color="#1B4F72", label="7d E2 vs Veh (n=13 pairs)")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(common, rotation=30, ha="right")
    ax.set_ylabel("Paired Standardized Effect (dz)"); ax.set_title("Fig 05: Estradiol Transcriptional Response at 24h vs 7d (GSE355836, 111AvB)")
    ax.legend(frameon=False, fontsize=8)
    created.append(save_fig(fig, "fig05_estradiol_24h_vs_7d.png").name)

    # fig06: Module TOST equivalence forest plot (111AvB)
    tost = pd.read_csv(RES_DIR / "111AvB_module_tost_results.csv")
    t7 = tost[tost["timepoint"] == "7d"].copy()
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    y = np.arange(len(t7))
    ax.axvspan(-0.35, 0.35, color="#D5F5E3", alpha=0.7, label="Primary TOST Margin (+/-0.35 SD)")
    ax.axvspan(-0.50, 0.50, color="#FCF3CF", alpha=0.35, label="Sensitivity Margin (+/-0.50 SD)")
    ax.axvline(0, color="black", lw=0.8, ls="--")
    for idx, (_, r) in enumerate(t7.iterrows()):
        c = "#C0392B" if r["p_ttest"] < 0.05 else ("#1E8449" if r["equiv_050"] else "#5D6D7E")
        ax.plot([r["ci90_lo"], r["ci90_hi"]], [idx, idx], color=c, lw=2.2)
        ax.plot(r["dz"], idx, "o", color=c, ms=6)
    ax.set_yticks(y); ax.set_yticklabels(t7["module_id"] + ": " + t7["module_name"].str[:26], fontsize=8)
    ax.set_xlabel("Paired dz with 90% CI (7-day 10 nM E2 vs Vehicle)"); ax.set_title("Fig 06: Module TOST Equivalence Forest Plot (GSE355836 7d, 111AvB)")
    ax.legend(frameon=False, fontsize=8, loc="lower right"); ax.invert_yaxis()
    created.append(save_fig(fig, "fig06_tost_equivalence_forest.png").name)

    # fig07: XCI erosion & autosomal pathway sensitivity (111AvC)
    xc = pd.read_csv(RES_DIR / "111AvC_autosomal_confounding.csv")
    fig, ax = plt.subplots(figsize=(8.0, 4.5))
    y = np.arange(len(xc))
    ax.barh(y - 0.18, xc["rho_xci_erosion"], height=0.35, color="#8E44AD", label="Spearman rho vs XCI Erosion Proxy")
    ax.barh(y + 0.18, xc["rho_xist"], height=0.35, color="#2E86C1", label="Spearman rho vs XIST")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels(xc["module_id"] + ": " + xc["module_name"].str[:28], fontsize=8)
    ax.set_xlabel("Spearman Correlation (Female PFC Donors)"); ax.set_title("Fig 07: XCI Erosion Proxy & Autosomal Pathway Sensitivity (111AvC)")
    ax.legend(frameon=False, fontsize=8); ax.invert_yaxis()
    created.append(save_fig(fig, "fig07_xci_autosomal_sensitivity.png").name)

    # fig08: Cross-model schizophrenia developmental replication (111AvD)
    d_coh = pd.read_csv(RES_DIR / "111AvD_per_cohort_genes.csv")
    d_meta = pd.read_csv(RES_DIR / "111AvD_gene_meta_analysis.csv")
    prim = d_meta[d_meta["is_primary_12"]].sort_values("meta_g")
    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    y = np.arange(len(prim))
    ax.axvline(0, color="black", lw=0.8, ls="--")
    for idx, (_, r) in enumerate(prim.iterrows()):
        if pd.notna(r["ci_lo"]) and pd.notna(r["ci_hi"]):
            ax.plot([r["ci_lo"], r["ci_hi"]], [idx, idx], color="#1B4F72", lw=2)
        ax.plot(r["meta_g"], idx, "s", color="#1B4F72", ms=6, label="Paule-Mandel Meta" if idx == 0 else "")
        sub_c = d_coh[d_coh["gene"] == r["gene"]]
        for ci, (_, cr) in enumerate(sub_c.iterrows()):
            ax.plot(cr["hedges_g"], idx + (ci - 1) * 0.12, "o", ms=4, alpha=0.75, color=PALETTE[(ci + 1) % len(PALETTE)],
                    label=cr["model"] if idx == 0 else "")
    ax.set_yticks(y); ax.set_yticklabels(prim["gene"], fontsize=8.5)
    ax.set_xlabel("Donor-Level Hedges' g (SCZ vs CON)"); ax.set_title("Fig 08: Cross-Model Developmental Replication (NPC, Interneuron, Organoid; 111AvD)")
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    created.append(save_fig(fig, "fig08_developmental_replication.png").name)

    # fig09: Glycolysis-OXPHOS-calcium Ledoit-Wolf coordination shifts (111AvE)
    co = pd.read_csv(RES_DIR / "111AvE_coordination_ledoit_wolf.csv")
    piv_c = co.pivot_table(index="module_id", columns="cohort", values="delta_C", aggfunc="first")
    fig, ax = plt.subplots(figsize=(8.0, 4.5))
    im = ax.imshow(piv_c.values, cmap="RdBu_r", vmin=-0.35, vmax=0.35, aspect="auto")
    ax.set_yticks(range(len(piv_c.index))); ax.set_yticklabels(piv_c.index, fontsize=8.5)
    ax.set_xticks(range(len(piv_c.columns))); ax.set_xticklabels(piv_c.columns, rotation=20, ha="right", fontsize=8.5)
    for i in range(piv_c.shape[0]):
        for j in range(piv_c.shape[1]):
            v = piv_c.values[i, j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8, color="black")
    plt.colorbar(im, ax=ax, label="Delta C (r_SCZ - r_CTRL)")
    ax.set_title("Fig 09: Ledoit-Wolf Shrinkage Coordination Shifts Across 4 Brain Cohorts (111AvE)")
    created.append(save_fig(fig, "fig09_coordination_matrices.png").name)

    # fig10: Mitochondrial-content-adjusted MitoRNA & maintenance effects (111AvE)
    mito = pd.read_csv(RES_DIR / "111AvE_mitorna_oxphos_adjusted.csv")
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    x = np.arange(len(mito))
    ax.bar(x - 0.18, mito["beta_diag_unadj"], width=0.35, color="#5DADE2", label="Unadjusted MitoRNA (M10) Diagnosis Beta")
    ax.bar(x + 0.18, mito["beta_diag_oxphos_adj"], width=0.35, color="#C0392B", label="OXPHOS-Adjusted MitoRNA (108BvG Model)")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(mito["cohort"], rotation=15, ha="right")
    ax.set_ylabel("Diagnosis Effect Beta (SCZ vs CON)"); ax.set_title("Fig 10: OXPHOS-Adjusted Mitochondrial RNA Maintenance (111AvE.3)")
    ax.legend(frameon=False, fontsize=8)
    created.append(save_fig(fig, "fig10_oxphos_adjusted_mitorna.png").name)

    # fig11: DLPFC cortical-layer molecular localization (111AvF)
    loc = pd.read_csv(RES_DIR / "111AvF_layer_cell_localization.csv").set_index("gene")
    l_cols = [c for c in loc.columns if c.startswith("rho_L") or c == "rho_WM"]
    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    im = ax.imshow(loc[l_cols].values, cmap="RdBu_r", vmin=-0.8, vmax=0.8, aspect="auto")
    ax.set_yticks(range(len(loc.index))); ax.set_yticklabels(loc.index, fontsize=8.5)
    ax.set_xticks(range(len(l_cols))); ax.set_xticklabels([c.replace("rho_", "") for c in l_cols], fontsize=8.5)
    for i in range(len(loc.index)):
        for j in range(len(l_cols)):
            v = loc[l_cols].values[i, j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.5)
    plt.colorbar(im, ax=ax, label="Spearman rho with Cortical Layer Markers")
    ax.set_title("Fig 11: DLPFC Cortical-Layer Molecular Localization (111AvF.1)")
    created.append(save_fig(fig, "fig11_cortical_layer_localization.png").name)

    # fig12: Cell-composition attenuation waterfall M0->M4 (111AvF)
    att = pd.read_csv(RES_DIR / "111AvF_m0_m4_attenuation.csv")
    fig, ax = plt.subplots(figsize=(9.0, 4.8))
    y = np.arange(len(att))
    ax.barh(y - 0.2, att["beta_M0"].abs(), height=0.35, color="#5DADE2", label="|Beta M0| (Unadjusted Diagnosis)")
    ax.barh(y + 0.2, att["beta_M3_cell"].abs(), height=0.35, color="#1B4F72", label="|Beta M3| (+Cell Composition Adjusted)")
    ax.set_yticks(y); ax.set_yticklabels(att["feature"].str[:32], fontsize=8)
    ax.set_xlabel("|Standardized Diagnosis Beta|"); ax.set_title("Fig 12: DLPFC Cell-Composition Attenuation (M0 vs M3, 111AvF.2)")
    ax.legend(frameon=False, fontsize=8); ax.invert_yaxis()
    created.append(save_fig(fig, "fig12_cell_composition_attenuation.png").name)

    # fig13: Calcium-pump gene vs isoform discordance (111AvG)
    dtu = pd.read_csv(RES_DIR / "111AvG_isoform_dtu.csv")
    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    if not dtu.empty:
        sc = ax.scatter(dtu["gene_hedges_g"], dtu["delta_IF"], c=-np.log10(dtu["p_dtu"].clip(lower=1e-6)),
                        cmap="plasma", s=45, alpha=0.85, edgecolors="k", lw=0.4)
        plt.colorbar(sc, ax=ax, label="-log10(DTU p-value)")
        top_d = dtu.nsmallest(6, "p_dtu")
        for _, r in top_d.iterrows():
            ax.annotate(f"{r['gene']} ({r['isoform']})", (r["gene_hedges_g"], r["delta_IF"]), fontsize=7, xytext=(4, 3), textcoords="offset points")
    ax.axhline(0, color="gray", ls="--", lw=0.8); ax.axvline(0, color="gray", ls="--", lw=0.8)
    ax.set_xlabel("Gene-Level Hedges' g (GSE282552)"); ax.set_ylabel("Isoform Fraction Shift (Delta IF, SCZ - CON)")
    ax.set_title("Fig 13: Calcium-Pump & Synaptic Gene vs Isoform Discordance (111AvG)")
    created.append(save_fig(fig, "fig13_gene_vs_isoform_discordance.png").name)

    # fig14: Schizophrenia genetic support across 30 candidate genes (111AvH)
    gen = pd.read_csv(RES_DIR / "111AvH_genetic_evidence_matrix.csv").head(15)
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    y = np.arange(len(gen))
    ax.barh(y - 0.18, gen["ot_scz_gwas_l2g_score"], height=0.35, color="#C0392B", label="GWAS / L2G Genetic Score")
    ax.barh(y + 0.18, gen["ot_scz_overall_score"], height=0.35, color="#1B4F72", label="Overall SCZ Association Score")
    ax.set_yticks(y); ax.set_yticklabels(gen["gene"], fontsize=8.5)
    ax.set_xlabel("Open Targets SCZ (MONDO_0005090) Score"); ax.set_title("Fig 14: Schizophrenia Genetic Support Across Candidate Genes (111AvH)")
    ax.legend(frameon=False, fontsize=8); ax.invert_yaxis()
    created.append(save_fig(fig, "fig14_schizophrenia_genetic_support.png").name)

    # fig15: Genetic evidence tier breakdown & chrX PGC3 locus ledger (111AvH)
    gen_all = pd.read_csv(RES_DIR / "111AvH_genetic_evidence_matrix.csv")
    tier_cnts = gen_all["genetic_classification"].value_counts()
    fig, ax = plt.subplots(figsize=(7.8, 4.2))
    ax.bar(range(len(tier_cnts)), tier_cnts.values, color=["#5D6D7E", "#C0392B", "#D4AC0D", "#2E86C1"][:len(tier_cnts)])
    ax.set_xticks(range(len(tier_cnts))); ax.set_xticklabels([t.replace("_", "\n") for t in tier_cnts.index], fontsize=8)
    for i, v in enumerate(tier_cnts.values):
        ax.text(i, v + 0.4, str(v), ha="center", fontweight="bold")
    ax.set_ylabel("Number of Candidate Genes (Total = 30)"); ax.set_title("Fig 15: Genetic Evidence Classification & Distinct-Signal Ledger (111AvH)")
    created.append(save_fig(fig, "fig15_genetic_tier_ledger.png").name)

    # fig16: Drug-naive peripheral blood frozen signature generalization (111AvI)
    bld = pd.read_csv(RES_DIR / "111AvI_blood_frozen_transport.csv")
    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    y = np.arange(len(bld))
    ax.axvline(0.5, color="black", ls="--", lw=0.8)
    for idx, (_, r) in enumerate(bld.iterrows()):
        c = "#1E8449" if (r["p_mwu"] < 0.05) else "#1B4F72"
        ax.plot([r["auroc_ci_lo"], r["auroc_ci_hi"]], [idx, idx], color=c, lw=2.2)
        ax.plot(r["auroc"], idx, "o", color=c, ms=6)
    ax.set_yticks(y); ax.set_yticklabels(bld["module_id"] + ": " + bld["module_name"].str[:28], fontsize=8)
    ax.set_xlim(0.30, 0.80); ax.set_xlabel("Frozen Within-Sample Rank AUROC (95% Bootstrap CI)")
    ax.set_title("Fig 16: Drug-Naive First-Episode Blood Transport (GSE243841, n=181; 111AvI)")
    ax.invert_yaxis()
    created.append(save_fig(fig, "fig16_blood_frozen_transport.png").name)

    # fig17: GSE152027 methylation cohort sex x diagnosis audit & leukocyte sensitivity (111AvI)
    sI = json.loads((RES_DIR / "111AvI_summary.json").read_text())
    sbs = sI["gse152027_dnam_audit"]["status_by_sex"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    labels = sorted(sbs.keys())
    ax1.bar(range(len(labels)), [sbs[k] for k in labels], color=["#2E86C1" if "_M" in k else "#C0392B" for k in labels])
    ax1.set_xticks(range(len(labels))); ax1.set_xticklabels(labels, rotation=25)
    ax1.set_ylabel("Samples (Total = 800)"); ax1.set_title("GSE152027 DNAm Status x Sex Audit")
    y2 = np.arange(len(bld))
    ax2.barh(y2 - 0.18, bld["beta_unadj"], height=0.35, color="#5DADE2", label="Unadjusted Beta")
    ax2.barh(y2 + 0.18, bld["beta_leuk_adj"], height=0.35, color="#1B4F72", label="Leukocyte-Adjusted Beta")
    ax2.axvline(0, color="black", lw=0.8); ax2.set_yticks(y2); ax2.set_yticklabels(bld["module_id"], fontsize=8)
    ax2.set_xlabel("Standardized Diagnosis Effect"); ax2.set_title("GSE243841 Leukocyte-Composition Sensitivity")
    ax2.legend(frameon=False, fontsize=7.5); ax2.invert_yaxis()
    fig.suptitle("Fig 17: Blood Epigenetic Cohort Audit & Leukocyte Sensitivity (111AvI)", fontweight="bold")
    created.append(save_fig(fig, "fig17_dnam_audit_leukocyte_sensitivity.png").name)

    # fig18: Pharmacological, clinical trial & openFDA VTE landscape (111AvJ)
    ct = pd.read_csv(RES_DIR / "111AvJ_clinical_trials_summary.csv")
    faers = pd.read_csv(RES_DIR / "111AvJ_openfda_faers_vte.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax1.bar(ct["drug"], ct["n_trials"], color="#1B4F72", label="Total SCZ Trials")
    ax1.bar(ct["drug"], ct["n_with_public_results"], color="#1E8449", label="With Public Results")
    ax1.set_ylabel("ClinicalTrials.gov v2 Studies"); ax1.set_title("Human Schizophrenia Trials"); ax1.legend(frameon=False, fontsize=8)
    if not faers.empty:
        y = np.arange(len(faers))
        ax2.axvline(1.0, color="black", ls="--", lw=0.8)
        for idx, (_, r) in enumerate(faers.iterrows()):
            if pd.notna(r["vte_ror"]):
                ax2.plot([r["vte_ror_ci95_lo"], r["vte_ror_ci95_hi"]], [idx, idx], color="#C0392B", lw=2.2)
                ax2.plot(r["vte_ror"], idx, "o", color="#C0392B", ms=6)
        ax2.set_yticks(y); ax2.set_yticklabels(faers["drug"])
        ax2.set_xscale("log"); ax2.set_xlabel("openFDA VTE ROR (95% CI, log scale)")
        ax2.set_title("openFDA VTE Reporting Disproportionality")
    fig.suptitle("Fig 18: Estrogenic Clinical Trials & Pharmacovigilance Landscape (111AvJ)", fontweight="bold")
    created.append(save_fig(fig, "fig18_pharmacology_trials_faers.png").name)

    # fig19: Integrated cross-modal sex-bioenergetics-calcium atlas (111AvK)
    atlas = pd.read_csv(RES_DIR / "111A_MASTER_EVIDENCE_MATRIX.csv").set_index("gene")
    cols_show = [c for c in ["dev_meta_g", "pfc_beta_diag", "pfc_beta_sex_inter", "blood_drug_naive_g", "ot_scz_gwas_l2g"] if c in atlas.columns]
    mat_a = atlas[cols_show].copy()
    # Z-normalize each column for display only (preserving NaN as gray)
    mat_z = (mat_a - mat_a.mean()) / mat_a.std().replace(0, 1)
    fig, ax = plt.subplots(figsize=(8.2, 6.0))
    cmap = plt.cm.RdBu_r.copy(); cmap.set_bad("#E5E7E9")
    im = ax.imshow(mat_z.values, cmap=cmap, vmin=-2.5, vmax=2.5, aspect="auto")
    ax.set_yticks(range(len(mat_z.index))); ax.set_yticklabels(mat_z.index, fontsize=8)
    ax.set_xticks(range(len(cols_show))); ax.set_xticklabels(["Dev Meta g", "PFC Diag", "PFC Sex*Diag", "Blood g", "GWAS L2G"], rotation=20, ha="right")
    plt.colorbar(im, ax=ax, label="Column-Standardized Z (Gray = Missing, NOT Zero)")
    ax.set_title("Fig 19: Integrated Cross-Modal Sex-Bioenergetics-Calcium Atlas (111AvK)")
    created.append(save_fig(fig, "fig19_integrated_cross_modal_atlas.png").name)

    # fig20: Publication 18-claim closure & two-axis grading (111AvL)
    cl = pd.read_csv(RES_DIR / "111A_CLAIM_CLOSURE.csv")
    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    y = np.arange(len(cl))
    tier_colors = {"A++": "#145A32", "A+": "#1E8449", "A": "#2E86C1", "B": "#D4AC0D", "C": "#CA6F1E", "N": "#7D3C98", "U": "#7F8C8D", "X": "#C0392B", "M": "#95A5A6"}
    cols_bar = [tier_colors.get(t, "#5D6D7E") for t in cl["evidence_axis"]]
    ax.barh(y, cl["E_score_100"], color=cols_bar)
    ax.set_yticks(y); ax.set_yticklabels(cl["claim_id"] + " [" + cl["two_axis_grade"] + "]: " + cl["claim"].str[:42], fontsize=7.5)
    for i, (_, r) in enumerate(cl.iterrows()):
        ax.text(r["E_score_100"] + 1.0, i, f"{r['E_score_100']:.1f}", va="center", fontsize=7.5)
    ax.set_xlim(0, 108); ax.set_xlabel("5-Dimension Evidence Score E = 25*(0.30D + 0.25R + 0.15Q + 0.15C + 0.15S)")
    ax.set_title("Fig 20: 18-Claim Publication Closure & Two-Axis Grading (SCZ-01..SCZ-18, 111AvL)")
    ax.invert_yaxis()
    created.append(save_fig(fig, "fig20_claim_closure_two_axis_grading.png").name)

    print(f"  [Figures] Generated {len(created)}/20 300-DPI figures in {FIG_DIR}")
    return created
