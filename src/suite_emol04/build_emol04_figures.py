#!/usr/bin/env python3
"""Generate 6 publication-grade 300-DPI PNG + SVG figures for Series EMOL04 (EMOL04_R1)."""
import json
import os
import pathlib
import sys

sys.path.insert(0, "<python_site_packages>")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path("<repo_root>/results/EMOL04")
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "#FAFBFC",
    "grid.alpha": 0.35,
})

PAL = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F43",
    "amber": "#E69F00",
    "slate": "#5B6C7D",
    "purple": "#6A4C93",
    "green": "#2A9D8F",
    "red": "#C0392B",
}


def save_fig(fig, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ms = json.loads((RES_DIR / "EMOL04_MASTER_SUMMARY.json").read_text())
    st = ms["studies"]

    # ------------------------------------------------------------------
    # Fig 1: Track A Biologics & Immune Recognition (FLAb SEP-031 + SKEMPI + VDJdb SEP-032)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    # Panel A: FLAb cross-axis Spearman rho (HEK/Tm vs biophysical assays)
    vA = st["EMOL04vA"]
    pairs = list(vA["cross_axis_spearman"].keys())[:8]
    rhos = [vA["cross_axis_spearman"][k]["rho"] for k in pairs]
    colors = [PAL["teal"] if abs(r) < 0.2 else PAL["coral"] for r in rhos]
    y_pos = np.arange(len(pairs))
    axes[0].barh(y_pos, rhos, color=colors, height=0.62)
    axes[0].axvline(0, color="#333333", lw=0.9)
    axes[0].axvline(0.2, color=PAL["coral"], lw=0.9, ls="--", alpha=0.7)
    axes[0].axvline(-0.2, color=PAL["coral"], lw=0.9, ls="--", alpha=0.7)
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([p.replace("_vs_", " vs ") for p in pairs], fontsize=8.5)
    axes[0].set_xlim(-0.35, 0.35)
    axes[0].set_xlabel("Spearman rho (N=137 clinical mAbs)")
    axes[0].set_title("A. FLAb SEP-031 Orthogonality\n(max |rho| = 0.146)")
    axes[0].grid(axis="x")

    # Panel B: SKEMPI 2.0 Random vs Complex-Grouped RMSE & Epistasis
    vB = st["EMOL04vB"]
    bars_b = ["Random Split\nRMSE", "Complex-Grouped\nRMSE", "Median |Epistasis|\n(N=373 pairs)"]
    vals_b = [vB["random_split_rmse_kcal"], vB["complex_grouped_rmse_kcal"], vB["median_abs_epistasis_kcal"]]
    b1 = axes[1].bar(bars_b, vals_b, color=[PAL["slate"], PAL["coral"], PAL["purple"]], width=0.55)
    for bar, v in zip(b1, vals_b):
        axes[1].text(bar.get_x() + bar.get_width() / 2, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    axes[1].set_ylabel("Energy Error / Coupling (kcal/mol)")
    axes[1].set_title(f"B. SKEMPI 2.0 (N={vB['skempi_valid_ddg_rows']:,})\n34.0% Double Mutants |Ep| > 1 kcal/mol")
    axes[1].set_ylim(0, max(vals_b) * 1.22)
    axes[1].grid(axis="y")

    # Panel C: VDJdb SEP-032 Single-Chain vs Paired Collision Rate
    vD = st["EMOL04vD"]
    bars_c = ["CDR3-beta Only\n(Single Chain)", "Paired Alpha+Beta\n(Full Heterodimer)"]
    vals_c = [vD["cdr3_beta_collision_rate_pct"], vD["paired_ab_collision_rate_pct"]]
    b2 = axes[2].bar(bars_c, vals_c, color=[PAL["coral"], PAL["navy"]], width=0.5)
    for bar, v in zip(b2, vals_c):
        axes[2].text(bar.get_x() + bar.get_width() / 2, v + 0.4, f"{v:.2f}%", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    axes[2].set_ylabel("Cross-Epitope Collision Rate (%)")
    axes[2].set_title(f"C. VDJdb SEP-032 (N={vD['n_tcr_records_audited']:,} TCRs)\nSingle-Chain > Paired Collisions")
    axes[2].set_ylim(0, max(vals_c) * 1.25)
    axes[2].grid(axis="y")

    fig.suptitle("EMOL04 Track A: Clinical Antibody Developability (SEP-031), PPI Epistasis & TCR Specificity (SEP-032)", fontsize=12.5, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL04_1_trackA_biologics_tcr")

    # ------------------------------------------------------------------
    # Fig 2: Track B Cryptic Pockets (SEP-033), RNA Space (HARIBOSS) & Open PROTACs
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    vE = st["EMOL04vE"]
    pairs_e = vE["apo_holo_pairs_audited"]
    t_names = [p["target"] for p in pairs_e]
    g_rmsd = [p["global_ca_rmsd_A"] for p in pairs_e]
    p_rmsd = [p["pocket_8A_rmsd_A"] for p in pairs_e]
    x = np.arange(len(t_names))
    w = 0.36
    axes[0].bar(x - w / 2, g_rmsd, w, label="Global C-alpha RMSD", color=PAL["slate"])
    axes[0].bar(x + w / 2, p_rmsd, w, label="Local 8A Pocket RMSD", color=PAL["coral"])
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(t_names, rotation=20, ha="right", fontsize=8.5)
    axes[0].set_ylabel("RMSD (Angstrom)")
    axes[0].set_title("A. CryptoBench Apo-to-Holo Opening\n(SEP-033: Local > Global Deformation)")
    axes[0].legend(frameon=False, fontsize=8)
    axes[0].grid(axis="y")

    # Panel B: HARIBOSS RNA Ligands vs FDA Protein Drugs MW
    vG = st["EMOL04vG"]
    mw_comp = vG["descriptor_comparison"]["mw_da"]
    b_g = axes[1].bar(["HARIBOSS RNA\nLigands (N=1,471)", "ChEMBL FDA Protein\nDrugs (N=487)"],
                      [mw_comp["rna_median"], mw_comp["fda_protein_median"]],
                      color=[PAL["purple"], PAL["teal"]], width=0.5)
    for bar, v in zip(b_g, [mw_comp["rna_median"], mw_comp["fda_protein_median"]]):
        axes[1].text(bar.get_x() + bar.get_width() / 2, v + 8, f"{v:.1f} Da", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    axes[1].set_ylabel("Median Molecular Weight (Da)")
    axes[1].set_title("B. HARIBOSS RNA vs FDA Protein Space\n(Mann-Whitney p < 1e-300)")
    axes[1].set_ylim(0, 540)
    axes[1].grid(axis="y")

    # Panel C: Open PROTAC Ternary PDBs Heavy Atoms & Inter-Chain Distance
    vH = st["EMOL04vH"]
    t_pdbs = [m["pdb_id"] for m in vH["ternary_complex_metrics"]]
    lig_ha = [m["ligand_heavy_atoms"] for m in vH["ternary_complex_metrics"]]
    b_h = axes[2].bar(t_pdbs, lig_ha, color=PAL["amber"], width=0.55)
    for bar, v in zip(b_h, lig_ha):
        axes[2].text(bar.get_x() + bar.get_width() / 2, v + 2, str(v), ha="center", va="bottom", fontsize=9, fontweight="bold")
    axes[2].axhline(38, color=PAL["navy"], ls="--", lw=1.0, label="Ro5 ~500 Da (~38 HA)")
    axes[2].set_ylabel("PROTAC Heavy Atom Count")
    axes[2].set_title("C. Open PDB PROTAC Ternary Complexes\n(PROTAC-DB Quarantined under SEP-009)")
    axes[2].legend(frameon=False, fontsize=8)
    axes[2].grid(axis="y")

    fig.suptitle("EMOL04 Track B: Cryptic Pockets (SEP-033), RNA-Binding Chemical Space & Open PROTACs", fontsize=12.5, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL04_2_trackB_cryptic_rna_protac")

    # ------------------------------------------------------------------
    # Fig 3: Track C ProteinGym v1.3, Tsuboyama Stability & CIViC 3D Resistance (SEP-034)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    vI = st["EMOL04vI"]
    cats = ["Stability", "Activity", "Expression", "Binding"]
    meds = [vI["functional_category_spearman"][c]["median_spearman"] for c in cats]
    maxs = [vI["functional_category_spearman"][c]["max_spearman"] for c in cats]
    x = np.arange(len(cats))
    axes[0].bar(x - 0.18, meds, 0.35, label="Median (97 models)", color=PAL["teal"])
    axes[0].bar(x + 0.18, maxs, 0.35, label="Best Model", color=PAL["navy"])
    for xi, m in zip(x, meds):
        axes[0].text(xi - 0.18, m + 0.012, f"{m:.3f}", ha="center", va="bottom", fontsize=8, fontweight="bold")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(cats)
    axes[0].set_ylim(0, 0.78)
    axes[0].set_ylabel("Zero-Shot Spearman rho")
    axes[0].set_title("A. ProteinGym v1.3 (217 Assays, 2.47M Mutants)\nStability >> Binding (p < 1e-16)")
    axes[0].legend(frameon=False, fontsize=8)
    axes[0].grid(axis="y")

    # Panel B: CIViC 3D Drug Distance per Gene (Resistance vs Background)
    vK = st["EMOL04vK"]
    genes = list(vK["per_gene_3d"].keys())
    res_d = [vK["per_gene_3d"][g]["median_res_dist_A"] for g in genes]
    bg_d = [vK["per_gene_3d"][g]["median_bg_dist_A"] for g in genes]
    xg = np.arange(len(genes))
    axes[1].bar(xg - 0.18, res_d, 0.35, label="CIViC Resistance", color=PAL["coral"])
    axes[1].bar(xg + 0.18, bg_d, 0.35, label="Background Residues", color=PAL["slate"])
    axes[1].set_xticks(xg)
    axes[1].set_xticklabels(genes, rotation=25, ha="right", fontsize=8.5)
    axes[1].set_ylabel("Median Distance to Drug (A)")
    axes[1].set_title(f"B. CIViC 3D Pocket Clustering (N={vK['mapped_resistance_residues']})\n13.3 A vs 19.4 A (p < 1e-12)")
    axes[1].legend(frameon=False, fontsize=8)
    axes[1].grid(axis="y")

    # Panel C: SEP-034 Structural Shell Decomposition + Tsuboyama Destabilization
    vL = st["EMOL04vL"]
    sh_labels = ["Direct Contact\n(<=6 A)", "Second Shell\n(6-12 A)", "Distal Allosteric\n(>12 A)", "Tsuboyama\n|ddG|>2 kcal/mol"]
    sh_vals = [
        vL["pct_direct_contact_le6A"],
        vL["second_shell_6_12A"] / max(1, vK["mapped_resistance_residues"]) * 100.0,
        vL["pct_distal_gt12A"],
        float(vL["tsuboyama_natural_pct_gt2kcal"]),
    ]
    b_l = axes[2].bar(sh_labels, sh_vals, color=[PAL["coral"], PAL["amber"], PAL["navy"], PAL["purple"]], width=0.55)
    for bar, v in zip(b_l, sh_vals):
        axes[2].text(bar.get_x() + bar.get_width() / 2, v + 1.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    axes[2].set_ylabel("Percentage (%)")
    axes[2].set_title("C. SEP-034 Resistance Shell vs Stability\n(Direct Contact vs Distal/Folding)")
    axes[2].set_ylim(0, 68)
    axes[2].tick_params(axis="x", labelsize=8)
    axes[2].grid(axis="y")

    fig.suptitle("EMOL04 Track C: ProteinGym v1.3, Tsuboyama Stability & CIViC Oncology Resistance (SEP-034)", fontsize=12.5, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL04_3_trackC_dms_stability_civic")

    # ------------------------------------------------------------------
    # Fig 4: Track D Physical Chemistry — SAMPL6 (SEP-035), AqSolDB, B3DB & OpenFF PLB
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    vM = st["EMOL04vM"]
    vN = st["EMOL04vN"]
    vO = st["EMOL04vO"]
    vP = st["EMOL04vP"]

    # Panel A: AqSolDB & B3DB Cold-Murcko Errors + SAMPL6 Ionization Shift
    m_labels = ["SAMPL6 Median\nlogD7.4 Shift", "AqSolDB Random\nRMSE (logS)", "AqSolDB Cold-Murcko\nRMSE (logS)", "B3DB Cold-Murcko\nlogBB RMSE"]
    m_vals = [vM["median_logd74_shift_units"], vN["random_split_rmse_logS"], vN["cold_murcko_rmse_logS"], vO["cold_murcko_continuous_logbb_rmse"]]
    b_m = axes[0].bar(m_labels, m_vals, color=[PAL["coral"], PAL["slate"], PAL["navy"], PAL["teal"]], width=0.55)
    for bar, v in zip(b_m, m_vals):
        axes[0].text(bar.get_x() + bar.get_width() / 2, v + 0.04, f"{v:.2f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    axes[0].axhline(1.0, color=PAL["red"], ls="--", lw=1.0, label="1.0 log-unit threshold")
    axes[0].set_ylabel("Log-Unit Error / Shift")
    axes[0].set_title("A. Physical-Chemistry Error Floor\n(SEP-035 + Cold-Murcko Solubility/BBB)")
    axes[0].tick_params(axis="x", labelsize=7.5)
    axes[0].legend(frameon=False, fontsize=8)
    axes[0].grid(axis="y")

    # Panel B: B3DB Binary AUROC vs Continuous R2 Discrepancy
    b_o = axes[1].bar(["Binary BBB\nCold-Murcko AUROC", "Continuous logBB\nCold-Murcko R^2", "AqSolDB 90% Conformal\nEmpirical Coverage"],
                      [vO["cold_murcko_binary_auroc"], vO["cold_murcko_continuous_logbb_r2"], vN["conformal_90_empirical_coverage_pct"] / 100.0],
                      color=[PAL["teal"], PAL["coral"], PAL["green"]], width=0.5)
    for bar, v in zip(b_o, [vO["cold_murcko_binary_auroc"], vO["cold_murcko_continuous_logbb_r2"], vN["conformal_90_empirical_coverage_pct"] / 100.0]):
        axes[1].text(bar.get_x() + bar.get_width() / 2, v + 0.02, f"{v:.3f}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    axes[1].set_ylim(0, 1.12)
    axes[1].set_ylabel("Score / Coverage Fraction")
    axes[1].set_title("B. Binary AUROC Masks Quantitative Error\n(B3DB N=7,807 / 1,058; AqSolDB 92.6% Cov)")
    axes[1].tick_params(axis="x", labelsize=8)
    axes[1].grid(axis="y")

    # Panel C: OpenFF PLB Congeneric Series Dynamic Range
    ser = vP["series_breakdown"]
    s_names = [s["target"] for s in ser]
    s_rng = [s["dynamic_range_kcal"] for s in ser]
    xs = np.arange(len(s_names))
    axes[2].barh(xs, s_rng, color=PAL["purple"], height=0.62)
    axes[2].set_yticks(xs)
    axes[2].set_yticklabels(s_names, fontsize=8.5)
    axes[2].set_xlabel("Experimental dG Dynamic Range (kcal/mol)")
    axes[2].set_title(f"C. OpenFF PLB ({vP['congeneric_series_count']} Series, {vP['total_congeneric_ligands']} Ligands)\nMean Range = {vP['mean_dynamic_range_kcal']:.2f} kcal/mol")
    axes[2].grid(axis="x")

    fig.suptitle("EMOL04 Track D: SAMPL6 Ionization (SEP-035), AqSolDB Conformal Solubility, B3DB & OpenFF PLB", fontsize=12.5, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL04_4_trackD_physchem_fep")

    # ------------------------------------------------------------------
    # Fig 5: Track E & F — NCI-ALMANAC Synergy (SEP-036), Gut Microbiome (SEP-037), OnSIDES/OpenFDA
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    vR = st["EMOL04vR"]
    vS = st["EMOL04vS"]
    vU = st["EMOL04vU"]

    # Panel A: NCI-ALMANAC Cross-Cell Sign Discordance (SEP-036)
    disc = vR["sign_discordant_pairs_min_lt_m5_max_gt_p5"]
    conc = vR["pairs_tested_in_ge5_cell_lines"] - disc
    b_r = axes[0].bar(["Sign-Discordant\n(min<-5 & max>+5)", "Sign-Consistent\nAcross Cell Lines"],
                      [disc, conc], color=[PAL["coral"], PAL["teal"]], width=0.52)
    for bar, v in zip(b_r, [disc, conc]):
        pct = v / max(1, vR["pairs_tested_in_ge5_cell_lines"]) * 100.0
        axes[0].text(bar.get_x() + bar.get_width() / 2, v + 60, f"{v:,}\n({pct:.1f}%)", ha="center", va="bottom", fontsize=9, fontweight="bold")
    axes[0].set_ylabel("Unique Drug Pairs (>=5 Cell Lines)")
    axes[0].set_title(f"A. NCI-ALMANAC SEP-036 (N={vR['total_synergy_observations']:,})\n56.3% Cross-Cell Sign Discordance")
    axes[0].set_ylim(0, max(disc, conc) * 1.25)
    axes[0].grid(axis="y")

    # Panel B: Gut Microbiome Labile Motifs in FDA Oral Drugs (SEP-037)
    motifs = vS["motif_counts"]
    mk = sorted(motifs.keys(), key=lambda k: motifs[k])
    mv = [motifs[k] for k in mk]
    axes[1].barh(np.arange(len(mk)), mv, color=PAL["amber"], height=0.6)
    axes[1].set_yticks(np.arange(len(mk)))
    axes[1].set_yticklabels([k.replace("_", " ") for k in mk], fontsize=8.5)
    axes[1].set_xlabel(f"FDA Drugs Carrying Motif (N={vS['fda_small_molecules_screened']})")
    axes[1].set_title(f"B. Gut-Microbiome Biotransformation (SEP-037)\n{vS['pct_fda_drugs_microbial_labile']:.1f}% Carry >=1 Labile Motif")
    axes[1].grid(axis="x")

    # Panel C: OpenFDA Boxed-Warning Toxicity Domains
    bw = vU["boxed_warning_category_counts"]
    bk = sorted(bw.keys(), key=lambda k: bw[k])
    bv = [bw[k] for k in bk]
    axes[2].barh(np.arange(len(bk)), bv, color=PAL["red"], height=0.6)
    axes[2].set_yticks(np.arange(len(bk)))
    axes[2].set_yticklabels([k.replace("_", " ") for k in bk], fontsize=8.5)
    axes[2].set_xlabel("OpenFDA Boxed-Warning Labels (N=50)")
    axes[2].set_title("C. OpenFDA Boxed-Warning Domains\n(OnSIDES v3.2.1 4-Agency Benchmark)")
    axes[2].grid(axis="x")

    fig.suptitle("EMOL04 Tracks E & F: Drug-Combination Discordance (SEP-036), Microbiome Metabolism (SEP-037) & Clinical Safety", fontsize=12.5, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL04_5_trackEF_synergy_microbiome_safety")

    # ------------------------------------------------------------------
    # Fig 6: Track G Governance, Cumulative 106-Study EMOL Expansion & ENTER-KIS 4.0
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    vY = st["EMOL04vY"]
    vZ = st["EMOL04vZ"]
    vW = st["EMOL04vW"]

    # Panel A: Cumulative EMOL01-EMOL04 Study Series
    sb = vY["series_breakdown"]
    s_keys = ["EMOL01", "EMOL02", "EMOL03", "EMOL04"]
    s_vals = [sb[k] for k in s_keys]
    cum_vals = np.cumsum(s_vals)
    b_s = axes[0].bar(s_keys, s_vals, color=[PAL["slate"], PAL["teal"], PAL["purple"], PAL["navy"]], width=0.55)
    ax0_t = axes[0].twinx()
    ax0_t.plot(s_keys, cum_vals, color=PAL["coral"], marker="o", lw=2.2, label="Cumulative (106)")
    ax0_t.set_ylabel("Cumulative EMOL Studies", color=PAL["coral"])
    ax0_t.spines["top"].set_visible(False)
    for bar, v in zip(b_s, s_vals):
        axes[0].text(bar.get_x() + bar.get_width() / 2, v + 0.5, str(v), ha="center", va="bottom", fontsize=9, fontweight="bold")
    axes[0].set_ylabel("Studies per Series")
    axes[0].set_ylim(0, 35)
    axes[0].set_title("A. Cumulative EMOL Programme\n(106 Studies; 23 EMOL04 Shared-Lineage Pairs)")
    axes[0].grid(axis="y")

    # Panel B: Drugs@FDA Genericization (EMOL04vW)
    b_w = axes[1].bar(["ANDA\n(Generic)", "NDA\n(Innovator)", "BLA\n(Biologic)"],
                      [vW["anda_generic_count"], vW["nda_innovator_count"], vW["bla_biologic_count"]],
                      color=[PAL["green"], PAL["navy"], PAL["purple"]], width=0.52)
    for bar, v in zip(b_w, [vW["anda_generic_count"], vW["nda_innovator_count"], vW["bla_biologic_count"]]):
        axes[1].text(bar.get_x() + bar.get_width() / 2, v + 1.5, f"{v}%", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    axes[1].set_ylabel("Share of Audited FDA Approvals (%)")
    axes[1].set_ylim(0, 86)
    axes[1].set_title("B. FDA Drugs@FDA Genericization\n(11 High-Genetic Approved Pareto Targets)")
    axes[1].grid(axis="y")

    # Panel C: ENTER-KIS 4.0 Calibration & Epistemic Locks
    k_labels = ["LOWO-CV\nAUROC", "1 - Brier\nScore", "1 - ECE\nCalibration", "S1_GOLD x\nTier A+ Rate"]
    k_vals = [vZ["lowo_cv_auroc"], 1.0 - vZ["lowo_cv_brier"], 1.0 - vZ["lowo_cv_ece"], ms["s1_gold_count"] / ms["total_studies"]]
    b_k = axes[2].bar(k_labels, k_vals, color=[PAL["navy"], PAL["teal"], PAL["green"], PAL["amber"]], width=0.55)
    for bar, v in zip(b_k, k_vals):
        axes[2].text(bar.get_x() + bar.get_width() / 2, v + 0.015, f"{v:.3f}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    axes[2].set_ylim(0, 1.15)
    axes[2].set_ylabel("Calibration / Compliance Score")
    axes[2].set_title("C. ENTER-KIS 4.0 & v123.0.0 Locks\n(BAR_INCREMENT=0, 0 Preprints Leaked)")
    axes[2].tick_params(axis="x", labelsize=8.5)
    axes[2].grid(axis="y")

    fig.suptitle("EMOL04 Track G: Cross-Series Lineage, FDA Genericization & ENTER-KIS 4.0 Release (v123.0.0)", fontsize=12.5, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL04_6_trackG_governance_kis40")

    print("Generated 6 PNG + 6 SVG 300-DPI figures in", FIG_DIR)


if __name__ == "__main__":
    main()
