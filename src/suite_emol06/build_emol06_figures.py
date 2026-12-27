#!/usr/bin/env python3
"""
Generate 6 publication-grade 300-DPI figures (PNG + SVG) for Series EMOL06 (EMOL06_R1)
directly from results/EMOL06_MASTER_RESULTS.json.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.environ.get("EMOL06_WORK_DIR", str(Path(__file__).resolve().parents[2] / "results" / "EMOL06"))
RESULTS_PATH = os.path.join(BASE_DIR, "results", "EMOL06_MASTER_RESULTS.json")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

PALETTE = {
    "navy": "#1B365D",
    "teal": "#008080",
    "coral": "#D95F43",
    "amber": "#E09F3E",
    "slate": "#5C6B73",
    "violet": "#6B4C9A",
    "green": "#2E7D32",
    "crimson": "#B71C1C",
}


def save_fig(fig, name: str) -> None:
    fig.savefig(os.path.join(FIG_DIR, f"{name}.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, f"{name}.svg"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    with open(RESULTS_PATH, "r", encoding="utf-8") as f:
        master = json.load(f)
    by_id = {s["study_id"]: s for s in master["studies"]}

    # -------------------------------------------------------------------------
    # Fig 1: Track A — PROTAC vs Molecular Glue bRo5 Cliff & Ternary Interfaces
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    m_b = by_id["EMOL06vB"]["metrics"]
    t_rows = sorted(m_b["ternary_table"], key=lambda x: x["interchain_ca_contacts_8A"], reverse=True)
    pdbs = [r["pdb"] for r in t_rows]
    contacts = [r["interchain_ca_contacts_8A"] for r in t_rows]
    axes[0].barh(pdbs[::-1], contacts[::-1], color=PALETTE["navy"], edgecolor="white")
    for i, val in enumerate(contacts[::-1]):
        axes[0].text(val + 10, i, str(val), va="center", fontsize=9, fontweight="bold")
    axes[0].set_title("A. Ternary Co-Crystal Contacts (EMOL06vB)")
    axes[0].set_xlabel("Interchain Cα Contacts (< 8 Å)")
    axes[0].set_xlim(0, max(contacts) * 1.18)

    m_c = by_id["EMOL06vC"]["metrics"]
    cats = ["MW (Da / 10)", "TPSA (Å² / 2)", "RotB × 10"]
    glue_vals = [m_c["median_mw_glues_Da"] / 10.0, m_c["median_tpsa_glues_A2"] / 2.0, m_c["median_rotb_glues"] * 10.0]
    protac_vals = [m_c["median_mw_protacs_Da"] / 10.0, m_c["median_tpsa_protacs_A2"] / 2.0, m_c["median_rotb_protacs"] * 10.0]
    x = np.arange(len(cats))
    w = 0.36
    axes[1].bar(x - w / 2, glue_vals, w, label="Molecular Glues (n=5)", color=PALETTE["teal"])
    axes[1].bar(x + w / 2, protac_vals, w, label="Clinical PROTACs (n=6)", color=PALETTE["coral"])
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(cats)
    axes[1].set_ylabel("Scaled Property Value")
    axes[1].set_title(f"B. PROTAC vs Glue bRo5 Cliff (p={m_c['mannwhitney_p_mw_protac_gt_glue']:.4f})")
    axes[1].legend(frameon=False, fontsize=8.5)

    m_d = by_id["EMOL06vD"]["metrics"]
    e3_rows = sorted(m_d["e3_table"], key=lambda r: r["var_per_100aa"], reverse=True)
    e3_names = [r["e3_ligase"] for r in e3_rows]
    e3_dens = [r["var_per_100aa"] for r in e3_rows]
    colors_e3 = [PALETTE["crimson"] if v > 10 else PALETTE["slate"] for v in e3_dens]
    axes[2].bar(e3_names, e3_dens, color=colors_e3)
    axes[2].set_title("C. E3 Ligase Variant Density (EMOL06vD)")
    axes[2].set_ylabel("UniProt Variants / 100 aa")
    axes[2].tick_params(axis="x", rotation=30)
    for i, val in enumerate(e3_dens):
        axes[2].text(i, val + 1.2, f"{val:.1f}", ha="center", fontsize=8.5)

    fig.suptitle("EMOL06 Track A: Targeted Protein Degradation, Ternary Interfaces & E3 Constraint (SEP-045)", fontsize=13, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL06_1_trackA_protac_glues")

    # -------------------------------------------------------------------------
    # Fig 2: Track B — RNA-Targeting Small Molecules & SEP-046
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    m_e = by_id["EMOL06vE"]["metrics"]
    rna_rows = sorted(m_e["rna_complex_table"], key=lambda r: r["phosphates_within_8A_of_ligand"], reverse=True)
    axes[0].barh([r["pdb"] for r in rna_rows][::-1], [r["phosphates_within_8A_of_ligand"] for r in rna_rows][::-1], color=PALETTE["violet"])
    axes[0].set_title("A. RNA Pocket Phosphates < 8 Å (EMOL06vE)")
    axes[0].set_xlabel("Backbone Phosphate Atoms within 8 Å")

    m_f = by_id["EMOL06vF"]["metrics"]
    props = ["Median HBD", "TPSA / 30 (Å²)"]
    rna_v = [m_f["median_hbd_rna_binders"], m_f["median_tpsa_rna_binders"] / 30.0]
    fda_v = [m_f["median_hbd_fda_protein_drugs"], m_f["median_tpsa_fda_protein_drugs"] / 30.0]
    x = np.arange(len(props))
    axes[1].bar(x - w / 2, rna_v, w, label="RNA Binders (n=21)", color=PALETTE["violet"])
    axes[1].bar(x + w / 2, fda_v, w, label="FDA Protein Drugs (n=348)", color=PALETTE["slate"])
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(props)
    axes[1].set_ylabel("Scaled Value")
    axes[1].set_title(f"B. RNA vs Protein Space (AUROC={m_f['cv5_auroc_rna_vs_protein_drug']:.3f})")
    axes[1].legend(frameon=False, fontsize=8.5)

    m_g = by_id["EMOL06vG"]["metrics"]
    groups = ["Polycationic\n(≥3 amines, n=10)", "Motif-Selective\n(≤2 amines, n=11)"]
    tpsa_vals = [m_g["median_tpsa_polycationic_A2"], m_g["median_tpsa_selective_A2"]]
    clogp_vals = [m_g["median_clogp_polycationic"], m_g["median_clogp_selective"]]
    ax2 = axes[2]
    bars = ax2.bar(groups, tpsa_vals, width=0.45, color=[PALETTE["coral"], PALETTE["teal"]])
    ax2.set_ylabel("Median TPSA (Å²)")
    ax2.set_title(f"C. SEP-046 Charge Cliff (p={m_g['mannwhitney_p_tpsa_polycat_gt_selective']:.4f})")
    for b, clp in zip(bars, clogp_vals):
        ax2.text(b.get_x() + b.get_width() / 2, b.get_height() + 6, f"TPSA={b.get_height():.0f}\ncLogP={clp:.2f}", ha="center", fontsize=8.5, fontweight="bold")
    ax2.set_ylim(0, max(tpsa_vals) * 1.25)

    fig.suptitle("EMOL06 Track B: RNA-Targeting Small-Molecule Chemistry & Electrostatic Separation (SEP-046)", fontsize=13, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL06_2_trackB_rna_targeting")

    # -------------------------------------------------------------------------
    # Fig 3: Track C — Natural Products, PAINS & Herb-Drug Interactions (SEP-047)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    m_i = by_id["EMOL06vI"]["metrics"]
    m_j = by_id["EMOL06vJ"]["metrics"]
    labels_c = ["Median Fsp3", "PAINS Rate", "Brenk Rate"]
    np_vals = [m_i["median_fsp3_natural_products"], m_j["botanical_pains_rate"], m_j["botanical_brenk_rate"]]
    fda_vals = [m_i["median_fsp3_fda_drugs"], m_j["fda_drug_pains_rate"], 0.0]
    x = np.arange(len(labels_c))
    axes[0].bar(x - w / 2, np_vals, w, label="Natural Products / Botanicals", color=PALETTE["green"])
    axes[0].bar(x[:2] + w / 2, fda_vals[:2], w, label="FDA Synthetic Drugs", color=PALETTE["slate"])
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels_c)
    axes[0].set_ylabel("Fraction / Rate")
    axes[0].set_title(f"A. NP 3D & PAINS (OR={m_j['fisher_or_botanical_pains_gt_fda']:.2f}, p={m_j['fisher_p_botanical_pains_gt_fda']:.3f})")
    axes[0].legend(frameon=False, fontsize=8.5)

    m_k = by_id["EMOL06vK"]["metrics"]
    axes[1].bar(["Potent CYP\nInhibitors", "Murcko-CV\nAUROC"], [m_k["potent_cyp_inh_fraction"], m_k["murcko_cv_auroc_cyp_inhibition"]], color=[PALETTE["amber"], PALETTE["navy"]], width=0.5)
    axes[1].set_ylim(0, 1.0)
    axes[1].set_ylabel("Score / Fraction")
    axes[1].set_title(f"B. CYP HDI Model (n={m_k['n_cyp_inhibition_records']}, {m_k['n_unique_murcko_scaffolds']} scaffolds)")
    for idx, val in enumerate([m_k["potent_cyp_inh_fraction"], m_k["murcko_cv_auroc_cyp_inhibition"]]):
        axes[1].text(idx, val + 0.03, f"{val:.3f}", ha="center", fontweight="bold")

    m_l = by_id["EMOL06vL"]["metrics"]
    faers_hdi = sorted(m_l["faers_hdi_bleed_hep_pct"].items(), key=lambda kv: kv[1], reverse=True)
    axes[2].barh([k for k, _ in faers_hdi][::-1], [v for _, v in faers_hdi][::-1], color=PALETTE["coral"])
    axes[2].set_xlabel("FAERS Bleeding / Hepatotoxicity Share (%)")
    axes[2].set_title("C. OpenFDA FAERS HDI Signals (EMOL06vL)")

    fig.suptitle("EMOL06 Track C: Natural Products, Botanical PAINS & Herb–Drug Interactions (SEP-047)", fontsize=13, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL06_3_trackC_natural_products_hdi")

    # -------------------------------------------------------------------------
    # Fig 4: Track D — Antimicrobial Resistance & Gram-Negative Permeability (SEP-048)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    m_m = by_id["EMOL06vM"]["metrics"]
    amr_cats = ["Biochem Enzyme\nIC50 (n=39)", "Gram-Positive\nMIC (n=250)", "Gram-Negative\nMIC (n=487)"]
    amr_vals = [m_m["median_pchembl_enzyme_ic50"], m_m["median_pchembl_gram_pos_mic"], m_m["median_pchembl_gram_neg_mic"]]
    bars = axes[0].bar(amr_cats, amr_vals, color=[PALETTE["navy"], PALETTE["teal"], PALETTE["coral"]], width=0.55)
    axes[0].set_ylabel("Median pChEMBL Activity")
    axes[0].set_ylim(0, 8.0)
    axes[0].set_title(f"A. SEP-048 Permeability Drop (-{m_m['enzyme_to_gram_neg_dropoff_log']:.2f} log)")
    for b in bars:
        axes[0].text(b.get_x() + b.get_width() / 2, b.get_height() + 0.15, f"{b.get_height():.2f}", ha="center", fontweight="bold")

    m_n = by_id["EMOL06vN"]["metrics"]
    gn_gp_labels = ["cLogP", "TPSA / 50 (Å²)"]
    gn_v = [m_n["gram_neg_median_clogp"], m_n["gram_neg_median_tpsa"] / 50.0]
    gp_v = [m_n["gram_pos_median_clogp"], m_n["gram_pos_median_tpsa"] / 50.0]
    x = np.arange(len(gn_gp_labels))
    axes[1].bar(x - w / 2, gn_v, w, label="Gram-Negative", color=PALETTE["coral"])
    axes[1].bar(x + w / 2, gp_v, w, label="Gram-Positive", color=PALETTE["teal"])
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(gn_gp_labels)
    axes[1].set_title(f"B. eNTRy Separation (Murcko AUROC={m_n['murcko_cv_auroc_gn_vs_gp']:.3f})")
    axes[1].legend(frameon=False, fontsize=8.5)

    m_o = by_id["EMOL06vO"]["metrics"]
    aro_labels = ["Beta-Lactamase\n(5,454)", "Other ARO\n(3,037)", "Efflux Pumps\n(553)"]
    other_aro = max(m_o["n_card_aro_ontology_terms"] - m_o["n_beta_lactamase_terms"] - m_o["n_efflux_pump_terms"], 0)
    aro_counts = [m_o["n_beta_lactamase_terms"], other_aro, m_o["n_efflux_pump_terms"]]
    axes[2].bar(aro_labels, aro_counts, color=[PALETTE["crimson"], PALETTE["slate"], PALETTE["amber"]], width=0.55)
    axes[2].set_ylabel("CARD ARO Ontology Terms")
    axes[2].set_title(f"C. CARD ARO Resistome (n={m_o['n_card_aro_ontology_terms']:,})")

    fig.suptitle("EMOL06 Track D: Antimicrobial Resistance, Gram-Negative Permeability & CARD ARO (SEP-048)", fontsize=13, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL06_4_trackD_amr_permeability")

    # -------------------------------------------------------------------------
    # Fig 5: Track E — Metalloenzymes & Hansen Ames Mutagenicity / N-Nitroso (SEP-049)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    m_q = by_id["EMOL06vQ"]["metrics"]
    mbg_items = sorted(m_q["mbg_class_counts"].items(), key=lambda kv: kv[1], reverse=True)
    axes[0].barh([k for k, _ in mbg_items][::-1], [v for _, v in mbg_items][::-1], color=PALETTE["navy"])
    axes[0].set_xlabel("ChEMBL Metalloenzyme Assays")
    axes[0].set_title("A. MBG Class Distribution (EMOL06vQ)")

    m_r = by_id["EMOL06vR"]["metrics"]
    r_labels = ["Random 5-Fold\nCV AUROC", "Murcko Scaffold\nCV AUROC", "Conformal\nCoverage"]
    r_vals = [m_r["random_cv5_auroc"], m_r["murcko_cv5_auroc"], m_r["conformal_empirical_coverage"]]
    bars = axes[1].bar(r_labels, r_vals, color=[PALETTE["slate"], PALETTE["teal"], PALETTE["violet"]], width=0.55)
    axes[1].set_ylim(0, 1.0)
    axes[1].set_ylabel("Metric Value")
    axes[1].set_title(f"B. Hansen Ames (n={m_r['n_hansen_compounds_parsed']:,}, Drop={m_r['scaffold_leakage_auroc_drop']:.3f})")
    for b in bars:
        axes[1].text(b.get_x() + b.get_width() / 2, b.get_height() + 0.025, f"{b.get_height():.3f}", ha="center", fontweight="bold")

    m_s = by_id["EMOL06vS"]["metrics"]
    s_labels = [f"N-Nitroso\n(n={m_s['n_n_nitroso_compounds_in_hansen']})", "Non-Nitroso\n(n=6,310)"]
    s_vals = [100.0 * m_s["n_nitroso_ames_positive_rate"], 100.0 * m_s["non_nitroso_ames_positive_rate"]]
    bars = axes[2].bar(s_labels, s_vals, color=[PALETTE["crimson"], PALETTE["slate"]], width=0.5)
    axes[2].set_ylim(0, 108)
    axes[2].set_ylabel("Ames-Positive Rate (%)")
    axes[2].set_title(f"C. REV-001b N-Nitroso Enrichment (OR={m_s['fisher_or_n_nitroso_ames']:.2f})")
    for b in bars:
        axes[2].text(b.get_x() + b.get_width() / 2, b.get_height() + 2.5, f"{b.get_height():.1f}%", ha="center", fontweight="bold")

    fig.suptitle("EMOL06 Track E: Metalloenzyme MBG Selectivity & Hansen Ames Mutagenicity (SEP-049)", fontsize=13, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL06_5_trackE_metallo_ames")

    # -------------------------------------------------------------------------
    # Fig 6: Track F & Track G — MitoCarta 3.0, Mitotoxicity & 160-Study Programme Atlas
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    m_v = by_id["EMOL06vV"]["metrics"]
    mito_loc = [(k, v) for k, v in m_v["submitochondrial_localization_counts"].items() if v >= 30]
    mito_loc = sorted(mito_loc, key=lambda kv: kv[1], reverse=True)
    axes[0].barh([k for k, _ in mito_loc][::-1], [v for _, v in mito_loc][::-1], color=PALETTE["teal"])
    axes[0].set_xlabel("Human MitoCarta 3.0 Genes")
    axes[0].set_title(f"A. MitoCarta 3.0 Compartments (n={m_v['n_mitocarta3_human_genes']:,})")

    m_x = by_id["EMOL06vX"]["metrics"]
    m_w = by_id["EMOL06vW"]["metrics"]
    mito_faers = sorted(m_x["faers_mitotox_rates"].items(), key=lambda kv: kv[1], reverse=True)
    axes[1].barh([k for k, _ in mito_faers][::-1], [v for _, v in mito_faers][::-1], color=PALETTE["coral"])
    axes[1].set_xlabel("FAERS Mitotoxicity Share (%)")
    axes[1].set_title(f"B. Clinical Mitotox FAERS (OXPHOS cLogP={m_w['median_clogp_oxphos_inhibitors']:.2f})")

    m_y = by_id["EMOL06vY"]["metrics"]
    ser = list(m_y["series_study_counts"].keys())
    cum_counts = np.cumsum([m_y["series_study_counts"][k] for k in ser])
    axes[2].plot(ser, cum_counts, marker="o", linewidth=2.5, markersize=8, color=PALETTE["navy"])
    axes[2].fill_between(ser, cum_counts, alpha=0.15, color=PALETTE["navy"])
    for i, val in enumerate(cum_counts):
        axes[2].text(i, val + 5, str(val), ha="center", fontweight="bold", fontsize=9)
    axes[2].set_ylim(0, 185)
    axes[2].set_ylabel("Cumulative EMOL Studies")
    axes[2].set_title("C. EMOL01–EMOL06 Growth (160 Studies, 51 Rules)")

    fig.suptitle("EMOL06 Tracks F–G: MitoCarta 3.0, Clinical Mitotoxicity & ENTER-KIS 6.0 Closure (SEP-050/051)", fontsize=13, fontweight="bold", y=1.03)
    fig.tight_layout()
    save_fig(fig, "fig_EMOL06_6_trackFG_mito_programme")

    print("Generated 6 300-DPI figures (PNG + SVG) in", FIG_DIR)


if __name__ == "__main__":
    main()
