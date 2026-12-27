#!/usr/bin/env python3
"""Generate 6 publication-ready 300-DPI PNG + SVG figures for Suite EMOL03_R1."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE_DIR = Path("<repo_root>/results/EMOL03")
STUDIES_DIR = BASE_DIR / "results/studies"
TABLES_DIR = BASE_DIR / "tables"
FIGURES_DIR = BASE_DIR / "figures"
FIGURES_DIR.mkdir(parents=True, exist_ok=True)


def load_study(sid: str) -> dict:
    return json.loads((STUDIES_DIR / f"{sid}.json").read_text())


def save_fig(fig: plt.Figure, stem: str) -> None:
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES_DIR / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    # Fig 1: EMOL03vA (Runs N' Poses SuCOS similarity strata) + EMOL03vD (Apo-Holo Kabsch RMSD)
    df_rnp = pd.read_csv(TABLES_DIR / "emol03_table1_runs_n_poses_similarity_strata.csv")
    sD = load_study("EMOL03vD")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    axes[0].bar(df_rnp["stratum"], df_rnp["fraction"] * 100.0, color=["#c53030", "#dd6b20", "#2b6cb0"])
    axes[0].set_ylabel("Share of Proper Ligand Systems (%)")
    axes[0].set_title("EMOL03vA: Runs N' Poses 2025.01 Training-Similarity Strata")
    axes[0].set_xticks(range(len(df_rnp)))
    axes[0].set_xticklabels(["Novel\n(SuCOS<30)", "Moderate\n(30-70)", "Memorized\n(SuCOS>=70)"])
    for i, v in enumerate(df_rnp["fraction"] * 100.0):
        axes[0].text(i, v + 1.5, f"{v:.1f}%", ha="center", fontweight="bold")
    axes[0].set_ylim(0, max(df_rnp["fraction"] * 100.0) + 12.0)

    pairs = sD["pairs"]
    axes[1].barh(
        [p["pair"] for p in pairs],
        [float(p["kabsch_ca_rmsd_A"]) for p in pairs],
        color=["#c53030" if p["exceeds_2p5A_rigid_gate"] else "#2f855a" for p in pairs],
    )
    axes[1].axvline(2.5, color="#742a2a", linestyle="--", linewidth=1.2, label="2.5 A Rigid-Docking Gate")
    axes[1].set_xlabel("Kabsch C-alpha RMSD (Angstrom)")
    axes[1].set_title("EMOL03vD: Experimental Multi-State Conformational Drift")
    axes[1].legend(frameon=False)
    save_fig(fig, "fig_EMOL03_1_runs_n_poses_multistate")

    # Fig 2: EMOL03vF (MoleculeACE Cliff vs Non-Cliff RMSE + SIE Minimax LB)
    df_mace = pd.read_csv(TABLES_DIR / "emol03_table2_moleculeace_sie_cliffs.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.5))
    x = np.arange(len(df_mace))
    w = 0.36
    axes[0].bar(x - w / 2, df_mace["test_rmse_noncliff"], width=w, label="Non-Cliff RMSE", color="#2b6cb0")
    axes[0].bar(x + w / 2, df_mace["test_rmse_cliff"], width=w, label="Activity-Cliff RMSE", color="#c53030")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(df_mace["target"], rotation=35, ha="right", fontsize=8)
    axes[0].set_ylabel("Test RMSE (pKi / pEC50)")
    axes[0].set_title("EMOL03vF: MoleculeACE Activity-Cliff Penalty")
    axes[0].legend(frameon=False)

    axes[1].barh(df_mace["target"], df_mace["sie_minimax_lb_pKi"], color="#805ad5")
    axes[1].set_xlabel("SIE Exact 2D Fibre Minimax Lower Bound (pKi)")
    axes[1].set_title("EMOL03vF: Irreducible 2D Collision Fibre Bound")
    save_fig(fig, "fig_EMOL03_2_moleculeace_sie_cliffs")

    # Fig 3: EMOL03vI (BindingDB ITC Enthalpy-Entropy Compensation) + EMOL03vJ (CycPeptMPDB Permeability)
    df_itc = pd.read_csv(TABLES_DIR / "emol03_table3_bindingdb_itc_calorimetry.csv")
    df_cyc = pd.read_csv(TABLES_DIR / "emol03_table4_cycpeptmpdb_permeability.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    if len(df_itc) > 0:
        axes[0].scatter(df_itc["dH_kcal"], df_itc["neg_TdS_kcal"], alpha=0.6, s=18, color="#2b6cb0")
        axes[0].set_xlabel("Enthalpy dH (kcal/mol)")
        axes[0].set_ylabel("Entropy Penalty -TdS (kcal/mol)")
        axes[0].set_title(f"EMOL03vI: BindingDB ITC Compensation (N={len(df_itc)})")
    else:
        axes[0].text(0.5, 0.5, "No ITC rows", ha="center", va="center")

    axes[1].scatter(df_cyc["tpsa"], df_cyc["permeability_logPapp"], alpha=0.65, s=22, color="#dd6b20")
    axes[1].axhline(-6.0, color="#2f855a", linestyle="--", linewidth=1.1, label="High Permeability (-6.0)")
    axes[1].set_xlabel("TPSA (Angstrom^2)")
    axes[1].set_ylabel("Log10 Permeability (cm/s)")
    axes[1].set_title(f"EMOL03vJ: CycPeptMPDB Permeability (N={len(df_cyc)})")
    axes[1].legend(frameon=False)
    save_fig(fig, "fig_EMOL03_3_itc_calorimetry_cycpeptmpdb")

    # Fig 4: EMOL03vK & EMOL03vN/vP (GTEx v10 Brain vs Blood Expression & Transport Falsification)
    df_gtex = pd.read_csv(TABLES_DIR / "emol03_table5_gtex_v10_e3_and_cns_expression.csv").sort_values("log2_brain_vs_blood")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    axes[0].barh(
        df_gtex["gene"],
        df_gtex["log2_brain_vs_blood"],
        color=["#2b6cb0" if v > 0 else "#c53030" for v in df_gtex["log2_brain_vs_blood"]],
    )
    axes[0].axvline(0.0, color="black", linewidth=0.9)
    axes[0].set_xlabel("Log2(Brain Median TPM / Whole Blood TPM)")
    axes[0].set_title("EMOL03vK/vN: GTEx v10 Brain vs Blood Asymmetry (14 Genes)")

    axes[1].scatter(np.log10(df_gtex["whole_blood_tpm"] + 0.01), np.log10(df_gtex["brain_median_tpm"] + 0.01), s=45, color="#805ad5")
    for _, r in df_gtex.iterrows():
        axes[1].annotate(r["gene"], (np.log10(r["whole_blood_tpm"] + 0.01), np.log10(r["brain_median_tpm"] + 0.01)), fontsize=7, xytext=(3, 2), textcoords="offset points")
    axes[1].set_xlabel("Log10(Whole Blood TPM + 0.01)")
    axes[1].set_ylabel("Log10(Brain Median TPM + 0.01)")
    axes[1].set_title("EMOL03vP: Blood-to-Brain Transport Boundary Audit")
    save_fig(fig, "fig_EMOL03_4_gtex_e3_brain_blood_transport")

    # Fig 5: EMOL03vR & EMOL03vS (CPIC Phenoconversion & OpenFDA FAERS True-PS Bystander Inflation)
    df_faers = pd.read_csv(TABLES_DIR / "emol03_table7_faers_true_ps_dili_triangulation.csv").dropna(subset=["bystander_inflation_x"]).sort_values("bystander_inflation_x")
    df_ddi = pd.read_csv(TABLES_DIR / "emol03_table6_cpic_fda_phenoconversion.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
    axes[0].barh(df_faers["drug"], df_faers["bystander_inflation_x"], color="#dd6b20")
    axes[0].axvline(1.0, color="black", linestyle=":", linewidth=1.0)
    axes[0].set_xlabel("Document-Level Bystander Inflation Factor (x)")
    axes[0].set_title("EMOL03vS: OpenFDA FAERS True-PS Inflation Stripped")

    cyp_counts = [
        int(df_ddi["cyp2d6_label"].sum()),
        int(df_ddi["cyp2c19_label"].sum()),
        int(df_ddi["cyp3a4_label"].sum()),
        int(df_ddi["hepatotoxicity_warning"].sum()),
    ]
    labels_ddi = ["CYP2D6", "CYP2C19", "CYP3A4", "Hepatotoxicity"]
    axes[1].bar(labels_ddi, cyp_counts, color=["#2b6cb0", "#319795", "#805ad5", "#c53030"])
    axes[1].set_ylabel("FDA Prescribing Labels Flagged (Count)")
    axes[1].set_title(f"EMOL03vR: CPIC/FDA Label CYP & DILI Warnings (N={len(df_ddi)})")
    save_fig(fig, "fig_EMOL03_5_faers_true_ps_cpic_ddi")

    # Fig 6: EMOL03vU (5-Axis Modality-Stratified Pareto Frontier 2.0)
    df_par = pd.read_csv(TABLES_DIR / "emol03_table8_modality_5axis_pareto.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    mods = sorted(df_par["modality"].unique())
    palette = {"Orthosteric_SM": "#2b6cb0", "Allosteric_Covalent_SM": "#dd6b20", "Degrader_PROTAC_PPI": "#805ad5", "Splice_ASO_Biologic": "#2f855a"}
    for mod in mods:
        sub = df_par[df_par["modality"] == mod]
        axes[0].scatter(sub["axis1_genetic"], sub["axis5_clinical_maturity"], s=65, label=mod, color=palette.get(mod, "#4a5568"), alpha=0.85)
        for _, r in sub[sub["pareto_optimal"] == True].iterrows():
            axes[0].annotate(r["target"], (r["axis1_genetic"], r["axis5_clinical_maturity"]), fontsize=7.5, fontweight="bold", xytext=(3, 2), textcoords="offset points")
    axes[0].set_xlabel("Axis 1: Open Targets Genetic Score")
    axes[0].set_ylabel("Axis 5: Clinical Maturity (log1p Trials / 7)")
    axes[0].set_title("EMOL03vU: 5-Axis Modality-Stratified Pareto Frontier")
    axes[0].legend(frameon=False, fontsize=7.5)

    mod_counts = df_par[df_par["pareto_optimal"] == True].groupby("modality")["target"].count()
    axes[1].bar(mod_counts.index, mod_counts.values, color=[palette.get(m, "#4a5568") for m in mod_counts.index])
    axes[1].set_xticks(range(len(mod_counts)))
    axes[1].set_xticklabels(mod_counts.index, rotation=25, ha="right", fontsize=8)
    axes[1].set_ylabel("Pareto-Certified Targets (Count)")
    axes[1].set_title("EMOL03vU: Certified Targets by Therapeutic Modality")
    save_fig(fig, "fig_EMOL03_6_modality_5axis_pareto")

    print("Generated 6 PNG + 6 SVG EMOL03 figures successfully.")


if __name__ == "__main__":
    main()
