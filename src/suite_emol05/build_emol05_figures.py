#!/usr/bin/env python3
"""Generate 6 publication-grade 300-DPI PNG + SVG figures for Series EMOL05 (EMOL05_R1)."""
import json
import os
import sys

sys.path.insert(0, ".venv/site-packages")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = os.environ.get("EMOL05_WORK_DIR", str(Path(__file__).resolve().parents[2] / "results" / "EMOL05"))
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})


def save_fig(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, f"{name}.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, f"{name}.svg"), bbox_inches="tight")
    plt.close(fig)


def main():
    master = json.load(open(os.path.join(RES_DIR, "EMOL05_MASTER_RESULTS.json")))
    by_id = {s["study_id"]: s["metrics"] for s in master["studies"]}

    # --- FIG 1: Track A — Covalent Warheads & Cys 3D Microenvironment (SEP-038) ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    va, vb, vc = by_id["EMOL05vA"], by_id["EMOL05vB"], by_id["EMOL05vC"]
    wh = va["top_warhead_classes"]
    axes[0].barh(list(wh.keys())[::-1], list(wh.values())[::-1], color="#1f77b4")
    axes[0].set_title("A. Covalent Warhead Classes (ChEMBL v35)")
    axes[0].set_xlabel("Bioassay Count (n=736 warhead-bearing)")

    axes[1].bar(["Liganded Cys\n(n=5)", "Background Cys\n(n=68)"],
                [vb["median_min_basic_dist_liganded_A"], vb["median_min_basic_dist_background_A"]],
                color=["#d62728", "#7f7f7f"], width=0.55)
    axes[1].set_ylabel("Median Distance to Basic Residue (Å)")
    axes[1].set_title(f"B. Cys 3D Microenvironment (p={vb['mannwhitney_p_basic_proximity']:.4f})")

    x = np.arange(2)
    w = 0.35
    axes[2].bar(x - w/2, [100*vc["reversible_brenk_flag_rate"], 100*vc["irreversible_brenk_flag_rate"]],
                w, label="Brenk Alert %", color="#ff7f0e")
    axes[2].bar(x + w/2, [100*vc["reversible_pains_flag_rate"], 100*vc["irreversible_pains_flag_rate"]],
                w, label="PAINS Alert %", color="#2ca02c")
    axes[2].set_xticks(x)
    axes[2].set_xticklabels(["Reversible\nCovalent", "Irreversible\nCovalent"])
    axes[2].set_ylabel("Structural Alert Flag Rate (%)")
    axes[2].set_title("C. Brenk vs. PAINS Overflagging (SEP-038)")
    axes[2].legend(frameon=False)
    save_fig(fig, "fig_EMOL05_1")

    # --- FIG 2: Track B — Membrane Proteins, GPCR States & Efflux (SEP-039) ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    ve, vf, vg, vh = by_id["EMOL05vE"], by_id["EMOL05vF"], by_id["EMOL05vG"], by_id["EMOL05vH"]
    st = ve["gpcrdb_state_counts"]
    axes[0].bar(list(st.keys()), list(st.values()), color=["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd"][:len(st)])
    axes[0].set_title(f"A. GPCRdb Conformational States (n={ve['n_gpcrdb_structures']})")
    axes[0].set_ylabel("Experimental Structures")

    axes[1].bar(["hERG\n(n=300)", "Nav1.5\n(n=250)"],
                [100*vg["herg_frac_basic_amine"], 100*vg["nav15_frac_basic_amine"]],
                color=["#d62728", "#1f77b4"], width=0.5)
    axes[1].set_ylabel("Basic Amine Enrichment (%)")
    axes[1].set_title(f"B. Ion-Channel Liability (cLogP p={vg['mannwhitney_p_clogp_herg_vs_nav15']:.4f})")

    axes[2].bar(["Murcko-CV\nAUROC", "Conformal\nCoverage"],
                [vh["murcko_cv_auroc"], vh["conformal_empirical_coverage"]],
                color=["#2ca02c", "#17becf"], width=0.5)
    axes[2].set_ylim(0, 1.05)
    axes[2].axhline(0.90, ls="--", color="gray", lw=1)
    axes[2].set_title(f"C. ABCB1/ABCG2 Efflux Conformal (n={vh['n_abcb1_abcg2_unique_records']})")
    save_fig(fig, "fig_EMOL05_2")

    # --- FIG 3: Track C — IDPs, LLPS Condensates & Amyloid Physics (SEP-040) ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    vi, vj, vk = by_id["EMOL05vI"], by_id["EMOL05vJ"], by_id["EMOL05vK"]
    pcal = vi["per_protein_calibration"]
    accs = [p["uniprot"] for p in pcal]
    x = np.arange(len(accs))
    axes[0].bar(x - 0.18, [100*p["af_frac_plddt_lt50"] for p in pcal], 0.36, label="AF4 pLDDT<50 (%)", color="#1f77b4")
    axes[0].bar(x + 0.18, [100*(p["mobidb_lip_frac"] if p["mobidb_lip_frac"] is not None else 0.0) for p in pcal], 0.36, label="MobiDB LIP (%)", color="#ff7f0e")
    axes[0].set_xticks(x); axes[0].set_xticklabels(accs, rotation=30, ha="right", fontsize=8.5)
    axes[0].set_ylabel("Residue Fraction (%)")
    axes[0].set_title("A. AF4 Low-pLDDT vs. Functional LIPs (SEP-040)")
    axes[0].legend(frameon=False, fontsize=8.5)

    axes[1].bar(["PhaSePro LLPS\n(n=121)", "DisProt non-LLPS\n(n=237)"],
                [100*vj["median_sticker_frac_llps"], 100*vj["median_sticker_frac_non_llps"]],
                color=["#9467bd", "#7f7f7f"], width=0.5)
    axes[1].set_ylabel("Median Sticker-Spacer Fraction (%)")
    axes[1].set_title("B. LLPS Sequence Grammar Enrichment (p<1e-6)")

    axes[2].bar(["PhaSePro LLPS\n(91.7% > 0)", "DisProt non-LLPS"],
                [vk["median_amyloid_hotspots_per_100win_llps"], vk["median_amyloid_hotspots_per_100win_non_llps"]],
                color=["#d62728", "#1f77b4"], width=0.5)
    axes[2].set_ylabel("Amyloidogenic Hotspots / 100 Windows")
    axes[2].set_title(f"C. Steric-Zipper Scan (p={vk['mannwhitney_p_amyloid_density']:.3f})")
    save_fig(fig, "fig_EMOL05_3")

    # --- FIG 4: Track D — Macrocycles, CycPeptMPDB & bRo5 (SEP-041) ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    vm, vn, vo, vp = by_id["EMOL05vM"], by_id["EMOL05vN"], by_id["EMOL05vO"], by_id["EMOL05vP"]
    axes[0].bar(["Permeable\n(logPapp >= -6)", "Ro5 Fail >=2\namong Permeable"],
                [100*vm["n_permeable_logPapp_ge_neg6"]/vm["n_cycpeptmpdb_peptides"],
                 100*vm["ro5_fail_ge2_rate_among_permeable"]],
                color=["#2ca02c", "#d62728"], width=0.5)
    axes[0].set_ylabel("Percentage of Cyclic Peptides (%)")
    axes[0].set_title(f"A. CycPeptMPDB bRo5 Decoupling (n={vm['n_cycpeptmpdb_peptides']})")

    axes[1].bar(["Macrocyclic PPI\n(ring >= 12)", "Acyclic PPI\nAnalogs"],
                [vo["median_pchembl_macrocycle"], vo["median_pchembl_acyclic"]],
                color=["#9467bd", "#7f7f7f"], width=0.5)
    axes[1].set_ylabel("Median pChEMBL Potency")
    axes[1].set_title(f"B. PPI Potency Gain (p={vo['mannwhitney_p_pchembl']:.4f})")

    axes[2].bar(["Oral\nMacrocycles", "Parenteral\nMacrocycles"],
                [vp["n_oral_clinical_macrocycles"], vp["n_parenteral_clinical_macrocycles"]],
                color=["#1f77b4", "#ff7f0e"], width=0.5)
    axes[2].set_ylabel("Clinical-Stage bRo5 Drugs (ChEMBL)")
    axes[2].set_title(f"C. Clinical Macrocycle Route Split (n={vp['n_clinical_macrocycles_ring_ge12']})")
    save_fig(fig, "fig_EMOL05_4")

    # --- FIG 5: Tracks E & F — HAGR Longevity, CPIC PGx & DILIrank 2.0 (SEP-042..044) ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    vs, vt, vu, vw, vx = by_id["EMOL05vS"], by_id["EMOL05vT"], by_id["EMOL05vU"], by_id["EMOL05vW"], by_id["EMOL05vX"]
    axes[0].bar(["Invertebrates\n(n=2,646)", "Mammals\n(n=437)"],
                [vs["median_lifespan_change_invertebrate_pct"], vs["median_lifespan_change_mammalian_pct"]],
                color=["#2ca02c", "#ff7f0e"], width=0.5)
    axes[0].set_ylabel("Median Lifespan Change (%)")
    axes[0].set_title("A. HAGR DrugAge Translation Attenuation (p<1e-16)")

    axes[1].bar(["CPIC Level A\nSentinel Drugs", "Non-PGx\nControls"],
                [vu["median_faers_severe_adr_pct_cpic_drugs"], vu["median_faers_severe_adr_pct_control_drugs"]],
                color=["#d62728", "#7f7f7f"], width=0.5)
    axes[1].set_ylabel("OpenFDA FAERS Severe ADR Share (%)")
    axes[1].set_title(f"B. CPIC PGx ADR Enrichment (p={vu['mannwhitney_p_cpic_gt_control_severe_adr']:.4f})")

    axes[2].bar(["vMost-DILI\n(DILIrank 2.0)", "Non-vMost-DILI\nControls"],
                [vx["median_faers_hepatotox_pct_vMost_DILI"], vx["median_faers_hepatotox_pct_non_vMost_DILI"]],
                color=["#8c564b", "#17becf"], width=0.5)
    axes[2].set_ylabel("OpenFDA FAERS Hepatotoxicity Share (%)")
    axes[2].set_title(f"C. DILIrank 2.0 × FAERS (p={vx['mannwhitney_p_most_gt_no_faers_hep']:.4f})")
    save_fig(fig, "fig_EMOL05_5")

    # --- FIG 6: Track G — 133-Study Cross-Series Unification & ENTER-KIS 5.0 ---
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.4))
    vy, vz = by_id["EMOL05vY"], by_id["EMOL05vZ"]
    sc = vy["series_study_counts"]
    cum = np.cumsum(list(sc.values()))
    axes[0].bar(list(sc.keys()), list(sc.values()), color="#1f77b4", alpha=0.85, label="Studies per Series")
    ax2 = axes[0].twinx()
    ax2.plot(list(sc.keys()), cum, color="#d62728", marker="o", lw=2.2, label="Cumulative (133)")
    ax2.set_ylabel("Cumulative EMOL Studies", color="#d62728")
    axes[0].set_ylabel("Studies in Series")
    axes[0].set_title("A. EMOL01–EMOL05 Growth (133 Studies -> v124.0.0)")

    metrics_g = ["5-Series\nLOSO AUROC", "7-Track\nLOWO AUROC", "1 - LOSO\nBrier", "1 - LOWO\nBrier"]
    vals_g = [vz["loso_cv_5_series_auroc"], vz["lowo_cv_7_track_auroc"],
              1.0 - vz["loso_cv_5_series_brier"], 1.0 - vz["lowo_cv_7_track_brier"]]
    axes[1].bar(metrics_g, vals_g, color=["#2ca02c", "#17becf", "#9467bd", "#ff7f0e"], width=0.55)
    axes[1].set_ylim(0.8, 1.02)
    axes[1].set_title("B. ENTER-KIS 5.0 Cross-Series Calibration (44 SEP Rules)")
    save_fig(fig, "fig_EMOL05_6")

    print("Generated 6 publication figures (PNG + SVG) in", FIG_DIR)


if __name__ == "__main__":
    main()
