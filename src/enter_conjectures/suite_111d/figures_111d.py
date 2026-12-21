#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 111D: 48 Publication-Grade 300-DPI Figures (fig01-fig48)
111D-AUDIT-04 Compliant: Masked missingness (np.ma.masked_invalid + grey 'NA' cells; NEVER val or 0.0).
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import core_111d as C

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

PALETTE = ["#1f4e79", "#c0392b", "#2e7d32", "#d97706", "#6a1b9a", "#00838f", "#546e7a", "#ad1457"]


def _save(fig: plt.Figure, fname: str) -> str:
    out = C.FIGURES_DIR / fname
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return str(out)


def _masked_heatmap(
    mat: np.ndarray,
    row_labels: Sequence[str],
    col_labels: Sequence[str],
    title: str,
    cbar_label: str,
    fname: str,
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
    cmap_name: str = "RdBu_r",
    figsize=(8, 5),
    annotate: bool = True,
) -> str:
    """111D-AUDIT-04: Masked heatmap preserving NaN/None as light-grey 'NA' cells."""
    arr = np.array([[np.nan if (v is None or (isinstance(v, float) and not np.isfinite(v))) else float(v) for v in row] for row in mat], dtype=float)
    masked = np.ma.masked_invalid(arr)
    cmap = matplotlib.colormaps.get_cmap(cmap_name).copy()
    cmap.set_bad(color="#e5e7eb")
    if vmin is None or vmax is None:
        fin = arr[np.isfinite(arr)]
        lim = float(np.nanmax(np.abs(fin))) if len(fin) else 1.0
        lim = max(lim, 0.1)
        vmin = -lim if vmin is None else vmin
        vmax = lim if vmax is None else vmax
    fig, ax = plt.subplots(figsize=figsize)
    im = ax.imshow(masked, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(col_labels)))
    ax.set_xticklabels(col_labels, rotation=35, ha="right", fontsize=8)
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=8)
    if annotate and len(row_labels) * len(col_labels) <= 180:
        for i in range(arr.shape[0]):
            for j in range(arr.shape[1]):
                val = arr[i, j]
                txt = "NA" if not np.isfinite(val) else f"{val:.2f}"
                col = "#555555" if not np.isfinite(val) else ("white" if abs(val) > 0.65 * max(abs(vmin), abs(vmax)) else "black")
                ax.text(j, i, txt, ha="center", va="center", fontsize=7, color=col)
    cbar = fig.colorbar(im, ax=ax, shrink=0.85)
    cbar.set_label(cbar_label, fontsize=8)
    ax.set_title(title)
    return _save(fig, fname)


def _bar_chart(
    labels: Sequence[str],
    values: Sequence[Optional[float]],
    title: str,
    ylabel: str,
    fname: str,
    hline: Optional[float] = 0.0,
    horizontal: bool = False,
    figsize=(7.2, 4.2),
    colors: Optional[Sequence[str]] = None,
) -> str:
    fig, ax = plt.subplots(figsize=figsize)
    clean_v = [np.nan if v is None else float(v) for v in values]
    x = np.arange(len(labels))
    bar_cols = colors if colors is not None else [("#c0392b" if (np.isfinite(v) and v < 0) else "#1f4e79") for v in clean_v]
    plot_v = [0.0 if not np.isfinite(v) else v for v in clean_v]
    if horizontal:
        ax.barh(x, plot_v, color=bar_cols, edgecolor="none", height=0.65)
        ax.set_yticks(x)
        ax.set_yticklabels(labels, fontsize=8)
        ax.set_xlabel(ylabel)
        if hline is not None:
            ax.axvline(hline, color="#333333", lw=0.8, ls="--")
        for i, v in enumerate(clean_v):
            if not np.isfinite(v):
                ax.text(0.02, i, "NA", va="center", fontsize=7.5, color="#666666")
    else:
        ax.bar(x, plot_v, color=bar_cols, edgecolor="none", width=0.62)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
        ax.set_ylabel(ylabel)
        if hline is not None:
            ax.axhline(hline, color="#333333", lw=0.8, ls="--")
        for i, v in enumerate(clean_v):
            if not np.isfinite(v):
                ax.text(i, 0.02, "NA", ha="center", fontsize=7.5, color="#666666")
    ax.set_title(title)
    return _save(fig, fname)


def _grouped_bar(
    labels: Sequence[str],
    series_dict: Dict[str, Sequence[Optional[float]]],
    title: str,
    ylabel: str,
    fname: str,
    hline: Optional[float] = 0.0,
    figsize=(8.0, 4.4),
) -> str:
    fig, ax = plt.subplots(figsize=figsize)
    x = np.arange(len(labels))
    n_s = len(series_dict)
    w = 0.78 / max(n_s, 1)
    for idx, (sname, vals) in enumerate(series_dict.items()):
        offs = (idx - (n_s - 1) / 2.0) * w
        pv = [0.0 if (v is None or not np.isfinite(v)) else float(v) for v in vals]
        ax.bar(x + offs, pv, width=w * 0.92, label=sname, color=PALETTE[idx % len(PALETTE)])
        for j, v in enumerate(vals):
            if v is None or not np.isfinite(v):
                ax.text(x[j] + offs, 0.01, "NA", ha="center", fontsize=6.5, color="#666666")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel(ylabel)
    if hline is not None:
        ax.axhline(hline, color="#333333", lw=0.8, ls="--")
    ax.legend(frameon=False, fontsize=8)
    ax.set_title(title)
    return _save(fig, fname)


def generate_all_48_figures(all_results: Dict[str, Dict[str, Any]]) -> List[str]:
    files: List[str] = []

    # --- 111DvA (fig01, fig02) ---
    A = all_results["111DvA"]
    c_names = list(A["bulk_cohorts"].keys())
    files.append(_grouped_bar(
        c_names,
        {
            "Unadjusted Module rho": [A["bulk_cohorts"][c]["mod_age_rho_unadj"] for c in c_names],
            "Composition-Adjusted rho": [A["bulk_cohorts"][c]["mod_age_rho_comp_adj"] for c in c_names],
        },
        "111DvA (Fig 01): Bulk SCZ-Ageing Convergence (Unadjusted vs Composition-Adjusted)",
        "Spearman rho (SCZ t vs Ageing r)",
        "fig01_111DvA_bulk_ageing_composition.png",
    ))
    ct = A["cell_type_lcm_cohorts"]
    files.append(_bar_chart(
        list(ct.keys()) + c_names,
        [ct[k]["gene_age_rho"] for k in ct] + [A["bulk_cohorts"][c]["gene_age_rho_full"] for c in c_names],
        "111DvA (Fig 02): Cell-Type LCM (PV & Pyramidal) vs Bulk Gene-Level Ageing Convergence",
        "Gene-level Spearman rho",
        "fig02_111DvA_celltype_vs_bulk_ageing.png",
    ))

    # --- 111DvB (fig03, fig04) ---
    B = all_results["111DvB"]
    dB = B["cohort_diagnostics"]
    files.append(_grouped_bar(
        c_names,
        {
            "Full Gene Universe": [dB[c]["gene_age_rho_full"] for c in c_names],
            "Common Gene Universe": [dB[c]["gene_age_rho_common"] for c in c_names],
            "Male-Only Common": [dB[c]["gene_age_rho_male_only"] for c in c_names],
        },
        "111DvB (Fig 03): Platform, Universe & Sex Sensitivity of Inverted Ageing Signature",
        "Spearman rho",
        "fig03_111DvB_platform_universe_sex.png",
    ))
    files.append(_grouped_bar(
        c_names,
        {
            "Module z-score rho": [dB[c]["mod_age_rho_unadj"] for c in c_names],
            "Module rank rho": [dB[c]["mod_age_rho_rank"] for c in c_names],
        },
        "111DvB (Fig 04): Z-Score vs Within-Sample Rank Module Ageing Convergence",
        "Spearman rho",
        "fig04_111DvB_rank_vs_zscore.png",
    ))

    # --- 111DvC (fig05, fig06) ---
    Cv = all_results["111DvC"]
    m_int = Cv["module_interactions"]
    mids_c = list(m_int.keys())
    files.append(_grouped_bar(
        mids_c,
        {
            "PV Interneuron (GSE93577)": [m_int[m]["pv_beta"] for m in mids_c],
            "Pyramidal (GSE93987)": [m_int[m]["pyr_beta"] for m in mids_c],
        },
        "111DvC (Fig 05): Selective PV Interneuron vs Pyramidal Bioenergetic Effects",
        "Standardized SCZ vs CON beta",
        "fig05_111DvC_pv_vs_pyr_modules.png",
    ))
    cx = Cv["oxphos_complex_heterogeneity"]
    cx_k = list(cx.keys())
    files.append(_grouped_bar(
        cx_k,
        {
            "PV (GSE93577)": [cx[k]["pv_beta"] for k in cx_k],
            "Pyramidal (GSE93987)": [cx[k]["pyr_beta"] for k in cx_k],
        },
        "111DvC (Fig 06): OXPHOS Complex I-V Subunit Heterogeneity in PV vs Pyramidal Neurons",
        "Standardized SCZ vs CON beta",
        "fig06_111DvC_oxphos_complexes.png",
    ))

    # --- 111DvD (fig07, fig08) ---
    D = all_results["111DvD"]
    mids_d = list(D["within_twin_affected_vs_unaffected"].keys())
    files.append(_grouped_bar(
        mids_d,
        {
            "Paired Aff - Unaff Diff": [D["within_twin_affected_vs_unaffected"][m]["paired_mean_diff_aff_minus_unaff"] for m in mids_d],
            "Sample OLS Aff vs Unaff": [D["within_twin_affected_vs_unaffected"][m]["sample_ols_beta"] for m in mids_d],
        },
        "111DvD (Fig 07): Discordant MZ Twin Astrocytes (GSE191248) — Within-Pair Contrasts",
        "Effect size (z-score units)",
        "fig07_111DvD_within_twin_astrocytes.png",
    ))
    files.append(_bar_chart(
        mids_d,
        [D["familial_risk_unaffected_vs_control"][m]["beta_unaff_vs_ctrl"] for m in mids_d],
        "111DvD (Fig 08): Unaffected Co-Twin vs Unrelated Control Familial-Risk Astrocyte Profile",
        "OLS beta (Unaffected Co-Twin vs Control)",
        "fig08_111DvD_familial_risk_cotwin.png",
    ))

    # --- 111DvE (fig09, fig10) ---
    E = all_results["111DvE"]["cohort_balances"]
    e_coh = list(E.keys())
    files.append(_grouped_bar(
        e_coh,
        {
            "B_clearance (M49-M27)": [E[c]["B_clearance_unadj"]["beta"] for c in e_coh],
            "B_transport (M50-M51)": [E[c]["B_transport_unadj"]["beta"] for c in e_coh],
            "B_vesicle (M52-M49)": [E[c]["B_vesicle_unadj"]["beta"] for c in e_coh],
        },
        "111DvE (Fig 09): Glutamate/Glutamine Homeostatic Balances Across Cohorts",
        "SCZ vs CON Balance beta",
        "fig09_111DvE_glutamate_balances.png",
    ))
    files.append(_grouped_bar(
        e_coh,
        {
            "B_transport Unadjusted": [E[c]["B_transport_unadj"]["beta"] for c in e_coh],
            "B_transport OXPHOS-Adj": [E[c]["B_transport_oxphos_adj"]["beta"] for c in e_coh],
        },
        "111DvE (Fig 10): Glutamine Transport Balance Before vs After OXPHOS Adjustment",
        "SCZ vs CON beta",
        "fig10_111DvE_transport_oxphos_adj.png",
    ))

    # --- 111DvF (fig11, fig12) ---
    F = all_results["111DvF"]
    fb = F["bulk_neuron_glia_coupling_baselines"]
    f_coh = list(fb.keys())
    files.append(_grouped_bar(
        f_coh,
        {
            "Control r(M17, M49)": [fb[c]["M17_synaptic_vs_M49_astro_CON"]["r"] for c in f_coh],
            "SCZ r(M17, M49)": [fb[c]["M17_synaptic_vs_M49_astro_SCZ"]["r"] for c in f_coh],
        },
        "111DvF (Fig 11): Bulk Neuron-Astrocyte Coupling Baseline (M17 vs M49)",
        "Spearman r",
        "fig11_111DvF_neuron_glia_baseline.png",
    ))
    files.append(_masked_heatmap(
        [[fb[c]["M17_synaptic_vs_M49_astro_CON"]["r"], fb[c]["M17_synaptic_vs_M49_astro_SCZ"]["r"], np.nan] for c in f_coh],
        f_coh,
        ["Bulk_CON", "Bulk_SCZ", "Visium_Spot_Profile3"],
        "111DvF (Fig 12): Spatial Observability Matrix (Profile-3 Visium Explicitly Masked NA)",
        "Coupling r",
        "fig12_111DvF_spatial_observability_na.png",
        vmin=-1, vmax=1,
    ))

    # --- 111DvG (fig13, fig14) ---
    G = all_results["111DvG"]
    recs = ["GPER1", "ESR1", "ESR2", "PVALB", "SLC12A5", "SLC12A2"]
    files.append(_grouped_bar(
        recs,
        {
            "Naive Sample (n=524)": [G["brainspan_receptors"][r].get("naive_sample_beta_postnatal") for r in recs],
            "Donor-Aggregated (n=42)": [G["brainspan_receptors"][r].get("donor_beta_postnatal") for r in recs],
        },
        "111DvG (Fig 13): BrainSpan Postnatal Switching (111D-AUDIT-02 Naive vs Donor-Level)",
        "Postnatal vs Prenatal log2(RPKM+1) beta",
        "fig13_111DvG_brainspan_donor_switching.png",
    ))
    g182 = G["gse182875_receptors"]
    lins = sorted({l for v in g182.values() for l in v["means_by_lineage"]})
    files.append(_masked_heatmap(
        [[g182[r]["means_by_lineage"].get(l, np.nan) for l in lins] for r in g182],
        list(g182.keys()),
        lins,
        "111DvG (Fig 14): Estrogen Receptor Expression Across GSE182875 Neural Lineages",
        "Mean log2(CPM+1)",
        "fig14_111DvG_gse182875_lineages.png",
        vmin=0, vmax=6, cmap_name="YlGnBu",
    ))

    # --- 111DvH (fig15, fig16) ---
    H = all_results["111DvH"]
    t24 = H.get("by_timepoint_tost_mde", {}).get("24h", {})
    t7d = H.get("by_timepoint_tost_mde", {}).get("7d", {})
    mids_h = list(t24.keys()) if t24 else list(t7d.keys())
    files.append(_grouped_bar(
        mids_h,
        {
            "24h E2 vs Veh": [t24.get(m, {}).get("beta_e2_vs_veh") for m in mids_h],
            "7d E2 vs Veh": [t7d.get(m, {}).get("beta_e2_vs_veh") for m in mids_h],
        },
        "111DvH (Fig 15): Paired Estradiol (E2) Transcriptional Dynamics at 24h vs 7d (GSE355836)",
        "E2 vs Vehicle beta",
        "fig15_111DvH_e2_24h_vs_7d.png",
    ))
    files.append(_grouped_bar(
        mids_h,
        {
            "24h MDE (80% power)": [t24.get(m, {}).get("mde_80") for m in mids_h],
            "7d MDE (80% power)": [t7d.get(m, {}).get("mde_80") for m in mids_h],
        },
        "111DvH (Fig 16): Minimum Detectable Effect (80% Power) Across Estradiol Modules",
        "MDE (z-score units)",
        "fig16_111DvH_e2_mde_power.png",
        hline=0.5,
    ))

    # --- 111DvI (fig17, fig18) ---
    I = all_results["111DvI"]["cohort_subsystems"]
    i_coh = list(I.keys())
    sub_m = ["M11", "M12", "M13", "M14", "M15", "M16", "M10", "M57", "M58", "M59", "M67"]
    files.append(_masked_heatmap(
        [[I[c][m]["unadj_beta"] for c in i_coh] for m in sub_m],
        sub_m, i_coh,
        "111DvI (Fig 17): ER-Mito Contact & Mito-RNA Subsystems (Unadjusted SCZ beta)",
        "SCZ vs CON beta",
        "fig17_111DvI_mito_subsystems_unadj.png",
    ))
    files.append(_masked_heatmap(
        [[I[c][m]["oxphos_adj_beta"] for c in i_coh] for m in sub_m],
        sub_m, i_coh,
        "111DvI (Fig 18): ER-Mito Contact & Mito-RNA Subsystems After OXPHOS (M07) Adjustment",
        "OXPHOS-adjusted beta",
        "fig18_111DvI_mito_subsystems_oxphos_adj.png",
    ))

    # --- 111DvJ (fig19, fig20) ---
    J = all_results["111DvJ"]
    j_coh = list(J["cohorts"].keys())
    j_pairs = ["M09_vs_M40", "M60_vs_M61", "M60_vs_M63", "M61_vs_M62"]
    files.append(_masked_heatmap(
        [[J["cohorts"][c]["pairs"][p]["r_unadj"] for p in j_pairs] for c in j_coh],
        j_coh, j_pairs,
        "111DvJ (Fig 19): Brain vs Blood NAD-Redox Coupling Matrix (Unadjusted)",
        "Spearman r",
        "fig19_111DvJ_nad_redox_brain_vs_blood.png",
        vmin=-1, vmax=1,
    ))
    dt = J["delta_r_tissue_summary"]
    files.append(_grouped_bar(
        j_pairs,
        {
            "Delta r (Unadjusted)": [dt[p]["delta_r_unadj"] for p in j_pairs],
            "Delta r (Composition-Adj)": [dt[p]["delta_r_comp_adj"] for p in j_pairs],
        },
        "111DvJ (Fig 20): Tissue Polarity Reversal (Brain minus Blood) Before & After Composition Adjustment",
        "Delta r (Brain - Blood)",
        "fig20_111DvJ_delta_r_tissue.png",
    ))

    # --- 111DvK (fig21, fig22) ---
    K = all_results["111DvK"]["cohort_results"]
    k_coh = list(K.keys())
    files.append(_grouped_bar(
        k_coh,
        {
            "Raw r(M65, M56)": [K[c]["M65_vs_M56_raw"]["r"] for c in k_coh],
            "Partial r | General Translation": [K[c]["M65_vs_M56_ctrl_general_translation"]["r"] for c in k_coh],
        },
        "111DvK (Fig 21): Hypusination (M65) - Synaptic Local Translation (M56) Specificity",
        "Correlation r",
        "fig21_111DvK_hypusination_translation.png",
    ))
    files.append(_bar_chart(
        k_coh,
        [K[c]["scz_interaction_M65xSCZ_on_M56"]["beta"] for c in k_coh],
        "111DvK (Fig 22): Disease Modification (M65 x SCZ Interaction on M56 Synaptic Translation)",
        "Interaction beta",
        "fig22_111DvK_scz_interaction.png",
    ))

    # --- 111DvL (fig23, fig24) ---
    L = all_results["111DvL"]["cohort_proteostasis"]
    l_coh = list(L.keys())
    l_mods = ["M21", "M43", "M44", "M45", "M59", "M66", "M67", "M23"]
    files.append(_masked_heatmap(
        [[L[c][m]["mean_beta"] for c in l_coh] for m in l_mods],
        l_mods, l_coh,
        "111DvL (Fig 23): Eight-System Proteostasis Mean Shifts Across Brain Cohorts",
        "SCZ vs CON beta",
        "fig23_111DvL_proteostasis_means.png",
    ))
    files.append(_masked_heatmap(
        [[L[c][m]["lw_delta_scz_minus_con"] for c in l_coh] for m in l_mods],
        l_mods, l_coh,
        "111DvL (Fig 24): Eight-System Proteostasis Ledoit-Wolf Coordination Shifts (SCZ - CON)",
        "Delta LW Coordination",
        "fig24_111DvL_proteostasis_lw_coord.png",
        vmin=-0.3, vmax=0.3,
    ))

    # --- 111DvM (fig25, fig26) ---
    M = all_results["111DvM"]["cohorts"]
    m_coh = list(M.keys())
    files.append(_grouped_bar(
        m_coh,
        {
            "ABCA8 Unadjusted": [M[c]["ABCA8_unadj"]["beta"] for c in m_coh],
            "ABCA8 Myelin-Adjusted": [M[c]["ABCA8_myelin_adj"]["beta"] for c in m_coh],
        },
        "111DvM (Fig 25): ABCA8 Disease Association Before & After Mature Myelin (M38) Adjustment",
        "SCZ vs CON beta",
        "fig25_111DvM_abca8_myelin_adj.png",
    ))
    files.append(_grouped_bar(
        m_coh,
        {
            "M68 Cholesterol | M38": [M[c]["M68_chol_myelin_adj"]["beta"] for c in m_coh],
            "M69 Lipid (Leave-ABCA8-Out) | M38": [M[c]["M69_leave_ABCA8_out_myelin_adj"]["beta"] for c in m_coh],
        },
        "111DvM (Fig 26): Lipid Maintenance Separability from Mature Myelin (Leave-ABCA8-Out)",
        "Myelin-adjusted beta",
        "fig26_111DvM_lipid_separability.png",
    ))

    # --- 111DvN (fig27, fig28) ---
    N = all_results["111DvN"]["cohorts"]
    n_coh = list(N.keys())
    files.append(_masked_heatmap(
        [[N[c][f"{m}_unadj"]["beta"] for m in ["M46", "M47", "M70", "M71"]] for c in n_coh],
        n_coh, ["M46_Comp", "M47_NVU", "M70_Pericyte", "M71_CD40"],
        "111DvN (Fig 27): CD40, Complement & Neurovascular Modules (Unadjusted)",
        "SCZ vs CON beta",
        "fig27_111DvN_cd40_nvu_unadj.png",
    ))
    files.append(_masked_heatmap(
        [[N[c][f"{m}_comp_adj"]["beta"] for m in ["M46", "M47", "M70", "M71"]] for c in n_coh],
        n_coh, ["M46_Comp", "M47_NVU", "M70_Pericyte", "M71_CD40"],
        "111DvN (Fig 28): CD40, Complement & Neurovascular Modules (Composition-Adjusted)",
        "Composition-adjusted beta",
        "fig28_111DvN_cd40_nvu_comp_adj.png",
    ))

    # --- 111DvO (fig29, fig30) ---
    O = all_results["111DvO"]
    bf = O["audit08_empirical_null_brown_forsythe"]
    files.append(_bar_chart(
        ["Expected (5%)", "Perm Null Mean", "Perm Null P95", "Observed GSE61380"],
        [bf.get("expected_nominal_by_chance"), bf.get("null_nominal_mean"), bf.get("null_nominal_p95"), bf.get("obs_nominal_p05")],
        f"111DvO (Fig 29): 111D-AUDIT-08 Empirical Permutation Null for DNAm Variability (emp p={bf.get('empirical_p_nominal'):.3f})",
        "Nominal Brown-Forsythe CpG Count (p < 0.05)",
        "fig29_111DvO_empirical_null_dnam.png",
        hline=None,
        colors=["#546e7a", "#2e7d32", "#d97706", "#c0392b"],
    ))
    files.append(_bar_chart(
        ["Mean DNAm Nominal", "Mean DNAm FDR<0.05", "Var BF Nominal", "Var BF FDR<0.05"],
        [O["mean_dnam_summary"]["n_nominal_p05"], O["mean_dnam_summary"]["n_fdr_q05"], bf.get("obs_nominal_p05"), bf.get("obs_fdr_q05")],
        "111DvO (Fig 30): GSE61380 PFC 450K Mean vs Variability CpG Hit Counts",
        "Number of CpGs",
        "fig30_111DvO_mean_vs_var_counts.png",
        hline=None,
    ))

    # --- 111DvP (fig31, fig32) ---
    P = all_results["111DvP"]["cohorts"]
    p_coh = list(P.keys())
    wins = ["W1_0_2Mb", "W2_2_5Mb", "W3_5_10Mb", "W4_10_20Mb", "W5_gt20Mb"]
    files.append(_masked_heatmap(
        [[P[c]["windows"][w]["mean_t"] for w in wins] for c in p_coh],
        p_coh, wins,
        "111DvP (Fig 31): Chromosome-Arm-Aware Subtelomeric Mean SCZ t-Statistic (W1-W5)",
        "Mean gene t-statistic",
        "fig31_111DvP_subtelomeric_windows.png",
        vmin=-0.4, vmax=0.4,
    ))
    files.append(_bar_chart(
        p_coh,
        [P[c]["subtel_5mb_minus_gt20mb_t"] for c in p_coh],
        "111DvP (Fig 32): Subtelomeric (<=5 Mb) minus Interior (>20 Mb) Mean t-Statistic",
        "Delta mean t (Subtelomeric - Interior)",
        "fig32_111DvP_subtel_vs_interior.png",
    ))

    # --- 111DvQ (fig33, fig34) ---
    Q = all_results["111DvQ"]["module_genetic_hits"]
    top_q = sorted(Q.items(), key=lambda kv: (kv[1]["n_ot_scz_hits"], kv[1]["mean_ot_score"]), reverse=True)[:15]
    files.append(_bar_chart(
        [k for k, _ in top_q],
        [v["n_ot_scz_hits"] for _, v in top_q],
        "111DvQ (Fig 33): Top 15 Resilience Modules by Open Targets SCZ Genetic Hits",
        "Number of Open Targets SCZ-Associated Genes",
        "fig33_111DvQ_opentargets_module_hits.png",
        hline=None,
    ))
    files.append(_bar_chart(
        [k for k, _ in top_q],
        [v["mean_ot_score"] for _, v in top_q],
        "111DvQ (Fig 34): Mean Open Targets SCZ Genetic Score in Top 15 Modules",
        "Mean Open Targets Association Score",
        "fig34_111DvQ_opentargets_mean_score.png",
        hline=None,
    ))

    # --- 111DvR (fig35, fig36) ---
    R = all_results["111DvR"]
    cr = R["gse225814_cropseq"]
    files.append(_bar_chart(
        ["72-Mod Expressed", "72-Mod gRNA Perturbed", "OT SCZ in 72-Mod"],
        [cr["n_72mod_genes_expressed"], cr["n_72mod_genes_perturbed_by_grna"], R["regulatory_enrichment_fisher"]["table"][0][0]],
        "111DvR (Fig 35): GSE225814 CROP-seq & Functional Regulatory Overlap with 72 Modules",
        "Number of Unique Canonical Genes",
        "fig35_111DvR_cropseq_overlap.png",
        hline=None,
    ))
    files.append(_bar_chart(
        ["Odds Ratio (72-Mod vs Univ)", "-log10(Fisher p)"],
        [R["regulatory_enrichment_fisher"]["odds_ratio"], -np.log10(max(R["regulatory_enrichment_fisher"]["p"], 1e-300))],
        "111DvR (Fig 36): Functional SCZ Target Enrichment in the 72-Module Registry",
        "Enrichment Metric",
        "fig36_111DvR_enrichment_metrics.png",
        hline=1.0,
    ))

    # --- 111DvS (fig37, fig38) ---
    S = all_results["111DvS"]["genetic_vs_postmortem_concordance"]
    s_coh = list(S.keys())
    files.append(_grouped_bar(
        s_coh,
        {
            "Genetically Anchored |t|": [S[c]["mean_abs_t_ot"] for c in s_coh],
            "Background Genes |t|": [S[c]["mean_abs_t_bg"] for c in s_coh],
        },
        "111DvS (Fig 37): Genetically Anchored vs Background Postmortem |t| Concordance",
        "Mean |t-statistic|",
        "fig37_111DvS_genetic_postmortem_t.png",
        hline=None,
    ))
    files.append(_grouped_bar(
        s_coh,
        {
            "-log10(p) All Loci": [-np.log10(max(S[c]["p_mwu_all"] or 1.0, 1e-50)) for c in s_coh],
            "-log10(p) No-MHC/C4": [-np.log10(max(S[c]["p_mwu_no_mhc"] or 1.0, 1e-50)) for c in s_coh],
        },
        "111DvS (Fig 38): Dominant-Locus (MHC/C4) Sensitivity of Genetic-Transcriptomic Concordance",
        "-log10(Mann-Whitney p)",
        "fig38_111DvS_mhc_sensitivity.png",
        hline=-np.log10(0.05),
    ))

    # --- 111DvT (fig39, fig40) ---
    T = all_results["111DvT"]
    sh = T["shared_scz_bd_vs_con_pattern"]
    rep_t = T["audit05_same_module_scz_vs_bd_replication"]
    files.append(_bar_chart(
        ["Shared SCZ-BD (GSE53987)", "Shared SCZ-BD (GSE87610)", "SCZ-vs-BD Cross-Cohort"],
        [sh["GSE53987_rho"], sh["GSE87610_rho"], rep_t["cross_cohort_rho_scz_vs_bd"]],
        "111DvT (Fig 39): Shared SCZ/BD Pattern vs Same-Module SCZ-vs-BD Replication (111D-AUDIT-05)",
        "Spearman rho across 72 modules",
        "fig39_111DvT_cross_disorder_rho.png",
    ))
    top5_53 = T["scz_vs_bd_GSE53987_top5"]
    files.append(_bar_chart(
        [x["module"] for x in top5_53],
        [x["beta"] for x in top5_53],
        "111DvT (Fig 40): Top 5 Direct-Contrast SCZ vs BD Modules in GSE53987 PFC",
        "Direct SCZ vs BD beta",
        "fig40_111DvT_top5_scz_vs_bd.png",
    ))

    # --- 111DvU (fig41, fig42) ---
    U = all_results["111DvU"]["key_module_replication"]
    u_mods = list(U.keys())
    files.append(_grouped_bar(
        u_mods,
        {
            "GSE243841 Whole Blood": [U[m]["GSE243841_z_beta"] for m in u_mods],
            "GSE165604 Lymphocytes": [U[m]["GSE165604_z_beta"] for m in u_mods],
        },
        "111DvU (Fig 41): Independent Peripheral Replication (GSE243841 vs GSE165604)",
        "SCZ vs CON beta",
        "fig41_111DvU_blood_replication.png",
    ))
    m21 = U["M21"]
    files.append(_bar_chart(
        ["243841 Z", "243841 Leuk-Adj", "165604 Z", "165604 Rank", "165604 Train-Std", "165604 Leuk-Adj"],
        [m21["GSE243841_z_beta"], m21["GSE243841_leuk_adj_beta"], m21["GSE165604_z_beta"], m21["GSE165604_rank_beta"], m21["GSE165604_train_std_beta"], m21["GSE165604_leuk_adj_beta"]],
        "111DvU (Fig 42): Peripheral M21 Across Scoring Regimes & Leukocyte Deconfounding",
        "M21 SCZ vs CON beta",
        "fig42_111DvU_m21_scoring_regimes.png",
    ))

    # --- 111DvV (fig43, fig44) ---
    V = all_results["111DvV"]["human_drug_and_stress_audit"]
    d53 = V["GSE53987"]["drug_correlations"]
    d17 = V["GSE17612"]["drug_correlations"]
    dkeys = list(d53.keys())
    files.append(_grouped_bar(
        dkeys,
        {
            "GSE53987 PFC": [d53[k]["spearman_rho"] for k in dkeys],
            "GSE17612 BA10": [d17.get(k, {}).get("spearman_rho") for k in dkeys],
        },
        "111DvV (Fig 43): Mouse Antipsychotic Signatures (GSE6467/GSE6511) vs Human SCZ Cortex",
        "Ortholog Spearman rho",
        "fig43_111DvV_antipsychotic_vs_human.png",
    ))
    st53 = V["GSE53987"]["stress_adjusted_modules"]
    st_m = list(st53.keys())
    files.append(_grouped_bar(
        st_m,
        {
            "Unadjusted beta": [st53[m]["unadj_beta"] for m in st_m],
            "Stress-Adjusted beta": [st53[m]["stress_adj_beta"] for m in st_m],
        },
        "111DvV (Fig 44): Core Module Survival After Stress-Signature Adjustment (GSE53987)",
        "SCZ vs CON beta",
        "fig44_111DvV_stress_adjustment.png",
    ))

    # --- 111DvW (fig45, fig46) ---
    W = all_results["111DvW"]
    nw = W["nested_5x5_cv"]
    n_coh = list(nw.keys())
    files.append(_grouped_bar(
        n_coh,
        {
            "Covariates Only": [nw[c]["COV_only_auroc"] for c in n_coh],
            "MR18 Nested 5x5": [nw[c]["MR18_auroc"] for c in n_coh],
            "MR18 + COV": [nw[c]["MR18_plus_COV_auroc"] for c in n_coh],
            "Random Modules": [nw[c]["random_module_mean_auroc"] for c in n_coh],
        },
        "111DvW (Fig 45): Leakage-Free Nested 5x5 Donor-Grouped CV (111D-AUDIT-03)",
        "Out-of-Fold AUROC",
        "fig45_111DvW_nested_5x5_cv.png",
        hline=0.5,
    ))
    ew = W["locked_external_validation"]
    e_pairs = list(ew.keys())
    files.append(_grouped_bar(
        e_pairs,
        {
            "MR18 Rank": [ew[p]["MR18_rank_auroc"] for p in e_pairs],
            "MR18 Train-Z": [ew[p]["MR18_train_zscore_auroc"] for p in e_pairs],
            "Random Rank": [ew[p]["random_module_rank_mean_auroc"] for p in e_pairs],
        },
        "111DvW (Fig 46): Locked External Validation Across 4 Independent Cohort Pairs",
        "External Test AUROC",
        "fig46_111DvW_locked_external_auroc.png",
        hline=0.5,
    ))

    # --- 111DvX (fig47, fig48) ---
    X = all_results["111DvX"]
    ax_s = X["axes_mr18_summary"]
    ax_ids = list(ax_s.keys())
    ax_cols = list(next(iter(ax_s.values()))["cohort_mean_betas"].keys())
    files.append(_masked_heatmap(
        [[ax_s[a]["cohort_mean_betas"][c] for c in ax_cols] for a in ax_ids],
        ax_ids, ax_cols,
        "111DvX (Fig 47): Integrated 18-Axis (MR01-MR18) Cross-Cohort Resilience Atlas",
        "Mean Axis SCZ vs CON beta",
        "fig47_111DvX_mr18_atlas_heatmap.png",
        figsize=(8.5, 6.5),
    ))
    oc = X["outcome_counts"]
    oc_k = sorted(oc.keys(), key=lambda k: oc[k], reverse=True)
    files.append(_bar_chart(
        oc_k,
        [oc[k] for k in oc_k],
        "111DvX (Fig 48): Result-Dependent Adjudication of All 48 Prespecified Hypotheses (111D-H01 to H48)",
        "Number of Hypotheses",
        "fig48_111DvX_48claims_scorecard.png",
        hline=None,
        horizontal=True,
        figsize=(8.2, 4.8),
    ))

    return files
