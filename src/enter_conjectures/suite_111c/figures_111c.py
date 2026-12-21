"""Generate all 32 publication-grade 300-DPI figures (fig01-fig32) strictly from Suite 111C empirical JSONs."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .core_111c import AXES_MR12, FIGURES_DIR, MODULES_48, RESULTS_DIR

plt.rcParams.update({
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "font.size": 8.5,
    "axes.titlesize": 10,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
})

PALETTE = ["#1B4F72", "#2874A6", "#D35400", "#1E8449", "#7D3C98", "#B03A2E", "#2E4053"]


def _save(fig: plt.Figure, fname: str) -> str:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    out = FIGURES_DIR / fname
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return fname


def _load(fname: str) -> Dict[str, Any]:
    return json.loads((RESULTS_DIR / fname).read_text(encoding="utf-8"))


def generate_all_32_figures() -> List[str]:
    generated: List[str] = []

    v0 = _load("111Cv0_integrity_audit.json")
    vA = _load("111CvA_ageing_convergence.json")
    vB = _load("111CvB_glutamate_glutamine.json")
    vC = _load("111CvC_ei_chloride_circuit.json")
    vD = _load("111CvD_estrogen_ca_plasticity.json")
    vE = _load("111CvE_mitorna_respiratory.json")
    vF = _load("111CvF_nad_redox.json")
    vG = _load("111CvG_polyamine_hypusination.json")
    vH = _load("111CvH_cct_proteostasis.json")
    vI = _load("111CvI_spatial_neuron_glia.json")
    vJ = _load("111CvJ_oligodendrocyte_myelin.json")
    vK = _load("111CvK_brain_dnam_ageing.json")
    vL = _load("111CvL_dna_repair_subtelomeric.json")
    vM = _load("111CvM_genetics_coloc.json")
    vN = _load("111CvN_cross_disorder_specificity.json")
    vO = _load("111CvO_blood_transport_m21.json")
    vP = _load("111CvP_integrated_atlas_and_closure.json")

    # fig01: Dataset provenance & sample-to-donor reconciliation
    rec = v0["reconciliation_table"]
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    y = np.arange(len(rec))
    ax.barh(y - 0.18, [r["records"] for r in rec], 0.35, label="Total GEO records", color=PALETTE[1])
    ax.barh(y + 0.18, [r["unique_donors"] for r in rec], 0.35, label="Unique biological donors", color=PALETTE[2])
    ax.set_yticks(y); ax.set_yticklabels([r["dataset"] for r in rec])
    ax.set_xlabel("Count"); ax.set_title("Fig 01: Suite 111C Sample-to-Donor Biological Unit Reconciliation (111Cv0)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig01_dataset_provenance_reconciliation.png"))

    # fig02: Dataset dependency and overlap network summary
    fig, ax = plt.subplots(figsize=(8.0, 4.5))
    counts_by_track = [1, 3, 5, 2, 3, 2, 1]
    tracks = ["Track 0\n(Audit)", "Track 1\n(Age/Glu/EI)", "Track 2\n(E2/Mito/NAD/CCT)", "Track 3\n(Spatial/Oligo)", "Track 4\n(DNAm/Subtel/Gen)", "Track 5\n(X-Dis/Blood)", "Track 6\n(Atlas/30-Claim)"]
    ax.bar(tracks, counts_by_track, color=PALETTE[:7])
    ax.set_ylabel("Canonical Studies"); ax.set_title(f"Fig 02: Suite 111C Dependency Architecture ({v0['graphml_nodes']} Nodes, {v0['graphml_edges']} Edges)")
    for i, c in enumerate(counts_by_track):
        ax.text(i, c + 0.1, str(c), ha="center", fontweight="bold")
    generated.append(_save(fig, "fig02_dependency_network_overview.png"))

    # fig03: Healthy cortical ageing trajectories (GSE53890) across 48 modules
    ma = vA["module_atlas"]
    items = sorted([(m, d["beta_age_decade"] or 0.0, d["p_age"] or 1.0) for m, d in ma.items()], key=lambda x: x[1])
    top_bot = items[:12] + items[-12:]
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    cols = [PALETTE[5] if x[1] > 0 else PALETTE[1] for x in top_bot]
    ax.barh([f"{x[0]}: {MODULES_48[x[0]]['name'][:28]}" for x in top_bot], [x[1] for x in top_bot], color=cols)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Ageing slope (SD per decade, GSE53890)"); ax.set_title("Fig 03: Top Up- and Down-Regulated Healthy Cortical Ageing Modules (111CvA)")
    generated.append(_save(fig, "fig03_healthy_ageing_trajectories.png"))

    # fig04: Schizophrenia-ageing convergence across bulk & neuronal cohorts
    conv = vA["convergence_spearman"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.3))
    ckeys = list(conv.keys())
    ax1.barh([k.replace("GSE53890_vs_", "") for k in ckeys], [conv[k]["rho"] for k in ckeys],
             color=[PALETTE[2] if conv[k]["p"] < 0.05 else "#95A5A6" for k in ckeys])
    ax1.axvline(0, color="black", lw=0.8)
    ax1.set_xlabel("Spearman rho (Ageing vs SCZ)"); ax1.set_title("Ageing-SCZ Convergence by Cohort")
    xs = [ma[m]["beta_age_decade"] for m in MODULES_48 if ma[m]["beta_age_decade"] is not None and ma[m]["beta_scz_bulk_mean"] is not None]
    ys = [ma[m]["beta_scz_bulk_mean"] for m in MODULES_48 if ma[m]["beta_age_decade"] is not None and ma[m]["beta_scz_bulk_mean"] is not None]
    ax2.scatter(xs, ys, c=PALETTE[0], alpha=0.8, s=28)
    ax2.axhline(0, color="gray", ls="--", lw=0.7); ax2.axvline(0, color="gray", ls="--", lw=0.7)
    ax2.set_xlabel("Healthy Ageing beta/decade (GSE53890)"); ax2.set_ylabel("Mean Bulk SCZ beta")
    ax2.set_title("48-Module Ageing vs SCZ Scatter")
    fig.suptitle("Fig 04: Schizophrenia-Normal Ageing Molecular Convergence (111CvA)", fontweight="bold")
    generated.append(_save(fig, "fig04_scz_ageing_convergence.png"))

    # fig05: Glutamate-glutamine transcriptional architecture (111CvB)
    mods_b = ["M25", "M26", "M27", "M28", "M29", "M36"]
    cohs_b = vB["cohorts_analyzed"]
    mat_b = np.array([[vB["module_effects"][c][m]["raw"]["beta"] or 0.0 for m in mods_b] for c in cohs_b])
    fig, ax = plt.subplots(figsize=(8.0, 4.3))
    im = ax.imshow(mat_b, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(mods_b))); ax.set_xticklabels([f"{m}\n{MODULES_48[m]['name'][:14]}" for m in mods_b], fontsize=7.5)
    ax.set_yticks(range(len(cohs_b))); ax.set_yticklabels(cohs_b)
    for i in range(len(cohs_b)):
        for j in range(len(mods_b)):
            ax.text(j, i, f"{mat_b[i,j]:.2f}", ha="center", va="center", fontsize=7.5)
    fig.colorbar(im, ax=ax, label="SCZ vs CON beta (SD)")
    ax.set_title("Fig 05: Glutamate-Glutamine Transcriptional Architecture Across 5 Cohorts (111CvB)")
    generated.append(_save(fig, "fig05_glutamate_glutamine_architecture.png"))

    # fig06: Astrocyte-neuron coordination differences (2,000-perm)
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    y = np.arange(len(cohs_b))
    d26 = [vB["astrocyte_neuron_coupling_perm"][c]["M25_vs_M26_clearance_to_gln_transport"]["delta_r"] or 0.0 for c in cohs_b]
    d27 = [vB["astrocyte_neuron_coupling_perm"][c]["M25_vs_M27_clearance_to_glu_synthesis"]["delta_r"] or 0.0 for c in cohs_b]
    ax.barh(y - 0.18, d26, 0.35, label="M25 (Clearance) <-> M26 (Gln Transp)", color=PALETTE[0])
    ax.barh(y + 0.18, d27, 0.35, label="M25 (Clearance) <-> M27 (Glu Synth)", color=PALETTE[2])
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels(cohs_b)
    ax.set_xlabel("Delta r (SCZ - CON, 2,000 donor perms)"); ax.set_title("Fig 06: Astrocyte-Neuron Glutamate-Glutamine Coupling Shift (111CvB)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig06_astrocyte_neuron_coupling.png"))

    # fig07: PV vs Pyramidal neuronal maintenance (111CvC)
    mods_c = ["M07", "M08", "M18", "M28", "M30", "M31", "M32", "M34", "M35"]
    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    x = np.arange(len(mods_c))
    ax.bar(x - 0.25, [vC["pv_neuron_effects"][m]["beta"] or 0.0 for m in mods_c], 0.25, label="L3 PV (GSE93577)", color=PALETTE[5])
    ax.bar(x, [vC["pyramidal_GSE93987_layer_effects"][m]["main_scz"]["beta"] or 0.0 for m in mods_c], 0.25, label="Pyr L3/5 (GSE93987)", color=PALETTE[1])
    ax.bar(x + 0.25, [vC["pyramidal_GSE87610_layer_effects"][m]["main_scz"]["beta"] or 0.0 for m in mods_c], 0.25, label="Pyr L3/5 (GSE87610)", color=PALETTE[3])
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(mods_c)
    ax.set_ylabel("SCZ vs CON beta (SD)"); ax.set_title("Fig 07: Layer 3 PV Interneurons vs Layer 3/5 Pyramidal Maintenance (111CvC)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig07_pv_vs_pyramidal_maintenance.png"))

    # fig08: Chloride-transporter (KCC2/NKCC1) and Layer x Diagnosis signatures
    cb = vC["chloride_balance"]
    cnames = [k for k in cb if "KCC2_minus_NKCC1_z" in cb[k]]
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    x = np.arange(len(cnames))
    ax.bar(x - 0.2, [cb[c]["SLC12A5_KCC2"]["beta"] or 0.0 for c in cnames], 0.2, label="SLC12A5 (KCC2)", color=PALETTE[0])
    ax.bar(x, [cb[c]["SLC12A2_NKCC1"]["beta"] or 0.0 for c in cnames], 0.2, label="SLC12A2 (NKCC1)", color=PALETTE[2])
    ax.bar(x + 0.2, [cb[c]["KCC2_minus_NKCC1_z"]["beta"] or 0.0 for c in cnames], 0.2, label="KCC2 - NKCC1 Balance", color=PALETTE[4])
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(cnames)
    ax.set_ylabel("SCZ vs CON Effect"); ax.set_title("Fig 08: Chloride Homeostasis (SLC12A5/SLC12A2) in SCZ Neurons (111CvC)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig08_chloride_homeostasis.png"))

    # fig09: Estrogen receptor developmental & adult atlas (BrainSpan ENSG00000164850 resolved + GTEx v10)
    bs_er = vD["brainspan_er_developmental"]
    gt_er = vD["gtex_v10_brain_er"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.2))
    genes_er = ["ESR1", "ESR2", "GPER1"]
    x = np.arange(3)
    ax1.bar(x - 0.18, [bs_er[g].get("mean_log2rpkm_prenatal", 0) for g in genes_er], 0.35, label="Prenatal (pcw)", color=PALETTE[1])
    ax1.bar(x + 0.18, [bs_er[g].get("mean_log2rpkm_postnatal", 0) for g in genes_er], 0.35, label="Postnatal", color=PALETTE[2])
    ax1.set_xticks(x); ax1.set_xticklabels(genes_er); ax1.set_ylabel("Mean log2(RPKM + 1)")
    ax1.set_title("BrainSpan (ENSG00000164850 Resolved)"); ax1.legend(frameon=False)
    ax2.bar(genes_er, [gt_er.get(g, {}).get("mean_brain_tpm", 0) for g in genes_er], color=[PALETTE[0], PALETTE[1], PALETTE[3]])
    ax2.set_ylabel("Mean Brain Median TPM"); ax2.set_title("GTEx v10 (13 Brain Regions)")
    fig.suptitle("Fig 09: Estrogen Receptor Developmental & Adult Brain Atlas (111CvD)", fontweight="bold")
    generated.append(_save(fig, "fig09_estrogen_receptor_atlas.png"))

    # fig10: GSE355836 E2 organoid response & strict TOST equivalence forest plot
    td = vD.get("gse355836_e2_tost_mde", {})
    fig, ax = plt.subplots(figsize=(8.0, 4.6))
    if td:
        mids = list(td.keys())
        y = np.arange(len(mids))
        for i, m in enumerate(mids):
            tm = td[m]["tost_mde"]
            if tm.get("diff") is not None:
                ax.errorbar(tm["diff"], i, xerr=[[tm["diff"] - tm["ci90_lo"]], [tm["ci90_hi"] - tm["diff"]]],
                            fmt="o", color=PALETTE[3] if tm.get("equivalent") else PALETTE[5], capsize=3)
        ax.axvline(-0.5, color="gray", ls="--"); ax.axvline(0.5, color="gray", ls="--"); ax.axvline(0, color="black", lw=0.7)
        ax.set_yticks(y); ax.set_yticklabels(mids)
        ax.set_xlabel("E2 vs Vehicle Effect (90% CI vs +/-0.50 TOST Equivalence Margins)")
    ax.set_title("Fig 10: GSE355836 Estradiol Response & Strict TOST Forest Plot (111CvD)")
    generated.append(_save(fig, "fig10_estradiol_tost_forest.png"))

    # fig11: ER Ca2+ - mitochondrial - synaptic coordination
    cac = vD["er_ca_mito_synaptic_coupling"]
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ck = list(cac.keys())
    x = np.arange(len(ck))
    ax.bar(x - 0.25, [cac[c]["M11_ER_uptake_vs_M15_Mito_Ca"]["delta_r"] or 0.0 for c in ck], 0.25, label="M11 (ER uptake) <-> M15 (Mito Ca)", color=PALETTE[0])
    ax.bar(x, [cac[c]["M12_ER_release_vs_M30_LTP"]["delta_r"] or 0.0 for c in ck], 0.25, label="M12 (ER release) <-> M30 (LTP)", color=PALETTE[2])
    ax.bar(x + 0.25, [cac[c]["M15_Mito_Ca_vs_M17_Synaptic"]["delta_r"] or 0.0 for c in ck], 0.25, label="M15 (Mito Ca) <-> M17 (Synaptic)", color=PALETTE[3])
    ax.axhline(0, color="black", lw=0.8); ax.set_xticks(x); ax.set_xticklabels(ck)
    ax.set_ylabel("Delta r (SCZ - CON)"); ax.set_title("Fig 11: ER Calcium - Mitochondrial - Synaptic Coordination (111CvD)")
    ax.legend(frameon=False, fontsize=7.5)
    generated.append(_save(fig, "fig11_er_ca_mito_synaptic_coupling.png"))

    # fig12: OXPHOS-adjusted mitochondrial RNA maintenance (111CvE)
    mm = vE["mitorna_models"]
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ck = list(mm.keys())
    x = np.arange(len(ck))
    ax.bar(x - 0.25, [mm[c]["M10_unadjusted"]["beta"] or 0.0 for c in ck], 0.25, label="M10 Unadjusted", color=PALETTE[1])
    ax.bar(x, [mm[c]["M10_oxphos_adjusted"]["beta"] or 0.0 for c in ck], 0.25, label="M10 OXPHOS-adjusted", color=PALETTE[5])
    ax.bar(x + 0.25, [mm[c]["M10_mito_dynamics_adjusted"]["beta"] or 0.0 for c in ck], 0.25, label="M10 Dynamics-adjusted", color=PALETTE[3])
    ax.axhline(0, color="black", lw=0.8); ax.set_xticks(x); ax.set_xticklabels(ck, fontsize=7.5)
    ax.set_ylabel("SCZ vs CON beta (SD)"); ax.set_title("Fig 12: OXPHOS-Adjusted Mitochondrial RNA Maintenance (111CvE)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig12_oxphos_adjusted_mitorna.png"))

    # fig13: Respiratory-chain coordination (2,000-perm LW)
    rc = vE["respiratory_chain_coordination"]
    fig, ax = plt.subplots(figsize=(7.8, 4.0))
    ck = list(rc.keys())
    for i, c in enumerate(ck):
        dc = rc[c]["delta_c"] or 0.0
        lo, hi = rc[c].get("ci95_lo", dc), rc[c].get("ci95_hi", dc)
        ax.errorbar(dc, i, xerr=[[dc - lo], [hi - dc]], fmt="s", color=PALETTE[0], capsize=4)
    ax.axvline(0, color="black", ls="--", lw=0.8); ax.set_yticks(range(len(ck))); ax.set_yticklabels(ck)
    ax.set_xlabel("Delta C_OXPHOS (SCZ - CON, 95% Donor Bootstrap CI)")
    ax.set_title("Fig 13: Respiratory-Chain (M07) Ledoit-Wolf Coordination (111CvE)")
    generated.append(_save(fig, "fig13_respiratory_chain_coordination.png"))

    # fig14: NAD synthesis-consumption balance across brain & blood (111CvF)
    cn = vF["cohort_nad_redox"]
    fig, ax = plt.subplots(figsize=(8.2, 4.2))
    ck = list(cn.keys())
    x = np.arange(len(ck))
    ax.bar(x - 0.2, [cn[c]["B_NAD_raw"]["beta"] or 0.0 for c in ck], 0.2, label="B_NAD Raw", color=PALETTE[0])
    ax.bar(x, [cn[c]["B_NAD_oxphos_adj"]["beta"] or 0.0 for c in ck], 0.2, label="B_NAD OXPHOS-adj", color=PALETTE[2])
    ax.bar(x + 0.2, [cn[c]["Sirtuins_separate"]["beta"] or 0.0 for c in ck], 0.2, label="Sirtuins (Separate)", color=PALETTE[4])
    ax.axhline(0, color="black", lw=0.8); ax.set_xticks(x); ax.set_xticklabels(ck, fontsize=7.5, rotation=12)
    ax.set_ylabel("SCZ vs CON beta (SD)"); ax.set_title("Fig 14: NAD Synthesis-Consumption Balance & Sirtuins (111CvF)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig14_nad_balance.png"))

    # fig15: NAD vs Redox (M40) correlation
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    rs = [cn[c]["corr_BNAD_vs_M40_redox"]["r"] for c in ck]
    ax.barh(ck, rs, color=[PALETTE[3] if r > 0 else PALETTE[5] for r in rs])
    ax.axvline(0, color="black", lw=0.8); ax.set_xlabel("Pearson r (B_NAD vs M40 Glutathione/Redox)")
    ax.set_title("Fig 15: NAD Balance vs Redox Resilience Coupling Across Cohorts (111CvF)")
    generated.append(_save(fig, "fig15_nad_redox_coupling.png"))

    # fig16: Polyamine and hypusination-associated transcription (111CvG)
    cg = vG["cohort_results"]
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    ck = list(cg.keys())
    pmods = ["Poly_Synth", "Poly_Catab", "Hypusination", "Syn_Transl", "Autophagy"]
    mat_g = np.array([[cg[c]["module_effects"][m]["beta"] or 0.0 for m in pmods] for c in ck])
    im = ax.imshow(mat_g, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(pmods))); ax.set_xticklabels(pmods); ax.set_yticks(range(len(ck))); ax.set_yticklabels(ck)
    for i in range(len(ck)):
        for j in range(len(pmods)):
            ax.text(j, i, f"{mat_g[i,j]:.2f}", ha="center", va="center", fontsize=8)
    fig.colorbar(im, ax=ax, label="SCZ vs CON beta (SD)")
    ax.set_title("Fig 16: Polyamine, Hypusination & Synaptic Translation Across Cohorts (111CvG)")
    generated.append(_save(fig, "fig16_polyamine_hypusination.png"))

    # fig17: CCT/TRiC coordination bootstrap intervals (111CvH)
    ch = vH["cohort_cct_proteostasis"]
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ck = list(ch.keys())
    for i, c in enumerate(ck):
        cc = ch[c]["cct_coordination"]
        nc = ch[c]["expression_matched_negative_control"]
        dc = cc["delta_c"] or 0.0
        ax.errorbar(dc, i - 0.12, xerr=[[dc - cc["ci95_lo"]], [cc["ci95_hi"] - dc]], fmt="o", color=PALETTE[5], capsize=4, label="CCT/TRiC (M43)" if i == 0 else "")
        dnc = nc["delta_c"] or 0.0
        ax.errorbar(dnc, i + 0.12, xerr=[[dnc - nc["ci95_lo"]], [nc["ci95_hi"] - dnc]], fmt="^", color="#7F8C8D", capsize=3, label="Expr-Matched Ctrl" if i == 0 else "")
    ax.axvline(0, color="black", ls="--", lw=0.8); ax.set_yticks(range(len(ck))); ax.set_yticklabels(ck)
    ax.set_xlabel("Delta C (SCZ - CON, 2,000 perms / 1,000 donor bootstraps)")
    ax.set_title("Fig 17: CCT/TRiC Chaperonin Coordination vs Negative Controls (111CvH)"); ax.legend(frameon=False)
    generated.append(_save(fig, "fig17_cct_tric_coordination.png"))

    # fig18: Proteostasis mean vs covariance effects
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    xs = [ch[c]["mean_effects"]["M43"]["beta"] or 0.0 for c in ck]
    ys = [ch[c]["cct_coordination"]["delta_c"] or 0.0 for c in ck]
    ax.scatter(xs, ys, s=80, color=PALETTE[0])
    for i, c in enumerate(ck):
        ax.annotate(c, (xs[i], ys[i]), xytext=(4, 4), textcoords="offset points", fontsize=8)
    ax.axhline(0, color="gray", ls="--"); ax.axvline(0, color="gray", ls="--")
    ax.set_xlabel("M43 Mean Shift beta (SCZ - CON)"); ax.set_ylabel("M43 Coordination Shift Delta C")
    ax.set_title("Fig 18: Proteostasis Mean-vs-Covariance Dissociation (111CvH)")
    generated.append(_save(fig, "fig18_proteostasis_mean_vs_cov.png"))

    # fig19: Spatial cortical-layer maps (L5 vs L3 laminar microdissection in GSE93987)
    lm = vI["laminar_microdissection_GSE93987"]
    fig, ax = plt.subplots(figsize=(8.2, 4.3))
    gs = list(lm.keys())
    ax.barh(gs, [lm[g]["L5_vs_L3"]["beta"] or 0.0 for g in gs], color=[PALETTE[1] if (lm[g]["L5_vs_L3"]["beta"] or 0) > 0 else PALETTE[2] for g in gs])
    ax.axvline(0, color="black", lw=0.8); ax.set_xlabel("Layer 5 vs Layer 3 Expression Contrast (GSE93987)")
    ax.set_title("Fig 19: Laminar Cortical Expression (L5 vs L3; Visium Stage-2 Pending) (111CvI)")
    generated.append(_save(fig, "fig19_laminar_cortical_map.png"))

    # fig20: Neuron-glia neighborhood coupling
    ng = vI["neuron_glia_metabolic_coupling_bulk"]
    fig, ax = plt.subplots(figsize=(8.5, 4.2))
    pnames = list(ng["GSE53987_PFC"].keys())
    y = np.arange(len(pnames))
    ax.barh(y - 0.18, [ng["GSE53987_PFC"][p]["delta_r"] or 0.0 for p in pnames], 0.35, label="GSE53987 PFC", color=PALETTE[0])
    ax.barh(y + 0.18, [ng["GSE87194_DLPFC"][p]["delta_r"] or 0.0 for p in pnames], 0.35, label="GSE87194 DLPFC", color=PALETTE[2])
    ax.axvline(0, color="black", lw=0.8); ax.set_yticks(y); ax.set_yticklabels(pnames, fontsize=7.5)
    ax.set_xlabel("Delta r (SCZ - CON, 2,000 donor perms)"); ax.set_title("Fig 20: Neuron-Glia Metabolic Gene-Pair Coupling (111CvI)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig20_neuron_glia_coupling.png"))

    # fig21: Oligodendrocyte lineage & maturation (111CvJ)
    oe = vJ["oligodendrocyte_effects"]
    fig, ax = plt.subplots(figsize=(8.2, 4.2))
    ck = list(oe.keys())
    x = np.arange(len(ck))
    ax.bar(x - 0.25, [oe[c]["M37_OPC"]["beta"] or 0.0 for c in ck], 0.25, label="M37 OPC", color=PALETTE[1])
    ax.bar(x, [oe[c]["M38_MatureMyelin"]["beta"] or 0.0 for c in ck], 0.25, label="M38 Mature Myelin", color=PALETTE[3])
    ax.bar(x + 0.25, [oe[c]["Maturation_Index_M38_minus_M37"]["beta"] or 0.0 for c in ck], 0.25, label="Maturation (M38-M37)", color=PALETTE[4])
    ax.axhline(0, color="black", lw=0.8); ax.set_xticks(x); ax.set_xticklabels(ck)
    ax.set_ylabel("SCZ vs CON beta (SD)"); ax.set_title("Fig 21: Oligodendrocyte Maturation & Myelin Resilience (111CvJ)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig21_oligodendrocyte_maturation.png"))

    # fig22: ABCA8 and NR4A2 anti-circularity validation (111C-AUDIT-06)
    ac = vJ["anti_circularity_validation"]
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    labels, vals = [], []
    for k, v in ac.items():
        if "ABCA8_vs_WM_Ref_NoABCA8" in v:
            labels.append(f"{k}\nABCA8 vs WM(-ABCA8)")
            vals.append(v["ABCA8_vs_WM_Ref_NoABCA8"]["r"])
        if "NR4A2_vs_L6_Ref_NoNR4A2" in v:
            labels.append(f"{k}\nNR4A2 vs L6(-NR4A2)")
            vals.append(v["NR4A2_vs_L6_Ref_NoNR4A2"]["r"])
        if "ABCA8_vs_WM_Ref_NoABCA8_spearman" in v:
            labels.append("GTEx v10 (13 Brain)\nABCA8 vs WM(-ABCA8)")
            vals.append(v["ABCA8_vs_WM_Ref_NoABCA8_spearman"]["rho"])
    ax.barh(labels, vals, color=[PALETTE[3] if v > 0.4 else PALETTE[1] for v in vals])
    ax.axvline(0, color="black", lw=0.8); ax.set_xlabel("Leave-Target-Out Correlation (r / rho)")
    ax.set_title("Fig 22: ABCA8 & NR4A2 Anti-Circularity Validation (111C-AUDIT-06, 111CvJ)")
    generated.append(_save(fig, "fig22_abca8_nr4a2_anticircularity.png"))

    # fig23: Differential brain methylation volcano (GSE61380, 111CvK)
    cpg_df = pd.read_parquet(RESULTS_DIR / "111CvK_gse61380_cpg_stats.parquet")
    fig, ax = plt.subplots(figsize=(8.0, 4.5))
    lp = -np.log10(np.clip(cpg_df["p_diag"].to_numpy(), 1e-12, 1.0))
    db = cpg_df["delta_beta"].to_numpy()
    sig = cpg_df["p_diag"].to_numpy() < 0.01
    ax.scatter(db[~sig], lp[~sig], s=4, alpha=0.3, color="#95A5A6")
    ax.scatter(db[sig], lp[sig], s=10, alpha=0.75, color=PALETTE[5])
    ax.axhline(-np.log10(0.05), color="gray", ls="--", lw=0.8)
    ax.set_xlabel("Delta Beta (SCZ - CON, GSE61380 BA9 PFC)"); ax.set_ylabel("-log10(p)")
    ax.set_title(f"Fig 23: Differential Brain DNA Methylation (GSE61380, n={len(cpg_df):,} CpGs) (111CvK)")
    generated.append(_save(fig, "fig23_differential_brain_dnam.png"))

    # fig24: Methylation variance (Brown-Forsythe) vs mean effects
    bf = vK["differential_variability_brown_forsythe"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.2))
    ax1.bar(["Mean Only", "Variance Only (BF)", "Both Mean & Var"], [bf["n_mean_only"], bf["n_var_only"], bf["n_both_mean_and_var"]],
            color=[PALETTE[1], PALETTE[4], PALETTE[5]])
    ax1.set_ylabel("Nominal p < 0.05 CpGs"); ax1.set_title("Mean vs Variability Partition")
    age_e = vK["age_scz_cpg_enrichment"]
    ax2.bar(["Age-SCZ Overlap OR"], [age_e["odds_ratio"]], color=PALETTE[2], width=0.4)
    ax2.axhline(1.0, color="black", ls="--"); ax2.set_ylabel("Odds Ratio")
    ax2.set_title(f"Age-Associated CpG Enrichment\n(OR={age_e['odds_ratio']:.2f}, p={age_e['p_fisher']:.2e})")
    fig.suptitle("Fig 24: Brain DNAm Variability & Ageing Enrichment (GSE61380, 111CvK)", fontweight="bold")
    generated.append(_save(fig, "fig24_dnam_variance_age_enrichment.png"))

    # fig25: DNA repair & subtelomeric enrichment (111CvL)
    sr = vL["subtelomeric_rna_enrichment"]
    sd = vL["subtelomeric_dnam_GSE61380"]
    wins = ["0-1Mb", "1-5Mb", "5-10Mb", ">10Mb"]
    fig, ax = plt.subplots(figsize=(8.2, 4.3))
    x = np.arange(len(wins))
    ax.bar(x - 0.25, [sr["GSE87194_DLPFC"]["windows"][w]["sig_rate"] or 0 for w in wins], 0.25, label="GSE87194 RNA", color=PALETTE[0])
    ax.bar(x, [sr["GSE53987_PFC"]["windows"][w]["sig_rate"] or 0 for w in wins], 0.25, label="GSE53987 PFC RNA", color=PALETTE[2])
    ax.bar(x + 0.25, [sd["windows"][w]["sig_rate"] or 0 for w in wins], 0.25, label="GSE61380 BA9 DNAm", color=PALETTE[4])
    ax.set_xticks(x); ax.set_xticklabels(wins); ax.set_ylabel("Proportion Nominal p < 0.05")
    ax.set_title("Fig 25: Chromosome-Arm Subtelomeric Enrichment (RNA & DNAm, 111CvL)"); ax.legend(frameon=False)
    generated.append(_save(fig, "fig25_subtelomeric_enrichment.png"))

    # fig26: Schizophrenia genetic architecture (Open Targets 105-gene audit, 111CvM)
    top20 = vM["opentargets_audit_111C_AUDIT_14"]["top_20_genetic_targets"][:15]
    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    ax.barh([t["gene"] for t in top20][::-1], [t["genetic_association"] for t in top20][::-1], color=PALETTE[0], label="Genetic Association")
    ax.scatter([t["overall_score"] for t in top20][::-1], range(len(top20)), color=PALETTE[2], zorder=5, label="Overall Score")
    ax.set_xlabel("Open Targets SCZ Score (Missing != 0 per 111C-AUDIT-14)")
    ax.set_title("Fig 26: Top 15 Suite 111C Genes by Open Targets Genetic Association (111CvM)"); ax.legend(frameon=False)
    generated.append(_save(fig, "fig26_scz_genetic_architecture.png"))

    # fig27: PGC3 chrX Wakefield ABF fine-mapping & colocalization status
    xloci = vM["pgc3_chrX_live_scan"]["loci"]
    wabf = vM["pgc3_chrX_live_scan"]["wakefield_abf_finemapping"]
    genes_x = [g for g in xloci if xloci[g].get("n_snps", 0) > 0]
    fig, ax = plt.subplots(figsize=(8.2, 4.3))
    ax.barh(genes_x, [-np.log10(max(xloci[g]["lead_p"], 1e-30)) for g in genes_x], color=PALETTE[1])
    ax.axvline(-np.log10(1e-5), color=PALETTE[2], ls="--", label="Suggestive (1e-5)")
    ax.axvline(-np.log10(5e-8), color=PALETTE[5], ls="--", label="GW-Sig (5e-8)")
    ax.set_xlabel("-log10(Lead Variant P, PGC3 Wave 3 chrX)"); ax.set_title("Fig 27: PGC3 chrX Priority Loci & Wakefield ABF Scan (111CvM)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig27_pgc3_chrx_wakefield_abf.png"))

    # fig28: Cross-disorder molecular specificity (111CvN)
    n876 = vN["GSE87610_Pyramidal_L3L5_Tetrads"]
    n53 = vN["GSE53987_Bulk_PFC_HPC_STR"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.3))
    cats = ["SCZ_specific", "Shared_SCZ_BD", "Pan_psychiatric", "Indeterminate_or_Null"]
    x = np.arange(len(cats))
    ax1.bar(x - 0.18, [n876["category_counts"][c] for c in cats], 0.35, label="GSE87610 Pyr", color=PALETTE[0])
    ax1.bar(x + 0.18, [n53["category_counts"][c] for c in cats], 0.35, label="GSE53987 Bulk", color=PALETTE[2])
    ax1.set_xticks(x); ax1.set_xticklabels(["SCZ-Spec", "SCZ+BD", "Pan-Psych", "Null/Indet"], fontsize=8)
    ax1.set_ylabel("Modules (out of 48)"); ax1.set_title("Direct-Contrast Specificity"); ax1.legend(frameon=False)
    pairs_n = ["SCZ_vs_BD", "SCZ_vs_MDD", "BD_vs_MDD"]
    x2 = np.arange(3)
    ax2.bar(x2 - 0.18, [n876["profile_correlations"][p]["rho"] for p in pairs_n], 0.35, label="GSE87610 Pyr", color=PALETTE[0])
    ax2.bar(x2 + 0.18, [n53["profile_correlations"][p]["rho"] for p in pairs_n], 0.35, label="GSE53987 Bulk", color=PALETTE[2])
    ax2.set_xticks(x2); ax2.set_xticklabels(pairs_n); ax2.axhline(0, color="black", lw=0.8)
    ax2.set_ylabel("48-Module Profile Spearman rho"); ax2.set_title("Cross-Disorder Profile Similarity")
    fig.suptitle("Fig 28: Cross-Disorder Molecular Specificity (SCZ, BD, MDD; 111CvN)", fontweight="bold")
    generated.append(_save(fig, "fig28_cross_disorder_specificity.png"))

    # fig29: Peripheral transport & leukocyte sensitivity (M21 paradox, 111CvO)
    op = vO["extended_panel_O01_O14"]
    oids = list(op.keys())
    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    y = np.arange(len(oids))
    ax.barh(y - 0.18, [op[o]["raw_ols"]["beta"] or 0.0 for o in oids], 0.35, label="Raw Blood beta", color=PALETTE[1])
    ax.barh(y + 0.18, [op[o]["leukocyte_adjusted_ols"]["beta"] or 0.0 for o in oids], 0.35, label="Leukocyte-Adjusted beta", color=PALETTE[5])
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels([f"{o} ({op[o]['module_id']})" for o in oids], fontsize=8)
    ax.set_xlabel("SCZ vs CON beta (GSE243841 Drug-Naive Blood)"); ax.set_title("Fig 29: Peripheral Module Transport & M21 Leukocyte Sensitivity (111CvO)")
    ax.legend(frameon=False)
    generated.append(_save(fig, "fig29_blood_transport_m21_paradox.png"))

    # fig30: Integrated 12-axis molecular resilience atlas (111CvP)
    at = vP["atlas_effects_by_cohort"]
    cohs_p = list(at.keys())
    ax_ids = list(AXES_MR12.keys())
    mat_p = np.array([[at[c][a]["beta"] or 0.0 for a in ax_ids] for c in cohs_p])
    fig, ax = plt.subplots(figsize=(9.5, 4.5))
    im = ax.imshow(mat_p, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(ax_ids))); ax.set_xticklabels([f"{a}\n{AXES_MR12[a][0][:12]}" for a in ax_ids], fontsize=7, rotation=20)
    ax.set_yticks(range(len(cohs_p))); ax.set_yticklabels(cohs_p)
    for i in range(len(cohs_p)):
        for j in range(len(ax_ids)):
            ax.text(j, i, f"{mat_p[i,j]:.2f}", ha="center", va="center", fontsize=7)
    fig.colorbar(im, ax=ax, label="SCZ vs CON Axis beta (SD)")
    ax.set_title("Fig 30: Integrated 12-Axis Molecular Resilience Atlas Across 5 Brain Cohorts (111CvP)")
    generated.append(_save(fig, "fig30_integrated_resilience_atlas.png"))

    # fig31: Nested CV & external cohort prediction benchmarks
    bm = vP["external_prediction_benchmarks"]
    bkeys = list(bm.keys())
    fig, ax = plt.subplots(figsize=(8.8, 4.4))
    y = np.arange(len(bkeys))
    ax.barh(y - 0.25, [bm[k]["Ridge_MR12"]["external_auroc"] for k in bkeys], 0.25, label="Ridge MR12", color=PALETTE[0])
    ax.barh(y, [bm[k]["ElasticNet_MR12"]["external_auroc"] for k in bkeys], 0.25, label="ElasticNet MR12", color=PALETTE[2])
    ax.barh(y + 0.25, [bm[k]["Restricted_4Axes"]["external_auroc"] for k in bkeys], 0.25, label="Restricted 4-Axis", color=PALETTE[3])
    ax.axvline(0.50, color="black", ls="--", lw=0.9, label="Baseline (0.50)")
    ax.set_yticks(y); ax.set_yticklabels([k.replace("_to_", " -> ") for k in bkeys], fontsize=8)
    ax.set_xlim(0.2, 1.0); ax.set_xlabel("External Cohort Transport AUROC")
    ax.set_title("Fig 31: External Cohort Generalization Benchmarks (111CvP)"); ax.legend(frameon=False, fontsize=7.5)
    generated.append(_save(fig, "fig31_external_prediction_benchmarks.png"))

    # fig32: Thirty-claim adjudication summary
    oc = vP["claim_outcome_summary"]
    fig, ax = plt.subplots(figsize=(8.5, 4.5))
    items_o = sorted(oc.items(), key=lambda x: x[1], reverse=True)
    ax.barh([k for k, _ in items_o][::-1], [v for _, v in items_o][::-1], color=PALETTE[0])
    for i, (_, v) in enumerate(items_o[::-1]):
        ax.text(v + 0.15, i, str(v), va="center", fontweight="bold")
    ax.set_xlabel("Number of Claims (Total = 30: 111C-H01 to 111C-H30)")
    ax.set_title("Fig 32: Result-Dependent 30-Claim Adjudication Summary (ENTER-SIS 4.4, 111CvP)")
    generated.append(_save(fig, "fig32_thirty_claim_adjudication.png"))

    return generated
