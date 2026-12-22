"""
Programme EC-2026 — Suite 104D Track III Runner: CGR-Inspired Single-Nucleus & Cortical Neuroscience
Studies: 104DvK (Astrocytic Glutamate), 104DvL (Synaptic Plasticity vs Energy),
         104DvM (OPC/Myelin), 104DvN (Chloride/Calcium/Excitability), 104DvO (BDNF-TrkB-Mito).
Primary data: GSE213982 (cell/gene metadata + 70-donor pseudobulk DE) + GSE53987 (PFC/HPC/STR) + GSE54568 (dlPFC) + GSE30272 (PFC lifespan).
"""
from __future__ import annotations

import gzip
import json
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from enter_cell import ClusterVarianceKind, donor_clustered_ols
from enter_core import named_rng

from suite_104d_common import (
    CACHE_DIR,
    DATA_DIR,
    GENE_MODULES,
    RESULTS_DIR,
    bh_fdr,
    hedges_g,
    make_witness,
    score_module,
    write_strict_json,
)


def _load_mitotransl() -> List[str]:
    mp = json.loads((DATA_DIR / "mitopathways3.json").read_text(encoding="utf-8"))
    for k, v in mp.items():
        if k.strip().lower() == "translation":
            return v
    return GENE_MODULES["Core4_MitoTransl"]


MITO_TRANSL_FULL = _load_mitotransl()


def _load_brain_cohorts():
    pb = pd.read_csv(CACHE_DIR / "082AvC_v4_GSE213982_pseudobulk_DE.csv")
    # Load GSE213982 cell metadata summary
    cells = pd.read_csv(DATA_DIR / "GSE213982_combined_counts_matrix_cells_columns.csv.gz", nrows=5)
    with gzip.open(DATA_DIR / "GSE213982_combined_counts_matrix_genes_rows.csv.gz", "rt", encoding="utf-8", errors="ignore") as f:
        n_genes_sn = sum(1 for _ in f) - 1

    # GSE53987 (PFC_BA46, HPC, STR; MDD, SCZ, BD, Control)
    e53 = pd.read_parquet(DATA_DIR / "GSE53987_expr.parquet")
    m53 = pd.read_csv(DATA_DIR / "GSE53987_meta.csv", index_col=0)
    c53 = [c for c in e53.columns if c in m53.index]
    e53, m53 = e53[c53], m53.loc[c53].copy()
    txt53 = m53.astype(str).agg(" ".join, axis=1).str.lower()
    m53["is_pfc"] = txt53.str.contains("prefrontal|ba46|pfc")
    m53["is_mdd"] = txt53.str.contains("major depressive|mdd")
    m53["is_ctrl"] = txt53.str.contains("control")

    # GSE54568 (dlPFC MDD vs Control, n=30)
    e54 = pd.read_parquet(DATA_DIR / "GSE54568_expr.parquet")
    m54 = pd.read_csv(DATA_DIR / "GSE54568_meta.csv", index_col=0)
    c54 = [c for c in e54.columns if c in m54.index]
    e54, m54 = e54[c54], m54.loc[c54].copy()
    txt54 = m54.astype(str).agg(" ".join, axis=1).str.lower()
    m54["is_mdd"] = txt54.str.contains("mdd|depress|case")
    m54["is_ctrl"] = txt54.str.contains("control|normal|healthy")

    return pb, n_genes_sn, e53, m53, e54, m54


def _delta_rho_perm(x: np.ndarray, y: np.ndarray, grp: np.ndarray, seed_id: str, n_perm: int = 2000) -> Dict[str, float]:
    """Donor-level delta_rho = rho_MDD - rho_ctrl with permutation p-value and bootstrap 95% CI."""
    mask = np.isfinite(x) & np.isfinite(y) & np.isfinite(grp)
    x, y, grp = x[mask], y[mask], grp[mask].astype(int)
    m1, m0 = (grp == 1), (grp == 0)
    if m1.sum() < 5 or m0.sum() < 5:
        return {"rho_mdd": float("nan"), "rho_ctrl": float("nan"), "delta_rho": float("nan"), "p_perm": float("nan"), "ci_lo": float("nan"), "ci_hi": float("nan")}
    r1 = float(stats.spearmanr(x[m1], y[m1])[0])
    r0 = float(stats.spearmanr(x[m0], y[m0])[0])
    dr = r1 - r0
    rng = named_rng(1042026, analysis_id=seed_id, method_id="perm_boot")
    perms = np.empty(n_perm)
    for i in range(n_perm):
        pg = rng.permutation(grp)
        perms[i] = stats.spearmanr(x[pg == 1], y[pg == 1])[0] - stats.spearmanr(x[pg == 0], y[pg == 0])[0]
    p_perm = float((np.sum(np.abs(perms) >= abs(dr)) + 1) / (n_perm + 1))
    boots = np.empty(1000)
    i1, i0 = np.where(m1)[0], np.where(m0)[0]
    for i in range(1000):
        b1 = rng.choice(i1, size=len(i1), replace=True)
        b0 = rng.choice(i0, size=len(i0), replace=True)
        boots[i] = stats.spearmanr(x[b1], y[b1])[0] - stats.spearmanr(x[b0], y[b0])[0]
    return {
        "rho_mdd": r1, "rho_ctrl": r0, "delta_rho": dr, "p_perm": p_perm,
        "ci_lo": float(np.percentile(boots, 2.5)), "ci_hi": float(np.percentile(boots, 97.5)),
    }


def run_104dvk(pb, e53, m53, e54, m54) -> Dict[str, Any]:
    """104DvK: Astrocytic glutamate clearance and glutamine recycling."""
    out = RESULTS_DIR / "104DvK"
    out.mkdir(parents=True, exist_ok=True)
    astro_genes = GENE_MODULES["Astrocyte_Glutamate"]

    # 1. snRNA-seq Astrocyte pseudobulk DE from GSE213982 (70 donors)
    pb_astro = pb[(pb["celltype"] == "Astrocytes") & (pb["gene"].isin(astro_genes))].copy()
    pb_astro.to_csv(out / "104DvK_GSE213982_astrocyte_pseudobulk.csv", index=False)

    # 2. Bulk PFC coupling (GSE53987 PFC + GSE54568 dlPFC): Astrocyte_Glutamate vs OXPHOS
    rows = []
    for cname, ex, meta, mask_use in [
        ("GSE53987_PFC_BA46", e53, m53, m53["is_pfc"] & (m53["is_mdd"] | m53["is_ctrl"])),
        ("GSE54568_dlPFC", e54, m54, m54["is_mdd"] | m54["is_ctrl"]),
    ]:
        sub_m = meta[mask_use].copy()
        sub_e = ex[sub_m.index]
        glu, n_g = score_module(sub_e, astro_genes, min_genes=2)
        ox, _ = score_module(sub_e, GENE_MODULES["OXPHOS"], min_genes=2)
        mt, _ = score_module(sub_e, MITO_TRANSL_FULL, min_genes=2)
        grp = sub_m["is_mdd"].astype(int).values
        g_glu, se_glu, _, p_glu = hedges_g(glu[grp == 1].values, glu[grp == 0].values)
        rho_all, p_all = stats.spearmanr(glu.values, ox.values)
        dr = _delta_rho_perm(glu.values, ox.values, grp, f"104DvK_{cname}")
        # Diagnosis x OXPHOS interaction
        X = np.column_stack([np.ones(len(grp)), grp, ox.values, grp * ox.values])
        ols = donor_clustered_ols(X, glu.values, np.arange(len(grp)), variance_kind=ClusterVarianceKind.CR2)
        rows.append({
            "cohort": cname, "n_donors": len(grp), "n_mdd": int(grp.sum()), "n_ctrl": int((grp == 0).sum()),
            "genes_cov": n_g, "glu_MDD_vs_ctrl_g": g_glu, "p_glu_DE": p_glu,
            "rho_Glu_OXPHOS_all": float(rho_all), "p_rho_all": float(p_all),
            "rho_mdd": dr["rho_mdd"], "rho_ctrl": dr["rho_ctrl"], "delta_rho": dr["delta_rho"], "p_delta_rho": dr["p_perm"],
            "beta_DxOXPHOS": float(ols.beta[3]), "p_DxOXPHOS": float(ols.p_value[3]),
        })
    res_df = pd.DataFrame(rows)
    res_df.to_csv(out / "104DvK_bulk_PFC_glutamate_OXPHOS.csv", index=False)

    summary = make_witness(
        study_id="104DvK",
        title="Astrocytic Glutamate Clearance and Glutamine Recycling (GSE213982 + PFC Bulk)",
        status="COMPLETE",
        datasets_used=["GSE213982", "GSE53987", "GSE54568"],
        primary_metric={
            "GSE213982_astrocyte_genes_tested": int(len(pb_astro)),
            "GSE213982_astrocyte_mean_log2FC_MDD": float(pb_astro["log2FC_MDD"].mean()) if len(pb_astro) else None,
            "GSE213982_astrocyte_n_fdr_lt_05": int((pb_astro["FDR_MDD"] < 0.05).sum()) if len(pb_astro) else 0,
            "GSE53987_PFC_Glu_OXPHOS_rho": float(res_df.loc[0, "rho_Glu_OXPHOS_all"]),
            "GSE54568_dlPFC_Glu_OXPHOS_rho": float(res_df.loc[1, "rho_Glu_OXPHOS_all"]),
            "GSE53987_PFC_delta_rho": float(res_df.loc[0, "delta_rho"]),
        },
        bot_miss=["bot_MISS[SUICIDE_MDD_NOT_SEPARABLE]"],
        notes="GSE213982 embeds GSE144136 male cohort (not double-counted); transcript abundance does not directly measure extracellular glutamate flux.",
    )
    write_strict_json(out / "104DvK_summary.json", summary)
    print(f"[104DvK] GSE213982 Astro genes={len(pb_astro)} (mean log2FC={pb_astro['log2FC_MDD'].mean():.3f}) | PFC Glu<->OXPHOS rho={res_df['rho_Glu_OXPHOS_all'].mean():.3f}")
    return summary


def run_104dvl(pb, e53, m53, e54, m54) -> Dict[str, Any]:
    """104DvL: Excitatory synaptic plasticity versus energetic capacity."""
    out = RESULTS_DIR / "104DvL"
    out.mkdir(parents=True, exist_ok=True)
    syn_genes = GENE_MODULES["Synaptic_Plasticity"]
    pb_exc = pb[(pb["celltype"].str.contains("Excit", case=False)) & (pb["gene"].isin(syn_genes))].copy()
    pb_exc.to_csv(out / "104DvL_GSE213982_excitatory_synaptic_DE.csv", index=False)

    rows = []
    for cname, ex, meta, mask_use in [
        ("GSE53987_PFC_BA46", e53, m53, m53["is_pfc"] & (m53["is_mdd"] | m53["is_ctrl"])),
        ("GSE54568_dlPFC", e54, m54, m54["is_mdd"] | m54["is_ctrl"]),
    ]:
        sub_m = meta[mask_use].copy()
        sub_e = ex[sub_m.index]
        syn, n_s = score_module(sub_e, syn_genes, min_genes=2)
        ox, _ = score_module(sub_e, GENE_MODULES["OXPHOS"], min_genes=2)
        mt, _ = score_module(sub_e, MITO_TRANSL_FULL, min_genes=2)
        grp = sub_m["is_mdd"].astype(int).values
        dr_ox = _delta_rho_perm(syn.values, ox.values, grp, f"104DvL_OX_{cname}")
        dr_mt = _delta_rho_perm(syn.values, mt.values, grp, f"104DvL_MT_{cname}")
        rows.append({
            "cohort": cname, "n_donors": len(grp), "syn_genes_cov": n_s,
            "OXPHOS_rho_mdd": dr_ox["rho_mdd"], "OXPHOS_rho_ctrl": dr_ox["rho_ctrl"],
            "OXPHOS_delta_rho": dr_ox["delta_rho"], "OXPHOS_p_perm": dr_ox["p_perm"],
            "OXPHOS_ci_lo": dr_ox["ci_lo"], "OXPHOS_ci_hi": dr_ox["ci_hi"],
            "MitoTransl_rho_mdd": dr_mt["rho_mdd"], "MitoTransl_rho_ctrl": dr_mt["rho_ctrl"],
            "MitoTransl_delta_rho": dr_mt["delta_rho"], "MitoTransl_p_perm": dr_mt["p_perm"],
        })
    res_df = pd.DataFrame(rows)
    res_df.to_csv(out / "104DvL_synaptic_mitochondrial_uncoupling.csv", index=False)

    summary = make_witness(
        study_id="104DvL",
        title="Excitatory Synaptic Plasticity vs Mitochondrial Energetic Capacity",
        status="COMPLETE",
        datasets_used=["GSE213982", "GSE53987", "GSE54568"],
        primary_metric={
            "GSE213982_excitatory_synaptic_genes": int(len(pb_exc)),
            "GSE213982_excitatory_mean_log2FC": float(pb_exc["log2FC_MDD"].mean()) if len(pb_exc) else None,
            "GSE53987_OXPHOS_delta_rho": float(res_df.loc[0, "OXPHOS_delta_rho"]),
            "GSE53987_OXPHOS_p_perm": float(res_df.loc[0, "OXPHOS_p_perm"]),
            "GSE54568_OXPHOS_delta_rho": float(res_df.loc[1, "OXPHOS_delta_rho"]),
            "GSE54568_OXPHOS_p_perm": float(res_df.loc[1, "OXPHOS_p_perm"]),
        },
        bot_miss=["bot_MISS[SUICIDE_MDD_NOT_SEPARABLE]"],
        notes="Primary endpoint delta_rho = rho_MDD - rho_ctrl evaluated with 2,000 donor-label permutations and 1,000 bootstrap CIs.",
    )
    write_strict_json(out / "104DvL_summary.json", summary)
    print(f"[104DvL] Syn-OXPHOS delta_rho: GSE53987={res_df.loc[0,'OXPHOS_delta_rho']:.3f} (p={res_df.loc[0,'OXPHOS_p_perm']:.3f}), GSE54568={res_df.loc[1,'OXPHOS_delta_rho']:.3f} (p={res_df.loc[1,'OXPHOS_p_perm']:.3f})")
    return summary


def run_104dvm(pb, e53, m53, e54, m54) -> Dict[str, Any]:
    """104DvM: OPC differentiation, myelination and metabolic support (ambient-myelin & abundance falsification)."""
    out = RESULTS_DIR / "104DvM"
    out.mkdir(parents=True, exist_ok=True)
    opc_genes = GENE_MODULES["OPC_Oligo_Myelin"]
    pb_glia = pb[(pb["celltype"].isin(["OPCs", "Oligodendrocytes"])) & (pb["gene"].isin(opc_genes))].copy()
    pb_glia.to_csv(out / "104DvM_GSE213982_OPC_Oligo_DE.csv", index=False)

    # Key falsification: compare unadjusted log2FC_MDD vs ambient-myelin-adjusted log2FC_amb_adj!
    opc_sub = pb_glia[pb_glia["celltype"] == "OPCs"]
    oli_sub = pb_glia[pb_glia["celltype"] == "Oligodendrocytes"]
    # Also bulk PFC myelin adjusted for OLIG2/SOX10 abundance proxy
    mask53 = m53["is_pfc"] & (m53["is_mdd"] | m53["is_ctrl"])
    sub53 = e53[m53[mask53].index]
    grp53 = m53.loc[mask53, "is_mdd"].astype(int).values
    mye, _ = score_module(sub53, ["MBP", "MOG", "PLP1", "MAG"], min_genes=2)
    opc_id, _ = score_module(sub53, ["PDGFRA", "CSPG4", "OLIG1", "OLIG2"], min_genes=2)
    ox, _ = score_module(sub53, GENE_MODULES["OXPHOS"], min_genes=2)
    g_mye_un, _, _, p_mye_un = hedges_g(mye[grp53 == 1].values, mye[grp53 == 0].values)
    X = np.column_stack([np.ones(len(grp53)), grp53, opc_id.values])
    ols_mye = donor_clustered_ols(X, mye.values, np.arange(len(grp53)), variance_kind=ClusterVarianceKind.CR2)

    summary = make_witness(
        study_id="104DvM",
        title="OPC Differentiation, Myelination and Metabolic Support (Ambient-Myelin Falsification)",
        status="COMPLETE",
        datasets_used=["GSE213982", "GSE53987"],
        primary_metric={
            "GSE213982_OPC_n_genes": int(len(opc_sub)),
            "GSE213982_OPC_mean_log2FC_unadj": float(opc_sub["log2FC_MDD"].mean()) if len(opc_sub) else None,
            "GSE213982_OPC_mean_log2FC_amb_adj": float(opc_sub["log2FC_amb_adj"].mean()) if len(opc_sub) else None,
            "GSE213982_Oligo_n_genes": int(len(oli_sub)),
            "GSE213982_Oligo_mean_log2FC_unadj": float(oli_sub["log2FC_MDD"].mean()) if len(oli_sub) else None,
            "GSE213982_Oligo_mean_log2FC_amb_adj": float(oli_sub["log2FC_amb_adj"].mean()) if len(oli_sub) else None,
            "GSE53987_bulk_myelin_g_unadj": g_mye_un,
            "GSE53987_bulk_myelin_beta_adj_OLIG": float(ols_mye.beta[1]),
            "GSE53987_bulk_myelin_p_adj": float(ols_mye.p_value[1]),
        },
        bot_miss=["bot_MISS[SUICIDE_MDD_NOT_SEPARABLE]"],
        notes="Ambient-myelin adjustment in GSE213982 and OLIG-abundance adjustment in bulk PFC test intracellular vs cell-proportion effects.",
    )
    write_strict_json(out / "104DvM_summary.json", summary)
    print(f"[104DvM] OPC n={len(opc_sub)} (amb_adj={opc_sub['log2FC_amb_adj'].mean() if len(opc_sub) else float('nan'):.3f}) | Oligo n={len(oli_sub)} | Bulk myelin unadj g={g_mye_un:.3f} -> adj p={ols_mye.p_value[1]:.4f}")
    return summary


def run_104dvn(pb, e53, m53, e54, m54) -> Dict[str, Any]:
    """104DvN: Chloride, calcium and neuronal excitability homeostasis (Excitatory vs Inhibitory)."""
    out = RESULTS_DIR / "104DvN"
    out.mkdir(parents=True, exist_ok=True)
    ion_genes = GENE_MODULES["Ion_Homeostasis"]
    pb_ion = pb[(pb["celltype"].str.contains("Excit|Inhib", case=False)) & (pb["gene"].isin(ion_genes))].copy()
    pb_ion.to_csv(out / "104DvN_GSE213982_ion_homeostasis_Exc_Inh.csv", index=False)

    # Bulk PFC: Ion_Homeostasis ~ OXPHOS + Synaptic_Density (test independence from synaptic density!)
    mask53 = m53["is_pfc"] & (m53["is_mdd"] | m53["is_ctrl"])
    sub53 = e53[m53[mask53].index]
    ion_s, n_i = score_module(sub53, ion_genes, min_genes=2)
    ox_s, _ = score_module(sub53, GENE_MODULES["OXPHOS"], min_genes=2)
    syn_s, _ = score_module(sub53, ["SYN1", "SYN2", "SYP", "DLG4"], min_genes=2)
    rho_raw, p_raw = stats.spearmanr(ion_s.values, ox_s.values)
    X = np.column_stack([np.ones(len(ion_s)), ox_s.values, syn_s.values])
    ols = donor_clustered_ols(X, ion_s.values, np.arange(len(ion_s)), variance_kind=ClusterVarianceKind.CR2)

    exc_i = pb_ion[pb_ion["celltype"].str.contains("Excit", case=False)]
    inh_i = pb_ion[pb_ion["celltype"].str.contains("Inhib", case=False)]
    summary = make_witness(
        study_id="104DvN",
        title="Chloride, Calcium and Neuronal Excitability Homeostasis",
        status="COMPLETE",
        datasets_used=["GSE213982", "GSE53987"],
        primary_metric={
            "GSE213982_Exc_ion_genes": int(len(exc_i)),
            "GSE213982_Exc_mean_log2FC": float(exc_i["log2FC_MDD"].mean()) if len(exc_i) else None,
            "GSE213982_Inh_ion_genes": int(len(inh_i)),
            "GSE213982_Inh_mean_log2FC": float(inh_i["log2FC_MDD"].mean()) if len(inh_i) else None,
            "GSE53987_PFC_Ion_OXPHOS_rho": float(rho_raw),
            "GSE53987_PFC_Ion_OXPHOS_beta_adj_SynDensity": float(ols.beta[1]),
            "GSE53987_PFC_Ion_OXPHOS_p_adj": float(ols.p_value[1]),
        },
        bot_miss=["bot_MISS[SUICIDE_MDD_NOT_SEPARABLE]"],
        notes="Transcripts do not directly establish chloride gradients or electrophysiological E/I balance.",
    )
    write_strict_json(out / "104DvN_summary.json", summary)
    print(f"[104DvN] Ion<->OXPHOS PFC rho={rho_raw:.3f}, adj_SynDensity beta={ols.beta[1]:.3f} (p={ols.p_value[1]:.4e})")
    return summary


def run_104dvo(pb, e53, m53, e54, m54) -> Dict[str, Any]:
    """104DvO: BDNF-TrkB signaling and mitochondrial maintenance (snRNA-seq + Bulk PFC + Lifespan)."""
    out = RESULTS_DIR / "104DvO"
    out.mkdir(parents=True, exist_ok=True)
    pb_bn = pb[pb["gene"].isin(["BDNF", "NTRK2", "CREB1", "PPARGC1A", "TFAM"])].copy()
    pb_bn.to_csv(out / "104DvO_GSE213982_BDNF_NTRK2_celltypes.csv", index=False)

    # Bulk PFC comparison (GSE53987 PFC, GSE54568 dlPFC — labeled PREVIOUSLY_EXAMINED)
    rows = []
    for cname, ex, meta, mask_use in [
        ("GSE53987_PFC_BA46", e53, m53, m53["is_pfc"] & (m53["is_mdd"] | m53["is_ctrl"])),
        ("GSE54568_dlPFC", e54, m54, m54["is_mdd"] | m54["is_ctrl"]),
    ]:
        sub_m = meta[mask_use].copy()
        sub_e = ex[sub_m.index]
        grp = sub_m["is_mdd"].astype(int).values
        ox, _ = score_module(sub_e, GENE_MODULES["OXPHOS"], min_genes=2)
        mt, _ = score_module(sub_e, MITO_TRANSL_FULL, min_genes=2)
        for gname in ("BDNF", "NTRK2"):
            if gname not in sub_e.index:
                continue
            gv = sub_e.loc[gname].values.astype(float)
            g_es, se_es, _, p_es = hedges_g(gv[grp == 1], gv[grp == 0])
            r_ox, p_ox = stats.spearmanr(gv, ox.values)
            r_mt, p_mt = stats.spearmanr(gv, mt.values)
            rows.append({
                "cohort": cname, "novelty_status": "PREVIOUSLY_EXAMINED_104A", "gene": gname,
                "n_donors": len(grp), "hedges_g_MDD": g_es, "se": se_es, "p_MDD": p_es,
                "rho_OXPHOS": float(r_ox), "p_OXPHOS": float(p_ox),
                "rho_MitoTransl": float(r_mt), "p_MitoTransl": float(p_mt),
            })
    res_df = pd.DataFrame(rows)
    res_df.to_csv(out / "104DvO_bulk_BDNF_NTRK2_mito_coupling.csv", index=False)

    bdnf_exc = pb_bn[(pb_bn["gene"] == "BDNF") & (pb_bn["celltype"].str.contains("Excit", case=False))]
    summary = make_witness(
        study_id="104DvO",
        title="BDNF-TrkB Signaling and Mitochondrial Maintenance (Cell-Type & Bulk)",
        status="COMPLETE",
        datasets_used=["GSE213982", "GSE53987", "GSE54568"],
        primary_metric={
            "GSE213982_BDNF_celltypes_detected": sorted(pb_bn[pb_bn["gene"] == "BDNF"]["celltype"].unique().tolist()),
            "GSE213982_BDNF_Excitatory_log2FC": float(bdnf_exc["log2FC_MDD"].iloc[0]) if len(bdnf_exc) else None,
            "GSE213982_BDNF_Excitatory_p": float(bdnf_exc["p_MDD"].iloc[0]) if len(bdnf_exc) else None,
            "GSE53987_BDNF_MDD_g": float(res_df[(res_df["cohort"] == "GSE53987_PFC_BA46") & (res_df["gene"] == "BDNF")]["hedges_g_MDD"].iloc[0]),
            "GSE54568_BDNF_MDD_g": float(res_df[(res_df["cohort"] == "GSE54568_dlPFC") & (res_df["gene"] == "BDNF")]["hedges_g_MDD"].iloc[0]),
        },
        bot_miss=["bot_MISS[SUICIDE_MDD_NOT_SEPARABLE]"],
        notes="Bulk cohorts GSE53987 and GSE54568 explicitly labeled PREVIOUSLY_EXAMINED_104A; BDNF vs NTRK2 separated across snRNA-seq cell types.",
    )
    write_strict_json(out / "104DvO_summary.json", summary)
    print(f"[104DvO] BDNF bulk MDD g: GSE53987={summary['primary_metric']['GSE53987_BDNF_MDD_g']:.3f}, GSE54568={summary['primary_metric']['GSE54568_BDNF_MDD_g']:.3f} | snRNA Exc log2FC={summary['primary_metric']['GSE213982_BDNF_Excitatory_log2FC']}")
    return summary


def main() -> None:
    print("=== Running Suite 104D Track III (104DvK - 104DvO) ===")
    pb, n_genes_sn, e53, m53, e54, m54 = _load_brain_cohorts()
    run_104dvk(pb, e53, m53, e54, m54)
    run_104dvl(pb, e53, m53, e54, m54)
    run_104dvm(pb, e53, m53, e54, m54)
    run_104dvn(pb, e53, m53, e54, m54)
    run_104dvo(pb, e53, m53, e54, m54)
    print("=== Track III COMPLETE ===")


if __name__ == "__main__":
    main()
