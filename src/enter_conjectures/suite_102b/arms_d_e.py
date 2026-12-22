"""Study 102B vNext — Arms 102BvD (v8.0) & 102BvE (v8.0):
Live Pan-Brain Psychiatric CGR Synapse Ledger & Robustness-Hardened Transcriptomic Benchmark.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .governance import (
    GOVERNANCE_FLAGS,
    bh_fdr,
    bot_miss,
    by_fdr,
    dump_strict_json,
    hedges_g,
    parse_geo_series_matrix,
)

CORE_6_MODULES = [
    "01_LTP_init",
    "02_TrkB_mTOR",
    "03_Actin_spine",
    "04_Adhesion_PSD",
    "05_Vesicles",
    "06_Astro_Glu_Redox",
]


def _camera_vif_module_z(
    expr_df: pd.DataFrame,
    case_ids: pd.Index,
    ctrl_ids: pd.Index,
    mod_genes: List[str],
) -> Dict[str, Any]:
    """CAMERA-style inter-gene correlation VIF-adjusted module Z-score on GEO cohort."""
    g_in = [g for g in mod_genes if g in expr_df.index]
    m = len(g_in)
    if m < 3 or len(case_ids) < 3 or len(ctrl_ids) < 3:
        return {"n_genes": m, "mean_t": None, "vif": None, "z_camera": None, "p_camera": None}
    sub = expr_df.loc[g_in]
    t_vals = []
    for g in g_in:
        a = sub.loc[g, case_ids].to_numpy(dtype=float)
        b = sub.loc[g, ctrl_ids].to_numpy(dtype=float)
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        if len(a) >= 2 and len(b) >= 2:
            t, _ = stats.ttest_ind(a, b, equal_var=False)
            if np.isfinite(t):
                t_vals.append(float(t))
    if len(t_vals) < 3:
        return {"n_genes": len(t_vals), "mean_t": None, "vif": None, "z_camera": None, "p_camera": None}
    # Residualize within groups to estimate mean pairwise inter-gene correlation rho_bar
    mat_c = sub[case_ids].to_numpy(dtype=float)
    mat_0 = sub[ctrl_ids].to_numpy(dtype=float)
    mat_c = mat_c - np.nanmean(mat_c, axis=1, keepdims=True)
    mat_0 = mat_0 - np.nanmean(mat_0, axis=1, keepdims=True)
    resid = np.hstack([mat_c, mat_0])
    # Replace remaining NaNs with 0 for correlation matrix estimation only
    resid = np.nan_to_num(resid, nan=0.0)
    corr = np.corrcoef(resid)
    iu = np.triu_indices(corr.shape[0], k=1)
    off = corr[iu]
    off = off[np.isfinite(off)]
    rho_bar = float(np.mean(off)) if len(off) else 0.0
    vif = max(1.0, 1.0 + (len(t_vals) - 1) * max(rho_bar, 0.0))
    mean_t = float(np.mean(t_vals))
    se_mean_t = math.sqrt(vif / len(t_vals))
    z_cam = mean_t / max(se_mean_t, 1e-12)
    p_cam = float(2.0 * stats.norm.sf(abs(z_cam)))
    return {
        "n_genes": len(t_vals),
        "mean_t": mean_t,
        "rho_bar": rho_bar,
        "vif": float(vif),
        "z_camera": float(z_cam),
        "p_camera": p_cam,
    }


def _score_der13_signed_z(der13_df: pd.DataFrame, disorder: str, mod_genes: Set[str], universe_n: int = 18000) -> Dict[str, Any]:
    """Signed hypergeometric enrichment Z-score (z_up - z_down) on PsychENCODE DER-13."""
    col = "Disorder.DGE_RegulationDirection"
    up_genes = set(der13_df[der13_df[col] == f"{disorder}.DGE_up"]["Gene_Name"].dropna().str.upper())
    dn_genes = set(der13_df[der13_df[col] == f"{disorder}.DGE_down"]["Gene_Name"].dropna().str.upper())
    k_up = len(mod_genes & up_genes)
    k_dn = len(mod_genes & dn_genes)
    n_mod = len(mod_genes)

    def _hyper_z(k: int, K: int) -> float:
        if K == 0 or n_mod == 0:
            return 0.0
        p = float(stats.hypergeom.sf(k - 1, universe_n, K, n_mod)) if k > 0 else 1.0
        p = min(max(p, 1e-300), 1.0 - 1e-15)
        return float(stats.norm.isf(p)) if k > (n_mod * K / universe_n) else 0.0

    z_up = _hyper_z(k_up, len(up_genes))
    z_dn = _hyper_z(k_dn, len(dn_genes))
    return {"k_up": k_up, "k_dn": k_dn, "z_up": z_up, "z_dn": z_dn, "z_signed": float(z_up - z_dn)}


# =============================================================================
# 102BvD v8.0 — Live Pan-Brain Psychiatric CGR Synapse Ledger
# =============================================================================
def run_102bvD_v8(
    cache_dir: Path,
    cgr_modules: Dict[str, List[str]],
    g53987: pd.DataFrame,
    m53987: pd.DataFrame,
    out_dir: Path,
) -> Dict[str, Any]:
    g18 = pd.read_csv(cache_dir / "Gandal2018_TableS1.csv")
    g18["SYM"] = g18["hgnc_symbol"].fillna(g18["external_gene_id"]).astype(str).str.upper()
    g18 = g18.drop_duplicates(subset=["SYM"], keep="first").set_index("SYM")

    der13 = pd.read_csv(cache_dir / "PsychENCODE_DER13_DEX_Genes.csv")

    # 1. Score all 6 CGR modules across Gandal 2018 (SCZ, BD, MDD, ASD, AAD), PsychENCODE DER-13 (SCZ, BD, ASD), & GSE53987 (BA46 + Hippocampus)
    ledger_rows: List[Dict[str, Any]] = []
    for mod in CORE_6_MODULES:
        mgenes = cgr_modules[mod]
        mset = set(mgenes)

        # Gandal 2018 competitive Z-scores (mean log2FC vs genome-wide background)
        g18_z = {}
        for dis in ["SCZ", "BD", "MDD", "ASD", "AAD"]:
            bcol = f"{dis}.beta_log2FC"
            if bcol not in g18.columns:
                continue
            bg = g18[bcol].dropna().to_numpy(dtype=float)
            sub = g18.loc[g18.index.isin(mset), bcol].dropna().to_numpy(dtype=float)
            if len(sub) >= 3:
                z = (float(np.mean(sub)) - float(np.mean(bg))) / (float(np.std(bg, ddof=1)) / math.sqrt(len(sub)))
                g18_z[dis] = float(z)
            else:
                g18_z[dis] = None
        g18_pan = float(np.mean([v for v in g18_z.values() if v is not None]))

        # PsychENCODE DER-13 signed hypergeometric Z (SCZ, BD, ASD)
        der_scz = _score_der13_signed_z(der13, "SCZ", mset)
        der_bd = _score_der13_signed_z(der13, "BD", mset)
        der_asd = _score_der13_signed_z(der13, "ASD", mset)
        der_pan = float(np.mean([der_scz["z_signed"], der_bd["z_signed"], der_asd["z_signed"]]))

        # GSE53987 CAMERA-VIF Z across BA46 PFC & Hippocampus (SCZ, BD, MDD)
        cam_scores = {}
        for reg in ["BA46_PFC", "Hippocampus"]:
            for dx in ["SCZ", "BD", "MDD"]:
                c_ids = m53987.index[(m53987["region"] == reg) & (m53987["dx_code"] == dx)]
                k_ids = m53987.index[(m53987["region"] == reg) & (m53987["dx_code"] == "CTRL")]
                res_c = _camera_vif_module_z(g53987, c_ids, k_ids, mgenes)
                cam_scores[f"{reg}_{dx}"] = res_c["z_camera"]
        gse_pfc_pan = float(np.mean([v for k, v in cam_scores.items() if k.startswith("BA46") and v is not None]))
        gse_hpc_pan = float(np.mean([v for k, v in cam_scores.items() if k.startswith("Hippocampus") and v is not None]))

        # Cross-cohort replication concordance (all 3 independent cohorts negative = synaptic downregulation)
        n_neg_cohorts = sum(1 for v in (g18_pan, der_pan, gse_pfc_pan) if v < 0)
        stouffer_meta = float((g18_pan + der_pan + gse_pfc_pan) / math.sqrt(3.0))
        p_meta = float(2.0 * stats.norm.sf(abs(stouffer_meta)))

        ledger_rows.append(
            {
                "module": mod,
                "n_genes": len(mgenes),
                "gandal_SCZ_z": g18_z.get("SCZ"),
                "gandal_BD_z": g18_z.get("BD"),
                "gandal_MDD_z": g18_z.get("MDD"),
                "gandal_ASD_z": g18_z.get("ASD"),
                "gandal_pan_z": g18_pan,
                "der13_SCZ_z": der_scz["z_signed"],
                "der13_BD_z": der_bd["z_signed"],
                "der13_ASD_z": der_asd["z_signed"],
                "der13_pan_z": der_pan,
                "gse53987_BA46_SCZ_camZ": cam_scores["BA46_PFC_SCZ"],
                "gse53987_BA46_BD_camZ": cam_scores["BA46_PFC_BD"],
                "gse53987_BA46_MDD_camZ": cam_scores["BA46_PFC_MDD"],
                "gse53987_BA46_pan_camZ": gse_pfc_pan,
                "gse53987_Hipp_pan_camZ": gse_hpc_pan,
                "n_cohorts_downregulated_of_3": n_neg_cohorts,
                "stouffer_3cohort_z": stouffer_meta,
                "p_3cohort": p_meta,
            }
        )

    df_d = pd.DataFrame(ledger_rows)
    df_d["q_bh_3cohort"] = bh_fdr(df_d["p_3cohort"].tolist())
    df_d = df_d.sort_values("stouffer_3cohort_z")
    df_d.to_csv(out_dir / "102BvD_v8_panbrain_synapse_ledger.csv", index=False)

    summary = {
        "arm": "102BvD",
        "version": "v8.0",
        "governance": GOVERNANCE_FLAGS,
        "cohorts_live": {
            "Gandal_2018_TableS1": int(len(g18)),
            "PsychENCODE_DER13_DEX_rows": int(len(der13)),
            "GSE53987_samples": int(len(m53987)),
        },
        "module_ledger": df_d.to_dict(orient="records"),
        "n_modules_3of3_downregulated": int((df_d["n_cohorts_downregulated_of_3"] == 3).sum()),
        "stage2_drive_archive_gates": {
            "sea_ad_10region_h5ad_pseudobulk": bot_miss("STAGE2_SEAAD_10REGION_S3_H5AD"),
            "ewce_full_transcriptome_background": bot_miss("STAGE2_SEAAD_EWCE_CACHE"),
        },
        "status": "PASS",
    }
    dump_strict_json(summary, out_dir / "102BvD_v8_summary.json")
    return summary


# =============================================================================
# 102BvE v8.0 — Live CGR Transcriptomic Benchmark (LINCS L1000 vs 3 Cortical Cohorts)
# =============================================================================
def _load_lincs_consensus(gmt_path: Path) -> Dict[str, Dict[str, Set[str]]]:
    """Parse LINCS_L1000_Chem_Pert_Consensus_Sigs.gmt into {drug_lower: {'up': set, 'down': set}}."""
    sigs: Dict[str, Dict[str, Set[str]]] = {}
    with gmt_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 3:
                continue
            label = parts[0].strip()
            genes = {g.strip().upper() for g in parts[2:] if g.strip()}
            if label.endswith(" Up"):
                drug = label[:-3].strip().lower()
                sigs.setdefault(drug, {"up": set(), "down": set()})["up"] |= genes
            elif label.endswith(" Down"):
                drug = label[:-5].strip().lower()
                sigs.setdefault(drug, {"up": set(), "down": set()})["down"] |= genes
    return sigs


def _signed_reversal_score(
    disease_vec: pd.Series,
    up_genes: Set[str],
    dn_genes: Set[str],
) -> Dict[str, Any]:
    """Calibrated Connectivity/Reversal score: mean(-disease_t on drug_UP) + mean(+disease_t on drug_DOWN).

    Positive score = drug reverses disease transcriptional signature (upregulates disease-down genes
    and downregulates disease-up genes). Also computes Welch t and exact top-3 driver genes.
    """
    up_in = [g for g in up_genes if g in disease_vec.index]
    dn_in = [g for g in dn_genes if g in disease_vec.index]
    if len(up_in) < 3 or len(dn_in) < 3:
        return {"n_up": len(up_in), "n_dn": len(dn_in), "rev_score": None, "t_stat": None, "p_val": None, "top3_drivers": []}
    v_up = disease_vec.loc[up_in].to_numpy(dtype=float)
    v_dn = disease_vec.loc[dn_in].to_numpy(dtype=float)
    # Reversal = mean(disease on drug_DOWN) - mean(disease on drug_UP)
    rev = float(np.mean(v_dn) - np.mean(v_up))
    t_stat, p_val = stats.ttest_ind(v_dn, v_up, equal_var=False)

    # Identify top-3 genes driving reversal (most negative disease_vec in drug_UP or most positive in drug_DOWN)
    contribs = [(g, -float(disease_vec.loc[g]), "UP_reverses_DN") for g in up_in] + [
        (g, float(disease_vec.loc[g]), "DN_reverses_UP") for g in dn_in
    ]
    contribs.sort(key=lambda x: x[1], reverse=True)
    top3 = [c[0] for c in contribs[:3]]

    # Exact LOO-3 (remove top-3 reversal drivers and recompute)
    up_loo3 = [g for g in up_in if g not in set(top3)]
    dn_loo3 = [g for g in dn_in if g not in set(top3)]
    rev_loo3 = float(np.mean(disease_vec.loc[dn_loo3]) - np.mean(disease_vec.loc[up_loo3])) if (len(up_loo3) >= 2 and len(dn_loo3) >= 2) else None

    return {
        "n_up": len(up_in),
        "n_dn": len(dn_in),
        "rev_score": rev,
        "rev_loo3": rev_loo3,
        "t_stat": float(t_stat) if np.isfinite(t_stat) else None,
        "p_val": float(p_val) if np.isfinite(p_val) else None,
        "top3_drivers": top3,
    }


def run_102bvE_v8(
    cache_dir: Path,
    cgr_modules: Dict[str, List[str]],
    g53987: pd.DataFrame,
    m53987: pd.DataFrame,
    gpl96_map: Dict[str, str],
    out_dir: Path,
) -> Dict[str, Any]:
    # 1. Build 3 independent cortical disease Z/t-vectors:
    #    (a) Discovery: Gandal 2018 pan-psychiatric cortical meta-log2FC (mean of SCZ, BD, MDD, ASD)
    g18 = pd.read_csv(cache_dir / "Gandal2018_TableS1.csv")
    g18["SYM"] = g18["hgnc_symbol"].fillna(g18["external_gene_id"]).astype(str).str.upper()
    g18 = g18.drop_duplicates(subset=["SYM"], keep="first").set_index("SYM")
    dis_cols = [c for c in ["SCZ.beta_log2FC", "BD.beta_log2FC", "MDD.beta_log2FC", "ASD.beta_log2FC"] if c in g18.columns]
    gandal_pan = g18[dis_cols].mean(axis=1).dropna()
    gandal_pan = (gandal_pan - gandal_pan.mean()) / gandal_pan.std(ddof=1)

    #    (b) Replication 1: GSE53987 BA46 PFC (SCZ + BD + MDD vs CTRL Welch t)
    ba46_case = m53987.index[(m53987["region"] == "BA46_PFC") & (m53987["dx_code"].isin(["SCZ", "BD", "MDD"]))]
    ba46_ctrl = m53987.index[(m53987["region"] == "BA46_PFC") & (m53987["dx_code"] == "CTRL")]
    t_53987 = {}
    for g in g53987.index:
        a = g53987.loc[g, ba46_case].to_numpy(dtype=float)
        b = g53987.loc[g, ba46_ctrl].to_numpy(dtype=float)
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        if len(a) >= 5 and len(b) >= 5:
            tv, _ = stats.ttest_ind(a, b, equal_var=False)
            if np.isfinite(tv):
                t_53987[g] = float(tv)
    vec_53987 = pd.Series(t_53987)

    #    (c) Replication 2: GSE12649 BA46 PFC (GPL96, n=102: BD + SCZ vs CTRL Welch t)
    g12649, m12649 = parse_geo_series_matrix(cache_dir / "GSE12649_matrix.txt.gz", gpl96_map, target_genes=None)
    # Identify disease status from c1 or title
    def _dx_12649(row) -> str:
        s = (str(row.get("c1", "")) + " " + str(row.get("title", ""))).lower()
        if "control" in s or "normal" in s:
            return "CTRL"
        if "bipolar" in s or "schizophrenia" in s:
            return "CASE"
        return "OTHER"

    m12649["grp"] = m12649.apply(_dx_12649, axis=1)
    c12649 = m12649.index[m12649["grp"] == "CASE"]
    k12649 = m12649.index[m12649["grp"] == "CTRL"]
    t_12649 = {}
    for g in g12649.index:
        a = g12649.loc[g, c12649].to_numpy(dtype=float)
        b = g12649.loc[g, k12649].to_numpy(dtype=float)
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        if len(a) >= 5 and len(b) >= 5:
            tv, _ = stats.ttest_ind(a, b, equal_var=False)
            if np.isfinite(tv):
                t_12649[g] = float(tv)
    vec_12649 = pd.Series(t_12649)

    # 2. Load Live LINCS L1000 Chemical Perturbation Consensus Signatures
    lincs = _load_lincs_consensus(cache_dir / "LINCS_L1000_Chem_Pert_Consensus_Sigs.gmt")

    panel = [
        ("Bupropion", "bupropion", "CGR_Core_CYP2D6i"),
        ("Piracetam", "piracetam", "CGR_Core"),
        ("Forskolin", "forskolin", "CGR_cAMP"),
        ("Fisetin", "fisetin", "CGR_Senolytic_TrkB"),
        ("Fluoxetine", "fluoxetine", "CYP2D6i_Comparator"),
        ("Paroxetine", "paroxetine", "CYP2D6i_Comparator"),
        ("Duloxetine", "duloxetine", "CYP2D6i_Comparator"),
        ("Quinidine", "quinidine", "CYP2D6i_Comparator"),
        ("Ketamine", "ketamine", "FDA_CNS_Benchmark"),
        ("Memantine", "memantine", "FDA_CNS_Benchmark"),
        ("Riluzole", "riluzole", "FDA_CNS_Benchmark"),
        ("Lamotrigine", "lamotrigine", "FDA_CNS_Benchmark"),
        ("Roflumilast", "roflumilast", "FDA_CNS_Benchmark"),
        ("Aripiprazole", "aripiprazole", "FDA_CNS_Benchmark"),
        ("Clozapine", "clozapine", "FDA_CNS_Benchmark"),
        ("Lithium-Chloride", "lithium-chloride", "FDA_CNS_Benchmark"),
    ]

    # Build background distribution of reversal scores across 500 random LINCS compounds for competitive null (p_comp)
    rng = np.random.default_rng(GOVERNANCE_FLAGS["SEED"])
    valid_bg_drugs = [k for k, v in lincs.items() if len(v["up"]) >= 20 and len(v["down"]) >= 20]
    bg_sample = rng.choice(valid_bg_drugs, size=min(500, len(valid_bg_drugs)), replace=False)
    bg_scores = {"gandal": [], "gse53987": [], "gse12649": []}
    for bd in bg_sample:
        s_g = _signed_reversal_score(gandal_pan, lincs[bd]["up"], lincs[bd]["down"])["rev_score"]
        s_5 = _signed_reversal_score(vec_53987, lincs[bd]["up"], lincs[bd]["down"])["rev_score"]
        s_1 = _signed_reversal_score(vec_12649, lincs[bd]["up"], lincs[bd]["down"])["rev_score"]
        if s_g is not None:
            bg_scores["gandal"].append(s_g)
        if s_5 is not None:
            bg_scores["gse53987"].append(s_5)
        if s_1 is not None:
            bg_scores["gse12649"].append(s_1)
    bg_arr = {k: np.array(v, dtype=float) for k, v in bg_scores.items()}

    # Evaluate each drug + CGR Consensus Stack (union of available CGR agents: Bupropion + Piracetam + Forskolin + Fisetin)
    cgr_stack_up: Set[str] = set()
    cgr_stack_dn: Set[str] = set()
    for dkey in ("bupropion", "piracetam", "forskolin", "fisetin"):
        if dkey in lincs:
            cgr_stack_up |= lincs[dkey]["up"]
            cgr_stack_dn |= lincs[dkey]["down"]
    lincs["__cgr_lincs_stack__"] = {"up": cgr_stack_up - cgr_stack_dn, "down": cgr_stack_dn - cgr_stack_up}
    panel_ext = [("CGR_LINCS_4Agent_Stack", "__cgr_lincs_stack__", "CGR_Stack")] + panel

    bench_rows: List[Dict[str, Any]] = []
    for label, key, grp_cat in panel_ext:
        if key not in lincs:
            continue
        up_s, dn_s = lincs[key]["up"], lincs[key]["down"]
        r_g = _signed_reversal_score(gandal_pan, up_s, dn_s)
        r_5 = _signed_reversal_score(vec_53987, up_s, dn_s)
        r_1 = _signed_reversal_score(vec_12649, up_s, dn_s)

        # Competitive empirical p-values against 500 random LINCS compounds
        def _pcomp(val, arr):
            if val is None or len(arr) == 0:
                return None
            return float((np.sum(arr >= val) + 1) / (len(arr) + 1))

        pc_g = _pcomp(r_g["rev_score"], bg_arr["gandal"])
        pc_5 = _pcomp(r_5["rev_score"], bg_arr["gse53987"])
        pc_1 = _pcomp(r_1["rev_score"], bg_arr["gse12649"])

        # Stouffer combined Z across the 3 independent cortical cohorts (competitive p-values)
        z_list = [float(stats.norm.isf(min(max(p, 1e-12), 1.0 - 1e-12))) for p in (pc_g, pc_5, pc_1) if p is not None]
        stouffer_z = float(np.sum(z_list) / math.sqrt(len(z_list))) if z_list else None
        stouffer_p = float(stats.norm.sf(stouffer_z)) if stouffer_z is not None else None
        n_pos = sum(1 for v in (r_g["rev_score"], r_5["rev_score"], r_1["rev_score"]) if v is not None and v > 0)

        bench_rows.append(
            {
                "agent": label,
                "category": grp_cat,
                "n_up_lincs": len(up_s),
                "n_dn_lincs": len(dn_s),
                "gandal_rev": r_g["rev_score"],
                "gandal_rev_loo3": r_g["rev_loo3"],
                "gandal_p_comp": pc_g,
                "gse53987_rev": r_5["rev_score"],
                "gse53987_p_comp": pc_5,
                "gse12649_rev": r_1["rev_score"],
                "gse12649_p_comp": pc_1,
                "cohorts_positive_of_3": n_pos,
                "stouffer_3cohort_comp_z": stouffer_z,
                "stouffer_3cohort_comp_p": stouffer_p,
                "top3_gandal_drivers": ",".join(r_g["top3_drivers"]),
            }
        )

    df_e = pd.DataFrame(bench_rows)
    df_e["q_bh_3cohort"] = bh_fdr(df_e["stouffer_3cohort_comp_p"].tolist())
    df_e["q_by_3cohort"] = by_fdr(df_e["stouffer_3cohort_comp_p"].tolist())
    df_e = df_e.sort_values("stouffer_3cohort_comp_z", ascending=False).reset_index(drop=True)
    df_e.to_csv(out_dir / "102BvE_v8_lincs_3cohort_benchmark.csv", index=False)

    # 3. 6-Module Synaptic Overlap Audit for CGR_LINCS_4Agent_Stack vs Gandal 2018
    mod_rev_rows = []
    for mod in CORE_6_MODULES:
        mset = set(cgr_modules[mod])
        g_in = [g for g in mset if g in gandal_pan.index]
        up_hit = sorted(mset & lincs["__cgr_lincs_stack__"]["up"])
        dn_hit = sorted(mset & lincs["__cgr_lincs_stack__"]["down"])
        mod_rev_rows.append(
            {
                "module": mod,
                "n_module_genes": len(mset),
                "mean_gandal_pan_z": float(gandal_pan.loc[g_in].mean()) if g_in else None,
                "n_cgr_lincs_up_hits": len(up_hit),
                "n_cgr_lincs_dn_hits": len(dn_hit),
                "up_hit_genes": ",".join(up_hit[:8]),
                "dn_hit_genes": ",".join(dn_hit[:8]),
            }
        )
    mod_rev_df = pd.DataFrame(mod_rev_rows)
    mod_rev_df.to_csv(out_dir / "102BvE_v8_6module_lincs_overlap.csv", index=False)

    summary = {
        "arm": "102BvE",
        "version": "v8.0",
        "governance": GOVERNANCE_FLAGS,
        "cohorts": {
            "Gandal_2018_genes": int(len(gandal_pan)),
            "GSE53987_BA46_genes": int(len(vec_53987)),
            "GSE12649_BA46_genes": int(len(vec_12649)),
            "GSE12649_samples": m12649["grp"].value_counts().to_dict(),
            "LINCS_L1000_total_compounds": int(len(lincs) - 1),
            "LINCS_competitive_null_n": int(len(bg_sample)),
        },
        "benchmark_leaderboard": df_e.to_dict(orient="records"),
        "cyp2d6i_head_to_head": df_e[df_e["category"].isin(["CGR_Core_CYP2D6i", "CYP2D6i_Comparator"])].to_dict(orient="records"),
        "six_module_lincs_overlap": mod_rev_rows,
        "missing_lincs_agents_explicit": {
            "dextromethorphan": bot_miss("NOT_IN_LINCS_CONSENSUS_GMT"),
            "acetylcysteine": bot_miss("NOT_IN_LINCS_CONSENSUS_GMT"),
            "citicoline_gse299277": bot_miss("STAGE2_GSE299277_SUPPL_RNASEQ"),
        },
        "status": "PASS",
    }
    dump_strict_json(summary, out_dir / "102BvE_v8_summary.json")
    return summary
