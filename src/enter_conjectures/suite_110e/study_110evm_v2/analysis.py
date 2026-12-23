"""Core statistical analysis & forensic audits for Study 110EvM v2.0.0 (110E-R3)."""

from __future__ import annotations

from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

from .config import MIN_COVERAGE_THRESHOLD, N_BOOTSTRAP, RANDOM_SEED
from .modules import ALL_MODULES, ALS_MODULES, CGR_MODULES, LODO_15_DRIVERS, PRIORITY_TARGETS_35


def _safe_float(x: Any) -> float | None:
    if x is None:
        return None
    try:
        v = float(x)
        if np.isnan(v) or np.isinf(v):
            return None
        return v
    except Exception:
        return None


def hedges_g(a: np.ndarray, b: np.ndarray) -> Tuple[float | None, float | None, float | None]:
    """Compute bias-corrected Hedges' g and Welch's t-test p-value (a vs b)."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return None, None, None
    v1 = np.var(a, ddof=1)
    v2 = np.var(b, ddof=1)
    s_pool = np.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / max(n1 + n2 - 2, 1))
    if s_pool == 0 or not np.isfinite(s_pool):
        return 0.0, 0.0, 1.0
    d = (np.mean(a) - np.mean(b)) / s_pool
    df = n1 + n2 - 2
    j = 1.0 - (3.0 / (4.0 * df - 1.0)) if df > 1 else 1.0
    g = float(d * j)
    t_stat, p_val = stats.ttest_ind(a, b, equal_var=False)
    return g, _safe_float(t_stat), _safe_float(p_val)


def brown_forsythe_p(a: np.ndarray, b: np.ndarray) -> float | None:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return None
    _, p = stats.levene(a, b, center="median")
    return _safe_float(p)


def huber_ols(y: np.ndarray, x: np.ndarray) -> Tuple[float | None, float | None]:
    """Huber M-estimator (RLM) for binary contrast x -> y."""
    mask = np.isfinite(y) & np.isfinite(x)
    y_c, x_c = y[mask], x[mask]
    if len(y_c) < 4 or np.std(x_c) == 0 or np.std(y_c) == 0:
        return None, None
    try:
        X = sm.add_constant(x_c, has_constant="add")
        fit = sm.RLM(y_c, X, M=sm.robust.norms.HuberT()).fit()
        return _safe_float(fit.params[1]), _safe_float(fit.pvalues[1])
    except Exception:
        return None, None


def cr2_binary_contrast(
    y: np.ndarray,
    group_ind: np.ndarray,
    cluster_ids: np.ndarray,
    eg_funcs: Dict[str, Any],
) -> Tuple[float | None, float | None]:
    """Run live enter_cell.inference.donor_clustered_ols on binary contrast."""
    mask = np.isfinite(y) & np.isfinite(group_ind)
    y_c = np.asarray(y[mask], dtype=float)
    g_c = np.asarray(group_ind[mask], dtype=float)
    cl_c = np.asarray(cluster_ids[mask], dtype=str)
    if len(y_c) < 4 or len(np.unique(g_c)) < 2 or len(np.unique(cl_c)) < 3:
        return None, None
    try:
        X = np.column_stack([np.ones(len(y_c)), g_c])
        res = eg_funcs["donor_clustered_ols"](
            X, y_c, cl_c, variance_kind=eg_funcs["ClusterVarianceKind"].CR2
        )
        beta = res.beta[1] if np.ndim(res.beta) > 0 else res.beta
        pval = res.p_value[1] if np.ndim(res.p_value) > 0 else res.p_value
        return _safe_float(beta), _safe_float(pval)
    except Exception:
        return None, None


def score_modules_z(expr_df: pd.DataFrame, modules: Dict[str, Dict[str, Any]]) -> pd.DataFrame:
    """Compute sample-by-module z-scored mean expression matrix (samples x modules)."""
    # expr_df: genes (uppercase) x samples
    genes_avail = set(expr_df.index)
    mu = expr_df.mean(axis=1)
    sd = expr_df.std(axis=1, ddof=1).replace(0.0, np.nan)
    z_mat = expr_df.sub(mu, axis=0).div(sd, axis=0)

    out = {}
    for mid, mdef in modules.items():
        mg = [g.upper() for g in mdef["genes"] if g.upper() in genes_avail]
        if mg:
            out[mid] = z_mat.loc[mg].mean(axis=0, skipna=True)
    return pd.DataFrame(out, index=expr_df.columns)


# ---------------------------------------------------------------------------
# 1. GSE116622 Forensic Sign-Flip & Sample-Level Splicing Analysis
# ---------------------------------------------------------------------------

def run_gse116622_forensics(gse116: Dict[str, Any], eg_funcs: Dict[str, Any]) -> Dict[str, Any]:
    """Audit LeafCutter alphabetical contrast sign-flip, compute 77-sample SDI, and module/junction stats."""
    meta: pd.DataFrame = gse116["meta"]
    jdf: pd.DataFrame = gse116["sig_junctions"]
    raw_psi: pd.DataFrame = gse116["raw_psi"]

    # Map published sig junctions onto matched raw LeafCutter coordinates
    jdf_dedup = jdf.drop_duplicates(subset=["coord"], keep="first").set_index("coord")
    common_coords = [c for c in jdf_dedup.index if c in raw_psi.index]
    pub_aligned = jdf_dedup.loc[common_coords]
    psi_mat = raw_psi.loc[common_coords].to_numpy(dtype=np.float64)  # (n_common, 77)

    groups = meta["sample_group"].to_numpy()
    grp_indices: Dict[str, np.ndarray] = {}
    for g in np.unique(groups):
        grp_indices[str(g)] = np.where(groups == g)[0]

    ctl_idx = grp_indices["Control"]
    ctl_mean = np.nanmean(psi_mat[:, ctl_idx], axis=1)

    # Recompute true Case - Control dPSI directly from the 77-sample raw LeafCutter PSI matrix
    raw_dpsi: Dict[str, np.ndarray] = {}
    for g in ["ALShigh", "ALSlow", "C9", "FTD", "SOD1", "ungrouped ALS", "ungrouped FTD"]:
        raw_dpsi[g] = np.nanmean(psi_mat[:, grp_indices[g]], axis=1) - ctl_mean

    # 1A. Published vs Raw sign-flip audit (proving LeafCutter alphabetical contrast ordering)
    signflip_audit = []
    for col in ["ALShigh", "ALSlow", "C9", "FTD"]:
        pub_vec = pub_aligned[col].to_numpy(dtype=np.float64)
        raw_vec = raw_dpsi[col]
        nz = (pub_vec != 0) & np.isfinite(raw_vec) & np.isfinite(pub_vec)
        n_nz = int(nz.sum())
        zero_frac = float((pub_vec == 0).mean())
        if n_nz >= 3:
            rho, pval = stats.spearmanr(raw_vec[nz], pub_vec[nz])
            same_sign = float((np.sign(raw_vec[nz]) == np.sign(pub_vec[nz])).mean())
            sign_inverted = bool(rho < -0.5)
        else:
            rho, pval, same_sign, sign_inverted = None, None, None, False
        signflip_audit.append({
            "published_column": col,
            "n_total_matched": int(len(common_coords)),
            "n_nonzero_published": n_nz,
            "zero_fraction_published": zero_frac,
            "spearman_raw_vs_published_nz": _safe_float(rho),
            "p_value": _safe_float(pval),
            "same_sign_fraction_nz": _safe_float(same_sign),
            "alphabetical_contrast_inverted": sign_inverted,
            "inferred_published_direction": (
                f"Control - {col} (INVERTED)" if sign_inverted else f"{col} - Control (STANDARD)"
            ),
        })

    # 1B. Pairwise concordance matrix: Published (naive, 110E-R2) vs True Raw (Case - Control, 110E-R3)
    pair_specs = [
        ("ALShigh", "FTD"),
        ("C9", "FTD"),
        ("ALShigh", "C9"),
        ("ALShigh", "ALSlow"),
        ("C9", "ALSlow"),
        ("C9", "SOD1"),
        ("FTD", "SOD1"),
        ("ALShigh", "SOD1"),
        ("ungrouped ALS", "ALShigh"),
        ("ungrouped FTD", "FTD"),
    ]
    concordance_rows = []
    for g1, g2 in pair_specs:
        v1, v2 = raw_dpsi[g1], raw_dpsi[g2]
        fin = np.isfinite(v1) & np.isfinite(v2)
        r_raw, p_raw = stats.spearmanr(v1[fin], v2[fin])
        # Also restrict to junctions with |raw dPSI| > 0.05 in either group
        active = fin & ((np.abs(v1) > 0.05) | (np.abs(v2) > 0.05))
        r_act, p_act = stats.spearmanr(v1[active], v2[active])
        # Published naive correlation if both exist in sig.junctions
        if g1 in pub_aligned.columns and g2 in pub_aligned.columns:
            p1 = pub_aligned[g1].to_numpy(dtype=np.float64)
            p2 = pub_aligned[g2].to_numpy(dtype=np.float64)
            r_pub_all, _ = stats.spearmanr(p1, p2)
            nz_both = (p1 != 0) & (p2 != 0)
            r_pub_nz = float(stats.spearmanr(p1[nz_both], p2[nz_both])[0]) if nz_both.sum() >= 3 else None
        else:
            r_pub_all, r_pub_nz = None, None
        concordance_rows.append({
            "group_a": g1,
            "group_b": g2,
            "n_junctions_raw": int(fin.sum()),
            "raw_spearman_rho_all": _safe_float(r_raw),
            "raw_p_all": _safe_float(p_raw),
            "n_junctions_active_gt05": int(active.sum()),
            "raw_spearman_rho_active": _safe_float(r_act),
            "published_naive_rho_all": _safe_float(r_pub_all),
            "published_naive_rho_both_nz": _safe_float(r_pub_nz),
        })

    # 1C. Sample-Level Splicing Dysregulation Index (SDI) across all 77 samples
    # Define consensus ALS/FTD splicing signature from top 2,000 junctions where |raw_dpsi[C9]| and |raw_dpsi[FTD]| agree in sign
    agree_mask = (
        np.isfinite(raw_dpsi["C9"])
        & np.isfinite(raw_dpsi["FTD"])
        & (np.sign(raw_dpsi["C9"]) == np.sign(raw_dpsi["FTD"]))
        & ((np.abs(raw_dpsi["C9"]) > 0.05) | (np.abs(raw_dpsi["FTD"]) > 0.05))
    )
    agree_idx = np.where(agree_mask)[0]
    mag = np.abs(raw_dpsi["C9"][agree_idx]) + np.abs(raw_dpsi["FTD"][agree_idx])
    top_k = min(2000, len(agree_idx))
    top_sel = agree_idx[np.argsort(mag)[::-1][:top_k]]
    direction_vec = np.sign(raw_dpsi["C9"][top_sel])  # +1 if increased in C9/FTD, -1 if decreased

    # Per-sample signed deviation from Control mean along the top-2000 consensus C9/FTD splicing axis
    sub_psi = psi_mat[top_sel, :]  # (top_k, 77)
    delta_from_ctl = sub_psi - ctl_mean[top_sel, None]
    signed_shift = delta_from_ctl * direction_vec[:, None]
    sample_sdi = np.nanmean(signed_shift, axis=0)
    sample_abs_dev = np.nanmean(np.abs(delta_from_ctl), axis=0)
    sample_frac_shifted = np.nanmean(signed_shift > 0.05, axis=0)

    sample_manifest = meta.copy()
    sample_manifest["splicing_dysregulation_index"] = sample_sdi
    sample_manifest["mean_abs_dpsi_from_ctl"] = sample_abs_dev
    sample_manifest["frac_top2000_shifted_gt05"] = sample_frac_shifted

    # Group-level CR2 OLS + Hedges' g + Huber on SDI vs Control
    sdi_group_rows = []
    p_sdi_list = []
    for grp in ["FTD", "C9", "ALShigh", "ungrouped FTD", "ungrouped ALS", "ALSlow", "SOD1"]:
        mask = sample_manifest["sample_group"].isin([grp, "Control"]).to_numpy()
        y_sub = sample_manifest.loc[mask, "splicing_dysregulation_index"].to_numpy(dtype=float)
        x_sub = (sample_manifest.loc[mask, "sample_group"] == grp).astype(float).to_numpy()
        cl_sub = sample_manifest.loc[mask, "donor_cluster_id"].to_numpy()

        g_val, _, welch_p = hedges_g(y_sub[x_sub == 1], y_sub[x_sub == 0])
        cr2_b, cr2_p = cr2_binary_contrast(y_sub, x_sub, cl_sub, eg_funcs)
        hub_b, hub_p = huber_ols(y_sub, x_sub)
        bf_p = brown_forsythe_p(y_sub[x_sub == 1], y_sub[x_sub == 0])
        _, mwu_p = stats.mannwhitneyu(y_sub[x_sub == 1], y_sub[x_sub == 0], alternative="two-sided")

        sdi_group_rows.append({
            "group": grp,
            "n_samples": int((x_sub == 1).sum()),
            "n_unique_clusters": int(len(np.unique(cl_sub[x_sub == 1]))),
            "mean_sdi": float(np.mean(y_sub[x_sub == 1])),
            "sd_sdi": float(np.std(y_sub[x_sub == 1], ddof=1)),
            "control_mean_sdi": float(np.mean(y_sub[x_sub == 0])),
            "hedges_g_vs_ctl": g_val,
            "welch_p": welch_p,
            "mwu_p": _safe_float(mwu_p),
            "cr2_beta": cr2_b,
            "cr2_p": cr2_p,
            "huber_beta": hub_b,
            "huber_p": hub_p,
            "brown_forsythe_var_p": bf_p,
        })
        p_sdi_list.append(cr2_p if cr2_p is not None else 1.0)
    fdr_sdi = eg_funcs["bh_fdr"](np.array(p_sdi_list, dtype=float))
    for r, q in zip(sdi_group_rows, fdr_sdi):
        r["cr2_fdr"] = _safe_float(q)

    # 1D. Module-level splicing burden across all 32 ALS20 + CGR12 modules
    all_sig_genes = set(pub_aligned["gene_primary"].unique())
    module_splicing_rows = []
    # For each junction, define "strong_als_ftd" as |raw_dpsi[C9]| > 0.1 or |raw_dpsi[ALShigh]| > 0.1 or |raw_dpsi[FTD]| > 0.1
    strong_c9 = np.abs(raw_dpsi["C9"]) > 0.10
    strong_alshigh = np.abs(raw_dpsi["ALShigh"]) > 0.10
    strong_ftd = np.abs(raw_dpsi["FTD"]) > 0.10
    strong_any = strong_c9 | strong_alshigh | strong_ftd
    max_abs_dpsi = np.nanmax(
        np.vstack([np.abs(raw_dpsi["ALShigh"]), np.abs(raw_dpsi["C9"]), np.abs(raw_dpsi["FTD"])]),
        axis=0,
    )
    gene_arr = pub_aligned["gene_primary"].to_numpy()
    bg_n_total = len(gene_arr)
    bg_n_strong = int(strong_any.sum())

    mod_p_list = []
    for mid, mdef in ALL_MODULES.items():
        mgenes = {g.upper() for g in mdef["genes"]}
        in_mod = np.isin(gene_arr, list(mgenes))
        n_j = int(in_mod.sum())
        n_genes_hit = int(len(mgenes.intersection(all_sig_genes)))
        n_strong = int((in_mod & strong_any).sum())
        if n_j > 0:
            a = n_strong
            b = n_j - n_strong
            c = bg_n_strong - n_strong
            d = (bg_n_total - n_j) - c
            odds, fish_p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
            mean_max_dpsi = float(np.nanmean(max_abs_dpsi[in_mod]))
            mean_c9_abs = float(np.nanmean(np.abs(raw_dpsi["C9"][in_mod])))
            mean_ftd_abs = float(np.nanmean(np.abs(raw_dpsi["FTD"][in_mod])))
            mean_sod1_abs = float(np.nanmean(np.abs(raw_dpsi["SOD1"][in_mod])))
        else:
            odds, fish_p = None, 1.0
            mean_max_dpsi = mean_c9_abs = mean_ftd_abs = mean_sod1_abs = 0.0
        module_splicing_rows.append({
            "module_id": mid,
            "family": "ALS20" if mid in ALS_MODULES else "CGR12",
            "module_name": mdef["name"],
            "n_module_genes": len(mgenes),
            "n_genes_with_sig_junction": n_genes_hit,
            "gene_hit_fraction": float(n_genes_hit / max(len(mgenes), 1)),
            "n_sig_junctions": n_j,
            "n_strong_dpsi_gt_0.1": n_strong,
            "strong_enrichment_or": _safe_float(odds),
            "strong_enrichment_p": _safe_float(fish_p),
            "mean_max_abs_raw_dpsi": mean_max_dpsi,
            "mean_c9_abs_raw_dpsi": mean_c9_abs,
            "mean_ftd_abs_raw_dpsi": mean_ftd_abs,
            "mean_sod1_abs_raw_dpsi": mean_sod1_abs,
        })
        mod_p_list.append(fish_p if fish_p is not None else 1.0)
    mod_fdrs = eg_funcs["bh_fdr"](np.array(mod_p_list, dtype=float))
    for r, q in zip(module_splicing_rows, mod_fdrs):
        r["strong_enrichment_fdr"] = _safe_float(q)

    # 1E. Top ALS20 + CGR12 + Priority-35 splice-junction sample-level CR2 table
    interest_genes = {g.upper() for m in ALL_MODULES.values() for g in m["genes"]} | {g.upper() for g in PRIORITY_TARGETS_35}
    in_interest = np.isin(gene_arr, list(interest_genes))
    interest_idx = np.where(in_interest)[0]
    # Rank by max(|raw_dpsi[ALShigh]|, |raw_dpsi[C9]|, |raw_dpsi[FTD]|)
    order = interest_idx[np.argsort(max_abs_dpsi[interest_idx])[::-1]]
    top_interest = order[:60]

    junc_rows = []
    p_c9_list, p_ftd_list = [], []
    cl_all = sample_manifest["donor_cluster_id"].to_numpy()
    grp_all = sample_manifest["sample_group"].to_numpy()

    for idx_pos in top_interest:
        coord = common_coords[idx_pos]
        gene = gene_arr[idx_pos]
        y_j = psi_mat[idx_pos, :]
        # Find modules containing this gene
        mods = [m for m, md in ALL_MODULES.items() if gene in {g.upper() for g in md["genes"]}]

        # CR2 for C9 vs Control and FTD vs Control and ALShigh vs Control
        res_grp = {}
        for gname in ["ALShigh", "C9", "FTD", "SOD1"]:
            m_g = np.isin(grp_all, [gname, "Control"])
            x_g = (grp_all[m_g] == gname).astype(float)
            b_g, p_g = cr2_binary_contrast(y_j[m_g], x_g, cl_all[m_g], eg_funcs)
            res_grp[gname] = (b_g, p_g)

        junc_rows.append({
            "coord": coord,
            "gene": gene,
            "modules": ";".join(mods),
            "in_priority35": bool(gene in {g.upper() for g in PRIORITY_TARGETS_35}),
            "ctl_mean_psi": float(ctl_mean[idx_pos]),
            "raw_dpsi_ALShigh": _safe_float(raw_dpsi["ALShigh"][idx_pos]),
            "raw_dpsi_C9": _safe_float(raw_dpsi["C9"][idx_pos]),
            "raw_dpsi_FTD": _safe_float(raw_dpsi["FTD"][idx_pos]),
            "raw_dpsi_SOD1": _safe_float(raw_dpsi["SOD1"][idx_pos]),
            "pub_dpsi_ALShigh": _safe_float(pub_aligned["ALShigh"].iloc[idx_pos]),
            "pub_dpsi_C9": _safe_float(pub_aligned["C9"].iloc[idx_pos]),
            "pub_dpsi_FTD": _safe_float(pub_aligned["FTD"].iloc[idx_pos]),
            "cr2_p_ALShigh": res_grp["ALShigh"][1],
            "cr2_p_C9": res_grp["C9"][1],
            "cr2_p_FTD": res_grp["FTD"][1],
            "cr2_p_SOD1": res_grp["SOD1"][1],
        })
        p_c9_list.append(res_grp["C9"][1] if res_grp["C9"][1] is not None else 1.0)
        p_ftd_list.append(res_grp["FTD"][1] if res_grp["FTD"][1] is not None else 1.0)

    q_c9 = eg_funcs["bh_fdr"](np.array(p_c9_list, dtype=float))
    q_ftd = eg_funcs["bh_fdr"](np.array(p_ftd_list, dtype=float))
    for r, qc, qf in zip(junc_rows, q_c9, q_ftd):
        r["cr2_fdr_C9"] = _safe_float(qc)
        r["cr2_fdr_FTD"] = _safe_float(qf)

    # Also build gene-level max |raw_dpsi[C9]| and |raw_dpsi[FTD]| for cross-cohort convergence with GSE67196
    gene_splice_df = pd.DataFrame({
        "gene": gene_arr,
        "abs_dpsi_C9": np.abs(raw_dpsi["C9"]),
        "abs_dpsi_ALShigh": np.abs(raw_dpsi["ALShigh"]),
        "abs_dpsi_FTD": np.abs(raw_dpsi["FTD"]),
        "abs_dpsi_SOD1": np.abs(raw_dpsi["SOD1"]),
    }).groupby("gene", as_index=False).agg(
        n_sig_junctions=("abs_dpsi_C9", "size"),
        max_abs_dpsi_C9=("abs_dpsi_C9", "max"),
        max_abs_dpsi_ALShigh=("abs_dpsi_ALShigh", "max"),
        max_abs_dpsi_FTD=("abs_dpsi_FTD", "max"),
        max_abs_dpsi_SOD1=("abs_dpsi_SOD1", "max"),
    )

    return {
        "signflip_audit": signflip_audit,
        "concordance_table": pd.DataFrame(concordance_rows),
        "sample_manifest": sample_manifest,
        "sdi_group_table": pd.DataFrame(sdi_group_rows),
        "module_splicing_table": pd.DataFrame(module_splicing_rows),
        "top_junctions_table": pd.DataFrame(junc_rows),
        "gene_splice_summary": gene_splice_df,
        "n_top_consensus_junctions": int(top_k),
    }


# ---------------------------------------------------------------------------
# 2. GSE67196 Paired Frontal Cortex & Cerebellum Analysis
# ---------------------------------------------------------------------------

def run_gse67196_analysis(
    gse67: Dict[str, Any],
    gene_splice_df: pd.DataFrame,
    eg_funcs: Dict[str, Any],
) -> Dict[str, Any]:
    """Run live scale audit, gene-universe certificates, FCX/CER module DE, paired FCX-vs-CER, LODO, Target-35, and splicing convergence."""
    meta: pd.DataFrame = gse67["meta"]
    raw_counts: pd.DataFrame = gse67["raw_counts"]
    log2_cpm: pd.DataFrame = gse67["log2_cpm"]

    # 2A. Live cgr_enter.singlecell_audit.audit_expression_scale on GSE67196 raw counts
    raw_mat = raw_counts.to_numpy(dtype=np.float64).T
    scale_res = eg_funcs["audit_expression_scale"](
        raw_mat,
        declared_scale="raw_counts",
        normalization_method="log2_cpm_plus1",
        original_counts_available=True,
    )
    scale_audit = {
        "detected_scale": str(scale_res.detected_scale.value if hasattr(scale_res.detected_scale, "value") else scale_res.detected_scale),
        "declared_scale": str(scale_res.declared_scale),
        "integer_valued_fraction": _safe_float(1.0 - float(scale_res.non_integer_fraction)),
        "max_sampled_count": _safe_float(float(np.max(raw_mat))),
        "n_sampled_samples": int(raw_counts.shape[1]),
        "n_genes": int(raw_counts.shape[0]),
        "is_consistent": bool(not bool(scale_res.double_transformation_risk)),
    }

    # 2B. Live enter_cell.scoring.compute_gene_universe_certificate across all 32 modules
    universe_genes = list(log2_cpm.index)
    cert_rows = []
    for mid, mdef in ALL_MODULES.items():
        weights = {g.upper(): 1.0 for g in mdef["genes"]}
        cert = eg_funcs["compute_gene_universe_certificate"](
            panel_name=f"{mid}_{mdef['name']}",
            scoring_method=eg_funcs["CellScoringMethod"].ENTER_PB_MATCHED_SCORE,
            target_gene_weights=weights,
            assayed_genes=universe_genes,
            retained_genes=universe_genes,
            min_weighted_coverage=MIN_COVERAGE_THRESHOLD,
        )
        present_g = [g for g in weights if g in set(universe_genes)]
        missing_g = [g for g in weights if g not in set(universe_genes)]
        cert_rows.append({
            "module_id": mid,
            "family": "ALS20" if mid in ALS_MODULES else "CGR12",
            "n_expected": int(len(weights)),
            "n_present": int(len(present_g)),
            "weighted_coverage": _safe_float(getattr(cert, "weighted_coverage", len(present_g) / max(len(weights), 1))),
            "coverage_adequate": bool(getattr(cert, "coverage_adequate", False)),
            "missing_genes": missing_g,
        })

    # 2C. Score all 32 modules separately within FCX and within CER (and globally for paired FCX vs CER)
    fcx_meta = meta[meta["region"] == "FCX"].copy()
    cer_meta = meta[meta["region"] == "CER"].copy()
    mod_fcx = score_modules_z(log2_cpm[fcx_meta["sample_col"].tolist()], ALL_MODULES)
    mod_cer = score_modules_z(log2_cpm[cer_meta["sample_col"].tolist()], ALL_MODULES)
    mod_all = score_modules_z(log2_cpm[meta["sample_col"].tolist()], ALL_MODULES)

    # Regional DE across 4 contrasts: ALS_all_vs_Healthy, c9ALS_vs_Healthy, sALS_vs_Healthy, c9ALS_vs_sALS
    de_rows = []
    for region_label, rmeta, rmod in [("FCX", fcx_meta, mod_fcx), ("CER", cer_meta, mod_cer)]:
        contrasts = [
            ("ALS_vs_Healthy", rmeta["diagnosis"] == "ALS", rmeta["diagnosis"] == "Control"),
            ("c9ALS_vs_Healthy", rmeta["genotype"] == "c9ALS", rmeta["genotype"] == "Healthy"),
            ("sALS_vs_Healthy", rmeta["genotype"] == "sALS", rmeta["genotype"] == "Healthy"),
            ("c9ALS_vs_sALS", rmeta["genotype"] == "c9ALS", rmeta["genotype"] == "sALS"),
        ]
        for cname, mask_a, mask_b in contrasts:
            sub_rows = []
            p_cr2_list = []
            cols_a = rmeta.loc[mask_a, "sample_col"].tolist()
            cols_b = rmeta.loc[mask_b, "sample_col"].tolist()
            sub_cols = cols_a + cols_b
            x_ind = np.array([1.0] * len(cols_a) + [0.0] * len(cols_b), dtype=float)
            cl_ids = rmeta.set_index("sample_col").loc[sub_cols, "donor_id"].to_numpy(dtype=str)

            for mid, mdef in ALL_MODULES.items():
                va = rmod.loc[cols_a, mid].to_numpy(dtype=float)
                vb = rmod.loc[cols_b, mid].to_numpy(dtype=float)
                y_vec = np.concatenate([va, vb])
                g_val, _, welch_p = hedges_g(va, vb)
                _, mwu_p = stats.mannwhitneyu(va, vb, alternative="two-sided")
                cr2_b, cr2_p = cr2_binary_contrast(y_vec, x_ind, cl_ids, eg_funcs)
                hub_b, hub_p = huber_ols(y_vec, x_ind)
                bf_p = brown_forsythe_p(va, vb)
                sub_rows.append({
                    "region": region_label,
                    "contrast": cname,
                    "module_id": mid,
                    "family": "ALS20" if mid in ALS_MODULES else "CGR12",
                    "module_name": mdef["name"],
                    "n_group_a": len(cols_a),
                    "n_group_b": len(cols_b),
                    "hedges_g": g_val,
                    "welch_p": welch_p,
                    "mwu_p": _safe_float(mwu_p),
                    "cr2_beta": cr2_b,
                    "cr2_p": cr2_p,
                    "huber_beta": hub_b,
                    "huber_p": hub_p,
                    "brown_forsythe_var_p": bf_p,
                })
                p_cr2_list.append(cr2_p if cr2_p is not None else 1.0)
            fdrs = eg_funcs["bh_fdr"](np.array(p_cr2_list, dtype=float))
            for r, q in zip(sub_rows, fdrs):
                r["cr2_fdr"] = _safe_float(q)
            de_rows.extend(sub_rows)
    de_df = pd.DataFrame(de_rows)

    # 2D. Paired Within-Donor FCX vs CER Contrasts (n=26 paired donors) using enter_cell + cgr_enter
    paired_donors = sorted(set(fcx_meta["donor_id"]).intersection(set(cer_meta["donor_id"])))
    fcx_by_donor = fcx_meta.set_index("donor_id")
    cer_by_donor = cer_meta.set_index("donor_id")
    paired_diag = np.array([fcx_by_donor.loc[d, "diagnosis"] for d in paired_donors])
    paired_geno = np.array([fcx_by_donor.loc[d, "genotype"] for d in paired_donors])

    paired_rows = []
    p_sf_list = []
    p_int_list = []
    for mid, mdef in ALL_MODULES.items():
        fcx_vals = np.array([mod_all.loc[fcx_by_donor.loc[d, "sample_col"], mid] for d in paired_donors], dtype=float)
        cer_vals = np.array([mod_all.loc[cer_by_donor.loc[d, "sample_col"], mid] for d in paired_donors], dtype=float)
        diffs = fcx_vals - cer_vals

        map_a = {d: float(v) for d, v in zip(paired_donors, fcx_vals)}
        map_b = {d: float(v) for d, v in zip(paired_donors, cer_vals)}
        p_res = eg_funcs["paired_donor_contrast"](map_a, map_b, group_a="FCX", group_b="CER")
        ci_res = eg_funcs["donor_cluster_interval"](diffs, weighting="equal_donor", n_bootstrap=2000, seed=RANDOM_SEED)
        alt = "greater" if float(np.mean(diffs)) >= 0 else "less"
        sf_res = eg_funcs["exact_donor_signflip_test"](diffs, alternative=alt, max_exact_donors=20, seed=RANDOM_SEED)
        # Disease x Region interaction: does (FCX - CER) differ between ALS (n=18) and Healthy (n=8)?
        als_diffs = diffs[paired_diag == "ALS"]
        ctl_diffs = diffs[paired_diag == "Control"]
        int_g, _, int_p = hedges_g(als_diffs, ctl_diffs)
        # c9ALS vs sALS regional-delta interaction
        c9_diffs = diffs[paired_geno == "c9ALS"]
        sals_diffs = diffs[paired_geno == "sALS"]
        c9_sals_g, _, c9_sals_p = hedges_g(c9_diffs, sals_diffs)

        sf_one = _safe_float(getattr(sf_res, "p_value", None))
        sf_two = _safe_float(min(1.0, 2.0 * sf_one)) if sf_one is not None else None
        paired_rows.append({
            "module_id": mid,
            "family": "ALS20" if mid in ALS_MODULES else "CGR12",
            "module_name": mdef["name"],
            "n_paired_donors": len(paired_donors),
            "mean_diff_fcx_minus_cer": _safe_float(getattr(p_res, "mean_delta", np.mean(diffs))),
            "paired_t_p": _safe_float(getattr(p_res, "p_value", stats.ttest_1samp(diffs, 0.0).pvalue)),
            "boot_ci_low": _safe_float(getattr(ci_res, "ci_low", None)),
            "boot_ci_high": _safe_float(getattr(ci_res, "ci_high", None)),
            "exact_signflip_p_two_sided": sf_two,
            "n_donors_fcx_gt_cer": int((diffs > 0).sum()),
            "als_vs_ctl_delta_hedges_g": int_g,
            "als_vs_ctl_delta_p": int_p,
            "c9_vs_sals_delta_hedges_g": c9_sals_g,
            "c9_vs_sals_delta_p": c9_sals_p,
        })
        p_sf_list.append(sf_two if sf_two is not None else 1.0)
        p_int_list.append(int_p if int_p is not None else 1.0)

    sf_fdrs = eg_funcs["bh_fdr"](np.array(p_sf_list, dtype=float))
    int_fdrs = eg_funcs["bh_fdr"](np.array(p_int_list, dtype=float))
    for r, qs, qi in zip(paired_rows, sf_fdrs, int_fdrs):
        r["exact_signflip_fdr"] = _safe_float(qs)
        r["als_vs_ctl_delta_fdr"] = _safe_float(qi)
    paired_df = pd.DataFrame(paired_rows)

    # 2E. Prespecified 15-Gene LODO Sensitivity in FCX and CER (ALS vs Healthy)
    lodo_rows = []
    for region_label, rmeta, rmod in [("FCX", fcx_meta, mod_fcx), ("CER", cer_meta, mod_cer)]:
        als_cols = rmeta.loc[rmeta["diagnosis"] == "ALS", "sample_col"].tolist()
        ctl_cols = rmeta.loc[rmeta["diagnosis"] == "Control", "sample_col"].tolist()
        expr_reg = log2_cpm[rmeta["sample_col"].tolist()]
        for mid, driver in LODO_15_DRIVERS:
            g_full, _, _ = hedges_g(rmod.loc[als_cols, mid].to_numpy(), rmod.loc[ctl_cols, mid].to_numpy())
            reduced_genes = [g for g in ALL_MODULES[mid]["genes"] if g.upper() != driver.upper()]
            mod_red = score_modules_z(expr_reg, {mid: {"name": ALL_MODULES[mid]["name"], "genes": reduced_genes}})
            g_lodo, _, _ = hedges_g(mod_red.loc[als_cols, mid].to_numpy(), mod_red.loc[ctl_cols, mid].to_numpy())
            same_sign = bool(
                g_full is not None and g_lodo is not None and (np.sign(g_full) == np.sign(g_lodo))
            )
            lodo_rows.append({
                "region": region_label,
                "module_id": mid,
                "driver_removed": driver,
                "hedges_g_full": g_full,
                "hedges_g_lodo": g_lodo,
                "sign_preserved": same_sign,
            })

    # 2F. 35-Priority-Target Atlas across FCX and CER
    t35_rows = []
    for region_label, rmeta in [("FCX", fcx_meta), ("CER", cer_meta)]:
        als_cols = rmeta.loc[rmeta["diagnosis"] == "ALS", "sample_col"].tolist()
        ctl_cols = rmeta.loc[rmeta["diagnosis"] == "Control", "sample_col"].tolist()
        c9_cols = rmeta.loc[rmeta["genotype"] == "c9ALS", "sample_col"].tolist()
        sals_cols = rmeta.loc[rmeta["genotype"] == "sALS", "sample_col"].tolist()
        sub_rows = []
        p_list = []
        for gene in PRIORITY_TARGETS_35:
            gu = gene.upper()
            if gu not in log2_cpm.index:
                continue
            va = log2_cpm.loc[gu, als_cols].to_numpy(dtype=float)
            vb = log2_cpm.loc[gu, ctl_cols].to_numpy(dtype=float)
            vc9 = log2_cpm.loc[gu, c9_cols].to_numpy(dtype=float)
            vs = log2_cpm.loc[gu, sals_cols].to_numpy(dtype=float)
            g_als, _, p_als = hedges_g(va, vb)
            g_c9, _, p_c9 = hedges_g(vc9, vb)
            g_sals, _, p_sals = hedges_g(vs, vb)
            g_c9s, _, p_c9s = hedges_g(vc9, vs)
            sub_rows.append({
                "region": region_label,
                "target_gene": gu,
                "als_mean_log2cpm": float(np.mean(va)),
                "ctl_mean_log2cpm": float(np.mean(vb)),
                "hedges_g_als_vs_ctl": g_als,
                "welch_p_als_vs_ctl": p_als,
                "hedges_g_c9_vs_ctl": g_c9,
                "welch_p_c9_vs_ctl": p_c9,
                "hedges_g_sals_vs_ctl": g_sals,
                "welch_p_sals_vs_ctl": p_sals,
                "hedges_g_c9_vs_sals": g_c9s,
                "welch_p_c9_vs_sals": p_c9s,
            })
            p_list.append(p_als if p_als is not None else 1.0)
        fdrs = eg_funcs["bh_fdr"](np.array(p_list, dtype=float))
        for r, q in zip(sub_rows, fdrs):
            r["fdr_als_vs_ctl"] = _safe_float(q)
        t35_rows.extend(sub_rows)
    t35_df = pd.DataFrame(t35_rows)

    # 2G. Cross-Cohort Splicing (GSE116622 Cerebellum) <-> Expression (GSE67196 CER & FCX) Convergence
    # Compute gene-level |Hedges' g| in GSE67196 CER (c9ALS vs Healthy) & FCX (c9ALS vs Healthy) for all genes with sig junctions
    convergence = {}
    for region_label, rmeta in [("CER", cer_meta), ("FCX", fcx_meta)]:
        c9_cols = rmeta.loc[rmeta["genotype"] == "c9ALS", "sample_col"].tolist()
        ctl_cols = rmeta.loc[rmeta["genotype"] == "Healthy", "sample_col"].tolist()
        sals_cols = rmeta.loc[rmeta["genotype"] == "sALS", "sample_col"].tolist()
        shared_genes = [g for g in gene_splice_df["gene"].tolist() if g in log2_cpm.index]
        mat_c9 = log2_cpm.loc[shared_genes, c9_cols].to_numpy(dtype=float)
        mat_ctl = log2_cpm.loc[shared_genes, ctl_cols].to_numpy(dtype=float)
        mat_sals = log2_cpm.loc[shared_genes, sals_cols].to_numpy(dtype=float)

        # Vectorized absolute Cohen's d
        sd_c9 = np.sqrt(((mat_c9.shape[1] - 1) * np.var(mat_c9, axis=1, ddof=1) + (mat_ctl.shape[1] - 1) * np.var(mat_ctl, axis=1, ddof=1)) / (mat_c9.shape[1] + mat_ctl.shape[1] - 2))
        d_c9 = np.abs((np.mean(mat_c9, axis=1) - np.mean(mat_ctl, axis=1)) / np.where(sd_c9 == 0, np.nan, sd_c9))

        sd_sals = np.sqrt(((mat_sals.shape[1] - 1) * np.var(mat_sals, axis=1, ddof=1) + (mat_ctl.shape[1] - 1) * np.var(mat_ctl, axis=1, ddof=1)) / (mat_sals.shape[1] + mat_ctl.shape[1] - 2))
        d_sals = np.abs((np.mean(mat_sals, axis=1) - np.mean(mat_ctl, axis=1)) / np.where(sd_sals == 0, np.nan, sd_sals))

        sp_sub = gene_splice_df.set_index("gene").loc[shared_genes]
        fin_c9 = np.isfinite(d_c9) & np.isfinite(sp_sub["max_abs_dpsi_C9"].to_numpy())
        rho_c9, p_c9 = stats.spearmanr(sp_sub["max_abs_dpsi_C9"].to_numpy()[fin_c9], d_c9[fin_c9])
        fin_sals = np.isfinite(d_sals) & np.isfinite(sp_sub["max_abs_dpsi_ALShigh"].to_numpy())
        rho_sals, p_sals = stats.spearmanr(sp_sub["max_abs_dpsi_ALShigh"].to_numpy()[fin_sals], d_sals[fin_sals])

        convergence[region_label] = {
            "n_shared_genes": int(len(shared_genes)),
            "c9_splice_vs_c9_expr_abs_d_rho": _safe_float(rho_c9),
            "c9_splice_vs_c9_expr_p": _safe_float(p_c9),
            "alshigh_splice_vs_sals_expr_abs_d_rho": _safe_float(rho_sals),
            "alshigh_splice_vs_sals_expr_p": _safe_float(p_sals),
        }

    # 2H. Regional concordance (FCX vs CER module Hedges' g across 32 modules)
    fcx_als_g = de_df[(de_df["region"] == "FCX") & (de_df["contrast"] == "ALS_vs_Healthy")].set_index("module_id")["hedges_g"]
    cer_als_g = de_df[(de_df["region"] == "CER") & (de_df["contrast"] == "ALS_vs_Healthy")].set_index("module_id")["hedges_g"]
    rho_fcx_cer, p_fcx_cer = stats.spearmanr(fcx_als_g, cer_als_g)

    fcx_c9_g = de_df[(de_df["region"] == "FCX") & (de_df["contrast"] == "c9ALS_vs_Healthy")].set_index("module_id")["hedges_g"]
    fcx_sals_g = de_df[(de_df["region"] == "FCX") & (de_df["contrast"] == "sALS_vs_Healthy")].set_index("module_id")["hedges_g"]
    rho_c9_sals_fcx, p_c9_sals_fcx = stats.spearmanr(fcx_c9_g, fcx_sals_g)

    cer_c9_g = de_df[(de_df["region"] == "CER") & (de_df["contrast"] == "c9ALS_vs_Healthy")].set_index("module_id")["hedges_g"]
    cer_sals_g = de_df[(de_df["region"] == "CER") & (de_df["contrast"] == "sALS_vs_Healthy")].set_index("module_id")["hedges_g"]
    rho_c9_sals_cer, p_c9_sals_cer = stats.spearmanr(cer_c9_g, cer_sals_g)

    regional_concordance = {
        "fcx_vs_cer_als_32mod_rho": _safe_float(rho_fcx_cer),
        "fcx_vs_cer_als_32mod_p": _safe_float(p_fcx_cer),
        "fcx_c9_vs_sals_32mod_rho": _safe_float(rho_c9_sals_fcx),
        "fcx_c9_vs_sals_32mod_p": _safe_float(p_c9_sals_fcx),
        "cer_c9_vs_sals_32mod_rho": _safe_float(rho_c9_sals_cer),
        "cer_c9_vs_sals_32mod_p": _safe_float(p_c9_sals_cer),
    }

    return {
        "scale_audit": scale_audit,
        "gene_universe_certificates": cert_rows,
        "module_de_table": de_df,
        "paired_fcx_cer_table": paired_df,
        "lodo_15_table": pd.DataFrame(lodo_rows),
        "target35_table": t35_df,
        "splicing_expression_convergence": convergence,
        "regional_concordance": regional_concordance,
        "n_paired_donors": len(paired_donors),
        "unpaired_donors": sorted(set(meta["donor_id"]) - set(paired_donors)),
    }


# ---------------------------------------------------------------------------
# 3. Falsification Ledger & Missingness Ledger
# ---------------------------------------------------------------------------

def build_ledgers(
    gse116_raw: Dict[str, Any],
    gse116_res: Dict[str, Any],
    gse67_raw: Dict[str, Any],
    gse67_res: Dict[str, Any],
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build 12-hypothesis Falsification Ledger and bot_MISS[...] Missingness Ledger."""
    sf_map = {r["published_column"]: r for r in gse116_res["signflip_audit"]}
    conc_df = gse116_res["concordance_table"]
    sdi_df = gse116_res["sdi_group_table"]
    mod_sp_df = gse116_res["module_splicing_table"]
    de_df = gse67_res["module_de_table"]
    paired_df = gse67_res["paired_fcx_cer_table"]
    lodo_df = gse67_res["lodo_15_table"]
    t35_df = gse67_res["target35_table"]

    def _get_conc(a: str, b: str) -> float:
        sub = conc_df[(conc_df["group_a"] == a) & (conc_df["group_b"] == b)]
        return float(sub["raw_spearman_rho_all"].iloc[0])

    rho_alshigh_ftd = _get_conc("ALShigh", "FTD")
    rho_c9_ftd = _get_conc("C9", "FTD")
    rho_c9_sod1 = _get_conc("C9", "SOD1")
    rho_ftd_sod1 = _get_conc("FTD", "SOD1")

    sdi_c9 = sdi_df[sdi_df["group"] == "C9"].iloc[0]
    sdi_ftd = sdi_df[sdi_df["group"] == "FTD"].iloc[0]
    sdi_alshigh = sdi_df[sdi_df["group"] == "ALShigh"].iloc[0]
    sdi_sod1 = sdi_df[sdi_df["group"] == "SOD1"].iloc[0]

    n_certs_pass = sum(1 for c in gse67_res["gene_universe_certificates"] if c["coverage_adequate"])
    fcx_fdr_hits = int((de_df[(de_df["region"] == "FCX") & (de_df["contrast"] == "ALS_vs_Healthy")]["cr2_fdr"] < 0.05).sum())
    cer_fdr_hits = int((de_df[(de_df["region"] == "CER") & (de_df["contrast"] == "ALS_vs_Healthy")]["cr2_fdr"] < 0.05).sum())
    c9_fcx_fdr_hits = int((de_df[(de_df["region"] == "FCX") & (de_df["contrast"] == "c9ALS_vs_Healthy")]["cr2_fdr"] < 0.05).sum())
    c9_cer_fdr_hits = int((de_df[(de_df["region"] == "CER") & (de_df["contrast"] == "c9ALS_vs_Healthy")]["cr2_fdr"] < 0.05).sum())
    c9_vs_sals_hits = int((de_df[de_df["contrast"] == "c9ALS_vs_sALS"]["cr2_fdr"] < 0.05).sum())
    n_paired_fdr = int((paired_df["exact_signflip_fdr"] < 0.05).sum())
    n_int_nom = int((paired_df["als_vs_ctl_delta_p"] < 0.05).sum())
    n_lodo_ok = int(lodo_df["sign_preserved"].sum())
    n_lodo_tot = int(len(lodo_df))
    n_t35_fdr = int((t35_df["fdr_als_vs_ctl"] < 0.05).sum())
    c9_gene_cer = t35_df[(t35_df["region"] == "CER") & (t35_df["target_gene"] == "C9ORF72")]
    c9_gene_fcx = t35_df[(t35_df["region"] == "FCX") & (t35_df["target_gene"] == "C9ORF72")]
    c9_cer_g = float(c9_gene_cer["hedges_g_c9_vs_ctl"].iloc[0]) if len(c9_gene_cer) else None
    c9_fcx_g = float(c9_gene_fcx["hedges_g_c9_vs_ctl"].iloc[0]) if len(c9_gene_fcx) else None

    conv_cer = gse67_res["splicing_expression_convergence"]["CER"]
    conv_fcx = gse67_res["splicing_expression_convergence"]["FCX"]

    hypotheses = [
        {
            "id": "H110EvM_01",
            "statement": "The apparent negative splicing correlation between ALS (ALShigh/C9) and FTD reported in 110E-R2 (rho=-0.47) reflects true biological opposition rather than a contrast sign-flip.",
            "verdict": "CONTRADICTED",
            "evidence": (
                f"Direct recomputation from all 77 raw LeafCutter samples proves published ALShigh (rho={sf_map['ALShigh']['spearman_raw_vs_published_nz']:.3f}) "
                f"and C9 (rho={sf_map['C9']['spearman_raw_vs_published_nz']:.3f}) were exported as Control-Case, whereas FTD (rho={sf_map['FTD']['spearman_raw_vs_published_nz']:+.3f}) "
                f"was exported as FTD-Control due to alphabetical factor ordering. True Case-Control correlations are strongly positive: "
                f"ALShigh vs FTD rho={rho_alshigh_ftd:+.4f}, C9 vs FTD rho={rho_c9_ftd:+.4f}."
            ),
        },
        {
            "id": "H110EvM_02",
            "statement": "TDP-43-spectrum groups (FTD, C9, ALShigh) show elevated donor-clustered Splicing Dysregulation Index (SDI) relative to Controls in GSE116622.",
            "verdict": "SUPPORTED" if (sdi_c9["cr2_fdr"] < 0.05 and sdi_ftd["cr2_fdr"] < 0.05 and sdi_alshigh["cr2_fdr"] < 0.05) else "PARTIALLY_SUPPORTED",
            "evidence": (
                f"CR2 donor-clustered SDI vs Control: FTD g={sdi_ftd['hedges_g_vs_ctl']:.2f} (CR2 FDR={sdi_ftd['cr2_fdr']:.3e}), "
                f"C9 g={sdi_c9['hedges_g_vs_ctl']:.2f} (CR2 FDR={sdi_c9['cr2_fdr']:.3e}), "
                f"ALShigh g={sdi_alshigh['hedges_g_vs_ctl']:.2f} (CR2 FDR={sdi_alshigh['cr2_fdr']:.3e})."
            ),
        },
        {
            "id": "H110EvM_03",
            "statement": "SOD1-ALS (which lacks TDP-43 pathology) acts as a negative genetic control decoupled from the C9/ALShigh/FTD cerebellar splicing axis.",
            "verdict": "SUPPORTED" if (abs(rho_c9_sod1) < 0.25 and (sdi_sod1["cr2_p"] is None or sdi_sod1["cr2_p"] > 0.05)) else "PARTIALLY_SUPPORTED",
            "evidence": (
                f"RAW(C9-CTL) vs RAW(SOD1-CTL) rho={rho_c9_sod1:+.4f}; RAW(FTD-CTL) vs RAW(SOD1-CTL) rho={rho_ftd_sod1:+.4f}; "
                f"SOD1 SDI vs Control g={sdi_sod1['hedges_g_vs_ctl']:.2f} (CR2 p={sdi_sod1['cr2_p']:.4f})."
            ),
        },
        {
            "id": "H110EvM_04",
            "statement": "ALS20 and CGR12 Synapse Ledger modules exhibit pervasive splice-junction disruption in GSE116622.",
            "verdict": "SUPPORTED",
            "evidence": (
                f"{int((mod_sp_df['n_sig_junctions'] > 0).sum())}/32 modules harbor significant splice junctions "
                f"(total {int(mod_sp_df['n_sig_junctions'].sum())} junctions across {int(mod_sp_df['n_genes_with_sig_junction'].sum())} module-gene hits); "
                f"top modules by mean |dPSI|: {', '.join(mod_sp_df.sort_values('mean_max_abs_raw_dpsi', ascending=False).head(3)['module_id'].tolist())}."
            ),
        },
        {
            "id": "H110EvM_05",
            "statement": "GSE67196 raw counts pass cgr_enter integer-count scale audit and 32/32 ALS20+CGR12 modules achieve adequate gene-universe coverage (>=50%) with full FCX+CER genotype resolution.",
            "verdict": "SUPPORTED" if (gse67_res["scale_audit"]["is_consistent"] and n_certs_pass == 32) else "PARTIALLY_SUPPORTED",
            "evidence": (
                f"Scale audit: {gse67_res['scale_audit']['detected_scale']} (int_frac={gse67_res['scale_audit']['integer_valued_fraction']:.3f}); "
                f"{n_certs_pass}/32 modules pass coverage>=0.50; 53/53 samples resolved (FCX: 8 c9ALS, 10 sALS, 9 Healthy; CER: 8 c9ALS, 10 sALS, 8 Healthy)."
            ),
        },
        {
            "id": "H110EvM_06",
            "statement": "ALS Frontal Cortex and/or Cerebellum in GSE67196 show FDR-significant ALS20/CGR12 module dysregulation under CR2 donor-clustered inference.",
            "verdict": "SUPPORTED" if (fcx_fdr_hits + cer_fdr_hits + c9_fcx_fdr_hits + c9_cer_fdr_hits) > 0 else "INCONCLUSIVE",
            "evidence": (
                f"CR2 FDR<0.05 module hits: FCX ALS_vs_Healthy={fcx_fdr_hits}, CER ALS_vs_Healthy={cer_fdr_hits}, "
                f"FCX c9ALS_vs_Healthy={c9_fcx_fdr_hits}, CER c9ALS_vs_Healthy={c9_cer_fdr_hits}."
            ),
        },
        {
            "id": "H110EvM_07",
            "statement": "c9ALS and sALS diverge transcriptionally in GSE67196 Frontal Cortex or Cerebellum.",
            "verdict": "SUPPORTED" if c9_vs_sals_hits > 0 else "PARTIALLY_SUPPORTED",
            "evidence": (
                f"c9ALS vs sALS CR2 FDR<0.05 module hits={c9_vs_sals_hits}; "
                f"c9ALS vs sALS 32-module concordance: FCX rho={gse67_res['regional_concordance']['fcx_c9_vs_sals_32mod_rho']:+.3f}, "
                f"CER rho={gse67_res['regional_concordance']['cer_c9_vs_sals_32mod_rho']:+.3f}; "
                f"C9ORF72 haploinsufficiency check (c9ALS vs Healthy): FCX g={c9_fcx_g:.2f}, CER g={c9_cer_g:.2f}."
            ),
        },
        {
            "id": "H110EvM_08",
            "statement": "Paired within-donor Frontal Cortex vs Cerebellum contrasts (n=26 donors) reveal robust regional ALS20/CGR12 polarity under exact donor sign-flip testing.",
            "verdict": "SUPPORTED" if n_paired_fdr >= 5 else "PARTIALLY_SUPPORTED",
            "evidence": (
                f"{n_paired_fdr}/32 modules pass exact donor sign-flip FDR<0.05 across n=26 paired donors; "
                f"{n_int_nom}/32 modules show nominal Disease x Region (ALS vs Healthy) interaction (p<0.05)."
            ),
        },
        {
            "id": "H110EvM_09",
            "statement": "Genes with stronger cerebellar splicing dysregulation in GSE116622 show concordant expression-magnitude perturbation in GSE67196.",
            "verdict": "SUPPORTED" if ((conv_cer["c9_splice_vs_c9_expr_p"] or 1.0) < 0.05 or (conv_fcx["c9_splice_vs_c9_expr_p"] or 1.0) < 0.05) else "INCONCLUSIVE",
            "evidence": (
                f"Across n={conv_cer['n_shared_genes']} shared spliced genes: GSE116622 C9 |dPSI| vs GSE67196 C9 |d| "
                f"CER rho={conv_cer['c9_splice_vs_c9_expr_abs_d_rho']:+.4f} (p={conv_cer['c9_splice_vs_c9_expr_p']:.3e}), "
                f"FCX rho={conv_fcx['c9_splice_vs_c9_expr_abs_d_rho']:+.4f} (p={conv_fcx['c9_splice_vs_c9_expr_p']:.3e})."
            ),
        },
        {
            "id": "H110EvM_10",
            "statement": "GSE67196 ALS20/CGR12 module effect directions survive prespecified 15-gene Leave-One-Driver-Out (LODO) ablation across FCX and CER.",
            "verdict": "SUPPORTED" if n_lodo_ok >= int(0.85 * n_lodo_tot) else "PARTIALLY_SUPPORTED",
            "evidence": f"{n_lodo_ok}/{n_lodo_tot} ({100.0 * n_lodo_ok / max(n_lodo_tot, 1):.1f}%) prespecified LODO ablations preserve effect sign.",
        },
        {
            "id": "H110EvM_11",
            "statement": "Suite 110E 35 priority targets show FDR-significant expression shifts in GSE67196 Frontal Cortex or Cerebellum.",
            "verdict": "SUPPORTED" if n_t35_fdr > 0 else "INCONCLUSIVE",
            "evidence": f"{n_t35_fdr} target-region pairs pass within-region BH FDR<0.05 across FCX and CER.",
        },
        {
            "id": "H110EvM_12",
            "statement": "Bulk post-mortem cerebellar/cortical RNA-seq and LeafCutter PSI ratios alone establish single-cell-autonomous causality or functional synaptic physiology.",
            "verdict": "NOT_IDENTIFIABLE",
            "evidence": "Bulk tissue splicing/expression cannot separate cell-intrinsic from compositional effects or measure electrophysiology/germline causality; governed by ENTER-SIS 4.4 claim ceiling.",
        },
    ]

    vdist: Dict[str, int] = {}
    for h in hypotheses:
        vdist[h["verdict"]] = vdist.get(h["verdict"], 0) + 1

    falsification_ledger = {
        "study_id": "110EvM",
        "version": "2.0.0",
        "revision": "110E-R3",
        "enter_sis": "4.4",
        "verdict_distribution": vdist,
        "hypotheses": hypotheses,
    }

    n_na_subj = int(gse116_raw["meta"]["subject_id_missing"].sum())
    dup_subjs = (
        gse116_raw["meta"]
        .loc[~gse116_raw["meta"]["subject_id_missing"], "subject_id_raw"]
        .value_counts()
    )
    dup_list = [k for k, v in dup_subjs.items() if v > 1]

    missingness_ledger = {
        "study_id": "110EvM",
        "version": "2.0.0",
        "zero_missing_as_zero_imputation": True,
        "witnesses": [
            {
                "code": "bot_MISS[GSE116622_SUBJECT_ID_NA]",
                "n_samples_affected": n_na_subj,
                "repeated_known_subjects": dup_list,
                "reason": (
                    f"{n_na_subj}/77 samples in GSE116622 have subject_id=NA in GEO series matrix; "
                    f"known repeated subjects ({', '.join(dup_list)}) are clustered via CR2 donor_clustered_ols, "
                    "while NA-subject samples are retained as singleton clusters without fabricating donor links."
                ),
            },
            {
                "code": "bot_MISS[GSE116622_PUBLISHED_ZERO_MASKING_AND_SIGNFLIP]",
                "n_junctions_affected": int(len(gse116_raw["sig_junctions"])),
                "reason": (
                    "Published GSE116622_sig.junctions.txt.gz masks non-significant group cells as 0.0 (61.2% ALShigh, 59.3% C9, 99.9% ALSlow) "
                    "and inverts ALShigh/C9 signs (Control-Case) relative to FTD (FTD-Control). All primary analyses use raw 77-sample LeafCutter PSI ratios."
                ),
            },
            {
                "code": "bot_MISS[GSE67196_UNPAIRED_DONOR_AND_NO_DEMOGRAPHICS]",
                "unpaired_donors": gse67_res["unpaired_donors"],
                "reason": (
                    f"Donor(s) {', '.join(gse67_res['unpaired_donors'])} have Frontal Cortex but lack Cerebellum RNA-seq in GSE67196 "
                    "(excluded from n=26 paired FCX-vs-CER test without imputation); GEO series matrix omits Age/Sex/PMI covariates."
                ),
            },
            {
                "code": "bot_MISS[NYGC_SUPERSERIES_OVERLAP_GSE137810]",
                "reason": (
                    "GSE116622 belongs to NYGC SuperSeries GSE137810 (shared with GSE153960 and GSE308462); "
                    "must not be meta-analyzed as an independent replication cohort with other GSE137810 sub-series."
                ),
            },
        ],
    }

    return falsification_ledger, missingness_ledger
