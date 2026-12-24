"""
Core statistical, donor-pseudobulk, equivalence, differential coupling, driver-removal,
and strict RFC-8259 serialization primitives for Suite CONN07A (ENTER-SIS 4.4 + ENTER-KIS 2.0).
Applies cheungngo/enter-genomics (enter_core, enter_cell, enter_spatial, enter_coloc, cgr_enter).
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

WORK_DIR = Path(os.environ.get("CONN07A_WORK_DIR", str(Path(__file__).resolve().parents[2] / ".cache" / "conn07a_work")))
CACHE_DIR = WORK_DIR / "cache"
PB_CACHE = CACHE_DIR / "conn07a_pseudobulk"
EG_ROOT = WORK_DIR / "enter-genomics"
EC_ROOT = WORK_DIR / "enter-conjectures"
SUITE_ROOT = Path(os.environ.get("CONN07A_SUITE_ROOT", str(Path(__file__).resolve().parents[2])))
RES_ROOT = SUITE_ROOT / "results/CONN07A"

if (EG_ROOT / "packages").is_dir():
    for pkg in sorted((EG_ROOT / "packages").iterdir()):
        if (pkg / "src").exists() and str(pkg / "src") not in sys.path:
            sys.path.insert(0, str(pkg / "src"))

try:
    import enter_core
    import enter_cell
    import enter_spatial
    import enter_coloc
    import cgr_enter
except ImportError:
    enter_core = enter_cell = enter_spatial = enter_coloc = cgr_enter = None

BAR_INCREMENT = 0
PUBLIC_DATA_ONLY = True
MISSING_AS_ZERO = False
SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False


def sanitize_json(obj: Any) -> Any:
    """Strict RFC-8259 JSON sanitizer (forbids NaN/Infinity; preserves None and explicit bot_MISS[...] tokens)."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if not math.isfinite(val):
            return None
        return val
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    return obj


def write_strict_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    txt = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(txt + "\n", encoding="utf-8")


def load_pseudobulk() -> Dict[str, pd.DataFrame]:
    return {
        "D01_GSE143921": pd.read_parquet(PB_CACHE / "D01_GSE143921_pseudobulk.parquet"),
        "D02_GSE253904": pd.read_parquet(PB_CACHE / "D02_GSE253904_pseudobulk.parquet"),
        "D03_GSE183852": pd.read_parquet(PB_CACHE / "D03_GSE183852_pseudobulk.parquet"),
        "D04_VASC": pd.read_parquet(PB_CACHE / "D04_GSE252921_vascular_pseudobulk.parquet"),
        "D04_GLOBAL": pd.read_parquet(PB_CACHE / "D04_GSE252921_global_pseudobulk.parquet"),
        "D05_GSE174367": pd.read_parquet(PB_CACHE / "D05_GSE174367_pseudobulk.parquet"),
        "D06_DOMAINS": pd.read_parquet(PB_CACHE / "D06_GSE307403_spatial_domains.parquet"),
        "D06_NEIGH": pd.read_parquet(PB_CACHE / "D06_GSE307403_spatial_neighborhoods.parquet"),
        "D07_GSE45596": pd.read_parquet(PB_CACHE / "D07_GSE45596_microvessels.parquet"),
        "D08_GSE224273": pd.read_parquet(PB_CACHE / "D08_GSE224273_pseudobulk.parquet"),
    }


def compute_module_score(
    df: pd.DataFrame,
    genes: Sequence[str],
    *,
    exclude_genes: Sequence[str] = (),
    panel_name: str = "module",
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """
    Computes Z-standardized mean log2(CPM+1) module score across non-overlapping captured genes,
    backed by enter_cell.compute_gene_universe_certificate. Never treats missing genes as zero.
    """
    excl = set(exclude_genes)
    req_genes = [g for g in genes if g not in excl]
    assayed_genes = [c[5:] for c in df.columns if c.startswith("expr_")]
    present = [g for g in req_genes if f"expr_{g}" in df.columns and df[f"expr_{g}"].notna().any()]
    weights = {g: 1.0 for g in req_genes} if req_genes else {"DUMMY": 1.0}
    cert = enter_cell.compute_gene_universe_certificate(
        panel_name=panel_name,
        scoring_method=enter_cell.CellScoringMethod.SCDRS_REFERENCE,
        target_gene_weights=weights,
        assayed_genes=assayed_genes,
        retained_genes=present,
        min_weighted_coverage=0.4,
    )
    if not present or len(df) == 0:
        return np.full(len(df), np.nan), {
            "panel_name": panel_name,
            "n_requested": len(req_genes),
            "n_present": 0,
            "present_genes": [],
            "missing_genes": req_genes,
            "missing_token": "bot_MISS[GENE_NOT_CAPTURED]",
            "coverage_adequate": False,
        }
    mat = df[[f"expr_{g}" for g in present]].values.astype(float)
    # Z-score each gene across rows if std > 1e-8, else keep centered
    means = np.nanmean(mat, axis=0, keepdims=True)
    stds = np.nanstd(mat, axis=0, keepdims=True)
    safe_std = np.where(stds > 1e-8, stds, 1.0)
    zmat = np.where(stds > 1e-8, (mat - means) / safe_std, 0.0)
    score = np.nanmean(zmat, axis=1)
    return score, {
        "panel_name": panel_name,
        "n_requested": len(req_genes),
        "n_present": len(present),
        "present_genes": present,
        "missing_genes": [g for g in req_genes if g not in present],
        "weighted_coverage": float(cert.weighted_coverage),
        "coverage_adequate": bool(cert.coverage_adequate),
    }


def fisher_ci(r: float, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    if not np.isfinite(r) or n <= 3:
        return (np.nan, np.nan)
    rc = max(-0.999999, min(0.999999, float(r)))
    z = math.atanh(rc)
    se = 1.0 / math.sqrt(n - 3)
    zcrit = stats.norm.ppf(1.0 - alpha / 2.0)
    return (math.tanh(z - zcrit * se), math.tanh(z + zcrit * se))


def tost_correlation_equivalence(r: float, n: int, bound_r: float = 0.25) -> Dict[str, Any]:
    """Two-One-Sided-Tests (TOST) equivalence for correlation r within [-bound_r, +bound_r] via Fisher z."""
    if not np.isfinite(r) or n <= 4:
        return {"tost_p": np.nan, "equivalent_to_null": False, "bound_r": bound_r, "status": "bot_MISS[LOW_DONOR_COUNT]"}
    rc = max(-0.999999, min(0.999999, float(r)))
    z = math.atanh(rc)
    zb = math.atanh(bound_r)
    se = 1.0 / math.sqrt(n - 3)
    # H01: z <= -zb -> z_stat1 = (z - (-zb))/se > z_alpha
    p1 = 1.0 - stats.norm.cdf((z + zb) / se)
    # H02: z >= +zb -> z_stat2 = (z - zb)/se < -z_alpha
    p2 = stats.norm.cdf((z - zb) / se)
    tost_p = float(max(p1, p2))
    return {
        "tost_p": tost_p,
        "equivalent_to_null": bool(tost_p < 0.05),
        "bound_r": bound_r,
    }


def partial_correlation_with_lodo(
    x: np.ndarray,
    y: np.ndarray,
    donors: Sequence[str],
    covariates: Optional[np.ndarray] = None,
    *,
    equiv_bound: float = 0.25,
) -> Dict[str, Any]:
    """
    Computes donor-level Pearson & Spearman correlation, covariate-adjusted partial correlation,
    95% Fisher-z CI, TOST equivalence, and leave-one-donor-out (LODO) influence stability.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    d_arr = np.asarray(donors, dtype=object)
    mask = np.isfinite(x) & np.isfinite(y)
    if covariates is not None:
        cov = np.asarray(covariates, dtype=float)
        if cov.ndim == 1:
            cov = cov[:, None]
        mask = mask & np.all(np.isfinite(cov), axis=1)
    else:
        cov = None

    xv, yv, dv = x[mask], y[mask], d_arr[mask]
    n = len(xv)
    n_donors = len(set(dv))
    if n < 5 or np.std(xv) < 1e-10 or np.std(yv) < 1e-10:
        return {
            "n_obs": int(n),
            "n_donors": int(n_donors),
            "status": "bot_MISS[LOW_DONOR_COUNT]" if n < 5 else "bot_MISS[LOW_EXPRESSION_COVERAGE]",
            "r_raw": None,
            "p_raw": None,
            "r_adj": None,
            "p_adj": None,
        }

    r_raw, p_raw = stats.pearsonr(xv, yv)
    rho_sp, p_sp = stats.spearmanr(xv, yv)
    ci_lo, ci_hi = fisher_ci(float(r_raw), n)

    if cov is not None and cov.shape[1] > 0 and n > cov.shape[1] + 4:
        cv = cov[mask]
        # Keep only non-constant covariate columns
        keep_c = [j for j in range(cv.shape[1]) if np.std(cv[:, j]) > 1e-10]
        if keep_c and n > len(keep_c) + 4:
            X_des = np.column_stack([np.ones(n), cv[:, keep_c]])
            bx, _, _, _ = np.linalg.lstsq(X_des, xv, rcond=None)
            by, _, _, _ = np.linalg.lstsq(X_des, yv, rcond=None)
            rx = xv - X_des @ bx
            ry = yv - X_des @ by
            if np.std(rx) > 1e-10 and np.std(ry) > 1e-10:
                r_adj = float(np.corrcoef(rx, ry)[0, 1])
                df_eff = n - 2 - len(keep_c)
                t_stat = r_adj * math.sqrt(max(df_eff, 1) / max(1e-12, 1.0 - r_adj * r_adj))
                p_adj = float(2.0 * stats.t.sf(abs(t_stat), df=max(df_eff, 1)))
                adj_lo, adj_hi = fisher_ci(r_adj, n - len(keep_c))
            else:
                r_adj, p_adj, adj_lo, adj_hi = np.nan, np.nan, np.nan, np.nan
        else:
            r_adj, p_adj, adj_lo, adj_hi = float(r_raw), float(p_raw), ci_lo, ci_hi
    else:
        r_adj, p_adj, adj_lo, adj_hi = float(r_raw), float(p_raw), ci_lo, ci_hi

    # Leave-one-donor-out (LODO) sensitivity
    uniq_d = sorted(set(dv))
    lodo_rs = []
    for ud in uniq_d:
        m_lo = dv != ud
        if m_lo.sum() >= 4 and np.std(xv[m_lo]) > 1e-10 and np.std(yv[m_lo]) > 1e-10:
            if cov is not None and cov.shape[1] > 0 and m_lo.sum() > cov.shape[1] + 3:
                cv_lo = cov[mask][m_lo]
                kc = [j for j in range(cv_lo.shape[1]) if np.std(cv_lo[:, j]) > 1e-10]
                if kc:
                    Xd = np.column_stack([np.ones(m_lo.sum()), cv_lo[:, kc]])
                    rx_l = xv[m_lo] - Xd @ np.linalg.lstsq(Xd, xv[m_lo], rcond=None)[0]
                    ry_l = yv[m_lo] - Xd @ np.linalg.lstsq(Xd, yv[m_lo], rcond=None)[0]
                    if np.std(rx_l) > 1e-10 and np.std(ry_l) > 1e-10:
                        lodo_rs.append(float(np.corrcoef(rx_l, ry_l)[0, 1]))
                        continue
            lodo_rs.append(float(np.corrcoef(xv[m_lo], yv[m_lo])[0, 1]))

    sign_stable = bool(len(lodo_rs) > 0 and all(np.sign(lr) == np.sign(r_adj) for lr in lodo_rs if abs(lr) > 1e-6))
    max_delta_lodo = float(max(abs(lr - r_adj) for lr in lodo_rs)) if lodo_rs and np.isfinite(r_adj) else np.nan
    tost = tost_correlation_equivalence(r_adj if np.isfinite(r_adj) else float(r_raw), n, bound_r=equiv_bound)

    return {
        "n_obs": int(n),
        "n_donors": int(n_donors),
        "status": "OK" if n_donors >= 8 else "EXPLORATORY_LOW_DONOR_POWER",
        "r_raw": float(r_raw),
        "p_raw": float(p_raw),
        "ci95_raw": [ci_lo, ci_hi],
        "spearman_rho": float(rho_sp),
        "spearman_p": float(p_sp),
        "r_adj": float(r_adj) if np.isfinite(r_adj) else None,
        "p_adj": float(p_adj) if np.isfinite(p_adj) else None,
        "ci95_adj": [adj_lo, adj_hi],
        "lodo_min_r": float(min(lodo_rs)) if lodo_rs else None,
        "lodo_max_r": float(max(lodo_rs)) if lodo_rs else None,
        "lodo_max_abs_shift": max_delta_lodo,
        "lodo_sign_preserved": sign_stable,
        "tost_equivalence": tost,
    }


def donor_interaction_cr2(
    y: np.ndarray,
    x: np.ndarray,
    group_binary: np.ndarray,
    donors: Sequence[str],
    extra_covs: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """
    Tests y = b0 + b1*x + b2*G + b3*(x*G) + C*gamma using enter_cell.donor_clustered_ols (Bell-McCaffrey CR2).
    """
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    g = np.asarray(group_binary, dtype=float)
    d = np.asarray(donors, dtype=object)
    mask = np.isfinite(y) & np.isfinite(x) & np.isfinite(g)
    if extra_covs is not None:
        ec = np.asarray(extra_covs, dtype=float)
        if ec.ndim == 1:
            ec = ec[:, None]
        mask = mask & np.all(np.isfinite(ec), axis=1)
    else:
        ec = None

    yv, xv, gv, dv = y[mask], x[mask], g[mask], d[mask]
    if len(yv) < 10 or len(set(gv)) < 2 or np.std(xv) < 1e-10 or np.std(yv) < 1e-10:
        return {"status": "bot_MISS[INSUFFICIENT_DONOR_METADATA]", "n_obs": int(len(yv))}

    # Standardize x and y for interpretable standardized interaction slope beta_3
    xz = (xv - xv.mean()) / xv.std()
    yz = (yv - yv.mean()) / yv.std()
    inter = xz * gv
    cols = [np.ones(len(yz)), xz, gv, inter]
    if ec is not None:
        ec_v = ec[mask]
        for j in range(ec_v.shape[1]):
            if np.std(ec_v[:, j]) > 1e-8:
                cols.append((ec_v[:, j] - ec_v[:, j].mean()) / ec_v[:, j].std())
    X = np.column_stack(cols)
    try:
        n_uniq_clusters = len(set(dv.tolist()))
        if n_uniq_clusters == len(yz):
            # Donor-level 1-row-per-donor regression: HC3/OLS heteroskedasticity-consistent or exact t-test
            beta, _, _, _ = np.linalg.lstsq(X, yz, rcond=None)
            resid = yz - X @ beta
            dof = max(len(yz) - X.shape[1], 1)
            s2 = float((resid @ resid) / dof)
            cov_b = s2 * np.linalg.pinv(X.T @ X)
            se_arr = np.sqrt(np.maximum(np.diag(cov_b), 1e-12))
            t_arr = beta / se_arr
            p_arr = 2.0 * stats.t.sf(np.abs(t_arr), df=dof)
            return {
                "status": "OK_DONOR_LEVEL_OLS",
                "n_obs": int(len(yz)),
                "n_clusters": int(n_uniq_clusters),
                "beta_x": float(beta[1]),
                "se_x": float(se_arr[1]),
                "p_x": float(p_arr[1]),
                "beta_group": float(beta[2]),
                "p_group": float(p_arr[2]),
                "beta_interaction": float(beta[3]),
                "se_interaction": float(se_arr[3]),
                "p_interaction": float(p_arr[3]),
                "df_interaction_cr2": float(dof),
                "variance_kind": "DONOR_LEVEL_EXACT",
                "bar_increment": 0,
            }
        res = enter_cell.donor_clustered_ols(X, yz, dv.tolist(), variance_kind=enter_cell.ClusterVarianceKind.CR2)
        b = np.asarray(res.beta, dtype=float)
        se = np.asarray(res.se, dtype=float)
        pv = np.asarray(res.p_value, dtype=float)
        df_s = float(res.df)
        return {
            "status": "OK",
            "n_obs": int(res.n_observations),
            "n_clusters": int(res.n_independent_donors),
            "beta_x": float(b[1]),
            "se_x": float(se[1]),
            "p_x": float(pv[1]),
            "beta_group": float(b[2]),
            "p_group": float(pv[2]),
            "beta_interaction": float(b[3]),
            "se_interaction": float(se[3]),
            "p_interaction": float(pv[3]),
            "df_interaction_cr2": df_s,
            "variance_kind": "CR2",
            "bar_increment": int(res.bar_increment),
        }
    except Exception as exc:
        # Fallback OLS if design is singular in small stratum
        beta, _, _, _ = np.linalg.lstsq(X, yz, rcond=None)
        resid = yz - X @ beta
        dof = max(len(yz) - X.shape[1], 1)
        s2 = float((resid @ resid) / dof)
        cov_b = s2 * np.linalg.pinv(X.T @ X)
        se3 = math.sqrt(max(cov_b[3, 3], 1e-12))
        t3 = float(beta[3] / se3)
        p3 = float(2.0 * stats.t.sf(abs(t3), df=dof))
        return {
            "status": "OLS_FALLBACK",
            "note": str(exc),
            "n_obs": int(len(yz)),
            "n_clusters": int(len(set(dv))),
            "beta_x": float(beta[1]),
            "beta_group": float(beta[2]),
            "beta_interaction": float(beta[3]),
            "se_interaction": se3,
            "p_interaction": p3,
            "df_interaction_cr2": float(dof),
        }


def driver_removal_sensitivity(
    df: pd.DataFrame,
    module_genes: Sequence[str],
    target_vec: np.ndarray,
    donors: Sequence[str],
    *,
    top_k: int = 3,
    exclude_genes: Sequence[str] = (),
) -> Dict[str, Any]:
    """Removes the top_k individual gene drivers (highest |r| with target_vec) from module_genes and re-evaluates coupling."""
    excl = set(exclude_genes)
    cand = [g for g in module_genes if g not in excl and f"expr_{g}" in df.columns]
    mask_t = np.isfinite(target_vec)
    indiv = []
    for g in cand:
        gv = df[f"expr_{g}"].values.astype(float)
        m = mask_t & np.isfinite(gv)
        if m.sum() >= 5 and np.std(gv[m]) > 1e-10 and np.std(target_vec[m]) > 1e-10:
            rg = float(np.corrcoef(gv[m], target_vec[m])[0, 1])
            indiv.append((g, rg))
    indiv.sort(key=lambda t: abs(t[1]), reverse=True)
    full_score, _ = compute_module_score(df, cand, panel_name="full")
    full_stat = partial_correlation_with_lodo(full_score, target_vec, donors)
    removed = [g for g, _ in indiv[:top_k]]
    rem_genes = [g for g in cand if g not in set(removed)]
    if len(rem_genes) < 2:
        return {
            "top_drivers_removed": [{"gene": g, "r_indiv": r} for g, r in indiv[:top_k]],
            "n_remaining_genes": len(rem_genes),
            "r_full": full_stat.get("r_raw"),
            "r_after_driver_removal": None,
            "p_after_driver_removal": None,
            "driver_dependent": True,
        }
    rem_score, _ = compute_module_score(df, rem_genes, panel_name="driver_removed")
    rem_stat = partial_correlation_with_lodo(rem_score, target_vec, donors)
    r_full = full_stat.get("r_raw") or 0.0
    r_rem = rem_stat.get("r_raw") or 0.0
    p_rem = rem_stat.get("p_raw")
    survives = bool(p_rem is not None and p_rem < 0.05 and np.sign(r_rem) == np.sign(r_full))
    return {
        "top_drivers_removed": [{"gene": g, "r_indiv": r} for g, r in indiv[:top_k]],
        "n_remaining_genes": len(rem_genes),
        "r_full": full_stat.get("r_raw"),
        "p_full": full_stat.get("p_raw"),
        "r_after_driver_removal": rem_stat.get("r_raw"),
        "p_after_driver_removal": p_rem,
        "attenuation_fraction": float(1.0 - (r_rem / r_full)) if abs(r_full) > 1e-6 else None,
        "survives_driver_removal": survives,
        "driver_dependent": not survives and (full_stat.get("p_raw") is not None and full_stat.get("p_raw") < 0.05),
    }


def bh_fdr_adjust(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    idx_valid = [i for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: List[Optional[float]] = [None] * len(pvals)
    if not idx_valid:
        return out
    raw = [enter_core.PValue.from_p(max(1e-300, min(1.0, float(pvals[i])))) for i in idx_valid]
    res = enter_core.adjust_pvalues(raw, method=enter_core.AdjustMethod.BH)
    adj = [min(1.0, math.exp(p_obj.logp)) for p_obj in res.value.adjusted]
    for i, q in zip(idx_valid, adj):
        out[i] = float(q)
    return out
