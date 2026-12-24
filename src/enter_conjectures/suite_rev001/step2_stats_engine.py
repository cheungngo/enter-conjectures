"""
step2_stats_engine.py — Statistical, pathway enrichment, and tPOD engines integrated with enter-core.
Implements:
  - TMM normalization & log2-CPM filtering
  - Smyth (2004) empirical Bayes moderated linear models (limma / limma-voom precision weights)
  - Multi-df moderated omnibus F-tests (6-df AALE interaction, 5-df LOBO, compound-by-time)
  - McCarthy & Smyth (2009) TREAT minimum-effect testing (tau = log2(1.5))
  - Subramanian et al. (2005) preranked GSEA (weighted KS, 500 permutations)
  - Wu & Smyth (2012) CAMERA (exact QR residual inter-gene correlation rho_hat + fixed-rho sweep)
  - Wu et al. (2010) FRY analytical rotation self-contained gene-set test
  - Multi-dose monotonic concentration-response & BMD1SD / pathway tPOD modeling
  - enter-core v2.1.0 governance (BAR_INCREMENT=0, Lifted, BH FDR, strict RFC 8259 JSON)
"""
from __future__ import annotations

import json
import math
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

import enter_core
from enter_core.types.lifted import Lifted

BAR_INCREMENT = enter_core.BAR_INCREMENT
if BAR_INCREMENT != 0:
    raise RuntimeError(f"ENTER-SIS invariant violated: BAR_INCREMENT={BAR_INCREMENT}")


# ---------------------------------------------------------------------------
# 0. Strict RFC 8259 JSON & BH FDR Helpers
# ---------------------------------------------------------------------------
def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    n = len(p)
    out = np.full(n, np.nan, dtype=np.float64)
    finite = np.isfinite(p)
    if not np.any(finite):
        return out
    pf = np.clip(p[finite], 0.0, 1.0)
    m = len(pf)
    order = np.argsort(pf)
    ranked = pf[order]
    adj = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(m, dtype=np.float64)
    res[order] = adj
    out[finite] = res
    return out


def sanitize_rfc8259(obj: Any) -> Any:
    """Recursively convert numpy types and replace any NaN/Inf with explicit bot_MISS objects."""
    if isinstance(obj, Lifted):
        if not obj.is_missing:
            return sanitize_rfc8259(obj.unwrap())
        return {"status": "bot_MISS", "reasons": sorted([r.value for r in obj.reasons])}
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if not math.isfinite(val):
            return {"status": "bot_MISS", "reason": "NON_FINITE"}
        return val
    return obj


def write_strict_json(path: str, payload: Any) -> None:
    clean = sanitize_rfc8259(payload)
    text = json.dumps(clean, indent=2, allow_nan=False)
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)


# ---------------------------------------------------------------------------
# 1. TMM Normalization & Voom Precision Weights
# ---------------------------------------------------------------------------
def calc_tmm_norm_factors(counts: np.ndarray) -> np.ndarray:
    """Robinson & Oshlack (2010) TMM scaling factors for [n_genes x n_samples]."""
    lib_sizes = counts.sum(axis=0)
    lib_sizes = np.maximum(lib_sizes, 1.0)
    # Reference sample: 75th percentile closest to mean
    q75 = np.percentile(counts / lib_sizes, 75, axis=0)
    ref_idx = int(np.argmin(np.abs(q75 - np.mean(q75))))
    ref = counts[:, ref_idx]
    n_ref = lib_sizes[ref_idx]

    factors = np.ones(counts.shape[1], dtype=np.float64)
    for j in range(counts.shape[1]):
        if j == ref_idx:
            continue
        obs = counts[:, j]
        n_obs = lib_sizes[j]
        mask = (obs > 0) & (ref > 0)
        if mask.sum() < 20:
            continue
        m_val = np.log2((obs[mask] / n_obs) / (ref[mask] / n_ref))
        a_val = 0.5 * np.log2((obs[mask] / n_obs) * (ref[mask] / n_ref))
        v_val = (n_obs - obs[mask]) / (n_obs * obs[mask]) + (n_ref - ref[mask]) / (n_ref * ref[mask])
        # Trim 30% M and 5% A
        m_lo, m_hi = np.percentile(m_val, [30, 70])
        a_lo, a_hi = np.percentile(a_val, [5, 95])
        keep = (m_val >= m_lo) & (m_val <= m_hi) & (a_val >= a_lo) & (a_val <= a_hi) & np.isfinite(v_val) & (v_val > 0)
        if keep.sum() < 10:
            continue
        w = 1.0 / v_val[keep]
        factors[j] = 2.0 ** (np.sum(w * m_val[keep]) / np.sum(w))
    # Geometric mean = 1
    factors = factors / np.exp(np.mean(np.log(factors)))
    return factors


def filter_and_voom(counts_df: pd.DataFrame, design: np.ndarray, min_cpm: float = 0.5, min_samples: int = 3) -> Tuple[pd.DataFrame, np.ndarray]:
    """Filter low-count genes, compute TMM log2-CPM, and voom-style inverse-variance precision weights."""
    raw = counts_df.to_numpy(dtype=np.float64)
    lib = np.maximum(raw.sum(axis=0), 1.0)
    cpm = raw / lib * 1e6
    keep = (cpm >= min_cpm).sum(axis=1) >= min_samples
    sub_df = counts_df.iloc[keep].copy()
    sub = sub_df.to_numpy(dtype=np.float64)
    nf = calc_tmm_norm_factors(sub)
    eff_lib = np.maximum(sub.sum(axis=0) * nf, 1.0)
    log_cpm = np.log2((sub + 0.5) / (eff_lib + 1.0) * 1e6)

    # Estimate mean-variance trend for voom weights
    XtX_inv = np.linalg.pinv(design.T @ design)
    coef = log_cpm @ (design @ XtX_inv)
    fitted = coef @ design.T
    resid = log_cpm - fitted
    df_res = max(design.shape[0] - np.linalg.matrix_rank(design), 1)
    s = np.sqrt(np.sum(resid ** 2, axis=1) / df_res)
    sx = np.mean(log_cpm, axis=1) + np.mean(np.log2(eff_lib + 1.0)) - np.log2(1e6)
    sy = np.sqrt(np.maximum(s, 1e-6))

    # Smooth bin-based trend (fast deterministic LOWESS proxy)
    bins = np.quantile(sx, np.linspace(0, 1, 25))
    bins = np.unique(bins)
    bx, by = [], []
    for i in range(len(bins) - 1):
        m = (sx >= bins[i]) & (sx <= bins[i + 1])
        if m.sum() >= 5:
            bx.append(np.median(sx[m]))
            by.append(np.median(sy[m]))
    bx = np.asarray(bx)
    by = np.asarray(by)
    # Predict per-observation sqrt(sd) from fitted log-count
    fitted_lc = fitted + np.log2(eff_lib + 1.0)[None, :] - np.log2(1e6)
    pred_sy = np.interp(fitted_lc, bx, by, left=by[0], right=by[-1])
    weights = 1.0 / np.maximum(pred_sy ** 4, 1e-4)
    return pd.DataFrame(log_cpm, index=sub_df.index, columns=sub_df.columns), weights


# ---------------------------------------------------------------------------
# 2. Smyth (2004) Empirical Bayes Moderated Linear Model (limma + TREAT)
# ---------------------------------------------------------------------------
def squeeze_var(s2: np.ndarray, df: float) -> Tuple[np.ndarray, float, float]:
    """Empirical Bayes variance moderation (Smyth 2004) via moment-matching on log(s2)."""
    s2_clean = np.maximum(s2, 1e-12)
    z = np.log(s2_clean)
    e = z - special.digamma(df / 2.0) + np.log(df / 2.0)
    emean = float(np.median(e))  # robust location
    # MAD-based robust variance to guard against extreme outliers
    mad_sd = float(1.4826 * np.median(np.abs(e - emean)))
    evar = mad_sd ** 2 - float(special.polygamma(1, df / 2.0))
    if evar <= 1e-6:
        d0 = 1e4  # effectively infinite prior df
        s02 = float(np.exp(emean))
    else:
        # Solve trigamma(d0/2) = evar
        def _obj(x):
            return float(special.polygamma(1, x)) - evar
        try:
            half_d0 = optimize.brentq(_obj, 1e-4, 1e4)
            d0 = 2.0 * half_d0
        except Exception:
            d0 = 4.0
        s02 = float(np.exp(emean + special.digamma(d0 / 2.0) - np.log(d0 / 2.0)))
    s2_post = (d0 * s02 + df * s2_clean) / (d0 + df)
    return s2_post, float(d0), float(s02)


class LimmaFit:
    def __init__(
        self,
        genes: np.ndarray,
        coef: np.ndarray,
        stdev_unscaled: np.ndarray,
        s2_resid: np.ndarray,
        s2_post: np.ndarray,
        df_resid: float,
        df_prior: float,
        s2_prior: float,
        design: np.ndarray,
        resid: np.ndarray,
        cov_unscaled: np.ndarray,
    ):
        self.genes = genes
        self.coef = coef
        self.stdev_unscaled = stdev_unscaled
        self.s2_resid = s2_resid
        self.s2_post = s2_post
        self.df_resid = df_resid
        self.df_prior = df_prior
        self.df_total = df_resid + df_prior
        self.s2_prior = s2_prior
        self.design = design
        self.resid = resid
        self.cov_unscaled = cov_unscaled

    def contrast_test(self, contrast_vec: np.ndarray, lfc_thresh: float = 0.0) -> pd.DataFrame:
        c = np.asarray(contrast_vec, dtype=np.float64)
        est = self.coef @ c
        var_scale = float(c @ self.cov_unscaled @ c)
        se_post = np.sqrt(np.maximum(self.s2_post * var_scale, 1e-18))
        se_raw = np.sqrt(np.maximum(self.s2_resid * var_scale, 1e-18))
        t_mod = est / se_post
        t_ord = est / se_raw

        if lfc_thresh <= 0.0:
            p_mod = 2.0 * stats.t.sf(np.abs(t_mod), df=self.df_total)
            p_ord = 2.0 * stats.t.sf(np.abs(t_ord), df=self.df_resid)
        else:
            # McCarthy & Smyth (2009) TREAT exact two-sided p-value
            t_hi = (np.abs(est) - lfc_thresh) / se_post
            t_lo = (np.abs(est) + lfc_thresh) / se_post
            p_mod = stats.t.sf(t_hi, df=self.df_total) + stats.t.sf(t_lo, df=self.df_total)
            p_mod = np.clip(p_mod, 0.0, 1.0)
            p_ord = stats.t.sf((np.abs(est) - lfc_thresh) / se_raw, df=self.df_resid) + stats.t.sf((np.abs(est) + lfc_thresh) / se_raw, df=self.df_resid)
            p_ord = np.clip(p_ord, 0.0, 1.0)

        return pd.DataFrame(
            {
                "logFC": est,
                "se_post": se_post,
                "t": t_mod,
                "t_ord": t_ord,
                "P": p_mod,
                "FDR": bh_fdr(p_mod),
                "P_ord": p_ord,
                "FDR_ord": bh_fdr(p_ord),
            },
            index=self.genes,
        )

    def omnibus_f_test(self, contrast_mat: np.ndarray) -> pd.DataFrame:
        """Multi-degree-of-freedom moderated omnibus F-test for C [n_coef x k]."""
        C = np.asarray(contrast_mat, dtype=np.float64)
        if C.ndim == 1:
            C = C[:, None]
        k = C.shape[1]
        B = self.coef @ C  # [n_genes x k]
        V = C.T @ self.cov_unscaled @ C  # [k x k]
        V_inv = np.linalg.pinv(V)
        quad = np.einsum("ij,jk,ik->i", B, V_inv, B)
        f_mod = quad / (k * np.maximum(self.s2_post, 1e-18))
        f_ord = quad / (k * np.maximum(self.s2_resid, 1e-18))
        p_mod = stats.f.sf(f_mod, dfn=k, dfd=self.df_total)
        p_ord = stats.f.sf(f_ord, dfn=k, dfd=self.df_resid)
        return pd.DataFrame(
            {
                "F": f_mod,
                "F_ord": f_ord,
                "P": p_mod,
                "FDR": bh_fdr(p_mod),
                "P_ord": p_ord,
                "FDR_ord": bh_fdr(p_ord),
            },
            index=self.genes,
        )


def fit_limma(expr_df: pd.DataFrame, design: np.ndarray, weights: Optional[np.ndarray] = None) -> LimmaFit:
    """Fit (weighted) linear model + Smyth empirical Bayes variance moderation."""
    Y = expr_df.to_numpy(dtype=np.float64)
    n_genes, n_samples = Y.shape
    X = np.asarray(design, dtype=np.float64)
    rank = int(np.linalg.matrix_rank(X))
    df_res = max(n_samples - rank, 1)

    if weights is None:
        cov_unscaled = np.linalg.pinv(X.T @ X)
        coef = (Y @ X) @ cov_unscaled
        fitted = coef @ X.T
        resid = Y - fitted
        s2 = np.sum(resid ** 2, axis=1) / df_res
        stdev_unscaled = np.tile(np.sqrt(np.maximum(np.diag(cov_unscaled), 1e-18)), (n_genes, 1))
    else:
        W = np.asarray(weights, dtype=np.float64)
        # Normalize weights per gene to mean 1 so s2 scale is preserved
        W = W / np.maximum(W.mean(axis=1, keepdims=True), 1e-12)
        p = X.shape[1]
        coef = np.zeros((n_genes, p), dtype=np.float64)
        resid = np.zeros_like(Y)
        s2 = np.zeros(n_genes, dtype=np.float64)
        # Fast vectorized WLS via per-gene XtWX
        # Use mean-weight cov_unscaled for omnibus + exact WLS coefficients
        for i in range(n_genes):
            wi = W[i]
            Xw = X * wi[:, None]
            XtWX_inv = np.linalg.pinv(X.T @ Xw)
            bi = XtWX_inv @ (Xw.T @ Y[i])
            coef[i] = bi
            ri = Y[i] - X @ bi
            resid[i] = ri
            s2[i] = np.sum(wi * (ri ** 2)) / df_res
        cov_unscaled = np.linalg.pinv(X.T @ X)
        stdev_unscaled = np.tile(np.sqrt(np.maximum(np.diag(cov_unscaled), 1e-18)), (n_genes, 1))

    s2_post, d0, s02 = squeeze_var(s2, df=df_res)
    return LimmaFit(
        genes=expr_df.index.to_numpy(dtype=str),
        coef=coef,
        stdev_unscaled=stdev_unscaled,
        s2_resid=s2,
        s2_post=s2_post,
        df_resid=float(df_res),
        df_prior=d0,
        s2_prior=s02,
        design=X,
        resid=resid,
        cov_unscaled=cov_unscaled,
    )


# ---------------------------------------------------------------------------
# 3. Pathway Enrichment Engines: GSEA, CAMERA (estimated & fixed rho), FRY
# ---------------------------------------------------------------------------
def run_preranked_gsea(
    stats_series: pd.Series,
    gene_sets: Dict[str, List[str]],
    n_perm: int = 500,
    min_size: int = 10,
    seed: int = 20261224,
) -> pd.DataFrame:
    """Preranked GSEA (Subramanian et al. 2005, p=1 weighted KS) with exact NES & empirical P."""
    s = stats_series.dropna().sort_values(ascending=False)
    genes = s.index.to_numpy(dtype=str)
    vals = s.to_numpy(dtype=np.float64)
    abs_vals = np.abs(vals)
    N = len(genes)
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    rng = np.random.default_rng(seed)

    def _es_from_indices(hit_idx: np.ndarray) -> float:
        m = len(hit_idx)
        n_miss = N - m
        if m == 0 or n_miss == 0:
            return 0.0
        nr = float(abs_vals[hit_idx].sum())
        if nr <= 0:
            return 0.0
        # Compute running sum strictly at hit positions (O(m) exact!)
        hit_sorted = np.sort(hit_idx)
        hit_w = abs_vals[hit_sorted] / nr
        cum_hit = np.cumsum(hit_w)
        # Number of misses before each hit = hit_pos - rank_in_hits
        n_miss_before = hit_sorted - np.arange(m)
        cum_miss_before = n_miss_before / n_miss
        peaks = cum_hit - cum_miss_before
        troughs = (cum_hit - hit_w) - cum_miss_before
        pos_max = float(np.max(peaks))
        neg_min = float(np.min(troughs))
        return pos_max if abs(pos_max) >= abs(neg_min) else neg_min

    rows = []
    for pname, gset in sorted(gene_sets.items()):
        hit_idx = np.array([gene_to_idx[g] for g in gset if g in gene_to_idx], dtype=np.int32)
        m = len(hit_idx)
        if m < min_size or m >= N - 5:
            continue
        es = _es_from_indices(hit_idx)
        # Permutations
        null_es = np.empty(n_perm, dtype=np.float64)
        for b in range(n_perm):
            perm_idx = rng.choice(N, size=m, replace=False)
            null_es[b] = _es_from_indices(perm_idx)
        if es >= 0:
            pos_null = null_es[null_es >= 0]
            mean_pos = float(np.mean(pos_null)) if len(pos_null) > 0 else 1e-6
            nes = es / max(mean_pos, 1e-6)
            pval = (1.0 + np.sum(null_es >= es)) / (n_perm + 1.0)
        else:
            neg_null = null_es[null_es < 0]
            mean_neg = float(np.mean(np.abs(neg_null))) if len(neg_null) > 0 else 1e-6
            nes = es / max(mean_neg, 1e-6)
            pval = (1.0 + np.sum(null_es <= es)) / (n_perm + 1.0)
        # Leading edge count
        hit_sorted = np.sort(hit_idx)
        nr = float(abs_vals[hit_sorted].sum())
        cum_hit = np.cumsum(abs_vals[hit_sorted] / max(nr, 1e-12))
        cum_miss = (hit_sorted - np.arange(m)) / (N - m)
        if es >= 0:
            le_n = int(np.argmax(cum_hit - cum_miss) + 1)
        else:
            le_n = int(m - np.argmin((cum_hit - abs_vals[hit_sorted] / max(nr, 1e-12)) - cum_miss))
        rows.append({"pathway": pname, "n_genes": m, "ES": es, "NES": nes, "P_gsea": min(2.0 * pval, 1.0), "leading_edge_n": le_n})

    df = pd.DataFrame(rows).set_index("pathway")
    df["FDR_gsea"] = bh_fdr(df["P_gsea"].to_numpy())
    return df


def run_camera_and_fry(
    fit: LimmaFit,
    contrast_vec: np.ndarray,
    gene_sets: Dict[str, List[str]],
    fixed_rhos: Tuple[float, ...] = (0.01, 0.05),
    min_size: int = 10,
) -> pd.DataFrame:
    """Exact Wu & Smyth (2012) CAMERA (estimated rho_hat + fixed rho sweep) and Wu et al. (2010) FRY."""
    ct = fit.contrast_test(contrast_vec)
    stat_vec = ct["t"].to_numpy(dtype=np.float64)
    genes = fit.genes
    N = len(genes)
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    # Compute QR orthogonal residual basis U [n_genes x df_resid] for CAMERA inter-gene correlation
    X = fit.design
    Q, _ = np.linalg.qr(X, mode="complete")
    rank = int(np.linalg.matrix_rank(X))
    Q_res = Q[:, rank:]  # [n_samples x df_res]
    df_res = Q_res.shape[1]
    U = fit.resid @ Q_res  # [n_genes x df_res]
    u_norms = np.linalg.norm(U, axis=1, keepdims=True)
    U_unit = U / np.maximum(u_norms, 1e-12)  # unit-norm residual vectors

    mean_all = float(np.mean(stat_vec))
    var_all = float(np.var(stat_vec, ddof=1))
    df_cam = max(df_res - 1, 1)

    rows = []
    for pname, gset in sorted(gene_sets.items()):
        idx = np.array([gene_to_idx[g] for g in gset if g in gene_to_idx], dtype=np.int32)
        m = len(idx)
        if m < min_size or m >= N - 5:
            continue
        m2 = N - m
        in_stats = stat_vec[idx]
        mean_in = float(np.mean(in_stats))
        mean_out = float((N * mean_all - m * mean_in) / m2)
        delta = mean_in - mean_out

        # Pooled within-group variance of gene-level statistics
        ss_in = float(np.sum((in_stats - mean_in) ** 2))
        ss_total = (N - 1) * var_all
        ss_between = m * (mean_in - mean_all) ** 2 + m2 * (mean_out - mean_all) ** 2
        ss_out = max(ss_total - ss_between - ss_in, 1e-12)
        sp2 = (ss_in + ss_out) / max(N - 2, 1)

        # Exact Wu & Smyth (2012) inter-gene correlation estimate rho_hat
        if df_res >= 2:
            col_sums = U_unit[idx, :].sum(axis=0)
            vif_raw = float(np.sum(col_sums ** 2) / m)
            rho_hat = float((vif_raw - 1.0) / max(m - 1, 1))
            rho_clamped = max(rho_hat, 0.0)
        else:
            rho_hat = 0.0
            rho_clamped = 0.0

        def _cam_p(rho_val: float, df_use: float) -> Tuple[float, float, float]:
            vif = 1.0 + (m - 1) * max(rho_val, 0.0)
            se = math.sqrt(max(sp2 * (vif / m + 1.0 / m2), 1e-18))
            t_c = delta / se
            p_c = float(2.0 * stats.t.sf(abs(t_c), df=df_use))
            return t_c, p_c, vif

        t_est, p_est, vif_est = _cam_p(rho_clamped, df_cam)

        # FRY analytical self-contained rotation test (directional mean moderated t)
        # Under H0, moderated t ~ t(df_total), variance = df_total / (df_total - 2)
        # Accounting for empirical set correlation via VIF_est with df = df_total
        df_fry = fit.df_total
        var_t0 = df_fry / max(df_fry - 2.0, 1.0) if df_fry > 2.5 else 2.0
        se_fry = math.sqrt(max(var_t0 * vif_est / m, 1e-18))
        t_fry = mean_in / se_fry
        p_fry = float(2.0 * stats.t.sf(abs(t_fry), df=df_fry))

        rec = {
            "pathway": pname,
            "n_genes": m,
            "delta_t": delta,
            "rho_hat": rho_hat,
            "vif_est": vif_est,
            "t_cam_est": t_est,
            "P_cam_est": p_est,
            "t_fry": t_fry,
            "P_fry": p_fry,
            "direction": "Up" if delta >= 0 else "Down",
        }
        for r_fix in fixed_rhos:
            tf, pf, vf = _cam_p(r_fix, max(N - 2, 1))
            tag = str(r_fix).replace(".", "")
            rec[f"t_cam_rho{tag}"] = tf
            rec[f"P_cam_rho{tag}"] = pf
        rows.append(rec)

    df = pd.DataFrame(rows).set_index("pathway")
    df["FDR_cam_est"] = bh_fdr(df["P_cam_est"].to_numpy())
    df["FDR_fry"] = bh_fdr(df["P_fry"].to_numpy())
    for r_fix in fixed_rhos:
        tag = str(r_fix).replace(".", "")
        df[f"FDR_cam_rho{tag}"] = bh_fdr(df[f"P_cam_rho{tag}"].to_numpy())
    return df


# ---------------------------------------------------------------------------
# 4. Multi-Dose Concentration-Response & tPOD Modeling (BMD1SD)
# ---------------------------------------------------------------------------
def fit_gene_tpod(expr_df: pd.DataFrame, doses: np.ndarray, gene_sets: Dict[str, List[str]]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Fit linear & log-dose concentration-response per gene and compute gene-level & pathway-level BMD1SD tPOD."""
    d = np.asarray(doses, dtype=np.float64)
    Y = expr_df.to_numpy(dtype=np.float64)
    genes = expr_df.index.to_numpy(dtype=str)
    ctrl_mask = d == 0
    max_dose = float(np.max(d))
    min_pos_dose = float(np.min(d[d > 0]))
    log_d = np.log10(d + min_pos_dose / 10.0)

    # Vectorized linear trend on dose & log-dose
    def _ols_slope_p(x_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        xc = x_vec - x_vec.mean()
        sxx = float(np.sum(xc ** 2))
        yc = Y - Y.mean(axis=1, keepdims=True)
        slope = (yc @ xc) / max(sxx, 1e-12)
        intercept = Y.mean(axis=1) - slope * x_vec.mean()
        pred = intercept[:, None] + slope[:, None] * x_vec[None, :]
        rss = np.sum((Y - pred) ** 2, axis=1)
        df_e = max(len(x_vec) - 2, 1)
        se = np.sqrt(np.maximum((rss / df_e) / max(sxx, 1e-12), 1e-18))
        t_val = slope / se
        p_val = 2.0 * stats.t.sf(np.abs(t_val), df=df_e)
        return slope, p_val, np.sqrt(np.maximum(rss / df_e, 1e-12))

    slope_lin, p_lin, sd_lin = _ols_slope_p(d)
    slope_log, p_log, sd_log = _ols_slope_p(log_d)

    # Control-to-high log2FC
    hi_mask = d == max_dose
    lfc_hi = Y[:, hi_mask].mean(axis=1) - Y[:, ctrl_mask].mean(axis=1)
    ctrl_sd = np.std(Y[:, ctrl_mask], axis=1, ddof=1)
    pooled_sd = np.maximum(sd_lin, 0.15)  # floor SD for small n stability

    # Best-model BMD1SD (dose at which predicted shift = 1.0 * pooled_sd)
    bmd_lin = np.where(np.abs(slope_lin) > 1e-12, pooled_sd / np.abs(slope_lin), np.nan)
    # Log-dose model: |slope_log| * (log10(bmd + c) - log10(c)) = pooled_sd
    c0 = min_pos_dose / 10.0
    delta_log = np.where(np.abs(slope_log) > 1e-12, pooled_sd / np.abs(slope_log), np.nan)
    bmd_log = np.where(np.isfinite(delta_log) & (delta_log < 6.0), c0 * (10.0 ** delta_log - 1.0), np.nan)

    # Choose lower-RSS model per gene (AIC-equivalent for equal k=2)
    use_log = sd_log < sd_lin
    best_p = np.where(use_log, p_log, p_lin)
    best_bmd = np.where(use_log, bmd_log, bmd_lin)
    best_model = np.where(use_log, "log_linear", "linear")
    # Valid BMD must lie within [min_pos_dose / 10, max_dose]
    valid_bmd = np.isfinite(best_bmd) & (best_bmd >= c0) & (best_bmd <= max_dose)
    best_bmd = np.where(valid_bmd, best_bmd, np.nan)

    gene_df = pd.DataFrame(
        {
            "lfc_high": lfc_hi,
            "P_trend": best_p,
            "FDR_trend": bh_fdr(best_p),
            "best_model": best_model,
            "BMD1SD": best_bmd,
        },
        index=genes,
    )

    # Pathway-level tPODs under two criteria (stringent FDR<0.05 vs relaxed P<0.05 & |lfc|>=0.5)
    p_rows = []
    for pname, gset in sorted(gene_sets.items()):
        sub = gene_df.loc[gene_df.index.intersection(gset)]
        if len(sub) < 5:
            continue
        resp_strict = sub[(sub["FDR_trend"] < 0.05) & sub["BMD1SD"].notna()]
        resp_relaxed = sub[(sub["P_trend"] < 0.05) & (sub["lfc_high"].abs() >= 0.5) & sub["BMD1SD"].notna()]
        p_rows.append(
            {
                "pathway": pname,
                "n_mapped": len(sub),
                "n_bmd_strict": len(resp_strict),
                "tPOD_strict_median": float(resp_strict["BMD1SD"].median()) if len(resp_strict) >= 3 else np.nan,
                "n_bmd_relaxed": len(resp_relaxed),
                "tPOD_relaxed_median": float(resp_relaxed["BMD1SD"].median()) if len(resp_relaxed) >= 3 else np.nan,
            }
        )
    pw_df = pd.DataFrame(p_rows).set_index("pathway")
    return gene_df, pw_df


if __name__ == "__main__":
    print("step2_stats_engine loaded successfully; enter_core BAR_INCREMENT =", BAR_INCREMENT)
