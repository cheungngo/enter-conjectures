"""Statistical inference engine for Suite 110D integrating cheungngo/enter-genomics algorithms."""

from __future__ import annotations

from pathlib import Path

import math
import os
import sys
from typing import Any, Sequence

import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests

import tempfile
_EG_SRC = os.environ.get("ENTER_GENOMICS_SRC", str(Path(tempfile.gettempdir()) / "enter-genomics" / "src"))
if os.path.isdir(_EG_SRC) and _EG_SRC not in sys.path:
    sys.path.insert(0, _EG_SRC)

from enter_genomics.algorithms.cross_ancestry import shared_single_signal_marginal_abf  # noqa: E402
from enter_genomics.design.longitudinal import separate_within_vs_between_arm  # noqa: E402
from enter_genomics.diagnostics.kernels import (  # noqa: E402
    acat_combine,
    correlated_stouffer_z,
    partial_correlation,
)
from enter_genomics.extensions.cellular_spatial import donor_pseudobulk_contrast  # noqa: E402
from enter_genomics.extensions.epigenomics import ewas_inflation_audit  # noqa: E402
from enter_genomics.extensions.pharmacovigilance import (  # noqa: E402
    PharmacovigilanceCount,
    PharmacovigilanceStatus,
    compute_ror_safe,
)
from enter_genomics.governance.hypothesis_policy import (  # noqa: E402
    ComponentSupportState,
    LogicalOperator,
    evaluate_compound_claim,
)
from enter_genomics.validation.predictive import (  # noqa: E402
    audit_feature_leakage,
    roc_auc_with_degeneracy_flags,
)


def bh_fdr(p_values: Sequence[float | None]) -> list[float | None]:
    """Benjamini-Hochberg FDR preserving None entries (never imputing missing p-values)."""
    idx = [i for i, p in enumerate(p_values) if p is not None and math.isfinite(p)]
    out: list[float | None] = [None] * len(p_values)
    if not idx:
        return out
    vals = [min(max(float(p_values[i]), 0.0), 1.0) for i in idx]
    _, qvals, _, _ = multipletests(vals, alpha=0.05, method="fdr_bh")
    for i, q in zip(idx, qvals):
        out[i] = float(q)
    return out


def hedges_g_ci(x_case: np.ndarray, x_ctrl: np.ndarray) -> dict[str, Any]:
    """Hedges' g with Welch t-test, Mann-Whitney U, and 95% analytical CI."""
    x1 = np.asarray(x_case, dtype=float)
    x0 = np.asarray(x_ctrl, dtype=float)
    x1 = x1[np.isfinite(x1)]
    x0 = x0[np.isfinite(x0)]
    n1, n0 = len(x1), len(x0)
    if n1 < 2 or n0 < 2:
        return {
            "n_case": int(n1),
            "n_ctrl": int(n0),
            "hedges_g": None,
            "ci95_low": None,
            "ci95_high": None,
            "mean_diff": None,
            "welch_t": None,
            "welch_p": None,
            "mwu_p": None,
        }
    m1, m0 = float(np.mean(x1)), float(np.mean(x0))
    v1, v0 = float(np.var(x1, ddof=1)), float(np.var(x0, ddof=1))
    sp = math.sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / max(n1 + n0 - 2, 1))
    if sp == 0.0:
        g = 0.0
        se_g = 0.0
    else:
        df = n1 + n0 - 2
        J = 1.0 - 3.0 / max(4.0 * df - 1.0, 1.0)
        g = ((m1 - m0) / sp) * J
        se_g = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    t_stat, p_val = stats.ttest_ind(x1, x0, equal_var=False)
    try:
        _, mwu_p = stats.mannwhitneyu(x1, x0, alternative="two-sided")
    except Exception:
        mwu_p = float(p_val)
    return {
        "n_case": int(n1),
        "n_ctrl": int(n0),
        "mean_case": m1,
        "mean_ctrl": m0,
        "mean_diff": m1 - m0,
        "hedges_g": float(g),
        "se_g": float(se_g),
        "ci95_low": float(g - 1.96 * se_g),
        "ci95_high": float(g + 1.96 * se_g),
        "welch_t": float(t_stat) if math.isfinite(t_stat) else None,
        "welch_p": float(p_val) if math.isfinite(p_val) else None,
        "mwu_p": float(mwu_p) if math.isfinite(mwu_p) else None,
    }


def ivw_meta_analysis(effects: Sequence[float], ses: Sequence[float]) -> dict[str, Any]:
    """Fixed-effect inverse-variance weighted meta-analysis with Cochran's Q and I^2."""
    b = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    mask = np.isfinite(b) & np.isfinite(s) & (s > 0)
    b, s = b[mask], s[mask]
    k = len(b)
    if k == 0:
        return {"k": 0, "beta": None, "se": None, "z": None, "p": None, "Q": None, "I2": None}
    w = 1.0 / (s * s)
    beta = float(np.sum(w * b) / np.sum(w))
    se = float(math.sqrt(1.0 / np.sum(w)))
    z = beta / se if se > 0 else 0.0
    p = float(2.0 * stats.norm.sf(abs(z)))
    Q = float(np.sum(w * (b - beta) ** 2))
    df = max(k - 1, 1)
    q_p = float(stats.chi2.sf(Q, df)) if k > 1 else 1.0
    I2 = float(max(0.0, (Q - (k - 1)) / Q) * 100.0) if (k > 1 and Q > 0) else 0.0
    return {
        "k": int(k),
        "beta": beta,
        "se": se,
        "ci95_low": beta - 1.96 * se,
        "ci95_high": beta + 1.96 * se,
        "z": z,
        "p": p,
        "Q": Q,
        "Q_p": q_p,
        "I2_pct": I2,
    }


def wakefield_log_abf(beta: np.ndarray, se: np.ndarray, W: float = 0.04) -> np.ndarray:
    """Wakefield approximate Bayes factor (log scale) for GWAS/eQTL colocalization."""
    V = np.square(np.asarray(se, dtype=float))
    z2 = np.square(np.asarray(beta, dtype=float)) / np.maximum(V, 1e-18)
    r = W / (W + V)
    return 0.5 * (np.log(1.0 - r) + r * z2)


def coloc_abf_grid(
    beta1: np.ndarray,
    se1: np.ndarray,
    beta2: np.ndarray,
    se2: np.ndarray,
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12_grid: Sequence[float] = (1e-6, 1e-5, 1e-4),
    W1: float = 0.04,
    W2: float = 0.04,
) -> dict[str, Any]:
    """Giambartolomei/Wakefield coloc.abf across p12 prior grid + enter-genomics shared_single_signal_marginal_abf."""
    b1 = np.asarray(beta1, dtype=float)
    s1 = np.asarray(se1, dtype=float)
    b2 = np.asarray(beta2, dtype=float)
    s2 = np.asarray(se2, dtype=float)
    ok = np.isfinite(b1) & np.isfinite(s1) & (s1 > 0) & np.isfinite(b2) & np.isfinite(s2) & (s2 > 0)
    b1, s1, b2, s2 = b1[ok], s1[ok], b2[ok], s2[ok]
    n_snps = len(b1)
    if n_snps < 5:
        return {"n_snps": int(n_snps), "status": "INSUFFICIENT_COVERAGE", "grid": {}}

    l1 = wakefield_log_abf(b1, s1, W=W1)
    l2 = wakefield_log_abf(b2, s2, W=W2)

    def _logsumexp(a: np.ndarray) -> float:
        m = float(np.max(a))
        return m + math.log(float(np.sum(np.exp(a - m))))

    ls1 = _logsumexp(l1)
    ls2 = _logsumexp(l2)
    ls12 = _logsumexp(l1 + l2)
    # log(sum_{i!=j} exp(l1_i + l2_j)) = log(exp(ls1+ls2) - exp(ls12))
    diff_exp = math.exp(min(ls12 - (ls1 + ls2), 0.0))
    ls_h3 = (ls1 + ls2) + math.log(max(1.0 - diff_exp, 1e-15))

    grid_out: dict[str, dict[str, float]] = {}
    for p12 in p12_grid:
        all_h = np.array(
            [
                0.0,
                math.log(p1) + ls1,
                math.log(p2) + ls2,
                math.log(p1) + math.log(p2) + ls_h3,
                math.log(p12) + ls12,
            ],
            dtype=float,
        )
        denom = _logsumexp(all_h)
        pp = np.exp(all_h - denom)
        grid_out[f"{p12:.0e}"] = {
            "PP.H0": float(pp[0]),
            "PP.H1": float(pp[1]),
            "PP.H2": float(pp[2]),
            "PP.H3": float(pp[3]),
            "PP.H4": float(pp[4]),
        }

    # Also compute enter_genomics shared_single_signal_marginal_abf diagnostic
    eg_abf = shared_single_signal_marginal_abf(l1.tolist(), l2.tolist())
    return {
        "n_snps": int(n_snps),
        "status": "COMPUTED",
        "grid": grid_out,
        "enter_genomics_marginal_abf": eg_abf,
    }


def wald_mr_fieller_ar(
    bx: float,
    sex: float,
    by: float,
    sey: float,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Single-instrument Wald ratio MR with F-statistic, Anderson-Rubin p-value, and Fieller 95% CI."""
    if sex <= 0 or sey <= 0 or bx == 0:
        return {"status": "INVALID_INSTRUMENT", "F_stat": 0.0}
    F_stat = (bx / sex) ** 2
    beta_mr = by / bx
    se_delta = math.sqrt((sey / bx) ** 2 + (by * sex / (bx * bx)) ** 2)
    z_wald = beta_mr / se_delta if se_delta > 0 else 0.0
    p_wald = float(2.0 * stats.norm.sf(abs(z_wald)))
    # Anderson-Rubin test for H0: beta = 0 is simply testing by = 0
    z_ar = by / sey
    p_ar = float(2.0 * stats.norm.sf(abs(z_ar)))

    # Fieller CI for ratio by / bx
    z_crit = float(stats.norm.ppf(1.0 - alpha / 2.0))
    z2 = z_crit * z_crit
    a_coef = bx * bx - z2 * sex * sex
    b_coef = -2.0 * bx * by
    c_coef = by * by - z2 * sey * sey
    disc = b_coef * b_coef - 4.0 * a_coef * c_coef
    fieller_bounded = bool(a_coef > 0 and disc >= 0)
    if fieller_bounded:
        r1 = (-b_coef - math.sqrt(disc)) / (2.0 * a_coef)
        r2 = (-b_coef + math.sqrt(disc)) / (2.0 * a_coef)
        fieller_ci = [float(min(r1, r2)), float(max(r1, r2))]
    else:
        fieller_ci = None

    return {
        "status": "COMPUTED",
        "F_stat": float(F_stat),
        "weak_instrument": bool(F_stat < 10.0),
        "beta_wald": float(beta_mr),
        "se_delta": float(se_delta),
        "ci95_delta": [float(beta_mr - 1.96 * se_delta), float(beta_mr + 1.96 * se_delta)],
        "p_wald": p_wald,
        "p_anderson_rubin": p_ar,
        "fieller_bounded": fieller_bounded,
        "fieller_ci95": fieller_ci,
    }


def reversal_concordance_perm(
    beta_als: np.ndarray,
    beta_int: np.ndarray,
    n_perm: int = 1000,
    seed: int = 2026110,
) -> dict[str, Any]:
    """Compute R_reversal = -Spearman_rho(beta_ALS, beta_intervention) with 1,000 permutations & bootstrap CI."""
    a = np.asarray(beta_als, dtype=float)
    b = np.asarray(beta_int, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    n = len(a)
    if n < 5:
        return {"n_genes": int(n), "R_reversal": None, "perm_p": None, "ci95_low": None, "ci95_high": None}
    rho, sp_p = stats.spearmanr(a, b)
    r_rev = float(-rho)
    rng = np.random.default_rng(seed)
    perm_vals = np.empty(n_perm, dtype=float)
    boot_vals = np.empty(n_perm, dtype=float)
    ra = stats.rankdata(a)
    rb = stats.rankdata(b)
    ra_c = ra - ra.mean()
    ra_n = np.linalg.norm(ra_c)
    for i in range(n_perm):
        perm_b = rng.permutation(rb)
        pb_c = perm_b - perm_b.mean()
        denom = ra_n * np.linalg.norm(pb_c)
        perm_vals[i] = -(float(np.dot(ra_c, pb_c)) / denom) if denom > 0 else 0.0
        idx = rng.integers(0, n, size=n)
        r_b, _ = stats.spearmanr(a[idx], b[idx])
        boot_vals[i] = -float(r_b) if math.isfinite(r_b) else 0.0
    perm_p = float((np.sum(np.abs(perm_vals) >= abs(r_rev)) + 1) / (n_perm + 1))
    opp_dir = float(np.mean(np.sign(a) * np.sign(b) < 0))
    return {
        "n_genes": int(n),
        "R_reversal": r_rev,
        "spearman_p": float(sp_p),
        "perm_p": perm_p,
        "n_perm": int(n_perm),
        "ci95_low": float(np.percentile(boot_vals, 2.5)),
        "ci95_high": float(np.percentile(boot_vals, 97.5)),
        "opposite_direction_fraction": opp_dir,
    }


__all__ = [
    "acat_combine",
    "audit_feature_leakage",
    "bh_fdr",
    "coloc_abf_grid",
    "ComponentSupportState",
    "compute_ror_safe",
    "correlated_stouffer_z",
    "donor_pseudobulk_contrast",
    "evaluate_compound_claim",
    "ewas_inflation_audit",
    "hedges_g_ci",
    "ivw_meta_analysis",
    "LogicalOperator",
    "partial_correlation",
    "PharmacovigilanceCount",
    "PharmacovigilanceStatus",
    "reversal_concordance_perm",
    "roc_auc_with_degeneracy_flags",
    "separate_within_vs_between_arm",
    "wald_mr_fieller_ar",
]
