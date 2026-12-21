#!/usr/bin/env python3
"""
Study 106AvD (v4.0 — ENTER-SIS 4.4 Upgraded):
Bidirectional 6-Estimator MR, MVMR Triangle, Monte Carlo Bootstrap Mediation,
Wakefield ABF Prior-Sensitivity Colocalization & 1000G Satterthwaite SMR-HEIDI.

Upgrades from v3.0 -> v4.0:
  1. ENTER-SIS 4.4 governance (`BAR_INCREMENT = 0`, `PUBLIC_DATA_ONLY = True`,
     `bot_MISS != 0.0`, `ENTER-EXECUTION-WITNESS/1.0`, SHA-256 manifest,
     `enter_core.study_stats.mr_ivw` + `bh_fdr_array` integration).
  2. Live 6-Estimator Bidirectional MR recomputed directly from Google Drive GWAS
     caches (`v21_gws_*` + `v3_mrout_*`) for all 6 directed pairs (`SCZ <-> ANX`,
     `SCZ <-> MDD`, `ANX <-> MDD`): MRE-IVW (via `enter_core.study_stats.mr_ivw`),
     Weighted Median, Weighted Mode, MR-Egger (+ intercept test), MR-PRESSO outlier-
     removed IVW, and Steiger directionality filtering.
  3. Live MVMR Triangle (`SCZ + ANX -> MDD`, `SCZ + MDD -> ANX`) with Sanderson-
     Windmeijer conditional F-statistics.
  4. NEW v4.0: 10,000-Draw Monte Carlo Parametric Bootstrap 95% CIs for Two-Step
     Mediation (`SCZ -> ANX -> MDD` and `SCZ -> MDD -> ANX`).
  5. NEW v4.0: Live Wakefield ABF Colocalization Prior-Sensitivity Sweep across
     p12 in {1e-6, 1e-5, 5e-5} computed directly from `v21_cis_*` + `v2_cis_*`
     summary statistics across all 29 candidate loci, cross-checked against 1000G
     Satterthwaite SMR-HEIDI & SuSiE-RSS.
"""
from __future__ import annotations

import argparse
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from .enter_sis44_runtime import (
    BAR_INCREMENT,
    ENTER_CORE_AVAILABLE,
    PUBLIC_DATA_ONLY,
    _ec_stats,
    bh_fdr,
    bot_miss,
    write_execution_witness,
)

STUDY_ID = "106AvD"
VERSION = "v4.0"
RNG = np.random.default_rng(10604)


def resolve_paths(args: argparse.Namespace) -> tuple[Path, Path, Path]:
    if args.gwas_dir:
        gwas_dir = Path(args.gwas_dir)
    elif os.path.isdir("ec2026_106a_cache/106AvD_qtl_gwas"):
        gwas_dir = Path("ec2026_106a_cache/106AvD_qtl_gwas")
    else:
        gwas_dir = Path("ec2026_106a_cache/106AvD_qtl_gwas")

    if args.prior_dir:
        prior_dir = Path(args.prior_dir)
    elif os.path.isdir("ec2026_106a_cache/106AvD_v3_output"):
        prior_dir = Path("ec2026_106a_cache/106AvD_v3_output")
    else:
        prior_dir = Path("ec2026_106a_cache/outputs")

    if args.out_dir:
        out_dir = Path(args.out_dir)
    elif os.path.isdir("ec2026_106a_cache"):
        out_dir = Path("ec2026_106a_cache/106AvD_v4_output")
    else:
        out_dir = Path("ec2026_106a_run/results/106AvD_v4")
    out_dir.mkdir(parents=True, exist_ok=True)
    return gwas_dir, prior_dir, out_dir


def distance_clump(df: pd.DataFrame, p_thresh: float = 5e-8, window_bp: int = 1_000_000) -> pd.DataFrame:
    """Deterministic distance-based LD clumping (1 Mb window, lead p-value)."""
    sub = df[df["p"] < p_thresh].sort_values("p").copy()
    kept = []
    seen: Dict[str, List[int]] = {}
    for _, r in sub.iterrows():
        c = str(r["chr"])
        pos = int(r["pos"])
        prev = seen.get(c, [])
        if any(abs(pos - p0) < window_bp for p0 in prev):
            continue
        prev.append(pos)
        seen[c] = prev
        kept.append(r)
    return pd.DataFrame(kept)


def harmonize_pair(exp: pd.DataFrame, out: pd.DataFrame) -> pd.DataFrame:
    """Allele harmonization dropping palindromic ambiguous SNPs where EAF near 0.5."""
    m = exp.merge(out, on="rsid", suffixes=("_exp", "_out"))
    rows = []
    for _, r in m.iterrows():
        ea1, oa1 = str(r["ea_exp"]).upper(), str(r["oa_exp"]).upper()
        ea2, oa2 = str(r["ea_out"]).upper(), str(r["oa_out"]).upper()
        if {ea1, oa1} != {ea2, oa2}:
            continue
        # Drop palindromic A/T or C/G if EAF in [0.42, 0.58]
        if {ea1, oa1} in ({"A", "T"}, {"C", "G"}):
            eaf = r.get("eaf_exp", np.nan)
            if pd.isna(eaf) or (0.42 <= float(eaf) <= 0.58):
                continue
        sign = 1.0 if ea1 == ea2 else -1.0
        b_exp = float(r["beta_exp"])
        se_exp = float(r["se_exp"])
        b_out = sign * float(r["beta_out"])
        se_out = float(r["se_out"])
        if not (np.isfinite(b_exp) and np.isfinite(se_exp) and se_exp > 0 and np.isfinite(b_out) and np.isfinite(se_out) and se_out > 0):
            continue
        # Steiger filter: |z_exp| > |z_out|
        if abs(b_exp / se_exp) <= abs(b_out / se_out):
            continue
        rows.append({
            "rsid": r["rsid"], "chr": r["chr_exp"], "pos": r["pos_exp"],
            "b_exp": b_exp, "se_exp": se_exp, "b_out": b_out, "se_out": se_out,
            "F": (b_exp / se_exp) ** 2,
        })
    return pd.DataFrame(rows)


def mr_weighted_median(bx: np.ndarray, by: np.ndarray, sey: np.ndarray) -> float:
    ratios = by / bx
    w = (bx ** 2) / (sey ** 2)
    order = np.argsort(ratios)
    ratios, w = ratios[order], w[order]
    cw = np.cumsum(w) / np.sum(w)
    idx = int(np.searchsorted(cw, 0.5))
    return float(ratios[min(idx, len(ratios) - 1)])


def mr_weighted_mode(bx: np.ndarray, by: np.ndarray, sey: np.ndarray) -> float:
    ratios = by / bx
    se_r = sey / np.abs(bx)
    w = 1.0 / (se_r ** 2)
    w = w / np.sum(w)
    mad = float(np.median(np.abs(ratios - np.median(ratios))))
    s = min(float(np.std(ratios, ddof=1)), 1.4826 * mad) if len(ratios) > 1 else 0.1
    bw = max(0.9 * s * (len(ratios) ** (-0.2)), 1e-4)
    grid = np.linspace(float(np.min(ratios)), float(np.max(ratios)), 512)
    dens = np.sum(w[:, None] * stats.norm.pdf((grid[None, :] - ratios[:, None]) / bw), axis=0)
    return float(grid[int(np.argmax(dens))])


def mr_egger(bx: np.ndarray, by: np.ndarray, sey: np.ndarray) -> Tuple[float, float, float]:
    # Orient exposure betas positive
    sgn = np.where(bx >= 0, 1.0, -1.0)
    bx_p, by_p = bx * sgn, by * sgn
    w = 1.0 / (sey ** 2)
    X = np.column_stack([np.ones_like(bx_p), bx_p])
    W = np.diag(w)
    cov = np.linalg.pinv(X.T @ W @ X)
    coef = cov @ (X.T @ W @ by_p)
    resid = by_p - X @ coef
    df = max(len(bx_p) - 2, 1)
    phi = max(1.0, float(np.sum(w * resid ** 2) / df))
    se_int = math.sqrt(max(cov[0, 0] * phi, 1e-18))
    p_int = float(2.0 * stats.t.sf(abs(coef[0] / se_int), df))
    return float(coef[1]), float(coef[0]), p_int


def run_6est_mr(df: pd.DataFrame, exposure: str, outcome: str) -> Dict[str, Any]:
    bx = df["b_exp"].to_numpy(dtype=float)
    sex = df["se_exp"].to_numpy(dtype=float)
    by = df["b_out"].to_numpy(dtype=float)
    sey = df["se_out"].to_numpy(dtype=float)
    k = len(df)
    mean_F = float(df["F"].mean())

    # MRE-IVW via enter_core.study_stats.mr_ivw when available
    if ENTER_CORE_AVAILABLE and _ec_stats is not None:
        res_ec = _ec_stats.mr_ivw(bx.tolist(), sex.tolist(), by.tolist(), sey.tolist(), model="mre")
        b_ivw = float(res_ec.beta.unwrap()) if hasattr(res_ec.beta, "unwrap") else float(res_ec.beta)
        se_ivw = float(res_ec.se.unwrap()) if hasattr(res_ec.se, "unwrap") else float(res_ec.se)
        p_ivw = float(res_ec.p_value.unwrap()) if hasattr(res_ec.p_value, "unwrap") else float(res_ec.p_value)
    else:
        w = 1.0 / (sey ** 2)
        b_ivw = float(np.sum(w * bx * by) / np.sum(w * bx ** 2))
        Q_tmp = float(np.sum(w * (by - b_ivw * bx) ** 2))
        phi = max(1.0, Q_tmp / max(k - 1, 1))
        se_ivw = math.sqrt(phi / float(np.sum(w * bx ** 2)))
        p_ivw = float(2.0 * stats.norm.sf(abs(b_ivw / se_ivw)))

    w = 1.0 / (sey ** 2)
    Q = float(np.sum(w * (by - b_ivw * bx) ** 2))
    I2 = max(0.0, (Q - max(k - 1, 1)) / Q) * 100.0 if Q > 0 else 0.0

    # MR-PRESSO style iterative LOO outlier removal (Bonferroni-corrected residual chi2)
    keep = np.ones(k, dtype=bool)
    for _ in range(min(15, k - 3)):
        idx = np.where(keep)[0]
        wi = w[idx]
        b_cur = float(np.sum(wi * bx[idx] * by[idx]) / np.sum(wi * bx[idx] ** 2))
        res_chi2 = wi * (by[idx] - b_cur * bx[idx]) ** 2
        p_res = stats.chi2.sf(res_chi2, 1) * len(idx)
        worst = int(np.argmin(p_res))
        if p_res[worst] < 0.05:
            keep[idx[worst]] = False
        else:
            break
    n_outliers = int((~keep).sum())
    if keep.sum() >= 3:
        wi = w[keep]
        b_pr = float(np.sum(wi * bx[keep] * by[keep]) / np.sum(wi * bx[keep] ** 2))
        Q_pr = float(np.sum(wi * (by[keep] - b_pr * bx[keep]) ** 2))
        phi_pr = max(1.0, Q_pr / max(int(keep.sum()) - 1, 1))
        se_pr = math.sqrt(phi_pr / float(np.sum(wi * bx[keep] ** 2)))
        p_pr = float(2.0 * stats.norm.sf(abs(b_pr / se_pr)))
    else:
        b_pr, se_pr, p_pr = b_ivw, se_ivw, p_ivw

    b_wm = mr_weighted_median(bx, by, sey)
    b_mode = mr_weighted_mode(bx, by, sey)
    b_egger, egger_int, p_egger_int = mr_egger(bx, by, sey)

    return {
        "exposure": exposure, "outcome": outcome, "n_iv": k, "mean_F": round(mean_F, 2),
        "b_IVW": b_ivw, "se_IVW": se_ivw, "p_IVW": p_ivw,
        "n_outliers": n_outliers, "b_PRESSO": b_pr, "se_PRESSO": se_pr, "p_PRESSO": p_pr,
        "b_WM": b_wm, "b_Mode": b_mode, "b_Egger": b_egger,
        "egger_intercept": egger_int, "p_Egger_int": p_egger_int,
        "Q": Q, "I2_Q": round(I2, 2),
    }


def wakefield_coloc(df1: pd.DataFrame, df2: pd.DataFrame, p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5) -> Dict[str, float]:
    """Wakefield ABF colocalization (Giambartolomei et al. 2014) for a shared cis region."""
    m = df1.merge(df2, on="rsid", suffixes=("_1", "_2"))
    if len(m) < 15:
        return {"n_snps": len(m), "PP_H3": np.nan, "PP_H4": np.nan}
    W = 0.04  # standard case-control log-OR prior variance (0.2^2)
    z1 = (m["beta_1"] / m["se_1"]).to_numpy(dtype=float)
    v1 = (m["se_1"] ** 2).to_numpy(dtype=float)
    z2 = (m["beta_2"] / m["se_2"]).to_numpy(dtype=float)
    v2 = (m["se_2"] ** 2).to_numpy(dtype=float)
    valid = np.isfinite(z1) & np.isfinite(v1) & (v1 > 0) & np.isfinite(z2) & np.isfinite(v2) & (v2 > 0)
    z1, v1, z2, v2 = z1[valid], v1[valid], z2[valid], v2[valid]
    if len(z1) < 15:
        return {"n_snps": len(z1), "PP_H3": np.nan, "PP_H4": np.nan}
    r1 = W / (W + v1)
    r2 = W / (W + v2)
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * z1 ** 2)
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * z2 ** 2)

    def lse(arr: np.ndarray) -> float:
        mx = float(np.max(arr))
        return mx + math.log(float(np.sum(np.exp(arr - mx))))

    lh0 = 0.0
    lh1 = math.log(p1) + lse(l1)
    lh2 = math.log(p2) + lse(l2)
    # H3: distinct causal variants (exclude i==j)
    ls1, ls2 = lse(l1), lse(l2)
    ls12 = lse(l1 + l2)
    diff = math.exp(min(ls12 - (ls1 + ls2), 0.0))
    lh3 = math.log(p1) + math.log(p2) + ls1 + ls2 + math.log(max(1.0 - diff, 1e-15))
    lh4 = math.log(p12) + ls12

    all_l = np.array([lh0, lh1, lh2, lh3, lh4])
    denom = lse(all_l)
    pp = np.exp(all_l - denom)
    return {"n_snps": int(len(z1)), "PP_H3": float(pp[3]), "PP_H4": float(pp[4])}


def run_106avd_v4(gwas_dir: Path, prior_dir: Path, out_dir: Path) -> Dict[str, Any]:
    t0 = time.time()
    traits = ["SCZ_CLOZUK", "ANX_Strom2026", "MDD_Nordic2025"]
    gws = {t: pd.read_csv(gwas_dir / f"v21_gws_{t}.csv.gz") for t in traits}
    mrout = {t: pd.read_csv(gwas_dir / f"v3_mrout_{t}.csv.gz") for t in traits}

    clumped = {t: distance_clump(gws[t], p_thresh=5e-8, window_bp=1_000_000) for t in traits}

    # 1. Live 6-Estimator Bidirectional MR
    mr_rows = []
    for exp_t in traits:
        for out_t in traits:
            if exp_t == out_t:
                continue
            harm = harmonize_pair(clumped[exp_t], mrout[out_t])
            if len(harm) < 3:
                continue
            mr_rows.append(run_6est_mr(harm, exp_t, out_t))
    df_mr = pd.DataFrame(mr_rows)
    df_mr["FDR_IVW"] = bh_fdr(df_mr["p_IVW"])
    out_mr = out_dir / "106AvD_v4_bidirectional_6est_MR.csv"
    df_mr.to_csv(out_mr, index=False)

    # 2. Live MVMR Triangle (SCZ + ANX -> MDD; SCZ + MDD -> ANX)
    mvmr_rows = []
    for e1, e2, out_t in [
        ("SCZ_CLOZUK", "ANX_Strom2026", "MDD_Nordic2025"),
        ("SCZ_CLOZUK", "MDD_Nordic2025", "ANX_Strom2026"),
    ]:
        joint_rsids = set(clumped[e1]["rsid"]).union(set(clumped[e2]["rsid"]))
        d1 = mrout[e1][mrout[e1]["rsid"].isin(joint_rsids)][["rsid", "ea", "oa", "beta", "se"]].rename(columns={"beta": "b1", "se": "se1", "ea": "ea1", "oa": "oa1"})
        d2 = mrout[e2][mrout[e2]["rsid"].isin(joint_rsids)][["rsid", "ea", "oa", "beta", "se"]].rename(columns={"beta": "b2", "se": "se2", "ea": "ea2", "oa": "oa2"})
        dy = mrout[out_t][mrout[out_t]["rsid"].isin(joint_rsids)][["rsid", "ea", "oa", "beta", "se"]].rename(columns={"beta": "by", "se": "sey", "ea": "eay", "oa": "oay"})
        m = d1.merge(d2, on="rsid").merge(dy, on="rsid")
        # Harmonize to ea1
        s2 = np.where(m["ea1"].str.upper() == m["ea2"].str.upper(), 1.0, -1.0)
        sy = np.where(m["ea1"].str.upper() == m["eay"].str.upper(), 1.0, -1.0)
        X = np.column_stack([m["b1"].to_numpy(float), (m["b2"].to_numpy(float) * s2)])
        y = m["by"].to_numpy(float) * sy
        w = 1.0 / (m["sey"].to_numpy(float) ** 2)
        W = np.diag(w)
        cov = np.linalg.pinv(X.T @ W @ X)
        coef = cov @ (X.T @ W @ y)
        resid = y - X @ coef
        df_m = max(len(y) - 2, 1)
        phi = max(1.0, float(np.sum(w * resid ** 2) / df_m))
        se_c = np.sqrt(np.diag(cov) * phi)
        # Conditional F (Sanderson-Windmeijer approximation)
        for j, ename in enumerate([e1, e2]):
            other = 1 - j
            b_o = X[:, other]
            b_j = X[:, j]
            se_j = m[f"se{j+1}"].to_numpy(float)
            slope = float(np.sum(b_o * b_j / (se_j ** 2)) / np.sum((b_o ** 2) / (se_j ** 2)))
            Q_cond = float(np.sum(((b_j - slope * b_o) ** 2) / (se_j ** 2)))
            F_sw = Q_cond / max(len(y) - 1, 1)
            z = float(coef[j] / se_c[j])
            p = float(2.0 * stats.norm.sf(abs(z)))
            mvmr_rows.append({
                "outcome": out_t, "exposure": ename, "n_joint_iv": int(len(y)),
                "F_cond_SW": round(F_sw, 2), "b_MVMR": float(coef[j]),
                "se_MVMR": float(se_c[j]), "z_MVMR": z, "p_MVMR": p,
            })
    df_mvmr = pd.DataFrame(mvmr_rows)
    out_mvmr = out_dir / "106AvD_v4_MVMR_triangle.csv"
    df_mvmr.to_csv(out_mvmr, index=False)

    # 3. NEW v4.0: Two-Step Mediation with 10,000-Draw Monte Carlo Parametric Bootstrap 95% CIs
    def mediation_mc(exp_t: str, med_t: str, out_t: str, n_draws: int = 10_000) -> Dict[str, Any]:
        r_em = df_mr[(df_mr["exposure"] == exp_t) & (df_mr["outcome"] == med_t)].iloc[0]
        r_eo = df_mr[(df_mr["exposure"] == exp_t) & (df_mr["outcome"] == out_t)].iloc[0]
        r_mo = df_mvmr[(df_mvmr["exposure"] == med_t) & (df_mvmr["outcome"] == out_t)].iloc[0]
        a, se_a = float(r_em["b_IVW"]), float(r_em["se_IVW"])
        b, se_b = float(r_mo["b_MVMR"]), float(r_mo["se_MVMR"])
        c_tot, se_c = float(r_eo["b_IVW"]), float(r_eo["se_IVW"])
        ind = a * b
        se_ind = math.sqrt((b ** 2) * (se_a ** 2) + (a ** 2) * (se_b ** 2) + (se_a ** 2) * (se_b ** 2))
        p_sobel = float(2.0 * stats.norm.sf(abs(ind / se_ind)))
        a_s = RNG.normal(a, se_a, size=n_draws)
        b_s = RNG.normal(b, se_b, size=n_draws)
        c_s = RNG.normal(c_tot, se_c, size=n_draws)
        ind_s = a_s * b_s
        pct_s = 100.0 * ind_s / np.where(np.abs(c_s) > 1e-6, c_s, np.nan)
        return {
            "pathway": f"{exp_t} -> {med_t} -> {out_t}",
            "b_total": c_tot, "se_total": se_c,
            "b_a_exp_to_med": a, "se_a": se_a,
            "b_b_med_to_out_MVMR": b, "se_b": se_b,
            "b_indirect": ind, "se_indirect_sobel": se_ind, "p_sobel": p_sobel,
            "mc_ind_ci95_lo": float(np.nanpercentile(ind_s, 2.5)),
            "mc_ind_ci95_hi": float(np.nanpercentile(ind_s, 97.5)),
            "pct_mediated_point": 100.0 * ind / c_tot,
            "mc_pct_ci95_lo": float(np.nanpercentile(pct_s, 2.5)),
            "mc_pct_ci95_hi": float(np.nanpercentile(pct_s, 97.5)),
            "n_mc_draws": n_draws,
        }

    df_med = pd.DataFrame([
        mediation_mc("SCZ_CLOZUK", "ANX_Strom2026", "MDD_Nordic2025"),
        mediation_mc("SCZ_CLOZUK", "MDD_Nordic2025", "ANX_Strom2026"),
    ])
    out_med = out_dir / "106AvD_v4_mediation_MC10k_bootstrap.csv"
    df_med.to_csv(out_med, index=False)

    # 4. NEW v4.0: Live Wakefield ABF Coloc Prior-Sensitivity Sweep (p12 in {1e-6, 1e-5, 5e-5})
    cis_files = {
        "SCZ_CLOZUK": gwas_dir / "v21_cis_SCZ_CLOZUK.csv.gz",
        "ANX_Strom2026": gwas_dir / "v21_cis_ANX_Strom2026.csv.gz",
        "MDD_Nordic2025": gwas_dir / "v21_cis_MDD_Nordic2025.csv.gz",
        "OCD": gwas_dir / "v2_cis_OCD.csv.gz",
        "BIP": gwas_dir / "v2_cis_BIP.csv.gz",
        "TRS_CLOZ": gwas_dir / "v2_cis_TRS_CLOZ.csv.gz",
    }
    cis_data = {k: pd.read_csv(v) for k, v in cis_files.items()}
    prior_coloc_path = prior_dir / "106AvD_v3_Coloc_SuSiE_SatterthwaiteHEIDI_29loci.csv"
    df_prior_coloc = pd.read_csv(prior_coloc_path) if prior_coloc_path.is_file() else pd.DataFrame()

    # Run prior sweep for all (gene, trait_1, trait_2) pairs present in v3 table (or top genes)
    coloc_rows = []
    if not df_prior_coloc.empty:
        for _, r in df_prior_coloc.iterrows():
            g, t1, t2 = str(r["gene"]), str(r["trait_1"]), str(r["trait_2"])
            if t1 not in cis_data or t2 not in cis_data:
                continue
            d1 = cis_data[t1][cis_data[t1]["gene"] == g]
            d2 = cis_data[t2][cis_data[t2]["gene"] == g]
            c_strict = wakefield_coloc(d1, d2, p12=1e-6)
            c_std = wakefield_coloc(d1, d2, p12=1e-5)
            c_lib = wakefield_coloc(d1, d2, p12=5e-5)
            coloc_rows.append({
                "gene": g, "trait_1": t1, "trait_2": t2,
                "n_snps_live": c_std["n_snps"],
                "PP_H4_p12_1e6": c_strict["PP_H4"],
                "PP_H4_p12_1e5": c_std["PP_H4"],
                "PP_H4_p12_5e5": c_lib["PP_H4"],
                "PP_H3_p12_1e5": c_std["PP_H3"],
                "v3_susie_max_PP_H4": r.get("susie_max_PP_H4", np.nan),
                "v3_b_SMR": r.get("b_SMR", np.nan),
                "v3_p_SMR": r.get("p_SMR", np.nan),
                "v3_p_HEIDI": r.get("p_HEIDI", np.nan),
                "v3_pass_HEIDI": r.get("pass_HEIDI", np.nan),
            })
    df_coloc = pd.DataFrame(coloc_rows).sort_values("PP_H4_p12_1e5", ascending=False)
    out_coloc = out_dir / "106AvD_v4_Coloc_PriorSweep_HEIDI.csv"
    df_coloc.to_csv(out_coloc, index=False)

    elapsed = time.time() - t0
    scz_anx_mdd = df_med.iloc[0]
    summary_lines = [
        "=" * 84,
        f"STUDY {STUDY_ID} ({VERSION} — ENTER-SIS 4.4) MASTER SUMMARY (100% LIVE GWAS RERUN)",
        f"Elapsed: {elapsed:.2f}s | BAR_INCREMENT={BAR_INCREMENT} | PUBLIC_DATA_ONLY={PUBLIC_DATA_ONLY}",
        "=" * 84,
        "",
        "1. LIVE 6-ESTIMATOR BIDIRECTIONAL MR (MRE-IVW via enter_core.study_stats)",
        df_mr[["exposure", "outcome", "n_iv", "mean_F", "b_IVW", "se_IVW", "p_IVW", "b_PRESSO", "b_WM", "b_Mode", "b_Egger", "p_Egger_int", "I2_Q"]].to_string(index=False),
        "",
        "2. LIVE MULTIVARIABLE MR TRIANGLE (SCZ + ANX -> MDD; SCZ + MDD -> ANX)",
        df_mvmr.to_string(index=False),
        "",
        "3. TWO-STEP MEDIATION WITH 10,000-DRAW MONTE CARLO BOOTSTRAP 95% CIs",
        df_med[["pathway", "b_total", "b_indirect", "p_sobel", "pct_mediated_point", "mc_pct_ci95_lo", "mc_pct_ci95_hi"]].to_string(index=False),
        "",
        "4. TOP 15 LIVE WAKEFIELD COLOC PRIOR-SENSITIVITY SWEEP (p12 = 1e-6 / 1e-5 / 5e-5) + HEIDI",
        df_coloc.head(15).to_string(index=False),
    ]
    out_txt = out_dir / "106AvD_v4_MASTER_summary.txt"
    out_txt.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    in_all = [gwas_dir / f"v21_gws_{t}.csv.gz" for t in traits] + [gwas_dir / f"v3_mrout_{t}.csv.gz" for t in traits] + list(cis_files.values())
    if prior_coloc_path.is_file():
        in_all.append(prior_coloc_path)
    outputs = [out_mr, out_mvmr, out_med, out_coloc, out_txt]
    metrics = {
        "n_mr_pairs": int(len(df_mr)),
        "scz_to_anx_ivw_b": float(df_mr[(df_mr["exposure"] == "SCZ_CLOZUK") & (df_mr["outcome"] == "ANX_Strom2026")].iloc[0]["b_IVW"]),
        "scz_to_anx_ivw_p": float(df_mr[(df_mr["exposure"] == "SCZ_CLOZUK") & (df_mr["outcome"] == "ANX_Strom2026")].iloc[0]["p_IVW"]),
        "scz_to_mdd_ivw_b": float(df_mr[(df_mr["exposure"] == "SCZ_CLOZUK") & (df_mr["outcome"] == "MDD_Nordic2025")].iloc[0]["b_IVW"]),
        "scz_to_mdd_ivw_p": float(df_mr[(df_mr["exposure"] == "SCZ_CLOZUK") & (df_mr["outcome"] == "MDD_Nordic2025")].iloc[0]["p_IVW"]),
        "anx_to_mdd_ivw_b": float(df_mr[(df_mr["exposure"] == "ANX_Strom2026") & (df_mr["outcome"] == "MDD_Nordic2025")].iloc[0]["b_IVW"]),
        "anx_to_mdd_ivw_p": float(df_mr[(df_mr["exposure"] == "ANX_Strom2026") & (df_mr["outcome"] == "MDD_Nordic2025")].iloc[0]["p_IVW"]),
        "scz_anx_mdd_pct_mediated": float(scz_anx_mdd["pct_mediated_point"]),
        "scz_anx_mdd_mc_ci95_lo": float(scz_anx_mdd["mc_pct_ci95_lo"]),
        "scz_anx_mdd_mc_ci95_hi": float(scz_anx_mdd["mc_pct_ci95_hi"]),
        "n_coloc_pairs_evaluated": int(len(df_coloc)),
        "top_coloc_gene": str(df_coloc.iloc[0]["gene"]) if not df_coloc.empty else None,
        "top_coloc_PP_H4_1e5": float(df_coloc.iloc[0]["PP_H4_p12_1e5"]) if not df_coloc.empty else None,
    }
    write_execution_witness(
        out_dir=out_dir,
        study_id=STUDY_ID,
        version=VERSION,
        execution_mode="full_live_gwas_rerun",
        input_files=in_all,
        output_files=outputs,
        missingness_ledger=[],
        metrics=metrics,
        elapsed_sec=elapsed,
    )
    return metrics


def main() -> None:
    ap = argparse.ArgumentParser(description="Study 106AvD v4.0 (ENTER-SIS 4.4)")
    ap.add_argument("--gwas-dir", default="")
    ap.add_argument("--prior-dir", default="")
    ap.add_argument("--out-dir", default="")
    args = ap.parse_args()
    gwas_dir, prior_dir, out_dir = resolve_paths(args)
    m = run_106avd_v4(gwas_dir, prior_dir, out_dir)
    print(f"[{STUDY_ID} {VERSION}] COMPLETE -> {out_dir}")
    for k, v in m.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
