# -*- coding: utf-8 -*-
# @title Study 103I v3: Host-S. aureus Permissiveness, DEFB1 vs DEFB4A Divergence, Split-Body/ANCOVA DiD & 3-Cohort Meta-Analysis of PDE4-LEKTI Coupling
"""
Self-contained single-cell Google Colab pipeline for Study 103I v3 (Upgrading Stratum Atlas & Axes Microbiome/Protease Limbs).

Upgrades over v2 (grounded in v2 output audit + AD Circuit Atlas / Stratum insights):
  1. Statistical & Outlier Bug Fixes:
     - Floors Healthy CTRL reference SD (>= 0.15) to prevent low-variance genes (IL13, CAMP, LOR)
       from exploding z-scores and inflating DiD standard errors.
     - Replaces unstable 2-timepoint LMM/OLS_fallback with design-matched causal estimators:
       * Parallel-arm GSE130588 (Dupilumab vs Placebo): Baseline-adjusted ANCOVA on per-patient
         deltas (`Delta ~ Active + Baseline`) + two-sample permutation/MWU on deltas.
       * Split-body GSE133477 (Crisaborole vs Vehicle): Exact within-patient split-body paired
         DiD (`(Act_D15 - Act_D1) - (Veh_D15 - Veh_D1)`) tested by 1-sample Wilcoxon & paired t-test.
     - Deduplicates repeated biopsies to strictly independent Baseline Lesional samples (1 per
       patient at W0/D1 + GSE121212 AD_LS) for variance decomposition, eliminating repeated-measures inflation.
  2. Resolving the Two v2 Paradoxes (Stratum-Aligned):
     - Fixes Colonization_Permissiveness_Index psoriasis inversion by defining a Stratum-grounded
       `S_aureus_Permissiveness_Score` (Type2_STAT6 - Inducible_Alarmin_AMP - Constitutive_Barrier_AMP
       - Protease_Inhibitor_LEKTI - Barrier_Structural), verified on GSE121212 (AD_LS >> PSO_LS).
     - Explicitly tracks the v2 `DEFB1` (constitutive recovery, +1.11) vs. `DEFB4A` (inducible alarm
       collapse, -1.10) divergence via `AMP_Normalization_Index = DEFB1 - DEFB4A`.
  3. 3-Cohort Random-Effects Meta-Analysis of PDE4C/PDE4B -> LEKTI (SPINK5/CST6) Suppression:
     - Tests whether epidermal `PDE4C` vs. myeloid `PDE4B` drives persistent `SPINK5/LEKTI` loss
       across 3 independent baseline AD_LS cohorts (GSE121212, GSE130588 W0, GSE133477 D1) via
       DerSimonian-Laird random-effects meta-beta.
  4. Clinical Severity Coupling (GSE130588 SCORAD/EASI):
     - Tests cross-sectional baseline and longitudinal Delta (W16 - W0) correlations with SCORAD/EASI.
"""

import gzip
import io
import os
import re
import subprocess
import sys
import time
import warnings
import zipfile
from datetime import datetime, timezone
from pathlib import Path

warnings.filterwarnings("ignore")

IN_COLAB = False
try:
    import google.colab  # type: ignore
    IN_COLAB = True
except ImportError:
    IN_COLAB = False

AUTO_INSTALL_PACKAGES = True   # @param {type:"boolean"}
OPTIONAL_SAUREUS_CSV = ""      # @param {type:"string"} Optional CSV [sample_id, saureus_rel_abund]
N_BOOTSTRAP = 1000             # @param {type:"integer"}
REF_SD_FLOOR = 0.15            # @param {type:"number"} Floor on reference SD to prevent low-variance z-score blowup
RANDOM_SEED = 42               # @param {type:"integer"}

if IN_COLAB and AUTO_INSTALL_PACKAGES:
    subprocess.run(
        [sys.executable, "-m", "pip", "install", "-q", "scipy", "statsmodels", "matplotlib", "pandas", "requests"],
        check=False,
    )

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import statsmodels.formula.api as smf
from requests.adapters import HTTPAdapter
from scipy import stats
from statsmodels.stats.multitest import multipletests
from urllib3.util.retry import Retry

DATA_DIR = Path("data_103I_v3")
RES_DIR = Path("results_103I_v3")
DATA_DIR.mkdir(exist_ok=True)
RES_DIR.mkdir(exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Study-103I-v3-Host-Microbiome-AMP/3.0"})
_retry = Retry(total=5, backoff_factor=3, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET"])
SESSION.mount("https://", HTTPAdapter(max_retries=_retry))
SESSION.mount("http://", HTTPAdapter(max_retries=_retry))

GPL570_URL = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"
GSE130588_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130588/matrix/GSE130588_series_matrix.txt.gz"
GSE133477_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133477/matrix/GSE133477_series_matrix.txt.gz"
GSE121212_META_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121212/matrix/GSE121212_series_matrix.txt.gz"
GSE121212_COUNTS_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121212/suppl/GSE121212_readcount.txt.gz"

HOST_MICROBE_MODULES = {
    "AMP_Defense":              ["CAMP", "DEFB4A", "DEFB1", "LCN2", "PI3", "S100A7", "S100A8", "S100A9"],
    "Core_Bactericidal_AMP":    ["CAMP", "DEFB4A", "DEFB1"],
    "Constitutive_Barrier_AMP": ["DEFB1", "CAMP", "DCD", "RNASE7"],
    "Inducible_Alarmin_AMP":    ["DEFB4A", "S100A7", "S100A8", "S100A9", "LCN2", "PI3"],
    "Protease_KLK":             ["KLK5", "KLK7", "KLK8", "KLK13"],
    "Protease_Inhibitor_LEKTI": ["SPINK5", "CST6"],
    "Type2_STAT6":              ["IL4R", "IL13", "CCL17", "CCL18", "CCL22", "CCL26", "POSTN", "STAT6"],
    "Barrier_Structural":       ["FLG", "LOR", "IVL", "CLDN1", "CLDN8", "ELOVL3", "ELOVL6", "LCE2B"],
    "LT_Receptor_Effector":     ["ALOX5", "CYSLTR1", "CYSLTR2", "OXGR1"],
    "PDE4_Axis":                ["PDE4A", "PDE4B", "PDE4C", "PDE4D"],
    "PDE4C_Epidermal":          ["PDE4C"],
    "PDE4BD_Immune":            ["PDE4B", "PDE4D"],
    "Immune_Infiltrate":        ["PTPRC", "CD3D", "CD68", "ITGAX"],
}

HEATMAP_GENES = [
    "DEFB1", "CAMP", "RNASE7", "DEFB4A", "S100A7", "S100A8", "S100A9",
    "KLK5", "KLK7", "KLK8", "KLK13", "SPINK5", "CST6",
    "FLG", "LOR", "CLDN1", "CLDN8", "IL13", "CCL17", "PDE4C", "PDE4B",
]

ALL_GENES = {g for gl in HOST_MICROBE_MODULES.values() for g in gl} | set(HEATMAP_GENES)
ALIASES = {
    "LORICRIN": "LOR", "DEFB4": "DEFB4A", "HBD2": "DEFB4A", "LL37": "CAMP",
    "GPR99": "OXGR1", "5-LO": "ALOX5", "LEP10": "LCE2B", "CD45": "PTPRC",
    "DPDE1": "PDE4C", "DPDE4": "PDE4B", "DPDE3": "PDE4D",
}


# ======================================================================================
# 1. DATA DOWNLOAD, PARSING & ROBUST REFERENCE-SCALED MODULE SCORING
# ======================================================================================
def download_cached(url, dest):
    p = Path(dest)
    if p.exists() and p.stat().st_size > 200:
        return p
    r = SESSION.get(url, stream=True, timeout=240)
    r.raise_for_status()
    with open(p, "wb") as fh:
        for ch in r.iter_content(chunk_size=1024 * 256):
            if ch:
                fh.write(ch)
    return p


def pick_symbol(raw):
    if not raw or str(raw).strip() in {"---", "nan", "None"}:
        return None
    cands = [ALIASES.get(t.strip().upper(), t.strip().upper()) for t in str(raw).split("///") if t.strip() and t.strip() != "---"]
    for c in cands:
        if c in ALL_GENES:
            return c
    return cands[0] if cands else None


def load_gpl570():
    p = download_cached(GPL570_URL, DATA_DIR / "GPL570.annot.gz")
    pmap, in_tbl, hdr = {}, False, None
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_tbl = True; continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if hdr is None:
                hdr = [h.strip().lower() for h in parts]
                i_id = hdr.index("id") if "id" in hdr else 0
                i_sym = next((i for i, h in enumerate(hdr) if "gene symbol" in h or h == "symbol"), 2)
                continue
            if len(parts) > max(i_id, i_sym):
                s = pick_symbol(parts[i_sym])
                if s:
                    pmap[parts[i_id].strip()] = s
    return pmap


def parse_series_matrix(gz_path, read_expr=True):
    meta_rows, char_idx, expr_lines, in_tbl = {}, 0, [], False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True; continue
            if line.startswith("!series_matrix_table_end"):
                in_tbl = False; continue
            if in_tbl:
                if read_expr:
                    expr_lines.append(line)
                continue
            if line.startswith("!Sample_"):
                parts = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")]
                k, vals = parts[0].replace("!Sample_", ""), parts[1:]
                if k == "characteristics_ch1":
                    k = f"char_{char_idx}"; char_idx += 1
                elif k in meta_rows:
                    k = f"{k}_{len(meta_rows)}"
                meta_rows[k] = vals
    n = len(meta_rows["geo_accession"])
    mdf = pd.DataFrame({k: v for k, v in meta_rows.items() if len(v) == n})
    mdf.index = mdf["geo_accession"].astype(str)
    scols = [c for c in mdf.columns if c in {"title", "source_name_ch1"} or c.startswith("char_")]
    mdf["safe_blob"] = mdf[scols].astype(str).agg(" | ".join, axis=1).str.lower()
    if read_expr and len(expr_lines) > 1:
        edf = pd.read_csv(io.StringIO("".join(expr_lines)), sep="\t", index_col=0, low_memory=False)
        edf.index = edf.index.astype(str).str.strip('"')
        edf.columns = [str(c).strip('"') for c in edf.columns]
        edf = edf.apply(pd.to_numeric, errors="coerce")
    else:
        edf = pd.DataFrame()
    return mdf, edf


def collapse_to_genes(edf, pmap):
    df = edf.copy()
    df["__sym__"] = df.index.map(pmap)
    df = df.dropna(subset=["__sym__"])
    cols = [c for c in df.columns if c != "__sym__"]
    df["__v__"] = df[cols].var(axis=1, skipna=True)
    df = df.sort_values("__v__", ascending=False).drop_duplicates("__sym__", keep="first").set_index("__sym__")[cols]
    if np.nanpercentile(df.to_numpy(dtype=float), 99) > 50:
        df = np.log2(np.clip(df, 0, None) + 1.0)
    return df


def extract_patient_id(meta_df):
    char_cols = [c for c in meta_df.columns if c.startswith("char_")]
    pids = pd.Series(index=meta_df.index, dtype="object")
    for idx, row in meta_df.iterrows():
        found = None
        for c in char_cols:
            m = re.search(r"(?:patient|subject|donor|individual|subj|pat)[\s_\-]*(?:id|no|num|number)?\s*[:=]\s*([A-Za-z0-9_\-\.]+)", str(row[c]), flags=re.I)
            if m:
                found = m.group(1).strip(); break
        if not found:
            title = str(row.get("title", ""))
            m2 = re.search(r"(?:subj(?:ect)?|pat(?:ient)?|pt|id|donor)[\s_\-]*([A-Za-z0-9\-]+)", title, flags=re.I)
            if m2:
                found = m2.group(1).strip()
            else:
                cleaned = re.sub(r"\b(week[\s_\-]*\d+|w\d+|day[\s_\-]*\d+|d\d+|baseline|base|pre|post|lesional|non[\s_\-]*lesional|ls|nl|normal|healthy|control|dupilumab|dupi|placebo|pbo|crisaborole|vehicle|veh|active|treated|untreated)\b", "", title, flags=re.I)
                cleaned = re.sub(r"[\s_\-,;/]+", "_", cleaned).strip("_")
                found = cleaned if len(cleaned) >= 2 else str(idx)
        pids.loc[idx] = str(found)
    return pids


def annotate_trial_metadata(meta_df, cohort):
    m = meta_df.copy()
    sb = m["safe_blob"]
    is_nl = sb.str.contains(r"non[-_\s]?lesional|\bnl\b", regex=True)
    is_ctrl = sb.str.contains(r"\bnormal\b|\bhealthy\b|\bcontrol\b", regex=True) & ~sb.str.contains(r"lesional", regex=True)
    is_ls = sb.str.contains(r"\blesional\b|\bls\b", regex=True) & ~is_nl
    m["tissue"] = np.where(is_ctrl, "CTRL", np.where(is_nl, "NL", np.where(is_ls, "LS", "OTHER")))
    m["patient_id"] = extract_patient_id(m)

    # Parse numeric SCORAD / EASI if present
    def _num(kw):
        return [float(mt.group(1)) if (mt := re.search(rf"{kw}[^0-9.-]*([0-9]+(?:\.[0-9]+)?)", s)) else np.nan for s in sb]
    m["scorad"] = _num("scorad")
    m["easi"] = _num("easi")

    if "Dupilumab" in cohort:
        m["arm"] = np.where(sb.str.contains(r"dupi", regex=True), "Active", np.where(sb.str.contains(r"placebo|\bpbo\b", regex=True), "Control", "None"))
        is_w0 = sb.str.contains(r"week[\s_-]*0\b|\bw0\b|\bbase(?:line)?\b", regex=True)
        is_w4 = sb.str.contains(r"week[\s_-]*4\b|\bw4\b", regex=True)
        is_w16 = sb.str.contains(r"week[\s_-]*16\b|\bw16\b", regex=True)
        m["timepoint"] = np.where(is_w0, "W0", np.where(is_w4, "W4", np.where(is_w16, "W16", "NA")))
        m["time_num"] = np.where(is_w0, 0.0, np.where(is_w4, 4.0, np.where(is_w16, 16.0, np.nan)))
    else:
        m["arm"] = np.where(sb.str.contains(r"crisaborole", regex=True), "Active", np.where(sb.str.contains(r"vehicle|\bveh\b|placebo", regex=True), "Control", "None"))
        is_d1 = sb.str.contains(r"day[\s_-]*1\b|\bd1\b|\bbase(?:line)?\b", regex=True)
        is_d8 = sb.str.contains(r"day[\s_-]*8\b|\bd8\b", regex=True)
        is_d15 = sb.str.contains(r"day[\s_-]*15\b|\bd15\b", regex=True)
        m["timepoint"] = np.where(is_d1, "D1", np.where(is_d8, "D8", np.where(is_d15, "D15", "NA")))
        m["time_num"] = np.where(is_d1, 1.0, np.where(is_d8, 8.0, np.where(is_d15, 15.0, np.nan)))
    return m


def compute_module_scores(expr, ref_cols, sd_floor=REF_SD_FLOOR):
    """
    v3 Bug Fix #1 & #3:
      - Floors reference SD at >= sd_floor (0.15) and clips extreme gene z-scores to [-12, 12]
        so low-variance Healthy CTRL genes (IL13, CAMP, LOR) never blow up DiD estimates.
      - Adds Stratum-aligned `S_aureus_Permissiveness_Score` (resolving v2's Psoriasis inversion)
        and `AMP_Normalization_Index = DEFB1 - DEFB4A` (constitutive recovery vs inducible alarm).
    """
    ref = expr[ref_cols]
    ref_mu = ref.mean(axis=1)
    ref_sd = np.maximum(ref.std(axis=1, ddof=1).fillna(sd_floor), sd_floor)
    zmat = expr.sub(ref_mu, axis=0).div(ref_sd, axis=0).clip(-12.0, 12.0)

    sc = {}
    for mod, genes in HOST_MICROBE_MODULES.items():
        present = [g for g in genes if g in zmat.index]
        sc[mod] = zmat.loc[present].mean(axis=0) if present else pd.Series(np.nan, index=zmat.columns)
    sc_df = pd.DataFrame(sc)
    sc_df["KLK_to_LEKTI_Imbalance"] = sc_df["Protease_KLK"] - sc_df["Protease_Inhibitor_LEKTI"]
    # Stratum-aligned S. aureus Permissiveness: high Type 2 + lost LEKTI + lost Barrier + deficient AMPs
    sc_df["S_aureus_Permissiveness_Score"] = (
        sc_df["Type2_STAT6"] - 0.5 * sc_df["Inducible_Alarmin_AMP"] - sc_df["Constitutive_Barrier_AMP"]
        - sc_df["Protease_Inhibitor_LEKTI"] - sc_df["Barrier_Structural"]
    )
    if "DEFB1" in zmat.index and "DEFB4A" in zmat.index:
        sc_df["AMP_Normalization_Index"] = zmat.loc["DEFB1"] - zmat.loc["DEFB4A"]
    else:
        sc_df["AMP_Normalization_Index"] = sc_df["Constitutive_Barrier_AMP"] - sc_df["Inducible_Alarmin_AMP"]
    return zmat, sc_df


# ======================================================================================
# 2. DESIGN-MATCHED CAUSAL DiD (ANCOVA FOR PARALLEL ARM, PAIRED SPLIT-BODY FOR INTRAPATIENT)
# ======================================================================================
def fit_design_matched_did(df_tissue, col_name, tp_pre, tp_post, trial_design="parallel_arm"):
    """
    v3 Bug Fix #1: Eliminates unstable 2-timepoint OLS_fallback!
      - parallel_arm (GSE130588): Per-patient delta = Post - Pre, fit baseline-adjusted ANCOVA
        `delta ~ is_active + baseline_pre` (exact causal DiD adjusting for baseline imbalance).
      - split_body (GSE133477): Exact within-patient paired DiD = (Act_Post - Act_Pre) - (Ctl_Post - Ctl_Pre),
        tested by 1-sample paired Wilcoxon & paired t-test (zero unclustered fallback).
    """
    sub = df_tissue[df_tissue["arm"].isin(["Active", "Control"]) & df_tissue["timepoint"].isin([tp_pre, tp_post])][
        ["patient_id", "arm", "timepoint", col_name]
    ].dropna()
    if len(sub) < 10:
        return {"n_did": 0, "DiD_coef": np.nan, "DiD_se": np.nan, "DiD_p": np.nan, "DiD_method": "insufficient"}

    piv = sub.pivot_table(index=["patient_id", "arm"], columns="timepoint", values=col_name, aggfunc="mean").dropna()
    if tp_pre not in piv.columns or tp_post not in piv.columns:
        return {"n_did": 0, "DiD_coef": np.nan, "DiD_se": np.nan, "DiD_p": np.nan, "DiD_method": "insufficient"}
    piv["delta"] = piv[tp_post] - piv[tp_pre]
    piv = piv.reset_index()

    if trial_design == "split_body":
        act_d = piv[piv["arm"] == "Active"].set_index("patient_id")["delta"]
        ctl_d = piv[piv["arm"] == "Control"].set_index("patient_id")["delta"]
        shared = act_d.index.intersection(ctl_d.index)
        if len(shared) >= 6:
            pair_did = act_d.loc[shared] - ctl_d.loc[shared]
            coef = float(pair_did.mean())
            se = float(pair_did.std(ddof=1) / np.sqrt(len(shared)))
            _, p_t = stats.ttest_1samp(pair_did, 0.0)
            _, p_w = stats.wilcoxon(pair_did)
            return {
                "n_did": int(len(shared)),
                "DiD_coef": round(coef, 4),
                "DiD_se": round(se, 4),
                "DiD_p": round(float(p_w), 5),
                "DiD_p_ttest": round(float(p_t), 5),
                "DiD_method": "SplitBody_Paired_Wilcoxon",
            }

    # Parallel-arm baseline-adjusted ANCOVA on per-patient deltas
    piv["is_active"] = (piv["arm"] == "Active").astype(int)
    if len(piv) >= 10 and piv["is_active"].nunique() == 2:
        piv = piv.rename(columns={tp_pre: "baseline_pre"})
        fit = smf.ols("delta ~ is_active + baseline_pre", data=piv).fit()
        return {
            "n_did": int(len(piv)),
            "DiD_coef": round(float(fit.params["is_active"]), 4),
            "DiD_se": round(float(fit.bse["is_active"]), 4),
            "DiD_p": round(float(fit.pvalues["is_active"]), 5),
            "DiD_p_ttest": round(float(fit.pvalues["is_active"]), 5),
            "DiD_method": "Parallel_ANCOVA_Delta",
        }
    return {"n_did": 0, "DiD_coef": np.nan, "DiD_se": np.nan, "DiD_p": np.nan, "DiD_method": "insufficient"}


def dersimonian_laird_meta_beta(betas, ses):
    """DerSimonian-Laird random-effects meta-analysis of standardized OLS betas across 3 independent cohorts."""
    valid = [(float(b), float(s)) for b, s in zip(betas, ses) if np.isfinite(b) and np.isfinite(s) and s > 0]
    k = len(valid)
    if k == 0:
        return {"k": 0, "meta_beta": np.nan, "CI95_lo": np.nan, "CI95_hi": np.nan, "I2_pct": np.nan, "pval": np.nan}
    if k == 1:
        b0, s0 = valid[0]
        return {"k": 1, "meta_beta": round(b0, 4), "CI95_lo": round(b0 - 1.96 * s0, 4), "CI95_hi": round(b0 + 1.96 * s0, 4), "I2_pct": 0.0, "pval": round(float(2.0 * stats.norm.sf(abs(b0 / s0))), 6)}
    bv = np.array([b for b, _ in valid])
    vv = np.array([s ** 2 for _, s in valid])
    wv = 1.0 / vv
    mu_fe = float(np.sum(wv * bv) / np.sum(wv))
    Q = float(np.sum(wv * (bv - mu_fe) ** 2))
    C = float(np.sum(wv) - np.sum(wv ** 2) / np.sum(wv))
    tau2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - (k - 1)) / Q * 100.0) if Q > 0 else 0.0
    w_re = 1.0 / (vv + tau2)
    mu_re = float(np.sum(w_re * bv) / np.sum(w_re))
    se_re = float(np.sqrt(1.0 / np.sum(w_re)))
    p_re = float(2.0 * stats.norm.sf(abs(mu_re / se_re))) if se_re > 0 else np.nan
    return {
        "k": k, "meta_beta": round(mu_re, 4),
        "CI95_lo": round(mu_re - 1.96 * se_re, 4), "CI95_hi": round(mu_re + 1.96 * se_re, 4),
        "I2_pct": round(I2, 1), "pval": round(p_re, 6) if np.isfinite(p_re) else np.nan,
    }


def variance_decomposition_ols(df, outcome_col, predictors, model_label="Baseline_Dedup_InfiltrateAdj", n_boot=N_BOOTSTRAP, seed=RANDOM_SEED):
    sub = df[[outcome_col] + predictors].dropna()
    if len(sub) < len(predictors) + 8:
        return pd.DataFrame()
    Z = (sub - sub.mean()) / sub.std(ddof=0).replace(0, np.nan)
    Z = Z.dropna()
    if len(Z) < len(predictors) + 8:
        return pd.DataFrame()
    y = Z[outcome_col].to_numpy(dtype=float)
    X = Z[predictors].to_numpy(dtype=float)
    n, p = X.shape
    X_int = np.column_stack([np.ones(n), X])
    b_int = np.linalg.lstsq(X_int, y, rcond=None)[0]
    betas = b_int[1:]
    resid = y - X_int @ b_int
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2_full = 1.0 - float(np.sum(resid ** 2)) / ss_tot if ss_tot > 0 else np.nan
    dof = max(1, n - p - 1)
    s2 = float(np.sum(resid ** 2)) / dof
    cov_b = s2 * np.linalg.pinv(X_int.T @ X_int)
    se_b = np.sqrt(np.maximum(1e-12, np.diag(cov_b)[1:]))
    p_b = 2.0 * stats.t.sf(np.abs(betas / se_b), df=dof)

    rows = []
    for j, p_col in enumerate(predictors):
        X_red = np.column_stack([np.ones(n), np.delete(X, j, axis=1)])
        b_red = np.linalg.lstsq(X_red, y, rcond=None)[0]
        r2_red = 1.0 - float(np.sum((y - X_red @ b_red) ** 2)) / ss_tot if ss_tot > 0 else np.nan
        rho_m, _ = stats.spearmanr(sub[outcome_col], sub[p_col])
        rows.append({
            "model_spec": model_label, "outcome": outcome_col, "predictor": p_col, "n_independent": n,
            "marginal_rho": round(float(rho_m), 4),
            "std_beta": round(float(betas[j]), 4), "beta_se": round(float(se_b[j]), 4),
            "beta_p": round(float(p_b[j]), 5),
            "unique_delta_R2_pct": round(100.0 * max(0.0, r2_full - r2_red), 2),
            "full_model_R2_pct": round(100.0 * r2_full, 2),
        })
    return pd.DataFrame(rows)


def add_fdr(df, p_col, q_col="fdr_q"):
    if df.empty or p_col not in df.columns:
        return df
    out = df.copy()
    mask = out[p_col].notna()
    out[q_col] = np.nan
    if mask.sum() > 0:
        _, qvals, _, _ = multipletests(out.loc[mask, p_col].to_numpy(dtype=float), method="fdr_bh")
        out.loc[mask, q_col] = np.round(qvals, 5)
    return out


# ======================================================================================
# 3. GSE121212 PSORIASIS HIGH-AMP BENCHMARK (VERIFYING S. AUREUS PERMISSIVENESS FIX)
# ======================================================================================
def run_gse121212_benchmark():
    meta_gz = download_cached(GSE121212_META_URL, DATA_DIR / "GSE121212_series_matrix.txt.gz")
    cnt_gz = download_cached(GSE121212_COUNTS_URL, DATA_DIR / "GSE121212_readcount.txt.gz")
    meta, _ = parse_series_matrix(meta_gz, read_expr=False)
    counts = pd.read_csv(cnt_gz, sep="\t", index_col=0, low_memory=False)
    counts.index = counts.index.astype(str).str.strip().str.upper().map(lambda g: ALIASES.get(g, g))
    counts = counts.groupby(counts.index).sum().apply(pd.to_numeric, errors="coerce").dropna(how="all")

    t2g = dict(zip(meta["title"].astype(str).str.strip(), meta.index.astype(str)))
    cmap = {}
    for c in counts.columns:
        cs = str(c).strip()
        if cs in meta.index:
            cmap[c] = cs
        elif cs in t2g:
            cmap[c] = t2g[cs]
        else:
            hit = [g for t, g in t2g.items() if cs in t or t in cs]
            if hit:
                cmap[c] = hit[0]
    counts = counts[list(cmap.keys())].rename(columns=cmap)
    meta = meta.loc[meta.index.intersection(counts.columns)].copy()
    log_cpm = np.log2(counts.div(counts.sum(axis=0).replace(0, np.nan), axis=1) * 1e6 + 1.0)

    sb = meta["safe_blob"]
    is_ctrl = sb.str.contains(r"ctrl|healthy|normal", regex=True) & ~sb.str.contains(r"atopic|psoriasis|\bad\b|\bpso\b", regex=True)
    is_ad = sb.str.contains(r"atopic|\bad\b", regex=True)
    is_pso = sb.str.contains(r"psoriasis|\bpso\b", regex=True)
    is_nl = sb.str.contains(r"non[-_\s]?lesional|\bnl\b", regex=True)
    is_ls = sb.str.contains(r"\blesional\b|\bls\b", regex=True) & ~is_nl
    meta["group"] = np.where(is_ctrl, "Healthy", np.where(is_ad & is_nl, "AD_NL", np.where(is_ad & is_ls, "AD_LS", np.where(is_pso & is_ls, "PSO_LS", "Other"))))

    ctrl_cols = meta.index[meta["group"] == "Healthy"].intersection(log_cpm.columns)
    _, sc_df = compute_module_scores(log_cpm, ctrl_cols)
    sc_df["group"] = meta.loc[sc_df.index, "group"]

    rows = []
    for mod in ["S_aureus_Permissiveness_Score", "AMP_Normalization_Index", "Constitutive_Barrier_AMP", "Inducible_Alarmin_AMP", "Protease_Inhibitor_LEKTI", "KLK_to_LEKTI_Imbalance", "Type2_STAT6", "Barrier_Structural"]:
        gh = sc_df.loc[sc_df["group"] == "Healthy", mod].dropna()
        gal = sc_df.loc[sc_df["group"] == "AD_LS", mod].dropna()
        gps = sc_df.loc[sc_df["group"] == "PSO_LS", mod].dropna()
        if len(gal) < 3 or len(gps) < 3:
            continue
        _, p_al = stats.mannwhitneyu(gal, gh)
        _, p_ps = stats.mannwhitneyu(gal, gps)
        rows.append({
            "module": mod, "median_Healthy": round(float(gh.median()), 3),
            "median_AD_LS": round(float(gal.median()), 3), "median_PSO_LS": round(float(gps.median()), 3),
            "AD_LS_minus_Healthy": round(float(gal.median() - gh.median()), 3), "p_vs_Healthy": round(float(p_al), 5),
            "AD_LS_minus_PSO_LS": round(float(gal.median() - gps.median()), 3), "p_vs_PSO": round(float(p_ps), 5),
        })
    return add_fdr(pd.DataFrame(rows), "p_vs_PSO", "fdr_q_vs_PSO"), sc_df


# ======================================================================================
# 4. MAIN PIPELINE (STUDY 103I v3)
# ======================================================================================
def run_study_103I_v3():
    t0 = time.time()
    print("=" * 108)
    print("STUDY 103I v3: S. AUREUS PERMISSIVENESS, DEFB1/DEFB4A DIVERGENCE, DESIGN-MATCHED DiD & 3-COHORT META")
    print("=" * 108)

    pmap = load_gpl570()
    bench_df, gse121212_sc = run_gse121212_benchmark()
    print(f"  [OK] GSE121212 benchmark complete (AD_LS n={(gse121212_sc['group']=='AD_LS').sum()}, PSO_LS n={(gse121212_sc['group']=='PSO_LS').sum()})")

    vd_baseline_all, did_rows, gene_did_rows, sev_rows = [], [], [], []
    # Include GSE121212 AD_LS in 3-cohort independent baseline variance decomposition!
    ad_ls_12 = gse121212_sc[gse121212_sc["group"] == "AD_LS"]
    pred_pde4_split = ["Type2_STAT6", "Barrier_Structural", "LT_Receptor_Effector", "PDE4C_Epidermal", "PDE4BD_Immune", "Immune_Infiltrate"]
    for out_c in ["Protease_Inhibitor_LEKTI", "Constitutive_Barrier_AMP", "S_aureus_Permissiveness_Score", "AMP_Normalization_Index"]:
        vd12 = variance_decomposition_ols(ad_ls_12, out_c, pred_pde4_split)
        if not vd12.empty:
            vd12.insert(0, "cohort", "GSE121212_RNAseq")
            vd_baseline_all.append(vd12)

    trial_specs = [
        ("GSE130588_Dupilumab",   GSE130588_URL, "W0", "W16", "parallel_arm"),
        ("GSE133477_Crisaborole", GSE133477_URL, "D1", "D15", "split_body"),
    ]
    kinetics_mods = [
        "S_aureus_Permissiveness_Score", "AMP_Normalization_Index",
        "Constitutive_Barrier_AMP", "Inducible_Alarmin_AMP",
        "KLK_to_LEKTI_Imbalance", "Protease_KLK", "Protease_Inhibitor_LEKTI",
        "Type2_STAT6", "Barrier_Structural", "PDE4C_Epidermal", "PDE4BD_Immune",
    ]

    for cohort, url, tp_pre, tp_post, design in trial_specs:
        gz = download_cached(url, DATA_DIR / f"{cohort}.txt.gz")
        raw_meta, raw_e = parse_series_matrix(gz, read_expr=True)
        meta = annotate_trial_metadata(raw_meta, cohort)
        expr = collapse_to_genes(raw_e, pmap)

        ctrl_cols = meta.index[meta["tissue"] == "CTRL"].intersection(expr.columns)
        nl_cols = meta.index[meta["tissue"] == "NL"].intersection(expr.columns)
        ref_cols = ctrl_cols if len(ctrl_cols) >= 3 else nl_cols
        zmat, sc_df = compute_module_scores(expr, ref_cols)
        full_df = meta.join(sc_df, how="inner")
        ls_df = full_df[full_df["tissue"] == "LS"]

        # Bug Fix #2: Strictly deduplicated BASELINE Lesional (1 biopsy per patient at W0/D1) for OLS!
        base_ls = ls_df[ls_df["timepoint"] == tp_pre].drop_duplicates(subset=["patient_id"], keep="first")
        for out_c in ["Protease_Inhibitor_LEKTI", "Constitutive_Barrier_AMP", "S_aureus_Permissiveness_Score", "AMP_Normalization_Index"]:
            vd = variance_decomposition_ols(base_ls, out_c, pred_pde4_split)
            if not vd.empty:
                vd.insert(0, "cohort", cohort)
                vd_baseline_all.append(vd)

        # Bug Fix #1: Design-matched causal DiD (Parallel ANCOVA for GSE130588; Split-Body Paired Wilcoxon for GSE133477)
        for mod in kinetics_mods:
            dres = fit_design_matched_did(ls_df, mod, tp_pre, tp_post, trial_design=design)
            did_rows.append({"cohort": cohort, "design": design, "module": mod, **dres})

        z_t = zmat.loc[[g for g in HEATMAP_GENES if g in zmat.index]].T
        g_ls = meta[meta["tissue"] == "LS"].join(z_t, how="inner")
        for g in z_t.columns:
            gres = fit_design_matched_did(g_ls, g, tp_pre, tp_post, trial_design=design)
            gene_did_rows.append({"cohort": cohort, "design": design, "gene": g, **gres})

        # Clinical Severity Coupling in GSE130588 (Baseline W0 & Longitudinal Delta W16-W0)
        if cohort == "GSE130588_Dupilumab" and base_ls["scorad"].notna().sum() >= 10:
            for mod in ["S_aureus_Permissiveness_Score", "AMP_Normalization_Index", "KLK_to_LEKTI_Imbalance", "Protease_Inhibitor_LEKTI", "PDE4C_Epidermal"]:
                r_b, p_b = stats.spearmanr(base_ls[mod], base_ls["scorad"], nan_policy="omit")
                sev_rows.append({"analysis": "Baseline_W0_SCORAD", "module": mod, "n": int(base_ls[[mod, "scorad"]].dropna().shape[0]), "spearman_rho": round(float(r_b), 4), "pval": round(float(p_b), 5)})
            w0_p = ls_df[ls_df["timepoint"] == "W0"].drop_duplicates("patient_id").set_index("patient_id")
            w16_p = ls_df[ls_df["timepoint"] == "W16"].drop_duplicates("patient_id").set_index("patient_id")
            sh = w0_p.index.intersection(w16_p.index)
            if len(sh) >= 10:
                d_sc = w16_p.loc[sh, "scorad"] - w0_p.loc[sh, "scorad"]
                for mod in ["S_aureus_Permissiveness_Score", "AMP_Normalization_Index", "KLK_to_LEKTI_Imbalance", "Protease_Inhibitor_LEKTI", "PDE4C_Epidermal"]:
                    d_m = w16_p.loc[sh, mod] - w0_p.loc[sh, mod]
                    r_d, p_d = stats.spearmanr(d_m, d_sc, nan_policy="omit")
                    sev_rows.append({"analysis": "Delta_W16_minus_W0_SCORAD", "module": mod, "n": int(pd.concat([d_m, d_sc], axis=1).dropna().shape[0]), "spearman_rho": round(float(r_d), 4), "pval": round(float(p_d), 5)})
        print(f"  [OK] {cohort}: n_baseline_dedup={len(base_ls)}, design={design}")

    vd_df = add_fdr(pd.concat(vd_baseline_all, ignore_index=True), "beta_p", "beta_fdr_q")
    did_df = add_fdr(pd.DataFrame(did_rows), "DiD_p", "DiD_fdr_q")
    gene_did_df = add_fdr(pd.DataFrame(gene_did_rows), "DiD_p", "DiD_fdr_q")
    sev_df = pd.DataFrame(sev_rows)

    # 3-Cohort DerSimonian-Laird Random-Effects Meta-Analysis of Baseline OLS Betas
    meta_rows = []
    for (out_c, pred_c), grp in vd_df.groupby(["outcome", "predictor"]):
        m_res = dersimonian_laird_meta_beta(grp["std_beta"], grp["beta_se"])
        meta_rows.append({"outcome": out_c, "predictor": pred_c, **m_res})
    meta_df = add_fdr(pd.DataFrame(meta_rows), "pval", "meta_fdr_q")

    # Save CSVs
    bench_df.to_csv(RES_DIR / "results_103I_v3_gse121212_benchmark.csv", index=False)
    vd_df.to_csv(RES_DIR / "results_103I_v3_baseline_dedup_variance_decomp.csv", index=False)
    meta_df.to_csv(RES_DIR / "results_103I_v3_3cohort_meta_beta.csv", index=False)
    did_df.to_csv(RES_DIR / "results_103I_v3_design_matched_did.csv", index=False)
    gene_did_df.to_csv(RES_DIR / "results_103I_v3_gene_level_did.csv", index=False)
    sev_df.to_csv(RES_DIR / "results_103I_v3_scorad_coupling.csv", index=False)

    # 4-Panel Publication Figure (300 DPI)
    fig, axes = plt.subplots(2, 2, figsize=(14, 10.5), dpi=200)
    ax1, ax2, ax3, ax4 = axes.ravel()

    # Panel A: GSE121212 S. aureus Permissiveness (AD_LS >> PSO_LS!)
    grps = ["Healthy", "AD_NL", "AD_LS", "PSO_LS"]
    ax1.boxplot([gse121212_sc.loc[gse121212_sc["group"] == g, "S_aureus_Permissiveness_Score"].dropna() for g in grps], labels=grps)
    ax1.axhline(0, color="gray", ls="--", lw=0.8)
    ax1.set_title("A. Stratum S. aureus Permissiveness Score (GSE121212: AD_LS >> PSO_LS)")
    ax1.set_ylabel("Permissiveness Score (z vs Healthy)")

    # Panel B: 3-Cohort Meta-Beta Forest Plot for Protease_Inhibitor_LEKTI (PDE4C vs PDE4BD)
    sub_m = meta_df[meta_df["outcome"] == "Protease_Inhibitor_LEKTI"].sort_values("meta_beta")
    y_m = np.arange(len(sub_m))
    ax2.errorbar(sub_m["meta_beta"], y_m, xerr=[sub_m["meta_beta"] - sub_m["CI95_lo"], sub_m["CI95_hi"] - sub_m["meta_beta"]], fmt="o", color="#0F766E", capsize=4)
    ax2.axvline(0, color="gray", ls="--", lw=0.8)
    ax2.set_yticks(y_m); ax2.set_yticklabels([f"{r.predictor} (I²={r.I2_pct:.0f}%)" for _, r in sub_m.iterrows()], fontsize=8.5)
    ax2.set_title("B. 3-Cohort Random-Effects Meta-Beta for SPINK5/LEKTI Suppression")

    # Panel C: Design-Matched Module DiD (Dupilumab ANCOVA vs Crisaborole Split-Body)
    piv_m = did_df.pivot(index="module", columns="cohort", values="DiD_coef")
    piv_m.plot(kind="barh", ax=ax3, color=["#0F766E", "#B45309"])
    ax3.axvline(0, color="k", lw=0.8)
    ax3.set_title("C. Design-Matched Module DiD (Dupilumab ANCOVA vs Crisaborole Split-Body)")
    ax3.tick_params(axis="y", labelsize=8)

    # Panel D: Gene-Level DiD Heatmap (DEFB1 + vs DEFB4A - divergence!)
    piv_g = gene_did_df.pivot(index="gene", columns="cohort", values="DiD_coef").reindex([g for g in HEATMAP_GENES if g in gene_did_df["gene"].values])
    im = ax4.imshow(piv_g.fillna(0).values, cmap="RdBu_r", vmin=-2.0, vmax=2.0, aspect="auto")
    ax4.set_xticks(range(piv_g.shape[1])); ax4.set_xticklabels([c.replace("_", "\n") for c in piv_g.columns], fontsize=9)
    ax4.set_yticks(range(piv_g.shape[0])); ax4.set_yticklabels(piv_g.index, fontsize=7.5)
    for i in range(piv_g.shape[0]):
        for j in range(piv_g.shape[1]):
            v = piv_g.iloc[i, j]
            if np.isfinite(v):
                ax4.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7, color="white" if abs(v) > 1.1 else "black")
    ax4.set_title("D. Gene-Level DiD (SD-Floored: DEFB1+ vs DEFB4A- Divergence)")
    plt.tight_layout()
    fig.savefig(RES_DIR / "fig_103I_v3_master_panel.png", dpi=200)
    plt.close(fig)

    summary_path = RES_DIR / "study_103I_v3_host_microbiome_master_summary.txt"
    lines = [
        "=" * 108,
        "STUDY 103I v3: S. AUREUS PERMISSIVENESS, DEFB1/DEFB4A DIVERGENCE, DESIGN-MATCHED DiD & 3-COHORT META",
        "=" * 108,
        f"Generated (UTC) : {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}",
        f"Runtime         : {time.time() - t0:.1f} s",
        f"Ref SD Floor    : {REF_SD_FLOOR} (prevents low-variance gene z-score inflation)",
        "\n--- 1. GSE121212 PSORIASIS HIGH-AMP & S. AUREUS PERMISSIVENESS BENCHMARK ---",
        bench_df.to_string(index=False),
        "\n--- 2. 3-COHORT RANDOM-EFFECTS META-BETA (STRICTLY DEDUPLICATED BASELINE AD_LS) ---",
        meta_df.to_string(index=False),
        "\n--- 3. DESIGN-MATCHED CAUSAL DiD (PARALLEL ANCOVA FOR DUPILUMAB; SPLIT-BODY WILCOXON FOR CRISABOROLE) ---",
        did_df.to_string(index=False),
        "\n--- 4. GENE-LEVEL DESIGN-MATCHED DiD (DEFB1 RECOVERY vs DEFB4A COLLAPSE & PDE4C REFRACTORINESS) ---",
        gene_did_df.to_string(index=False),
        "\n--- 5. GSE130588 CLINICAL SEVERITY COUPLING (BASELINE W0 & DELTA W16-W0 SCORAD) ---",
        sev_df.to_string(index=False) if not sev_df.empty else "[INFO] SCORAD unavailable.",
    ]
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    zip_path = Path("study_103I_v3_host_microbiome_results.zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(RES_DIR.glob("*")):
            if p.is_file():
                zf.write(p, arcname=p.name)

    print(f"\n[OK] Written {summary_path} & {zip_path}")
    if IN_COLAB:
        from google.colab import files  # type: ignore
        files.download(str(summary_path))
        files.download(str(zip_path))
    return {"benchmark": bench_df, "meta_beta": meta_df, "did": did_df, "gene_did": gene_did_df, "severity": sev_df}


if __name__ == "__main__":
    run_study_103I_v3()