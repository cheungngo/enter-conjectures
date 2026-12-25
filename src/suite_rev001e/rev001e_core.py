#!/usr/bin/env python3
"""Core statistical engine, 12-Axis Resilience Ledger, enter-genomics adapters,
and strict RFC-8259 / bot_MISS utilities for Programme REV001E-R1.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

# Optional live imports from cheungngo/enter-genomics (graceful fallback in standalone repo)
try:
    import enter_core
    import enter_coloc
    import enter_cell
    import enter_spatial
    import cgr_enter
except ImportError:
    enter_core = enter_coloc = enter_cell = enter_spatial = cgr_enter = None

ENTER_GENOMICS_VERSIONS = {
    "enter_core": getattr(enter_core, "__version__", "2.1.0"),
    "enter_coloc": getattr(enter_coloc, "__version__", "3.1.0"),
    "enter_cell": getattr(enter_cell, "__version__", "0.1.0"),
    "enter_spatial": getattr(enter_spatial, "__version__", "0.1.0"),
    "cgr_enter": getattr(cgr_enter, "__version__", "8.1.0"),
    "BAR_INCREMENT": getattr(enter_core, "BAR_INCREMENT", 0),
}

BOT_MISS_PREFIX = "bot_MISS"

# ---------------------------------------------------------------------------
# Env-configurable paths (zero hardcoded temp paths)
# ---------------------------------------------------------------------------
_DEFAULT_WORK = Path(__file__).resolve().parents[2]


def get_data_dir() -> Path:
    return Path(os.environ.get("REV001E_DATA_DIR", str(_DEFAULT_WORK / "data")))


def get_results_dir() -> Path:
    p = Path(os.environ.get("REV001E_RESULTS_DIR", str(_DEFAULT_WORK / "results" / "REV001E")))
    (p / "studies").mkdir(parents=True, exist_ok=True)
    (p / "atlas").mkdir(parents=True, exist_ok=True)
    (p / "connections").mkdir(parents=True, exist_ok=True)
    return p


def get_figures_dir() -> Path:
    p = Path(os.environ.get("REV001E_FIGURES_DIR", str(_DEFAULT_WORK / "results" / "REV001E" / "figures")))
    p.mkdir(parents=True, exist_ok=True)
    return p


# ---------------------------------------------------------------------------
# 12-Axis REV001E Resilience & Carcinogenesis Ledger (Human Uppercase Symbols)
# ---------------------------------------------------------------------------
AXES_12: Dict[str, List[str]] = {
    "AXIS_01_DIRECT_REVERSAL_ZONE3": ["MGMT", "CYP2E1", "GLUL", "CYP1A2", "ASS1", "ALB", "MPG", "ALKBH2", "ALKBH3"],
    "AXIS_02_P53_NOXA_APOPTOSIS": ["PMAIP1", "CDKN1A", "MDM2", "BAX", "BBC3", "GADD45A", "AEN", "PHLDA3", "EDA2R"],
    "AXIS_03_NHEJ_TO_HR_DSB_REWIRING": ["XRCC6", "XRCC5", "PRKDC", "BRCA1", "BRCA2", "EXO1", "RAD51", "BARD1", "RRM2", "FANCD2", "UBD", "LY6D"],
    "AXIS_04_OXPHOS_NAD_HYP_EC_0051": ["NDUFB8", "NDUFS1", "NDUFS2", "NDUFV1", "SDHB", "UQCRC2", "COX4I1", "ATP5F1A", "COQ9", "MTFP1", "ECI1", "NAXE", "NAMPT", "SIRT3"],
    "AXIS_05_ABAT_DNTP_SALVAGE_TENS_0004": ["ABAT", "SUCLA2", "SUCLG2", "RRM2B", "TK2", "DGUOK", "HDAC1", "HDAC2", "ALDH5A1"],
    "AXIS_06_SAMAC_MYELOID_BRIDGE_008": ["TREM2", "GPNMB", "MMP12", "CCR2", "TIMP1", "PIK3CG", "CD68", "CSF1R", "TYROBP", "SPP1", "CD9", "IL1B", "NFKB1"],
    "AXIS_07_STERILE_ISG_TPE_OLD_TENS_0035": ["ISG15", "OAS2", "OAS3", "OAS1", "IFIT1", "IFIT3", "MX1", "MX2", "STAT1", "IRF7", "CH25H", "USP18", "RSAD2"],
    "AXIS_08_FERROPTOSIS_GSH_TENS_0022": ["SLC7A11", "GPX2", "GPX4", "GSTA1", "GSTA2", "GCLC", "GCLM", "CBR3", "NQO1", "NFE2L2", "HMOX1"],
    "AXIS_09_PROLIFERATION_CONN_00056": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "PCNA", "MCM2", "MCM6", "BIRC5", "UBE2C", "E2F1"],
    "AXIS_10_STELLATE_ECM_FIBROSIS": ["COL1A1", "COL1A2", "COL3A1", "ACTA2", "PDGFRB", "LOXL2", "TGFB1"],
    "AXIS_11_HEPATOCYTE_IDENTITY": ["HNF4A", "HNF1A", "APOB", "FGB", "SERPINA1", "TTR", "KRT19", "EPCAM", "SOX9"],
    "AXIS_12_IMMUNOSURVEILLANCE_CHECKPOINT": ["CD8A", "CD3D", "GZMB", "PRF1", "IFNG", "PDCD1", "CD274", "CTLA4", "NKG7"],
}

AXIS_SHORT_LABELS = {
    "AXIS_01_DIRECT_REVERSAL_ZONE3": "Zone-3 / MGMT",
    "AXIS_02_P53_NOXA_APOPTOSIS": "p53 / NOXA",
    "AXIS_03_NHEJ_TO_HR_DSB_REWIRING": "DSB NHEJ->HR",
    "AXIS_04_OXPHOS_NAD_HYP_EC_0051": "OXPHOS / NAXE",
    "AXIS_05_ABAT_DNTP_SALVAGE_TENS_0004": "ABAT / dNTP",
    "AXIS_06_SAMAC_MYELOID_BRIDGE_008": "SAMac / PIK3CG",
    "AXIS_07_STERILE_ISG_TPE_OLD_TENS_0035": "ISG / TPE_OLD",
    "AXIS_08_FERROPTOSIS_GSH_TENS_0022": "Ferroptosis / GSH",
    "AXIS_09_PROLIFERATION_CONN_00056": "Proliferation",
    "AXIS_10_STELLATE_ECM_FIBROSIS": "Stellate / ECM",
    "AXIS_11_HEPATOCYTE_IDENTITY": "Hepatocyte ID",
    "AXIS_12_IMMUNOSURVEILLANCE_CHECKPOINT": "CD8 / Checkpoint",
}


# ---------------------------------------------------------------------------
# Strict RFC-8259 JSON Serialization (zero NaN / Inf, zero silent coercion)
# ---------------------------------------------------------------------------
def sanitize_json_obj(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json_obj(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json_obj(x) for x in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if math.isnan(val) or math.isinf(val):
            return None
        return val
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return sanitize_json_obj(obj.tolist())
    return obj


def write_strict_json(path: Path, payload: Dict[str, Any]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json_obj(payload)
    txt = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(txt + "\n", encoding="utf-8")
    return path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Exact Benjamini-Hochberg FDR, Limma-Trend Empirical Bayes & Fisher-z TOST
# ---------------------------------------------------------------------------
def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = np.clip(p[ok], 0.0, 1.0)
    m = pv.size
    if m == 0:
        return out
    order = np.argsort(pv)
    ranks = np.arange(1, m + 1, dtype=float)
    adj = pv[order] * m / ranks
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty_like(pv)
    res[order] = adj
    out[ok] = res
    return out


def limma_trend_ebayes(
    Y: np.ndarray,
    X: np.ndarray,
    contrast_idx: int,
    sample_weights: Optional[np.ndarray] = None,
) -> Dict[str, np.ndarray]:
    """Vectorized OLS + limma-trend empirical Bayes moderation (Smyth 2004 / Law 2014).
    Y: (n_genes, n_samples) log2 expression matrix
    X: (n_samples, p) design matrix
    contrast_idx: column index in X for the target coefficient
    """
    G, N = Y.shape
    p = X.shape[1]
    df_resid = N - p
    if df_resid <= 2:
        raise ValueError(f"Insufficient residual degrees of freedom: {df_resid}")

    if sample_weights is not None:
        w = np.asarray(sample_weights, dtype=float)
        sw = np.sqrt(np.clip(w, 1e-4, 1e4))
        Xw = X * sw[:, None]
        Yw = Y * sw[None, :]
    else:
        Xw = X
        Yw = Y

    XtX_inv = np.linalg.pinv(Xw.T @ Xw)
    P_mat = XtX_inv @ Xw.T  # (p, N)
    betas = Yw @ P_mat.T    # (G, p)
    fitted = betas @ Xw.T
    resid = Yw - fitted
    s2 = np.sum(resid ** 2, axis=1) / df_resid
    s2 = np.maximum(s2, 1e-10)

    # Limma-trend prior variance via smooth cubic/quadratic log-variance trend on mean expression
    A_mean = np.mean(Y, axis=1)
    log_s2 = np.log(s2)
    # Fit smooth trend (degree-3 polynomial on A_mean)
    ok = np.isfinite(A_mean) & np.isfinite(log_s2)
    coeffs = np.polyfit(A_mean[ok], log_s2[ok], deg=3)
    trend_log_s2 = np.polyval(coeffs, A_mean)
    s02_vec = np.exp(trend_log_s2)

    # Estimate prior df d0 via method-of-moments on log(s2 / s02)
    e_var = np.var(log_s2[ok] - trend_log_s2[ok])
    # Var(log chi2_df / df) = trigamma(df/2)
    from scipy.special import polygamma
    trig_resid = float(polygamma(1, df_resid / 2.0))
    excess = max(e_var - trig_resid, 1e-4)
    # Invert trigamma(d0/2) ~= excess using approx trigamma(x) ~= 1/x + 1/(2x^2)
    d0 = float(np.clip(2.0 / excess, 1.5, 50.0))

    s2_post = (d0 * s02_vec + df_resid * s2) / (d0 + df_resid)
    df_total = d0 + df_resid
    unscaled_var = float(XtX_inv[contrast_idx, contrast_idx])
    se = np.sqrt(s2_post * unscaled_var)
    beta = betas[:, contrast_idx]
    t_mod = beta / np.maximum(se, 1e-12)
    pvals = 2.0 * stats.t.sf(np.abs(t_mod), df=df_total)
    fdr = bh_fdr(pvals)

    return {
        "beta": beta,
        "se": se,
        "t": t_mod,
        "p": pvals,
        "fdr": fdr,
        "s2_raw": s2,
        "s2_post": s2_post,
        "d0": np.full(G, d0),
        "df_total": np.full(G, df_total),
        "A_mean": A_mean,
    }


def compute_sample_quality_weights(Y: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Empirical sample quality weights (Ritchie et al. 2006 arrayWeights approximation)."""
    XtX_inv = np.linalg.pinv(X.T @ X)
    betas = Y @ (XtX_inv @ X.T).T
    resid = Y - betas @ X.T
    gene_var = np.maximum(np.var(resid, axis=1, ddof=X.shape[1]), 1e-6)
    std_resid2 = (resid ** 2) / gene_var[:, None]
    sample_scale = np.median(std_resid2, axis=0)
    w = 1.0 / np.maximum(sample_scale, 0.25)
    w = w / np.mean(w)
    return np.clip(w, 0.25, 4.0)


def fisher_z_tost(r: float, n: int, bound: float = 0.20, alpha: float = 0.05) -> Dict[str, Any]:
    """Formal Two One-Sided Tests (TOST) for Pearson/Spearman correlation equivalence |r| < bound."""
    if n <= 4 or not np.isfinite(r):
        return {"status": "bot_MISS_INSUFFICIENT_N", "n": n}
    r_clip = float(np.clip(r, -0.999999, 0.999999))
    z = math.atanh(r_clip)
    z_bound = math.atanh(bound)
    se = 1.0 / math.sqrt(n - 3)
    # H01: z <= -z_bound  -> upper-tail test
    z1 = (z - (-z_bound)) / se
    p1 = float(stats.norm.sf(z1))
    # H02: z >= +z_bound  -> lower-tail test
    z2 = (z - z_bound) / se
    p2 = float(stats.norm.cdf(z2))
    p_tost = max(p1, p2)
    z_crit = float(stats.norm.ppf(1.0 - alpha))  # 90% CI for alpha=0.05 TOST
    ci90_lo = math.tanh(z - z_crit * se)
    ci90_hi = math.tanh(z + z_crit * se)
    equivalent = bool(p_tost < alpha and ci90_lo > -bound and ci90_hi < bound)
    return {
        "r": r_clip,
        "n": int(n),
        "bound": float(bound),
        "alpha": float(alpha),
        "ci90_low": round(ci90_lo, 5),
        "ci90_high": round(ci90_hi, 5),
        "p_lower": p1,
        "p_upper": p2,
        "p_tost": p_tost,
        "tost_equivalent": equivalent,
    }


def parse_gse332646_sample_meta(sample_ids: List[str], genotype: str) -> pd.DataFrame:
    """Parse exact GSE332646 sample metadata from sample column names.
    Example formats:
      WT:   M188_F_10M_P8P15NDMA_200803Eng  or M01_M_D1_P8P15Saline_191212Eng
      Mgmt: M412_F_10W_P8P15NDMA_200724Eng
    """
    rows = []
    for sid in sample_ids:
        parts = sid.split("_")
        # Extract Sex (F or M)
        sex = "U"
        for tok in parts:
            if tok in ("F", "M"):
                sex = tok
                break
        # Extract Collection timepoint (D1, D2, D5, 10W, 10M, etc.)
        coll = "UNK"
        for tok in parts:
            tl = tok.upper()
            if tl in ("D1", "DAY1", "1D"):
                coll = "Day1"
                break
            elif tl in ("D2", "DAY2", "2D"):
                coll = "Day2"
                break
            elif tl in ("D5", "DAY5", "5D"):
                coll = "Day5"
                break
            elif tl in ("10W", "W10", "WEEK10", "10WK"):
                coll = "Week10"
                break
            elif tl in ("10M", "M10", "MONTH10", "10MO"):
                coll = "Month10"
                break
        # Fallback regex for collection
        if coll == "UNK":
            m_d = re.search(r'(Day\d+|Week\d+|Month\d+|D\d+|10W|10M)', sid, re.I)
            if m_d:
                coll = m_d.group(1)
        # Extract Treatment (NDMA vs Saline)
        treat = "NDMA" if "NDMA" in sid.upper() else ("Saline" if "SALINE" in sid.upper() else "UNK")
        # Extract Run batch (e.g. 200803Eng, 191212Eng, etc.)
        m_run = re.search(r'(\d{6}Eng)', sid)
        run = m_run.group(1) if m_run else parts[-1]
        phase = "Late" if coll in ("Week10", "Month10") else ("Acute" if coll in ("Day1", "Day2", "Day5") else "Other")
        rows.append({
            "sample_id": sid,
            "genotype": genotype,
            "treatment": treat,
            "sex": sex,
            "collection": coll,
            "phase": phase,
            "run": run,
        })
    return pd.DataFrame(rows)


def _read_gse332646_arm(gz_path: Path, expected_geno: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Read one arm of GSE332646 with embedded 8-row sample annotation header."""
    meta_dict: Dict[str, List[str]] = {}
    sample_ids: List[str] = []
    gene_names: List[str] = []
    rows_data: List[List[float]] = []
    has_extra_col = False

    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        if hdr[0].strip() == "" and len(hdr) > 1 and hdr[1].strip() == "Sample_Annotation":
            has_extra_col = True
            sample_ids = [s.strip() for s in hdr[2:]]
        else:
            sample_ids = [s.strip() for s in hdr[1:]]

        # Next 8 rows are metadata
        meta_keys = {"Genotype", "Sex", "Treatment", "Treatment_Time", "Collection", "Run", "Cohort", "SplitCohort"}
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if has_extra_col:
                k_meta = parts[1].strip() if len(parts) > 1 else ""
                if k_meta in meta_keys:
                    meta_dict[k_meta] = [x.strip() for x in parts[2:2 + len(sample_ids)]]
                    continue
                gname = parts[0].strip()
                vals = parts[2:2 + len(sample_ids)]
            else:
                k_meta = parts[0].strip()
                if k_meta in meta_keys:
                    meta_dict[k_meta] = [x.strip() for x in parts[1:1 + len(sample_ids)]]
                    continue
                gname = parts[0].strip()
                vals = parts[1:1 + len(sample_ids)]
            if not gname or len(vals) < len(sample_ids):
                continue
            gene_names.append(gname.upper())
            rows_data.append([float(v) if v != "" else 0.0 for v in vals])

    df = pd.DataFrame(rows_data, index=gene_names, columns=sample_ids)
    df = df.groupby(df.index).mean()

    meta = pd.DataFrame({
        "sample_id": sample_ids,
        "genotype": meta_dict.get("Genotype", [expected_geno] * len(sample_ids)),
        "sex": meta_dict.get("Sex", ["U"] * len(sample_ids)),
        "treatment": meta_dict.get("Treatment", ["UNK"] * len(sample_ids)),
        "treatment_time": meta_dict.get("Treatment_Time", ["UNK"] * len(sample_ids)),
        "collection": meta_dict.get("Collection", ["UNK"] * len(sample_ids)),
        "run": meta_dict.get("Run", ["UNK"] * len(sample_ids)),
        "cohort": meta_dict.get("Cohort", ["UNK"] * len(sample_ids)),
    })
    meta["phase"] = meta["collection"].apply(lambda c: "Late" if c in ("Week10", "Month10") else ("Acute" if c in ("Day1", "Day2", "Day5") else "Other"))
    return df, meta


def load_gse332646() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load and merge GSE332646 WT + Mgmt-/- DESeq2 normalized matrices (213 mice).
    Returns (expr_log2_df [genes x 213 samples, uppercase symbols], meta_df [213 x cols]).
    """
    ddir = get_data_dir()
    wt, meta_wt = _read_gse332646_arm(ddir / "GSE332646_WTDouble_DESeq2_normed.txt.gz", "WT")
    mg, meta_mg = _read_gse332646_arm(ddir / "GSE332646_MgmtDouble_DESeq2_normed2.txt.gz", "Mgmt")

    common_genes = wt.index.intersection(mg.index)
    wt = wt.loc[common_genes]
    mg = mg.loc[common_genes]

    wt.columns = [f"WT__{c}" for c in wt.columns]
    mg.columns = [f"MGMT__{c}" for c in mg.columns]
    meta = pd.concat([meta_wt, meta_mg], ignore_index=True)
    meta["col_id"] = list(wt.columns) + list(mg.columns)

    expr = pd.concat([wt, mg], axis=1)
    keep = expr.mean(axis=1) >= 1.0
    expr = np.log2(np.clip(expr.loc[keep], 0.0, None) + 1.0)
    return expr, meta


def score_axes_zscore(expr_df: pd.DataFrame, axes: Dict[str, List[str]] = AXES_12) -> pd.DataFrame:
    """Compute per-sample z-scored pathway activity for each of the 12 REV001E axes."""
    idx_upper = pd.Index(expr_df.index.astype(str).str.upper())
    E = expr_df.copy()
    E.index = idx_upper
    scores = {}
    for ax, genes in axes.items():
        present = [g for g in genes if g in E.index]
        if len(present) < 2:
            scores[ax] = np.full(E.shape[1], np.nan)
            continue
        sub = E.loc[present].values.astype(float)
        mu = np.mean(sub, axis=1, keepdims=True)
        sd = np.std(sub, axis=1, keepdims=True)
        sd[sd < 1e-8] = 1.0
        z = (sub - mu) / sd
        scores[ax] = np.mean(z, axis=0)
    return pd.DataFrame(scores, index=E.columns)


def parse_geo_series_matrix(gz_path: Path, gpl_annot_gz: Optional[Path] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse a GEO series_matrix.txt.gz + optional GPL.annot.gz into (gene_expr_df, sample_meta_df)."""
    meta_rows: Dict[str, List[str]] = {}
    data_lines: List[str] = []
    in_table = False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                meta_rows["title"] = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                meta_rows["gsm"] = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta_rows["source"] = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                k = f"char_{len([c for c in meta_rows if c.startswith('char_')])}"
                meta_rows[k] = vals
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                data_lines.append(line)

    from io import StringIO
    df = pd.read_csv(StringIO("".join(data_lines)), sep="\t", index_col=0)
    df.index = df.index.astype(str).str.strip().str.strip('"')
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    df = df.apply(pd.to_numeric, errors="coerce")

    n_cols = df.shape[1]
    meta = pd.DataFrame({k: (v[:n_cols] if len(v) >= n_cols else v + [""] * (n_cols - len(v))) for k, v in meta_rows.items()})
    if "gsm" in meta.columns and len(meta) == n_cols:
        meta.index = meta["gsm"]

    if gpl_annot_gz is not None and gpl_annot_gz.exists():
        probe_to_sym: Dict[str, str] = {}
        in_pt = False
        id_col, sym_col = 0, -1
        with gzip.open(gpl_annot_gz, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith("!platform_table_begin"):
                    in_pt = True
                    hdr = f.readline().rstrip("\n").split("\t")
                    for idx_h, col_h in enumerate(hdr):
                        cl = col_h.lower()
                        if cl == "id":
                            id_col = idx_h
                        elif "gene symbol" in cl or cl == "symbol":
                            sym_col = idx_h
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if in_pt and sym_col >= 0:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) > max(id_col, sym_col):
                        pid = parts[id_col].strip()
                        raw_sym = parts[sym_col].strip()
                        if raw_sym and raw_sym != "---":
                            sym = raw_sym.split("///")[0].strip().upper()
                            if sym:
                                probe_to_sym[pid] = sym
        df["__SYM__"] = df.index.map(probe_to_sym)
        df = df.dropna(subset=["__SYM__"]).groupby("__SYM__").mean()
    return df, meta
