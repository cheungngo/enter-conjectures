# -*- coding: utf-8 -*-
# @title Study 4 (v3 Publication-Grade): Multi-Cohort AD Endotyping, LT Sub-Module & PDE4C/B Dissection, Infiltrate-Adjusted Meta-Corr, W4/W16 Responder Kinetics, MixedLM & 6-Gene LOCO Classifier
"""
Self-contained single-cell Google Colab pipeline for Study 4 (v3 / 103BvDv3).

Upgrades over v2 (103BvDv2):
  1. Immediate Bug Fixes (All 4 Cohorts Unlocked, 100% GPL570 Coverage, Zero QC Flags):
     - GSE36842 ALS (Acute Lesional Skin) & CLS (Chronic Lesional Skin) matched before CTRL
       -> unlocks paired Acute vs. Chronic H2 and k=4 cohort H1/H3 meta-analysis.
     - GSE107361 healthy control regex expanded (non-atopic, control, unaffected, non-AD fallback)
       plus diagnostic printing of first 5 OTHER safe_blob strings whenever n_OTHER > 0.
     - GPL570-absent genes replaced: LCE1A -> LCE2B (Barrier 11/11) and IL31 -> TSLP + IL33
       (Alarmin_Itch_Neurogenic 9/9) for 100% probe coverage across all modules.
  2. Mechanistic Dissection Upgrades (Resolving v2 Paradoxes):
     - Secondary LT sub-modules (outside 5-module H1 clustering): LT_Receptor_Effector
       (ALOX5, CYSLTR1, CYSLTR2, OXGR1) vs. LT_Enzymatic_Catabolic (ALOX5AP, LTC4S, LTA4H, GGT1, GGT5).
     - cAMP_Signaling companion module (ADCY1, ADCY2, PRKACA, CREB1, PDE7A, PDE8A) + targeted
       PDE4C (keratinocyte/barrier failure) vs. PDE4B (myeloid inflammation) dissection.
     - Lightweight bulk cell-composition proxies (Keratinocyte_Diff, Myeloid_DC, T_Cell_Infiltrate)
       + multivariable partial Spearman correlations adjusting for Type2 + T_Cell_Infiltrate + Myeloid_DC.
  3. Clinical & Translational Deep-Dives (GSE130588 & Trial Enrichment):
     - W16 Dupilumab Clinical Incomplete-Responder vs. Deep-Responder stratification.
     - Early (W0 -> W4) vs. Late (W4 -> W16) paired kinetic slopes across modules & key genes.
     - Compact 6-gene (ALOX5, CYSLTR1, PDE4B, PDE4C, FLG, LOR) L1/L2 logistic regression classifier
       strictly evaluated via Leave-One-Cohort-Out (LOCO) ROC-AUC and PR-AUC.
  4. Statistical & Visualization Hardening:
     - Linear Mixed-Effects longitudinal model (MixedLM: Outcome ~ Time * Treatment * Baseline_LT_High
       + (1 | patient_id)) across all W0, W4, and W16 observations alongside OLS DiD.
     - Upgraded 4-figure suite (4-cohort PCA/centroids, k=4 forest + LT sub-module comparison,
       W0->W4->W16 spaghetti + 3-col gene heatmap + W16 Deep vs. Incomplete Responders, and
       Fig 4 LOCO ROC curves + 6-gene weights) + comprehensive 14-section master summary .txt.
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

# =============================================================================
# 1. COLAB BOOTSTRAP & CONFIGURATION
# =============================================================================
IN_COLAB = False
try:
    import google.colab  # type: ignore
    IN_COLAB = True
except ImportError:
    IN_COLAB = False

AUTO_INSTALL_PACKAGES = True      # @param {type:"boolean"}
MOUNT_DRIVE = True               # @param {type:"boolean"}
DRIVE_EXPORT_DIR = str(ENTER_STUDIES_ROOT / "103B_v5")             # @param {type:"string"}
USE_GSEAPY_IF_AVAILABLE = True    # @param {type:"boolean"}
SSGSEA_ALPHA = 0.25               # @param {type:"number"}
BOOTSTRAP_RESAMPLES = 500         # @param {type:"integer"}
RANDOM_SEED = 42                  # @param {type:"integer"}

if IN_COLAB and AUTO_INSTALL_PACKAGES:
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "gseapy", "scikit-learn", "statsmodels", "seaborn"], check=False)

if MOUNT_DRIVE and IN_COLAB:
    from google.colab import drive  # type: ignore
    drive.mount(os.environ.get("COLAB_DRIVE_MOUNT", "/mnt/drive"), force_remount=False)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from scipy import stats
from sklearn.cluster import AgglomerativeClustering, KMeans
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    adjusted_rand_score,
    average_precision_score,
    balanced_accuracy_score,
    calinski_harabasz_score,
    f1_score,
    roc_auc_score,
    roc_curve,
    silhouette_score,
)
from sklearn.mixture import GaussianMixture
from sklearn.preprocessing import StandardScaler
from urllib3.util.retry import Retry

os.makedirs("data_study4", exist_ok=True)
os.makedirs("results_study4_v3", exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Study4-v3-AD-LT-Endotyping-Pipeline/3.0"})
_retry = Retry(total=5, backoff_factor=3, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET"])
SESSION.mount("https://", HTTPAdapter(max_retries=_retry))
SESSION.mount("http://", HTTPAdapter(max_retries=_retry))

# Five Core Clustering Modules (100% GPL570 coverage: LCE1A -> LCE2B)
MODULES = {
    "LT_Axis": [
        "ALOX5", "ALOX5AP", "LTC4S", "LTA4H", "GGT1", "GGT5",
        "CYSLTR1", "CYSLTR2", "OXGR1",
    ],
    "Type2": [
        "IL4R", "IL13", "IL13RA1", "CCL17", "CCL18", "CCL22",
        "CCL26", "POSTN", "STAT6", "GATA3",
    ],
    "Th17_Th22": [
        "IL17A", "IL17F", "IL22", "IL23A", "S100A7", "S100A8",
        "S100A9", "S100A12", "PI3", "DEFB4A", "CCL20",
    ],
    "Barrier": [
        "FLG", "LOR", "IVL", "ELOVL3", "ELOVL6", "CLDN1",
        "CLDN8", "KRT1", "KRT10", "LCE2B", "CDSN",
    ],
    "PDE4_Axis": [
        "PDE4A", "PDE4B", "PDE4C", "PDE4D",
    ],
}

# Secondary Mechanistic & Companion Modules (scored & tested in H2-H4, NOT used in 5-module H1 clustering)
SECONDARY_MODULES = {
    "LT_Receptor_Effector": ["ALOX5", "CYSLTR1", "CYSLTR2", "OXGR1"],
    "LT_Enzymatic_Catabolic": ["ALOX5AP", "LTC4S", "LTA4H", "GGT1", "GGT5"],
    "cAMP_Signaling": ["ADCY1", "ADCY2", "PRKACA", "CREB1", "PDE7A", "PDE8A"],
    "Alarmin_Itch_Neurogenic": ["TSLP", "IL33", "IL31RA", "OSMR", "TRPA1", "TRPV1", "MRGPRX2", "TAC1", "NGF"],
    "Mast_Eosinophil": ["TPSAB1", "CPA3", "KIT", "FCER1A", "CLC", "PRG2", "EPX"],
}

# Bulk Skin Cell-Composition Proxy Modules (for infiltrate-adjusted partial correlations)
CELL_PROXY_MODULES = {
    "Keratinocyte_Diff": ["KRT1", "KRT10", "IVL", "LOR", "FLG", "DSG1", "DSP"],
    "Myeloid_DC": ["CD14", "CD68", "ITGAM", "ITGAX", "CD1C", "FCGR3A", "AIF1", "LYZ"],
    "T_Cell_Infiltrate": ["CD3D", "CD3E", "CD2", "TRBC1", "CD4", "CD8A", "LCK", "PTPRC"],
}

COMPACT_CLASSIFIER_GENES = ["ALOX5", "CYSLTR1", "PDE4B", "PDE4C", "FLG", "LOR"]
KEY_DISSECTION_GENES = ["PDE4C", "PDE4B", "OXGR1", "ALOX5", "CYSLTR1", "CYSLTR2"]

ALL_MODULES = {**MODULES, **SECONDARY_MODULES, **CELL_PROXY_MODULES}
MOD_COLS = list(MODULES.keys())
SEC_COLS = list(SECONDARY_MODULES.keys())
CELL_COLS = list(CELL_PROXY_MODULES.keys())
ALL_MOD_COLS = list(ALL_MODULES.keys())
ALL_MODULE_GENES = {g for gl in ALL_MODULES.values() for g in gl} | set(COMPACT_CLASSIFIER_GENES)

GENE_ALIAS_NORMALIZATION = {
    "LORICRIN": "LOR",
    "DEFB4": "DEFB4A",
    "DEFB2": "DEFB4A",
    "HBD2": "DEFB4A",
    "IL4RA": "IL4R",
    "GPR99": "OXGR1",
    "P2RY15": "OXGR1",
    "FLAP": "ALOX5AP",
    "5-LO": "ALOX5",
    "5LO": "ALOX5",
    "5-LOX": "ALOX5",
    "CIG30": "ELOVL3",
    "LEP10": "LCE2B",
    "XP5": "LCE2B",
    "DPDE2": "PDE4A",
    "DPDE4": "PDE4B",
    "DPDE1": "PDE4C",
    "DPDE3": "PDE4D",
    "TPS1": "TPSAB1",
    "TPS2": "TPSAB1",
    "MRGX2": "MRGPRX2",
    "C9ORF26": "IL33",
    "NF-HEV": "IL33",
    "GPL": "IL31RA",
    "GLM-R": "IL31RA",
}

COHORT_URLS = {
    "GSE36842":  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36842/matrix/GSE36842_series_matrix.txt.gz",
    "GSE107361": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107361/matrix/GSE107361_series_matrix.txt.gz",
    "GSE130588": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130588/matrix/GSE130588_series_matrix.txt.gz",
    "GSE32924":  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE32nnn/GSE32924/matrix/GSE32924_series_matrix.txt.gz",
}
GPL570_ANNOT_URL = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"


# =============================================================================
# 2. STATISTICAL KERNELS (MULTIVARIABLE PARTIAL SPEARMAN, CLIFF'S DELTA, RE META)
# =============================================================================
def normalize_symbol(sym):
    s = str(sym).strip().upper()
    return GENE_ALIAS_NORMALIZATION.get(s, s)

def benjamini_hochberg(pvals):
    p = np.asarray(pvals, dtype=float)
    q = np.full(len(p), np.nan, dtype=float)
    valid = np.isfinite(p)
    if not np.any(valid):
        return q
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    m = len(ranked)
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = adj
    q[valid] = out
    return q

def partial_spearman(x, y, z):
    """
    Rank-based partial Spearman correlation between x and y controlling for 1 or more covariates z
    (1D array/Series or 2D array/DataFrame of covariates).
    """
    x_s = pd.Series(x).reset_index(drop=True)
    y_s = pd.Series(y).reset_index(drop=True)
    if isinstance(z, pd.DataFrame):
        z_df = z.reset_index(drop=True).copy()
    elif isinstance(z, pd.Series):
        z_df = z.reset_index(drop=True).to_frame("z0")
    else:
        arr = np.asarray(z)
        if arr.ndim == 1:
            z_df = pd.DataFrame({"z0": arr})
        else:
            z_df = pd.DataFrame(arr, columns=[f"z{i}" for i in range(arr.shape[1])])
    df = pd.concat([x_s.rename("x"), y_s.rename("y"), z_df], axis=1).dropna()
    n = len(df)
    p_cov = z_df.shape[1]
    if n < p_cov + 5:
        return np.nan, np.nan, n
    rx = stats.rankdata(df["x"].to_numpy(dtype=float))
    ry = stats.rankdata(df["y"].to_numpy(dtype=float))
    rz_cols = [stats.rankdata(df[c].to_numpy(dtype=float)) for c in z_df.columns]
    # Keep non-constant covariates
    rz_valid = [col for col in rz_cols if np.std(col) > 0]
    if not rz_valid:
        rho, p = stats.spearmanr(rx, ry)
        return float(rho), float(p), n
    A = np.column_stack([np.ones(n)] + rz_valid)
    res_x = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
    res_y = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
    if np.std(res_x) == 0 or np.std(res_y) == 0:
        return np.nan, np.nan, n
    r = float(np.clip(np.corrcoef(res_x, res_y)[0, 1], -0.999999, 0.999999))
    df_t = n - 2 - len(rz_valid)
    if df_t <= 0:
        return r, np.nan, n
    t_val = r * np.sqrt(df_t / (1.0 - r * r))
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=df_t))
    return r, p_val, n

def cliffs_delta_ci(x, y, n_boot=500, seed=RANDOM_SEED):
    x = np.asarray(pd.Series(x).dropna(), dtype=float)
    y = np.asarray(pd.Series(y).dropna(), dtype=float)
    if len(x) < 2 or len(y) < 2:
        return np.nan, np.nan, np.nan
    def _delta(a, b):
        diff = a[:, None] - b[None, :]
        return float((np.sum(diff > 0) - np.sum(diff < 0)) / (len(a) * len(b)))
    d = _delta(x, y)
    rng = np.random.default_rng(seed)
    boots = [_delta(rng.choice(x, size=len(x), replace=True), rng.choice(y, size=len(y), replace=True)) for _ in range(n_boot)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return round(d, 4), round(float(lo), 4), round(float(hi), 4)

def dersimonian_laird_corr_meta(rhos, ns):
    valid = [(float(r), int(n)) for r, n in zip(rhos, ns) if np.isfinite(r) and n >= 5]
    k = len(valid)
    if k == 0:
        return {"k": 0, "rho_RE": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "pval": np.nan, "Q": np.nan, "I2_pct": np.nan}
    if k == 1:
        r0, n0 = valid[0]
        z0 = np.arctanh(np.clip(r0, -0.9999, 0.9999))
        se0 = 1.0 / np.sqrt(max(n0 - 3, 1))
        return {
            "k": 1, "rho_RE": round(r0, 4),
            "ci_lo": round(float(np.tanh(z0 - 1.96 * se0)), 4),
            "ci_hi": round(float(np.tanh(z0 + 1.96 * se0)), 4),
            "pval": round(float(2.0 * stats.norm.sf(abs(z0 / se0))), 5),
            "Q": 0.0, "I2_pct": 0.0,
        }
    zs = np.array([np.arctanh(np.clip(r, -0.9999, 0.9999)) for r, _ in valid])
    vs = np.array([1.0 / max(n - 3, 1) for _, n in valid])
    ws = 1.0 / vs
    z_fe = float(np.sum(ws * zs) / np.sum(ws))
    Q = float(np.sum(ws * (zs - z_fe) ** 2))
    df = k - 1
    C = float(np.sum(ws) - np.sum(ws ** 2) / np.sum(ws))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    w_re = 1.0 / (vs + tau2)
    z_re = float(np.sum(w_re * zs) / np.sum(w_re))
    se_re = float(np.sqrt(1.0 / np.sum(w_re)))
    p_re = float(2.0 * stats.norm.sf(abs(z_re / se_re))) if se_re > 0 else np.nan
    return {
        "k": k,
        "rho_RE": round(float(np.tanh(z_re)), 4),
        "ci_lo": round(float(np.tanh(z_re - 1.96 * se_re)), 4),
        "ci_hi": round(float(np.tanh(z_re + 1.96 * se_re)), 4),
        "pval": round(p_re, 5) if np.isfinite(p_re) else np.nan,
        "Q": round(Q, 3),
        "I2_pct": round(I2, 1),
    }


# =============================================================================
# 3. GEO DOWNLOAD, MULTI-SYMBOL GPL570 MAPPER & v3 HARDENED METADATA PARSER
# =============================================================================
def download_file_cached(url, dest_path, timeout=180):
    dest = Path(dest_path)
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    r = SESSION.get(url, stream=True, timeout=timeout)
    r.raise_for_status()
    with open(dest, "wb") as fh:
        for chunk in r.iter_content(chunk_size=1024 * 256):
            if chunk:
                fh.write(chunk)
    return dest

def pick_best_gpl_symbol(raw_sym, priority_genes=ALL_MODULE_GENES):
    if not raw_sym or str(raw_sym).strip() in {"---", "nan", "None"}:
        return None
    cands = [normalize_symbol(tok) for tok in str(raw_sym).split("///") if tok.strip() and tok.strip() != "---"]
    if not cands:
        return None
    for c in cands:
        if c in priority_genes:
            return c
    return cands[0]

def load_gpl570_probe_map(cache_path="data_study4/GPL570.annot.gz"):
    p = download_file_cached(GPL570_ANNOT_URL, cache_path, timeout=180)
    probe_to_sym = {}
    in_table = False
    header = None
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if header is None:
                header = [h.strip().lower() for h in parts]
                id_idx = header.index("id") if "id" in header else 0
                sym_idx = next((i for i, h in enumerate(header) if "gene symbol" in h or h == "symbol"), 2)
                continue
            if len(parts) > max(id_idx, sym_idx):
                pid = parts[id_idx].strip()
                sym = pick_best_gpl_symbol(parts[sym_idx].strip())
                if pid and sym:
                    probe_to_sym[pid] = sym
    return probe_to_sym

def parse_geo_series_matrix(gz_path):
    meta_rows = {}
    char_idx = 0
    expr_lines = []
    in_table = False

    opener = gzip.open if str(gz_path).endswith(".gz") else open
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_table = False
                continue
            if in_table:
                expr_lines.append(line)
                continue
            if line.startswith("!Sample_"):
                parts = [p.strip().strip('"') for p in line.rstrip("\r\n").split("\t")]
                key = parts[0].replace("!Sample_", "")
                vals = parts[1:]
                if key == "characteristics_ch1":
                    key = f"char_{char_idx}"
                    char_idx += 1
                elif key in meta_rows:
                    key = f"{key}_{len(meta_rows)}"
                meta_rows[key] = vals

    if "geo_accession" not in meta_rows:
        raise ValueError(f"Missing !Sample_geo_accession in {gz_path}")
    n = len(meta_rows["geo_accession"])
    meta_df = pd.DataFrame({k: v for k, v in meta_rows.items() if len(v) == n})
    meta_df.index = meta_df["geo_accession"].astype(str)

    char_cols = [c for c in meta_df.columns if c.startswith("char_")]
    kv_records = {gsm: {} for gsm in meta_df.index}
    for col in char_cols:
        for gsm, raw_val in meta_df[col].items():
            s = str(raw_val).strip()
            if ":" in s:
                k, v = s.split(":", 1)
                kn = re.sub(r"[^a-z0-9]+", "_", k.strip().lower()).strip("_")
                if kn:
                    if kn in kv_records[gsm] and v.strip() and v.strip() != kv_records[gsm][kn]:
                        kv_records[gsm][kn] = f"{kv_records[gsm][kn]} | {v.strip()}"
                    else:
                        kv_records[gsm][kn] = v.strip()
    kv_df = pd.DataFrame.from_dict(kv_records, orient="index").reindex(meta_df.index).fillna("")
    kv_df.columns = [f"kv_{c}" for c in kv_df.columns]
    meta_df = pd.concat([meta_df, kv_df], axis=1)

    safe_cols = [c for c in meta_df.columns if c in {"title", "source_name_ch1"} or c.startswith("char_")]
    meta_df["safe_blob"] = meta_df[safe_cols].astype(str).agg(" | ".join, axis=1).str.lower()

    expr_df = pd.read_csv(io.StringIO("".join(expr_lines)), sep="\t", index_col=0, low_memory=False)
    expr_df.index = expr_df.index.astype(str).str.strip('"')
    expr_df.columns = [str(c).strip('"') for c in expr_df.columns]
    expr_df = expr_df.apply(pd.to_numeric, errors="coerce")
    return meta_df, expr_df

def collapse_probes_to_genes(expr_df, probe_map):
    df = expr_df.copy()
    df["__sym__"] = df.index.map(probe_map)
    df = df.dropna(subset=["__sym__"])
    num_cols = [c for c in df.columns if c != "__sym__"]
    df["__var__"] = df[num_cols].var(axis=1, skipna=True)
    df = df.sort_values("__var__", ascending=False).drop_duplicates(subset=["__sym__"], keep="first")
    df = df.set_index("__sym__")[num_cols]
    q99 = np.nanpercentile(df.to_numpy(dtype=float), 99)
    if q99 > 50:
        df = np.log2(np.clip(df, a_min=0, a_max=None) + 1.0)
    return df

def _pick_kv(meta_df, key_patterns):
    kv_cols = [c for c in meta_df.columns if c.startswith("kv_")]
    for pat in key_patterns:
        for c in kv_cols:
            if re.search(pat, c[3:]):
                ser = meta_df[c].astype(str).str.strip()
                if (ser != "").sum() > 0:
                    return ser, c
    return pd.Series("", index=meta_df.index), "none"

def parse_cohort_metadata(meta_df, gse_id, qc_flags):
    """
    v3 Hardened Metadata Parser:
      - Bug Fix 1a: Explicitly matches GSE36842 ALS (Acute Lesional Skin) & CLS (Chronic Lesional
        Skin) BEFORE the CTRL branch, unlocking paired Acute/Chronic H2 and k=4 cohort H1/H3.
      - Bug Fix 1b: Expands GSE107361 healthy control matching (non-atopic, control, unaffected,
        and non-AD/non-lesional control fallback) + prints first 5 OTHER safe_blob strings if any remain.
    """
    out = pd.DataFrame(index=meta_df.index)
    out["cohort"] = gse_id
    out["title"] = meta_df.get("title", "")

    safe_low = meta_df["safe_blob"].astype(str).str.lower()
    title_low = out["title"].astype(str).str.lower()

    time_ser, _ = _pick_kv(meta_df, [r"time", r"week", r"visit", r"day"])
    trt_ser, _ = _pick_kv(meta_df, [r"treatment", r"drug", r"arm", r"therapy", r"agent"])
    pid_ser, _ = _pick_kv(meta_df, [r"patient", r"subject", r"donor", r"individual", r"person"])
    scorad_ser, _ = _pick_kv(meta_df, [r"scorad"])
    easi_ser, _ = _pick_kv(meta_df, [r"easi"])

    tissues = []
    stages = []
    gse107361_ctrl_fallback = 0

    for gsm in meta_df.index:
        sb = str(safe_low.loc[gsm])
        tl = str(title_low.loc[gsm])
        t_val = "OTHER"
        st_val = "NA"

        # Stage detection (handles both full words and GSE36842 ALS/CLS codes)
        if re.search(r"\bacute\b|\bals\b", sb) or re.search(r"\bacute\b|\bals\b", tl):
            st_val = "Acute"
        elif re.search(r"\bchronic\b|\bcls\b", sb) or re.search(r"\bchronic\b|\bcls\b", tl):
            st_val = "Chronic"

        if gse_id == "GSE130588" and "kv_tissue" in meta_df.columns:
            tv = str(meta_df.loc[gsm, "kv_tissue"]).strip().lower()
            if re.search(r"non[-_\s]?lesional|^nl$|\bnl\b", tv):
                t_val = "NL"
            elif re.search(r"normal|healthy|control|^nn$", tv):
                t_val = "CTRL"
            elif re.search(r"lesional|^ls$|\bls\b", tv):
                t_val = "LS"
            else:
                t_val = "OTHER"
        else:
            # 1) Non-lesional FIRST (so "non-lesional" never matches "lesional")
            if re.search(r"non[-_\s]?lesional|uninvolved|\banl\b|\bad[-_]?nl\b|(?<![a-z])nl(?![a-z])", sb) or re.search(r"non[-_\s]?lesional|\bnl\b|\banl\b|\b\d+n\b", tl):
                t_val = "NL"
            # 2) Explicit GSE36842 ALS / CLS and lesional tags BEFORE CTRL check!
            elif re.search(r"\bals\b|\bcls\b|\blesional\b|\bacute\b|\bchronic\b|\bad[-_]?ls\b|\bal\b|(?<![a-z])ls(?![a-z])|(?<![a-z])al\d*\b", sb) or re.search(r"\bals\b|\bcls\b|\blesional\b|\bacute\b|\bchronic\b|\bls\b|\bal\b|\b\d+l\b", tl):
                t_val = "LS"
            # 3) Healthy / Normal / Control / Non-atopic
            elif re.search(r"\bhealthy\b|\bnormal\b|\bcontrol\b|\bctrl\b|\bhc\b|\bnn\b|(?<![a-z])nn\d*\b|non[-_\s]?atopic|unaffected|\bnorm\b", sb) or re.search(r"\bnormal\b|\bhealthy\b|\bcontrol\b|\bnn\b|non[-_\s]?atopic|\b\d+c\b", tl):
                t_val = "CTRL"
            # 4) GSE107361-specific fallback: samples with neither L/N lesion suffix nor AD/lesional tags are healthy controls
            elif gse_id == "GSE107361" and not re.search(r"lesional|atopic dermatitis|\bad\b|\b\d+[ln]\b", sb):
                t_val = "CTRL"
                gse107361_ctrl_fallback += 1
            else:
                t_val = "OTHER"

        tissues.append(t_val)
        stages.append(st_val)

    out["tissue_clean"] = tissues
    out["stage_clean"] = stages
    out["time_clean"] = np.where(time_ser.str.strip() != "", time_ser.str.strip(), "Baseline")
    out["trt_clean"] = np.where(trt_ser.str.strip() != "", trt_ser.str.strip(), "Untreated")

    # Age group (Pediatric vs Adult)
    age_clean = []
    for gsm in meta_df.index:
        sb = str(safe_low.loc[gsm])
        if re.search(r"pediatric|paediatric|child|infant|\bped\b|\bpeds\b", sb):
            age_clean.append("Pediatric")
        elif re.search(r"\badult\b|\badults\b", sb):
            age_clean.append("Adult")
        else:
            m_num = re.search(r"age[^0-9]*([0-9]+(?:\.[0-9]+)?)", sb)
            if m_num:
                age_clean.append("Pediatric" if float(m_num.group(1)) < 18.0 else "Adult")
            else:
                age_clean.append("Adult" if gse_id in {"GSE130588", "GSE32924", "GSE36842"} else "NA")
    out["age_group"] = age_clean

    # Patient ID (pairs P110 - ALS & P110 - CLS -> GSE36842_p110; Subject 101001 W0/W4/W16 -> GSE130588_subject_101001)
    pids = []
    for gsm in meta_df.index:
        p = str(pid_ser.loc[gsm]).strip()
        if not p:
            tl = str(title_low.loc[gsm])
            m = re.search(r"(subject[\s_-]*\d+|patient[\s_-]*\d+|subj[\s_-]*\d+|ad[\s_-]*\d+|\bp\d+\b|\bs\d+\b|\b\d{4,}\b)", tl)
            if m:
                p = re.sub(r"[\s_-]+", "_", m.group(1)).strip("_")
            else:
                base = re.sub(r"[\s_-]*(acute|chronic|lesional|non[-_\s]?lesional|normal|\bals\b|\bcls\b|\bnl\b|\bls\b|\bal\b|\banl\b|\bnn\b)[\s_-]*", "", tl).strip(" _-,")
                p = base if base else gsm
        pids.append(f"{gse_id}_{p}")
    out["patient_id"] = pids

    def _parse_num(ser, kw):
        vals = []
        for gsm in meta_df.index:
            s = str(ser.loc[gsm]).strip()
            if s:
                m = re.search(r"([0-9]+(?:\.[0-9]+)?)", s)
                vals.append(float(m.group(1)) if m else np.nan)
            else:
                m = re.search(rf"{kw}[^0-9.-]*([0-9]+(?:\.[0-9]+)?)", str(safe_low.loc[gsm]))
                vals.append(float(m.group(1)) if m else np.nan)
        return vals

    out["scorad"] = _parse_num(scorad_ser, "scorad")
    out["easi"] = _parse_num(easi_ser, "easi")

    # Hard QC Audit Checks + Diagnostic OTHER safe_blob printing
    n_ls = int((out["tissue_clean"] == "LS").sum())
    n_oth = int((out["tissue_clean"] == "OTHER").sum())
    if gse107361_ctrl_fallback > 0:
        print(f"    [INFO] {gse_id}: {gse107361_ctrl_fallback} non-AD/non-lesional samples routed to CTRL via GSE107361 control fallback.")
    if n_ls == 0:
        qc_flags.append(f"HARD QC FLAG ({gse_id}): n_LS == 0! Inspect safe_blob / char_* columns.")
    if n_oth > 0:
        oth_gsms = out.index[out["tissue_clean"] == "OTHER"][:5].tolist()
        diag_blobs = [f"{g}: {safe_low.loc[g][:120]}" for g in oth_gsms]
        print(f"    [DIAG] {gse_id} first {len(diag_blobs)} OTHER safe_blob strings:")
        for db in diag_blobs:
            print(f"           {db}")
        qc_flags.append(f"HARD QC FLAG ({gse_id}): {n_oth} OTHER sample(s). Sample safe_blobs: {' || '.join(diag_blobs)}")
    if gse_id == "GSE130588":
        ls_w0 = int(((out["tissue_clean"] == "LS") & out["time_clean"].str.contains(r"0|base", case=False, regex=True)).sum())
        dupi_w16 = int(((out["tissue_clean"] == "LS") & out["time_clean"].str.contains(r"16", case=False, regex=True) & out["trt_clean"].str.contains(r"dupi", case=False, regex=True)).sum())
        if ls_w0 < 5 or dupi_w16 < 5:
            qc_flags.append(f"GSE130588 ARM SIZE WARNING: LS_W0={ls_w0}, Dupi_W16={dupi_w16} (<5).")

    return out


# =============================================================================
# 4. DUAL SCORING ENGINE (ssGSEA + CTRL-ANCHORED Z-COMPOSITE)
# =============================================================================
def native_ssgsea(expr_df, gene_sets, alpha=SSGSEA_ALPHA):
    genes = expr_df.index.to_numpy()
    n_genes = len(genes)
    ranks = expr_df.rank(axis=0, method="average", ascending=True).to_numpy(dtype=np.float64)
    order = np.argsort(-ranks, axis=0)
    scores = {}
    for mod_name, g_list in gene_sets.items():
        gset = set(g_list)
        in_set = np.array([g in gset for g in genes], dtype=bool)
        n_hit = int(in_set.sum())
        n_miss = n_genes - n_hit
        if n_hit < 2 or n_miss == 0:
            scores[mod_name] = np.full(expr_df.shape[1], np.nan)
            continue
        mod_es = np.empty(expr_df.shape[1], dtype=np.float64)
        for j in range(expr_df.shape[1]):
            ord_j = order[:, j]
            hits_j = in_set[ord_j]
            r_j = ranks[ord_j, j]
            w = np.where(hits_j, np.power(np.maximum(r_j, 1e-9), alpha), 0.0)
            w_sum = float(w.sum())
            if w_sum <= 0:
                mod_es[j] = np.nan
                continue
            p_hit = np.cumsum(w / w_sum)
            p_miss = np.cumsum((~hits_j).astype(np.float64) / n_miss)
            mod_es[j] = float(np.sum(p_hit - p_miss)) / n_genes
        scores[mod_name] = mod_es
    return pd.DataFrame(scores, index=expr_df.columns)

def run_cohort_ssgsea(expr_df, gene_sets=ALL_MODULES):
    if USE_GSEAPY_IF_AVAILABLE:
        try:
            import gseapy as gp
            ss = gp.ssgsea(data=expr_df, gene_sets=gene_sets, outdir=None, sample_norm_method="rank", no_plot=True, threads=4, min_size=2)
            piv = ss.res2d.pivot(index="Name", columns="Term", values="NES").astype(float)
            if set(gene_sets.keys()).issubset(set(piv.columns)):
                return piv[list(gene_sets.keys())], "gseapy_NES"
        except Exception as e:
            print(f"    [WARN] gseapy fallback to native ssGSEA ({e})")
    return native_ssgsea(expr_df, gene_sets), "native_ssGSEA"

def compute_ctrl_anchored_z_composites(expr_df, meta_df, gene_sets=ALL_MODULES):
    ctrl_cols = meta_df.index[meta_df["tissue_clean"] == "CTRL"].intersection(expr_df.columns)
    ref_label = "CTRL"
    if len(ctrl_cols) < 3:
        ctrl_cols = meta_df.index[meta_df["tissue_clean"] == "NL"].intersection(expr_df.columns)
        ref_label = "NL_fallback"
    if len(ctrl_cols) < 3:
        ctrl_cols = expr_df.columns
        ref_label = "All_fallback"

    ref_mu = expr_df[ctrl_cols].mean(axis=1)
    ref_sd = expr_df[ctrl_cols].std(axis=1, ddof=1).replace(0, np.nan)
    z_mat = expr_df.sub(ref_mu, axis=0).div(ref_sd, axis=0)

    out = {}
    for mod_name, g_list in gene_sets.items():
        ov = [g for g in g_list if g in z_mat.index]
        out[f"{mod_name}_zCTRL"] = z_mat.loc[ov].mean(axis=0) if ov else np.nan
    return pd.DataFrame(out, index=expr_df.columns), ref_label


# =============================================================================
# 5. COMPACT 6-GENE PROSPECTIVE BIOMARKER CLASSIFIER (LOCO ROC-AUC / PR-AUC)
# =============================================================================
def run_compact_6gene_loco_classifier(ls_base, gene_expr_by_cohort, panel_genes=COMPACT_CLASSIFIER_GENES):
    """
    Train minimal L2 and L1 logistic regression classifiers on within-cohort z-scored expression
    of the 6-gene panel (ALOX5, CYSLTR1, PDE4B, PDE4C, FLG, LOR), evaluated strictly via
    Leave-One-Cohort-Out (LOCO) ROC-AUC, PR-AUC, F1, and Balanced Accuracy.
    """
    gene_rows = []
    for coh, expr_df in gene_expr_by_cohort.items():
        sub_gsms = ls_base.index[ls_base["cohort"] == coh].intersection(expr_df.columns)
        if len(sub_gsms) == 0:
            continue
        present = [g for g in panel_genes if g in expr_df.index]
        sub_mat = expr_df.loc[present, sub_gsms].T
        # Within-cohort z-score per gene across baseline lesional samples (matches endotype normalization)
        sub_z = (sub_mat - sub_mat.mean(axis=0)) / sub_mat.std(axis=0, ddof=0).replace(0, np.nan)
        gene_rows.append(sub_z)
    if not gene_rows:
        return pd.DataFrame(), pd.DataFrame(), {}

    X_df = pd.concat(gene_rows, axis=0).reindex(ls_base.index).fillna(0.0)
    avail_genes = [g for g in panel_genes if g in X_df.columns]
    X_df = X_df[avail_genes]
    y = ls_base["is_LT_High"].astype(int).to_numpy()
    cohorts = ls_base["cohort"].to_numpy()
    uniq_cohorts = sorted(np.unique(cohorts).tolist())

    eval_rows = []
    roc_curves = {}
    coef_rows = []

    for penalty, solver in [("l2", "lbfgs"), ("l1", "liblinear")]:
        oof_probs = np.full(len(y), np.nan, dtype=float)
        for held in uniq_cohorts:
            tr_m = (cohorts != held)
            te_m = (cohorts == held)
            if len(np.unique(y[tr_m])) < 2 or len(np.unique(y[te_m])) < 2:
                continue
            scaler = StandardScaler()
            X_tr = scaler.fit_transform(X_df.loc[tr_m].to_numpy(dtype=float))
            X_te = scaler.transform(X_df.loc[te_m].to_numpy(dtype=float))
            clf = LogisticRegression(penalty=penalty, C=1.0, solver=solver, class_weight="balanced", max_iter=1000, random_state=RANDOM_SEED)
            clf.fit(X_tr, y[tr_m])
            probs = clf.predict_proba(X_te)[:, 1]
            preds = (probs >= 0.5).astype(int)
            oof_probs[te_m] = probs
            auc_val = float(roc_auc_score(y[te_m], probs))
            ap_val = float(average_precision_score(y[te_m], probs))
            eval_rows.append({
                "penalty": penalty.upper(), "held_out_cohort": held, "n_test": int(te_m.sum()),
                "n_LT_High": int(y[te_m].sum()),
                "ROC_AUC": round(auc_val, 4),
                "PR_AUC": round(ap_val, 4),
                "F1": round(float(f1_score(y[te_m], preds, zero_division=0)), 4),
                "Balanced_Acc": round(float(balanced_accuracy_score(y[te_m], preds)), 4),
            })
            if penalty == "l2":
                fpr, tpr, _ = roc_curve(y[te_m], probs)
                roc_curves[held] = (fpr, tpr, auc_val, ap_val)

        valid_oof = np.isfinite(oof_probs)
        if valid_oof.sum() >= 10 and len(np.unique(y[valid_oof])) == 2:
            oof_auc = float(roc_auc_score(y[valid_oof], oof_probs[valid_oof]))
            oof_ap = float(average_precision_score(y[valid_oof], oof_probs[valid_oof]))
            oof_preds = (oof_probs[valid_oof] >= 0.5).astype(int)
            eval_rows.append({
                "penalty": penalty.upper(), "held_out_cohort": "POOLED_OOF", "n_test": int(valid_oof.sum()),
                "n_LT_High": int(y[valid_oof].sum()),
                "ROC_AUC": round(oof_auc, 4),
                "PR_AUC": round(oof_ap, 4),
                "F1": round(float(f1_score(y[valid_oof], oof_preds, zero_division=0)), 4),
                "Balanced_Acc": round(float(balanced_accuracy_score(y[valid_oof], oof_preds)), 4),
            })
            if penalty == "l2":
                fpr, tpr, _ = roc_curve(y[valid_oof], oof_probs[valid_oof])
                roc_curves["POOLED_OOF"] = (fpr, tpr, oof_auc, oof_ap)

        # Full-cohort standardized coefficients for interpretability
        scaler_full = StandardScaler()
        X_full = scaler_full.fit_transform(X_df.to_numpy(dtype=float))
        clf_full = LogisticRegression(penalty=penalty, C=1.0, solver=solver, class_weight="balanced", max_iter=1000, random_state=RANDOM_SEED).fit(X_full, y)
        for g, w in zip(avail_genes, clf_full.coef_[0]):
            coef_rows.append({"penalty": penalty.upper(), "gene": g, "std_coef": round(float(w), 4)})

    return pd.DataFrame(eval_rows), pd.DataFrame(coef_rows), roc_curves


# =============================================================================
# 6. MAIN END-TO-END STUDY 4 (v3 PUBLICATION-GRADE) PIPELINE
# =============================================================================
def run_study4_v3_pipeline():
    t0 = time.time()
    qc_flags = []
    print("=" * 108)
    print("STUDY 4 (v3 PUBLICATION-GRADE): 4-COHORT AD ENDOTYPING, LT/PDE4 DISSECTION, MIXEDLM & 6-GENE CLASSIFIER")
    print("=" * 108)

    # -------------------------------------------------------------------------
    # STEP 1: Download & Score All 4 Cohorts (ssGSEA + CTRL-Anchored Z-Composite)
    # -------------------------------------------------------------------------
    print("\n[STEP 1/6] Downloading GPL570 & 4 GEO cohorts (v3 ALS/CLS & GSE107361 CTRL fixes)...")
    probe_map = load_gpl570_probe_map()
    all_scored = []
    cohort_inv_rows = []
    cohort_previews = {}
    gene_expr_by_cohort = {}
    gse130588_expr = pd.DataFrame()
    gse130588_meta = pd.DataFrame()
    ssgsea_engine = ""
    dual_concordance_rows = []

    for gse_id, url in COHORT_URLS.items():
        try:
            gz_path = download_file_cached(url, f"data_study4/{gse_id}_series_matrix.txt.gz")
            raw_meta, raw_expr = parse_geo_series_matrix(gz_path)
            expr_gene = collapse_probes_to_genes(raw_expr, probe_map)
            meta = parse_cohort_metadata(raw_meta, gse_id, qc_flags)
            gene_expr_by_cohort[gse_id] = expr_gene
            cohort_previews[gse_id] = meta[["cohort", "title", "tissue_clean", "stage_clean", "age_group", "time_clean", "trt_clean", "patient_id", "scorad"]].head(4)

            if gse_id == "GSE130588":
                gse130588_expr = expr_gene
                gse130588_meta = meta

            ss_mat, engine = run_cohort_ssgsea(expr_gene, ALL_MODULES)
            ssgsea_engine = engine
            zc_mat, zref = compute_ctrl_anchored_z_composites(expr_gene, meta, ALL_MODULES)
            merged = meta.join(ss_mat, how="inner").join(zc_mat, how="left")
            # Attach key individual gene expression columns for downstream dissection
            for g in set(KEY_DISSECTION_GENES) | set(COMPACT_CLASSIFIER_GENES):
                if g in expr_gene.index:
                    merged[f"gene_{g}"] = expr_gene.loc[g].reindex(merged.index)
            all_scored.append(merged)

            for m in MOD_COLS + ["LT_Receptor_Effector", "LT_Enzymatic_Catabolic"]:
                rho_d, _ = stats.spearmanr(merged[m], merged[f"{m}_zCTRL"], nan_policy="omit")
                dual_concordance_rows.append({"cohort": gse_id, "module": m, "z_ref": zref, "ssGSEA_vs_zCTRL_rho": round(float(rho_d), 4)})

            missing_report = []
            for m, gl in ALL_MODULES.items():
                miss_g = sorted(set(gl) - set(expr_gene.index))
                if miss_g:
                    missing_report.append(f"{m}:miss({','.join(miss_g)})")
            if missing_report and gse_id == "GSE130588":
                qc_flags.append(f"MODULE COVERAGE <100% (GPL570): {'; '.join(missing_report)}")

            cov_str = ", ".join(f"{m}:{len(set(gl) & set(expr_gene.index))}/{len(gl)}" for m, gl in MODULES.items())
            cohort_inv_rows.append({
                "cohort": gse_id, "status": "OK", "n_samples": len(merged), "n_genes": len(expr_gene),
                "n_LS": int((merged["tissue_clean"] == "LS").sum()),
                "n_NL": int((merged["tissue_clean"] == "NL").sum()),
                "n_CTRL": int((merged["tissue_clean"] == "CTRL").sum()),
                "n_OTHER": int((merged["tissue_clean"] == "OTHER").sum()),
                "z_ref": zref,
                "n_SCORAD": int(merged["scorad"].notna().sum()),
                "n_EASI": int(merged["easi"].notna().sum()),
                "module_coverage": cov_str,
                "missing_genes": "; ".join(missing_report) if missing_report else "None (100%)",
            })
            print(f"  [OK] {gse_id:10s}: n={len(merged):3d} | LS={int((merged['tissue_clean']=='LS').sum())}, NL={int((merged['tissue_clean']=='NL').sum())}, CTRL={int((merged['tissue_clean']=='CTRL').sum())}, OTHER={int((merged['tissue_clean']=='OTHER').sum())} | z_ref={zref}")
        except Exception as e:
            qc_flags.append(f"COHORT LOAD FAILED ({gse_id}): {e}")
            cohort_inv_rows.append({"cohort": gse_id, "status": f"ERROR: {e}", "n_samples": 0, "n_genes": 0, "n_LS": 0, "n_NL": 0, "n_CTRL": 0, "n_OTHER": 0, "z_ref": "NA", "n_SCORAD": 0, "n_EASI": 0, "module_coverage": "", "missing_genes": ""})

    cohort_inv_df = pd.DataFrame(cohort_inv_rows)
    cohort_inv_df.to_csv("results_study4_v3/results_cohort_inventory.csv", index=False)
    dual_conc_df = pd.DataFrame(dual_concordance_rows)
    dual_conc_df.to_csv("results_study4_v3/results_dual_scoring_concordance.csv", index=False)

    pooled_df = pd.concat(all_scored, axis=0)
    pooled_df.index.name = "gsm"
    pooled_df.to_csv("results_study4_v3/results_all_samples_scores.csv")

    # -------------------------------------------------------------------------
    # STEP 2: Patient Deduplication (GSE36842) + H1 Clustering + 6-Gene LOCO Classifier
    # -------------------------------------------------------------------------
    print("\n[STEP 2/6] Running H1 4-cohort clustering, Bootstrap, LOCO projection & 6-gene LOCO classifier...")
    is_base = pooled_df["time_clean"].str.contains(r"base|week[\s_-]*0|\bw0\b|^0$|pre", case=False, regex=True)
    ls_base_all = pooled_df[(pooled_df["tissue_clean"] == "LS") & is_base].copy()

    def _dedup_gse36842(df_in, prefer_stage="Chronic"):
        g36 = df_in[df_in["cohort"] == "GSE36842"].copy()
        other = df_in[df_in["cohort"] != "GSE36842"].copy()
        if g36.empty:
            return df_in.copy()
        g36["__prio__"] = np.where(g36["stage_clean"] == prefer_stage, 0, 1)
        g36_dedup = g36.sort_values("__prio__").drop_duplicates(subset=["patient_id"], keep="first").drop(columns=["__prio__"])
        return pd.concat([other, g36_dedup], axis=0)

    ls_base = _dedup_gse36842(ls_base_all, prefer_stage="Chronic")
    ls_base_acute_sens = _dedup_gse36842(ls_base_all, prefer_stage="Acute")

    ls_z = ls_base.groupby("cohort")[ALL_MOD_COLS].transform(lambda x: (x - x.mean()) / x.std(ddof=0) if x.std(ddof=0) > 0 else 0.0)
    for c in ALL_MOD_COLS:
        ls_base[f"{c}_z"] = ls_z[c]
    X_core = ls_z[MOD_COLS].to_numpy(dtype=float)

    clust_eval_rows = []
    best_k, best_sil = 2, -1.0
    for k in [2, 3, 4, 5]:
        if len(X_core) <= k + 3:
            continue
        km = KMeans(n_clusters=k, n_init=50, random_state=RANDOM_SEED).fit(X_core)
        wd = AgglomerativeClustering(n_clusters=k, linkage="ward").fit(X_core)
        gmm = GaussianMixture(n_components=k, covariance_type="full", n_init=10, random_state=RANDOM_SEED).fit(X_core)
        sil_km = float(silhouette_score(X_core, km.labels_))
        clust_eval_rows.append({
            "k": k,
            "kmeans_silhouette": round(sil_km, 4),
            "kmeans_CH": round(float(calinski_harabasz_score(X_core, km.labels_)), 2),
            "ward_silhouette": round(float(silhouette_score(X_core, wd.labels_)), 4),
            "ward_CH": round(float(calinski_harabasz_score(X_core, wd.labels_)), 2),
            "gmm_BIC": round(float(gmm.bic(X_core)), 2),
            "kmeans_vs_ward_ARI": round(float(adjusted_rand_score(km.labels_, wd.labels_)), 4),
            "kmeans_vs_gmm_ARI": round(float(adjusted_rand_score(km.labels_, gmm.predict(X_core))), 4),
        })
        if sil_km > best_sil:
            best_k, best_sil = k, sil_km

    clust_eval_df = pd.DataFrame(clust_eval_rows)
    clust_eval_df.to_csv("results_study4_v3/results_h1_clustering_model_selection.csv", index=False)

    km_final = KMeans(n_clusters=best_k, n_init=50, random_state=RANDOM_SEED).fit(X_core)
    wd_final = AgglomerativeClustering(n_clusters=best_k, linkage="ward").fit(X_core)
    ls_base["kmeans_cluster"] = km_final.labels_
    ls_base["ward_cluster"] = wd_final.labels_

    centroids = ls_z[ALL_MOD_COLS].groupby(ls_base["kmeans_cluster"]).mean().round(3)
    lt_high_id = int(centroids["LT_Axis"].idxmax())
    ls_base["is_LT_High"] = (ls_base["kmeans_cluster"] == lt_high_id)
    ward_lt_id = int(ls_z["LT_Axis"].groupby(ls_base["ward_cluster"]).mean().idxmax())
    ls_base["is_LT_High_Ward"] = (ls_base["ward_cluster"] == ward_lt_id)
    ls_base.to_csv("results_study4_v3/results_h1_baseline_endotypes.csv")
    centroids.to_csv("results_study4_v3/results_h1_cluster_centroids.csv")

    # Bootstrap stability (500 resamples -> Jaccard)
    rng = np.random.default_rng(RANDOM_SEED)
    orig_lt_set = set(np.where(ls_base["is_LT_High"].to_numpy())[0])
    jaccards = []
    for _ in range(BOOTSTRAP_RESAMPLES):
        b_idx = rng.choice(len(X_core), size=len(X_core), replace=True)
        km_b = KMeans(n_clusters=best_k, n_init=10, random_state=int(rng.integers(0, 1e6))).fit(X_core[b_idx])
        lt_b = int(np.argmax(km_b.cluster_centers_[:, 0]))
        b_set = set(np.where(km_b.predict(X_core) == lt_b)[0])
        union_n = len(orig_lt_set | b_set)
        if union_n > 0:
            jaccards.append(len(orig_lt_set & b_set) / union_n)
    boot_jaccard_mean = round(float(np.mean(jaccards)), 4) if jaccards else np.nan
    boot_jaccard_lo, boot_jaccard_hi = (round(float(np.percentile(jaccards, 2.5)), 4), round(float(np.percentile(jaccards, 97.5)), 4)) if jaccards else (np.nan, np.nan)

    # LOCO Centroid Projection
    loco_rows = []
    cohorts_present = sorted(ls_base["cohort"].unique().tolist())
    for held in cohorts_present:
        tr_m = (ls_base["cohort"] != held).to_numpy()
        te_m = (ls_base["cohort"] == held).to_numpy()
        if tr_m.sum() < best_k + 2 or te_m.sum() < 3:
            continue
        km_loco = KMeans(n_clusters=best_k, n_init=30, random_state=RANDOM_SEED).fit(X_core[tr_m])
        lt_loco = int(np.argmax(km_loco.cluster_centers_[:, 0]))
        pred_te = (km_loco.predict(X_core[te_m]) == lt_loco)
        true_te = ls_base.loc[te_m, "is_LT_High"].to_numpy()
        loco_rows.append({
            "held_out_cohort": held, "n_held_out": int(te_m.sum()),
            "pooled_LT_High_pct": round(100.0 * float(true_te.mean()), 1),
            "LOCO_projected_LT_High_pct": round(100.0 * float(pred_te.mean()), 1),
            "LOCO_F1_vs_pooled": round(float(f1_score(true_te, pred_te, zero_division=0)), 4),
            "LOCO_ARI": round(float(adjusted_rand_score(true_te, pred_te)), 4),
        })
    loco_df = pd.DataFrame(loco_rows)
    loco_df.to_csv("results_study4_v3/results_h1_loco_validation.csv", index=False)

    # Compact 6-gene LOCO Classifier
    clf_eval_df, clf_coef_df, roc_curves = run_compact_6gene_loco_classifier(ls_base, gene_expr_by_cohort)
    clf_eval_df.to_csv("results_study4_v3/results_h1_compact_6gene_loco_classifier.csv", index=False)
    clf_coef_df.to_csv("results_study4_v3/results_h1_compact_6gene_coefficients.csv", index=False)

    prev_by_cohort = ls_base.groupby("cohort").agg(
        n_LS_dedup=("is_LT_High", "size"),
        n_LT_High=("is_LT_High", "sum"),
        pct_LT_High_KMeans=("is_LT_High", lambda s: round(100.0 * s.mean(), 1)),
        pct_LT_High_Ward=("is_LT_High_Ward", lambda s: round(100.0 * s.mean(), 1)),
    ).reset_index()
    prev_by_cohort.to_csv("results_study4_v3/results_h1_prevalence_by_cohort.csv", index=False)
    het_p = np.nan
    if len(prev_by_cohort) >= 2:
        cont = np.column_stack([prev_by_cohort["n_LT_High"], prev_by_cohort["n_LS_dedup"] - prev_by_cohort["n_LT_High"]])
        if cont.min() >= 0 and cont.sum(axis=0).min() > 0:
            _, het_p, _, _ = stats.chi2_contingency(cont)

    ls_z_ac = ls_base_acute_sens.groupby("cohort")[MOD_COLS].transform(lambda x: (x - x.mean()) / x.std(ddof=0) if x.std(ddof=0) > 0 else 0.0)
    km_ac = KMeans(n_clusters=best_k, n_init=50, random_state=RANDOM_SEED).fit(ls_z_ac[MOD_COLS].to_numpy(dtype=float))
    lt_ac = int(np.argmax(km_ac.cluster_centers_[:, 0]))
    acute_sens_prev = round(100.0 * float((km_ac.labels_ == lt_ac).mean()), 1)

    # -------------------------------------------------------------------------
    # STEP 3: H2 (Paired Acute/Chronic + Pediatric/Adult) & H3 (k=4 RE Meta + Infiltrate-Adjusted Partial)
    # -------------------------------------------------------------------------
    print("\n[STEP 3/6] Running H2 (paired stage & age tests) & H3 (k=4 RE meta + infiltrate-adjusted partial corr)...")
    h2_rows = []
    g36_all = ls_base_all[(ls_base_all["cohort"] == "GSE36842") & (ls_base_all["stage_clean"].isin(["Acute", "Chronic"]))]
    if g36_all["stage_clean"].nunique() == 2:
        ac_df = g36_all[g36_all["stage_clean"] == "Acute"].drop_duplicates("patient_id").set_index("patient_id")
        ch_df = g36_all[g36_all["stage_clean"] == "Chronic"].drop_duplicates("patient_id").set_index("patient_id")
        shared_p = ac_df.index.intersection(ch_df.index)
        for mod in MOD_COLS + SEC_COLS:
            _, p_mwu = stats.mannwhitneyu(ac_df[mod].dropna(), ch_df[mod].dropna())
            p_wilc = float(stats.wilcoxon(ac_df.loc[shared_p, mod], ch_df.loc[shared_p, mod]).pvalue) if len(shared_p) >= 5 else np.nan
            d, lo, hi = cliffs_delta_ci(ac_df[mod], ch_df[mod], n_boot=400)
            h2_rows.append({
                "contrast": "GSE36842_Acute_vs_Chronic", "module": mod,
                "n_A": len(ac_df), "n_B": len(ch_df), "n_paired": len(shared_p),
                "median_A": round(float(ac_df[mod].median()), 4), "median_B": round(float(ch_df[mod].median()), 4),
                "cliffs_delta": d, "delta_CI95_lo": lo, "delta_CI95_hi": hi,
                "primary_pval": round(p_wilc if np.isfinite(p_wilc) else float(p_mwu), 5),
                "test_type": "Paired_Wilcoxon" if np.isfinite(p_wilc) else "MWU",
            })

    g107 = ls_base[(ls_base["cohort"] == "GSE107361") & (ls_base["age_group"].isin(["Pediatric", "Adult"]))]
    if g107["age_group"].nunique() == 2:
        ped_df = g107[g107["age_group"] == "Pediatric"]
        adu_df = g107[g107["age_group"] == "Adult"]
        for mod in MOD_COLS + SEC_COLS:
            _, p_mwu = stats.mannwhitneyu(ped_df[mod].dropna(), adu_df[mod].dropna())
            d, lo, hi = cliffs_delta_ci(ped_df[mod], adu_df[mod], n_boot=400)
            h2_rows.append({
                "contrast": "GSE107361_Pediatric_vs_Adult", "module": mod,
                "n_A": len(ped_df), "n_B": len(adu_df), "n_paired": 0,
                "median_A": round(float(ped_df[mod].median()), 4), "median_B": round(float(adu_df[mod].median()), 4),
                "cliffs_delta": d, "delta_CI95_lo": lo, "delta_CI95_hi": hi,
                "primary_pval": round(float(p_mwu), 5), "test_type": "MWU",
            })
    h2_df = pd.DataFrame(h2_rows)
    if not h2_df.empty:
        h2_df["fdr"] = np.round(benjamini_hochberg(h2_df["primary_pval"].to_numpy(dtype=float)), 5)
    h2_df.to_csv("results_study4_v3/results_h2_stage_age_enrichment.csv", index=False)

    # H3A: k=4 RE Meta-Analysis + Type2-Adjusted + Infiltrate-Adjusted Partial Spearman
    lt_targets = ["LT_Axis", "LT_Receptor_Effector", "LT_Enzymatic_Catabolic"]
    partner_mods = ["Type2", "Th17_Th22", "Barrier", "PDE4_Axis", "cAMP_Signaling", "Alarmin_Itch_Neurogenic", "Mast_Eosinophil", "Keratinocyte_Diff", "Myeloid_DC", "T_Cell_Infiltrate"]
    meta_corr_rows = []
    for m1 in lt_targets:
        for m2 in partner_mods:
            if m1 == m2:
                continue
            c_rhos, c_ns = [], []
            for coh in cohorts_present:
                sub_c = ls_base[ls_base["cohort"] == coh]
                if len(sub_c) >= 6:
                    r_c, _ = stats.spearmanr(sub_c[m1], sub_c[m2], nan_policy="omit")
                    c_rhos.append(r_c); c_ns.append(len(sub_c))
            re_m = dersimonian_laird_corr_meta(c_rhos, c_ns)
            pr_t2, pp_t2, _ = partial_spearman(ls_z[m1], ls_z[m2], ls_z["Type2"]) if m2 != "Type2" else (np.nan, np.nan, len(ls_z))
            cov_cols = [c for c in ["Type2", "T_Cell_Infiltrate", "Myeloid_DC"] if c not in {m1, m2}]
            pr_inf, pp_inf, _ = partial_spearman(ls_z[m1], ls_z[m2], ls_z[cov_cols])
            meta_corr_rows.append({
                "module_A": m1, "module_B": m2, "k_cohorts": re_m["k"],
                "RE_rho": re_m["rho_RE"], "RE_CI95_lo": re_m["ci_lo"], "RE_CI95_hi": re_m["ci_hi"],
                "RE_pval": re_m["pval"], "I2_pct": re_m["I2_pct"],
                "partial_rho_adj_Type2": round(pr_t2, 4) if np.isfinite(pr_t2) else np.nan,
                "partial_p_Type2": round(pp_t2, 5) if np.isfinite(pp_t2) else np.nan,
                "partial_rho_adj_Type2_Infiltrate": round(pr_inf, 4) if np.isfinite(pr_inf) else np.nan,
                "partial_p_Infiltrate": round(pp_inf, 5) if np.isfinite(pp_inf) else np.nan,
            })
    meta_corr_df = pd.DataFrame(meta_corr_rows)
    if not meta_corr_df.empty:
        meta_corr_df["RE_fdr"] = np.round(benjamini_hochberg(meta_corr_df["RE_pval"].to_numpy(dtype=float)), 5)
        meta_corr_df["partial_inf_fdr"] = np.round(benjamini_hochberg(meta_corr_df["partial_p_Infiltrate"].to_numpy(dtype=float)), 5)
    meta_corr_df.to_csv("results_study4_v3/results_h3_meta_and_infiltrate_partial_corr.csv", index=False)

    # H3B: Baseline-Only vs Longitudinal Delta Severity Coupling
    sev_rows = []
    for sev_col in ["scorad", "easi"]:
        sub_base = ls_base[ls_base[sev_col].notna()]
        if len(sub_base) >= 8:
            for mod in MOD_COLS + SEC_COLS:
                rho, p = stats.spearmanr(sub_base[f"{mod}_z"], sub_base[sev_col], nan_policy="omit")
                pr, pp, _ = partial_spearman(sub_base[f"{mod}_z"], sub_base[sev_col], sub_base[["Type2_z", "T_Cell_Infiltrate_z", "Myeloid_DC_z"]]) if mod != "Type2" else (np.nan, np.nan, len(sub_base))
                sev_rows.append({
                    "analysis": "CrossSectional_Baseline_Only", "severity_metric": sev_col.upper(),
                    "module": mod, "n_patients": len(sub_base),
                    "spearman_rho": round(float(rho), 4), "pval": round(float(p), 5),
                    "partial_rho_adj_Type2_Inf": round(pr, 4) if np.isfinite(pr) else np.nan,
                    "partial_pval": round(pp, 5) if np.isfinite(pp) else np.nan,
                })

    d130 = pooled_df[pooled_df["cohort"] == "GSE130588"].copy()
    d130_w0 = d130[(d130["tissue_clean"] == "LS") & d130["time_clean"].str.contains(r"0|base", case=False, regex=True)].drop_duplicates("patient_id")
    d130_w4 = d130[(d130["tissue_clean"] == "LS") & d130["time_clean"].str.contains(r"\b4\b|week[\s_-]*4|w4", case=False, regex=True)].drop_duplicates("patient_id")
    d130_w16 = d130[(d130["tissue_clean"] == "LS") & d130["time_clean"].str.contains(r"16", case=False, regex=True)].drop_duplicates("patient_id")
    paired_all_130 = pd.merge(d130_w0, d130_w16, on="patient_id", suffixes=("_W0", "_W16"))
    for sev_col in ["scorad", "easi"]:
        sub_p = paired_all_130[paired_all_130[f"{sev_col}_W0"].notna() & paired_all_130[f"{sev_col}_W16"].notna()]
        if len(sub_p) >= 8:
            d_sev = sub_p[f"{sev_col}_W16"] - sub_p[f"{sev_col}_W0"]
            d_t2 = sub_p["Type2_W16"] - sub_p["Type2_W0"]
            for mod in MOD_COLS + SEC_COLS:
                d_mod = sub_p[f"{mod}_W16"] - sub_p[f"{mod}_W0"]
                rho, p = stats.spearmanr(d_mod, d_sev, nan_policy="omit")
                pr, pp, _ = partial_spearman(d_mod, d_sev, d_t2) if mod != "Type2" else (np.nan, np.nan, len(sub_p))
                sev_rows.append({
                    "analysis": "Longitudinal_Delta_W16_minus_W0_GSE130588", "severity_metric": f"Delta_{sev_col.upper()}",
                    "module": mod, "n_patients": len(sub_p),
                    "spearman_rho": round(float(rho), 4), "pval": round(float(p), 5),
                    "partial_rho_adj_Type2_Inf": round(pr, 4) if np.isfinite(pr) else np.nan,
                    "partial_pval": round(pp, 5) if np.isfinite(pp) else np.nan,
                })
    sev_df = pd.DataFrame(sev_rows)
    sev_df.to_csv("results_study4_v3/results_h3_baseline_vs_delta_severity.csv", index=False)

    # -------------------------------------------------------------------------
    # STEP 4: H4 CTRL-Anchored Persistence, PDE4C/B Dissection, W4/W16 Kinetics & Clinical Responders
    # -------------------------------------------------------------------------
    print("\n[STEP 4/6] Running H4 CTRL persistence, PDE4C vs PDE4B dissection, W4/W16 kinetics & W16 responder stratification...")
    dupi_w0 = d130_w0[d130_w0["trt_clean"].str.contains(r"dupi", case=False, regex=True)]
    dupi_w4 = d130_w4[d130_w4["trt_clean"].str.contains(r"dupi", case=False, regex=True)]
    dupi_w16 = d130_w16[d130_w16["trt_clean"].str.contains(r"dupi", case=False, regex=True)]
    plac_w16 = d130_w16[d130_w16["trt_clean"].str.contains(r"plac", case=False, regex=True)]
    ctrl_only = d130[d130["tissue_clean"] == "CTRL"]
    nl_only = d130[d130["tissue_clean"] == "NL"]

    pers_rows = []
    for mod in MOD_COLS + SEC_COLS:
        for score_tag, col_nm in [("ssGSEA", mod), ("zCTRL", f"{mod}_zCTRL")]:
            if col_nm not in d130.columns:
                continue
            ctrl_p90 = float(ctrl_only[col_nm].quantile(0.90)) if len(ctrl_only) >= 3 else np.nan
            ctrl_mu15 = float(ctrl_only[col_nm].mean() + 1.5 * ctrl_only[col_nm].std(ddof=1)) if len(ctrl_only) >= 3 else np.nan
            paired_d = pd.merge(dupi_w0[["patient_id", col_nm]].rename(columns={col_nm: "W0"}),
                                dupi_w16[["patient_id", col_nm]].rename(columns={col_nm: "W16"}), on="patient_id").dropna()
            p_wilc = float(stats.wilcoxon(paired_d["W0"], paired_d["W16"]).pvalue) if len(paired_d) >= 5 else np.nan
            _, p_w16_ctrl = stats.mannwhitneyu(dupi_w16[col_nm].dropna(), ctrl_only[col_nm].dropna()) if (len(dupi_w16) >= 3 and len(ctrl_only) >= 3) else (np.nan, np.nan)
            pers_rows.append({
                "module": mod, "score_type": score_tag,
                "n_Dupi_W0": len(dupi_w0), "n_Dupi_W4": len(dupi_w4), "n_Dupi_W16": len(dupi_w16), "n_paired": len(paired_d),
                "median_W0": round(float(dupi_w0[col_nm].median()), 4),
                "median_W4": round(float(dupi_w4[col_nm].median()), 4) if len(dupi_w4) else np.nan,
                "median_W16": round(float(dupi_w16[col_nm].median()), 4),
                "median_CTRL": round(float(ctrl_only[col_nm].median()), 4) if len(ctrl_only) else np.nan,
                "CTRL_p90": round(ctrl_p90, 4) if np.isfinite(ctrl_p90) else np.nan,
                "Dupi_W16_pct_gt_CTRL_p90": round(100.0 * float((dupi_w16[col_nm] > ctrl_p90).mean()), 1) if np.isfinite(ctrl_p90) else np.nan,
                "Dupi_W16_pct_gt_CTRL_1p5SD": round(100.0 * float((dupi_w16[col_nm] > ctrl_mu15).mean()), 1) if np.isfinite(ctrl_mu15) else np.nan,
                "Plac_W16_pct_gt_CTRL_p90": round(100.0 * float((plac_w16[col_nm] > ctrl_p90).mean()), 1) if (len(plac_w16) and np.isfinite(ctrl_p90)) else np.nan,
                "Paired_W0_W16_p": round(p_wilc, 5) if np.isfinite(p_wilc) else np.nan,
                "Dupi_W16_vs_CTRL_p": round(float(p_w16_ctrl), 5) if np.isfinite(p_w16_ctrl) else np.nan,
            })
    pers_df = pd.DataFrame(pers_rows)
    pers_df.to_csv("results_study4_v3/results_h4_ctrl_anchored_persistence.csv", index=False)

    # Gene-level dissection (W4 vs W0, W16 vs W0, W16 vs CTRL) for all 9 LT_Axis + 4 PDE4_Axis genes
    gene_res_rows = []
    if not gse130588_expr.empty:
        w0_gsm = dupi_w0.index.intersection(gse130588_expr.columns)
        w4_gsm = dupi_w4.index.intersection(gse130588_expr.columns)
        w16_gsm = dupi_w16.index.intersection(gse130588_expr.columns)
        ctrl_gsm = ctrl_only.index.intersection(gse130588_expr.columns)
        pid_w0 = gse130588_meta.loc[w0_gsm, "patient_id"]
        pid_w4 = gse130588_meta.loc[w4_gsm, "patient_id"]
        pid_w16 = gse130588_meta.loc[w16_gsm, "patient_id"]
        for mod_grp in ["LT_Axis", "PDE4_Axis"]:
            for g in MODULES[mod_grp]:
                if g not in gse130588_expr.index:
                    gene_res_rows.append({"module": mod_grp, "gene": g, "present": False})
                    continue
                v_w0 = gse130588_expr.loc[g, w0_gsm]
                v_w4 = gse130588_expr.loc[g, w4_gsm]
                v_w16 = gse130588_expr.loc[g, w16_gsm]
                v_ctrl = gse130588_expr.loc[g, ctrl_gsm]
                p04 = pd.merge(pd.DataFrame({"patient_id": pid_w0.values, "W0": v_w0.values}),
                               pd.DataFrame({"patient_id": pid_w4.values, "W4": v_w4.values}), on="patient_id").dropna()
                p016 = pd.merge(pd.DataFrame({"patient_id": pid_w0.values, "W0": v_w0.values}),
                                pd.DataFrame({"patient_id": pid_w16.values, "W16": v_w16.values}), on="patient_id").dropna()
                lfc_w4_w0 = float((p04["W4"] - p04["W0"]).mean()) if len(p04) else np.nan
                p_w4 = float(stats.wilcoxon(p04["W0"], p04["W4"]).pvalue) if len(p04) >= 5 else np.nan
                lfc_w16_w0 = float((p016["W16"] - p016["W0"]).mean()) if len(p016) else np.nan
                p_w16 = float(stats.wilcoxon(p016["W0"], p016["W16"]).pvalue) if len(p016) >= 5 else np.nan
                lfc_w16_ctrl = float(v_w16.mean() - v_ctrl.mean()) if len(v_ctrl) else np.nan
                _, p_res = stats.mannwhitneyu(v_w16, v_ctrl) if (len(v_w16) >= 3 and len(v_ctrl) >= 3) else (np.nan, np.nan)
                c_p90 = float(v_ctrl.quantile(0.90)) if len(v_ctrl) >= 3 else np.nan
                gene_res_rows.append({
                    "module": mod_grp, "gene": g, "present": True, "n_pair_W4": len(p04), "n_pair_W16": len(p016),
                    "log2FC_W4_vs_W0": round(lfc_w4_w0, 4) if np.isfinite(lfc_w4_w0) else np.nan,
                    "p_W4_vs_W0": round(p_w4, 5) if np.isfinite(p_w4) else np.nan,
                    "log2FC_W16_vs_W0": round(lfc_w16_w0, 4) if np.isfinite(lfc_w16_w0) else np.nan,
                    "p_W16_vs_W0": round(p_w16, 5) if np.isfinite(p_w16) else np.nan,
                    "residual_log2FC_W16_vs_CTRL": round(lfc_w16_ctrl, 4) if np.isfinite(lfc_w16_ctrl) else np.nan,
                    "W16_vs_CTRL_p": round(float(p_res), 5) if np.isfinite(p_res) else np.nan,
                    "W16_pct_gt_CTRL_p90": round(100.0 * float((v_w16 > c_p90).mean()), 1) if np.isfinite(c_p90) else np.nan,
                })
    gene_res_df = pd.DataFrame(gene_res_rows)
    if not gene_res_df.empty and "p_W16_vs_W0" in gene_res_df.columns:
        gene_res_df["fdr_W16_vs_W0"] = np.round(benjamini_hochberg(gene_res_df["p_W16_vs_W0"].to_numpy(dtype=float)), 5)
    gene_res_df.to_csv("results_study4_v3/results_h4_gene_level_dissection.csv", index=False)

    # PDE4C vs PDE4B Mechanistic Dissection (Keratinocyte/Barrier vs Myeloid/Infiltrate)
    pde4_rows = []
    for ctx_lbl, sub_df in [("Baseline_LS_Pooled", ls_base), ("Dupilumab_W16_GSE130588", dupi_w16)]:
        for g_col in ["gene_PDE4C", "gene_PDE4B"]:
            if g_col not in sub_df.columns or sub_df[g_col].notna().sum() < 8:
                continue
            for tgt in ["Barrier", "Keratinocyte_Diff", "Th17_Th22", "Myeloid_DC", "T_Cell_Infiltrate", "LT_Receptor_Effector", "cAMP_Signaling", "Type2"]:
                if tgt not in sub_df.columns:
                    continue
                r_s, p_s = stats.spearmanr(sub_df[g_col], sub_df[tgt], nan_policy="omit")
                pde4_rows.append({
                    "context": ctx_lbl, "gene": g_col.replace("gene_", ""), "partner_module": tgt,
                    "n": int(sub_df[[g_col, tgt]].dropna().shape[0]),
                    "spearman_rho": round(float(r_s), 4), "pval": round(float(p_s), 5),
                })
    pde4_dissect_df = pd.DataFrame(pde4_rows)
    if not pde4_dissect_df.empty:
        pde4_dissect_df["fdr"] = np.round(benjamini_hochberg(pde4_dissect_df["pval"].to_numpy(dtype=float)), 5)
    pde4_dissect_df.to_csv("results_study4_v3/results_h4_pde4c_vs_pde4b_dissection.csv", index=False)

    # Early (W0->W4) vs Late (W4->W16) Paired Kinetic Slopes in Dupilumab Arm
    kin_rows = []
    kin_targets = [
        ("Type2_zCTRL", "Type2 (zCTRL)"), ("LT_Receptor_Effector_zCTRL", "LT_Receptor_Effector (zCTRL)"),
        ("LT_Enzymatic_Catabolic_zCTRL", "LT_Enzymatic_Catabolic (zCTRL)"), ("PDE4_Axis_zCTRL", "PDE4_Axis (zCTRL)"),
        ("Th17_Th22_zCTRL", "Th17_Th22 (zCTRL)"), ("Barrier_zCTRL", "Barrier (zCTRL)"),
        ("cAMP_Signaling_zCTRL", "cAMP_Signaling (zCTRL)"),
        ("gene_PDE4C", "PDE4C (log2)"), ("gene_PDE4B", "PDE4B (log2)"),
        ("gene_OXGR1", "OXGR1 (log2)"), ("gene_ALOX5", "ALOX5 (log2)"), ("gene_CYSLTR1", "CYSLTR1 (log2)"),
    ]
    for col_nm, lbl in kin_targets:
        if col_nm not in d130.columns:
            continue
        p04 = pd.merge(dupi_w0[["patient_id", col_nm]].rename(columns={col_nm: "W0"}),
                       dupi_w4[["patient_id", col_nm]].rename(columns={col_nm: "W4"}), on="patient_id").dropna()
        p416 = pd.merge(dupi_w4[["patient_id", col_nm]].rename(columns={col_nm: "W4"}),
                        dupi_w16[["patient_id", col_nm]].rename(columns={col_nm: "W16"}), on="patient_id").dropna()
        d_early = (p04["W4"] - p04["W0"]).mean() if len(p04) else np.nan
        p_early = float(stats.wilcoxon(p04["W0"], p04["W4"]).pvalue) if len(p04) >= 5 else np.nan
        d_late = (p416["W16"] - p416["W4"]).mean() if len(p416) else np.nan
        p_late = float(stats.wilcoxon(p416["W4"], p416["W16"]).pvalue) if len(p416) >= 5 else np.nan
        kin_rows.append({
            "feature": lbl, "n_W0_W4": len(p04),
            "early_delta_W4_minus_W0": round(float(d_early), 4) if np.isfinite(d_early) else np.nan,
            "early_slope_per_wk": round(float(d_early / 4.0), 4) if np.isfinite(d_early) else np.nan,
            "p_W0_to_W4": round(p_early, 5) if np.isfinite(p_early) else np.nan,
            "n_W4_W16": len(p416),
            "late_delta_W16_minus_W4": round(float(d_late), 4) if np.isfinite(d_late) else np.nan,
            "late_slope_per_wk": round(float(d_late / 12.0), 4) if np.isfinite(d_late) else np.nan,
            "p_W4_to_W16": round(p_late, 5) if np.isfinite(p_late) else np.nan,
        })
    kin_df = pd.DataFrame(kin_rows)
    kin_df.to_csv("results_study4_v3/results_h4_early_vs_late_kinetics.csv", index=False)

    # W16 Clinical Deep vs Incomplete Responder Stratification (Dupilumab arm)
    dupi_w16_resp = pd.merge(
        dupi_w16, dupi_w0[["patient_id", "scorad", "easi"]].rename(columns={"scorad": "scorad_W0", "easi": "easi_W0"}),
        on="patient_id", how="left"
    )
    dupi_w16_resp["pct_SCORAD_red"] = 100.0 * (dupi_w16_resp["scorad_W0"] - dupi_w16_resp["scorad"]) / dupi_w16_resp["scorad_W0"].replace(0, np.nan)
    dupi_w16_resp["pct_EASI_red"] = 100.0 * (dupi_w16_resp["easi_W0"] - dupi_w16_resp["easi"]) / dupi_w16_resp["easi_W0"].replace(0, np.nan)
    dupi_w16_resp["responder_group"] = np.where(
        (dupi_w16_resp["scorad"] < 15.0) | (dupi_w16_resp["pct_SCORAD_red"] >= 75.0) | (dupi_w16_resp["pct_EASI_red"] >= 75.0),
        "Deep_Responder", "Incomplete_Responder"
    )
    resp_rows = []
    deep_df = dupi_w16_resp[dupi_w16_resp["responder_group"] == "Deep_Responder"]
    incomp_df = dupi_w16_resp[dupi_w16_resp["responder_group"] == "Incomplete_Responder"]
    for col_nm, lbl in [
        ("gene_PDE4C", "PDE4C (log2)"), ("gene_PDE4B", "PDE4B (log2)"), ("gene_OXGR1", "OXGR1 (log2)"),
        ("gene_ALOX5", "ALOX5 (log2)"), ("gene_CYSLTR1", "CYSLTR1 (log2)"),
        ("PDE4_Axis_zCTRL", "PDE4_Axis (zCTRL)"), ("LT_Receptor_Effector_zCTRL", "LT_Receptor_Effector (zCTRL)"),
        ("Th17_Th22_zCTRL", "Th17_Th22 (zCTRL)"), ("Type2_zCTRL", "Type2 (zCTRL)"),
        ("Barrier_zCTRL", "Barrier (zCTRL)"), ("cAMP_Signaling_zCTRL", "cAMP_Signaling (zCTRL)"),
    ]:
        if col_nm not in dupi_w16_resp.columns:
            continue
        x_inc = incomp_df[col_nm].dropna()
        x_dep = deep_df[col_nm].dropna()
        p_mwu = float(stats.mannwhitneyu(x_inc, x_dep).pvalue) if (len(x_inc) >= 2 and len(x_dep) >= 2) else np.nan
        d, lo, hi = cliffs_delta_ci(x_inc, x_dep, n_boot=400) if (len(x_inc) >= 2 and len(x_dep) >= 2) else (np.nan, np.nan, np.nan)
        resp_rows.append({
            "feature": lbl, "n_Incomplete": len(x_inc), "n_Deep": len(x_dep),
            "median_Incomplete": round(float(x_inc.median()), 4) if len(x_inc) else np.nan,
            "median_Deep": round(float(x_dep.median()), 4) if len(x_dep) else np.nan,
            "cliffs_delta_Inc_vs_Deep": d, "CI95_lo": lo, "CI95_hi": hi,
            "MWU_pval": round(p_mwu, 5) if np.isfinite(p_mwu) else np.nan,
        })
    resp_df = pd.DataFrame(resp_rows)
    if not resp_df.empty:
        resp_df["fdr"] = np.round(benjamini_hochberg(resp_df["MWU_pval"].to_numpy(dtype=float)), 5)
    resp_df.to_csv("results_study4_v3/results_h4_w16_responder_stratification.csv", index=False)

    # -------------------------------------------------------------------------
    # STEP 5: Longitudinal OLS DiD + Linear Mixed-Effects Model (MixedLM across W0/W4/W16)
    # -------------------------------------------------------------------------
    print("\n[STEP 5/6] Fitting OLS DiD (W0->W16) & Linear Mixed-Effects Model (W0/W4/W16)...")
    did_rows = []
    mixed_rows = []
    endo_map = ls_base[ls_base["cohort"] == "GSE130588"].set_index("patient_id")["is_LT_High"].to_dict()
    paired_all_130["Baseline_LT_High"] = paired_all_130["patient_id"].map(endo_map)
    paired_all_130["Is_Dupilumab"] = paired_all_130["trt_clean_W0"].str.contains(r"dupi", case=False, regex=True).astype(int)
    sub_did = paired_all_130.dropna(subset=["Baseline_LT_High"]).copy()
    sub_did["Baseline_LT_High"] = sub_did["Baseline_LT_High"].astype(int)

    try:
        import statsmodels.api as sm
        import statsmodels.formula.api as smf

        for target_lbl, col_w0, col_w16 in [
            ("Delta_SCORAD", "scorad_W0", "scorad_W16"),
            ("Delta_EASI", "easi_W0", "easi_W16"),
            ("Delta_LT_Receptor_Effector_zCTRL", "LT_Receptor_Effector_zCTRL_W0", "LT_Receptor_Effector_zCTRL_W16"),
            ("Delta_PDE4_Axis_zCTRL", "PDE4_Axis_zCTRL_W0", "PDE4_Axis_zCTRL_W16"),
            ("Delta_Type2_zCTRL", "Type2_zCTRL_W0", "Type2_zCTRL_W16"),
        ]:
            tmp = sub_did.dropna(subset=[col_w0, col_w16]).copy()
            if len(tmp) < 10:
                continue
            y = (tmp[col_w16] - tmp[col_w0]).astype(float)
            X = sm.add_constant(pd.DataFrame({
                "Dupilumab": tmp["Is_Dupilumab"].astype(float),
                "Baseline_LT_High": tmp["Baseline_LT_High"].astype(float),
                "Dupi_x_LT_High": (tmp["Is_Dupilumab"] * tmp["Baseline_LT_High"]).astype(float),
            }, index=tmp.index))
            fit = sm.OLS(y, X).fit()
            did_rows.append({
                "outcome": target_lbl, "n_patients": len(tmp),
                "beta_Dupilumab": round(float(fit.params.get("Dupilumab", np.nan)), 4),
                "p_Dupilumab": round(float(fit.pvalues.get("Dupilumab", np.nan)), 5),
                "beta_LT_High": round(float(fit.params.get("Baseline_LT_High", np.nan)), 4),
                "beta_Interaction": round(float(fit.params.get("Dupi_x_LT_High", np.nan)), 4),
                "p_Interaction": round(float(fit.pvalues.get("Dupi_x_LT_High", np.nan)), 5),
            })

        # MixedLM using ALL W0, W4, W16 lesional observations
        long_130 = d130[d130["tissue_clean"] == "LS"].copy()
        def _wk_num(s):
            s = str(s).lower()
            if "16" in s:
                return 16.0
            if re.search(r"\b4\b|w4|week[\s_-]*4", s):
                return 4.0
            if re.search(r"0|base", s):
                return 0.0
            return np.nan
        long_130["Time_wk"] = long_130["time_clean"].map(_wk_num)
        long_130["Is_Dupi"] = long_130["trt_clean"].str.contains(r"dupi", case=False, regex=True).astype(int)
        long_130["LT_High"] = long_130["patient_id"].map(endo_map)
        long_130 = long_130.dropna(subset=["Time_wk", "LT_High"]).copy()
        long_130["LT_High"] = long_130["LT_High"].astype(int)

        for out_col in ["scorad", "easi", "LT_Axis_zCTRL", "LT_Receptor_Effector_zCTRL", "PDE4_Axis_zCTRL", "Type2_zCTRL", "Th17_Th22_zCTRL", "gene_PDE4C", "gene_OXGR1"]:
            if out_col not in long_130.columns:
                continue
            tmp = long_130[["patient_id", "Time_wk", "Is_Dupi", "LT_High", out_col]].dropna().rename(columns={out_col: "Y"})
            if len(tmp) < 20 or tmp["patient_id"].nunique() < 10:
                continue
            try:
                md = smf.mixedlm("Y ~ Time_wk * Is_Dupi * LT_High", data=tmp, groups=tmp["patient_id"])
                mdf = md.fit(reml=False, method=["lbfgs", "powell"])
                if not getattr(mdf, "converged", True): mdf = md.fit(reml=True, method=["powell"])
                mixed_rows.append({
                    "outcome": out_col, "n_obs": len(tmp), "n_patients": int(tmp["patient_id"].nunique()),
                    "beta_Time_wk": round(float(mdf.params.get("Time_wk", np.nan)), 4),
                    "beta_Time_x_Dupi": round(float(mdf.params.get("Time_wk:Is_Dupi", np.nan)), 4),
                    "p_Time_x_Dupi": round(float(mdf.pvalues.get("Time_wk:Is_Dupi", np.nan)), 5),
                    "beta_3way_Time_Dupi_LTHigh": round(float(mdf.params.get("Time_wk:Is_Dupi:LT_High", np.nan)), 4),
                    "p_3way": round(float(mdf.pvalues.get("Time_wk:Is_Dupi:LT_High", np.nan)), 5),
                    "converged": bool(getattr(mdf, "converged", True)),
                })
            except Exception as me:
                mixed_rows.append({"outcome": out_col, "n_obs": len(tmp), "n_patients": int(tmp["patient_id"].nunique()), "converged": False})
    except Exception as e:
        qc_flags.append(f"REGRESSION/MIXEDLM NOTE: {e}")

    did_df = pd.DataFrame(did_rows)
    did_df.to_csv("results_study4_v3/results_h4_endotype_treatment_did.csv", index=False)
    mixed_df = pd.DataFrame(mixed_rows)
    mixed_df.to_csv("results_study4_v3/results_h4_mixedlm_longitudinal.csv", index=False)

    # -------------------------------------------------------------------------
    # STEP 6: Upgraded 4-Figure Suite + 14-Section Master Summary Report (.txt)
    # -------------------------------------------------------------------------
    print("\n[STEP 6/6] Generating 4 upgraded figures & comprehensive master summary report...")
    try:
        # Fig 1: 4-cohort PCA before/after z-score + 5-module centroid heatmap
        fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
        X_raw = ls_base[MOD_COLS].fillna(0).to_numpy(dtype=float)
        p_raw = PCA(n_components=2, random_state=RANDOM_SEED).fit_transform(X_raw)
        p_z = PCA(n_components=2, random_state=RANDOM_SEED).fit_transform(X_core)
        for coh in cohorts_present:
            m = (ls_base["cohort"] == coh).to_numpy()
            axes[0].scatter(p_raw[m, 0], p_raw[m, 1], label=f"{coh} (n={m.sum()})", alpha=0.75, s=30)
        axes[0].set_title(f"A. Raw ssGSEA PCA ({len(cohorts_present)} Cohorts)")
        axes[0].legend(fontsize=7)

        for cl in sorted(ls_base["kmeans_cluster"].unique()):
            m = (ls_base["kmeans_cluster"] == cl).to_numpy()
            lbl = f"Cluster {cl} (LT-High)" if cl == lt_high_id else f"Cluster {cl}"
            axes[1].scatter(p_z[m, 0], p_z[m, 1], label=lbl, alpha=0.8, s=30)
        axes[1].set_title(f"B. Within-Cohort Z PCA (k={best_k}, Jaccard={boot_jaccard_mean:.2f})")
        axes[1].legend(fontsize=7)

        axes[2].imshow(centroids[MOD_COLS].values, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
        axes[2].set_xticks(range(len(MOD_COLS))); axes[2].set_xticklabels(MOD_COLS, rotation=25, ha="right", fontsize=8)
        axes[2].set_yticks(range(len(centroids.index))); axes[2].set_yticklabels([f"C{c}{'*' if c == lt_high_id else ''}" for c in centroids.index])
        for i in range(len(centroids.index)):
            for j in range(len(MOD_COLS)):
                axes[2].text(j, i, f"{centroids[MOD_COLS].iloc[i, j]:+.2f}", ha="center", va="center", fontsize=8)
        axes[2].set_title("C. Core 5-Module Centroids (*=LT-High)")
        plt.tight_layout()
        fig.savefig("results_study4_v3/fig1_multicohort_pca_and_centroids.png", dpi=180)
        plt.close(fig)

        # Fig 2: 3-panel Spearman matrix + k=4 forest/partial + LT_Receptor_Effector vs LT_Enzymatic_Catabolic
        fig, axes = plt.subplots(1, 3, figsize=(17, 5.0))
        cm = ls_z[MOD_COLS].corr(method="spearman")
        axes[0].imshow(cm.values, cmap="coolwarm", vmin=-1, vmax=1)
        axes[0].set_xticks(range(len(MOD_COLS))); axes[0].set_xticklabels(MOD_COLS, rotation=25, ha="right", fontsize=8)
        axes[0].set_yticks(range(len(MOD_COLS))); axes[0].set_yticklabels(MOD_COLS, fontsize=8)
        for i in range(len(MOD_COLS)):
            for j in range(len(MOD_COLS)):
                axes[0].text(j, i, f"{cm.iloc[i, j]:+.2f}", ha="center", va="center", fontsize=8.5)
        axes[0].set_title(f"A. Pooled 5-Module Spearman (k={len(cohorts_present)})")

        sub_lt = meta_corr_df[(meta_corr_df["module_A"] == "LT_Axis") & (meta_corr_df["module_B"].isin(["Type2", "Th17_Th22", "Barrier", "PDE4_Axis", "cAMP_Signaling", "Alarmin_Itch_Neurogenic", "Mast_Eosinophil"]))]
        if not sub_lt.empty:
            y_pos = np.arange(len(sub_lt))
            axes[1].errorbar(sub_lt["RE_rho"], y_pos, xerr=[sub_lt["RE_rho"] - sub_lt["RE_CI95_lo"], sub_lt["RE_CI95_hi"] - sub_lt["RE_rho"]],
                             fmt="o", capsize=3, label="RE Meta rho (95% CI)")
            axes[1].scatter(sub_lt["partial_rho_adj_Type2_Infiltrate"], y_pos, color="crimson", marker="D", s=40, label="Partial (adj. Type2+Infiltrate)")
            axes[1].axvline(0, color="gray", linestyle="--", linewidth=1)
            axes[1].set_yticks(y_pos)
            axes[1].set_yticklabels([f"{r['module_B']} (I2={r['I2_pct']:.0f}%)" for _, r in sub_lt.iterrows()], fontsize=8)
            axes[1].set_title(f"B. LT_Axis RE Meta (k={len(cohorts_present)}) vs. Partial")
            axes[1].legend(fontsize=7)

        comp_partners = ["Barrier", "PDE4_Axis", "Type2", "cAMP_Signaling", "Myeloid_DC"]
        rec_s = meta_corr_df[(meta_corr_df["module_A"] == "LT_Receptor_Effector") & (meta_corr_df["module_B"].isin(comp_partners))].set_index("module_B").reindex(comp_partners)
        enz_s = meta_corr_df[(meta_corr_df["module_A"] == "LT_Enzymatic_Catabolic") & (meta_corr_df["module_B"].isin(comp_partners))].set_index("module_B").reindex(comp_partners)
        y_c = np.arange(len(comp_partners))
        axes[2].barh(y_c - 0.18, rec_s["RE_rho"].fillna(0), height=0.35, color="#e63946", label="LT_Receptor_Effector")
        axes[2].barh(y_c + 0.18, enz_s["RE_rho"].fillna(0), height=0.35, color="#457b9d", label="LT_Enzymatic_Catabolic")
        axes[2].axvline(0, color="gray", linestyle="--", linewidth=1)
        axes[2].set_yticks(y_c); axes[2].set_yticklabels(comp_partners, fontsize=8)
        axes[2].set_xlabel("RE Meta-Correlation (rho)")
        axes[2].set_title("C. LT Sub-Module Split")
        axes[2].legend(fontsize=7)
        plt.tight_layout()
        fig.savefig("results_study4_v3/fig2_meta_forest_and_lt_submodules.png", dpi=180)
        plt.close(fig)

        # Fig 3: 4-panel W0->W4->W16 spaghetti + 3-col gene heatmap + W16 Deep vs Incomplete Responders
        fig, axes = plt.subplots(1, 4, figsize=(19, 4.6))
        for ax, mod in zip(axes[:2], ["LT_Receptor_Effector", "PDE4_Axis"]):
            col_z = f"{mod}_zCTRL"
            c10, c90 = float(ctrl_only[col_z].quantile(0.10)), float(ctrl_only[col_z].quantile(0.90))
            ax.axhspan(c10, c90, color="#c7f9cc", alpha=0.5, label="CTRL 10-90th pct")
            for _, grp in d130[(d130["tissue_clean"] == "LS") & d130["trt_clean"].str.contains(r"dupi", case=False, regex=True)].groupby("patient_id"):
                pts = []
                for wk, pat in [(0, r"0|base"), (4, r"\b4\b|w4"), (16, r"16")]:
                    sub_w = grp[grp["time_clean"].str.contains(pat, case=False, regex=True)]
                    if not sub_w.empty:
                        pts.append((wk, float(sub_w[col_z].iloc[0])))
                if len(pts) >= 2:
                    xs, ys = zip(*pts)
                    ax.plot(xs, ys, color="#1d3557", alpha=0.35, linewidth=1)
            ax.set_xticks([0, 4, 16]); ax.set_xticklabels(["W0", "W4", "W16"])
            ax.set_ylabel(f"{mod} (zCTRL)")
            ax.set_title(f"Dupilumab: {mod}")
            ax.legend(fontsize=7)

        sub_g = gene_res_df[gene_res_df["present"] == True].set_index("gene")
        if not sub_g.empty:
            hm = sub_g[["log2FC_W4_vs_W0", "log2FC_W16_vs_W0", "residual_log2FC_W16_vs_CTRL"]].fillna(0)
            axes[2].imshow(hm.values, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
            axes[2].set_xticks([0, 1, 2]); axes[2].set_xticklabels(["W4-W0", "W16-W0", "W16-CTRL"], fontsize=7.5)
            axes[2].set_yticks(range(len(hm.index))); axes[2].set_yticklabels(hm.index, fontsize=7.5)
            for i in range(len(hm.index)):
                for j in range(3):
                    axes[2].text(j, i, f"{hm.iloc[i, j]:+.2f}", ha="center", va="center", fontsize=6.5)
            axes[2].set_title("C. Gene log2FC (W4, W16, CTRL)")

        # Panel D: W16 Deep vs Incomplete Responders
        r_feats = [("gene_PDE4C", "PDE4C"), ("gene_PDE4B", "PDE4B"), ("gene_OXGR1", "OXGR1"), ("Th17_Th22_zCTRL", "Th17_Th22")]
        x_pos = np.arange(len(r_feats))
        inc_meds, dep_meds = [], []
        for c_nm, _ in r_feats:
            inc_meds.append(float(incomp_df[c_nm].median()) if (c_nm in incomp_df.columns and len(incomp_df)) else 0.0)
            dep_meds.append(float(deep_df[c_nm].median()) if (c_nm in deep_df.columns and len(deep_df)) else 0.0)
        axes[3].bar(x_pos - 0.18, inc_meds, width=0.34, color="#e76f51", label=f"Incomplete (n={len(incomp_df)})")
        axes[3].bar(x_pos + 0.18, dep_meds, width=0.34, color="#2a9d8f", label=f"Deep Resp (n={len(deep_df)})")
        axes[3].set_xticks(x_pos); axes[3].set_xticklabels([lbl for _, lbl in r_feats], fontsize=8)
        axes[3].set_title("D. W16 Deep vs. Incomplete Resp")
        axes[3].legend(fontsize=7)
        plt.tight_layout()
        fig.savefig("results_study4_v3/fig3_spaghetti_genes_and_responders.png", dpi=180)
        plt.close(fig)

        # Fig 4: Compact 6-Gene LOCO ROC Curves & Standardized Coefficients
        if roc_curves and not clf_coef_df.empty:
            fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
            for k_nm, (fpr, tpr, auc_v, ap_v) in roc_curves.items():
                lw = 2.5 if k_nm == "POOLED_OOF" else 1.4
                ls = "-" if k_nm == "POOLED_OOF" else "--"
                axes[0].plot(fpr, tpr, lw=lw, linestyle=ls, label=f"{k_nm} (AUC={auc_v:.2f}, PR={ap_v:.2f})")
            axes[0].plot([0, 1], [0, 1], color="gray", linestyle=":", lw=1)
            axes[0].set_xlabel("False Positive Rate"); axes[0].set_ylabel("True Positive Rate")
            axes[0].set_title("A. Compact 6-Gene Classifier LOCO ROC (L2)")
            axes[0].legend(fontsize=7.5, loc="lower right")

            l2_c = clf_coef_df[clf_coef_df["penalty"] == "L2"].set_index("gene")
            l1_c = clf_coef_df[clf_coef_df["penalty"] == "L1"].set_index("gene").reindex(l2_c.index)
            yg = np.arange(len(l2_c))
            axes[1].barh(yg - 0.18, l2_c["std_coef"], height=0.35, color="#1d3557", label="L2 (Ridge)")
            axes[1].barh(yg + 0.18, l1_c["std_coef"], height=0.35, color="#e63946", label="L1 (LASSO)")
            axes[1].axvline(0, color="gray", linestyle="--", lw=1)
            axes[1].set_yticks(yg); axes[1].set_yticklabels(l2_c.index, fontsize=9)
            axes[1].set_xlabel("Standardized Logistic Coefficient")
            axes[1].set_title("B. 6-Gene Panel Weights (LT-High Classifier)")
            axes[1].legend(fontsize=8)
            plt.tight_layout()
            fig.savefig("results_study4_v3/fig4_compact_6gene_loco_roc.png", dpi=180)
            plt.close(fig)
    except Exception as e:
        qc_flags.append(f"FIGURE WARNING: {e}")

    # Master Detailed Summary Report (.txt)
    summary_path = Path("results_study4_v3/study4_v3_ad_lt_endotype_master_summary.txt")

    def _hr(title="", char="=", width=110):
        return f"\n{char * width}\n{title}\n{char * width}" if title else char * width

    overall_prev = 100.0 * ls_base["is_LT_High"].mean()
    overall_prev_ward = 100.0 * ls_base["is_LT_High_Ward"].mean()

    lines = [
        "=" * 110,
        "STUDY 4 (v3 PUBLICATION-GRADE): 4-COHORT AD ENDOTYPING, LT/PDE4 DISSECTION, MIXEDLM & 6-GENE CLASSIFIER",
        "=" * 110,
        f"Generated (UTC)                 : {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}",
        f"Total Runtime                   : {time.time() - t0:.1f} seconds",
        f"Primary ssGSEA Engine           : {ssgsea_engine} (+ CTRL-anchored Z-composite dual check)",
        f"Baseline Lesional AD (dedup)    : n={len(ls_base)} patients across {ls_base['cohort'].nunique()} cohorts",
        f"Bootstrap Stability (n={BOOTSTRAP_RESAMPLES})    : LT-High Jaccard = {boot_jaccard_mean:.4f} (95% CI: {boot_jaccard_lo:.4f} - {boot_jaccard_hi:.4f})",
        f"Acute-Primary Dedup Sensitivity : LT-High prevalence = {acute_sens_prev:.1f}% (vs Chronic-primary {overall_prev:.1f}%)",
        _hr("1. MULTI-COHORT GEO INVENTORY & 100% GPL570 MODULE COVERAGE (v3 BUG FIXES)"),
        cohort_inv_df.to_string(index=False),
        "\n--- Dual-Scoring Concordance (ssGSEA vs. CTRL-Anchored Z-Composite) ---",
        dual_conc_df.to_string(index=False),
        _hr("2. PER-COHORT PARSED METADATA VERIFICATION (FIRST 4 SAMPLES EACH)"),
    ]
    for gse_id, prev_df in cohort_previews.items():
        lines.append(f"\n[{gse_id}]")
        lines.append(prev_df.to_string())

    lines.extend([
        _hr("3. H1 — 4-COHORT ENDOTYPE CLUSTERING, STABILITY & LOCO CENTROID VALIDATION"),
        clust_eval_df.to_string(index=False),
        f"\n--- Optimal k={best_k} Centroids (Core 5 + Secondary + Cell Proxies; LT-High = Cluster {lt_high_id}) ---",
        centroids.to_string(),
        f"\nOverall LT-High Prevalence: {overall_prev:.1f}% (KMeans) | {overall_prev_ward:.1f}% (Ward) | Cross-Cohort Heterogeneity Chi2 p = {het_p:.4f}",
        "\n--- Prevalence by Cohort ---",
        prev_by_cohort.to_string(index=False),
        "\n--- Leave-One-Cohort-Out (LOCO) Centroid Projection Validation ---",
        loco_df.to_string(index=False) if not loco_df.empty else "[INFO] LOCO unavailable.",
        _hr("4. COMPACT 6-GENE PROSPECTIVE BIOMARKER CLASSIFIER (ALOX5, CYSLTR1, PDE4B, PDE4C, FLG, LOR) — LOCO AUC"),
        clf_eval_df.to_string(index=False) if not clf_eval_df.empty else "[INFO] Classifier unavailable.",
        "\n--- Standardized Full-Cohort Gene Weights ---",
        clf_coef_df.to_string(index=False) if not clf_coef_df.empty else "",
        _hr("5. H2 — STAGE (PAIRED ACUTE vs CHRONIC, GSE36842) & AGE (PEDIATRIC vs ADULT, GSE107361) + CLIFF'S DELTA"),
        h2_df.to_string(index=False) if not h2_df.empty else "[INFO] No stage/age contrasts available.",
        _hr("6. H3A — k=4 RE META-ANALYSIS, LT SUB-MODULE SPLIT & INFILTRATE-ADJUSTED PARTIAL SPEARMAN"),
        meta_corr_df.to_string(index=False),
        _hr("7. H3B — BASELINE-ONLY (W0) vs. LONGITUDINAL DELTA (W16-W0) SEVERITY COUPLING"),
        sev_df.to_string(index=False) if not sev_df.empty else "[INFO] No numeric SCORAD/EASI fields available.",
        _hr("8. H4A — STRICT HEALTHY CONTROL (CTRL) BENCHMARKED DUPILUMAB PERSISTENCE (W0/W4/W16)"),
        pers_df.to_string(index=False) if not pers_df.empty else "[INFO] Insufficient GSE130588 samples.",
        _hr("9. H4B — GENE-LEVEL W4/W16 DISSECTION & PDE4C (BARRIER) vs. PDE4B (MYELOID) MECHANISTIC SPLIT"),
        gene_res_df.to_string(index=False) if not gene_res_df.empty else "",
        "\n--- PDE4C vs PDE4B Partner Correlations (Keratinocyte/Barrier vs. Myeloid/cAMP) ---",
        pde4_dissect_df.to_string(index=False) if not pde4_dissect_df.empty else "",
        _hr("10. H4C — EARLY (W0->W4) vs. LATE (W4->W16) PAIRED KINETIC SLOPES (DUPILUMAB ARM)"),
        kin_df.to_string(index=False) if not kin_df.empty else "",
        _hr("11. H4D — W16 CLINICAL DEEP vs. INCOMPLETE RESPONDER STRATIFICATION (DUPILUMAB ARM)"),
        f"Deep Responders: n={len(deep_df)} (median W16 SCORAD={deep_df['scorad'].median():.1f}) | Incomplete Responders: n={len(incomp_df)} (median W16 SCORAD={incomp_df['scorad'].median():.1f})",
        resp_df.to_string(index=False) if not resp_df.empty else "",
        _hr("12. H4E — LONGITUDINAL OLS DiD (W0->W16) & LINEAR MIXED-EFFECTS MODEL (MixedLM, W0/W4/W16)"),
        "--- OLS Difference-in-Differences (W16 - W0) ---",
        did_df.to_string(index=False) if not did_df.empty else "[INFO] OLS DiD unavailable.",
        "\n--- Linear Mixed-Effects Model (Outcome ~ Time_wk * Is_Dupi * LT_High + (1 | patient_id)) ---",
        mixed_df.to_string(index=False) if not mixed_df.empty else "[INFO] MixedLM unavailable.",
        _hr("13. AUTOMATED HARDENED QC & METHODOLOGICAL AUDIT FLAGS"),
    ])
    if qc_flags:
        for i, msg in enumerate(qc_flags, 1):
            lines.append(f"  {i}. {msg}")
    else:
        lines.append("  [OK] All 4 cohorts parsed cleanly (n_LS > 0, OTHER = 0, 100% GPL570 coverage) and zero QC flags triggered.")

    lines.append(_hr("14. OUTPUT ARTIFACT MANIFEST"))
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    for p in sorted(Path("results_study4_v3").glob("*")):
        if p.is_file():
            lines.append(f"  - {p.name:58s} ({p.stat().st_size:>10,} bytes)")
    final_text = "\n".join(lines) + "\n"
    summary_path.write_text(final_text, encoding="utf-8")

    zip_path = Path("study4_v3_ad_lt_endotype_results.zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(Path("results_study4_v3").glob("*")):
            if p.is_file():
                zf.write(p, arcname=p.name)

    print(f"\n[OK] Master summary written -> {summary_path} ({len(final_text):,} chars)")
    print(f"[OK] Zip archive created    -> {zip_path} ({zip_path.stat().st_size:,} bytes)")
    print("\n" + final_text[:3400] + ("\n... [truncated preview; open downloaded .txt for full report] ..." if len(final_text) > 3400 else ""))

    if DRIVE_EXPORT_DIR.strip() and IN_COLAB:
        dst = Path(DRIVE_EXPORT_DIR.strip())
        dst.mkdir(parents=True, exist_ok=True)
        for p in Path("results_study4_v3").glob("*"):
            if p.is_file():
                (dst / p.name).write_bytes(p.read_bytes())
        print(f"[OK] Copied results to Drive: {dst}")

    if IN_COLAB:
        from google.colab import files  # type: ignore
        files.download(str(summary_path))
        files.download(str(zip_path))

    return {
        "cohort_inventory": cohort_inv_df, "clustering_eval": clust_eval_df,
        "centroids": centroids, "loco": loco_df, "classifier_eval": clf_eval_df,
        "h2": h2_df, "h3_meta_partial": meta_corr_df, "h3_severity": sev_df,
        "h4_persistence": pers_df, "h4_genes": gene_res_df, "h4_pde4_dissect": pde4_dissect_df,
        "h4_kinetics": kin_df, "h4_responders": resp_df, "h4_did": did_df, "h4_mixedlm": mixed_df,
        "summary_path": str(summary_path),
    }


if __name__ == "__main__":
    run_study4_v3_pipeline()