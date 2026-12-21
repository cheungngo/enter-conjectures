# -*- coding: utf-8 -*-
# @title Study 103G v3.1: Cross-Drug Rescue Engine, Patient-Level DiD, Canonical Probe Lock, Stratum 12-Node Circuit & 103D Endotypes
"""
Self-contained single-cell Google Colab pipeline for Study 103G v3.1
(Clinical Calibration & Cross-Drug Rescue Engine for 103-eczema.grok.me).

Amendments in v3.1 (Hotfixes over v3):
  1. Taxonomy Overshoot Fix: Uses signed residual burden (signed_res <= +0.30) instead of
     abs(residual) < 0.30 so features normalized past Healthy/NL (e.g., Type2, Th17_Th22,
     Keratinocyte_Hyperprolif, AMPs, Eosinophils, KRT16, LCN2) classify as 1_Normalized_by_Dupilumab.
  2. Reference SD Floor & Pooled Small-N Reference Guard: Floors reference SD at 0.10 in
     score_modules_and_103d() and pools Healthy+NL when n_healthy < 10 (e.g., GSE182740 n=6),
     eliminating Z-score explosions on Overlap_Core and PGD2_CRTH2 and stabilizing Pearson r.
  3. In-Vivo Polarity Fix for cAMP_Brake_103A: Restricts UP_GOOD to structural barrier features
     ({'Barrier', 'gene_FLG', 'gene_LOR', 'gene_CLDN8'}) so normal in-vivo resolution of
     NR4A1/DUSP1/FOSB is not misflagged as paradoxical rebound.

Public Data Sources (100% direct NCBI GEO FTP downloads, GPL570):
  - GSE130588: Dupilumab vs Placebo (W0, W4, W16)
  - GSE133477: Crisaborole topical PDE4i vs Vehicle (D1, D8, D15)
  - GSE99802:  Fezakinumab anti-IL-22 vs Placebo (W0, W4, W12)
  - GSE182740: AD vs Psoriasis vs AD-Psoriasis Overlap
  - GSE58558:  Cyclosporine A benchmark (D1, W2, W12) [toggleable]
"""

import gzip
import io
import json
import os
import re
import subprocess
import sys
import time
import warnings
import zipfile
from collections import Counter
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
INCLUDE_CYCLOSPORINE = True    # @param {type:"boolean"}
N_BOOT = 2000                  # @param {type:"integer"}
RNG_SEED = 42                  # @param {type:"integer"}

if IN_COLAB and AUTO_INSTALL_PACKAGES:
    subprocess.run(
        [sys.executable, "-m", "pip", "install", "-q", "scipy", "matplotlib", "pandas", "requests", "numpy"],
        check=False,
    )

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from scipy import stats
from urllib3.util.retry import Retry

DATA_DIR = Path("data_103G_v3")
OUT_DIR = Path("results_103G_v3_1")
DATA_DIR.mkdir(exist_ok=True)
OUT_DIR.mkdir(exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Study-103G-v3.1-Stratum-Rescue-Engine/3.1"})
_retry = Retry(total=5, backoff_factor=3, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET"])
SESSION.mount("https://", HTTPAdapter(max_retries=_retry))
SESSION.mount("http://", HTTPAdapter(max_retries=_retry))

GPL570_URL = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"
TRIAL_URLS = {
    "GSE130588_Dupilumab":   "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130588/matrix/GSE130588_series_matrix.txt.gz",
    "GSE133477_Crisaborole": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133477/matrix/GSE133477_series_matrix.txt.gz",
    "GSE99802_Fezakinumab":  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99802/matrix/GSE99802_series_matrix.txt.gz",
    "GSE182740_Overlap":     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182740/matrix/GSE182740_series_matrix.txt.gz",
}
if INCLUDE_CYCLOSPORINE:
    TRIAL_URLS["GSE58558_Cyclosporine"] = (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58558/matrix/GSE58558_series_matrix.txt.gz"
    )

# ==============================================================================
# MODULE & GENE DEFINITIONS (CLEANED FOR GPL570 + STRATUM 12-NODE CIRCUIT)
# ==============================================================================

MODULES = {
    "Type2":                   ["IL4R", "IL13", "IL13RA1", "CCL17", "CCL18", "CCL22", "CCL26", "POSTN", "STAT6", "GATA3"],
    "Th17_Th22":               ["IL17A", "IL17F", "IL22", "IL23A", "S100A7", "S100A8", "S100A9", "S100A12", "PI3", "DEFB4A", "CCL20"],
    "Barrier":                 ["FLG", "LOR", "IVL", "ELOVL3", "ELOVL6", "CLDN1", "CLDN8", "KRT1", "KRT10", "LCE2B", "CDSN"],
    "LT_Receptor_Effector":    ["ALOX5", "CYSLTR1", "CYSLTR2", "OXGR1"],
    "LT_Enzymatic_Catabolic":  ["ALOX5AP", "LTC4S", "LTA4H", "GGT1", "GGT5"],
    "PDE4_Axis":               ["PDE4A", "PDE4B", "PDE4C", "PDE4D"],
    "cAMP_Signaling":          ["ADCY1", "ADCY2", "PRKACA", "CREB1", "PDE7A", "PDE8A"],
    "cAMP_Brake_103A":         ["NR4A1", "NR4A2", "DUSP1", "CREM", "FOSB"],
    "Keratinocyte_Hyperprolif":["KRT16", "KRT6A", "KRT6B", "MKI67", "TOP2A", "RRM2"],
    "Overlap_Core":            ["IL36G", "IL36A", "LCN2", "CXCL1", "CXCL8", "S100A7A"],
    "IFN_JAK_Axis":            ["IFNG", "STAT1", "STAT3", "JAK1", "CXCL9", "CXCL10"],
    "Pruritus_Neuro":          ["IL31RA", "OSMR", "TSLP", "HRH1", "TAC1", "NGF"],
    "TRM_Relapse_103F":        ["CD69", "ITGAE", "CXCR6", "ITGA1", "ZNF683", "IL22", "IFNG"],
    "Alarmins":                ["TSLP", "IL33", "IL25", "IL1A", "IL1B"],
    "PGD2_CRTH2":              ["PTGDS", "HPGDS", "PTGDR2", "PTGDR"],
    "AMPs":                    ["DEFB4A", "S100A7", "S100A8", "S100A9", "PI3", "CAMP", "LCN2"],
    "Eosinophils":             ["CCL26", "CCL24", "IL5RA", "CCR3", "CLC", "RNASE2", "EPX"],
    "Infiltrate_Tcell":        ["CD3D", "CD3E", "LCK"],
    "Infiltrate_Myeloid":      ["CD14", "LYZ", "ITGAX"],
}

# 12 Stratum Circuit Atlas Nodes
STRATUM_12_NODES = [
    "Barrier", "Alarmins", "Type2", "Th17_Th22",
    "LT_Receptor_Effector", "PGD2_CRTH2", "PDE4_Axis", "cAMP_Brake_103A",
    "Keratinocyte_Hyperprolif", "AMPs", "Eosinophils", "TRM_Relapse_103F",
]

KEY_GENES = [
    "PDE4A", "PDE4B", "PDE4C", "PDE4D",
    "OXGR1", "ALOX5", "CYSLTR1", "CYSLTR2",
    "IL22", "S100A8", "S100A9", "S100A12",
    "KRT16", "FLG", "LOR", "CLDN8",
    "IL36G", "LCN2", "CXCL10", "NR4A1", "DUSP1", "CD69", "ITGAE",
]

# Study 103D exact 6-gene L2 classifier weights (LT-High / Barrier-Low endotype)
WEIGHTS_103D = {
    "ALOX5":   +1.11,
    "CYSLTR1": +0.87,
    "PDE4C":   +0.41,
    "PDE4B":   +0.23,
    "LOR":     -1.17,
    "FLG":     -0.36,
}

# Canonical GPL570 probe locks to prevent cross-trial probe switching
CANONICAL_PROBE_OVERRIDES = {
    "PDE4A":   "204735_at",
    "PDE4B":   "203708_at",
    "PDE4C":   "206792_x_at",
    "PDE4D":   "204491_at",
    "ALOX5":   "204446_s_at",
    "CYSLTR1": "231747_at",
    "OXGR1":   "1553319_at",
}

# v3.1 Fix #3: Strictly structural barrier features are UP_GOOD in vivo
UP_GOOD = {"Barrier", "gene_FLG", "gene_LOR", "gene_CLDN8"}
ALL_PRIORITY = {g for gl in MODULES.values() for g in gl} | set(KEY_GENES) | set(WEIGHTS_103D.keys())
ALIASES = {
    "LORICRIN": "LOR", "DEFB4": "DEFB4A", "GPR99": "OXGR1", "FLAP": "ALOX5AP",
    "5-LO": "ALOX5", "LEP10": "LCE2B", "IL1F9": "IL36G", "IL1F6": "IL36A",
    "IL8": "CXCL8", "GPR44": "PTGDR2", "CRTH2": "PTGDR2", "S100A15": "S100A7A",
}


# ==============================================================================
# PHASE 1: DOWNLOAD, GPL570 ANNOTATION, STRUCTURED METADATA PARSER & PROBE LOCK
# ==============================================================================

def download_cached(url, dest):
    p = Path(dest)
    if p.exists() and p.stat().st_size > 200:
        return p
    r = SESSION.get(url, stream=True, timeout=180)
    r.raise_for_status()
    with open(p, "wb") as fh:
        for ch in r.iter_content(chunk_size=1024 * 256):
            if ch:
                fh.write(ch)
    return p


def pick_symbol(raw):
    if not raw or str(raw).strip() in {"---", "nan"}:
        return None
    cands = [
        ALIASES.get(t.strip().upper(), t.strip().upper())
        for t in str(raw).split("///")
        if t.strip() and t.strip() != "---"
    ]
    for c in cands:
        if c in ALL_PRIORITY:
            return c
    return cands[0] if cands else None


def load_gpl570():
    p = download_cached(GPL570_URL, DATA_DIR / "GPL570.annot.gz")
    pmap, in_tbl, hdr = {}, False, None
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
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


def parse_series_matrix(gz_path):
    meta_rows, char_idx, expr_lines, in_tbl = {}, 0, [], False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_tbl = False
                continue
            if in_tbl:
                expr_lines.append(line)
                continue
            if line.startswith("!Sample_"):
                parts = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")]
                k, vals = parts[0].replace("!Sample_", ""), parts[1:]
                if k == "characteristics_ch1":
                    k = f"char_{char_idx}"
                    char_idx += 1
                elif k in meta_rows:
                    k = f"{k}_{len(meta_rows)}"
                meta_rows[k] = vals
    n = len(meta_rows["geo_accession"])
    mdf = pd.DataFrame({k: v for k, v in meta_rows.items() if len(v) == n})
    mdf.index = mdf["geo_accession"].astype(str)
    edf = pd.read_csv(io.StringIO("".join(expr_lines)), sep="\t", index_col=0, low_memory=False)
    edf.index = edf.index.astype(str).str.strip('"')
    edf.columns = [str(c).strip('"') for c in edf.columns]
    return mdf, edf.apply(pd.to_numeric, errors="coerce")


def parse_char_kv(meta):
    """
    Parse all char_* columns into structured per-sample {key: value} dictionaries.
    Strips characteristic key prefixes so key names (e.g. 'lesional (ls) vs. nonlesional (nl): ls')
    and study-level descriptions NEVER pollute lesion/disease/arm classification.
    """
    char_cols = [c for c in meta.columns if c.startswith("char_")]
    kv_list = []
    key_value_counts = {}

    for idx in meta.index:
        d = {}
        for c in char_cols:
            raw = str(meta.at[idx, c]).strip()
            if not raw or raw.lower() == "nan":
                continue
            if ":" in raw:
                k, v = raw.split(":", 1)
                k = re.sub(r"\s+", " ", k.strip().lower())
                v = re.sub(r"\s+", " ", v.strip().lower())
            else:
                k, v = c.lower(), raw.lower()
            d[k] = v
            key_value_counts.setdefault(k, Counter())[v] += 1
        kv_list.append(d)

    kv_df = pd.DataFrame(kv_list, index=meta.index)
    val_blob = kv_df.fillna("").agg(" | ".join, axis=1).str.lower()
    title_l = meta["title"].astype(str).str.lower() if "title" in meta.columns else pd.Series("", index=meta.index)
    return kv_df, val_blob, title_l, key_value_counts


def extract_structured_fields(meta, kv_df, val_blob, title_l, label):
    """
    Extract clean, cohort-verified fields:
      lesion_status ('LS', 'NL', 'HEALTHY', 'UNKNOWN'),
      arm ('ACTIVE', 'PLACEBO', 'OVERLAP', 'AD', 'PSO', 'CTRL'),
      timepoint ('PRE', 'MID', 'POST', 'OTHER'),
      patient_id, batch_id, scorad, easi, responder
    """
    idx = meta.index
    lesion = pd.Series("UNKNOWN", index=idx, dtype=object)
    arm = pd.Series("UNKNOWN", index=idx, dtype=object)
    tp = pd.Series("OTHER", index=idx, dtype=object)
    pids = pd.Series(np.nan, index=idx, dtype=object)
    batch = pd.Series(np.nan, index=idx, dtype=object)
    scorad = pd.Series(np.nan, index=idx, dtype=float)
    easi = pd.Series(np.nan, index=idx, dtype=float)
    responder = pd.Series(np.nan, index=idx, dtype=object)

    def get_col_by_key(pattern):
        for col in kv_df.columns:
            if re.search(pattern, col, flags=re.I):
                return kv_df[col].fillna("").astype(str).str.lower()
        return None

    # 1. Patient ID
    pid_s = get_col_by_key(r"^(patient|subject|donor|individual)[\s_-]*(id)?$|^pid$")
    if pid_s is not None and pid_s.replace("", np.nan).nunique() >= 4:
        pids = pid_s.replace("", np.nan)
    elif "Cyclosporine" in label:
        ext = title_l.str.extract(r"^([a-z]+-\d+)")[0]
        if ext.notna().mean() > 0.5:
            pids = ext.str.upper()
    if pids.isna().all():
        ext = title_l.str.extract(r"(?:patient|subject|subj|pat|donor|pt|mssm)[\s_-]*([a-z0-9-]+)\b")[0]
        if ext.notna().mean() > 0.4:
            pids = ext.str.upper()

    # 2. Batch / Lot
    b_s = get_col_by_key(r"batch|lot")
    if b_s is not None and b_s.replace("", np.nan).nunique() >= 2:
        batch = b_s.replace("", np.nan)

    # 3. Clinical scores (SCORAD, EASI, Responder)
    sc_s = get_col_by_key(r"scorad")
    if sc_s is not None:
        scorad = pd.to_numeric(sc_s.str.extract(r"(\d+(?:\.\d+)?)")[0], errors="coerce")
    ea_s = get_col_by_key(r"easi|pasi")
    if ea_s is not None:
        easi = pd.to_numeric(ea_s.str.extract(r"(\d+(?:\.\d+)?)")[0], errors="coerce")
    rs_s = get_col_by_key(r"responder")
    if rs_s is not None:
        responder = rs_s.replace("", np.nan)

    # 4. Lesion status (strictly from value columns!)
    les_col = get_col_by_key(r"lesional|lesion|tissue")
    les_specific = get_col_by_key(r"lesional|lesion")
    if les_specific is not None:
        les_col = les_specific
    if les_col is None:
        les_col = title_l

    is_healthy = les_col.str.contains(r"\bnormal\b|\bhealthy\b|\bcontrol\b|\bctrl\b", regex=True)
    is_nl = les_col.str.contains(r"non[-_\s]?lesional|\bnl\b|\banl\b|uninvolved", regex=True) & ~is_healthy
    is_ls = les_col.str.contains(r"\blesional\b|\bls\b|involved", regex=True) & ~is_nl & ~is_healthy

    lesion.loc[is_healthy] = "HEALTHY"
    lesion.loc[is_nl] = "NL"
    lesion.loc[is_ls] = "LS"

    # 5. Cohort-specific Arm / Disease & Timepoint
    if "Overlap" in label:
        dis_col = get_col_by_key(r"disease|diagnosis|condition|phenotype")
        if dis_col is None:
            dis_col = val_blob
        is_ov = dis_col.str.contains(r"overlap|hybrid|mixed|ad[\s/_-]*pso|pso[\s/_-]*ad|both", regex=True)
        is_pso = dis_col.str.contains(r"psoriasis|\bpso\b", regex=True) & ~is_ov
        is_ad = dis_col.str.contains(r"atopic|\bad\b|eczema", regex=True) & ~is_ov & ~is_pso
        is_norm_d = dis_col.str.contains(r"normal|healthy|control", regex=True)
        arm.loc[is_ov] = "OVERLAP"
        arm.loc[is_pso] = "PSO"
        arm.loc[is_ad] = "AD"
        arm.loc[is_norm_d | (lesion == "HEALTHY")] = "HEALTHY"
        lesion.loc[is_norm_d] = "HEALTHY"
        return pd.DataFrame({
            "lesion": lesion, "arm": arm, "timepoint": tp, "pid": pids,
            "batch": batch, "scorad": scorad, "easi": easi, "responder": responder,
        }, index=idx)

    trt_col = get_col_by_key(r"treatment|drug|arm|group")
    if trt_col is None:
        trt_col = val_blob
    time_col = get_col_by_key(r"^time$|^week$|^day$|timepoint|visit")
    if time_col is None:
        time_col = val_blob

    if "Dupilumab" in label:
        arm.loc[trt_col.str.contains(r"dupi", regex=True)] = "ACTIVE"
        arm.loc[trt_col.str.contains(r"placebo|\bpbo\b", regex=True)] = "PLACEBO"
        tp.loc[time_col.str.contains(r"week[\s_-]*0\b|\bw0\b|base", regex=True)] = "PRE"
        tp.loc[time_col.str.contains(r"week[\s_-]*4\b|\bw4\b", regex=True)] = "MID"
        tp.loc[time_col.str.contains(r"week[\s_-]*16\b|\bw16\b", regex=True)] = "POST"
    elif "Crisaborole" in label:
        arm.loc[trt_col.str.contains(r"crisaborole", regex=True)] = "ACTIVE"
        arm.loc[trt_col.str.contains(r"vehicle|placebo", regex=True)] = "PLACEBO"
        tp.loc[time_col.str.contains(r"day[\s_-]*1\b|\bd1\b|base|day[\s_-]*0\b", regex=True)] = "PRE"
        tp.loc[time_col.str.contains(r"day[\s_-]*8\b|\bd8\b", regex=True)] = "MID"
        tp.loc[time_col.str.contains(r"day[\s_-]*15\b|\bd15\b", regex=True)] = "POST"
    elif "Fezakinumab" in label:
        is_pbo = trt_col.str.contains(r"placebo|\bpbo\b", regex=True)
        arm.loc[is_pbo] = "PLACEBO"
        arm.loc[trt_col.str.contains(r"fezakinumab|ilv-094|drug|active", regex=True) & ~is_pbo] = "ACTIVE"
        tp.loc[time_col.str.contains(r"wk[\s_-]*0\b|week[\s_-]*0\b|day[\s_-]*0\b|\bw0\b|base", regex=True)] = "PRE"
        tp.loc[time_col.str.contains(r"wk[\s_-]*4\b|week[\s_-]*4\b|\bw4\b", regex=True)] = "MID"
        tp.loc[time_col.str.contains(r"wk[\s_-]*12\b|week[\s_-]*12\b|\bw12\b", regex=True)] = "POST"
    else:  # GSE58558 Cyclosporine A (open-label; baseline = day 1)
        arm.loc[lesion != "HEALTHY"] = "ACTIVE"
        tp.loc[time_col.str.contains(r"day[\s_-]*1\b|\bd1\b|base|week[\s_-]*0\b|\bw0\b|pre|day[\s_-]*0\b", regex=True)] = "PRE"
        tp.loc[time_col.str.contains(r"week[\s_-]*2\b|\bw2\b", regex=True)] = "MID"
        tp.loc[time_col.str.contains(r"week[\s_-]*12\b|\bw12\b", regex=True)] = "POST"

    return pd.DataFrame({
        "lesion": lesion, "arm": arm, "timepoint": tp, "pid": pids,
        "batch": batch, "scorad": scorad, "easi": easi, "responder": responder,
    }, index=idx)


def build_canonical_probe_lock(raw_expr_dict, pmap):
    """
    Pool probe detection rates, IQR, and variance across all 5 GPL570 cohorts to lock
    a SINGLE canonical probe per gene symbol across the entire study.
    """
    probe_stats = []
    for trial, edf in raw_expr_dict.items():
        vals = edf.to_numpy(dtype=float)
        row_min = np.nanmin(vals, axis=1, keepdims=True)
        at_floor = np.isclose(vals, row_min, atol=1e-4, equal_nan=False)
        n_valid = np.sum(np.isfinite(vals), axis=1)
        pct_at_floor = np.where(n_valid > 0, 100.0 * np.sum(at_floor, axis=1) / np.maximum(n_valid, 1), 100.0)
        q75 = np.nanpercentile(vals, 75, axis=1)
        q25 = np.nanpercentile(vals, 25, axis=1)
        iqr = q75 - q25
        var = np.nanvar(vals, axis=1, ddof=1)
        sub = pd.DataFrame({
            "trial": trial,
            "probe": edf.index,
            "gene": edf.index.map(pmap),
            "pct_above_floor": 100.0 - pct_at_floor,
            "pct_at_floor": pct_at_floor,
            "iqr": iqr,
            "var": var,
        }).dropna(subset=["gene"])
        probe_stats.append(sub)

    pooled = pd.concat(probe_stats, ignore_index=True)
    agg = pooled.groupby(["gene", "probe"], as_index=False).agg(
        n_trials=("trial", "nunique"),
        mean_pct_above=("pct_above_floor", "mean"),
        mean_iqr=("iqr", "mean"),
        mean_var=("var", "mean"),
    )
    agg["well_detected"] = (agg["mean_pct_above"] >= 60.0).astype(int)
    agg["good_iqr"] = (agg["mean_iqr"] >= 0.15).astype(int)
    agg["is_override"] = agg.apply(lambda r: 1 if CANONICAL_PROBE_OVERRIDES.get(r["gene"]) == r["probe"] else 0, axis=1)

    agg_sorted = agg.sort_values(
        ["is_override", "n_trials", "well_detected", "good_iqr", "mean_var"],
        ascending=[False, False, False, False, False],
    )
    ranked_probes = agg_sorted.groupby("gene")["probe"].apply(list).to_dict()
    canonical_map = {g: plist[0] for g, plist in ranked_probes.items()}
    return canonical_map, ranked_probes, pooled


def collapse_with_canonical_lock(edf, canonical_map, ranked_probes, pmap, trial_label):
    """Collapse a trial expression matrix using the locked canonical probe (with logged fallback if absent)."""
    avail_set = set(edf.index)
    selected_rows = {}
    qc_rows = []

    vals_all = edf.to_numpy(dtype=float)
    row_min = np.nanmin(vals_all, axis=1, keepdims=True)
    at_floor = np.isclose(vals_all, row_min, atol=1e-4, equal_nan=False)
    n_valid = np.sum(np.isfinite(vals_all), axis=1)
    pct_at_floor_s = pd.Series(
        np.where(n_valid > 0, 100.0 * np.sum(at_floor, axis=1) / np.maximum(n_valid, 1), 100.0),
        index=edf.index,
    )
    iqr_s = pd.Series(np.nanpercentile(vals_all, 75, axis=1) - np.nanpercentile(vals_all, 25, axis=1), index=edf.index)
    var_s = pd.Series(np.nanvar(vals_all, axis=1, ddof=1), index=edf.index)

    for gene, plist in ranked_probes.items():
        chosen = None
        status = "MISSING"
        for i, pr in enumerate(plist):
            if pr in avail_set:
                chosen = pr
                status = "LOCKED" if i == 0 else "FALLBACK"
                break
        if chosen is not None:
            selected_rows[gene] = edf.loc[chosen]
        if gene in KEY_GENES or gene in WEIGHTS_103D:
            if chosen is None:
                qc_rows.append({
                    "trial": trial_label, "gene": gene, "canonical_probe": canonical_map.get(gene, "NA"),
                    "used_probe": "MISSING", "lock_status": "MISSING",
                    "pct_above_floor": np.nan, "iqr": np.nan, "var": np.nan,
                    "qc_flag": "MISSING",
                })
            else:
                paf = float(pct_at_floor_s[chosen])
                iq = float(iqr_s[chosen])
                vr = float(var_s[chosen])
                flags = []
                if paf > 40.0:
                    flags.append("FLOOR_CLIPPED")
                if iq < 0.15:
                    flags.append("LOW_IQR")
                qc_rows.append({
                    "trial": trial_label, "gene": gene, "canonical_probe": canonical_map.get(gene, "NA"),
                    "used_probe": chosen, "lock_status": status,
                    "pct_above_floor": round(100.0 - paf, 1), "iqr": round(iq, 4), "var": round(vr, 4),
                    "qc_flag": "|".join(flags) if flags else "OK",
                })

    gene_df = pd.DataFrame.from_dict(selected_rows, orient="index")
    gene_df.columns = edf.columns
    return gene_df, qc_rows


def score_modules_and_103d(expr_df, ref_cols=None):
    """
    Score all modules (z-scored vs NL/Healthy ref with SD floor >= 0.10),
    key genes, PDE4C-PDE4B ratio, and Study 103D 6-gene index.
    """
    ref = expr_df[ref_cols] if (ref_cols is not None and len(ref_cols) >= 3) else expr_df
    mu = ref.mean(axis=1)
    # v3.1 Fix #2: Floor reference SD at 0.10 to prevent near-zero SD Z-score explosions
    sd = ref.std(axis=1, ddof=1).fillna(expr_df.std(axis=1, ddof=1)).clip(lower=0.10)
    zmat = expr_df.sub(mu, axis=0).div(sd, axis=0)

    out = {}
    for m, gl in MODULES.items():
        ov = [g for g in gl if g in zmat.index]
        out[m] = zmat.loc[ov].mean(axis=0) if ov else np.nan
    for g in KEY_GENES:
        if g in expr_df.index:
            out[f"gene_{g}"] = expr_df.loc[g]
    if "PDE4C" in expr_df.index and "PDE4B" in expr_df.index:
        out["ratio_PDE4C_minus_PDE4B"] = expr_df.loc["PDE4C"] - expr_df.loc["PDE4B"]

    # Study 103D exact 6-gene LT-High/Barrier-Low score (cohort-standardized z per gene)
    z_all = expr_df.sub(expr_df.mean(axis=1), axis=0).div(expr_df.std(axis=1, ddof=1).clip(lower=0.10), axis=0)
    num = pd.Series(0.0, index=expr_df.columns)
    w_sum = 0.0
    for g, w in WEIGHTS_103D.items():
        if g in z_all.index:
            num = num + w * z_all.loc[g].fillna(0.0)
            w_sum += abs(w)
    out["Score_103D_LT_High"] = num / w_sum if w_sum > 0 else np.nan
    return pd.DataFrame(out, index=expr_df.columns)


# ==============================================================================
# PHASE 2: STATISTICAL ENGINE (PATIENT-LEVEL DiD, BOOTSTRAP, FDR, BATCH QC)
# ==============================================================================

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    valid = np.isfinite(p)
    if valid.sum() == 0:
        return q
    pv = p[valid]
    n = len(pv)
    order = np.argsort(pv)
    adj = pv[order] * n / np.arange(1, n + 1)
    adj = np.clip(np.minimum.accumulate(adj[::-1])[::-1], 0.0, 1.0)
    out = np.empty_like(pv)
    out[order] = adj
    q[valid] = out
    return q


def signed_improvement(feature, delta):
    if not np.isfinite(delta):
        return np.nan
    return float(delta) if feature in UP_GOOD else float(-delta)


def signed_residual_pathology(feature, residual):
    """Positive = unresolved pathology; <= 0 = normalized or overshot past Healthy/NL."""
    if not np.isfinite(residual):
        return np.nan
    return float(-residual) if feature in UP_GOOD else float(residual)


def bootstrap_diff_ci(a, b, n_boot=N_BOOT, seed=RNG_SEED):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    ia = rng.integers(0, len(a), size=(n_boot, len(a)))
    ib = rng.integers(0, len(b), size=(n_boot, len(b)))
    boots = np.median(a[ia], axis=1) - np.median(b[ib], axis=1)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(lo), float(hi)


def get_paired_deltas(scores, post_mask, pre_mask, pids):
    """Return DataFrame of per-patient Delta_i = Post_i - Pre_i indexed by patient ID."""
    post_idx = scores.index[post_mask]
    pre_idx = scores.index[pre_mask]
    if pids is None or not pids.notna().any():
        return pd.DataFrame()
    p_post = pids.loc[post_idx].dropna()
    p_pre = pids.loc[pre_idx].dropna()
    m_post = {pid: idx for idx, pid in p_post.items()}
    m_pre = {pid: idx for idx, pid in p_pre.items()}
    shared = sorted(set(m_post.keys()) & set(m_pre.keys()))
    if len(shared) < 4:
        return pd.DataFrame()
    post_df = scores.loc[[m_post[p] for p in shared]].copy()
    pre_df = scores.loc[[m_pre[p] for p in shared]].copy()
    post_df.index = shared
    pre_df.index = shared
    return post_df - pre_df


def compare_groups_v3(scores, post_mask, pre_mask, pids=None, feature_list=None):
    """Paired Wilcoxon (fallback MWU) + median, trimmed mean, Hodges-Lehmann, 2,000x CI, BH-FDR."""
    if feature_list is None:
        feature_list = list(scores.columns)
    post_idx = scores.index[post_mask]
    pre_idx = scores.index[pre_mask]
    pdeltas = get_paired_deltas(scores, post_mask, pre_mask, pids)

    rows = []
    for feat in feature_list:
        if feat not in scores.columns:
            continue
        x_post = scores.loc[post_idx, feat].dropna().to_numpy(dtype=float)
        x_pre = scores.loc[pre_idx, feat].dropna().to_numpy(dtype=float)
        if len(x_post) < 3 or len(x_pre) < 3:
            continue

        med_diff = float(np.median(x_post) - np.median(x_pre))
        tmean_diff = float(stats.trim_mean(x_post, 0.1) - stats.trim_mean(x_pre, 0.1))
        hl_diff = float(np.median(x_post[:, None] - x_pre[None, :]))
        ci_lo, ci_hi = bootstrap_diff_ci(x_post, x_pre)

        test_used = "MWU"
        n_paired = 0
        if not pdeltas.empty and feat in pdeltas.columns:
            dv = pdeltas[feat].dropna().to_numpy(dtype=float)
            if len(dv) >= 4:
                n_paired = int(len(dv))
                if np.allclose(dv, 0.0):
                    pval = 1.0
                else:
                    try:
                        _, pval = stats.wilcoxon(dv)
                        test_used = "Wilcoxon_Paired"
                    except Exception:
                        _, pval = stats.mannwhitneyu(x_post, x_pre)
            else:
                _, pval = stats.mannwhitneyu(x_post, x_pre)
        else:
            _, pval = stats.mannwhitneyu(x_post, x_pre)

        rows.append({
            "feature": feat,
            "n_pre": int(len(x_pre)),
            "n_post": int(len(x_post)),
            "n_paired": n_paired,
            "test_used": test_used,
            "pre_median": round(float(np.median(x_pre)), 4),
            "post_median": round(float(np.median(x_post)), 4),
            "delta_median": round(med_diff, 4),
            "delta_trimmed": round(tmean_diff, 4),
            "delta_hl": round(hl_diff, 4),
            "ci95_lo": round(ci_lo, 4) if np.isfinite(ci_lo) else np.nan,
            "ci95_hi": round(ci_hi, 4) if np.isfinite(ci_hi) else np.nan,
            "pval": float(pval),
        })
    df = pd.DataFrame(rows)
    if not df.empty:
        df["qval"] = bh_fdr(df["pval"].values)
        df["pval"] = df["pval"].round(6)
        df["qval"] = df["qval"].round(6)
    return df


def patient_level_did(act_pdeltas, pbo_pdeltas, feature_list):
    """
    Patient-level DiD inference: compare Delta_active_i vs Delta_placebo_j via
    two-sided Mann-Whitney U + 2,000x stratified bootstrap 95% CI + BH-FDR.
    """
    if act_pdeltas.empty or pbo_pdeltas.empty:
        return pd.DataFrame()
    rows = []
    for feat in feature_list:
        if feat not in act_pdeltas.columns or feat not in pbo_pdeltas.columns:
            continue
        da = act_pdeltas[feat].dropna().to_numpy(dtype=float)
        dp = pbo_pdeltas[feat].dropna().to_numpy(dtype=float)
        if len(da) < 4 or len(dp) < 4:
            continue
        did_est = float(np.median(da) - np.median(dp))
        ci_lo, ci_hi = bootstrap_diff_ci(da, dp)
        if np.allclose(da, 0.0) and np.allclose(dp, 0.0):
            pval = 1.0
        else:
            _, pval = stats.mannwhitneyu(da, dp, alternative="two-sided")
        rows.append({
            "feature": feat,
            "n_act_paired": int(len(da)),
            "n_pbo_paired": int(len(dp)),
            "act_delta_med": round(float(np.median(da)), 4),
            "pbo_delta_med": round(float(np.median(dp)), 4),
            "did_est": round(did_est, 4),
            "did_ci95_lo": round(ci_lo, 4) if np.isfinite(ci_lo) else np.nan,
            "did_ci95_hi": round(ci_hi, 4) if np.isfinite(ci_hi) else np.nan,
            "did_pval": float(pval),
        })
    df = pd.DataFrame(rows)
    if not df.empty:
        df["did_qval"] = bh_fdr(df["did_pval"].values)
        df["did_pval"] = df["did_pval"].round(6)
        df["did_qval"] = df["did_qval"].round(6)
    return df


def run_batch_qc(scores, batch_s, trial_label):
    """Compute variance explained (R^2) & Kruskal-Wallis p-value by batch_date/lot on key modules."""
    if batch_s is None or batch_s.dropna().nunique() < 2:
        return []
    rows = []
    valid_idx = batch_s.dropna().index.intersection(scores.index)
    b = batch_s.loc[valid_idx]
    vc = b.value_counts()
    keep_batches = vc[vc >= 3].index
    if len(keep_batches) < 2:
        return []
    b = b[b.isin(keep_batches)]
    for m in ["Type2", "Th17_Th22", "Barrier", "PDE4_Axis", "LT_Receptor_Effector", "Keratinocyte_Hyperprolif"]:
        if m not in scores.columns:
            continue
        y = scores.loc[b.index, m].dropna()
        bb = b.loc[y.index]
        groups = [y[bb == g].values for g in keep_batches if (bb == g).sum() >= 3]
        if len(groups) < 2:
            continue
        _, kw_p = stats.kruskal(*groups)
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        ss_bet = float(sum(len(g) * (np.mean(g) - y.mean()) ** 2 for g in groups))
        r2 = ss_bet / ss_tot if ss_tot > 0 else 0.0
        rows.append({
            "trial": trial_label, "feature": m, "n_batches": int(len(groups)),
            "n_samples": int(len(y)), "batch_r2": round(r2, 4), "kw_pval": round(float(kw_p), 6),
        })
    return rows


def ols_residualize(y_series, cov_df):
    """Regress out T-cell & Myeloid infiltrate proxies from a feature vector across samples."""
    common = y_series.dropna().index.intersection(cov_df.dropna().index)
    if len(common) < 8:
        return y_series
    y = y_series.loc[common].to_numpy(dtype=float)
    X = np.column_stack([np.ones(len(common)), cov_df.loc[common].to_numpy(dtype=float)])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta + np.mean(y)
    out = pd.Series(np.nan, index=y_series.index)
    out.loc[common] = resid
    return out


# ==============================================================================
# PHASE 3 & 4: COMPLEMENTARITY, TAXONOMY, CONTINUOUS CLOSURE & 12-NODE ATLAS
# ==============================================================================

def compute_complementarity_v3(dupi_df, alt_df, use_did=True, subset="ALL"):
    """Directionality-aware complementarity driven by primary DiD (or active delta sensitivity)."""
    d_map = dupi_df.set_index("feature").to_dict("index")
    a_map = alt_df.set_index("feature").to_dict("index")
    shared = sorted(set(d_map.keys()) & set(a_map.keys()))
    if subset == "MODULES":
        shared = [f for f in shared if f in MODULES]
    elif subset == "GENES":
        shared = [f for f in shared if f.startswith("gene_")]

    def pick_metric(row):
        if use_did and np.isfinite(row.get("did_est", np.nan)):
            return row["did_est"], row.get("did_pval", 1.0)
        return row["delta_median"], row.get("pval", 1.0)

    refrac, rescued = [], []
    for f in shared:
        if f.startswith("Infiltrate_") or f == "Score_103D_LT_High":
            continue
        val_d, _ = pick_metric(d_map[f])
        val_a, pv_a = pick_metric(a_map[f])
        sd_d = signed_improvement(f, val_d)
        sd_a = signed_improvement(f, val_a)
        if np.isfinite(sd_d) and sd_d <= 0.15:
            refrac.append(f)
            if np.isfinite(sd_a) and sd_a >= 0.25 and np.isfinite(pv_a) and pv_a < 0.05:
                rescued.append(f)
    pct = round(100.0 * len(rescued) / len(refrac), 1) if refrac else 0.0
    return {
        "mode": "DiD_Primary" if use_did else "Active_Sensitivity",
        "subset": subset,
        "dupi_refractory_n": len(refrac),
        "rescued_n": len(rescued),
        "complementarity_pct": pct,
        "refractory_list": ", ".join(refrac) if refrac else "NONE",
        "rescued_list": ", ".join(rescued) if rescued else "NONE",
    }


def continuous_residual_closure(dupi_res_vec, comp_delta_vec):
    """
    Continuous Cosine & L2 residual-vector closure:
      R_dupi = residual burden after Dupilumab (signed so >0 = remaining pathology)
      C_alt  = comparator shift (signed so <0 = reduces remaining pathology)
      Returns cosine alignment with -R_dupi and L2 norm reduction (%) of R_dupi + C_alt.
    """
    shared = sorted(set(dupi_res_vec.keys()) & set(comp_delta_vec.keys()))
    r_list, c_list = [], []
    for f in shared:
        if f.startswith("Infiltrate_") or f == "Score_103D_LT_High":
            continue
        r = dupi_res_vec[f]
        c = comp_delta_vec[f]
        if not (np.isfinite(r) and np.isfinite(c)):
            continue
        if f in UP_GOOD:
            r, c = -r, -c
        r_list.append(r)
        c_list.append(c)
    if len(r_list) < 4:
        return {"n_shared": len(r_list), "cosine_anti_align": np.nan, "l2_reduction_pct": np.nan}
    R = np.array(r_list, dtype=float)
    C = np.array(c_list, dtype=float)
    norm_R = float(np.linalg.norm(R))
    norm_C = float(np.linalg.norm(C))
    cos_sim = float(np.dot(-R, C) / (norm_R * norm_C)) if (norm_R > 0 and norm_C > 0) else 0.0
    R_after = np.where(R > 0, np.maximum(0.0, R + C), R)
    norm_after = float(np.linalg.norm(R_after))
    l2_red = 100.0 * (1.0 - norm_after / norm_R) if norm_R > 0 else 0.0
    return {
        "n_shared": len(r_list),
        "cosine_anti_align": round(cos_sim, 4),
        "l2_reduction_pct": round(l2_red, 1),
    }


# ==============================================================================
# MAIN PIPELINE
# ==============================================================================

def run_study_103G_v3_1():
    t0 = time.time()
    print("=" * 116)
    print("STUDY 103G v3.1: CROSS-DRUG RESCUE ENGINE, PATIENT-LEVEL DiD, CANONICAL PROBE LOCK & STRATUM 12-NODE ATLAS")
    print("=" * 116)

    pmap = load_gpl570()

    # --------------------------------------------------------------------------
    # PASS 1: Download, Parse Metadata (Structured KV) & Load Raw Matrices
    # --------------------------------------------------------------------------
    raw_expr_dict = {}
    parsed_meta = {}
    audit_rows = []
    assertion_log = []

    for label, url in TRIAL_URLS.items():
        print(f"\n>>> [Pass 1] Loading {label} ...")
        gz = download_cached(url, DATA_DIR / f"{label}.txt.gz")
        meta, raw_e = parse_series_matrix(gz)
        if np.nanpercentile(raw_e.to_numpy(dtype=float), 99) > 50:
            raw_e = np.log2(np.clip(raw_e, 0, None) + 1.0)
        common_cols = meta.index.intersection(raw_e.columns)
        meta = meta.loc[common_cols]
        raw_e = raw_e[common_cols]
        raw_expr_dict[label] = raw_e

        kv_df, val_blob, title_l, kv_counts = parse_char_kv(meta)
        sf = extract_structured_fields(meta, kv_df, val_blob, title_l, label)
        parsed_meta[label] = {"meta": meta, "sf": sf, "kv_counts": kv_counts}

        if "Overlap" in label:
            n_ov = int(((sf["arm"] == "OVERLAP") & (sf["lesion"] == "LS")).sum())
            n_ad = int(((sf["arm"] == "AD") & (sf["lesion"] == "LS")).sum())
            n_ps = int(((sf["arm"] == "PSO") & (sf["lesion"] == "LS")).sum())
            n_nl = int((sf["lesion"] == "NL").sum())
            n_hl = int((sf["lesion"] == "HEALTHY").sum())
            ok = (n_ov >= 5 and n_ad >= 5 and n_ps >= 5)
            msg = f"Overlap_LS={n_ov}, AD_LS={n_ad}, Pso_LS={n_ps}, NL={n_nl}, Healthy={n_hl}"
            assertion_log.append(f"[{'PASS' if ok else 'WARN'}] {label}: {msg}")
        else:
            n_pre = int(((sf["lesion"] == "LS") & (sf["arm"] == "ACTIVE") & (sf["timepoint"] == "PRE")).sum())
            n_mid = int(((sf["lesion"] == "LS") & (sf["arm"] == "ACTIVE") & (sf["timepoint"] == "MID")).sum())
            n_post = int(((sf["lesion"] == "LS") & (sf["arm"] == "ACTIVE") & (sf["timepoint"] == "POST")).sum())
            n_pbo_pre = int(((sf["lesion"] == "LS") & (sf["arm"] == "PLACEBO") & (sf["timepoint"] == "PRE")).sum())
            n_pbo_post = int(((sf["lesion"] == "LS") & (sf["arm"] == "PLACEBO") & (sf["timepoint"] == "POST")).sum())
            n_ref = int(sf["lesion"].isin(["HEALTHY", "NL"]).sum())
            ok = (n_pre >= 10 and n_post >= 10)
            msg = f"Act(PRE={n_pre}, MID={n_mid}, POST={n_post}) | Pbo(PRE={n_pbo_pre}, POST={n_pbo_post}) | Ref={n_ref} | PIDs={int(sf['pid'].nunique())}"
            assertion_log.append(f"[{'PASS' if ok else 'WARN'}] {label}: {msg}")

        print("  ", assertion_log[-1])
        kv_summary = "; ".join(
            f"{k}:{{{', '.join(f'{vk}={vv}' for vk, vv in vc.most_common(4))}}}"
            for k, vc in list(kv_counts.items())[:6]
        )
        audit_rows.append({
            "trial": label, "n_samples": int(len(meta)), "assertion": "PASS" if ok else "WARN",
            "group_counts": msg, "char_kv_summary": kv_summary,
        })

    # --------------------------------------------------------------------------
    # PASS 1B: Build Canonical GPL570 Probe Lock Across All 5 Cohorts
    # --------------------------------------------------------------------------
    print("\n>>> [Pass 1B] Building Cross-Trial Canonical GPL570 Probe Lock ...")
    canonical_map, ranked_probes, _ = build_canonical_probe_lock(raw_expr_dict, pmap)

    probe_qc_rows = []
    batch_qc_rows = []
    master_rows = []
    traj_rows = []
    overlap_rows = []
    clinical_rows = []
    endotype_103d_rows = []
    endotype_other_rows = []
    trial_store = {}

    # --------------------------------------------------------------------------
    # PASS 2: Collapse with Locked Probes, Score Modules & Run Causal Contrasts
    # --------------------------------------------------------------------------
    for label in TRIAL_URLS.keys():
        print(f"\n>>> [Pass 2] Analyzing {label} ...")
        sf = parsed_meta[label]["sf"]
        gene_df, qcr = collapse_with_canonical_lock(raw_expr_dict[label], canonical_map, ranked_probes, pmap, label)
        probe_qc_rows.extend(qcr)

        is_hl = sf["lesion"] == "HEALTHY"
        is_nl = sf["lesion"] == "NL"
        # v3.1 Fix #2: Pool Healthy+NL when n_healthy < 10 (e.g., GSE182740 n=6) for stable reference SD
        if is_hl.sum() >= 10:
            ref_mask, ref_label = is_hl, "Healthy"
        elif is_hl.sum() >= 3 and is_nl.sum() >= 3:
            ref_mask, ref_label = (is_hl | is_nl), "Healthy+NL"
        else:
            ref_mask, ref_label = is_nl, "NonLesional"
        ref_cols = sf.index[ref_mask]
        scores = score_modules_and_103d(gene_df, ref_cols)

        # Infiltrate-adjusted scores for overlap/residual deconvolution
        inf_cov = scores[["Infiltrate_Tcell", "Infiltrate_Myeloid"]]
        scores_adj = pd.DataFrame(
            {c: ols_residualize(scores[c], inf_cov) for c in scores.columns if not c.startswith("Infiltrate_")},
            index=scores.index,
        )

        # Batch QC
        batch_qc_rows.extend(run_batch_qc(scores, sf["batch"], label))

        # --- GSE182740 Overlap Cohort ---
        if "Overlap" in label:
            ov_ls = (sf["arm"] == "OVERLAP") & (sf["lesion"] == "LS")
            ad_ls = (sf["arm"] == "AD") & (sf["lesion"] == "LS")
            ps_ls = (sf["arm"] == "PSO") & (sf["lesion"] == "LS")
            for cname, m1, m2 in [
                ("Overlap_vs_AD_LS", ov_ls, ad_ls),
                ("Overlap_vs_Pso_LS", ov_ls, ps_ls),
                ("Overlap_vs_NL_Healthy", ov_ls, ref_mask),
            ]:
                if m1.sum() >= 3 and m2.sum() >= 3:
                    cdf = compare_groups_v3(scores, m1, m2)
                    cdf.insert(0, "contrast", cname)
                    cdf.insert(0, "trial", label)
                    overlap_rows.append(cdf)
                    if cname == "Overlap_vs_AD_LS":
                        cdf_adj = compare_groups_v3(scores_adj, m1, m2)
                        cdf_adj.insert(0, "contrast", "Overlap_vs_AD_LS_InfiltrateAdj")
                        cdf_adj.insert(0, "trial", label)
                        overlap_rows.append(cdf_adj)

            for gname, gmask in [("Overlap_LS", ov_ls), ("AD_LS", ad_ls), ("Pso_LS", ps_ls)]:
                if gmask.sum() >= 3:
                    sc103 = scores.loc[gmask, "Score_103D_LT_High"].dropna()
                    endotype_103d_rows.append({
                        "trial": label, "stratum": gname, "n_samples": int(len(sc103)),
                        "score_103D_median": round(float(sc103.median()), 4),
                        "lt_high_pct": round(100.0 * float((sc103 > 0).mean()), 1),
                        "feature": "Score_103D_LT_High", "delta_median": np.nan, "residual_post_minus_ref": np.nan, "pval": np.nan,
                    })
            trial_store[label] = {"scores": scores, "scores_adj": scores_adj, "sf": sf}
            continue

        # --- Clinical Drug Trials ---
        pre_act = (sf["lesion"] == "LS") & (sf["arm"] == "ACTIVE") & (sf["timepoint"] == "PRE")
        mid_act = (sf["lesion"] == "LS") & (sf["arm"] == "ACTIVE") & (sf["timepoint"] == "MID")
        post_act = (sf["lesion"] == "LS") & (sf["arm"] == "ACTIVE") & (sf["timepoint"] == "POST")
        pre_pbo = (sf["lesion"] == "LS") & (sf["arm"] == "PLACEBO") & (sf["timepoint"] == "PRE")
        post_pbo = (sf["lesion"] == "LS") & (sf["arm"] == "PLACEBO") & (sf["timepoint"] == "POST")

        act_df = compare_groups_v3(scores, post_act, pre_act, pids=sf["pid"])
        if act_df.empty:
            print(f"  [WARN] {label}: insufficient PRE/POST active samples.")
            continue

        # Patient-level DiD inference
        act_pdeltas = get_paired_deltas(scores, post_act, pre_act, sf["pid"])
        pbo_pdeltas = get_paired_deltas(scores, post_pbo, pre_pbo, sf["pid"]) if (pre_pbo.sum() >= 4 and post_pbo.sum() >= 4) else pd.DataFrame()
        did_df = patient_level_did(act_pdeltas, pbo_pdeltas, list(scores.columns))
        did_map = did_df.set_index("feature").to_dict("index") if not did_df.empty else {}

        # Residual Burden (raw + infiltrate-adjusted) & Baseline Gap
        res_df = compare_groups_v3(scores, post_act, ref_mask) if ref_mask.sum() >= 3 else pd.DataFrame()
        res_map = res_df.set_index("feature").to_dict("index") if not res_df.empty else {}
        res_adj_df = compare_groups_v3(scores_adj, post_act, ref_mask) if ref_mask.sum() >= 3 else pd.DataFrame()
        res_adj_map = res_adj_df.set_index("feature").to_dict("index") if not res_adj_df.empty else {}
        base_df = compare_groups_v3(scores, pre_act, ref_mask) if ref_mask.sum() >= 3 else pd.DataFrame()
        base_map = base_df.set_index("feature").to_dict("index") if not base_df.empty else {}

        enriched = []
        for _, r in act_df.iterrows():
            f = r["feature"]
            d_act = r["delta_median"]
            dm = did_map.get(f, {})
            did_est = dm.get("did_est", np.nan)
            did_pv = dm.get("did_pval", np.nan)
            did_qv = dm.get("did_qval", np.nan)
            base_gap = base_map[f]["delta_median"] if f in base_map else np.nan
            res_post = res_map[f]["delta_median"] if f in res_map else np.nan
            res_pv = res_map[f]["pval"] if f in res_map else np.nan
            res_adj = res_adj_map[f]["delta_median"] if f in res_adj_map else np.nan

            if np.isfinite(base_gap) and abs(base_gap) >= 0.30:
                raw_norm = 100.0 * (r["pre_median"] - r["post_median"]) / base_gap
                pct_norm = round(float(np.clip(raw_norm, -100.0, 150.0)), 1)
            else:
                pct_norm = np.nan

            row_d = r.to_dict()
            row_d.update({
                "trial": label,
                "ref_type": ref_label,
                "signed_improvement_act": round(signed_improvement(f, d_act), 4),
                "did_est": did_est,
                "did_ci95_lo": dm.get("did_ci95_lo", np.nan),
                "did_ci95_hi": dm.get("did_ci95_hi", np.nan),
                "did_pval": did_pv,
                "did_qval": did_qv,
                "signed_improvement_did": round(signed_improvement(f, did_est), 4) if np.isfinite(did_est) else np.nan,
                "baseline_gap_vs_ref": round(base_gap, 4) if np.isfinite(base_gap) else np.nan,
                "residual_post_minus_ref": round(res_post, 4) if np.isfinite(res_post) else np.nan,
                "residual_pval": round(res_pv, 6) if np.isfinite(res_pv) else np.nan,
                "residual_infiltrate_adj": round(res_adj, 4) if np.isfinite(res_adj) else np.nan,
                "pct_normalization": pct_norm,
            })
            enriched.append(row_d)
        edf_trial = pd.DataFrame(enriched)
        master_rows.append(edf_trial)

        # Intermediate trajectory (MID vs PRE)
        if mid_act.sum() >= 3:
            mdf = compare_groups_v3(scores, mid_act, pre_act, pids=sf["pid"])
            if not mdf.empty:
                mdf.insert(0, "timepoint", "MID_vs_PRE")
                mdf.insert(0, "trial", label)
                traj_rows.append(mdf)

        # Clinical severity hooks (SCORAD / Responder)
        if sf["scorad"].notna().sum() >= 10:
            sub_idx = sf.index[(sf["lesion"] == "LS") & sf["scorad"].notna()]
            for f in ["Type2", "Th17_Th22", "Barrier", "PDE4_Axis", "LT_Receptor_Effector", "TRM_Relapse_103F", "Score_103D_LT_High", "gene_PDE4C", "gene_PDE4B"]:
                if f in scores.columns:
                    xv = scores.loc[sub_idx, f]
                    yv = sf.loc[sub_idx, "scorad"]
                    ok = xv.notna() & yv.notna()
                    if ok.sum() >= 8:
                        rho, pv = stats.spearmanr(xv[ok], yv[ok])
                        clinical_rows.append({
                            "trial": label, "clinical_var": "SCORAD", "feature": f,
                            "n": int(ok.sum()), "spearman_r": round(float(rho), 4), "pval": round(float(pv), 6),
                        })
        if sf["responder"].notna().sum() >= 6:
            resp_yes = post_act & sf["responder"].str.contains(r"^responder$", regex=True, na=False)
            resp_no = post_act & sf["responder"].str.contains(r"non", regex=True, na=False)
            if resp_yes.sum() >= 3 and resp_no.sum() >= 3:
                for f in ["Type2", "Th17_Th22", "PDE4_Axis", "LT_Receptor_Effector", "TRM_Relapse_103F", "gene_PDE4C", "gene_PDE4B"]:
                    if f in scores.columns:
                        a = scores.loc[resp_no, f].dropna()
                        b = scores.loc[resp_yes, f].dropna()
                        _, pv = stats.mannwhitneyu(a, b)
                        clinical_rows.append({
                            "trial": label, "clinical_var": "NonResp_minus_Resp_Post", "feature": f,
                            "n": int(len(a) + len(b)), "spearman_r": round(float(a.median() - b.median()), 4), "pval": round(float(pv), 6),
                        })

        # Study 103D 6-Gene Endotype Stratification (Top 34% LT-High vs Rest)
        pre_103d = scores.loc[pre_act, "Score_103D_LT_High"].dropna()
        if len(pre_103d) >= 8 and sf["pid"].notna().any():
            cut = float(np.percentile(pre_103d, 66)) if len(pre_103d) >= 12 else float(pre_103d.median())
            pre_pids = sf.loc[pre_103d.index, "pid"].dropna()
            hi_p = set(pre_pids[pre_103d.loc[pre_pids.index] >= cut].values)
            lo_p = set(pre_pids[pre_103d.loc[pre_pids.index] < cut].values)
            for sname, pset in [("LT_High_103D", hi_p), ("LT_Low_103D", lo_p)]:
                m_pre_s = pre_act & sf["pid"].isin(pset)
                m_post_s = post_act & sf["pid"].isin(pset)
                if m_pre_s.sum() >= 3 and m_post_s.sum() >= 3:
                    sdf = compare_groups_v3(scores, m_post_s, m_pre_s, pids=sf["pid"])
                    r_sub = compare_groups_v3(scores, m_post_s, ref_mask) if ref_mask.sum() >= 3 else pd.DataFrame()
                    rm = r_sub.set_index("feature")["delta_median"].to_dict() if not r_sub.empty else {}
                    for _, rr in sdf.iterrows():
                        if rr["feature"] in {"Type2", "Th17_Th22", "Barrier", "LT_Receptor_Effector", "PDE4_Axis", "TRM_Relapse_103F", "gene_PDE4B", "gene_PDE4C", "gene_ALOX5", "gene_CYSLTR1"}:
                            endotype_103d_rows.append({
                                "trial": label, "stratum": sname, "n_samples": int(rr["n_post"]),
                                "score_103D_median": round(float(scores.loc[m_pre_s, "Score_103D_LT_High"].median()), 4),
                                "lt_high_pct": round(100.0 * len(hi_p) / max(len(hi_p) + len(lo_p), 1), 1),
                                "feature": rr["feature"], "delta_median": rr["delta_median"],
                                "residual_post_minus_ref": round(float(rm.get(rr["feature"], np.nan)), 4),
                                "pval": rr["pval"],
                            })

        trial_store[label] = {
            "scores": scores, "scores_adj": scores_adj, "sf": sf,
            "pre_act": pre_act, "post_act": post_act, "ref_mask": ref_mask,
            "edf": edf_trial,
        }

    # --------------------------------------------------------------------------
    # PHASE 3B: Fezakinumab IL22-High/Low & Dupilumab PDE4C-High/Low Endotypes
    # --------------------------------------------------------------------------
    fez_high_edf = pd.DataFrame()
    if "GSE99802_Fezakinumab" in trial_store:
        st = trial_store["GSE99802_Fezakinumab"]
        sc, sf, pre_m, post_m = st["scores"], st["sf"], st["pre_act"], st["post_act"]
        pre_v = sc.loc[pre_m, "gene_IL22"].dropna()
        if len(pre_v) >= 8:
            med_c = float(pre_v.median())
            pp = sf.loc[pre_v.index, "pid"].dropna()
            for sname, pset in [
                ("IL22_High", set(pp[pre_v.loc[pp.index] >= med_c].values)),
                ("IL22_Low", set(pp[pre_v.loc[pp.index] < med_c].values)),
            ]:
                m1, m2 = post_m & sf["pid"].isin(pset), pre_m & sf["pid"].isin(pset)
                if m1.sum() >= 3 and m2.sum() >= 3:
                    sdf = compare_groups_v3(sc, m1, m2, pids=sf["pid"])
                    sdf.insert(0, "stratum", sname)
                    sdf.insert(0, "trial", "GSE99802_Fezakinumab")
                    endotype_other_rows.append(sdf)
                    if sname == "IL22_High":
                        fez_high_edf = sdf.copy()

    if "GSE130588_Dupilumab" in trial_store:
        st = trial_store["GSE130588_Dupilumab"]
        sc, sf, pre_m, post_m = st["scores"], st["sf"], st["pre_act"], st["post_act"]
        if "gene_PDE4C" in sc.columns:
            pre_v = sc.loc[pre_m, "gene_PDE4C"].dropna()
            if len(pre_v) >= 8:
                med_c = float(pre_v.median())
                pp = sf.loc[pre_v.index, "pid"].dropna()
                for sname, pset in [
                    ("PDE4C_High", set(pp[pre_v.loc[pp.index] >= med_c].values)),
                    ("PDE4C_Low", set(pp[pre_v.loc[pp.index] < med_c].values)),
                ]:
                    m1, m2 = post_m & sf["pid"].isin(pset), pre_m & sf["pid"].isin(pset)
                    if m1.sum() >= 3 and m2.sum() >= 3:
                        sdf = compare_groups_v3(sc, m1, m2, pids=sf["pid"])
                        sdf.insert(0, "stratum", sname)
                        sdf.insert(0, "trial", "GSE130588_Dupilumab")
                        endotype_other_rows.append(sdf)

    master_df = pd.concat(master_rows, ignore_index=True) if master_rows else pd.DataFrame()
    overlap_df = pd.concat(overlap_rows, ignore_index=True) if overlap_rows else pd.DataFrame()
    traj_df = pd.concat(traj_rows, ignore_index=True) if traj_rows else pd.DataFrame()
    endotype_other_df = pd.concat(endotype_other_rows, ignore_index=True) if endotype_other_rows else pd.DataFrame()
    endotype_103d_df = pd.DataFrame(endotype_103d_rows)
    clinical_df = pd.DataFrame(clinical_rows)
    qc_df = pd.DataFrame(probe_qc_rows)
    batch_df = pd.DataFrame(batch_qc_rows)
    audit_df = pd.DataFrame(audit_rows)

    # --------------------------------------------------------------------------
    # PHASE 3C: DiD Complementarity, 4-State Taxonomy, Overlap Projection & Closure
    # --------------------------------------------------------------------------
    comp_rows = []
    if "GSE130588_Dupilumab" in trial_store:
        dupi_edf = trial_store["GSE130588_Dupilumab"]["edf"]
        targets = [
            (k, trial_store[k]["edf"])
            for k in ["GSE133477_Crisaborole", "GSE99802_Fezakinumab", "GSE58558_Cyclosporine"]
            if k in trial_store
        ]
        if not fez_high_edf.empty:
            targets.append(("GSE99802_Fezakinumab_IL22High", fez_high_edf))
        for alt_name, alt_edf in targets:
            for use_did in [True, False]:
                for sub in ["ALL", "MODULES", "GENES"]:
                    cd = compute_complementarity_v3(dupi_edf, alt_edf, use_did=use_did, subset=sub)
                    cd["comparator"] = alt_name
                    comp_rows.append(cd)
    comp_df = pd.DataFrame(comp_rows)

    # 4-State Rescue Taxonomy (Primary DiD + v3.1 Fix #1 Signed Residual Guard)
    tax_rows = []
    if "GSE130588_Dupilumab" in trial_store:
        d_map = trial_store["GSE130588_Dupilumab"]["edf"].set_index("feature").to_dict("index")
        alt_maps = {
            k: trial_store[k]["edf"].set_index("feature").to_dict("index")
            for k in ["GSE133477_Crisaborole", "GSE99802_Fezakinumab", "GSE58558_Cyclosporine"]
            if k in trial_store
        }
        for f, d in d_map.items():
            if f.startswith("Infiltrate_") or f == "Score_103D_LT_High":
                continue
            d_val = d["did_est"] if np.isfinite(d.get("did_est", np.nan)) else d["delta_median"]
            d_pv = d["did_pval"] if np.isfinite(d.get("did_pval", np.nan)) else d["pval"]
            sd_d = signed_improvement(f, d_val)
            res_d = d.get("residual_post_minus_ref", np.nan)
            signed_res_d = signed_residual_pathology(f, res_d)
            rescued_by, rebound_in = [], []

            if np.isfinite(sd_d) and sd_d <= -0.15 and d_pv < 0.05:
                rebound_in.append("Dupilumab")

            for aname, amap in alt_maps.items():
                if f not in amap:
                    continue
                a_val = amap[f]["did_est"] if np.isfinite(amap[f].get("did_est", np.nan)) else amap[f]["delta_median"]
                a_pv = amap[f]["did_pval"] if np.isfinite(amap[f].get("did_pval", np.nan)) else amap[f]["pval"]
                sd_a = signed_improvement(f, a_val)
                short = aname.split("_")[1]
                if np.isfinite(sd_a) and sd_a >= 0.25 and a_pv < 0.05:
                    rescued_by.append(short)
                elif np.isfinite(sd_a) and sd_a <= -0.15 and a_pv < 0.05:
                    rebound_in.append(short)

            # v3.1 Fix #1: Signed residual <= +0.30 counts as normalized (including beneficial overshoot past Healthy)
            if (np.isfinite(sd_d) and sd_d >= 0.25 and d_pv < 0.05) and (np.isnan(signed_res_d) or signed_res_d <= 0.30):
                state = "1_Normalized_by_Dupilumab"
            elif (np.isfinite(sd_d) and sd_d <= 0.15) and rescued_by:
                state = "2_Comparator_Rescued_Residue"
            elif rebound_in:
                state = "3_Paradoxical_Rebound_Escape"
            else:
                state = "4_Universally_Refractory_Unmet_Need"

            tax_rows.append({
                "feature": f,
                "polarity": "UP_GOOD" if f in UP_GOOD else "DOWN_GOOD",
                "dupi_did": round(float(d_val), 4) if np.isfinite(d_val) else np.nan,
                "dupi_did_pval": round(float(d_pv), 6) if np.isfinite(d_pv) else np.nan,
                "dupi_residual_vs_ref": res_d,
                "dupi_signed_pathology_resid": round(float(signed_res_d), 4) if np.isfinite(signed_res_d) else np.nan,
                "dupi_pct_norm": d.get("pct_normalization", np.nan),
                "rescued_by": ", ".join(rescued_by) if rescued_by else "NONE",
                "rebound_in": ", ".join(rebound_in) if rebound_in else "NONE",
                "taxonomy_state": state,
            })
    tax_df = pd.DataFrame(tax_rows)

    # Overlap-to-Refractory Vector Projection (Raw & Infiltrate-Adjusted)
    proj_rows = []
    proj_df_raw = pd.DataFrame()
    if not overlap_df.empty and "GSE130588_Dupilumab" in trial_store:
        dupi_edf = trial_store["GSE130588_Dupilumab"]["edf"]
        for mode, ov_contrast, dupi_col in [
            ("Raw", "Overlap_vs_AD_LS", "residual_post_minus_ref"),
            ("Infiltrate_Adjusted", "Overlap_vs_AD_LS_InfiltrateAdj", "residual_infiltrate_adj"),
        ]:
            ov_sub = overlap_df[overlap_df["contrast"] == ov_contrast][["feature", "delta_median"]].rename(columns={"delta_median": "overlap_minus_ad"})
            du_sub = dupi_edf[["feature", dupi_col]].rename(columns={dupi_col: "dupi_residual"})
            m = ov_sub.merge(du_sub, on="feature", how="inner").dropna()
            m = m[~m["feature"].str.startswith("Infiltrate_")]
            if mode == "Raw":
                proj_df_raw = m.copy()
            if len(m) >= 5:
                rs, ps = stats.spearmanr(m["overlap_minus_ad"], m["dupi_residual"])
                rp, pp = stats.pearsonr(m["overlap_minus_ad"], m["dupi_residual"])
                proj_rows.append({
                    "mode": mode, "n_features": int(len(m)),
                    "spearman_r": round(float(rs), 4), "spearman_p": round(float(ps), 6),
                    "pearson_r": round(float(rp), 4), "pearson_p": round(float(pp), 6),
                })
    proj_summary_df = pd.DataFrame(proj_rows)

    # Continuous Cosine & L2 Residual-Vector Closure
    closure_rows = []
    if "GSE130588_Dupilumab" in trial_store:
        dupi_res_map = trial_store["GSE130588_Dupilumab"]["edf"].set_index("feature")["residual_post_minus_ref"].to_dict()
        for cname, k in [
            ("Dupilumab + Crisaborole (DiD)", "GSE133477_Crisaborole"),
            ("Dupilumab + Fezakinumab All (DiD)", "GSE99802_Fezakinumab"),
            ("Dupilumab + Cyclosporine A (Active)", "GSE58558_Cyclosporine"),
        ]:
            if k in trial_store:
                edf_c = trial_store[k]["edf"]
                col_use = "did_est" if edf_c["did_est"].notna().sum() > 5 else "delta_median"
                c_map = edf_c.set_index("feature")[col_use].to_dict()
                res_c = continuous_residual_closure(dupi_res_map, c_map)
                res_c["strategy"] = cname
                closure_rows.append(res_c)
        if not fez_high_edf.empty:
            c_map = fez_high_edf.set_index("feature")["delta_median"].to_dict()
            res_c = continuous_residual_closure(dupi_res_map, c_map)
            res_c["strategy"] = "Dupilumab + Fezakinumab IL22-High (Active)"
            closure_rows.append(res_c)
    closure_df = pd.DataFrame(closure_rows)

    # Stratum 12-Node Circuit Atlas Overlay (Unified 0-100 scale)
    atlas_overlay = {}
    if "GSE130588_Dupilumab" in trial_store:
        for drug_key, short_name in [
            ("GSE130588_Dupilumab", "Dupilumab_W16"),
            ("GSE133477_Crisaborole", "Crisaborole_D15"),
            ("GSE99802_Fezakinumab", "Fezakinumab_W12"),
            ("GSE58558_Cyclosporine", "Cyclosporine_W12"),
        ]:
            if drug_key not in trial_store:
                continue
            edf_d = trial_store[drug_key]["edf"].set_index("feature")
            node_scores = {}
            for node in STRATUM_12_NODES:
                if node in edf_d.index:
                    r = float(edf_d.at[node, "residual_post_minus_ref"])
                    if node in UP_GOOD:
                        score_100 = float(np.clip(50.0 + 25.0 * r, 0.0, 100.0))
                    else:
                        score_100 = float(np.clip(20.0 + 40.0 * r, 0.0, 100.0))
                    node_scores[node] = round(score_100, 1)
            atlas_overlay[short_name] = node_scores

    # ==========================================================================
    # PHASE 4: 6 PUBLICATION FIGURES & STRUCTURED EXPORTS
    # ==========================================================================
    print("\n>>> [Phase 4] Generating 6 Publication Figures & Exports ...")

    # Fig 1: Side-by-side DiD Signed Improvement & Residual Burden Heatmap
    if not master_df.empty:
        master_df["primary_signed_imp"] = master_df["signed_improvement_did"].fillna(master_df["signed_improvement_act"])
        master_df["primary_qval"] = master_df["did_qval"].fillna(master_df["qval"])
        sub_m = master_df[~master_df["feature"].str.startswith("Infiltrate_") & (master_df["feature"] != "Score_103D_LT_High")]
        piv_imp = sub_m.pivot(index="feature", columns="trial", values="primary_signed_imp")
        piv_res = sub_m.pivot(index="feature", columns="trial", values="residual_post_minus_ref")
        piv_q = sub_m.pivot(index="feature", columns="trial", values="primary_qval")
        if not piv_imp.empty:
            fig, axes = plt.subplots(1, 2, figsize=(15, 11), sharey=True)
            for ax, piv, title, cmap in [
                (axes[0], piv_imp, "Primary DiD Signed Improvement (+Blue=Better, -Red=Worse)", "RdBu"),
                (axes[1], piv_res, "Post-Treatment Residual Burden (Post_Active - NL/Healthy)", "RdBu_r"),
            ]:
                ax.imshow(piv.fillna(0).values, cmap=cmap, vmin=-1.5, vmax=1.5, aspect="auto")
                ax.set_xticks(range(len(piv.columns)))
                ax.set_xticklabels([c.replace("_", "\n") for c in piv.columns], fontsize=8.5)
                ax.set_title(title, fontsize=10, fontweight="bold")
                for i in range(len(piv.index)):
                    for j in range(len(piv.columns)):
                        v = piv.iloc[i, j]
                        q = piv_q.iloc[i, j] if (piv is piv_imp and i < len(piv_q) and j < len(piv_q.columns)) else np.nan
                        star = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
                        ax.text(j, i, f"{v:+.2f}{star}" if np.isfinite(v) else "NA", ha="center", va="center", fontsize=6.5)
            axes[0].set_yticks(range(len(piv_imp.index)))
            axes[0].set_yticklabels(piv_imp.index, fontsize=7.5)
            plt.suptitle("Study 103G v3.1: Cross-Drug Placebo-Adjusted DiD & Residual Burden Matrix", fontsize=12, fontweight="bold")
            plt.tight_layout()
            fig.savefig(OUT_DIR / "fig1_103G_v3_1_did_heatmap.png", dpi=180)
            plt.close(fig)

    # Fig 2: 5-Trial Residual Burden Dumbbell Plot
    db_feats = ["Type2", "Th17_Th22", "Keratinocyte_Hyperprolif", "Overlap_Core", "TRM_Relapse_103F", "LT_Receptor_Effector", "PDE4_Axis", "gene_PDE4B", "gene_PDE4C", "gene_CLDN8"]
    if not master_df.empty:
        trials_p = [t for t in TRIAL_URLS.keys() if "Overlap" not in t and t in master_df["trial"].unique()]
        if trials_p:
            fig, axes = plt.subplots(1, len(trials_p), figsize=(4.0 * len(trials_p), 5.8), sharey=True)
            if len(trials_p) == 1:
                axes = [axes]
            for ax, tr in zip(axes, trials_p):
                sdf = master_df[master_df["trial"] == tr].set_index("feature").reindex(db_feats)
                y = np.arange(len(db_feats))
                ax.axvline(0, color="gray", ls="--", lw=1)
                ax.hlines(y, sdf["baseline_gap_vs_ref"], sdf["residual_post_minus_ref"], color="#555555", lw=1.8)
                ax.scatter(sdf["baseline_gap_vs_ref"], y, color="#b91c1c", s=45, label="Pre Gap", zorder=3)
                ax.scatter(sdf["residual_post_minus_ref"], y, color="#1d4ed8", s=45, label="Post Residual", zorder=3)
                ax.set_title(tr.replace("_", "\n"), fontsize=9.5, fontweight="bold")
                ax.set_xlabel("Shift vs NL/Healthy")
            axes[0].set_yticks(np.arange(len(db_feats)))
            axes[0].set_yticklabels([f.replace("gene_", "") for f in db_feats], fontsize=8.5)
            axes[0].legend(loc="lower right", fontsize=7.5)
            plt.suptitle("Study 103G v3.1: Pre-to-Post Residual Trajectory Across Clinical Trials", fontsize=11.5, fontweight="bold")
            plt.tight_layout()
            fig.savefig(OUT_DIR / "fig2_103G_v3_1_residual_dumbbell.png", dpi=180)
            plt.close(fig)

    # Fig 3: Endotypes Panel (Fezakinumab IL22-High/Low + Study 103D LT-High vs LT-Low)
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.5))
    if not endotype_other_df.empty:
        fez_s = endotype_other_df[
            (endotype_other_df["trial"] == "GSE99802_Fezakinumab")
            & (endotype_other_df["feature"].isin(["Type2", "Th17_Th22", "Barrier", "Keratinocyte_Hyperprolif", "Overlap_Core", "IFN_JAK_Axis", "LT_Receptor_Effector", "PDE4_Axis"]))
        ]
        if not fez_s.empty:
            pf = fez_s.pivot(index="feature", columns="stratum", values="delta_median")
            y = np.arange(len(pf.index))
            if "IL22_High" in pf.columns:
                axes[0].barh(y + 0.18, pf["IL22_High"].fillna(0), height=0.35, color="#1d4ed8", label="IL22-High")
            if "IL22_Low" in pf.columns:
                axes[0].barh(y - 0.18, pf["IL22_Low"].fillna(0), height=0.35, color="#94a3b8", label="IL22-Low")
            axes[0].axvline(0, color="black", lw=0.8)
            axes[0].set_yticks(y); axes[0].set_yticklabels(pf.index, fontsize=8.5)
            axes[0].set_title("Fezakinumab: IL22-High vs IL22-Low (W12-W0)", fontsize=10, fontweight="bold")
            axes[0].legend(fontsize=8)
    if not endotype_103d_df.empty:
        sub103 = endotype_103d_df[(endotype_103d_df["feature"] == "LT_Receptor_Effector") & (endotype_103d_df["stratum"].isin(["LT_High_103D", "LT_Low_103D"]))]
        if not sub103.empty:
            p103 = sub103.pivot(index="trial", columns="stratum", values="residual_post_minus_ref")
            y = np.arange(len(p103.index))
            if "LT_High_103D" in p103.columns:
                axes[1].barh(y + 0.18, p103["LT_High_103D"].fillna(0), height=0.35, color="#b91c1c", label="103D LT-High (Top 34%)")
            if "LT_Low_103D" in p103.columns:
                axes[1].barh(y - 0.18, p103["LT_Low_103D"].fillna(0), height=0.35, color="#1d4ed8", label="103D LT-Low")
            axes[1].axvline(0, color="black", lw=0.8)
            axes[1].set_yticks(y); axes[1].set_yticklabels([t.replace("_", "\n") for t in p103.index], fontsize=8.5)
            axes[1].set_title("Study 103D Endotype: Post-Drug LT_Receptor Residual", fontsize=10, fontweight="bold")
            axes[1].legend(fontsize=8)
    plt.suptitle("Study 103G v3.1: Endotype-Stratified Clinical Rescue", fontsize=12, fontweight="bold")
    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig3_103G_v3_1_endotypes_panel.png", dpi=180)
    plt.close(fig)

    # Fig 4: Overlap-to-Refractory Vector Projection Scatter
    if not proj_df_raw.empty and not proj_summary_df.empty:
        fig, ax = plt.subplots(figsize=(7.6, 6.2))
        ax.axhline(0, color="gray", ls="--", lw=0.8)
        ax.axvline(0, color="gray", ls="--", lw=0.8)
        ax.scatter(proj_df_raw["overlap_minus_ad"], proj_df_raw["dupi_residual"], color="#1d4ed8", s=45, alpha=0.85)
        top_p = proj_df_raw.assign(m=proj_df_raw["overlap_minus_ad"].abs() + proj_df_raw["dupi_residual"].abs()).nlargest(14, "m")
        for _, r in top_p.iterrows():
            ax.annotate(r["feature"].replace("gene_", ""), (r["overlap_minus_ad"], r["dupi_residual"]), fontsize=7.5, xytext=(4, 3), textcoords="offset points")
        r0 = proj_summary_df.iloc[0]
        ax.set_xlabel("GSE182740: Overlap_LS - AD_LS (Median Shift)")
        ax.set_ylabel("GSE130588: Post-Dupilumab W16 Residual (Post - Healthy)")
        ax.set_title(f"Overlap vs Dupilumab Residual Projection\nRaw Spearman r={r0['spearman_r']} (p={r0['spearman_p']}), Pearson r={r0['pearson_r']}", fontsize=10.5, fontweight="bold")
        plt.tight_layout()
        fig.savefig(OUT_DIR / "fig4_103G_v3_1_overlap_projection.png", dpi=180)
        plt.close(fig)

    # Fig 5: TRM_Relapse_103F Persistence & cAMP_Brake_103A Activation
    if not master_df.empty:
        sub5 = master_df[master_df["feature"].isin(["TRM_Relapse_103F", "cAMP_Brake_103A", "gene_CD69", "gene_ITGAE", "gene_NR4A1", "gene_DUSP1"])]
        if not sub5.empty:
            p5 = sub5.pivot(index="feature", columns="trial", values="delta_median")
            ax = p5.plot(kind="barh", figsize=(9.5, 5.2), width=0.72)
            ax.axvline(0, color="black", lw=0.8)
            ax.set_xlabel("Post - Pre Active Median Shift")
            ax.set_title("Study 103G v3.1: Tissue-Resident Memory (103F) & Endogenous cAMP Brake (103A)", fontsize=10.5, fontweight="bold")
            plt.tight_layout()
            plt.savefig(OUT_DIR / "fig5_103G_v3_1_trm_and_camp_brake.png", dpi=180)
            plt.close()

    # Fig 6: 12-Node Stratum Circuit Comparison
    if atlas_overlay:
        adf = pd.DataFrame(atlas_overlay)
        ax = adf.plot(kind="bar", figsize=(12, 5.2), width=0.78)
        ax.set_ylabel("Stratum 0–100 Post-Treatment Node Activity")
        ax.set_title("Study 103G v3.1: 12-Node Stratum Circuit Calibration Across 4 Clinical Drugs", fontsize=11, fontweight="bold")
        plt.xticks(rotation=30, ha="right", fontsize=8.5)
        plt.tight_layout()
        plt.savefig(OUT_DIR / "fig6_103G_v3_1_stratum_12node_wheel.png", dpi=180)
        plt.close()

    # Save CSVs
    audit_df.to_csv(OUT_DIR / "metadata_audit_v3_1.csv", index=False)
    qc_df.to_csv(OUT_DIR / "canonical_probe_lock_v3_1.csv", index=False)
    master_df.to_csv(OUT_DIR / "results_103G_v3_1_did_master.csv", index=False)
    clinical_df.to_csv(OUT_DIR / "clinical_scorad_links_v3_1.csv", index=False)
    endotype_103d_df.to_csv(OUT_DIR / "endotype_103D_x_drug_v3_1.csv", index=False)
    endotype_other_df.to_csv(OUT_DIR / "results_103G_v3_1_endotypes_other.csv", index=False)
    closure_df.to_csv(OUT_DIR / "combo_closure_continuous_v3_1.csv", index=False)
    proj_summary_df.to_csv(OUT_DIR / "overlap_projection_v3_1.csv", index=False)
    tax_df.to_csv(OUT_DIR / "results_103G_v3_1_taxonomy.csv", index=False)
    comp_df.to_csv(OUT_DIR / "results_103G_v3_1_complementarity.csv", index=False)
    overlap_df.to_csv(OUT_DIR / "results_103G_v3_1_overlap.csv", index=False)
    traj_df.to_csv(OUT_DIR / "results_103G_v3_1_trajectories.csv", index=False)
    batch_df.to_csv(OUT_DIR / "results_103G_v3_1_batch_qc.csv", index=False)

    def to_rec(df):
        return [] if df.empty else json.loads(df.to_json(orient="records"))

    (OUT_DIR / "stratum_103G_v3_1_atlas_overlay.json").write_text(json.dumps(atlas_overlay, indent=2), encoding="utf-8")
    payload = {
        "study": "103G_v3_1",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC"),
        "runtime_sec": round(time.time() - t0, 2),
        "assertions": assertion_log,
        "complementarity_index": to_rec(comp_df),
        "rescue_taxonomy": to_rec(tax_df),
        "overlap_projection": to_rec(proj_summary_df),
        "continuous_closure": to_rec(closure_df),
        "atlas_12_node_overlay": atlas_overlay,
        "master_did_effects": to_rec(master_df),
    }
    (OUT_DIR / "stratum_103G_v3_1_payload.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")

    # ==========================================================================
    # VERY DETAILED MASTER SUMMARY TXT
    # ==========================================================================
    summary_path = OUT_DIR / "study_103G_v3_1_master_summary.txt"
    sep = "=" * 116
    lines = [
        sep,
        "STUDY 103G v3.1: CROSS-DRUG RESCUE ENGINE, PATIENT-LEVEL DiD, CANONICAL PROBE LOCK & STRATUM 12-NODE ATLAS",
        sep,
        f"Generated (UTC)      : {payload['generated_utc']}",
        f"Runtime              : {payload['runtime_sec']} s",
        f"Bootstrap Iterations : {N_BOOT} (seed={RNG_SEED})",
        f"Cyclosporine Bench   : {'ENABLED (GSE58558)' if INCLUDE_CYCLOSPORINE else 'DISABLED'}",
        f"Polarity UP_GOOD     : {sorted(UP_GOOD)}",
        f"Study 103D Weights   : {WEIGHTS_103D}",
        "",
        "--- 1. METADATA ASSERTION SUITE & STRUCTURED CHAR_* AUDIT (PHASE 1) ---",
        "\n".join(assertion_log),
        "",
        audit_df.to_string(index=False) if not audit_df.empty else "[INFO] No audit rows.",
        "",
        "--- 2. DIRECTIONALITY-AWARE COMPLEMENTARITY INDEX (DiD PRIMARY & ACTIVE SENSITIVITY) ---",
        comp_df.to_string(index=False) if not comp_df.empty else "[INFO] Complementarity unavailable.",
        "",
        "--- 3. 4-STATE RESCUE TAXONOMY TABLE (DiD PRIMARY, SIGNED RESIDUAL GUARD) ---",
        tax_df.to_string(index=False) if not tax_df.empty else "[INFO] Taxonomy unavailable.",
        "",
        "--- 4. CONTINUOUS COSINE & L2 RESIDUAL-VECTOR CLOSURE MATRIX ---",
        closure_df.to_string(index=False) if not closure_df.empty else "[INFO] Closure unavailable.",
        "",
        "--- 5. OVERLAP-TO-REFRACTORY VECTOR PROJECTION (RAW & INFILTRATE-ADJUSTED) ---",
        proj_summary_df.to_string(index=False) if not proj_summary_df.empty else "[INFO] Projection unavailable.",
        "",
        "--- 6. STRATUM 12-NODE CIRCUIT ATLAS OVERLAY (UNIFIED 0-100 POST-TREATMENT ACTIVITY) ---",
        pd.DataFrame(atlas_overlay).to_string() if atlas_overlay else "[INFO] Atlas overlay unavailable.",
        "",
        "--- 7. MASTER CROSS-DRUG TABLE: PATIENT-LEVEL DiD, 95% CI, RESIDUAL BURDEN & % NORMALIZATION ---",
        master_df.to_string(index=False) if not master_df.empty else "[INFO] No master effects.",
        "",
        "--- 8. STUDY 103D 6-GENE LT-HIGH / BARRIER-LOW ENDOTYPE x DRUG MATRIX ---",
        endotype_103d_df.to_string(index=False) if not endotype_103d_df.empty else "[INFO] No 103D endotype rows.",
        "",
        "--- 9. FEZAKINUMAB IL22-HIGH/LOW & DUPILUMAB PDE4C-HIGH/LOW STRATA ---",
        endotype_other_df.to_string(index=False) if not endotype_other_df.empty else "[INFO] No secondary strata.",
        "",
        "--- 10. GSE182740 AD-PSORIASIS OVERLAP 3-WAY + INFILTRATE-ADJUSTED CONTRASTS ---",
        overlap_df.to_string(index=False) if not overlap_df.empty else "[INFO] No overlap contrasts.",
        "",
        "--- 11. CLINICAL SEVERITY HOOKS (SCORAD / RESPONDER CORRELATIONS) ---",
        clinical_df.to_string(index=False) if not clinical_df.empty else "[INFO] No clinical severity hooks found.",
        "",
        "--- 12. INTERMEDIATE TIMEPOINT TRAJECTORIES (W4 / D8 / W2 vs BASELINE) ---",
        traj_df.to_string(index=False) if not traj_df.empty else "[INFO] No intermediate trajectories.",
        "",
        "--- 13. BATCH_DATE / LOT VARIANCE DIAGNOSTIC (PHASE 2) ---",
        batch_df.to_string(index=False) if not batch_df.empty else "[INFO] No multi-batch cohorts detected.",
        "",
        "--- 14. CANONICAL GPL570 PROBE LOCK & DYNAMIC-RANGE QC AUDIT ---",
        qc_df.to_string(index=False) if not qc_df.empty else "[INFO] No probe QC records.",
        sep,
    ]
    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Package ZIP
    zip_path = Path("study_103G_v3_1_results.zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(OUT_DIR.glob("*")):
            if p.is_file():
                zf.write(p, arcname=p.name)

    print(f"\n[OK] Written {summary_path} & {zip_path}")
    print("\n" + summary_path.read_text(encoding="utf-8")[:4500] + "\n... [Full 14-section summary saved to study_103G_v3_1_master_summary.txt]")

    if IN_COLAB:
        from google.colab import files  # type: ignore
        files.download(str(summary_path))
        files.download(str(zip_path))

    return {
        "audit": audit_df,
        "master": master_df,
        "taxonomy": tax_df,
        "complementarity": comp_df,
        "closure": closure_df,
        "overlap_projection": proj_summary_df,
        "endotype_103d": endotype_103d_df,
        "clinical": clinical_df,
        "probe_qc": qc_df,
    }


if __name__ == "__main__":
    run_study_103G_v3_1()