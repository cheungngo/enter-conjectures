"""
Programme EC-2026 — Suite 110B Core Governance, Module Definitions, I/O, and enter-genomics Statistics.
Revision: 110B-R1 | Governance: ENTER-SIS 4.4
Zero synthetic biological observations; missing_as_zero=False; missing_as_p_one=False.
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

# ---------------------------------------------------------------------------
# Paths & Governance Constants
# ---------------------------------------------------------------------------
WORK_DIR = Path(os.environ.get(
    "EC2026_110B_WORK_DIR",
    str(Path(__file__).resolve().parents[3] / "results" / "110B"),
))
CACHE_DIR = WORK_DIR / "public_cache"
RAW_DIR = CACHE_DIR / "raw"
GEO_DIR = RAW_DIR / "GEO"
GENCODE_DIR = RAW_DIR / "GENCODE"
GTEX_DIR = RAW_DIR / "GTEx"
UCSC_DIR = RAW_DIR / "UCSC"
API_DIR = CACHE_DIR / "api_cache"

RESULTS_DIR = WORK_DIR / "results" / "110B"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
STUDY_JSON_DIR = RESULTS_DIR / "study_json"

for _d in [RESULTS_DIR, TABLES_DIR, FIGURES_DIR, STUDY_JSON_DIR]:
    _d.mkdir(parents=True, exist_ok=True)

GOVERNANCE_110B = {
    "programme": "EC-2026",
    "suite": "110B",
    "revision": "110B-R1",
    "version": "1.0.0",
    "governance_standard": "ENTER-SIS 4.4",
    "public_data_only": True,
    "controlled_access_data": False,
    "synthetic_biological_observations": False,
    "missing_as_zero": False,
    "missing_as_p_one": False,
    "bar_increment": 0,
    "statistical_unit": "donor_or_subject",
    "technical_replicates_as_independent": False,
    "single_cells_as_independent_donors": False,
    "primary_fdr_threshold": 0.05,
    "multiple_testing": "BH",
    "bootstrap_iterations": 10000,
    "permutation_iterations": 10000,
    "confidence_interval": 0.95,
    "nested_cross_validation": True,
    "external_validation": True,
    "training_only_scaling": True,
    "donor_grouped_splitting": True,
    "strict_rfc8259_json": True,
    "sha256_manifest": True,
    "evidence_dependency_graph": True,
}

# ---------------------------------------------------------------------------
# Locked 16-Module Atlas (B01-B16) & Prespecified Pathway / Complex Panels
# ---------------------------------------------------------------------------
MODULES_B16: Dict[str, Dict[str, Any]] = {
    "B01": {
        "name": "Base-excision repair",
        "genes": ["OGG1", "APEX1", "POLB", "XRCC1", "UNG", "MUTYH", "LIG3", "FEN1", "PARP1", "NTHL1"],
    },
    "B02": {
        "name": "Double-strand break repair",
        "genes": ["XRCC5", "XRCC6", "PRKDC", "LIG4", "NHEJ1", "MRE11", "RAD50", "NBN", "TP53BP1", "DCLRE1C"],
    },
    "B03": {
        "name": "Replication and proliferation",
        "genes": ["MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "PCNA", "MKI67", "TOP2A", "CDK1"],
    },
    "B04": {
        "name": "Mitochondrial RNA maintenance",
        "genes": ["PNPT1", "SUPV3L1", "ELAC2", "TRMT10C", "HSD17B10", "LRPPRC", "SLIRP", "MTPAP", "FASTKD2", "POLRMT", "TFAM", "TFB2M"],
    },
    "B05": {
        "name": "Oxidative phosphorylation",
        "genes": ["NDUFS1", "NDUFS2", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "CYC1"],
    },
    "B06": {
        "name": "NAD-associated transcription",
        "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NMRK1", "QPRT", "CD38", "BST1", "SARM1", "SIRT1", "SIRT3", "PARP1"],
    },
    "B07": {
        "name": "Polyamine metabolism",
        "genes": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "SMOX", "PAOX", "AZIN1", "OAZ1"],
    },
    "B08": {
        "name": "Hypusination",
        "genes": ["DHPS", "DOHH", "EIF5A", "EIF5A2"],
    },
    "B09": {
        "name": "Autophagy and lysosomal maintenance",
        "genes": ["ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1", "TFEB", "LAMP1", "LAMP2", "CTSD", "ULK1", "GABARAP"],
    },
    "B10": {
        "name": "CCT/TRiC coordination",
        "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    },
    "B11": {
        "name": "Proteasome maintenance",
        "genes": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMA6", "PSMA7", "PSMB1", "PSMB2", "PSMB5", "PSMC1", "PSMD1"],
    },
    "B12": {
        "name": "Calcium homeostasis",
        "genes": ["SRL", "ATP2A1", "ATP2A2", "RYR1", "RYR2", "CASQ1", "CASQ2", "CALM1", "ORAI1", "STIM1", "CAMK2A", "SLC8A1"],
    },
    "B13": {
        "name": "Synaptic maintenance",
        "genes": ["SNAP25", "SYT1", "SYN1", "DLG4", "GRIA1", "GRIA2", "GRIN1", "RBFOX3", "SLC17A7", "GAD1"],
    },
    "B14": {
        "name": "Glial composition and activation",
        "genes": ["GFAP", "AQP4", "SLC1A2", "ALDH1L1", "AIF1", "C1QA", "C1QB", "TYROBP", "TREM2", "MBP", "MOG", "PLP1"],
    },
    "B15": {
        "name": "Circadian maintenance",
        "genes": ["ARNTL", "CLOCK", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "CIART"],
    },
    "B16": {
        "name": "Oxidative stress response",
        "genes": ["NFE2L2", "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "PRDX1", "TXN", "TXNRD1", "HMOX1", "NQO1", "GCLC"],
    },
}

COMPLEXES_10: Dict[str, List[str]] = {
    "CCT_TRiC": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "Proteasome_Core": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMA6", "PSMA7", "PSMB1", "PSMB2", "PSMB3", "PSMB4", "PSMB5", "PSMB6", "PSMB7"],
    "Proteasome_Regulatory": ["PSMC1", "PSMC2", "PSMC3", "PSMC4", "PSMC5", "PSMC6", "PSMD1", "PSMD2", "PSMD3", "PSMD4", "PSMD6", "PSMD7", "PSMD11", "PSMD12"],
    "Mito_Ribosome": ["MRPL1", "MRPL2", "MRPL3", "MRPL4", "MRPL10", "MRPL11", "MRPL12", "MRPL13", "MRPS2", "MRPS5", "MRPS6", "MRPS7", "MRPS10", "MRPS12"],
    "Complex_I": ["NDUFA1", "NDUFA2", "NDUFA4", "NDUFA6", "NDUFA9", "NDUFB3", "NDUFB5", "NDUFB8", "NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2"],
    "Complex_IV": ["COX4I1", "COX5A", "COX5B", "COX6A1", "COX6B1", "COX6C", "COX7A2", "COX7B", "COX7C", "COX8A"],
    "ATP_Synthase": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E", "ATP5MC1", "ATP5MC2", "ATP5PB", "ATP5PD", "ATP5PF", "ATP5PO", "ATP5A1", "ATP5B", "ATP5C1", "ATP5D", "ATP5E", "ATP5G1", "ATP5G2", "ATP5F1", "ATP5H", "ATP5J", "ATP5O"],
    "Cytosolic_Ribosome": ["RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL8", "RPL10", "RPL11", "RPS3", "RPS4X", "RPS6", "RPS8", "RPS11", "RPS14"],
    "Nuclear_Pore": ["NUP50", "NUP54", "NUP62", "NUP85", "NUP88", "NUP93", "NUP98", "NUP107", "NUP133", "NUP153", "NUP155", "NUP160", "NUP205", "TPR"],
    "Spliceosome": ["SF3B1", "SF3B2", "SF3B3", "SF3A1", "SNRNP70", "SNRNP200", "PRPF8", "PRPF19", "PRPF31", "U2AF1", "U2AF2", "SRSF1", "SRSF2", "DDX46"],
}

PAR1_TARGETS = [
    "LINC03112", "CD99", "XG", "SHOX", "CSF2RA", "IL3RA",
    "SLC25A6", "ASMTL", "P2RY8", "AKAP17A", "DHRSX",
]

# ---------------------------------------------------------------------------
# Strict RFC-8259 JSON & SHA-256
# ---------------------------------------------------------------------------
def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return round(v, 8)
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(text, encoding="utf-8")
    return sha256_file(path)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Evidence Scoring & bot_MISS Helpers (ENTER-SIS 4.4 / 110B-R1)
# ---------------------------------------------------------------------------
def compute_evidence_score(D: float, R: float, Q: float, C: float, S: float) -> float:
    return round(25.0 * (0.30 * D + 0.25 * R + 0.15 * Q + 0.15 * C + 0.15 * S), 4)


def score_to_grade(score: float, cap: Optional[str] = None) -> str:
    if score >= 80.0:
        g = "A"
    elif score >= 65.0:
        g = "B"
    elif score >= 45.0:
        g = "C"
    elif score >= 25.0:
        g = "D"
    else:
        g = "M"
    order = ["A", "B", "C", "D", "M"]
    if cap in order and order.index(g) < order.index(cap):
        return cap
    return g


def make_bot_miss(
    study_id: str,
    sentinel: str,
    reason: str,
    stage2_source: str,
    affected_claim: str = "",
) -> Dict[str, Any]:
    return {
        "study_id": study_id,
        "sentinel": sentinel,
        "reason": reason,
        "stage2_source": stage2_source,
        "affected_claim": affected_claim,
        "imputed_as_zero": False,
        "imputed_as_p_one": False,
    }


# ---------------------------------------------------------------------------
# enter-genomics Statistical Utilities
# ---------------------------------------------------------------------------
def benjamini_hochberg(pvals: List[Optional[float]]) -> List[Optional[float]]:
    n = len(pvals)
    valid = [(i, float(p)) for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: List[Optional[float]] = [None] * n
    if not valid:
        return out
    m = len(valid)
    valid.sort(key=lambda x: x[1])
    qvals = np.empty(m, dtype=np.float64)
    prev = 1.0
    for rank in range(m, 0, -1):
        idx, p = valid[rank - 1]
        q = min(prev, p * m / rank)
        qvals[rank - 1] = min(max(q, 0.0), 1.0)
        prev = qvals[rank - 1]
    for (idx, _), q in zip(valid, qvals):
        out[idx] = float(q)
    return out


def hedges_g(x1: np.ndarray, x0: np.ndarray) -> Tuple[float, float, float, float]:
    """Hedges' g (x1 - x0), Welch p-value, and 95% CI."""
    a = np.asarray(x1, dtype=np.float64)
    b = np.asarray(x0, dtype=np.float64)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return np.nan, np.nan, np.nan, np.nan
    m1, m0 = float(a.mean()), float(b.mean())
    v1, v0 = float(a.var(ddof=1)), float(b.var(ddof=1))
    sp = math.sqrt(max(((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2), 1e-12))
    df = n1 + n0 - 2
    J = 1.0 - 3.0 / max(4.0 * df - 1.0, 1.0)
    g = J * (m1 - m0) / sp
    se_g = math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return float(g), float(p), float(g - 1.96 * se_g), float(g + 1.96 * se_g)


def paired_dz(diff: np.ndarray) -> Tuple[float, float, float, float]:
    """Paired Cohen's d_z, paired t-test p-value, and 95% CI."""
    d = np.asarray(diff, dtype=np.float64)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 3:
        return np.nan, np.nan, np.nan, np.nan
    sd = float(d.std(ddof=1))
    if sd < 1e-12:
        return 0.0, 1.0, 0.0, 0.0
    dz = float(d.mean() / sd)
    _, p = stats.ttest_1samp(d, 0.0)
    se = math.sqrt(1.0 / n + (dz ** 2) / (2.0 * n))
    return dz, float(p), float(dz - 1.96 * se), float(dz + 1.96 * se)


def compute_module_scores(expr_df: pd.DataFrame, modules: Dict[str, List[str]]) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """
    Compute standardized z-score module activity (samples x modules) from gene x sample DataFrame.
    Returns (module_scores_df, gene_coverage_dict).
    Never imputes missing genes as zero.
    """
    idx_upper = pd.Index([str(g).upper() for g in expr_df.index])
    df = expr_df.copy()
    df.index = idx_upper
    if df.index.duplicated().any():
        df = df.groupby(level=0).mean()

    # Row-wise z-score across samples
    mu = df.mean(axis=1)
    sd = df.std(axis=1, ddof=1).replace(0, np.nan)
    zdf = df.sub(mu, axis=0).div(sd, axis=0)

    scores = {}
    cov = {}
    for mod, genes in modules.items():
        present = [g.upper() for g in genes if g.upper() in zdf.index]
        cov[mod] = len(present)
        if len(present) >= 2:
            scores[mod] = zdf.loc[present].mean(axis=0, skipna=True)
        elif len(present) == 1:
            scores[mod] = zdf.loc[present[0]]
        else:
            scores[mod] = pd.Series(np.nan, index=df.columns)
    return pd.DataFrame(scores), cov


def fisher_z_coordination(expr_sub: np.ndarray) -> float:
    """
    C_m = tanh(mean_{i<j} atanh(r_ij)) across genes (rows) over samples (cols).
    """
    if expr_sub.shape[0] < 2 or expr_sub.shape[1] < 4:
        return np.nan
    # Remove constant genes
    stds = np.nanstd(expr_sub, axis=1)
    ok = stds > 1e-10
    if ok.sum() < 2:
        return np.nan
    mat = expr_sub[ok]
    corr = np.corrcoef(mat)
    iu = np.triu_indices(corr.shape[0], k=1)
    r = corr[iu]
    r = r[np.isfinite(r)]
    if len(r) == 0:
        return np.nan
    r_clip = np.clip(r, -0.9999, 0.9999)
    return float(np.tanh(np.mean(np.arctanh(r_clip))))


def within_sample_dispersion(z_sub: np.ndarray) -> np.ndarray:
    """D_{sm} = SD_{g in m}(Z_{sg}) for each sample column."""
    if z_sub.shape[0] < 2:
        return np.full(z_sub.shape[1], np.nan)
    return np.nanstd(z_sub, axis=0, ddof=1)


# ---------------------------------------------------------------------------
# GEO Series Matrix Loader & Probe-to-Symbol Collapser
# ---------------------------------------------------------------------------
_GPL_MAPS_CACHE: Optional[Dict[str, Dict[str, str]]] = None


def load_gpl_probe_maps() -> Dict[str, Dict[str, str]]:
    global _GPL_MAPS_CACHE
    if _GPL_MAPS_CACHE is None:
        p = API_DIR / "gpl_probe_maps_110b.json.gz"
        if p.exists():
            with gzip.open(p, "rt", encoding="utf-8") as f:
                _GPL_MAPS_CACHE = json.load(f)
        else:
            _GPL_MAPS_CACHE = {}
        # Also merge 109C Entrez/GPL20880 probe map if available
        p109 = API_DIR / "probe_symbol_map_109c.json"
        if p109.exists():
            m109 = json.load(open(p109))
            if "GPL20880" not in _GPL_MAPS_CACHE:
                _GPL_MAPS_CACHE["GPL20880"] = {str(k): str(v).upper() for k, v in m109.items()}
    return _GPL_MAPS_CACHE


def parse_geo_series_matrix(gz_path: Path, load_expr: bool = True) -> Tuple[pd.DataFrame, Optional[pd.DataFrame], str]:
    """
    Parse a GEO series_matrix.txt.gz safely (tolerating trailing EOFError).
    Returns (sample_meta_df, expr_df_or_None, gpl_id).
    """
    meta_rows: Dict[str, List[str]] = {}
    chars_rows: List[List[str]] = []
    gpl_id = ""
    expr_header: List[str] = []
    expr_ids: List[str] = []
    expr_vals: List[List[float]] = []
    in_tbl = False

    try:
        with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if not in_tbl:
                    if line.startswith("!Series_platform_id"):
                        gpl_id = line.strip().split("\t", 1)[-1].strip('"').split()[0]
                    elif line.startswith("!Sample_geo_accession"):
                        meta_rows["gsm"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!Sample_title"):
                        meta_rows["title"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!Sample_source_name_ch1"):
                        meta_rows["source_ch1"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!Sample_source_name_ch2"):
                        meta_rows["source_ch2"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!Sample_characteristics_ch1"):
                        chars_rows.append([x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])
                    elif line.startswith("!Sample_characteristics_ch2"):
                        meta_rows["char_ch2"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!Sample_description"):
                        if "description" not in meta_rows:
                            meta_rows["description"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!series_matrix_table_begin"):
                        in_tbl = True
                        if not load_expr:
                            break
                else:
                    if line.startswith("!series_matrix_table_end"):
                        break
                    parts = line.rstrip("\r\n").split("\t")
                    if not expr_header:
                        expr_header = [x.strip('"') for x in parts[1:]]
                        continue
                    if len(parts) < 2:
                        continue
                    pid = parts[0].strip('"')
                    vals = []
                    for x in parts[1:]:
                        xs = x.strip('"')
                        if xs in ("", "null", "NA", "NaN"):
                            vals.append(np.nan)
                        else:
                            try:
                                vals.append(float(xs))
                            except ValueError:
                                vals.append(np.nan)
                    if len(vals) == len(expr_header):
                        expr_ids.append(pid)
                        expr_vals.append(vals)
    except EOFError:
        pass

    gsms = meta_rows.get("gsm", expr_header)
    n_s = len(gsms)
    records = []
    for i in range(n_s):
        rec: Dict[str, Any] = {"gsm": gsms[i]}
        for k, arr in meta_rows.items():
            if k != "gsm" and i < len(arr):
                rec[k] = arr[i]
        for ci, cr in enumerate(chars_rows):
            if i < len(cr) and cr[i]:
                if ":" in cr[i]:
                    ck, cv = cr[i].split(":", 1)
                    ck = ck.strip().lower()
                    if ck in rec:
                        ck = f"{ck}_{ci}"
                    rec[ck] = cv.strip()
                else:
                    rec[f"char_{ci}"] = cr[i].strip()
        records.append(rec)
    meta_df = pd.DataFrame(records)
    if not meta_df.empty:
        meta_df.index = meta_df["gsm"]

    expr_df = None
    if load_expr and expr_ids:
        expr_df = pd.DataFrame(np.asarray(expr_vals, dtype=np.float64), index=expr_ids, columns=expr_header)
    return meta_df, expr_df, gpl_id


def collapse_probes_to_genes(expr_df: pd.DataFrame, gpl_id: str, auto_log2: bool = True) -> pd.DataFrame:
    """Map probe IDs to uppercase HGNC gene symbols using GPL map and collapse duplicates by highest-variance probe."""
    gmaps = load_gpl_probe_maps()
    pmap = gmaps.get(gpl_id, {})
    df = expr_df.copy()
    if auto_log2:
        vmax = float(np.nanpercentile(df.values, 99)) if df.size > 0 else 0.0
        vmin = float(np.nanmin(df.values)) if df.size > 0 else 0.0
        if vmax > 50.0 and vmin >= 0.0:
            df = np.log2(df.clip(lower=0.0) + 1.0)
    if not pmap:
        return df
    mapped = pd.Series([pmap.get(str(p), "") for p in df.index], index=df.index)
    keep = mapped != ""
    if keep.sum() == 0:
        return df
    sub = df.loc[keep].copy()
    sub["_sym"] = mapped.loc[keep].values
    sub["_var"] = sub.drop(columns=["_sym"]).var(axis=1, skipna=True).fillna(0.0)
    sub = sub.sort_values("_var", ascending=False).drop_duplicates("_sym", keep="first")
    sub = sub.set_index("_sym").drop(columns=["_var"])
    return sub


def ols_with_covs(y: np.ndarray, X: pd.DataFrame, target_col: str) -> Dict[str, Any]:
    """OLS regression returning beta, se, t, p, r2, n for target_col."""
    df = X.copy()
    df["_y"] = y
    df = df.dropna()
    n = len(df)
    p_cols = X.shape[1]
    if n <= p_cols + 3:
        return {"beta": None, "se": None, "t": None, "p": None, "r2": None, "n": int(n)}
    yv = df["_y"].values.astype(np.float64)
    Xm = np.column_stack([np.ones(n), df.drop(columns=["_y"]).values.astype(np.float64)])
    col_names = ["intercept"] + list(X.columns)
    try:
        coef, _, _, _ = np.linalg.lstsq(Xm, yv, rcond=None)
        resid = yv - Xm @ coef
        dof = max(n - Xm.shape[1], 1)
        s2 = float(np.dot(resid, resid) / dof)
        cov = s2 * np.linalg.pinv(Xm.T @ Xm)
        se = np.sqrt(np.maximum(np.diag(cov), 1e-18))
        idx = col_names.index(target_col)
        b = float(coef[idx])
        s = float(se[idx])
        tval = b / s if s > 1e-12 else 0.0
        pval = float(2.0 * stats.t.sf(abs(tval), dof))
        ss_tot = float(np.sum((yv - yv.mean()) ** 2))
        r2 = float(1.0 - np.dot(resid, resid) / ss_tot) if ss_tot > 1e-12 else 0.0
        return {"beta": b, "se": s, "t": float(tval), "p": pval, "r2": r2, "n": int(n)}
    except Exception:
        return {"beta": None, "se": None, "t": None, "p": None, "r2": None, "n": int(n)}
