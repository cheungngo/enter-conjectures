"""Core ENTER-SIS 4.4 (110A-R2) governance, enter-genomics statistics, biophysical calculators & IO helpers."""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

WORK_DIR = Path(__file__).resolve().parent.parent
CACHE_DIR = WORK_DIR / "public_cache"
RAW_GEO = CACHE_DIR / "raw" / "GEO"
RAW_GTEX = CACHE_DIR / "raw" / "GTEx"
RAW_OPENNEURO = CACHE_DIR / "raw" / "OpenNeuro" / "ds003768"
API_DIR = CACHE_DIR / "api_cache"
REG_DIR = CACHE_DIR / "registry"

RES_DIR = WORK_DIR / "results" / "110A"
TABLES_DIR = RES_DIR / "tables"
FIG_DIR = RES_DIR / "figures"
JSON_DIR = RES_DIR / "study_json"

for _d in (TABLES_DIR, FIG_DIR, JSON_DIR):
    _d.mkdir(parents=True, exist_ok=True)

GOVERNANCE_110A: dict[str, Any] = {
    "PROGRAMME": "EC-2026",
    "SUITE": "110A",
    "REVISION": "110A-R2",
    "VERSION": "1.0.0",
    "GOVERNANCE_SPEC": "ENTER-SIS 4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "SILENT_IMPUTATION": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "BH_FDR": 0.05,
    "FIVE_DIM_ADJUDICATION": True,
    "EVIDENCE_DEPENDENCY_GRAPH": True,
    "STRICT_RFC8259_JSON": True,
    "SHA256_MANIFEST": True,
}


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if math.isnan(val) or math.isinf(val):
            return None
        return round(val, 6)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def write_strict_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(data)
    path.write_text(json.dumps(clean, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def make_bot_miss(
    study_id: str,
    code: str,
    reason: str,
    stage2_source: str,
) -> dict[str, Any]:
    return {
        "study_id": study_id,
        "status": "bot_MISS",
        "code": code,
        "reason": reason,
        "stage2_source": stage2_source,
        "imputed_as_zero": False,
        "biological_absence_inferred": False,
        "eligible_for_primary_inference": False,
    }


def bh_fdr(pvals: np.ndarray | list[float]) -> np.ndarray:
    arr = np.asarray(pvals, dtype=float)
    n = len(arr)
    if n == 0:
        return arr
    out = np.full(n, np.nan)
    valid = np.isfinite(arr)
    pv = np.clip(arr[valid], 0.0, 1.0)
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    q_orig = np.empty(m)
    q_orig[order] = q
    out[valid] = q_orig
    return out


def hedges_g_ci(x1: np.ndarray, x0: np.ndarray) -> dict[str, Any]:
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"n1": n1, "n0": n0, "mean1": float(np.mean(a)) if n1 else None, "mean0": float(np.mean(b)) if n0 else None,
                "g": None, "se": None, "ci_lo": None, "ci_hi": None, "p_welch": None, "p_mwu": None}
    m1, m0 = float(np.mean(a)), float(np.mean(b))
    s1, s0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    df = n1 + n0 - 2
    sp = math.sqrt(max(((n1 - 1) * s1 + (n0 - 1) * s0) / max(df, 1), 1e-12))
    d = (m1 - m0) / sp
    J = 1.0 - 3.0 / max(4 * df - 1, 1)
    g = J * d
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    _, pw = stats.ttest_ind(a, b, equal_var=False)
    try:
        _, pm = stats.mannwhitneyu(a, b, alternative="two-sided")
    except Exception:
        pm = np.nan
    return {
        "n1": n1, "n0": n0, "mean1": m1, "mean0": m0,
        "g": g, "se": se, "ci_lo": g - 1.96 * se, "ci_hi": g + 1.96 * se,
        "p_welch": float(pw) if np.isfinite(pw) else None,
        "p_mwu": float(pm) if np.isfinite(pm) else None,
    }


def tau_specificity(vals: np.ndarray) -> float | None:
    arr = np.asarray(vals, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) < 2 or np.max(arr) <= 0:
        return None
    x = np.log2(np.maximum(arr, 0.0) + 1.0)
    mx = float(np.max(x))
    if mx <= 0:
        return None
    return float(np.sum(1.0 - x / mx) / (len(x) - 1))


def wakefield_abf_coloc(
    beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray,
    w1: float = 0.15, w2: float = 0.15,
    p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5,
) -> dict[str, float]:
    """Pure-Python Wakefield ABF colocalization (enter-coloc compatible)."""
    def log_abf(b: np.ndarray, s: np.ndarray, w: float) -> np.ndarray:
        v = np.maximum(s ** 2, 1e-12)
        r = (w ** 2) / (w ** 2 + v)
        z = b / np.sqrt(v)
        return 0.5 * (np.log(1.0 - r) + r * (z ** 2))

    def logsumexp(x: np.ndarray) -> float:
        m = float(np.max(x))
        return m + math.log(float(np.sum(np.exp(x - m))))

    l1 = log_abf(beta1, se1, w1)
    l2 = log_abf(beta2, se2, w2)
    lsum = l1 + l2
    lH0 = 0.0
    lH1 = math.log(p1) + logsumexp(l1)
    lH2 = math.log(p2) + logsumexp(l2)
    # H3: distinct causal variants
    lH3 = math.log(p1) + math.log(p2) + logsumexp(l1) + logsumexp(l2)
    lH4 = math.log(p12) + logsumexp(lsum)
    all_l = np.array([lH0, lH1, lH2, lH3, lH4])
    denom = logsumexp(all_l)
    pp = np.exp(all_l - denom)
    return {"PP.H0": float(pp[0]), "PP.H1": float(pp[1]), "PP.H2": float(pp[2]), "PP.H3": float(pp[3]), "PP.H4": float(pp[4])}


# Biophysical sequence calculator (enter-genomics protein profiling)
AA_MW = {
    "A": 89.09, "R": 174.20, "N": 132.12, "D": 133.10, "C": 121.16, "E": 147.13, "Q": 146.15,
    "G": 75.07, "H": 155.16, "I": 131.17, "L": 131.17, "K": 146.19, "M": 149.21, "F": 165.19,
    "P": 115.13, "S": 105.09, "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15,
}
KD_HYDRO = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "E": -3.5, "Q": -3.5, "G": -0.4,
    "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
    "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}


def protein_biophysics(seq: str) -> dict[str, Any]:
    s = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", seq.upper())
    n = len(s)
    if n == 0:
        return {"length": 0, "mw_kda": None, "gravy": None, "pi": None, "n_cys": 0, "net_charge_pH74": None}
    mw = (sum(AA_MW[a] for a in s) - 18.015 * (n - 1)) / 1000.0
    gravy = sum(KD_HYDRO[a] for a in s) / n
    # Isoelectric point via bisection
    pka = {"C_term": 3.55, "N_term": 7.5, "D": 4.05, "E": 4.45, "C": 9.0, "Y": 10.0, "H": 5.98, "K": 10.0, "R": 12.0}
    counts = {k: s.count(k) for k in ("D", "E", "C", "Y", "H", "K", "R")}

    def charge(ph: float) -> float:
        pos = 1.0 / (1.0 + 10 ** (ph - pka["N_term"]))
        for aa in ("K", "R", "H"):
            pos += counts[aa] / (1.0 + 10 ** (ph - pka[aa]))
        neg = 1.0 / (1.0 + 10 ** (pka["C_term"] - ph))
        for aa in ("D", "E", "C", "Y"):
            neg += counts[aa] / (1.0 + 10 ** (pka[aa] - ph))
        return pos - neg

    lo, hi = 1.0, 14.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if charge(mid) > 0:
            lo = mid
        else:
            hi = mid
    pi = 0.5 * (lo + hi)
    return {
        "length": n,
        "mw_kda": round(mw, 3),
        "gravy": round(gravy, 4),
        "pi": round(pi, 3),
        "n_cys": counts["C"],
        "net_charge_pH74": round(charge(7.4), 3),
    }


def read_gtex_median_gct(path: Path) -> pd.DataFrame:
    """Safely read GTEx v8 or v10 median TPM GCT.gz."""
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        _ = f.readline()
        _ = f.readline()
        df = pd.read_csv(f, sep="\t")
    df["ensg_base"] = df["Name"].astype(str).str.split(".").str[0]
    return df


def parse_series_matrix_meta(path: Path) -> dict[str, Any]:
    """Parse GEO series_matrix.txt.gz sample headers safely."""
    meta: dict[str, list[str]] = {}
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    break
                if line.startswith("!Sample_"):
                    parts = line.rstrip("\r\n").split("\t")
                    key = parts[0].lstrip("!")
                    vals = [p.strip('"') for p in parts[1:]]
                    if key in meta:
                        key = f"{key}_{len(meta)}"
                    meta[key] = vals
    except EOFError:
        pass
    return meta
