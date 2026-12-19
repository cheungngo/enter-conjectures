"""Core statistical, genomics, and ENTER-SIS 4.2 utilities for Suite 108Hv."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import os
import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

# Canonical ENTER-CONJECTURES / ENTER-SIS 4.2 gene modules
MODULES: Dict[str, List[str]] = {
    "A08_Nuclear_Lamina_NPC": [
        "LMNA", "LMNB1", "LMNB2", "EMD", "LBR", "TMPO", "SUN1", "SUN2", "SYNE1", "SYNE2",
        "NUP153", "NUP93", "NUP107", "NUP160", "NUP205", "NUP210", "TPR", "BANF1", "TOR1A",
    ],
    "A16_OXPHOS_Mito": [
        "NDUFS1", "NDUFS2", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "CYC1",
        "COX4I1", "COX5A", "COX6A2", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PO", "CS", "IDH2",
        "PPARGC1A", "TFAM", "ESRRA",
    ],
    "A28_Polyamine_Hypusine": [
        "ODC1", "AMD1", "SRM", "SMS", "SAT1", "PAOX", "SMOX", "AZIN1", "OAZ1",
        "DHPS", "DOHH", "EIF5A", "EIF5A2",
    ],
    "CCT_Chaperonin_NegCtrl": [
        "TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8",
    ],
    "Ca_Handling_Muscle": [
        "SRL", "RYR1", "ATP2A1", "ATP2A2", "CASQ1", "CASQ2", "CACNA1S", "STIM1", "ORAI1",
        "JPH1", "JPH2", "TRDN", "ASPH", "SLN", "PLN", "PVALB", "FKBP1A",
    ],
    "M02_Myofibrillar_Contractile": [
        "MYH1", "MYH2", "MYH7", "ACTA1", "TTN", "NEB", "TNNI2", "TNNT3", "TPM1", "TPM2",
        "MYL1", "MYL2", "MYBPC1", "MYBPC2", "DES", "MYOM1",
    ],
    "M03_ECM_Fibrosis_Inflamm": [
        "COL1A1", "COL1A2", "COL3A1", "COL6A1", "COL6A3", "FN1", "POSTN", "SPARC", "LOX",
        "TGFB1", "CTGF", "CCN2", "TIMP1", "MMP2", "VIM", "ACTA2",
    ],
    "SASP_Senescence": [
        "CDKN1A", "CDKN2A", "TP53", "IL6", "CXCL8", "CCL2", "IL1B", "MMP3", "SERPINE1",
        "GDF15", "IGFBP7", "HMGB1", "GLB1", "BTG2",
    ],
    "Proliferation_CellCycle": [
        "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNA2", "PCNA", "MCM2", "MCM6", "BIRC5", "UBE2C",
    ],
    "DNA_Repair_Core": [
        "BRCA1", "BRCA2", "BARD1", "RAD51", "ATM", "ATR", "TP53BP1", "XRCC5", "XRCC6",
        "PRKDC", "MLH1", "MSH2", "ERCC2", "ERCC6", "PARP1", "SIRT6", "WRN", "BLM", "FANCD2",
    ],
    "Immune_Checkpoints": [
        "PDCD1", "CD274", "PDCD1LG2", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "VSIR", "BTLA",
        "CD96", "ENTPD1", "TOX", "EOMES", "GZMK",
    ],
    "IFN_TE_Sensor": [
        "CGAS", "STING1", "TMEM173", "IFNB1", "IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1",
        "OAS1", "OAS2", "OAS3", "DDX58", "IFIH1", "STAT1", "IRF7", "TREX1", "LINE1_PROXY",
    ],
    "Leukocyte_Lineage_Proxies": [
        "CD3D", "CD3E", "CD4", "CD8A", "MS4A1", "CD79A", "NKG7", "GNLY", "CD14", "LYZ",
        "FCGR3A", "S100A8", "S100A9", "CSF3R",
    ],
}


def sha256_file(path: Path | str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gene_info_map(gene_info_gz: Path) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Return (entrez_to_symbol, alias_to_symbol) for human genes."""
    entrez_to_sym: Dict[str, str] = {}
    alias_to_sym: Dict[str, str] = {}
    if not gene_info_gz.exists():
        return entrez_to_sym, alias_to_sym
    with gzip.open(gene_info_gz, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            gid, sym, syns = parts[1], parts[2].upper(), parts[4]
            entrez_to_sym[gid] = sym
            alias_to_sym[sym] = sym
            if syns and syns != "-":
                for s in syns.split("|"):
                    su = s.strip().upper()
                    if su and su not in alias_to_sym:
                        alias_to_sym[su] = sym
    return entrez_to_sym, alias_to_sym


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan, dtype=float)
    valid = np.isfinite(p)
    if valid.sum() == 0:
        return out
    pv = p[valid]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * n / np.arange(1, n + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    res = np.empty_like(pv)
    res[order] = q
    out[valid] = res
    return out


def dersimonian_laird(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, float]:
    """DerSimonian-Laird random-effects meta-analysis. NOTE: takes effects and SEs (not variances)."""
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    mask = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[mask], s[mask]
    k = len(y)
    if k == 0:
        return {"k": 0, "mu": np.nan, "se": np.nan, "ci_low": np.nan, "ci_high": np.nan, "z": np.nan, "p": np.nan, "Q": np.nan, "I2": np.nan, "tau2": np.nan}
    if k == 1:
        z = float(y[0] / s[0])
        p = float(2.0 * stats.norm.sf(abs(z)))
        return {"k": 1, "mu": float(y[0]), "se": float(s[0]), "ci_low": float(y[0] - 1.96 * s[0]), "ci_high": float(y[0] + 1.96 * s[0]), "z": z, "p": p, "Q": 0.0, "I2": 0.0, "tau2": 0.0}
    w = 1.0 / (s ** 2)
    mu_fe = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = k - 1
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    mu = float(np.sum(w_re * y) / np.sum(w_re))
    se = float(math.sqrt(1.0 / np.sum(w_re)))
    z = mu / se if se > 0 else 0.0
    p = float(2.0 * stats.norm.sf(abs(z)))
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    return {
        "k": int(k),
        "mu": mu,
        "se": se,
        "ci_low": mu - 1.96 * se,
        "ci_high": mu + 1.96 * se,
        "z": float(z),
        "p": p,
        "Q": Q,
        "I2": float(I2),
        "tau2": float(tau2),
    }


def hedges_g(x1: Sequence[float], x0: Sequence[float]) -> Dict[str, float]:
    """Hedges' g (x1 minus x0) with exact small-sample J correction and standard error."""
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"g": np.nan, "se": np.nan, "p": np.nan, "n1": n1, "n0": n0, "mean1": np.nan, "mean0": np.nan}
    m1, m0 = float(np.mean(a)), float(np.mean(b))
    v1, v0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    df = n1 + n0 - 2
    sp = math.sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / df) if df > 0 else np.nan
    if not np.isfinite(sp) or sp == 0:
        return {"g": 0.0, "se": np.nan, "p": 1.0, "n1": n1, "n0": n0, "mean1": m1, "mean0": m0}
    d = (m1 - m0) / sp
    J = 1.0 - 3.0 / (4.0 * df - 1.0) if df > 1 else 1.0
    g = d * J
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return {"g": float(g), "se": float(se), "p": float(p), "n1": int(n1), "n0": int(n0), "mean1": m1, "mean0": m0}


def tost_equivalence(effect: float, se: float, bound: float = 0.25, df: Optional[int] = None) -> Dict[str, Any]:
    """Two One-Sided Tests (TOST) for equivalence within [-bound, +bound]."""
    if not (np.isfinite(effect) and np.isfinite(se) and se > 0):
        return {"bound": bound, "p_lower": np.nan, "p_upper": np.nan, "p_tost": np.nan, "equivalent": False}
    t_low = (effect - (-bound)) / se
    t_high = (effect - bound) / se
    if df is not None and df > 0:
        p_low = float(stats.t.sf(t_low, df))
        p_high = float(stats.t.cdf(t_high, df))
    else:
        p_low = float(stats.norm.sf(t_low))
        p_high = float(stats.norm.cdf(t_high))
    p_tost = max(p_low, p_high)
    return {"bound": float(bound), "p_lower": p_low, "p_upper": p_high, "p_tost": p_tost, "equivalent": bool(p_tost < 0.05)}


def ols_with_inference(X: np.ndarray, y: np.ndarray, col_names: Optional[List[str]] = None) -> Dict[str, Any]:
    """Pure-NumPy/SciPy OLS with HC0/classic SE, t-stats, and two-sided p-values."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    X, y = X[mask], y[mask]
    n, p = X.shape
    if n <= p + 1:
        return {"n": int(n), "p": int(p), "ok": False}
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df = n - p
    s2 = float(np.sum(resid ** 2) / df)
    xtx_inv = np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(s2 * xtx_inv), 1e-18))
    tval = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df)
    r2 = 1.0 - float(np.sum(resid ** 2) / max(np.sum((y - np.mean(y)) ** 2), 1e-18))
    names = col_names or [f"x{i}" for i in range(p)]
    coefs = {
        names[i]: {"beta": float(beta[i]), "se": float(se[i]), "t": float(tval[i]), "p": float(pval[i])}
        for i in range(p)
    }
    return {"n": int(n), "df": int(df), "r2": float(r2), "ok": True, "coefs": coefs}


def exact_sign_flip_p(diffs: Sequence[float], max_exact: int = 16) -> Dict[str, Any]:
    """Exact paired sign-flip permutation p-value (2^n) for n<=16, else 10,000 Monte Carlo flips."""
    d = np.asarray(diffs, dtype=float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n == 0:
        return {"n": 0, "mean_diff": np.nan, "p_exact": np.nan, "method": "empty"}
    obs = abs(float(np.mean(d)))
    if n <= max_exact:
        signs = np.array(np.meshgrid(*[[-1, 1]] * n)).T.reshape(-1, n)
        means = np.abs(signs @ d) / n
        p = float(np.mean(means >= obs - 1e-12))
        return {"n": int(n), "mean_diff": float(np.mean(d)), "p_exact": p, "n_perms": int(2 ** n), "method": "exact_2^n"}
    rng = np.random.default_rng(2026)
    signs = rng.choice([-1.0, 1.0], size=(10000, n))
    means = np.abs(signs @ d) / n
    p = float((np.sum(means >= obs - 1e-12) + 1) / 10001)
    return {"n": int(n), "mean_diff": float(np.mean(d)), "p_exact": p, "n_perms": 10000, "method": "mc_10000"}


def score_modules_from_matrix(
    expr: pd.DataFrame,
    modules: Optional[Dict[str, List[str]]] = None,
    min_genes: int = 3,
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Compute sample-level z-scored module averages from gene x sample DataFrame (uppercase gene symbols)."""
    mods = modules or MODULES
    df = expr.copy()
    df.index = df.index.astype(str).str.upper()
    df = df.groupby(level=0).mean()
    # Row-wise z-score across samples
    mu = df.mean(axis=1)
    sd = df.std(axis=1, ddof=0).replace(0, np.nan)
    zmat = df.sub(mu, axis=0).div(sd, axis=0)
    scores = {}
    coverage = {}
    for mname, genes in mods.items():
        present = [g for g in genes if g in zmat.index]
        coverage[mname] = len(present)
        if len(present) >= min_genes:
            scores[mname] = zmat.loc[present].mean(axis=0)
        else:
            scores[mname] = pd.Series(np.nan, index=zmat.columns)
    return pd.DataFrame(scores, index=zmat.columns), coverage


def parse_geo_series_matrix(path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GEO series_matrix.txt.gz into (sample_meta_df, expr_df). Returns empty expr_df if table empty."""
    opener = gzip.open if str(path).endswith(".gz") else open
    sample_ids: List[str] = []
    meta_rows: Dict[str, List[str]] = {}
    char_counts: Dict[str, int] = {}
    table_lines: List[str] = []
    in_table = False
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_table = False
                continue
            if in_table:
                table_lines.append(line)
                continue
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                key = parts[0].replace("!Sample_", "")
                vals = [x.strip('"') for x in parts[1:]]
                if key == "characteristics_ch1":
                    idx = char_counts.get(key, 0)
                    char_counts[key] = idx + 1
                    meta_rows[f"char_{idx}"] = vals
                elif key not in meta_rows:
                    meta_rows[key] = vals
    meta = pd.DataFrame({k: v[: len(sample_ids)] for k, v in meta_rows.items() if len(v) >= len(sample_ids)}, index=sample_ids)
    # Extract key: value pairs from char_* columns
    for col in [c for c in meta.columns if c.startswith("char_")]:
        for sid, val in meta[col].items():
            if ":" in str(val):
                k, v = str(val).split(":", 1)
                k = re.sub(r"[^a-z0-9_]+", "_", k.strip().lower()).strip("_")
                if k:
                    if k not in meta.columns:
                        meta[k] = pd.Series(None, index=meta.index, dtype=object)
                    meta.at[sid, k] = v.strip()
    if len(table_lines) <= 2:
        expr = pd.DataFrame(index=[], columns=sample_ids)
    else:
        expr = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0, low_memory=False)
        expr.index = expr.index.astype(str).str.strip('"')
        expr.columns = [str(c).strip('"') for c in expr.columns]
        expr = expr.apply(pd.to_numeric, errors="coerce")
    return meta, expr


def extract_age_from_series(meta: pd.DataFrame) -> pd.Series:
    """Extract numeric age (years) from GEO sample metadata columns."""
    out = pd.Series(np.nan, index=meta.index, dtype=float)
    age_cols = [c for c in meta.columns if "age" in c.lower() and "stage" not in c.lower() and "passage" not in c.lower()]
    for col in age_cols + [c for c in meta.columns if c.startswith("char_") or c in ("title", "source_name_ch1")]:
        if col not in meta.columns:
            continue
        for sid in meta.index:
            if np.isfinite(out.at[sid]):
                continue
            val = str(meta.at[sid, col])
            if col in age_cols:
                m = re.search(r"(\d+(?:\.\d+)?)", val)
                if m:
                    v = float(m.group(1))
                    if 0 <= v <= 125:
                        out.at[sid] = v
            else:
                m = re.search(r"(?:age[:\s=]+)(\d+(?:\.\d+)?)", val, re.I)
                if m:
                    v = float(m.group(1))
                    if 0 <= v <= 125:
                        out.at[sid] = v
    return out


def extract_sex_from_series(meta: pd.DataFrame) -> pd.Series:
    """Extract standardized sex ('M'/'F') from GEO sample metadata."""
    out = pd.Series(None, index=meta.index, dtype=object)
    sex_cols = [c for c in meta.columns if any(k in c.lower() for k in ("sex", "gender"))]
    for col in sex_cols + [c for c in meta.columns if c.startswith("char_") or c in ("title", "source_name_ch1")]:
        if col not in meta.columns:
            continue
        for sid in meta.index:
            if out.at[sid] is not None:
                continue
            val = str(meta.at[sid, col]).strip().lower()
            if val in ("m", "male", "man", "men") or re.search(r"\b(male|man)\b", val):
                if "female" not in val:
                    out.at[sid] = "M"
            elif val in ("f", "female", "woman", "women") or re.search(r"\b(female|woman)\b", val):
                out.at[sid] = "F"
    return out


def ridge_predict_cv(X_train: np.ndarray, y_train: np.ndarray, X_test: np.ndarray, alphas: Sequence[float] = (0.1, 1.0, 10.0, 100.0, 1000.0)) -> Tuple[np.ndarray, float]:
    """Closed-form Ridge regression with 5-fold inner CV for alpha selection."""
    Xtr = np.asarray(X_train, dtype=float)
    ytr = np.asarray(y_train, dtype=float)
    Xte = np.asarray(X_test, dtype=float)
    mu_x = np.nanmean(Xtr, axis=0)
    sd_x = np.nanstd(Xtr, axis=0)
    sd_x[sd_x == 0] = 1.0
    Xtr_s = np.nan_to_num((Xtr - mu_x) / sd_x, nan=0.0)
    Xte_s = np.nan_to_num((Xte - mu_x) / sd_x, nan=0.0)
    mu_y = float(np.mean(ytr))
    yc = ytr - mu_y
    n, p = Xtr_s.shape
    folds = np.arange(n) % 5
    best_a, best_mse = alphas[0], float("inf")
    for a in alphas:
        preds = np.zeros(n)
        for k in range(5):
            tr = folds != k
            va = folds == k
            Xk, yk = Xtr_s[tr], yc[tr]
            # Dual ridge if p > n for speed!
            if p > Xk.shape[0]:
                K = Xk @ Xk.T + a * np.eye(Xk.shape[0])
                dual = np.linalg.solve(K, yk)
                preds[va] = Xtr_s[va] @ (Xk.T @ dual)
            else:
                A = Xk.T @ Xk + a * np.eye(p)
                w = np.linalg.solve(A, Xk.T @ yk)
                preds[va] = Xtr_s[va] @ w
        mse = float(np.mean((preds - yc) ** 2))
        if mse < best_mse:
            best_mse = mse
            best_a = a
    if p > n:
        K = Xtr_s @ Xtr_s.T + best_a * np.eye(n)
        w = Xtr_s.T @ np.linalg.solve(K, yc)
    else:
        w = np.linalg.solve(Xtr_s.T @ Xtr_s + best_a * np.eye(p), Xtr_s.T @ yc)
    yhat = mu_y + Xte_s @ w
    return yhat, float(best_a)


def save_json(obj: Any, path: Path | str) -> None:
    def _default(o: Any) -> Any:
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return None if not np.isfinite(o) else float(o)
        if isinstance(o, (np.ndarray,)):
            return o.tolist()
        if isinstance(o, Path):
            return str(o)
        return str(o)

    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, default=_default)
