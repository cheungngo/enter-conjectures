"""Core governance, locked C01-C24 modules, enter-genomics statistics & GEO/TCGA loaders for Suite 109C."""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

def _discover_work_dir() -> Path:
    env_base = os.environ.get("EC109C_BASE")
    if env_base:
        return Path(env_base).resolve()
    cand = Path(__file__).resolve().parents[3]
    if (cand / "results" / "109C").exists() or (cand / "pyproject.toml").exists():
        return cand
    return Path.cwd().resolve()


WORK_DIR = _discover_work_dir()
CACHE_DIR = WORK_DIR / "public_cache"
API_CACHE_DIR = CACHE_DIR / "api_cache"
METH_SLICE_DIR = CACHE_DIR / "methylation_slices"
RES_DIR = WORK_DIR / "results" / "109C"
TABLES_DIR = RES_DIR / "tables"
FIG_DIR = RES_DIR / "figures"
JSON_DIR = RES_DIR / "study_json"


def ensure_output_dirs() -> None:
    for _d in (TABLES_DIR, FIG_DIR, JSON_DIR):
        _d.mkdir(parents=True, exist_ok=True)

GOVERNANCE_109C: dict[str, Any] = {
    "PROGRAMME": "EC-2026",
    "SUITE": "109C",
    "VERSION": "1.0.0",
    "GOVERNANCE_SPEC": "ENTER-SIS 4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "REQUEST_ONLY_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "SILENT_IMPUTATION": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "SPECIES_LEVEL_INFERENCE": True,
    "PAIRED_DESIGN_WHEN_AVAILABLE": True,
    "CELL_LEVEL_PSEUDOREPLICATION": False,
    "BH_FDR": 0.05,
    "BOOTSTRAP_ITERATIONS": 2000,
    "PERMUTATION_ITERATIONS": 2000,
    "NESTED_CV": True,
    "TRAINING_ONLY_SCALING": True,
    "EXTERNAL_VALIDATION": True,
    "EQUIVALENCE_TESTING": True,
    "COHORT_OVERLAP_AUDIT": True,
    "NEGATIVE_CONTROLS": True,
    "MECHANISTIC_CEILING_ENFORCED": True,
    "OBSERVATIONAL_HOST_SCOPE": True,
    "STRICT_RFC8259_JSON": True,
    "SHA256_MANIFEST": True,
    "PRESERVE_PRIOR_STUDIES": True,
}

# Locked versioned 24 standardized molecular modules (C01-C24)
MODULES_C01_C24: dict[str, dict[str, Any]] = {
    "C01": {"name": "Base_Excision_Repair", "genes": ["OGG1", "APEX1", "XRCC1", "POLB"]},
    "C02": {"name": "Homologous_Recombination", "genes": ["BRCA1", "BRCA2", "RAD51", "PALB2", "BARD1"]},
    "C03": {"name": "DNA_Replication", "genes": ["MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "PCNA", "POLD1"]},
    "C04": {"name": "Mismatch_Repair", "genes": ["MLH1", "MSH2", "MSH6", "PMS2"]},
    "C05": {"name": "DNA_Damage_Signaling", "genes": ["ATM", "ATR", "CHEK1", "CHEK2"]},
    "C06": {"name": "Nuclear_Lamina", "genes": ["LMNA", "LMNB1", "LMNB2", "EMD"]},
    "C07": {"name": "Nuclear_Pore", "genes": ["NUP93", "NUP107", "NUP153"]},
    "C08": {"name": "Telomere_Maintenance", "genes": ["TERF1", "TERF2", "POT1", "TINF2"]},
    "C09": {"name": "Mito_RNA_Maintenance", "genes": ["LRPPRC", "SLIRP", "TFAM", "POLRMT"]},
    "C10": {"name": "OXPHOS", "genes": ["NDUFS1", "SDHA", "UQCRC1", "COX5A", "NDUFV1", "SDHB", "UQCRC2", "COX4I1", "ATP5F1A"]},
    "C11": {"name": "NAD_Biosynthesis", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NADSYN1"]},
    "C12": {"name": "NAD_Consumption", "genes": ["PARP1", "PARP2", "CD38"]},
    "C13": {"name": "Sirtuins", "genes": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"]},
    "C14": {"name": "Polyamine_Synthesis", "genes": ["ODC1", "SRM", "SMS", "AMD1"]},
    "C15": {"name": "Polyamine_Catabolism", "genes": ["SAT1", "SMOX", "PAOX"]},
    "C16": {"name": "Hypusination", "genes": ["DHPS", "DOHH", "EIF5A"]},
    "C17": {"name": "Autophagy_Transcription", "genes": ["ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1"]},
    "C18": {"name": "Chaperonin_CCT", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]},
    "C19": {"name": "Proteasome", "genes": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMB1", "PSMB5", "PSMB6", "PSMB7"]},
    "C20": {"name": "Calcium_Handling", "genes": ["SRL", "RYR1", "ATP2A1", "ATP2A2", "CASQ1", "CASQ2", "CACNA1S", "STIM1", "ORAI1"]},
    "C21": {"name": "Cellular_Senescence", "genes": ["CDKN1A", "CDKN2A", "GLB1", "IL6", "GDF15", "SERPINE1"]},
    "C22": {"name": "Proliferation_Control", "genes": ["MKI67", "TOP2A", "CDK1", "CCNB1"]},
    "C23": {"name": "Glutathione_Metabolism", "genes": ["GCLC", "GCLM", "GSS", "GSR"]},
    "C24": {"name": "Extracellular_Matrix", "genes": ["COL1A1", "COL1A2", "COL3A1", "DCN"]},
}

MODULES_SHA256 = hashlib.sha256(
    json.dumps(MODULES_C01_C24, sort_keys=True, allow_nan=False).encode("utf-8")
).hexdigest()


def sanitize_rfc8259(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return round(v, 6)
    return obj


def write_strict_json(path: Path, payload: dict[str, Any]) -> None:
    clean = sanitize_rfc8259(payload)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(clean, f, indent=2, allow_nan=False)


def bot_miss_record(study_id: str, code: str, reason: str, stage2_source: str) -> dict[str, Any]:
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


def hedges_g(x1: np.ndarray, x0: np.ndarray) -> dict[str, Any]:
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"n1": n1, "n0": n0, "g": None, "se": None, "ci_lo": None, "ci_hi": None, "p_welch": None, "p_mwu": None}
    m1, m0 = float(np.mean(a)), float(np.mean(b))
    v1, v0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    df = n1 + n0 - 2
    sp = math.sqrt(max(((n1 - 1) * v1 + (n0 - 1) * v0) / max(df, 1), 1e-12))
    j = 1.0 - 3.0 / max(4.0 * df - 1.0, 1.0)
    g = j * (m1 - m0) / sp
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    _, pw = stats.ttest_ind(a, b, equal_var=False)
    try:
        _, pm = stats.mannwhitneyu(a, b, alternative="two-sided")
    except Exception:
        pm = float("nan")
    return {
        "n1": n1, "n0": n0, "mean1": m1, "mean0": m0,
        "g": g, "se": se, "ci_lo": g - 1.96 * se, "ci_hi": g + 1.96 * se,
        "p_welch": float(pw), "p_mwu": float(pm),
    }


def spearman_ci(x: np.ndarray, y: np.ndarray) -> dict[str, Any]:
    a = np.asarray(x, dtype=float)
    b = np.asarray(y, dtype=float)
    m = np.isfinite(a) & np.isfinite(b)
    a, b = a[m], b[m]
    n = len(a)
    if n < 4 or np.std(a) == 0 or np.std(b) == 0:
        return {"n": n, "rho": None, "ci_lo": None, "ci_hi": None, "p": None}
    rho, p = stats.spearmanr(a, b)
    r_clip = float(np.clip(rho, -0.999999, 0.999999))
    z = np.arctanh(r_clip)
    se = 1.0 / math.sqrt(max(n - 3, 1))
    return {
        "n": n, "rho": float(rho),
        "ci_lo": float(np.tanh(z - 1.96 * se)),
        "ci_hi": float(np.tanh(z + 1.96 * se)),
        "p": float(p),
    }


def ols_hc3(y: np.ndarray, X: np.ndarray, names: list[str]) -> dict[str, Any]:
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    m = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y, X = y[m], X[m]
    n, k = X.shape
    if n <= k + 2:
        return {"n": n, "r2": None, "coefs": {}}
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - float(np.sum(resid ** 2)) / max(ss_tot, 1e-12)
    XtX_inv = np.linalg.pinv(X.T @ X)
    H_diag = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    scale = (resid / np.clip(1.0 - H_diag, 1e-4, None)) ** 2
    cov = XtX_inv @ (X.T * scale) @ X @ XtX_inv
    se = np.sqrt(np.clip(np.diag(cov), 1e-12, None))
    t_vals = beta / se
    p_vals = 2.0 * stats.t.sf(np.abs(t_vals), df=max(n - k, 1))
    coefs = {}
    for i, nm in enumerate(names):
        coefs[nm] = {
            "beta": float(beta[i]), "se_hc3": float(se[i]),
            "ci_lo": float(beta[i] - 1.96 * se[i]), "ci_hi": float(beta[i] + 1.96 * se[i]),
            "t": float(t_vals[i]), "p": float(p_vals[i]),
        }
    return {"n": n, "r2": float(r2), "coefs": coefs, "resid": resid}


def bh_fdr(pvals: list[float | None]) -> list[float | None]:
    idx = [i for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: list[float | None] = [None] * len(pvals)
    if not idx:
        return out
    arr = np.array([pvals[i] for i in idx], dtype=float)
    m = len(arr)
    order = np.argsort(arr)
    ranked = arr[order]
    adj = np.empty(m, dtype=float)
    prev = 1.0
    for r in range(m - 1, -1, -1):
        val = min(prev, ranked[r] * m / (r + 1))
        adj[r] = min(val, 1.0)
        prev = adj[r]
    for pos, orig in enumerate(order):
        out[idx[orig]] = float(adj[pos])
    return out


def dersimonian_laird(effects: list[float], ses: list[float]) -> dict[str, Any]:
    pairs = [(e, s) for e, s in zip(effects, ses) if e is not None and s is not None and np.isfinite(e) and np.isfinite(s) and s > 0]
    k = len(pairs)
    if k == 0:
        return {"k": 0, "theta": None, "se": None, "ci_lo": None, "ci_hi": None, "z": None, "p": None, "Q": None, "I2": None, "tau2": None}
    y = np.array([p[0] for p in pairs], dtype=float)
    v = np.array([p[1] ** 2 for p in pairs], dtype=float)
    if k == 1:
        se = math.sqrt(v[0])
        z = y[0] / se
        return {"k": 1, "theta": float(y[0]), "se": se, "ci_lo": float(y[0] - 1.96 * se), "ci_hi": float(y[0] + 1.96 * se), "z": float(z), "p": float(2 * stats.norm.sf(abs(z))), "Q": 0.0, "I2": 0.0, "tau2": 0.0}
    w = 1.0 / v
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    c = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - (k - 1)) / max(c, 1e-12))
    I2 = max(0.0, 100.0 * (Q - (k - 1)) / max(Q, 1e-12)) if Q > 0 else 0.0
    w_re = 1.0 / (v + tau2)
    theta = float(np.sum(w_re * y) / np.sum(w_re))
    se = math.sqrt(1.0 / float(np.sum(w_re)))
    z = theta / se
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {
        "k": k, "theta": theta, "se": se, "ci_lo": theta - 1.96 * se, "ci_hi": theta + 1.96 * se,
        "z": z, "p": p, "Q": Q, "I2": I2, "tau2": tau2,
    }


def tost_equivalence(est: float, se: float, delta: float = 0.25) -> dict[str, Any]:
    if est is None or se is None or se <= 0:
        return {"delta": delta, "p_tost": None, "equivalent": False}
    z_lo = (est + delta) / se
    z_hi = (delta - est) / se
    p1 = float(stats.norm.sf(z_lo))
    p2 = float(stats.norm.sf(z_hi))
    p_tost = max(p1, p2)
    return {"delta": delta, "p_tost": p_tost, "equivalent": p_tost < 0.05}


def auroc_mannwhitney(y_true: np.ndarray, y_score: np.ndarray) -> float | None:
    yt = np.asarray(y_true, dtype=int)
    ys = np.asarray(y_score, dtype=float)
    m = np.isfinite(ys)
    yt, ys = yt[m], ys[m]
    pos = ys[yt == 1]
    neg = ys[yt == 0]
    if len(pos) < 2 or len(neg) < 2:
        return None
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))


def concordance_index(times: np.ndarray, events: np.ndarray, risk: np.ndarray) -> float | None:
    t = np.asarray(times, dtype=float)
    e = np.asarray(events, dtype=int)
    r = np.asarray(risk, dtype=float)
    m = np.isfinite(t) & np.isfinite(r) & (t > 0)
    t, e, r = t[m], e[m], r[m]
    n = len(t)
    if n < 10 or np.sum(e == 1) < 3:
        return None
    conc = 0.0
    comp = 0.0
    for i in range(n):
        if e[i] != 1:
            continue
        mask = t > t[i]
        comp += float(np.sum(mask))
        conc += float(np.sum(r[i] > r[mask])) + 0.5 * float(np.sum(r[i] == r[mask]))
    return float(conc / comp) if comp > 0 else None


def logrank_2group(times: np.ndarray, events: np.ndarray, group: np.ndarray) -> dict[str, Any]:
    t = np.asarray(times, dtype=float)
    e = np.asarray(events, dtype=int)
    g = np.asarray(group, dtype=int)
    m = np.isfinite(t) & (t > 0)
    t, e, g = t[m], e[m], g[m]
    if np.sum(g == 1) < 5 or np.sum(g == 0) < 5 or np.sum(e == 1) < 5:
        return {"n": int(len(t)), "events": int(np.sum(e)), "z": None, "p": None}
    uniq_t = np.unique(t[e == 1])
    O1 = E1 = V1 = 0.0
    for ti in uniq_t:
        at_risk = t >= ti
        n_tot = float(np.sum(at_risk))
        if n_tot <= 1:
            continue
        n1 = float(np.sum(at_risk & (g == 1)))
        d_tot = float(np.sum((t == ti) & (e == 1)))
        d1 = float(np.sum((t == ti) & (e == 1) & (g == 1)))
        O1 += d1
        E1 += d_tot * (n1 / n_tot)
        V1 += d_tot * (n1 / n_tot) * (1.0 - n1 / n_tot) * (n_tot - d_tot) / max(n_tot - 1.0, 1.0)
    if V1 <= 1e-12:
        return {"n": int(len(t)), "events": int(np.sum(e)), "z": None, "p": None}
    z = (O1 - E1) / math.sqrt(V1)
    return {"n": int(len(t)), "events": int(np.sum(e)), "O1": O1, "E1": E1, "z": float(z), "p": float(2 * stats.norm.sf(abs(z)))}


def load_probe_map() -> dict[str, dict[str, str]]:
    with open(API_CACHE_DIR / "probe_symbol_map_109c.json") as f:
        return json.load(f)


def parse_geo_series_matrix_meta(gz_path: Path) -> dict[str, Any]:
    meta: dict[str, Any] = {"gsm": [], "titles": [], "characteristics": []}
    with gzip.open(gz_path, "rt", errors="replace") as f:
        try:
            for line in f:
                if line.startswith("!Sample_geo_accession"):
                    meta["gsm"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    meta["titles"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    meta["characteristics"].append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
                elif line.startswith("!series_matrix_table_begin"):
                    break
        except EOFError:
            pass
    # Build per-sample dict of parsed key: val characteristics
    n = len(meta["gsm"])
    records = []
    for i in range(n):
        rec = {"gsm": meta["gsm"][i], "title": meta["titles"][i] if i < len(meta["titles"]) else ""}
        for crow in meta["characteristics"]:
            if i < len(crow):
                txt = crow[i]
                if ":" in txt:
                    k, v = txt.split(":", 1)
                    k = k.strip().lower()
                    v = v.strip()
                    if k in rec:
                        rec[k] = f"{rec[k]}; {v}"
                    else:
                        rec[k] = v
        records.append(rec)
    meta["records"] = records
    return meta


def load_geo_series_matrix_genes(gz_path: Path, probe_to_sym: dict[str, str],
                                 strip_at_entrez: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Stream GEO series_matrix.txt.gz keeping only mapped gene symbols (averaged across probes)."""
    meta = parse_geo_series_matrix_meta(gz_path)
    gsm = meta["gsm"]
    sym_rows: dict[str, list[np.ndarray]] = {}
    in_table = False
    with gzip.open(gz_path, "rt", errors="replace") as f:
        try:
            for line in f:
                if not in_table:
                    if line.startswith("!series_matrix_table_begin"):
                        in_table = True
                        f.readline()
                else:
                    if line.startswith("!series_matrix_table_end"):
                        break
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < len(gsm) + 1:
                        continue
                    pid = parts[0].strip('"')
                    if strip_at_entrez:
                        entrez = pid.replace("_at", "")
                        sym = probe_to_sym.get(entrez)
                    else:
                        sym = probe_to_sym.get(pid)
                    if not sym:
                        continue
                    vals = np.array([float(v.strip('"')) if v.strip('"') not in ("", "null", "NA", "NaN") else np.nan
                                     for v in parts[1:len(gsm)+1]], dtype=float)
                    sym_rows.setdefault(sym, []).append(vals)
        except EOFError:
            pass
    # Average duplicate probes per gene; log2-transform if raw intensities > 50
    expr = {}
    for sym, arrs in sym_rows.items():
        mat = np.nanmean(np.vstack(arrs), axis=0)
        expr[sym] = mat
    df = pd.DataFrame(expr, index=gsm).T  # genes x samples
    if not df.empty and np.nanpercentile(df.values, 95) > 50.0:
        df = np.log2(np.clip(df, 0.0, None) + 1.0)
    return df, pd.DataFrame(meta["records"])


def score_modules(expr_genes_x_samples: pd.DataFrame, modules: dict[str, dict[str, Any]] | None = None,
                  method: str = "zscore") -> pd.DataFrame:
    """Compute standardized module scores (samples x modules)."""
    mods = modules or MODULES_C01_C24
    # Normalize index to uppercase gene symbols
    df = expr_genes_x_samples.copy()
    df.index = [str(g).strip().strip("'").upper() for g in df.index]
    df = df.groupby(level=0).mean()
    if method == "rank":
        # Within-sample percentile ranks across all available genes
        norm = df.rank(axis=0, pct=True)
    else:
        mu = df.mean(axis=1)
        sd = df.std(axis=1).replace(0, np.nan)
        norm = df.sub(mu, axis=0).div(sd, axis=0)
    out = {}
    for mid, info in mods.items():
        genes = [g.upper() for g in info["genes"] if g.upper() in norm.index]
        if len(genes) >= 1:
            out[mid] = norm.loc[genes].mean(axis=0)
    return pd.DataFrame(out, index=df.columns)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def read_gz_csv_safe(path: Path, **kwargs) -> pd.DataFrame:
    import io
    lines = []
    with gzip.open(path, "rt", errors="replace") as f:
        try:
            for line in f:
                lines.append(line)
        except EOFError:
            pass
    if len(lines) > 1 and not lines[-1].endswith("\n"):
        lines = lines[:-1]
    return pd.read_csv(io.StringIO("".join(lines)), **kwargs)
