"""ENTER-SIS 4.4 Governance, Statistical Primitives, and GEO/GPL570 Parsers."""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

ENTER_SIS_VERSION = "4.4"
STUDY_ID = "107A"
SEED = 20261221

GOVERNANCE_FLAGS: Dict[str, Any] = {
    "ENTER_SIS_VERSION": ENTER_SIS_VERSION,
    "STUDY_ID": STUDY_ID,
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "SILENT_IMPUTATION": False,
    "BAR_INCREMENT": 0,
    "STRICT_RFC8259_JSON": True,
    "SEED": SEED,
}


def bot_miss(reason: str) -> str:
    """Return canonical non-zero ENTER-SIS missing-data sentinel (bot_MISS != 0.0)."""
    clean = re.sub(r"[^A-Z0-9_]+", "_", reason.upper()).strip("_")
    return f"bot_MISS[{clean}]"


def _sanitize_json(obj: Any) -> Any:
    """Recursively replace NaN/Inf with None so JSON strictly conforms to RFC 8259."""
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if math.isnan(val) or math.isinf(val):
            return None
        return val
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return _sanitize_json(obj.tolist())
    return obj


def dump_strict_json(obj: Any, path: Path) -> None:
    """Write strict RFC 8259 JSON (allow_nan=False) with deterministic key order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    sanitized = _sanitize_json(obj)
    text = json.dumps(sanitized, indent=2, sort_keys=True, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")


def bh_fdr(pvals: Sequence[float]) -> List[Optional[float]]:
    """Benjamini-Hochberg FDR q-values preserving None/NaN positions."""
    n_total = len(pvals)
    valid = [(i, float(p)) for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: List[Optional[float]] = [None] * n_total
    m = len(valid)
    if m == 0:
        return out
    valid.sort(key=lambda x: x[1])
    q_sorted = [0.0] * m
    prev = 1.0
    for rank_rev in range(m - 1, -1, -1):
        rank = rank_rev + 1
        val = min(prev, valid[rank_rev][1] * m / rank)
        q_sorted[rank_rev] = min(1.0, max(0.0, val))
        prev = q_sorted[rank_rev]
    for (orig_idx, _), qv in zip(valid, q_sorted):
        out[orig_idx] = qv
    return out


def holm_fwer(pvals: Sequence[float]) -> List[Optional[float]]:
    """Holm-Bonferroni step-down FWER-adjusted p-values."""
    n_total = len(pvals)
    valid = [(i, float(p)) for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: List[Optional[float]] = [None] * n_total
    m = len(valid)
    if m == 0:
        return out
    valid.sort(key=lambda x: x[1])
    prev = 0.0
    for k, (orig_idx, pv) in enumerate(valid):
        adj = min(1.0, max(prev, pv * (m - k)))
        out[orig_idx] = adj
        prev = adj
    return out


def hedges_g(x_case: np.ndarray, x_ctrl: np.ndarray) -> Dict[str, Any]:
    """Compute exact Hedges' g, SE, Welch t, two-sided p, and 95% CI."""
    a = np.asarray(x_case, dtype=float)
    b = np.asarray(x_ctrl, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {
            "n_case": n1,
            "n_ctrl": n0,
            "diff": None,
            "hedges_g": None,
            "se_g": None,
            "ci_low": None,
            "ci_high": None,
            "t_welch": None,
            "p_welch": None,
        }
    m1, m0 = float(np.mean(a)), float(np.mean(b))
    v1, v0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    df_pool = n1 + n0 - 2
    s_pool = math.sqrt(max(((n1 - 1) * v1 + (n0 - 1) * v0) / df_pool, 1e-18))
    d = (m1 - m0) / s_pool
    J = 1.0 - 3.0 / max(4.0 * df_pool - 1.0, 1.0)
    g = J * d
    se_g = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    t_stat, p_val = stats.ttest_ind(a, b, equal_var=False)
    return {
        "n_case": n1,
        "n_ctrl": n0,
        "mean_case": m1,
        "mean_ctrl": m0,
        "diff": m1 - m0,
        "hedges_g": float(g),
        "se_g": float(se_g),
        "ci_low": float(g - 1.96 * se_g),
        "ci_high": float(g + 1.96 * se_g),
        "t_welch": float(t_stat) if np.isfinite(t_stat) else None,
        "p_welch": float(p_val) if np.isfinite(p_val) else None,
    }


def dersimonian_laird(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    """DerSimonian-Laird random-effects meta-analysis with I2 and Cochran Q."""
    pairs = [
        (float(y), float(s))
        for y, s in zip(effects, ses)
        if y is not None and s is not None and np.isfinite(y) and np.isfinite(s) and s > 0
    ]
    k = len(pairs)
    if k == 0:
        return {"k": 0, "effect": None, "se": None, "z": None, "p": None, "Q": None, "I2": None, "tau2": None}
    ys = np.array([p[0] for p in pairs], dtype=float)
    vs = np.array([p[1] ** 2 for p in pairs], dtype=float)
    ws = 1.0 / vs
    fe = float(np.sum(ws * ys) / np.sum(ws))
    if k == 1:
        z = fe / math.sqrt(vs[0])
        return {
            "k": 1,
            "effect": fe,
            "se": float(math.sqrt(vs[0])),
            "z": float(z),
            "p": float(2.0 * stats.norm.sf(abs(z))),
            "Q": 0.0,
            "I2": 0.0,
            "tau2": 0.0,
        }
    Q = float(np.sum(ws * (ys - fe) ** 2))
    C = float(np.sum(ws) - np.sum(ws ** 2) / np.sum(ws))
    tau2 = max(0.0, (Q - (k - 1)) / max(C, 1e-18))
    w_re = 1.0 / (vs + tau2)
    re = float(np.sum(w_re * ys) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    z = re / se_re
    p = float(2.0 * stats.norm.sf(abs(z)))
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100.0 if Q > 0 else 0.0
    return {
        "k": k,
        "effect": re,
        "se": float(se_re),
        "ci_low": float(re - 1.96 * se_re),
        "ci_high": float(re + 1.96 * se_re),
        "z": float(z),
        "p": p,
        "Q": Q,
        "I2": float(I2),
        "tau2": float(tau2),
    }


def haldane_ror(a: int, b: int, c: int, d: int) -> Dict[str, Any]:
    """Haldane-Anscombe corrected Reporting Odds Ratio (ROR) + 95% CI + Fisher p."""
    corr = 0.5 if min(a, b, c, d) == 0 else 0.0
    aa, bb, cc, dd = a + corr, b + corr, c + corr, d + corr
    ror = (aa * dd) / max(bb * cc, 1e-18)
    se_log = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_low = math.exp(math.log(ror) - 1.96 * se_log)
    ci_high = math.exp(math.log(ror) + 1.96 * se_log)
    _, p_fisher = stats.fisher_exact([[a, b], [c, d]])
    return {
        "a": int(a),
        "b": int(b),
        "c": int(c),
        "d": int(d),
        "ror": float(ror),
        "ci_low": float(ci_low),
        "ci_high": float(ci_high),
        "p_fisher": float(p_fisher),
    }


def load_gpl570_map(annot_gz: Path) -> Dict[str, str]:
    """Parse GPL570.annot.gz into probe_id -> primary HGNC gene symbol."""
    probe_to_gene: Dict[str, str] = {}
    in_table = False
    id_col, sym_col = 0, 2
    with gzip.open(annot_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = next(fh).rstrip("\r\n").split("\t")
                for idx, col in enumerate(header):
                    cl = col.strip().lower()
                    if cl == "id":
                        id_col = idx
                    elif cl == "gene symbol":
                        sym_col = idx
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(id_col, sym_col):
                continue
            pid = parts[id_col].strip()
            raw_sym = parts[sym_col].strip()
            if not pid or not raw_sym or raw_sym == "---":
                continue
            sym = raw_sym.split("///")[0].strip().upper()
            if sym:
                probe_to_gene[pid] = sym
    return probe_to_gene


def parse_geo_series_matrix(
    matrix_gz: Path,
    probe_to_gene: Dict[str, str],
    target_genes: Optional[set] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GEO series_matrix.txt.gz into (gene_expr [genes x samples], sample_meta).

    Applies log2(x + 1) automatically if 99th percentile > 30 (raw linear intensity),
    and collapses multi-probe genes by highest mean expression (deterministic).
    """
    sample_titles: List[str] = []
    sample_accessions: List[str] = []
    char_rows: List[List[str]] = []
    expr_rows: Dict[str, List[float]] = {}
    sample_cols: List[str] = []
    in_table = False

    with gzip.open(matrix_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title\t"):
                sample_titles = [s.strip().strip('"') for s in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                sample_accessions = [s.strip().strip('"') for s in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                char_rows.append([s.strip().strip('"') for s in line.rstrip("\r\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                header = next(fh).rstrip("\r\n").split("\t")
                sample_cols = [s.strip().strip('"') for s in header[1:]]
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 2:
                    continue
                pid = parts[0].strip().strip('"')
                gene = probe_to_gene.get(pid)
                if not gene:
                    continue
                if target_genes is not None and gene not in target_genes:
                    continue
                vals = []
                for x in parts[1:]:
                    xs = x.strip().strip('"')
                    if xs == "" or xs.upper() in {"NA", "NULL", "NAN"}:
                        vals.append(float("nan"))
                    else:
                        try:
                            vals.append(float(xs))
                        except ValueError:
                            vals.append(float("nan"))
                if len(vals) == len(sample_cols):
                    expr_rows[pid] = vals

    if not sample_accessions:
        sample_accessions = sample_cols
    meta_dict: Dict[str, Any] = {
        "gsm": sample_accessions[: len(sample_cols)],
        "title": sample_titles[: len(sample_cols)] if sample_titles else sample_cols,
    }
    for idx, crow in enumerate(char_rows):
        padded = crow[: len(sample_cols)] + [""] * max(0, len(sample_cols) - len(crow))
        meta_dict[f"c{idx}"] = padded
    meta_df = pd.DataFrame(meta_dict).set_index("gsm")

    probe_df = pd.DataFrame.from_dict(expr_rows, orient="index", columns=sample_cols)
    # Detect raw linear scale vs log2 scale
    finite_vals = probe_df.to_numpy(dtype=float)
    finite_vals = finite_vals[np.isfinite(finite_vals)]
    if len(finite_vals) > 0 and float(np.percentile(finite_vals, 99)) > 30.0:
        min_v = float(np.min(finite_vals))
        shift = 1.0 - min_v if min_v < 0 else 1.0
        probe_df = np.log2(probe_df + shift)

    # Collapse probes to gene symbol by highest mean expression
    probe_df["__gene__"] = [probe_to_gene[p] for p in probe_df.index]
    probe_df["__mean__"] = probe_df.drop(columns=["__gene__"]).mean(axis=1, skipna=True)
    probe_df = probe_df.sort_values("__mean__", ascending=False)
    gene_df = probe_df.drop_duplicates(subset=["__gene__"], keep="first").set_index("__gene__")
    gene_df = gene_df.drop(columns=["__mean__"])
    return gene_df, meta_df


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_sha256_manifest(root: Path, exclude_names: Optional[set] = None) -> Dict[str, Any]:
    """Compute deterministic SHA-256 manifest for all files under root."""
    exclude = exclude_names or set()
    entries: Dict[str, Dict[str, Any]] = {}
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if p.name in exclude or "__pycache__" in p.parts or p.suffix == ".pyc":
            continue
        rel = p.relative_to(root).as_posix()
        entries[rel] = {
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        }
    return {
        "governance": GOVERNANCE_FLAGS,
        "file_count": len(entries),
        "files": entries,
    }
