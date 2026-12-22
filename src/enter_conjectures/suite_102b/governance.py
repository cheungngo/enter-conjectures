"""ENTER-SIS 4.4 Governance, Statistical Primitives, ENTER M2/M7/M8 & GEO Parsers."""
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
STUDY_ID = "102B"
SEED = 20261222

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
    clean = re.sub(r"[^A-Z0-9_]+", "_", reason.upper()).strip("_")
    return f"bot_MISS[{clean}]"


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return None if (math.isnan(val) or math.isinf(val)) else val
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return _sanitize_json(obj.tolist())
    return obj


def dump_strict_json(obj: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(_sanitize_json(obj), indent=2, sort_keys=True, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")


def bh_fdr(pvals: Sequence[float]) -> List[Optional[float]]:
    n_total = len(pvals)
    valid = [(i, float(p)) for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: List[Optional[float]] = [None] * n_total
    m = len(valid)
    if m == 0:
        return out
    valid.sort(key=lambda x: x[1])
    q_sorted = [0.0] * m
    prev = 1.0
    for r in range(m - 1, -1, -1):
        val = min(prev, valid[r][1] * m / (r + 1))
        q_sorted[r] = min(1.0, max(0.0, val))
        prev = q_sorted[r]
    for (orig_idx, _), qv in zip(valid, q_sorted):
        out[orig_idx] = qv
    return out


def by_fdr(pvals: Sequence[float]) -> List[Optional[float]]:
    """Benjamini-Yekutieli FDR (valid under arbitrary dependence)."""
    valid_cnt = sum(1 for p in pvals if p is not None and np.isfinite(p))
    if valid_cnt == 0:
        return [None] * len(pvals)
    c_m = sum(1.0 / i for i in range(1, valid_cnt + 1))
    bh = bh_fdr(pvals)
    return [min(1.0, q * c_m) if q is not None else None for q in bh]


def hedges_g(x_case: np.ndarray, x_ctrl: np.ndarray) -> Dict[str, Any]:
    a = np.asarray(x_case, dtype=float)
    b = np.asarray(x_ctrl, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"n_case": n1, "n_ctrl": n0, "hedges_g": None, "se_g": None, "t_welch": None, "p_welch": None}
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
        "hedges_g": float(g),
        "se_g": float(se_g),
        "t_welch": float(t_stat) if np.isfinite(t_stat) else None,
        "p_welch": float(p_val) if np.isfinite(p_val) else None,
    }


# ---------------------------------------------------------------------------
# ENTER M2 + M7 + M8: Spectral Paving, W+/- Hub Leverage & RVW Cutoff Audit
# ---------------------------------------------------------------------------
def spectral_paving_blocks(adj: np.ndarray, n_blocks: int = 4) -> Tuple[np.ndarray, float]:
    """Partition symmetric adjacency matrix into balanced spectral blocks & compute max block Laplacian norm."""
    A = np.asarray(adj, dtype=float)
    n = A.shape[0]
    if n == 0:
        return np.array([], dtype=int), 0.0
    deg = A.sum(axis=1)
    inv_sqrt = np.where(deg > 0, 1.0 / np.sqrt(np.maximum(deg, 1e-12)), 0.0)
    L_norm = np.eye(n) - (inv_sqrt[:, None] * A * inv_sqrt[None, :])
    eigvals, eigvecs = np.linalg.eigh(L_norm)
    fiedler = eigvecs[:, 1] if n > 1 else np.zeros(n)
    order = np.argsort(fiedler)
    labels = np.zeros(n, dtype=int)
    for rank, idx in enumerate(order):
        labels[idx] = min(n_blocks - 1, int(rank * n_blocks / n))
    max_blk_norm = 0.0
    for b in range(n_blocks):
        mask = labels == b
        if np.any(mask):
            sub = L_norm[np.ix_(mask, mask)]
            op = float(np.linalg.norm(sub, ord=2))
            if op > max_blk_norm:
                max_blk_norm = op
    return labels, max_blk_norm


def wpm_hub_leverage_audit(gram: np.ndarray, k: int = 1, tau: float = 0.25) -> Dict[str, Any]:
    """Projection-free Jordan W+/- spectral hub leverage audit."""
    M = np.asarray(gram, dtype=float)
    M = 0.5 * (M + M.T)
    eigvals = np.linalg.eigvalsh(M)
    pos = np.sort(np.maximum(eigvals, 0.0))[::-1]
    total_tr = float(np.sum(pos))
    eta_k = float(np.sum(pos[:k]) / max(total_tr, 1e-18))
    polygenic_pass = bool(eta_k < tau)
    return {
        "eta_k": eta_k,
        "tau": float(tau),
        "polygenic_pass": polygenic_pass,
        "flag": "POLYGENIC_PASS" if polygenic_pass else "SINGLE_HUB_DOMINATED",
    }


def compute_rvw_certificate(
    scores_nom: Dict[str, float],
    scores_alt: Dict[str, float],
    sensitivity_thresh: float = 0.15,
) -> Dict[str, Any]:
    """Rank-Variation Width (RVW) certificate across STRING score cutoffs (700 vs 400)."""
    keys = sorted(set(scores_nom.keys()) & set(scores_alt.keys()))
    if len(keys) < 2:
        return {"rvw": 0.0, "spearman_rho": 1.0, "cutoff_sensitive": False}
    v1 = np.array([scores_nom[k] for k in keys], dtype=float)
    v2 = np.array([scores_alt[k] for k in keys], dtype=float)
    r1 = stats.rankdata(-v1) / len(keys)
    r2 = stats.rankdata(-v2) / len(keys)
    rvw = float(np.mean(np.abs(r1 - r2)))
    rho, _ = stats.spearmanr(v1, v2)
    return {
        "rvw": rvw,
        "spearman_rho": float(rho) if np.isfinite(rho) else 0.0,
        "cutoff_sensitive": bool(rvw > sensitivity_thresh),
    }


def load_gpl_map(annot_gz: Path) -> Dict[str, str]:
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
    finite_vals = probe_df.to_numpy(dtype=float)
    finite_vals = finite_vals[np.isfinite(finite_vals)]
    if len(finite_vals) > 0 and float(np.percentile(finite_vals, 99)) > 30.0:
        min_v = float(np.min(finite_vals))
        shift = 1.0 - min_v if min_v < 0 else 1.0
        probe_df = np.log2(probe_df + shift)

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
    exclude = exclude_names or set()
    entries: Dict[str, Dict[str, Any]] = {}
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if p.name in exclude or "__pycache__" in p.parts or p.suffix == ".pyc" or ".pytest_cache" in p.parts:
            continue
        rel = p.relative_to(root).as_posix()
        entries[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
    return {"governance": GOVERNANCE_FLAGS, "file_count": len(entries), "files": entries}
