"""GEO SOFT metadata, count matrix, GTEx v10, MitoCarta, and eLife iPSC parsers."""
from __future__ import annotations

import gzip
import io
import math
import tarfile
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats


def parse_soft_samples(soft_gz_path: str | Path) -> dict[str, Any]:
    """Parse GEO family.soft.gz to extract series metadata and sample-level characteristics."""
    samples: list[dict[str, Any]] = []
    series_meta: dict[str, list[str]] = {}
    cur: dict[str, Any] | None = None
    with gzip.open(soft_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                if cur is not None:
                    samples.append(cur)
                cur = {"gsm": line.split(" = ", 1)[1].strip(), "characteristics": {}}
            elif line.startswith("!Series_"):
                k, _, v = line[8:].partition(" = ")
                series_meta.setdefault(k, []).append(v.strip())
            elif cur is not None and line.startswith("!Sample_"):
                k, _, v = line[8:].partition(" = ")
                v = v.strip()
                if k == "characteristics_ch1":
                    if ":" in v:
                        ck, cv = v.split(":", 1)
                        cur["characteristics"][ck.strip().lower()] = cv.strip()
                    else:
                        cur["characteristics"][f"char_{len(cur['characteristics'])}"] = v
                elif k in ("title", "source_name_ch1", "organism_ch1", "library_strategy", "supplementary_file_1"):
                    cur[k] = v
    if cur is not None:
        samples.append(cur)
    return {
        "series_title": " ".join(series_meta.get("title", [])),
        "series_overall_design": " ".join(series_meta.get("overall_design", [])),
        "series_relations": series_meta.get("relation", []),
        "n_samples": len(samples),
        "samples": samples,
    }


def log2_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    arr = counts.to_numpy(dtype=float)
    lib = np.maximum(arr.sum(axis=0, keepdims=True), 1.0)
    cpm = arr / lib * 1e6
    return pd.DataFrame(np.log2(cpm + 1.0), index=counts.index, columns=counts.columns)


def welch_de_table(expr_log2: pd.DataFrame, treat_cols: list[str], ctrl_cols: list[str]) -> pd.DataFrame:
    """Fast vectorized Welch t-test across all genes between two sample groups."""
    x = expr_log2[treat_cols].to_numpy(dtype=float)
    y = expr_log2[ctrl_cols].to_numpy(dtype=float)
    n1, n2 = x.shape[1], y.shape[1]
    m1, m2 = np.mean(x, axis=1), np.mean(y, axis=1)
    v1, v2 = np.var(x, axis=1, ddof=1), np.var(y, axis=1, ddof=1)
    se = np.sqrt(v1 / n1 + v2 / n2)
    valid = se > 1e-12
    log2fc = m1 - m2
    t_stat = np.zeros_like(log2fc)
    p_val = np.ones_like(log2fc)
    df = np.full_like(log2fc, max(n1 + n2 - 2, 1), dtype=float)
    num = (v1 / n1 + v2 / n2) ** 2
    den = (v1 / n1) ** 2 / max(n1 - 1, 1) + (v2 / n2) ** 2 / max(n2 - 1, 1)
    df[valid & (den > 0)] = num[valid & (den > 0)] / den[valid & (den > 0)]
    t_stat[valid] = log2fc[valid] / se[valid]
    p_val[valid] = 2.0 * stats.t.sf(np.abs(t_stat[valid]), np.maximum(df[valid], 1.0))
    return pd.DataFrame({
        "gene": expr_log2.index.astype(str),
        "log2fc": log2fc,
        "se": se,
        "t_stat": t_stat,
        "p_value": np.clip(p_val, 1e-300, 1.0),
        "mean_expr": 0.5 * (m1 + m2),
    })


def load_elife_ipsc_degs(zip_path: str | Path) -> dict[str, float]:
    """Load Schmidt et al. 2025 human iPSC cortical neuron psilocin log2FC / t-stat map."""
    gene_stat: dict[str, float] = {}
    with zipfile.ZipFile(zip_path, "r") as z:
        for name in z.namelist():
            if name.lower().endswith((".csv", ".tsv", ".txt")) and not name.startswith("__MACOSX"):
                raw = z.read(name).decode("utf-8", errors="replace")
                sep = "\t" if "\t" in raw.splitlines()[0] else ","
                df = pd.read_csv(io.StringIO(raw), sep=sep)
                cols_low = {c.lower(): c for c in df.columns}
                gcol = next((cols_low[k] for k in ["symbol", "gene", "gene_name", "hgnc_symbol", "external_gene_name"] if k in cols_low), df.columns[0])
                scol = next((cols_low[k] for k in ["stat", "t", "log2foldchange", "log2fc", "logfc"] if k in cols_low), None)
                if scol is None:
                    continue
                for g, v in zip(df[gcol], df[scol]):
                    if isinstance(g, str) and pd.notna(v) and math.isfinite(float(v)):
                        gene_stat[g.strip().upper()] = float(v)
                if len(gene_stat) > 5000:
                    break
    return gene_stat


def load_gtex_v10_median_tpm(gct_gz_path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(gct_gz_path, sep="\t", skiprows=2)
    df["Description"] = df["Description"].astype(str).str.upper()
    tissues = [c for c in df.columns if c not in ("Name", "Description")]
    return df.groupby("Description")[tissues].mean()


def load_mitopathways_gmx(gmx_path: str | Path) -> dict[str, list[str]]:
    df = pd.read_csv(gmx_path, sep="\t", dtype=str)
    pathways: dict[str, list[str]] = {}
    for col in df.columns:
        genes = [str(g).strip().upper() for g in df[col].iloc[1:].dropna() if str(g).strip()]
        if genes:
            pathways[col] = genes
    return pathways
