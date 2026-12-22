"""Verified live GEO expression loaders and log2-CPM differential expression engine (auto-fetching)."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .data_fetch import resolve_cached_or_fetch
from .sample_identity import parse_geo_soft_gz
from .statistics import bh_fdr


def compute_de_log2cpm(
    counts_df: pd.DataFrame,
    treat_cols: list[str],
    ctrl_cols: list[str],
    *,
    min_mean_count: float = 5.0,
    tost_margin: float = 0.25,
) -> pd.DataFrame:
    """Compute log2(CPM+1) differential expression (Welch t, BH-FDR, TOST equivalence) on biological replicates."""
    cols = treat_cols + ctrl_cols
    sub = counts_df[cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    mask = sub.mean(axis=1) >= min_mean_count
    sub = sub.loc[mask]
    lib_sizes = sub.sum(axis=0).replace(0, 1.0)
    cpm = sub.div(lib_sizes, axis=1) * 1e6
    log2cpm = np.log2(cpm + 1.0)

    X = log2cpm[treat_cols].to_numpy(dtype=float)
    Y = log2cpm[ctrl_cols].to_numpy(dtype=float)
    mx = np.mean(X, axis=1)
    my = np.mean(Y, axis=1)
    lfc = mx - my
    vx = np.var(X, axis=1, ddof=1)
    vy = np.var(Y, axis=1, ddof=1)
    nx, ny = X.shape[1], Y.shape[1]
    se = np.sqrt(vx / nx + vy / ny)
    with np.errstate(divide="ignore", invalid="ignore"):
        t_stat = np.where(se > 1e-12, lfc / se, 0.0)
        num = (vx / nx + vy / ny) ** 2
        den = (vx / nx) ** 2 / max(nx - 1, 1) + (vy / ny) ** 2 / max(ny - 1, 1)
        df = np.where(den > 1e-18, num / den, nx + ny - 2)
        df = np.maximum(df, 1.0)
        pvals = 2.0 * stats.t.sf(np.abs(t_stat), df)
        p_lo = stats.t.sf((lfc + tost_margin) / np.maximum(se, 1e-12), df)
        p_hi = stats.t.sf((tost_margin - lfc) / np.maximum(se, 1e-12), df)
        p_tost = np.maximum(p_lo, p_hi)
    pvals = np.where(np.isfinite(pvals), np.clip(pvals, 1e-300, 1.0), 1.0)
    p_tost = np.where(np.isfinite(p_tost), np.clip(p_tost, 1e-300, 1.0), 1.0)
    qvals = bh_fdr(pvals)

    out = pd.DataFrame({
        "gene": sub.index.astype(str),
        "mean_treat": mx,
        "mean_ctrl": my,
        "log2FC": lfc,
        "se": se,
        "t_stat": t_stat,
        "pvalue": pvals,
        "padj": qvals,
        "p_tost": p_tost,
        "equivalent": p_tost < 0.05,
    })
    return out


def load_gse179379() -> tuple[pd.DataFrame, list[str], list[str]]:
    """GSE179379: Chronic LSD rat mPFC (10 LSD vs 10 Saline)."""
    p = resolve_cached_or_fetch(
        "GSE179379_counts.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179379/suppl/GSE179379_Raw_gene_counts_matrix.txt.gz",
    )
    df = pd.read_csv(p, sep="\t", index_col=0)
    treat = [c for c in df.columns if c.startswith("LSD_")]
    ctrl = [c for c in df.columns if c.startswith("Saline_")]
    return df, treat, ctrl


def load_gse235175() -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """GSE235175: Rat PFC psilocybin (1mg/kg, 3mg/kg) & ketanserin."""
    p = resolve_cached_or_fetch(
        "GSE235175_counts.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235175/suppl/GSE235175_gene_count.txt.gz",
    )
    df = pd.read_csv(p, sep="\t")
    df["gene_name"] = df["gene_name"].astype(str)
    sample_cols = [c for c in df.columns if re.match(r"^GF\d+$", c)]
    df = df.groupby("gene_name")[sample_cols].sum()

    soft_p = resolve_cached_or_fetch(
        "GSE235175_family.soft.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235175/soft/GSE235175_family.soft.gz",
    )
    soft = parse_geo_soft_gz(soft_p)
    groups: dict[str, list[str]] = {}
    for s in soft["samples"]:
        col = s["title"].strip()
        if col in df.columns:
            trt = s["characteristics"].get("treatment", "unknown").strip()
            groups.setdefault(trt, []).append(col)
    return df, groups


def load_gse326966() -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """GSE326966: Mouse primary cortical neurons LSD x Abeta factorial."""
    p = resolve_cached_or_fetch(
        "GSE326966_counts.tsv.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326966/suppl/GSE326966_salmon.merged.gene_counts.tsv.gz",
    )
    df = pd.read_csv(p, sep="\t")
    sample_cols = [c for c in df.columns if c not in ("gene_id", "gene_name")]
    df["gene_name"] = df["gene_name"].astype(str)
    df = df.groupby("gene_name")[sample_cols].sum()

    soft_p = resolve_cached_or_fetch(
        "GSE326966_family.soft.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326966/soft/GSE326966_family.soft.gz",
    )
    soft = parse_geo_soft_gz(soft_p)
    groups: dict[str, list[str]] = {}
    if len(soft["samples"]) == len(sample_cols):
        for s, col in zip(soft["samples"], sample_cols):
            trt = s["characteristics"].get("treatment", s["title"]).strip()
            groups.setdefault(trt, []).append(col)
    return df, groups


def load_gse285605() -> tuple[pd.DataFrame, dict[str, list[str]], dict[str, str]]:
    """GSE285605: Mouse visual cortex psilocybin x light factorial."""
    p = resolve_cached_or_fetch(
        "GSE285605_counts.tsv.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE285nnn/GSE285605/suppl/GSE285605_countsMatrix.tsv.gz",
    )
    df = pd.read_csv(p, sep="\t", index_col=0)
    p326 = resolve_cached_or_fetch(
        "GSE326966_counts.tsv.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326966/suppl/GSE326966_salmon.merged.gene_counts.tsv.gz",
    )
    gmap_df = pd.read_csv(p326, sep="\t", usecols=["gene_id", "gene_name"])
    gmap = dict(zip(gmap_df["gene_id"].astype(str).str.split(".").str[0], gmap_df["gene_name"].astype(str)))
    idx_clean = df.index.astype(str).str.split(".").str[0]
    df["gene_name"] = [gmap.get(g, g) for g in idx_clean]
    sample_cols = [c for c in df.columns if c != "gene_name"]
    df = df.groupby("gene_name")[sample_cols].sum()

    soft_p = resolve_cached_or_fetch(
        "GSE285605_family.soft.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE285nnn/GSE285605/soft/GSE285605_family.soft.gz",
    )
    soft = parse_geo_soft_gz(soft_p)
    groups: dict[str, list[str]] = {}
    sample_meta: dict[str, str] = {}
    for s in soft["samples"]:
        m = re.search(r"Sample\s+(\d+vc)", s["title"], re.I)
        if m and m.group(1) in df.columns:
            col = m.group(1)
            trt = s["characteristics"].get("treatment", "unknown").strip()
            groups.setdefault(trt, []).append(col)
            sample_meta[col] = trt
    return df, groups, sample_meta


def load_gse286904() -> tuple[pd.DataFrame, pd.DataFrame, list[dict[str, Any]]]:
    """GSE286904: 118-sample DOI (90) + Psilocybin (28) neuronal ribosome-associated RNA."""
    p_doi = resolve_cached_or_fetch(
        "GSE286904_90_doi.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286904/suppl/GSE286904_90_samples_merged_RSEM_bowtie2.genes.counts.matrix.gz",
    )
    p_psi = resolve_cached_or_fetch(
        "GSE286904_28_psilo.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286904/suppl/GSE286904_28_samples_psilo_RSEM_bowtie2.genes.counts.matrix.gz",
    )
    df_doi = pd.read_csv(p_doi, sep="\t", index_col=0)
    df_psi = pd.read_csv(p_psi, sep="\t", index_col=0)
    df_doi.columns = [c.strip('"') for c in df_doi.columns]
    df_psi.columns = [c.strip('"') for c in df_psi.columns]
    df_doi.index = df_doi.index.astype(str).str.strip('"')
    df_psi.index = df_psi.index.astype(str).str.strip('"')

    soft_p = resolve_cached_or_fetch(
        "GSE286904_family.soft.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286904/soft/GSE286904_family.soft.gz",
    )
    soft = parse_geo_soft_gz(soft_p)
    meta = []
    for s in soft["samples"]:
        ch = s["characteristics"]
        suppl_names = [Path(u).name for u in s["supplementary_files"]]
        ag_id = ""
        for fn in suppl_names:
            m = re.search(r"(AG\d+_S\d+_L\d+)", fn)
            if m:
                ag_id = m.group(1) + ".genes.results"
                break
        meta.append({
            "gsm": s["gsm"],
            "title": s["title"],
            "cre_line": ch.get("cre line", ""),
            "sex": ch.get("sex", ""),
            "time": ch.get("time", ""),
            "treatment": ch.get("treatment", ""),
            "batch": ch.get("batch", ""),
            "col_id": ag_id,
        })
    return df_doi, df_psi, meta


def load_gse262982() -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """GSE262982: Human primary monocytes psilocybin / MDMA / LPS / PBS."""
    p = resolve_cached_or_fetch(
        "GSE262982_counts.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262982/suppl/GSE262982_raw_counts_HumanMonocyteRNAseq.txt.gz",
    )
    df = pd.read_csv(p, sep="\t", index_col=0)
    soft_p = resolve_cached_or_fetch(
        "GSE262982_family.soft.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262982/soft/GSE262982_family.soft.gz",
    )
    soft = parse_geo_soft_gz(soft_p)
    groups: dict[str, list[str]] = {}
    cols = list(df.columns)
    if len(soft["samples"]) == len(cols):
        for s, col in zip(soft["samples"], cols):
            trt = s["characteristics"].get("treatment", s["title"]).strip()
            groups.setdefault(trt, []).append(col)
    return df, groups


def load_gse287518() -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """GSE287518: Rat brain endothelial injury-response co-culture (CTR, DMT, DMT+BD, OGD/injury)."""
    p = resolve_cached_or_fetch(
        "GSE287518_raw.xlsx",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287518/suppl/GSE287518_raw_allsamples.xlsx",
    )
    df = pd.read_excel(p)
    meta_cols = {"id", "name", "description", "type"}
    sample_cols = [c for c in df.columns if c not in meta_cols]
    df["name"] = df["name"].astype(str)
    df = df.groupby("name")[sample_cols].sum()
    groups: dict[str, list[str]] = {}
    for c in sample_cols:
        grp = re.sub(r"\d+$", "", c).strip("_")
        groups.setdefault(grp, []).append(c)
    return df, groups


def load_gse284065_regions() -> dict[str, pd.DataFrame]:
    """GSE284065: 5-region rat psilocybin DESeq2-BH tables (mPFC, Cingulate, Hippocampus, Amygdala, Striatum)."""
    out = {}
    for reg in ["mPFC", "Cingulate", "Hippocampus", "Amygdala", "Striatum"]:
        p = resolve_cached_or_fetch(
            f"GSE284065_{reg}.txt.gz",
            f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284065/suppl/GSE284065_{reg}-DESeq2-BH.txt.gz",
        )
        df = pd.read_csv(p, sep="\t")
        if "SYMBOL" in df.columns:
            df = df.dropna(subset=["SYMBOL", "log2FoldChange"])
        out[reg] = df
    return out
