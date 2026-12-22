"""GEO Series Matrix and count matrix parsers with strict donor-level tracking."""
from __future__ import annotations

import gzip
import pathlib
import re
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


def parse_series_matrix_meta(path: str | pathlib.Path) -> pd.DataFrame:
    """Parse !Sample_* metadata lines from a GEO series_matrix.txt.gz file."""
    rows: Dict[str, List[str]] = {}
    chars: List[List[str]] = []
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\r\n").split("\t")]
            key = parts[0]
            vals = parts[1:]
            if key == "!Sample_characteristics_ch1":
                chars.append(vals)
            elif key not in rows:
                rows[key] = vals

    n = len(rows.get("!Sample_geo_accession", []))
    df = pd.DataFrame({
        "gsm": rows.get("!Sample_geo_accession", [""] * n),
        "title": rows.get("!Sample_title", [""] * n),
        "source": rows.get("!Sample_source_name_ch1", [""] * n),
    })
    if "!Sample_description" in rows and len(rows["!Sample_description"]) == n:
        df["description"] = rows["!Sample_description"]

    # Extract key: value pairs from characteristics
    for idx, ch_list in enumerate(chars):
        if len(ch_list) != n:
            continue
        # Detect dominant key prefix
        keys = [v.split(":", 1)[0].strip().lower() for v in ch_list if ":" in v]
        col = keys[0] if keys else f"char_{idx}"
        col = re.sub(r"[^a-z0-9_]+", "_", col).strip("_")
        if col in df.columns:
            col = f"{col}_{idx}"
        df[col] = [v.split(":", 1)[1].strip() if ":" in v else v.strip() for v in ch_list]
    return df


def log2_cpm(counts: pd.DataFrame, min_mean_cpm: float = 0.5) -> pd.DataFrame:
    """Compute log2(CPM + 1) with library-size normalization and low-count filtering."""
    arr = counts.to_numpy(dtype=np.float64, copy=False)
    lib = np.maximum(arr.sum(axis=0, keepdims=True), 1.0)
    cpm = arr / lib * 1e6
    keep = cpm.mean(axis=1) >= min_mean_cpm
    out = pd.DataFrame(
        np.log2(cpm[keep] + 1.0),
        index=counts.index[keep],
        columns=counts.columns,
    )
    out.index = out.index.astype(str).str.upper()
    if out.index.duplicated().any():
        out = out.groupby(level=0).mean()
    return out


def load_gse217320_pbmc(cache_dir: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE217320 PBMC DEX-response cohort (38 donors x 4 doses, HGNC symbols)."""
    meta = parse_series_matrix_meta(cache_dir / "GSE217320_series_matrix.txt.gz")
    pbmc_meta = meta[meta["cell_type"].str.upper() == "PBMC"].copy()
    pbmc_meta["donor_id"] = pbmc_meta["title"].str.extract(r"^([0-9]+-[0-9]+)")[0]
    pbmc_meta["dose_nM"] = (
        pbmc_meta["treatment"].str.extract(r"([0-9.]+)\s*nM")[0].astype(float)
    )
    pbmc_meta["is_ptsd"] = (pbmc_meta["diagnosis"].str.upper() == "PTSD").astype(int)

    # Map dose -> D-code in GSE217320_RawCountMatrix_PBMC.txt.gz (D1=0nM, D4=2.5nM, D5=5nM, D7=50nM)
    dose_map = {0.0: "D1", 2.5: "D4", 5.0: "D5", 50.0: "D7"}
    pbmc_meta["col_id"] = pbmc_meta.apply(
        lambda r: f"{r['donor_id']}{dose_map.get(r['dose_nM'], '')}", axis=1
    )

    raw = pd.read_csv(
        cache_dir / "GSE217320_RawCountMatrix_PBMC.txt.gz",
        sep=r"\s+",
        index_col=0,
    )
    common = [c for c in pbmc_meta["col_id"] if c in raw.columns]
    pbmc_meta = pbmc_meta[pbmc_meta["col_id"].isin(common)].drop_duplicates("col_id").set_index("col_id")
    expr = log2_cpm(raw[pbmc_meta.index])
    return expr, pbmc_meta


def load_gse97356(cache_dir: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE97356 WTC responder blood RNA-seq (n=324; Current vs Never PTSD)."""
    meta = parse_series_matrix_meta(cache_dir / "GSE97356_series_matrix.txt.gz")
    meta["sample_id"] = meta["title"].astype(str)
    meta["ptsd_status"] = meta["ptsd"].str.strip()
    raw = pd.read_csv(cache_dir / "GSE97356_RawCounts.csv.gz", index_col=0)
    common = [c for c in meta["sample_id"] if c in raw.columns]
    meta = meta[meta["sample_id"].isin(common)].set_index("sample_id")
    expr = log2_cpm(raw[meta.index])
    return expr, meta


def load_gse164877(cache_dir: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE164877 WTC symptom-dimension RNA-seq (n=226, continuous PCL)."""
    meta = parse_series_matrix_meta(cache_dir / "GSE164877_series_matrix.txt.gz")
    meta["sample_id"] = meta["title"].astype(str)
    meta["pcl_score"] = pd.to_numeric(meta["pcl"], errors="coerce")
    meta["is_ptsd_pcl44"] = (meta["pcl_score"] >= 44).astype(int)
    raw = pd.read_csv(cache_dir / "GSE164877_RawCounts.csv.gz", index_col=0)
    common = [c for c in meta["sample_id"] if c in raw.columns]
    meta = meta[meta["sample_id"].isin(common)].set_index("sample_id")
    expr = log2_cpm(raw[meta.index])
    return expr, meta


def load_gse64813(cache_dir: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE64813 Marine Resiliency Study paired Pre/Post-deployment RNA-seq (n=188, 94 donors)."""
    meta = parse_series_matrix_meta(cache_dir / "GSE64813_series_matrix.txt.gz")
    meta["sample_id"] = meta["title"].str.extract(r"\[(Sample_[^\]]+)\]")[0]
    meta["donor_id"] = meta["sample_id"].str.extract(r"Sample_(\d+)_")[0]
    meta["is_post"] = meta["time_point"].str.contains("Post", case=False, na=False).astype(int)
    meta["is_case"] = meta["condition"].str.contains("Case", case=False, na=False).astype(int)

    expr = pd.read_csv(
        cache_dir / "GSE64813_FILTERED_NORMALIZED_COUNT_MATRIX.txt.gz",
        sep="\t",
        index_col=0,
    )
    expr.index = expr.index.astype(str).str.upper()
    if expr.index.duplicated().any():
        expr = expr.groupby(level=0).mean()
    common = [c for c in meta["sample_id"] if c in expr.columns]
    meta = meta[meta["sample_id"].isin(common)].set_index("sample_id")
    return expr[meta.index], meta


def load_gse81761_meta_and_expr(cache_dir: pathlib.Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE81761 longitudinal PTSD improvement microarray metadata & expression table."""
    path = cache_dir / "GSE81761_series_matrix.txt.gz"
    meta = parse_series_matrix_meta(path)
    meta["donor_id"] = meta["source"].str.extract(r"Subject\s+(\d+)")[0]
    meta["is_followup"] = meta["timepoint"].str.contains("Follow", case=False, na=False).astype(int)
    meta["is_ptsd"] = (meta["case_control"].str.strip().str.upper() == "PTSD").astype(int)
    meta["is_improved"] = meta["ptsd_subgroup"].str.contains("Improved", case=False, na=False) & ~meta["ptsd_subgroup"].str.contains("Not Improved", case=False, na=False)
    meta["age_num"] = pd.to_numeric(meta.get("age", np.nan), errors="coerce")

    # Parse expression table from series matrix
    lines = []
    in_tbl = False
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tbl:
                lines.append(line)
    if not lines:
        return pd.DataFrame(), meta
    header = [c.strip().strip('"') for c in lines[0].rstrip("\r\n").split("\t")]
    data_rows = []
    idx = []
    for l in lines[1:]:
        parts = l.rstrip("\r\n").split("\t")
        if len(parts) == len(header):
            idx.append(parts[0].strip('"'))
            data_rows.append([float(x) if x and x != "null" else np.nan for x in parts[1:]])
    expr = pd.DataFrame(data_rows, index=idx, columns=header[1:])
    meta = meta.set_index("gsm")
    common = [c for c in meta.index if c in expr.columns]
    return expr[common], meta.loc[common]
