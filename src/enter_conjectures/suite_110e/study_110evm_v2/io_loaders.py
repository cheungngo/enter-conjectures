"""Live GEO data loaders & SHA-256 witnesses for GSE116622 and GSE67196."""

from __future__ import annotations

import gzip
import hashlib
import re
from pathlib import Path
from typing import Dict, Any, Tuple

import numpy as np
import pandas as pd

from .config import EXPECTED_INPUT_SHA256


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_series_matrix(path: Path) -> pd.DataFrame:
    """Parse GEO series_matrix.txt.gz !Sample_* rows into a DataFrame."""
    rows: Dict[str, list[str]] = {}
    counts: Dict[str, int] = {}
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_"):
                parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
                key = parts[0]
                counts[key] = counts.get(key, 0) + 1
                col = f"{key}_{counts[key]}" if counts[key] > 1 else key
                rows[col] = parts[1:]
    return pd.DataFrame(rows)


def verify_input_files(data_dir: Path) -> Dict[str, Any]:
    """Compute and verify SHA-256 digests for all 5 live GEO input files."""
    witnesses = {}
    for fname, expected in EXPECTED_INPUT_SHA256.items():
        fpath = data_dir / fname
        if not fpath.exists():
            raise FileNotFoundError(f"Missing required live GEO input: {fpath}")
        actual = sha256_file(fpath)
        witnesses[fname] = {
            "bytes": int(fpath.stat().st_size),
            "sha256": actual,
            "sha256_match": bool(actual == expected),
        }
    return witnesses


def load_gse116622(data_dir: Path) -> Dict[str, Any]:
    """Load GSE116622 metadata (77 samples), published sig junctions (50,397), and matched raw LeafCutter PSI ratios."""
    m116 = parse_series_matrix(data_dir / "GSE116622_series_matrix.txt.gz")
    meta = pd.DataFrame({
        "gsm": m116["!Sample_geo_accession"],
        "sample_title": m116["!Sample_title"],
        "ratio_col": m116["!Sample_description_2"],
        "sample_group": m116["!Sample_characteristics_ch1"].str.replace("sample group: ", "", regex=False),
        "subject_id_raw": m116["!Sample_characteristics_ch1_2"].str.replace("subject id: ", "", regex=False),
        "tissue": m116["!Sample_characteristics_ch1_4"].str.replace("tissue: ", "", regex=False),
        "cns_subregion": m116["!Sample_characteristics_ch1_5"].str.replace("cns subregion: ", "", regex=False),
    })
    # Assign unique donor cluster IDs: preserve known subject_id (catching 2 repeated-subject donors),
    # and assign sample_title as singleton cluster ID when subject_id is NA (logged in missingness ledger).
    meta["donor_cluster_id"] = np.where(
        meta["subject_id_raw"].isin(["NA", "", "nan"]),
        meta["sample_title"],
        meta["subject_id_raw"],
    )
    meta["subject_id_missing"] = meta["subject_id_raw"].isin(["NA", "", "nan"])

    # Load published sig junctions table (50,397 junctions)
    jdf = pd.read_csv(data_dir / "GSE116622_sig.junctions.txt.gz", sep="\t")
    jdf["junction_id"] = jdf.index.astype(str)
    jdf["coord"] = jdf["junction_id"].str.split().str[0]
    jdf["gene_raw"] = jdf["junction_id"].str.split().str[-1]
    jdf["gene_primary"] = jdf["gene_raw"].str.split(",").str[0].str.upper()

    # Build lookup set of all sig junction coordinates so we extract all matched raw LeafCutter rows in one stream
    sig_coords = set(jdf["coord"].tolist())
    matched_coords: list[str] = []
    matched_clusters: list[str] = []
    matched_vals: list[np.ndarray] = []
    total_leafcutter_junctions = 0

    with gzip.open(data_dir / "GSE116622_DS_leafcutter.ratios.txt.gz", "rt") as f:
        ratio_cols = f.readline().strip().split()
        for line in f:
            total_leafcutter_junctions += 1
            parts = line.rstrip("\n").split()
            row_key = parts[0]
            key_toks = row_key.split(":")
            coord = ":".join(key_toks[:3])
            if coord in sig_coords:
                matched_coords.append(coord)
                matched_clusters.append(key_toks[3] if len(key_toks) > 3 else "")
                arr = np.array([float(x) if x != "NA" else np.nan for x in parts[1:]], dtype=np.float64)
                matched_vals.append(arr)

    raw_psi_df = pd.DataFrame(
        np.vstack(matched_vals),
        index=matched_coords,
        columns=ratio_cols,
    )
    # Deduplicate if any coordinate appears twice in LeafCutter clusters (keep first)
    if raw_psi_df.index.duplicated().any():
        raw_psi_df = raw_psi_df[~raw_psi_df.index.duplicated(keep="first")]

    # Align metadata strictly to raw_psi_df column order
    meta_aligned = meta.set_index("ratio_col").loc[ratio_cols].reset_index()

    return {
        "meta": meta_aligned,
        "sig_junctions": jdf,
        "raw_psi": raw_psi_df,
        "total_leafcutter_junctions": int(total_leafcutter_junctions),
        "n_matched_sig_junctions": int(len(raw_psi_df)),
    }


def load_gse67196(data_dir: Path) -> Dict[str, Any]:
    """Load GSE67196 (Prudencio et al. 2015) raw counts + series matrix metadata (53 samples: 27 FCX + 26 CER)."""
    m67 = parse_series_matrix(data_dir / "GSE67196_series_matrix.txt.gz")
    records = []
    for _, row in m67.iterrows():
        title = row["!Sample_title"]
        m = re.match(r"^(\d+)_(FCX|cereb)", title, re.IGNORECASE)
        if not m:
            raise ValueError(f"Unexpected GSE67196 sample title: {title}")
        donor_num = int(m.group(1))
        region_short = "FCX" if m.group(2).lower() == "fcx" else "CER"
        col_suffix = "fcx" if region_short == "FCX" else "cereb"
        col_name = f"ALS{donor_num:03d}_{col_suffix}"
        genotype = row["!Sample_characteristics_ch1_2"].replace("genotype: ", "").strip()
        diagnosis = "Control" if genotype.lower() == "healthy" else "ALS"
        records.append({
            "sample_col": col_name,
            "gsm": row["!Sample_geo_accession"],
            "sample_title": title,
            "donor_id": f"ALS{donor_num:03d}",
            "region": region_short,
            "tissue_full": row["!Sample_characteristics_ch1"].replace("tissue: ", "").strip(),
            "genotype": genotype,
            "diagnosis": diagnosis,
        })
    meta67 = pd.DataFrame(records).sort_values(["region", "donor_id"]).reset_index(drop=True)

    df67 = pd.read_csv(data_dir / "GSE67196_rawcount.txt.gz", sep="\t")
    df67 = df67.dropna(subset=["GeneID"]).copy()
    df67["GeneID"] = df67["GeneID"].astype(str).str.strip().str.upper()

    sample_cols = meta67["sample_col"].tolist()
    missing_cols = [c for c in sample_cols if c not in df67.columns]
    if missing_cols:
        raise KeyError(f"Missing GSE67196 count columns: {missing_cols}")

    raw_counts = df67.set_index("GeneID")[sample_cols].astype(np.float64)
    # Collapse any duplicate gene symbols by summing raw counts before CPM normalization
    if raw_counts.index.duplicated().any():
        raw_counts = raw_counts.groupby(level=0).sum()

    lib_sizes = raw_counts.sum(axis=0)
    cpm = raw_counts.div(lib_sizes.replace(0.0, np.nan), axis=1) * 1e6
    log2_cpm = np.log2(cpm + 1.0)

    meta67["total_reads"] = lib_sizes.loc[sample_cols].to_numpy(dtype=np.float64)
    meta67["n_detected_genes"] = (raw_counts[sample_cols] > 0).sum(axis=0).to_numpy(dtype=int)

    return {
        "meta": meta67,
        "raw_counts": raw_counts,
        "log2_cpm": log2_cpm,
    }
