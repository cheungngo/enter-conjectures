"""Zero-OOM HDF5 CSR streaming pseudobulk aggregator for GSE330130 lumbar spinal cord snRNA-seq."""

from __future__ import annotations

import hashlib
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import h5py
import numpy as np
import pandas as pd

from enter_conjectures.suite_110e.study_110evc_v2.config import (
    GSE330130_H5AD_URL,
    GSE330130_MATRIX_URL,
    USER_AGENT,
)


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest of a file in streaming 64 KiB chunks."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_public_datasets(data_dir: Path) -> Tuple[Path, Path]:
    """Ensure GSE330130 h5ad and series matrix are present locally (downloading if absent)."""
    data_dir.mkdir(parents=True, exist_ok=True)
    h5_path = data_dir / "GSE330130_LSC_SNRNASEQ_COUNTS.h5ad"
    mat_path = data_dir / "GSE330130_series_matrix.txt.gz"
    for url, dst in ((GSE330130_MATRIX_URL, mat_path), (GSE330130_H5AD_URL, h5_path)):
        if not dst.is_file() or dst.stat().st_size == 0:
            subprocess.run(
                ["curl", "-sSL", "-H", f"User-Agent: {USER_AGENT}", url, "-o", str(dst)],
                check=True,
                timeout=300,
            )
    return h5_path, mat_path


def _read_h5_col(grp: h5py.Group, key: str) -> np.ndarray:
    """Read dense or categorical AnnData HDF5 column cleanly."""
    item = grp[key]
    if isinstance(item, h5py.Group) and "categories" in item and "codes" in item:
        cats = [
            c.decode("utf-8") if isinstance(c, (bytes, np.bytes_)) else str(c)
            for c in item["categories"][:]
        ]
        codes = item["codes"][:]
        return np.array([cats[c] if c >= 0 else "NA" for c in codes], dtype=object)
    vals = item[:]
    if vals.dtype.kind in ("S", "O", "U"):
        return np.array(
            [v.decode("utf-8") if isinstance(v, (bytes, np.bytes_)) else str(v) for v in vals],
            dtype=object,
        )
    return vals


def _normalize_label(s: str) -> str:
    """Collapse accidental double spaces (e.g. 'Excitatory  Neuron' -> 'Excitatory Neuron')."""
    return " ".join(str(s).strip().split())


@dataclass
class StreamedLumbarAtlas:
    """In-memory compact representation of streamed GSE330130 donor-level pseudobulk data."""

    h5_path: Path
    h5_sha256: str
    h5_size_bytes: int
    n_nuclei: int
    n_genes: int
    obs_df: pd.DataFrame
    donor_manifest: pd.DataFrame
    all_gene_symbols: List[str]
    panel_genes: List[str]
    # DataFrames indexed by (donor, cell_type) or (donor, cell_subtype) or donor; columns = panel_genes
    # Values are log1p(CPM) computed from exact streamed total UMI counts
    pb_celltype_logcpm: pd.DataFrame
    pb_celltype_counts_meta: pd.DataFrame
    pb_subtype_logcpm: pd.DataFrame
    pb_subtype_counts_meta: pd.DataFrame
    pb_bulk_logcpm: pd.DataFrame
    raw_count_sample_matrix: np.ndarray


def stream_gse330130_pseudobulk(
    h5_path: Path,
    panel_genes: List[str],
    chunk_size: int = 8192,
    sample_cells_for_scale_audit: int = 512,
) -> StreamedLumbarAtlas:
    """Stream CSR count matrix from GSE330130 h5ad in chunks without loading full dense matrix.

    Computes exact donor x Cell_Type, donor x Cell_Subtype, and donor x Bulk
    pseudobulk raw UMI sums across all panel genes, normalized by exact total UMI
    library size across all 36,601 genes per pseudobulk group -> log1p(CPM).
    """
    h5_size = h5_path.stat().st_size
    h5_sha = sha256_file(h5_path)

    with h5py.File(h5_path, "r") as f:
        n_cells, n_genes = map(int, f["X"].attrs["shape"])
        gene_symbols = [str(g) for g in _read_h5_col(f["var"], "common_name")]

        # Map requested panel genes to column indices (preserving first occurrence if duplicated)
        sym_to_idx: Dict[str, int] = {}
        for idx, sym in enumerate(gene_symbols):
            if sym not in sym_to_idx:
                sym_to_idx[sym] = idx

        found_panel = [g for g in panel_genes if g in sym_to_idx]
        col_indices = np.array([sym_to_idx[g] for g in found_panel], dtype=np.int32)
        col_lookup = np.full(n_genes, -1, dtype=np.int32)
        for p_i, g_i in enumerate(col_indices):
            col_lookup[g_i] = p_i
        n_panel = len(found_panel)

        obs_df = pd.DataFrame(
            {
                "donor": _read_h5_col(f["obs"], "Subject ID").astype(str),
                "level1": _read_h5_col(f["obs"], "Level 1").astype(str),
                "level2": _read_h5_col(f["obs"], "Level 2").astype(str),
                "sex": _read_h5_col(f["obs"], "Sex").astype(str),
                "age": pd.to_numeric(_read_h5_col(f["obs"], "Age"), errors="coerce"),
                "pmi": pd.to_numeric(_read_h5_col(f["obs"], "PMI"), errors="coerce"),
                "cell_type": [_normalize_label(x) for x in _read_h5_col(f["obs"], "Cell_Type")],
                "cell_subtype": [_normalize_label(x) for x in _read_h5_col(f["obs"], "Cell_Subtype")],
                "n_counts": pd.to_numeric(_read_h5_col(f["obs"], "n_counts"), errors="coerce"),
                "library_id": _read_h5_col(f["obs"], "library_id").astype(str),
            }
        )

        # Build donor manifest
        donor_manifest = (
            obs_df.groupby(["donor", "level1", "level2", "sex", "library_id"], dropna=False)
            .agg(
                n_nuclei=("cell_type", "size"),
                age=("age", "first"),
                pmi=("pmi", "median"),
                total_umi=("n_counts", "sum"),
                median_umi_per_nucleus=("n_counts", "median"),
                motor_neuron_nuclei=("cell_type", lambda s: int((s == "Motor Neurons").sum())),
            )
            .reset_index()
            .sort_values(["level1", "level2", "donor"])
            .reset_index(drop=True)
        )

        # Integer group encodings for fast vectorized accumulation
        donors_u = sorted(obs_df["donor"].unique().tolist())
        donor_to_i = {d: i for i, d in enumerate(donors_u)}
        d_codes = obs_df["donor"].map(donor_to_i).to_numpy(dtype=np.int32)

        ct_pairs = sorted(set(zip(obs_df["donor"], obs_df["cell_type"])))
        ct_to_i = {k: i for i, k in enumerate(ct_pairs)}
        ct_codes = np.array(
            [ct_to_i[(d, c)] for d, c in zip(obs_df["donor"], obs_df["cell_type"])],
            dtype=np.int32,
        )

        sub_pairs = sorted(set(zip(obs_df["donor"], obs_df["cell_subtype"])))
        sub_to_i = {k: i for i, k in enumerate(sub_pairs)}
        sub_codes = np.array(
            [sub_to_i[(d, c)] for d, c in zip(obs_df["donor"], obs_df["cell_subtype"])],
            dtype=np.int32,
        )

        bulk_sums = np.zeros((len(donors_u), n_panel), dtype=np.float64)
        bulk_tot_umi = np.zeros(len(donors_u), dtype=np.float64)

        ct_sums = np.zeros((len(ct_pairs), n_panel), dtype=np.float64)
        ct_tot_umi = np.zeros(len(ct_pairs), dtype=np.float64)
        ct_n_nuc = np.bincount(ct_codes, minlength=len(ct_pairs))

        sub_sums = np.zeros((len(sub_pairs), n_panel), dtype=np.float64)
        sub_tot_umi = np.zeros(len(sub_pairs), dtype=np.float64)
        sub_n_nuc = np.bincount(sub_codes, minlength=len(sub_pairs))

        indptr = f["X"]["indptr"][:]
        indices_ds = f["X"]["indices"]
        data_ds = f["X"]["data"]

        # Sample first `sample_cells_for_scale_audit` cells across panel genes for scale audit
        sample_mat = np.zeros((min(sample_cells_for_scale_audit, n_cells), n_panel), dtype=np.float64)

        for start in range(0, n_cells, chunk_size):
            end = min(start + chunk_size, n_cells)
            p0, p1 = int(indptr[start]), int(indptr[end])
            if p1 <= p0:
                continue
            chunk_indptr = indptr[start : end + 1] - p0
            row_lengths = np.diff(chunk_indptr)
            chunk_indices = indices_ds[p0:p1]
            chunk_data = data_ds[p0:p1].astype(np.float64, copy=False)

            # Exact total UMI per cell in chunk
            row_ids_local = np.repeat(np.arange(end - start, dtype=np.int32), row_lengths)
            cell_umi = np.bincount(row_ids_local, weights=chunk_data, minlength=end - start)

            np.add.at(bulk_tot_umi, d_codes[start:end], cell_umi)
            np.add.at(ct_tot_umi, ct_codes[start:end], cell_umi)
            np.add.at(sub_tot_umi, sub_codes[start:end], cell_umi)

            # Filter to panel genes only
            mapped_col = col_lookup[chunk_indices]
            mask = mapped_col >= 0
            if np.any(mask):
                m_rows = row_ids_local[mask] + start
                m_cols = mapped_col[mask]
                m_vals = chunk_data[mask]

                np.add.at(bulk_sums, (d_codes[m_rows], m_cols), m_vals)
                np.add.at(ct_sums, (ct_codes[m_rows], m_cols), m_vals)
                np.add.at(sub_sums, (sub_codes[m_rows], m_cols), m_vals)

                if start < sample_cells_for_scale_audit:
                    s_mask = m_rows < sample_cells_for_scale_audit
                    if np.any(s_mask):
                        sample_mat[m_rows[s_mask], m_cols[s_mask]] = m_vals[s_mask]

    def _to_logcpm(sums: np.ndarray, tot: np.ndarray) -> np.ndarray:
        denom = np.where(tot > 0, tot, np.nan)[:, None]
        cpm = (sums / denom) * 1e6
        return np.log1p(cpm)

    pb_bulk_logcpm = pd.DataFrame(_to_logcpm(bulk_sums, bulk_tot_umi), index=donors_u, columns=found_panel)
    pb_bulk_logcpm.index.name = "donor"

    ct_idx = pd.MultiIndex.from_tuples(ct_pairs, names=["donor", "cell_type"])
    pb_ct_logcpm = pd.DataFrame(_to_logcpm(ct_sums, ct_tot_umi), index=ct_idx, columns=found_panel)
    pb_ct_meta = pd.DataFrame({"n_nuclei": ct_n_nuc, "total_umi": ct_tot_umi}, index=ct_idx)

    sub_idx = pd.MultiIndex.from_tuples(sub_pairs, names=["donor", "cell_subtype"])
    pb_sub_logcpm = pd.DataFrame(_to_logcpm(sub_sums, sub_tot_umi), index=sub_idx, columns=found_panel)
    pb_sub_meta = pd.DataFrame({"n_nuclei": sub_n_nuc, "total_umi": sub_tot_umi}, index=sub_idx)

    return StreamedLumbarAtlas(
        h5_path=h5_path,
        h5_sha256=h5_sha,
        h5_size_bytes=h5_size,
        n_nuclei=n_cells,
        n_genes=n_genes,
        obs_df=obs_df,
        donor_manifest=donor_manifest,
        all_gene_symbols=gene_symbols,
        panel_genes=found_panel,
        pb_celltype_logcpm=pb_ct_logcpm,
        pb_celltype_counts_meta=pb_ct_meta,
        pb_subtype_logcpm=pb_sub_logcpm,
        pb_subtype_counts_meta=pb_sub_meta,
        pb_bulk_logcpm=pb_bulk_logcpm,
        raw_count_sample_matrix=sample_mat,
    )
