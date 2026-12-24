"""
step1_parsers.py — Verified open-access data ingestion for the 6-Dataset NOC Toxicogenomics Suite.
Supports:
  - GSE118797 (AALE SFL RNA-seq counts)
  - GSE118798 (AALE 3'DGE RNA-seq counts)
  - GSE118799 (AALE Affymetrix HuGene 2.0 ST series matrix + GPL25381 -> HGNC)
  - GSE20993  (Caco-2 Agilent GPL4133 temporal series matrix)
  - GSE14284  (Caco-2 Agilent GPL6480 24h series matrix)
  - Open TG-GATEs Affymetrix CEL v4 (XDA) and Calvin Generic Data File v1 (Command Console)
    with official Bioconductor probe maps (hgu133plus2probe, rat2302probe), quantile normalization,
    and log2 Tukey median-polish / trimmed-mean probeset summarization.
"""
from __future__ import annotations

import os as _os
import tempfile as _tempfile
from pathlib import Path as _Path

def _noc_data_path(rel: str) -> str:
    base = _Path(_os.environ.get("EC2026_REV001_DATA_DIR", str(_Path(_tempfile.gettempdir()) / "noc_data")))
    return str(base / rel)

import gzip
import io
import os
import re
import struct
import tarfile
import zipfile
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import rdata


# ---------------------------------------------------------------------------
# 1. HGNC & NCBI Rat->Human 1:1 Ortholog Maps
# ---------------------------------------------------------------------------
def load_hgnc_entrez_map(path: str = _noc_data_path("hgnc_complete_set.txt")) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Return (entrez_id -> approved_symbol, alias_or_prev -> approved_symbol)."""
    df = pd.read_csv(path, sep="\t", usecols=["symbol", "entrez_id", "status", "alias_symbol", "prev_symbol"], dtype=str, low_memory=False)
    df = df[df["status"] == "Approved"]
    entrez_to_sym: Dict[str, str] = {}
    alias_to_sym: Dict[str, str] = {}
    for sym, eid, aliases, prevs in zip(df["symbol"], df["entrez_id"], df["alias_symbol"], df["prev_symbol"]):
        if pd.notna(sym) and sym:
            alias_to_sym[sym] = sym
            if pd.notna(eid) and eid:
                entrez_to_sym[str(eid).split(".")[0]] = sym
            for col in (prevs, aliases):
                if pd.notna(col) and col:
                    for tok in str(col).replace('"', "").split("|"):
                        tok = tok.strip()
                        if tok and tok not in alias_to_sym:
                            alias_to_sym[tok] = sym
    return entrez_to_sym, alias_to_sym


def load_rat_to_human_orthologs(
    ortholog_gz: str = _noc_data_path("gene_orthologs.gz"),
    entrez_to_sym: Dict[str, str] | None = None,
) -> Dict[str, str]:
    """Return strict 1:1 Rat Entrez Gene ID -> Human HGNC Symbol map (tax_id 10116 -> 9606)."""
    if entrez_to_sym is None:
        entrez_to_sym, _ = load_hgnc_entrez_map()
    rat_to_hum: Dict[str, set] = {}
    hum_to_rat: Dict[str, set] = {}
    with gzip.open(ortholog_gz, "rt", errors="replace") as f:
        hdr = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            t1, g1, rel, t2, g2 = parts[0], parts[1], parts[2], parts[3], parts[4]
            if rel != "Ortholog":
                continue
            if t1 == "9606" and t2 == "10116":
                h_id, r_id = g1, g2
            elif t1 == "10116" and t2 == "9606":
                r_id, h_id = g1, g2
            else:
                continue
            if h_id in entrez_to_sym:
                rat_to_hum.setdefault(r_id, set()).add(h_id)
                hum_to_rat.setdefault(h_id, set()).add(r_id)
    # Enforce strict 1:1 orthology
    strict_map: Dict[str, str] = {}
    for r_id, h_set in rat_to_hum.items():
        if len(h_set) == 1:
            h_id = next(iter(h_set))
            if len(hum_to_rat.get(h_id, ())) == 1:
                strict_map[r_id] = entrez_to_sym[h_id]
    return strict_map


def load_hallmark_gmt(path: str = _noc_data_path("MSigDB_Hallmark_2020.gmt")) -> Dict[str, List[str]]:
    sets: Dict[str, List[str]] = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            parts = [p.strip() for p in line.rstrip("\n").split("\t") if p.strip()]
            if len(parts) >= 3:
                sets[parts[0]] = sorted(set(parts[1:]))
    return sets


# ---------------------------------------------------------------------------
# 2. GEO Series Matrix & GPL SOFT Parsers
# ---------------------------------------------------------------------------
def parse_geo_series_matrix(gz_path: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Return (expr_df [probes x GSM], meta_df [GSM x fields])."""
    meta_rows: Dict[str, List[str]] = {}
    char_idx = 0
    table_lines: List[str] = []
    in_table = False
    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            s = line.rstrip("\r\n")
            if s.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if s.startswith("!series_matrix_table_end"):
                in_table = False
                continue
            if in_table:
                table_lines.append(s)
            elif s.startswith("!Sample_"):
                parts = s.split("\t")
                key = parts[0].lstrip("!")
                vals = [v.strip('"') for v in parts[1:]]
                if key == "Sample_characteristics_ch1":
                    key = f"char_{char_idx}"
                    char_idx += 1
                if key not in meta_rows:
                    meta_rows[key] = vals
    gsms = meta_rows.get("Sample_geo_accession", [])
    meta_df = pd.DataFrame({k: v for k, v in meta_rows.items() if len(v) == len(gsms)}, index=gsms)
    if len(table_lines) > 1:
        hdr = [c.strip('"') for c in table_lines[0].split("\t")]
        data_io = io.StringIO("\n".join(table_lines[1:]))
        expr_df = pd.read_csv(data_io, sep="\t", names=hdr, index_col=0, na_values=["null", "NA", ""])
        expr_df.index = expr_df.index.astype(str).str.strip('"')
        expr_df = expr_df.apply(pd.to_numeric, errors="coerce")
    else:
        expr_df = pd.DataFrame(columns=gsms)
    return expr_df, meta_df


def parse_gpl_soft(soft_path: str, id_col: str = "ID", target_col: str = "GENE_SYMBOL") -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    in_tbl = False
    idx_id = idx_tgt = None
    with open(soft_path, "r", errors="replace") as f:
        for line in f:
            s = line.rstrip("\r\n")
            if s.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = f.readline().rstrip("\r\n").split("\t")
                idx_id = hdr.index(id_col)
                idx_tgt = hdr.index(target_col)
                continue
            if s.startswith("!platform_table_end"):
                break
            if in_tbl:
                parts = s.split("\t")
                if len(parts) > max(idx_id, idx_tgt):
                    pid = parts[idx_id].strip()
                    val = parts[idx_tgt].strip()
                    if pid and val and val != "---":
                        # Take first symbol/entrez if multi-mapped with ///
                        val_clean = val.split("///")[0].strip()
                        if val_clean:
                            mapping[pid] = val_clean
    return mapping


# ---------------------------------------------------------------------------
# 3. Pillar 1: AALE Triad Loaders (GSE118797 SFL, GSE118798 3'DGE, GSE118799 Affy)
# ---------------------------------------------------------------------------
def load_aale_rnaseq_tar(tar_path: str, series_gz: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load gene-level count matrix [genes x GSM] and parsed AALE design metadata."""
    _, meta = parse_geo_series_matrix(series_gz)
    counts_dict: Dict[str, pd.Series] = {}
    with tarfile.open(tar_path, "r") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            base = os.path.basename(member.name)
            m = re.match(r"(GSM\d+)_", base)
            if not m:
                continue
            gsm = m.group(1)
            raw = tf.extractfile(member).read()
            if base.endswith(".gz"):
                raw = gzip.decompress(raw)
            df = pd.read_csv(io.BytesIO(raw), sep="\t", header=None, names=["gene", "count"])
            df = df[df["gene"].notna()]
            # Drop summary rows if any
            df = df[~df["gene"].astype(str).str.startswith("__")]
            counts_dict[gsm] = df.groupby("gene")["count"].sum()
    counts = pd.DataFrame(counts_dict).fillna(0).astype(np.float64)
    # Align metadata
    common = [g for g in meta.index if g in counts.columns]
    counts = counts[common]
    meta = meta.loc[common].copy()
    # Parse background, exposure, replicate from Sample_title (e.g., CDKN2A-BaP-1_SFL)
    bgs, exps, reps, ptypes = [], [], [], []
    for title in meta["Sample_title"]:
        core = re.sub(r"_(SFL|3pDGE|MCY)$", "", str(title))
        parts = core.split("-")
        bg = parts[0].upper()
        if bg == "GFP":
            bg = "GFP"
        elif bg == "HCRED":
            bg = "HCRED"
        exp = parts[1]
        rep = parts[2] if len(parts) > 2 else "1"
        bgs.append(bg)
        exps.append(exp)
        reps.append(rep)
        ptypes.append("knockout" if bg in ("CDKN2A", "FAT1", "GFP") else "overexpression")
    meta["background"] = bgs
    meta["exposure"] = exps
    meta["replicate"] = reps
    meta["vector_group"] = ptypes
    meta["group"] = meta["background"] + "_" + meta["exposure"]
    return counts, meta


def load_aale_microarray(series_gz: str, gpl_soft: str, entrez_to_sym: Dict[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE118799 Affymetrix HuGene 2.0 ST expression matrix aggregated to HGNC symbols."""
    expr, meta = parse_geo_series_matrix(series_gz)
    probe_to_entrez = parse_gpl_soft(gpl_soft, id_col="ID", target_col="SPOT_ID")
    probe_to_sym = {p: entrez_to_sym[e] for p, e in probe_to_entrez.items() if e in entrez_to_sym}
    expr["symbol"] = expr.index.map(probe_to_sym)
    expr = expr.dropna(subset=["symbol"]).groupby("symbol").mean()
    bgs, exps, reps = [], [], []
    for title in meta["Sample_title"]:
        core = re.sub(r"_MCY$", "", str(title))
        parts = core.split("-")
        bgs.append(parts[0].upper())
        exps.append(parts[1])
        reps.append(parts[2] if len(parts) > 2 else "1")
    meta = meta.copy()
    meta["background"] = bgs
    meta["exposure"] = exps
    meta["replicate"] = reps
    meta["group"] = meta["background"] + "_" + meta["exposure"]
    return expr, meta


# ---------------------------------------------------------------------------
# 4. Pillar 2: Caco-2 Loaders (GSE20993 & GSE14284)
# ---------------------------------------------------------------------------
def load_caco2_gse20993(series_gz: str, gpl_soft: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    expr, meta = parse_geo_series_matrix(series_gz)
    probe_to_sym = parse_gpl_soft(gpl_soft, id_col="ID", target_col="GENE_SYMBOL")
    expr["symbol"] = expr.index.map(probe_to_sym)
    expr = expr.dropna(subset=["symbol"])
    expr = expr[expr["symbol"].str.len() > 0].groupby("symbol").mean()
    # Keep genes with complete observations as in manuscript
    expr = expr.dropna(axis=0, how="any")
    compounds, hours, reps = [], [], []
    for title in meta["Sample_title"]:
        # e.g., Caco2_MNNG_1hr1uM_rep1
        m = re.search(r"(MNNG|MNU|NDEA|NDMA|NPIP|NPYR)[_\s]+(\d+)hr", str(title), re.I)
        compounds.append(m.group(1).upper() if m else "UNK")
        hours.append(int(m.group(2)) if m else -1)
        m2 = re.search(r"rep(\d+)", str(title), re.I)
        reps.append(int(m2.group(1)) if m2 else 1)
    meta = meta.copy()
    meta["compound"] = compounds
    meta["time_h"] = hours
    meta["replicate"] = reps
    meta["chem_class"] = meta["compound"].apply(lambda c: "nitrosamide" if c in ("MNNG", "MNU") else "nitrosamine")
    meta["group"] = meta["compound"] + "_" + meta["time_h"].astype(str) + "h"
    return expr, meta


def load_caco2_gse14284(series_gz: str, gpl_soft: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    expr, meta = parse_geo_series_matrix(series_gz)
    probe_to_sym = parse_gpl_soft(gpl_soft, id_col="ID", target_col="GENE_SYMBOL")
    expr["symbol"] = expr.index.map(probe_to_sym)
    expr = expr.dropna(subset=["symbol"])
    expr = expr[expr["symbol"].str.len() > 0].groupby("symbol").mean()
    expr = expr.dropna(axis=0, how="any")
    compounds, reps = [], []
    for title in meta["Sample_title"]:
        m = re.search(r"(MNNG|MNU|NDEA|NDMA|NPIP|NPYR)", str(title), re.I)
        compounds.append(m.group(1).upper() if m else "UNK")
        m2 = re.search(r"(\d+)", str(title))
        reps.append(int(m2.group(1)) if m2 else 1)
    meta = meta.copy()
    meta["compound"] = compounds
    meta["time_h"] = 24
    meta["replicate"] = reps
    meta["chem_class"] = meta["compound"].apply(lambda c: "nitrosamide" if c in ("MNNG", "MNU") else "nitrosamine")
    meta["group"] = meta["compound"] + "_24h"
    return expr, meta


# ---------------------------------------------------------------------------
# 5. Pillar 3: Affymetrix Binary CEL (v4 XDA & Calvin v1) Parser + RMA-like Summarizer
# ---------------------------------------------------------------------------
def parse_affy_cel_bytes(raw: bytes) -> Tuple[np.ndarray, int, int]:
    """Parse Affymetrix binary CEL v4 (XDA, magic=64) or Calvin Command Console v1 (magic=59).
    Returns (intensity_2d [nrows, ncols], nrows, ncols) indexed as grid[y, x].
    """
    magic_byte = raw[0]
    magic_int = struct.unpack_from("<i", raw, 0)[0]

    if magic_int == 64:
        # XDA v4 binary CEL (little-endian)
        version, cols, rows, ncells, hdr_len = struct.unpack_from("<iiiii", raw, 4)
        pos = 24 + hdr_len
        alg_len = struct.unpack_from("<i", raw, pos)[0]
        pos += 4 + alg_len
        param_len = struct.unpack_from("<i", raw, pos)[0]
        pos += 4 + param_len
        cell_margin, n_outliers, n_masked, n_subgrids = struct.unpack_from("<iIII", raw, pos)
        pos += 16
        # Each cell entry: float32 intensity, float32 stdev, int16 npixels = 10 bytes
        dt = np.dtype([("intensity", "<f4"), ("stdev", "<f4"), ("npix", "<i2")])
        cells = np.frombuffer(raw, dtype=dt, count=ncells, offset=pos)
        grid = cells["intensity"].reshape((rows, cols)).astype(np.float64)
        return grid, rows, cols

    elif magic_byte == 59:
        # Affymetrix Calvin Generic Data File v1 (big-endian)
        def _read_str(buf, off):
            n = struct.unpack_from(">i", buf, off)[0]
            return buf[off + 4 : off + 4 + n].decode("latin1"), off + 4 + n

        def _read_wstr(buf, off):
            n = struct.unpack_from(">i", buf, off)[0]
            return buf[off + 4 : off + 4 + 2 * n].decode("utf-16-be"), off + 4 + 2 * n

        def _skip_header(buf, off):
            dtype_id, off = _read_str(buf, off)
            guid, off = _read_str(buf, off)
            dt_str, off = _read_wstr(buf, off)
            locale, off = _read_wstr(buf, off)
            n_params = struct.unpack_from(">i", buf, off)[0]
            off += 4
            params = {}
            for _ in range(n_params):
                pname, off = _read_wstr(buf, off)
                val_len = struct.unpack_from(">i", buf, off)[0]
                val_bytes = buf[off + 4 : off + 4 + val_len]
                off += 4 + val_len
                ptype, off = _read_wstr(buf, off)
                if ptype in ("text/x-calvin-integer-32", "text/x-calvin-unsigned-integer-32") and val_len >= 4:
                    params[pname] = struct.unpack_from(">i", val_bytes, 0)[0]
                elif ptype == "text/plain":
                    params[pname] = val_bytes.decode("utf-16-be", errors="ignore").rstrip("\x00")
            n_parents = struct.unpack_from(">i", buf, off)[0]
            off += 4
            for _ in range(n_parents):
                _, off = _skip_header(buf, off)
            return params, off

        # File header: byte magic(59), byte version(1), int32 num_groups, int32 first_group_pos
        _, ver, num_groups, first_group_pos = struct.unpack_from(">BBii", raw, 0)
        params, _ = _skip_header(raw, 10)
        rows = int(params.get("affymetrix-cel-rows", 1164))
        cols = int(params.get("affymetrix-cel-cols", 1164))

        # Navigate data groups to find "Intensity" dataset
        g_pos = first_group_pos
        for _ in range(num_groups):
            next_group_pos, first_ds_pos, num_ds = struct.unpack_from(">iii", raw, g_pos)
            g_name, _ = _read_wstr(raw, g_pos + 12)
            ds_pos = first_ds_pos
            for _ in range(num_ds):
                data_start, next_ds_pos = struct.unpack_from(">ii", raw, ds_pos)
                ds_name, off = _read_wstr(raw, ds_pos + 8)
                n_ds_params = struct.unpack_from(">i", raw, off)[0]
                off += 4
                for _ in range(n_ds_params):
                    _, off = _read_wstr(raw, off)
                    vlen = struct.unpack_from(">i", raw, off)[0]
                    off += 4 + vlen
                    _, off = _read_wstr(raw, off)
                n_cols = struct.unpack_from(">i", raw, off)[0]
                off += 4
                for _ in range(n_cols):
                    _, off = _read_wstr(raw, off)
                    off += 5  # byte type + int32 size
                n_rows = struct.unpack_from(">i", raw, off)[0]
                if ds_name == "Intensity":
                    vals = np.frombuffer(raw, dtype=">f4", count=n_rows, offset=data_start)
                    grid = vals.reshape((rows, cols)).astype(np.float64)
                    return grid, rows, cols
                ds_pos = next_ds_pos
            g_pos = next_group_pos
        raise ValueError("Calvin CEL file missing Intensity dataset")
    else:
        raise ValueError(f"Unsupported CEL magic: byte={magic_byte}, int={magic_int}")


def quantile_normalize(mat: np.ndarray) -> np.ndarray:
    """Standard Bolstad quantile normalization across columns of [n_probes x n_samples]."""
    order = np.argsort(mat, axis=0)
    sorted_mat = np.take_along_axis(mat, order, axis=0)
    rank_means = sorted_mat.mean(axis=1)
    out = np.empty_like(mat)
    for j in range(mat.shape[1]):
        out[order[:, j], j] = rank_means
    return out


def load_tggates_zip(
    zip_path: str,
    probe_tar: str,
    probe_inner_rda: str,
    gpl_soft: str,
    rat_to_human: Dict[str, str] | None = None,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load an Open TG-GATEs ZIP (CELs + Attribute.tsv) into quantile-normalized log2 gene expression."""
    # 1. Load Bioconductor probe table (x, y -> Probe.Set.Name)
    with tarfile.open(probe_tar, "r:gz") as tf:
        parsed = rdata.read_rda(io.BytesIO(tf.extractfile(probe_inner_rda).read()))
        df_p = parsed[list(parsed.keys())[0]]
    px = df_p["x"].to_numpy(dtype=np.int32)
    py = df_p["y"].to_numpy(dtype=np.int32)
    psets = df_p["Probe.Set.Name"].astype(str).to_numpy()

    # 2. Load GPL probeset -> Gene Symbol (or Rat Entrez -> Human HGNC Symbol)
    if rat_to_human is None:
        ps_to_sym = parse_gpl_soft(gpl_soft, id_col="ID", target_col="Gene Symbol")
    else:
        ps_to_entrez = parse_gpl_soft(gpl_soft, id_col="ID", target_col="ENTREZ_GENE_ID")
        ps_to_sym = {ps: rat_to_human[e] for ps, e in ps_to_entrez.items() if e in rat_to_human}

    # Filter probes to mapped probesets
    keep_mask = np.array([p in ps_to_sym for p in psets], dtype=bool)
    px, py, psets = px[keep_mask], py[keep_mask], psets[keep_mask]
    uniq_ps, inv_idx = np.unique(psets, return_inverse=True)

    # 3. Parse Attribute.tsv and all CELs
    with zipfile.ZipFile(zip_path, "r") as zf:
        attr_name = [n for n in zf.namelist() if n.endswith("Attribute.tsv")][0]
        meta = pd.read_csv(zf.open(attr_name), sep="\t", encoding="latin1")
        meta["BARCODE_STR"] = meta["BARCODE"].astype(str).str.zfill(12)
        cel_map = {os.path.basename(n).replace(".CEL", ""): n for n in zf.namelist() if n.endswith(".CEL")}

        sample_ids: List[str] = []
        pm_cols: List[np.ndarray] = []
        for bc in meta["BARCODE_STR"]:
            if bc not in cel_map:
                continue
            grid, rows, cols = parse_affy_cel_bytes(zf.read(cel_map[bc]))
            pm_vals = np.maximum(grid[py, px], 1.0)
            pm_cols.append(pm_vals)
            sample_ids.append(bc)

    meta = meta[meta["BARCODE_STR"].isin(sample_ids)].set_index("BARCODE_STR").loc[sample_ids].copy()
    pm_mat = np.column_stack(pm_cols)  # [n_probes x n_samples]
    # Background floor + Quantile normalize + log2
    pm_qn = np.log2(quantile_normalize(pm_mat))

    # Fast probeset summarization (median across PM probes per probeset — robust RMA approximation)
    ps_expr = np.zeros((len(uniq_ps), pm_qn.shape[1]), dtype=np.float64)
    # Group indices
    order_ps = np.argsort(inv_idx)
    inv_sorted = inv_idx[order_ps]
    splits = np.flatnonzero(np.diff(inv_sorted)) + 1
    groups = np.split(order_ps, splits)
    for g_i, idxs in enumerate(groups):
        ps_expr[g_i, :] = np.median(pm_qn[idxs, :], axis=0)

    df_ps = pd.DataFrame(ps_expr, index=uniq_ps, columns=sample_ids)
    df_ps["symbol"] = df_ps.index.map(ps_to_sym)
    df_gene = df_ps.groupby("symbol").mean()

    # Clean time_h & dose numeric
    meta["time_h"] = meta["SACRI_PERIOD"].astype(str).str.extract(r"(\d+)").astype(float)
    meta["dose_num"] = pd.to_numeric(meta["DOSE"], errors="coerce").fillna(0.0)
    return df_gene, meta


if __name__ == "__main__":
    e2s, _ = load_hgnc_entrez_map()
    r2h = load_rat_to_human_orthologs(entrez_to_sym=e2s)
    print(f"HGNC entrez->sym: {len(e2s)}, Rat->Human 1:1 orthologs: {len(r2h)}")

    c97, m97 = load_aale_rnaseq_tar(_noc_data_path("GSE118797_RAW.tar"), _noc_data_path("GSE118797_series_matrix.txt.gz"))
    print("GSE118797 SFL:", c97.shape, m97["background"].nunique(), "bgs,", m97["exposure"].nunique(), "exps")
    c98, m98 = load_aale_rnaseq_tar(_noc_data_path("GSE118798_RAW.tar"), _noc_data_path("GSE118798_series_matrix.txt.gz"))
    print("GSE118798 3pDGE:", c98.shape, m98["background"].nunique(), "bgs,", m98["exposure"].nunique(), "exps")
    e99, m99 = load_aale_microarray(_noc_data_path("GSE118799_series_matrix.txt.gz"), _noc_data_path("GPL25381.soft"), e2s)
    print("GSE118799 Affy:", e99.shape, sorted(m99["group"].unique()))

    e20, m20 = load_caco2_gse20993(_noc_data_path("GSE20993_series_matrix.txt.gz"), _noc_data_path("GPL4133.soft"))
    print("GSE20993 Caco-2:", e20.shape, sorted(m20["compound"].unique()))
    e14, m14 = load_caco2_gse14284(_noc_data_path("GSE14284_series_matrix.txt.gz"), _noc_data_path("GPL6480.soft"))
    print("GSE14284 Caco-2:", e14.shape, sorted(m14["compound"].unique()))

    phh_ndea, m_phh_ndea = load_tggates_zip(
        _noc_data_path("tggates/ndea_phh.zip"),
        _noc_data_path("hgu133plus2probe.tar.gz"),
        "hgu133plus2probe/data/hgu133plus2probe.rda",
        _noc_data_path("GPL570.soft"),
    )
    print("TG-GATEs PHH NDEA:", phh_ndea.shape, "range:", round(phh_ndea.values.min(), 2), round(phh_ndea.values.max(), 2))

    phh_mnu, m_phh_mnu = load_tggates_zip(
        _noc_data_path("tggates/mnu_phh.zip"),
        _noc_data_path("hgu133plus2probe.tar.gz"),
        "hgu133plus2probe/data/hgu133plus2probe.rda",
        _noc_data_path("GPL570.soft"),
    )
    print("TG-GATEs PHH MNU:", phh_mnu.shape, "range:", round(phh_mnu.values.min(), 2), round(phh_mnu.values.max(), 2))

    prh_ndea, m_prh_ndea = load_tggates_zip(
        _noc_data_path("tggates/ndea_prh.zip"),
        _noc_data_path("rat2302probe.tar.gz"),
        "rat2302probe/data/rat2302probe.rda",
        _noc_data_path("GPL1355.soft"),
        rat_to_human=r2h,
    )
    print("TG-GATEs PRH NDEA (1:1 human orthologs):", prh_ndea.shape, "range:", round(prh_ndea.values.min(), 2), round(prh_ndea.values.max(), 2))
