"""Robust GEO series matrix, GPL probe-to-HGNC resolver, XLSX, MitoCarta, GTEx, HPA, Reactome, and AnAge loaders."""
from __future__ import annotations

import gzip
import io
import re
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from . import common, config


def _clean_symbol(raw: str) -> str:
    if not raw or pd.isna(raw):
        return ""
    s = str(raw).strip().strip('"')
    if not s or s in ("---", "NA", "nan", "None", "null"):
        return ""
    # Take first gene symbol if delimited by /// or // or ; or ,
    for sep in ("///", "//", ";", ",", " "):
        if sep in s:
            s = s.split(sep)[0].strip()
    return s.upper()


def parse_geo_series_matrix(gz_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, str]]:
    """Parse GEO series_matrix.txt.gz into (expr_df [probes x samples], meta_df [samples x fields], series_info)."""
    sample_fields: Dict[str, List[str]] = {}
    char_rows: List[List[str]] = []
    series_info: Dict[str, str] = {}
    data_lines: List[str] = []
    in_table = False

    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_table = False
                continue
            if in_table:
                data_lines.append(line)
                continue
            if line.startswith("!Series_"):
                parts = line.split("\t", 1)
                if len(parts) == 2:
                    key = parts[0].replace("!Series_", "")
                    val = parts[1].strip('"')
                    series_info[key] = (series_info.get(key, "") + " | " + val).strip(" |")
            elif line.startswith("!Sample_"):
                parts = line.split("\t")
                key = parts[0].replace("!Sample_", "")
                vals = [v.strip('"') for v in parts[1:]]
                if key == "characteristics_ch1":
                    char_rows.append(vals)
                else:
                    if key not in sample_fields:
                        sample_fields[key] = vals
                    else:
                        sample_fields[key] = [
                            f"{a} | {b}" for a, b in zip(sample_fields[key], vals)
                        ]

    # Build metadata DataFrame indexed by GSM accession
    gsms = sample_fields.get("geo_accession", [])
    n_samples = len(gsms)
    meta = pd.DataFrame(index=gsms)
    for k, vals in sample_fields.items():
        if len(vals) == n_samples:
            meta[k] = vals
    for idx, vals in enumerate(char_rows):
        if len(vals) == n_samples:
            meta[f"char_{idx}"] = vals
    # Combined text summary per sample for phenotype parsing
    text_cols = [c for c in meta.columns if c in ("title", "source_name_ch1", "description") or c.startswith("char_")]
    meta["combined_text"] = meta[text_cols].fillna("").agg(" ; ".join, axis=1)

    if len(data_lines) <= 1:
        return pd.DataFrame(), meta, series_info

    # Parse expression table
    buf = io.StringIO("\n".join(data_lines))
    expr = pd.read_csv(buf, sep="\t", index_col=0, low_memory=False)
    expr.index = expr.index.astype(str).str.strip('"')
    expr.columns = [str(c).strip('"') for c in expr.columns]
    # Convert to numeric
    expr = expr.apply(pd.to_numeric, errors="coerce")
    return expr, meta, series_info


def fetch_gpl_mapping(gpl_id: str) -> Dict[str, str]:
    """Download and parse GPL probe-ID -> HGNC symbol mapping from NCBI GEO."""
    gpl_id = gpl_id.strip().split()[0].split("|")[0].strip()
    cache_tsv = config.CACHE_DIR / f"{gpl_id}_probe_map.tsv.gz"
    if cache_tsv.exists() and cache_tsv.stat().st_size > 100:
        df = pd.read_csv(cache_tsv, sep="\t", dtype=str)
        return dict(zip(df["probe"], df["symbol"]))

    # Try annot.gz first (compact, curated), then soft.gz
    digits = re.sub(r"\D", "", gpl_id)
    prefix = f"GPL{digits[:-3]}nnn" if len(digits) > 3 else "GPLnnn"
    annot_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/annot/{gpl_id}.annot.gz"
    annot_dest = config.CACHE_DIR / f"{gpl_id}.annot.gz"
    res = common.download_file(annot_url, annot_dest, timeout=45, max_bytes=60 * 1024 * 1024)
    mapping: Dict[str, str] = {}

    if res["ok"]:
        mapping = _parse_gpl_table_gz(annot_dest, is_soft=False)
        annot_dest.unlink(missing_ok=True)
    if len(mapping) < 5000:
        cgi_url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl_id}&targ=self&form=text&view=data"
        cgi_dest = config.CACHE_DIR / f"{gpl_id}_table.txt"
        res_cgi = common.download_file(cgi_url, cgi_dest, timeout=60, max_bytes=80 * 1024 * 1024)
        if res_cgi["ok"]:
            mapping = _parse_gpl_table_plain(cgi_dest)
            cgi_dest.unlink(missing_ok=True)

    if mapping:
        pd.DataFrame(list(mapping.items()), columns=["probe", "symbol"]).to_csv(
            cache_tsv, sep="\t", index=False, compression="gzip"
        )
    return mapping


def _parse_gpl_table_gz(gz_path: Path, is_soft: bool) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    in_table = False
    header: List[str] = []
    id_col = 0
    sym_col: Optional[int] = None
    gene_assign_col: Optional[int] = None

    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = []
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.split("\t")
            if not header:
                header = parts
                low = [h.lower().strip() for h in header]
                for i, h in enumerate(low):
                    if h in ("id", "id_ref", "probe_id"):
                        id_col = i
                        break
                for cand in (
                    "gene symbol",
                    "gene_symbol",
                    "symbol",
                    "ilmn_gene",
                    "hgnc_symbol",
                    "genename",
                    "gene_name",
                    "orf",
                    "gene",
                ):
                    for i, h in enumerate(low):
                        if h == cand:
                            sym_col = i
                            break
                    if sym_col is not None:
                        break
                if sym_col is None:
                    for i, h in enumerate(low):
                        if "symbol" in h:
                            sym_col = i
                            break
                for i, h in enumerate(low):
                    if "gene_assignment" in h or "mrna_assignment" in h:
                        gene_assign_col = i
                        break
                continue
            if len(parts) <= id_col:
                continue
            probe = parts[id_col].strip().strip('"')
            sym = ""
            if sym_col is not None and len(parts) > sym_col:
                sym = _clean_symbol(parts[sym_col])
            elif gene_assign_col is not None and len(parts) > gene_assign_col:
                # Affymetrix gene_assignment format: ACC // SYMBOL // DESC
                ga = parts[gene_assign_col]
                segs = [s.strip() for s in ga.split("//")]
                if len(segs) >= 2:
                    sym = _clean_symbol(segs[1])
            if probe and sym:
                mapping[probe] = sym
    return mapping


def load_geo_gene_matrix(accession: str) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Load cached GEO series matrix and map probes to HGNC gene symbols (median collapse)."""
    gz_path = config.CACHE_DIR / f"{accession}_series_matrix.txt.gz"
    if not gz_path.exists():
        return pd.DataFrame(), pd.DataFrame(), {"error": "file_not_found"}

    cache_gene = config.CACHE_DIR / f"{accession}_gene_expr.parquet"
    expr_raw, meta, info = parse_geo_series_matrix(gz_path)
    gpl = info.get("platform_id", "").split("|")[0].strip()

    if expr_raw.empty:
        return pd.DataFrame(), meta, {"gpl": gpl, "metadata_only": True, "n_samples": len(meta)}

    # Check if index already looks like HGNC gene symbols
    idx_sample = [str(x).upper() for x in expr_raw.index[:200]]
    known_genes = {"ACTB", "GAPDH", "MRPL34", "MRPL15", "TNF", "BDNF", "SIRT1", "ACHE", "SYN2", "NR3C1"}
    if len(known_genes.intersection(set(expr_raw.index.str.upper()))) >= 3:
        gene_df = expr_raw.copy()
        gene_df.index = gene_df.index.str.upper()
        gene_df = gene_df.groupby(level=0).median()
        return gene_df, meta, {"gpl": gpl, "metadata_only": False, "mapped_via": "native_symbol", "n_genes": len(gene_df), "n_samples": gene_df.shape[1]}

    if cache_gene.exists():
        gene_df = pd.read_parquet(cache_gene)
        return gene_df, meta, {"gpl": gpl, "metadata_only": False, "mapped_via": "cached_parquet", "n_genes": len(gene_df), "n_samples": gene_df.shape[1]}

    probe_map = fetch_gpl_mapping(gpl) if gpl else {}
    if not probe_map:
        return pd.DataFrame(), meta, {"gpl": gpl, "metadata_only": False, "mapped_via": "unmapped", "n_probes": len(expr_raw), "n_samples": expr_raw.shape[1]}

    symbols = expr_raw.index.map(lambda p: probe_map.get(str(p), ""))
    valid = symbols != ""
    sub = expr_raw.loc[valid].copy()
    sub.index = symbols[valid]
    gene_df = sub.groupby(level=0).median()

    # Log2-transform if raw linear scale (99th percentile > 50)
    vals = gene_df.to_numpy(dtype=float)
    finite = vals[np.isfinite(vals)]
    if len(finite) > 0 and float(np.percentile(finite, 99)) > 50.0 and float(np.min(finite)) >= 0.0:
        gene_df = np.log2(gene_df.clip(lower=0.0) + 1.0)

    try:
        gene_df.to_parquet(cache_gene)
    except Exception:
        pass
    return gene_df, meta, {"gpl": gpl, "metadata_only": False, "mapped_via": gpl, "n_genes": len(gene_df), "n_samples": gene_df.shape[1]}


def load_gse275334_xlsx() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE275334 ME/CFS, Long COVID, and healthy controls normalized PBMC XLSX."""
    path = config.CACHE_DIR / "GSE275334_File_1_Normalised.xlsx"
    if not path.exists():
        return pd.DataFrame(), pd.DataFrame()
    df = pd.read_excel(path, sheet_name=0)
    # Identify gene symbol column
    gene_col = None
    for c in df.columns[:5]:
        cl = str(c).lower()
        if any(k in cl for k in ("symbol", "gene", "hgnc", "name", "unnamed: 0")):
            gene_col = c
            break
    if gene_col is None:
        gene_col = df.columns[0]
    df[gene_col] = df[gene_col].astype(str).map(_clean_symbol)
    df = df[df[gene_col] != ""].copy()
    num_cols = [c for c in df.columns if c != gene_col and str(c).lower() not in ("geneid", "gene_id", "ensembl", "accession")]
    expr = df.set_index(gene_col)[num_cols].apply(pd.to_numeric, errors="coerce")
    expr = expr.dropna(axis=1, how="all")
    expr = expr.groupby(level=0).median()
    # Log2 if linear scale
    vals = expr.to_numpy(dtype=float)
    fin = vals[np.isfinite(vals)]
    if len(fin) > 0 and float(np.percentile(fin, 99)) > 50.0 and float(np.min(fin)) >= 0.0:
        expr = np.log2(expr.clip(lower=0.0) + 1.0)
    meta = pd.DataFrame(index=expr.columns)
    meta["sample_id"] = expr.columns.astype(str)
    groups = []
    for s in meta["sample_id"]:
        su = s.upper()
        if "LC" in su or "LONG" in su or "COVID" in su or "PASC" in su:
            groups.append("LongCOVID")
        elif "ME" in su or "CFS" in su:
            groups.append("ME_CFS")
        elif "HC" in su or "CTRL" in su or "CON" in su or "HEALTHY" in su:
            groups.append("Control")
        else:
            groups.append("Unknown")
    meta["group"] = groups
    return expr, meta


def load_gse157988_nmn_xlsx() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE157988 skeletal muscle NMN RCT counts XLSX and normalize to log2(CPM+1)."""
    path = config.CACHE_DIR / "GSE157988_NMN_all.gene_counts.xlsx"
    if not path.exists():
        return pd.DataFrame(), pd.DataFrame()
    df = pd.read_excel(path, sheet_name=0)
    sym_col = None
    for c in df.columns[:6]:
        if any(k in str(c).lower() for k in ("symbol", "gene_name", "external_gene", "hgnc")):
            sym_col = c
            break
    if sym_col is None:
        sym_col = df.columns[1] if len(df.columns) > 1 and str(df.iloc[0, 0]).startswith("ENSG") else df.columns[0]
    df[sym_col] = df[sym_col].astype(str).map(_clean_symbol)
    df = df[df[sym_col] != ""].copy()
    # Identify numeric sample columns
    sample_cols = []
    for c in df.columns:
        if c == sym_col or str(c).lower() in ("ensembl", "gene_id", "ensembl_gene_id", "chr", "length", "biotype", "description"):
            continue
        ser = pd.to_numeric(df[c], errors="coerce")
        if ser.notna().mean() > 0.8:
            sample_cols.append(c)
    counts = df.set_index(sym_col)[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    counts = counts.groupby(level=0).sum()
    lib = counts.sum(axis=0).replace(0, np.nan)
    cpm = counts.div(lib, axis=1) * 1e6
    expr = np.log2(cpm + 1.0)
    meta = pd.DataFrame(index=expr.columns)
    meta["sample_id"] = expr.columns.astype(str)
    return expr, meta


def load_mitocarta3() -> pd.DataFrame:
    path = config.CACHE_DIR / "Human.MitoCarta3.0.xls"
    if not path.exists():
        return pd.DataFrame()
    xl = pd.ExcelFile(path)
    sheet = "A Human MitoCarta3.0" if "A Human MitoCarta3.0" in xl.sheet_names else xl.sheet_names[0]
    df = pd.read_excel(xl, sheet_name=sheet)
    if "Symbol" in df.columns:
        df["Symbol"] = df["Symbol"].astype(str).str.upper().str.strip()
    return df


def load_gtex_v10_median() -> pd.DataFrame:
    path = config.CACHE_DIR / "GTEx_v10_gene_median_tpm.gct.gz"
    if not path.exists():
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t", skiprows=2, low_memory=False)
    if "Description" in df.columns:
        df["Description"] = df["Description"].astype(str).str.upper().str.strip()
        num_cols = [c for c in df.columns if c not in ("Name", "Description")]
        df = df.groupby("Description")[num_cols].median()
    return df


def load_hpa_brain() -> pd.DataFrame:
    path = config.CACHE_DIR / "rna_brain_gtex.tsv.zip"
    if not path.exists():
        return pd.DataFrame()
    with zipfile.ZipFile(path) as zf:
        tsv_name = [n for n in zf.namelist() if n.endswith(".tsv")][0]
        with zf.open(tsv_name) as f:
            df = pd.read_csv(f, sep="\t", low_memory=False)
    if "Gene name" in df.columns:
        df["Gene name"] = df["Gene name"].astype(str).str.upper().str.strip()
    return df


def load_anage() -> pd.DataFrame:
    path = config.CACHE_DIR / "anage_dataset.zip"
    if not path.exists():
        return pd.DataFrame()
    with zipfile.ZipFile(path) as zf:
        txt_name = [n for n in zf.namelist() if n.endswith(".txt") or n.endswith(".tsv")][0]
        with zf.open(txt_name) as f:
            df = pd.read_csv(f, sep="\t", low_memory=False)
    return df


def load_reactome_gmt() -> Dict[str, List[str]]:
    path = config.CACHE_DIR / "ReactomePathways.gmt.zip"
    if not path.exists():
        return {}
    pathways: Dict[str, List[str]] = {}
    with zipfile.ZipFile(path) as zf:
        gmt_name = [n for n in zf.namelist() if n.endswith(".gmt")][0]
        with zf.open(gmt_name) as f:
            for raw in f:
                parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("\t")
                if len(parts) >= 3:
                    pathways[parts[0]] = [g.upper() for g in parts[2:] if g]
    return pathways


def _parse_gpl_table_plain(txt_path: Path) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    in_table = False
    header: List[str] = []
    id_col = 0
    sym_col: Optional[int] = None
    with txt_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = []
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.split("\t")
            if not header:
                header = parts
                low = [h.lower().strip() for h in header]
                for i, h in enumerate(low):
                    if h in ("id", "id_ref", "probe_id"):
                        id_col = i
                        break
                for cand in ("gene_symbol", "gene symbol", "symbol", "genename", "ilmn_gene", "hgnc_symbol", "orf"):
                    for i, h in enumerate(low):
                        if h == cand:
                            sym_col = i
                            break
                    if sym_col is not None:
                        break
                if sym_col is None:
                    for i, h in enumerate(low):
                        if "symbol" in h:
                            sym_col = i
                            break
                continue
            if len(parts) <= id_col or sym_col is None or len(parts) <= sym_col:
                continue
            probe = parts[id_col].strip().strip('"')
            sym = _clean_symbol(parts[sym_col])
            if probe and sym:
                mapping[probe] = sym
    return mapping
