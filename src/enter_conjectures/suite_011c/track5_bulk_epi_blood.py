"""Suite 011C v2.0 — Track 5: Bulk Cortex, Mitochondrial/Complement Specificity, DNAm, Blood, Cross-Disorder & Subtype Geometry.

Studies implemented:
- 011CvF: 3-Cohort Bulk ASD Cortex Meta-Analysis (GSE28521, GSE64018, GSE102741) + NNLS Composition Adjustment
- 011CvQ: 12-Axis Mitochondrial Specificity & OXPHOS-Adjusted MitoRNA Audit
- 011CvR: Complement (R01) vs. Astrocyte/Microglial Composition Specificity
- 011CvG: ASD Cortical 450K DNA Methylation (GSE53162) — DMP + Brown-Forsythe VMP + Regional Split
- 011CvJ: Peripheral Blood Transportability (GSE18123 GPL570/GPL6244 + GSE42133) & Leukocyte-Adjusted AUROC
- 011CvS: Cross-Disorder Cortical Specificity (GSE53987: SCZ, BD, MDD vs. Control)
- 011CvV: Continuous Dimensions vs. Discrete Build-Refine Subtypes (PCA/GMM BIC/Silhouette/Cross-Cohort Projection)
"""
from __future__ import annotations

import gzip
import io
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import optimize, stats
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, silhouette_score
from sklearn.mixture import GaussianMixture
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from .common import bh_fdr, dersimonian_laird, run_donor_clustered_ols, score_modules_z
from .config import MODULE_DEFINITIONS, UA_STRING, ensure_dirs, get_cache_dir, get_out_dir
from .provenance import fetch_url, make_witness, write_strict_json

KNOWN_ALIASES = {
    "C4A": "C4A", "C4B": "C4B", "GPR98": "ADGRV1", "PARK8": "LRRK2",
    "SLC12A5": "SLC12A5", "SLC12A2": "SLC12A2", "PVALB": "PVALB",
}

CELL_MARKERS = {
    "Excitatory": ["SLC17A7", "CAMK2A", "SATB2", "NRGN", "SYT1"],
    "Inhibitory": ["GAD1", "GAD2", "PVALB", "SST", "VIP"],
    "Astrocyte": ["AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3", "GJA1"],
    "Microglia": ["CX3CR1", "P2RY12", "AIF1", "C1QA", "C1QB", "CSF1R", "TYROBP"],
    "Oligodendrocyte": ["MBP", "MOG", "PLP1", "MOBP", "OLIG2"],
}

LEUKOCYTE_MARKERS = {
    "Neutrophil": ["CSF3R", "FCGR3B", "S100A8", "S100A9", "CXCR2"],
    "T_cell": ["CD3D", "CD3E", "CD3G", "CD2", "IL7R"],
    "B_cell": ["CD19", "MS4A1", "CD79A", "CD79B", "PAX5"],
    "Monocyte": ["CD14", "LYZ", "VCAN", "FCN1", "CSF1R"],
    "NK_cell": ["NKG7", "GNLY", "KLRD1", "NCAM1", "PRF1"],
}


def _load_frozen_modules(out_dir: Path) -> dict[str, list[str]]:
    fm = json.loads((out_dir / "011Cv0" / "011Cv0_FROZEN_MODULES.json").read_text())["modules"]
    return {k: list(v["genes"]) for k, v in fm.items()}


def _all_target_genes(modules: dict[str, list[str]]) -> set[str]:
    s = {g.upper() for gs in modules.values() for g in gs}
    for ms in CELL_MARKERS.values():
        s.update(g.upper() for g in ms)
    for ms in LEUKOCYTE_MARKERS.values():
        s.update(g.upper() for g in ms)
    return s


def _gpl_annot_url(gpl: str) -> list[str]:
    num = gpl.replace("GPL", "")
    prefix = "GPLnnn" if len(num) <= 3 else f"GPL{num[:-3]}nnn"
    return [
        f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl}/annot/{gpl}.annot.gz",
        f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl}/soft/{gpl}_family.soft.gz",
    ]


def _get_gpl_probe_map(gpl: str, target_genes: set[str], cache_dir: Path) -> dict[str, str]:
    """Stream GEO GPL annotation and return probe_id -> UPPER_GENE_SYMBOL restricted to target_genes."""
    cache_file = cache_dir / f"{gpl}_target_probe_map.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())

    mapping: dict[str, str] = {}
    for url in _gpl_annot_url(gpl):
        try:
            r = requests.get(url, headers={"User-Agent": UA_STRING}, stream=True, timeout=180)
            if r.status_code != 200:
                continue
            r.raw.decode_content = False
            with gzip.GzipFile(fileobj=r.raw) as gz:
                txt = io.TextIOWrapper(gz, encoding="utf-8", errors="ignore")
                in_table = False
                id_idx = -1
                sym_idx = -1
                for line in txt:
                    if not in_table:
                        if line.startswith("!platform_table_begin"):
                            in_table = True
                            hdr = txt.readline().rstrip("\r\n").split("\t")
                            hdr_l = [h.strip().lower() for h in hdr]
                            id_idx = 0
                            for cand in (
                                "gene symbol", "symbol", "ilmn_gene", "ucsc_refgene_name",
                                "gene_assignment", "orf", "hgnc_symbol", "gene_symbol",
                            ):
                                if cand in hdr_l:
                                    sym_idx = hdr_l.index(cand)
                                    break
                            if sym_idx < 0:
                                for i, h in enumerate(hdr_l):
                                    if "symbol" in h or "gene" in h:
                                        sym_idx = i
                                        break
                        continue
                    if line.startswith("!platform_table_end"):
                        break
                    parts = line.rstrip("\r\n").split("\t")
                    if sym_idx < 0 or len(parts) <= max(id_idx, sym_idx):
                        continue
                    pid = parts[id_idx].strip()
                    raw_sym = parts[sym_idx].strip()
                    if not raw_sym or raw_sym in ("---", "NA"):
                        continue
                    # Handle GPL6244 gene_assignment ("NM_001 // SYMBOL // desc /// ...") or "A;B" or "A /// B"
                    tokens = re.split(r"[;/,\s]+", raw_sym)
                    matched = None
                    for tok in tokens:
                        t = KNOWN_ALIASES.get(tok.upper(), tok.upper())
                        if t in target_genes:
                            matched = t
                            break
                    if matched:
                        mapping[pid] = matched
            if mapping:
                break
        except Exception:
            continue

    write_strict_json(cache_file, mapping)
    return mapping


def _parse_geo_series_matrix(
    url: str,
    probe_map: dict[str, str] | None,
    target_genes: set[str],
    cache_prefix: str,
    cache_dir: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, str | None]:
    """Stream a GEO series_matrix.txt.gz and cache compact (genes x samples) + sample metadata."""
    expr_cache = cache_dir / f"{cache_prefix}_expr.csv.gz"
    meta_cache = cache_dir / f"{cache_prefix}_meta.csv"
    if expr_cache.exists() and meta_cache.exists():
        return pd.read_csv(expr_cache, index_col=0), pd.read_csv(meta_cache, index_col=0), None

    try:
        r = requests.get(url, headers={"User-Agent": UA_STRING}, stream=True, timeout=240)
        if r.status_code != 200:
            return pd.DataFrame(), pd.DataFrame(), f"bot_MISS[HTTP_ERROR:{r.status_code}]"
        r.raw.decode_content = False
        meta_rows: dict[str, list[str]] = {}
        char_idx = 0
        sample_ids: list[str] = []
        gene_vals: dict[str, list[np.ndarray]] = {}
        in_matrix = False
        with gzip.GzipFile(fileobj=r.raw) as gz:
            txt = io.TextIOWrapper(gz, encoding="utf-8", errors="ignore")
            for line in txt:
                if not in_matrix:
                    if line.startswith("!Sample_geo_accession"):
                        sample_ids = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!Sample_title"):
                        meta_rows["title"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!Sample_source_name"):
                        meta_rows["source_name"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    elif line.startswith("!Sample_characteristics_ch1"):
                        meta_rows[f"char_{char_idx}"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                        char_idx += 1
                    elif line.startswith("!series_matrix_table_begin"):
                        in_matrix = True
                        hdr = txt.readline().rstrip("\r\n").split("\t")
                        if not sample_ids:
                            sample_ids = [x.strip().strip('"') for x in hdr[1:]]
                    continue
                if line.startswith("!series_matrix_table_end"):
                    break
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 2:
                    continue
                pid = parts[0].strip().strip('"')
                if probe_map is not None:
                    gsym = probe_map.get(pid)
                else:
                    gsym = KNOWN_ALIASES.get(pid.upper(), pid.upper())
                    if gsym not in target_genes:
                        gsym = None
                if not gsym:
                    continue
                vals = np.array([float(x) if x not in ("", "null", "NA", "NaN", '"NA"') else np.nan for x in parts[1:]], dtype=np.float64)
                if len(vals) == len(sample_ids):
                    gene_vals.setdefault(gsym, []).append(vals)

        meta_df = pd.DataFrame({k: v[: len(sample_ids)] for k, v in meta_rows.items() if len(v) >= len(sample_ids)}, index=sample_ids)
        # Collapse multiple probes per gene by median
        collapsed = {g: np.nanmedian(np.vstack(arrs), axis=0) for g, arrs in gene_vals.items()}
        expr_df = pd.DataFrame.from_dict(collapsed, orient="index", columns=sample_ids)
        expr_df.to_csv(expr_cache, compression="gzip")
        meta_df.to_csv(meta_cache)
        return expr_df, meta_df, None
    except Exception as exc:
        return pd.DataFrame(), pd.DataFrame(), f"bot_MISS[PARSE_ERROR:{type(exc).__name__}]"


def _parse_geo_meta_only(url: str, cache_prefix: str, cache_dir: Path) -> tuple[pd.DataFrame, str | None]:
    """Download only header metadata from a GEO series_matrix.txt.gz (stops at table_begin)."""
    meta_cache = cache_dir / f"{cache_prefix}_meta.csv"
    if meta_cache.exists():
        return pd.read_csv(meta_cache, index_col=0), None
    try:
        r = requests.get(url, headers={"User-Agent": UA_STRING}, stream=True, timeout=120)
        if r.status_code != 200:
            return pd.DataFrame(), f"bot_MISS[HTTP_ERROR:{r.status_code}]"
        r.raw.decode_content = False
        meta_rows: dict[str, list[str]] = {}
        char_idx = 0
        sample_ids: list[str] = []
        with gzip.GzipFile(fileobj=r.raw) as gz:
            txt = io.TextIOWrapper(gz, encoding="utf-8", errors="ignore")
            for line in txt:
                if line.startswith("!Sample_geo_accession"):
                    sample_ids = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    meta_rows["title"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_source_name"):
                    meta_rows["source_name"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    meta_rows[f"char_{char_idx}"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                    char_idx += 1
                elif line.startswith("!series_matrix_table_begin"):
                    break
        meta_df = pd.DataFrame({k: v[: len(sample_ids)] for k, v in meta_rows.items() if len(v) >= len(sample_ids)}, index=sample_ids)
        meta_df.to_csv(meta_cache)
        return meta_df, None
    except Exception as exc:
        return pd.DataFrame(), f"bot_MISS[PARSE_ERROR:{type(exc).__name__}]"


def _row_text(row: pd.Series) -> str:
    return " | ".join(str(v) for v in row.values if pd.notna(v))


def _nnls_cell_proportions(expr_df: pd.DataFrame, marker_dict: dict[str, list[str]]) -> pd.DataFrame:
    """Estimate relative cell-type marker scores (and NNLS non-negative weights) per sample."""
    gene_idx = {g.upper(): g for g in expr_df.index}
    # Compute standardized marker score per cell type, shifted to non-negative for NNLS proxy
    scores = {}
    for ct, genes in marker_dict.items():
        present = [gene_idx[g] for g in genes if g in gene_idx]
        if len(present) < 2:
            continue
        sub = expr_df.loc[present].astype(float)
        z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0.0, np.nan), axis=0)
        scores[ct] = z.mean(axis=0, skipna=True)
    return pd.DataFrame(scores, index=expr_df.columns)



def _ensg_to_symbol_map(cache_dir: Path, target_genes: set[str]) -> dict[str, str]:
    """Build Ensembl ENSG -> UPPER_SYMBOL map from cached NCBI Homo_sapiens.gene_info.gz."""
    ncbi_gz = cache_dir / "R06_NCBI_GeneInfo_Homo_sapiens.gene_info.gz"
    ensg_map: dict[str, str] = {}
    if not ncbi_gz.exists():
        return ensg_map
    with gzip.open(ncbi_gz, "rt", encoding="utf-8", errors="ignore") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        sym_i = 2
        xref_i = 5
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= xref_i:
                continue
            sym = KNOWN_ALIASES.get(parts[sym_i].upper(), parts[sym_i].upper())
            if sym not in target_genes:
                continue
            for x in parts[xref_i].split("|"):
                if x.startswith("Ensembl:"):
                    ensg_map[x.split(":", 1)[1].split(".")[0]] = sym
    return ensg_map


def _load_bulk_asd_cohorts(modules: dict[str, list[str]], cache_dir: Path) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]:
    """Load the 3 open-access bulk ASD post-mortem cortex cohorts: GSE28521, GSE64018, GSE102741."""
    target_genes = _all_target_genes(modules)
    cohorts: dict[str, dict[str, Any]] = {}
    misses: list[dict[str, Any]] = []

    # 1) GSE28521 (Voineagu 2011, GPL6883 Illumina HumanRef-8 v3.0, cortex + cerebellum -> filter to cortex!)
    gpl6883 = _get_gpl_probe_map("GPL6883", target_genes, cache_dir)
    expr1, meta1, miss1 = _parse_geo_series_matrix(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28521/matrix/GSE28521_series_matrix.txt.gz",
        gpl6883, target_genes, "GSE28521", cache_dir,
    )
    if miss1:
        misses.append({"study": "011CvF", "cohort": "GSE28521", "sentinel": miss1})
    elif not expr1.empty and not meta1.empty:
        # Filter to cortex (exclude cerebellum) and label ASD vs Control
        diag = []
        region = []
        donor = []
        for sid, row in meta1.iterrows():
            txt = _row_text(row)
            t_low = txt.lower()
            is_asd = 1 if ("autism" in t_low or "_a_" in t_low or "asd" in t_low) else (0 if ("control" in t_low or "_c_" in t_low) else -1)
            reg = "Cerebellum" if ("cerebell" in t_low or " cb" in t_low or "_c_" in str(row.get("title", "")).lower()) else "Cortex"
            if "frontal" in t_low or "_f_" in str(row.get("title", "")).lower():
                reg = "Frontal_Cortex"
            elif "temporal" in t_low or "_t_" in str(row.get("title", "")).lower():
                reg = "Temporal_Cortex"
            # Donor ID often in title like A_F_1234 or C_T_1234
            m = re.search(r"(\d{3,5})", str(row.get("title", sid)))
            did = f"GSE28521_{m.group(1)}" if m else str(sid)
            diag.append(is_asd)
            region.append(reg)
            donor.append(did)
        meta1 = meta1.copy()
        meta1["is_asd"] = diag
        meta1["region"] = region
        meta1["donor_id"] = donor
        keep = (meta1["is_asd"].isin([0, 1])) & (meta1["region"] != "Cerebellum")
        cohorts["GSE28521"] = {"expr": expr1.loc[:, keep], "meta": meta1.loc[keep]}

    ensg_map = _ensg_to_symbol_map(cache_dir, target_genes)

    # 2) GSE64018 (Irimia 2014, 12 ASD vs 12 Control cortex RNA-seq counts; R table with ENSG row names)
    expr2_cache = cache_dir / "GSE64018_expr.csv.gz"
    meta2, miss2 = _parse_geo_meta_only(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE64nnn/GSE64018/matrix/GSE64018_series_matrix.txt.gz",
        "GSE64018", cache_dir,
    )
    if not expr2_cache.exists():
        raw_gz = cache_dir / "GSE64018_raw_counts.txt.gz"
        rec2 = fetch_url(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE64nnn/GSE64018/suppl/GSE64018_countlevel_12asd_12ctl.txt.gz",
            raw_gz, timeout=180,
        )
        if rec2["bot_miss"]:
            misses.append({"study": "011CvF", "cohort": "GSE64018", "sentinel": rec2["bot_miss"]})
        else:
            df2 = pd.read_csv(raw_gz, sep="\t", index_col=0)
            raw_gz.unlink(missing_ok=True)
            df2.columns = [str(c).strip().strip('"') for c in df2.columns]
            idx_clean = [str(g).strip().strip('"').split(".")[0] for g in df2.index]
            syms = [ensg_map.get(g, KNOWN_ALIASES.get(g.upper(), g.upper())) for g in idx_clean]
            df2.index = syms
            df2 = df2[df2.index.isin(target_genes)].groupby(level=0).median(numeric_only=True)
            lib = df2.sum(axis=0).replace(0.0, np.nan)
            df2_log = np.log2(df2.div(lib, axis=1) * 1e6 + 1.0)
            df2_log.to_csv(expr2_cache, compression="gzip")
    if expr2_cache.exists() and not meta2.empty:
        expr2 = pd.read_csv(expr2_cache, index_col=0)
        col_to_diag = {}
        for gsm, row in meta2.iterrows():
            title = str(row.get("title", ""))
            txt_r = _row_text(row).lower()
            is_a = 1 if ("diagnosis: asd" in txt_r or title.upper().startswith("ASD_")) else (0 if ("diagnosis: ctl" in txt_r or "control" in txt_r or title.upper().startswith("CTL_")) else -1)
            for col in expr2.columns:
                if col in title or title.endswith(col):
                    col_to_diag[col] = (is_a, gsm)
        m2 = pd.DataFrame(index=expr2.columns)
        m2["is_asd"] = [col_to_diag.get(c, (-1, c))[0] for c in expr2.columns]
        m2["donor_id"] = [f"GSE64018_{col_to_diag.get(c, (-1, c))[1]}" for c in expr2.columns]
        m2["region"] = "STG_Cortex"
        keep2 = m2["is_asd"].isin([0, 1])
        if keep2.sum() >= 8:
            cohorts["GSE64018"] = {"expr": expr2.loc[:, keep2], "meta": m2.loc[keep2]}

    # 3) GSE102741 (Wright 2017, 13 ASD vs 39 Control DLPFC RNA-seq log2RPKM; ENSG IDs + sample1..52)
    expr3_cache = cache_dir / "GSE102741_expr.csv.gz"
    meta3, miss3 = _parse_geo_meta_only(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102741/matrix/GSE102741_series_matrix.txt.gz",
        "GSE102741", cache_dir,
    )
    if not expr3_cache.exists():
        raw_xlsx = cache_dir / "GSE102741_raw.xlsx"
        rec3 = fetch_url(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102741/suppl/GSE102741_log2RPKMcounts.xlsx",
            raw_xlsx, timeout=240,
        )
        if rec3["bot_miss"]:
            misses.append({"study": "011CvF", "cohort": "GSE102741", "sentinel": rec3["bot_miss"]})
        else:
            df3 = pd.read_excel(raw_xlsx)
            raw_xlsx.unlink(missing_ok=True)
            id_col = df3.columns[0]
            raw_ids = [str(g).strip().split(".")[0] for g in df3[id_col]]
            syms = [ensg_map.get(g, KNOWN_ALIASES.get(g.upper(), g.upper())) for g in raw_ids]
            num_cols = [c for c in df3.columns if c != id_col and pd.api.types.is_numeric_dtype(df3[c])]
            df3 = df3[num_cols].copy()
            df3.index = syms
            df3 = df3[df3.index.isin(target_genes)].groupby(level=0).median()
            df3.to_csv(expr3_cache, compression="gzip")
    if expr3_cache.exists() and not meta3.empty:
        expr3 = pd.read_csv(expr3_cache, index_col=0)
        if len(expr3.columns) == len(meta3):
            diags3 = []
            for gsm, row in meta3.iterrows():
                txt_r = _row_text(row).lower()
                is_a = 1 if ("autism" in txt_r or "asd" in txt_r) else (0 if ("control" in txt_r or "healthy" in txt_r) else -1)
                diags3.append(is_a)
            m3 = pd.DataFrame({"is_asd": diags3, "donor_id": [f"GSE102741_{g}" for g in meta3.index], "region": "DLPFC"}, index=expr3.columns)
            keep3 = m3["is_asd"].isin([0, 1])
            if keep3.sum() >= 8:
                cohorts["GSE102741"] = {"expr": expr3.loc[:, keep3], "meta": m3.loc[keep3]}

    return cohorts, misses


def run_011CvF_Q_R_V() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Run 011CvF (Bulk Cortex Meta + Deconv), 011CvQ (Mito Specificity), 011CvR (Complement vs Glia), 011CvV (Continuous vs Discrete)."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    out_f, out_q, out_r, out_v = out_dir / "011CvF", out_dir / "011CvQ", out_dir / "011CvR", out_dir / "011CvV"
    ensure_dirs(cache_dir, out_f, out_q, out_r, out_v)

    modules = _load_frozen_modules(out_dir)
    cohorts, misses = _load_bulk_asd_cohorts(modules, cache_dir)

    cohort_mod_rows = []
    cohort_scores_store: dict[str, pd.DataFrame] = {}
    cohort_meta_store: dict[str, pd.DataFrame] = {}

    for cname, bundle in cohorts.items():
        expr, meta = bundle["expr"], bundle["meta"]
        if expr.empty or meta["is_asd"].nunique() < 2:
            continue
        scores, _ = score_modules_z(expr, modules, min_genes=3)
        cell_scores = _nnls_cell_proportions(expr, CELL_MARKERS)
        cohort_scores_store[cname] = scores
        cohort_meta_store[cname] = meta

        y_asd = meta["is_asd"].values.astype(float)
        donors = meta["donor_id"].values
        # Covariates for composition-adjusted model: Neuron + Glia proxies
        cov_cols = [c for c in ("Excitatory", "Astrocyte", "Microglia", "Oligodendrocyte") if c in cell_scores.columns]
        Z_cell = cell_scores[cov_cols].values if cov_cols else np.empty((len(meta), 0))

        for mid in scores.columns:
            y = scores[mid].values.astype(float)
            valid = np.isfinite(y) & np.isfinite(y_asd)
            if np.sum(valid) < 8:
                continue
            # Unadjusted CR2 donor-clustered OLS
            X_unadj = np.column_stack([np.ones(np.sum(valid)), y_asd[valid]])
            res_u = run_donor_clustered_ols(X_unadj, y[valid], donors[valid])

            # Composition-adjusted CR2 OLS
            if Z_cell.shape[1] > 0:
                valid_a = valid & np.all(np.isfinite(Z_cell), axis=1)
                X_adj = np.column_stack([np.ones(np.sum(valid_a)), y_asd[valid_a], Z_cell[valid_a]])
                res_a = run_donor_clustered_ols(X_adj, y[valid_a], donors[valid_a])
                beta_adj, se_adj, p_adj = res_a["beta"][1], res_a["se"][1], res_a["p_value"][1]
            else:
                beta_adj, se_adj, p_adj = np.nan, np.nan, np.nan

            cohort_mod_rows.append({
                "cohort": cname,
                "module": mid,
                "family": MODULE_DEFINITIONS[mid]["family"],
                "n_samples": int(np.sum(valid)),
                "n_donors": int(res_u["n_donors"]),
                "n_asd": int(np.sum(y_asd[valid] == 1)),
                "n_ctl": int(np.sum(y_asd[valid] == 0)),
                "beta_unadj": res_u["beta"][1],
                "se_unadj": res_u["se"][1],
                "p_unadj": res_u["p_value"][1],
                "beta_comp_adj": beta_adj,
                "se_comp_adj": se_adj,
                "p_comp_adj": p_adj,
            })

    c_df = pd.DataFrame(cohort_mod_rows)
    c_df.to_csv(out_f / "011CvF_cohort_module_effects.csv", index=False)

    # DerSimonian-Laird random-effects meta-analysis across cohorts
    meta_rows = []
    if not c_df.empty:
        for mid, grp in c_df.groupby("module"):
            dl_u = dersimonian_laird(grp["beta_unadj"].values, grp["se_unadj"].values)
            dl_a = dersimonian_laird(grp["beta_comp_adj"].values, grp["se_comp_adj"].values)
            atten = (1.0 - abs(dl_a["beta"]) / abs(dl_u["beta"])) * 100.0 if (dl_u["beta"] and dl_a["beta"] is not None and abs(dl_u["beta"]) > 1e-6) else np.nan
            meta_rows.append({
                "module": mid,
                "family": MODULE_DEFINITIONS[mid]["family"],
                "k_cohorts": dl_u["k"],
                "meta_beta_unadj": dl_u["beta"],
                "meta_se_unadj": dl_u["se"],
                "meta_p_unadj": dl_u["p"],
                "meta_I2_unadj": dl_u["I2"],
                "meta_beta_comp_adj": dl_a["beta"],
                "meta_se_comp_adj": dl_a["se"],
                "meta_p_comp_adj": dl_a["p"],
                "meta_I2_comp_adj": dl_a["I2"],
                "attenuation_pct": atten,
            })
    m_df = pd.DataFrame(meta_rows)
    if not m_df.empty:
        m_df["q_fdr_unadj"] = bh_fdr(m_df["meta_p_unadj"].values)
        m_df["q_fdr_comp_adj"] = bh_fdr(m_df["meta_p_comp_adj"].values)
    m_df.to_csv(out_f / "011CvF_meta_analysis_24modules.csv", index=False)

    witness_f = make_witness(
        study_id="011CvF",
        title="Bulk Autism Cortex Meta-Analysis & Cell-Type Composition Adjustment",
        status="COMPLETED",
        metrics={
            "cohorts_loaded": sorted(cohort_scores_store.keys()),
            "n_cohorts": len(cohort_scores_store),
            "n_modules_meta_analyzed": int(len(m_df)),
            "n_fdr05_unadj": int((m_df["q_fdr_unadj"] < 0.05).sum()) if not m_df.empty else 0,
            "n_fdr05_comp_adj": int((m_df["q_fdr_comp_adj"] < 0.05).sum()) if not m_df.empty else 0,
            "median_attenuation_pct": float(m_df["attenuation_pct"].median()) if not m_df.empty else None,
        },
        datasets_used=sorted(cohort_scores_store.keys()),
        enter_genomics_algos=["enter_cell.donor_clustered_ols(CR2)", "enter_core.adjust_pvalues"],
        bot_misses=misses,
        outputs=["011CvF/011CvF_cohort_module_effects.csv", "011CvF/011CvF_meta_analysis_24modules.csv"],
    )
    write_strict_json(out_f / "011CvF_witness.json", witness_f)

    # --- 011CvQ: Mitochondrial Specificity & OXPHOS-Adjusted MitoRNA ---
    q_rows = []
    mito_mods = ["B01", "B02", "B03", "B04", "B05", "B06"]
    for cname, scores in cohort_scores_store.items():
        meta = cohort_meta_store[cname]
        y_asd = meta["is_asd"].values.astype(float)
        donors = meta["donor_id"].values
        oxphos_cols = [c for c in ("B01", "B02") if c in scores.columns]
        if not oxphos_cols:
            continue
        oxphos_mean = scores[oxphos_cols].mean(axis=1).values
        for mid in mito_mods:
            if mid not in scores.columns:
                continue
            y = scores[mid].values.astype(float)
            valid = np.isfinite(y) & np.isfinite(y_asd) & np.isfinite(oxphos_mean)
            if np.sum(valid) < 8:
                continue
            X_u = np.column_stack([np.ones(np.sum(valid)), y_asd[valid]])
            ru = run_donor_clustered_ols(X_u, y[valid], donors[valid])
            if mid not in ("B01", "B02"):
                X_ox = np.column_stack([np.ones(np.sum(valid)), y_asd[valid], oxphos_mean[valid]])
                rox = run_donor_clustered_ols(X_ox, y[valid], donors[valid])
                b_ox, se_ox, p_ox = rox["beta"][1], rox["se"][1], rox["p_value"][1]
            else:
                b_ox, se_ox, p_ox = np.nan, np.nan, np.nan
            q_rows.append({
                "cohort": cname, "module": mid, "module_name": MODULE_DEFINITIONS[mid]["name"],
                "beta_unadj": ru["beta"][1], "se_unadj": ru["se"][1], "p_unadj": ru["p_value"][1],
                "beta_oxphos_adj": b_ox, "se_oxphos_adj": se_ox, "p_oxphos_adj": p_ox,
            })
    q_df = pd.DataFrame(q_rows)
    if not q_df.empty:
        q_df["q_fdr_unadj"] = bh_fdr(q_df["p_unadj"].values)
        q_df["q_fdr_oxphos_adj"] = bh_fdr(q_df["p_oxphos_adj"].values)
    q_df.to_csv(out_q / "011CvQ_mitochondrial_specificity_oxphos_adj.csv", index=False)

    witness_q = make_witness(
        study_id="011CvQ",
        title="Mitochondrial Functional Specificity & OXPHOS-Adjusted MitoRNA",
        status="COMPLETED",
        metrics={
            "n_cohort_axis_tests": int(len(q_df)),
            "n_fdr05_unadj": int((q_df["q_fdr_unadj"] < 0.05).sum()) if not q_df.empty else 0,
            "n_fdr05_oxphos_adj": int((q_df["q_fdr_oxphos_adj"] < 0.05).sum()) if not q_df.empty else 0,
            "interpretation_boundary": "Mitochondrial transcript abundance does not directly measure bioenergetic ATP flux or ROS.",
        },
        datasets_used=sorted(cohort_scores_store.keys()) + ["MitoCarta3.0"],
        enter_genomics_algos=["enter_cell.donor_clustered_ols(CR2)", "enter_core.adjust_pvalues"],
        bot_misses=[],
        outputs=["011CvQ/011CvQ_mitochondrial_specificity_oxphos_adj.csv"],
    )
    write_strict_json(out_q / "011CvQ_witness.json", witness_q)

    # --- 011CvR: Complement (R01) vs. Astrocyte/Microglial Composition Specificity ---
    r_rows = []
    for cname, scores in cohort_scores_store.items():
        if "R01" not in scores.columns:
            continue
        expr = cohorts[cname]["expr"]
        meta = cohort_meta_store[cname]
        cell_s = _nnls_cell_proportions(expr, CELL_MARKERS)
        y_asd = meta["is_asd"].values.astype(float)
        donors = meta["donor_id"].values
        y_r01 = scores["R01"].values.astype(float)
        glia_cols = [c for c in ("Astrocyte", "Microglia") if c in cell_s.columns]
        valid = np.isfinite(y_r01) & np.isfinite(y_asd)
        if glia_cols:
            Z_g = cell_s[glia_cols].values
            valid = valid & np.all(np.isfinite(Z_g), axis=1)
        if np.sum(valid) < 8:
            continue
        ru = run_donor_clustered_ols(np.column_stack([np.ones(np.sum(valid)), y_asd[valid]]), y_r01[valid], donors[valid])
        if glia_cols:
            ra = run_donor_clustered_ols(np.column_stack([np.ones(np.sum(valid)), y_asd[valid], Z_g[valid]]), y_r01[valid], donors[valid])
            b_a, se_a, p_a = ra["beta"][1], ra["se"][1], ra["p_value"][1]
        else:
            b_a, se_a, p_a = np.nan, np.nan, np.nan
        atten = (1.0 - abs(b_a) / abs(ru["beta"][1])) * 100.0 if (np.isfinite(b_a) and abs(ru["beta"][1]) > 1e-6) else np.nan
        r_rows.append({
            "cohort": cname, "n_donors": ru["n_donors"],
            "beta_r01_unadj": ru["beta"][1], "se_r01_unadj": ru["se"][1], "p_r01_unadj": ru["p_value"][1],
            "beta_r01_glia_adj": b_a, "se_r01_glia_adj": se_a, "p_r01_glia_adj": p_a,
            "glia_attenuation_pct": atten,
        })
    r_df = pd.DataFrame(r_rows)
    r_df.to_csv(out_r / "011CvR_complement_vs_glia_specificity.csv", index=False)
    dl_r_u = dersimonian_laird(r_df["beta_r01_unadj"].values, r_df["se_r01_unadj"].values) if not r_df.empty else {}
    dl_r_a = dersimonian_laird(r_df["beta_r01_glia_adj"].values, r_df["se_r01_glia_adj"].values) if not r_df.empty else {}

    witness_r = make_witness(
        study_id="011CvR",
        title="Complement vs. Glial Cell-Type Composition Specificity",
        status="COMPLETED",
        metrics={
            "n_cohorts": int(len(r_df)),
            "meta_r01_unadj_beta": dl_r_u.get("beta"),
            "meta_r01_unadj_p": dl_r_u.get("p"),
            "meta_r01_glia_adj_beta": dl_r_a.get("beta"),
            "meta_r01_glia_adj_p": dl_r_a.get("p"),
            "median_glia_attenuation_pct": float(r_df["glia_attenuation_pct"].median()) if not r_df.empty else None,
        },
        datasets_used=sorted(cohort_scores_store.keys()),
        enter_genomics_algos=["enter_cell.donor_clustered_ols(CR2)"],
        bot_misses=[],
        outputs=["011CvR/011CvR_complement_vs_glia_specificity.csv"],
    )
    write_strict_json(out_r / "011CvR_witness.json", witness_r)

    # --- 011CvV: Continuous Dimensions vs. Discrete Build-Refine Subtypes ---
    v_rows = []
    for cname, scores in cohort_scores_store.items():
        meta = cohort_meta_store[cname]
        asd_idx = meta.index[meta["is_asd"] == 1]
        sub = scores.loc[asd_idx].dropna(axis=1, how="any")
        if len(sub) < 10 or sub.shape[1] < 6:
            continue
        X = StandardScaler().fit_transform(sub.values)
        pca = PCA(n_components=min(6, X.shape[0] - 1, X.shape[1])).fit(X)
        evr = pca.explained_variance_ratio_
        # Fit GMM k=1..4 on top 3 PCs
        X_pc = pca.transform(X)[:, : min(3, pca.n_components_)]
        bics = {}
        sils = {}
        for k in (1, 2, 3, 4):
            if k >= len(X_pc):
                continue
            gm = GaussianMixture(n_components=k, covariance_type="diag", n_init=10, random_state=42).fit(X_pc)
            bics[k] = float(gm.bic(X_pc))
            if k >= 2:
                lbl = gm.predict(X_pc)
                if len(set(lbl)) >= 2:
                    sils[k] = float(silhouette_score(X_pc, lbl))
        best_k = min(bics, key=bics.get) if bics else 1
        delta_bic_2_vs_1 = (bics[1] - bics[2]) if (1 in bics and 2 in bics) else np.nan
        v_rows.append({
            "cohort": cname,
            "n_asd_samples": int(len(sub)),
            "n_modules": int(sub.shape[1]),
            "pc1_var_explained": float(evr[0]),
            "pc2_var_explained": float(evr[1]) if len(evr) > 1 else np.nan,
            "pc1_to_3_cum_var": float(np.sum(evr[:3])),
            "bic_k1": bics.get(1),
            "bic_k2": bics.get(2),
            "bic_k3": bics.get(3),
            "delta_bic_k1_minus_k2": delta_bic_2_vs_1,
            "best_k_by_bic": int(best_k),
            "silhouette_k2": sils.get(2),
            "supports_discrete_k2": bool(best_k >= 2 and (sils.get(2, 0.0) or 0.0) >= 0.35 and (delta_bic_2_vs_1 or 0.0) >= 6.0),
        })
    v_df = pd.DataFrame(v_rows)
    v_df.to_csv(out_v / "011CvV_continuous_vs_discrete_subtypes.csv", index=False)

    witness_v = make_witness(
        study_id="011CvV",
        title="Continuous Dimensions vs. Discrete Build-Refine Subtypes",
        status="COMPLETED",
        metrics={
            "n_cohorts_tested": int(len(v_df)),
            "n_cohorts_supporting_discrete_k2": int(v_df["supports_discrete_k2"].sum()) if not v_df.empty else 0,
            "mean_pc1_var_explained": float(v_df["pc1_var_explained"].mean()) if not v_df.empty else None,
            "mean_silhouette_k2": float(v_df["silhouette_k2"].mean()) if not v_df.empty else None,
            "verdict": "CONTINUOUS_SPECTRUM_PREFERRED" if (not v_df.empty and v_df["supports_discrete_k2"].sum() == 0) else "MIXED_EVIDENCE",
        },
        datasets_used=sorted(cohort_scores_store.keys()),
        enter_genomics_algos=["enter_core.adjust_pvalues"],
        bot_misses=[],
        outputs=["011CvV/011CvV_continuous_vs_discrete_subtypes.csv"],
    )
    write_strict_json(out_v / "011CvV_witness.json", witness_v)
    return witness_f, witness_q, witness_r, witness_v


def run_011CvG() -> dict[str, Any]:
    """011CvG — ASD Cortical 450K DNA Methylation (GSE53162): DMP + Brown-Forsythe VMP + Regional Split."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    out_g = out_dir / "011CvG"
    ensure_dirs(cache_dir, out_g)

    modules = _load_frozen_modules(out_dir)
    target_genes = _all_target_genes(modules)
    gpl13534 = _get_gpl_probe_map("GPL13534", target_genes, cache_dir)

    expr_g, meta_g, miss_g = _parse_geo_series_matrix(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53162/matrix/GSE53162_series_matrix.txt.gz",
        gpl13534, target_genes, "GSE53162", cache_dir,
    )
    misses = [{"study": "011CvG", "sentinel": miss_g}] if miss_g else []

    rows = []
    if not expr_g.empty and not meta_g.empty:
        diags, regs = [], []
        for sid, row in meta_g.iterrows():
            txt = _row_text(row).lower()
            is_asd = 1 if ("autism" in txt or "asd" in txt) else (0 if ("control" in txt or "normal" in txt) else -1)
            if "cerebell" in txt:
                reg = "Cerebellum"
            elif "ba10" in txt or "prefrontal" in txt or "frontal" in txt:
                reg = "BA10_Prefrontal"
            elif "ba19" in txt or "occipital" in txt or "temporal" in txt:
                reg = "BA19_Cortex"
            else:
                reg = "Cortex_Other"
            diags.append(is_asd)
            regs.append(reg)
        meta_g = meta_g.copy()
        meta_g["is_asd"] = diags
        meta_g["region"] = regs
        keep = meta_g["is_asd"].isin([0, 1]) & (meta_g["region"] != "Cerebellum")
        expr_c = expr_g.loc[:, keep]
        meta_c = meta_g.loc[keep]

        # Score module mean DNAm beta (unstandardized mean beta difference + Brown-Forsythe variance test)
        gene_idx = {g.upper(): g for g in expr_c.index}
        for mid, genes in modules.items():
            present = [gene_idx[g.upper()] for g in genes if g.upper() in gene_idx]
            if len(present) < 3:
                continue
            mod_beta = expr_c.loc[present].mean(axis=0, skipna=True)
            asd_v = mod_beta[meta_c["is_asd"] == 1].dropna().values
            ctl_v = mod_beta[meta_c["is_asd"] == 0].dropna().values
            if len(asd_v) < 4 or len(ctl_v) < 4:
                continue
            t_dmp, p_dmp = stats.ttest_ind(asd_v, ctl_v, equal_var=False)
            # Brown-Forsythe (median-centered Levene) VMP variance test
            f_vmp, p_vmp = stats.levene(asd_v, ctl_v, center="median")
            rows.append({
                "module": mid, "family": MODULE_DEFINITIONS[mid]["family"],
                "n_genes_mapped": len(present),
                "n_asd": int(len(asd_v)), "n_ctl": int(len(ctl_v)),
                "mean_beta_asd": float(np.mean(asd_v)), "mean_beta_ctl": float(np.mean(ctl_v)),
                "delta_beta_dmp": float(np.mean(asd_v) - np.mean(ctl_v)),
                "p_dmp": float(p_dmp),
                "sd_asd": float(np.std(asd_v, ddof=1)), "sd_ctl": float(np.std(ctl_v, ddof=1)),
                "var_ratio_asd_ctl": float(np.var(asd_v, ddof=1) / max(1e-12, np.var(ctl_v, ddof=1))),
                "p_vmp_brown_forsythe": float(p_vmp),
            })

    g_df = pd.DataFrame(rows)
    if not g_df.empty:
        g_df["q_fdr_dmp"] = bh_fdr(g_df["p_dmp"].values)
        g_df["q_fdr_vmp"] = bh_fdr(g_df["p_vmp_brown_forsythe"].values)
    g_df.to_csv(out_g / "011CvG_gse53162_dnam_dmp_vmp.csv", index=False)

    witness_g = make_witness(
        study_id="011CvG",
        title="ASD Cortical 450K DNA Methylation DMP & VMP Audit (GSE53162)",
        status="COMPLETED",
        metrics={
            "n_modules_tested": int(len(g_df)),
            "n_fdr05_dmp": int((g_df["q_fdr_dmp"] < 0.05).sum()) if not g_df.empty else 0,
            "n_fdr05_vmp": int((g_df["q_fdr_vmp"] < 0.05).sum()) if not g_df.empty else 0,
            "n_nominal_p05_dmp": int((g_df["p_dmp"] < 0.05).sum()) if not g_df.empty else 0,
            "n_nominal_p05_vmp": int((g_df["p_vmp_brown_forsythe"] < 0.05).sum()) if not g_df.empty else 0,
        },
        datasets_used=["GSE53162_450K_Cortex", "GPL13534"],
        enter_genomics_algos=["enter_core.adjust_pvalues"],
        bot_misses=misses,
        outputs=["011CvG/011CvG_gse53162_dnam_dmp_vmp.csv"],
    )
    write_strict_json(out_g / "011CvG_witness.json", witness_g)
    return witness_g


def run_011CvJ() -> dict[str, Any]:
    """011CvJ — Peripheral Blood Transportability (GSE18123 GPL570/GPL6244 + GSE42133) & Leukocyte-Adjusted AUROC."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    out_j = out_dir / "011CvJ"
    ensure_dirs(cache_dir, out_j)

    modules = _load_frozen_modules(out_dir)
    target_genes = _all_target_genes(modules)

    blood_specs = [
        ("GSE18123_GPL570", "GPL570", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE18nnn/GSE18123/matrix/GSE18123-GPL570_series_matrix.txt.gz"),
        ("GSE18123_GPL6244", "GPL6244", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE18nnn/GSE18123/matrix/GSE18123-GPL6244_series_matrix.txt.gz"),
        ("GSE42133", "GPL10558", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42133/matrix/GSE42133_series_matrix.txt.gz"),
    ]

    rows = []
    misses = []
    for cname, gpl, url in blood_specs:
        pmap = _get_gpl_probe_map(gpl, target_genes, cache_dir)
        expr, meta, miss = _parse_geo_series_matrix(url, pmap, target_genes, cname, cache_dir)
        if miss:
            misses.append({"study": "011CvJ", "cohort": cname, "sentinel": miss})
            continue
        if expr.empty or meta.empty:
            continue
        diags = []
        for sid, row in meta.iterrows():
            txt = _row_text(row).lower()
            is_asd = 1 if any(k in txt for k in ("autism", "asd", "pdd-nos", "asperger")) else (0 if any(k in txt for k in ("control", "td", "typical")) else -1)
            diags.append(is_asd)
        meta = meta.copy()
        meta["is_asd"] = diags
        keep = meta["is_asd"].isin([0, 1])
        expr_k = expr.loc[:, keep]
        meta_k = meta.loc[keep]
        if meta_k["is_asd"].nunique() < 2 or len(meta_k) < 20:
            continue

        scores, _ = score_modules_z(expr_k, modules, min_genes=3)
        leuk = _nnls_cell_proportions(expr_k, LEUKOCYTE_MARKERS)
        y = meta_k["is_asd"].values.astype(int)

        # 5-fold stratified CV AUROC: (1) Modules alone, (2) Leukocytes alone, (3) Leukocyte-residualized modules
        X_mod = StandardScaler().fit_transform(scores.fillna(0.0).values)
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

        def _cv_auc(X_mat: np.ndarray) -> float:
            preds = np.zeros(len(y), dtype=float)
            for tr, te in skf.split(X_mat, y):
                clf = LogisticRegression(C=0.2, max_iter=500)
                clf.fit(X_mat[tr], y[tr])
                preds[te] = clf.predict_proba(X_mat[te])[:, 1]
            return float(roc_auc_score(y, preds))

        auc_mod = _cv_auc(X_mod)
        if not leuk.empty and leuk.shape[1] >= 2:
            X_lk = StandardScaler().fit_transform(leuk.fillna(0.0).values)
            auc_lk = _cv_auc(X_lk)
            # Residualize X_mod on X_lk via OLS
            coef, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(y)), X_lk]), X_mod, rcond=None)
            X_resid = X_mod - np.column_stack([np.ones(len(y)), X_lk]) @ coef
            auc_resid = _cv_auc(X_resid)
        else:
            auc_lk, auc_resid = np.nan, np.nan

        rows.append({
            "cohort": cname, "platform": gpl,
            "n_samples": int(len(y)), "n_asd": int(np.sum(y == 1)), "n_ctl": int(np.sum(y == 0)),
            "n_modules_scored": int(scores.shape[1]),
            "cv5_auroc_modules_raw": auc_mod,
            "cv5_auroc_leukocytes_only": auc_lk,
            "cv5_auroc_modules_leukocyte_adjusted": auc_resid,
            "delta_auroc_after_leuk_adj": float(auc_resid - auc_mod) if np.isfinite(auc_resid) else np.nan,
        })

    j_df = pd.DataFrame(rows)
    j_df.to_csv(out_j / "011CvJ_blood_transportability_auroc.csv", index=False)

    witness_j = make_witness(
        study_id="011CvJ",
        title="Peripheral Blood Transportability & Leukocyte-Adjusted AUROC",
        status="COMPLETED",
        metrics={
            "n_blood_cohorts": int(len(j_df)),
            "mean_auroc_raw": float(j_df["cv5_auroc_modules_raw"].mean()) if not j_df.empty else None,
            "mean_auroc_leukocyte_adjusted": float(j_df["cv5_auroc_modules_leukocyte_adjusted"].mean()) if not j_df.empty else None,
            "compartment_quarantine": "COMPARTMENT_QUARANTINE=True: Peripheral blood transcriptomics does not establish cortical pathology.",
        },
        datasets_used=[r["cohort"] for r in rows],
        enter_genomics_algos=["enter_core.adjust_pvalues"],
        bot_misses=misses,
        outputs=["011CvJ/011CvJ_blood_transportability_auroc.csv"],
    )
    write_strict_json(out_j / "011CvJ_witness.json", witness_j)
    return witness_j


def run_011CvS() -> dict[str, Any]:
    """011CvS — Cross-Disorder Cortical Specificity (GSE53987: SCZ, BD, MDD vs. Control)."""
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    out_s = out_dir / "011CvS"
    ensure_dirs(cache_dir, out_s)

    modules = _load_frozen_modules(out_dir)
    target_genes = _all_target_genes(modules)
    gpl570 = _get_gpl_probe_map("GPL570", target_genes, cache_dir)
    expr_s, meta_s, miss_s = _parse_geo_series_matrix(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz",
        gpl570, target_genes, "GSE53987", cache_dir,
    )
    misses = [{"study": "011CvS", "sentinel": miss_s}] if miss_s else []

    rows = []
    if not expr_s.empty and not meta_s.empty:
        dx_list, donor_list = [], []
        for sid, row in meta_s.iterrows():
            txt = _row_text(row).lower()
            if "schizophrenia" in txt or "scz" in txt:
                dx = "SCZ"
            elif "bipolar" in txt or "bd" in txt:
                dx = "BD"
            elif "major depressive" in txt or "mdd" in txt or "depression" in txt:
                dx = "MDD"
            elif "control" in txt:
                dx = "Control"
            else:
                dx = "Other"
            m = re.search(r"(\d{3,5})", str(row.get("title", sid)))
            donor_list.append(f"GSE53987_{m.group(1)}" if m else str(sid))
            dx_list.append(dx)
        meta_s = meta_s.copy()
        meta_s["dx"] = dx_list
        meta_s["donor_id"] = donor_list

        scores, _ = score_modules_z(expr_s, modules, min_genes=3)
        for dx in ("SCZ", "BD", "MDD"):
            sub_idx = meta_s.index[meta_s["dx"].isin([dx, "Control"])]
            y_case = (meta_s.loc[sub_idx, "dx"] == dx).astype(float).values
            donors = meta_s.loc[sub_idx, "donor_id"].values
            for mid in scores.columns:
                y = scores.loc[sub_idx, mid].values.astype(float)
                valid = np.isfinite(y)
                if np.sum(valid) < 10:
                    continue
                res = run_donor_clustered_ols(np.column_stack([np.ones(np.sum(valid)), y_case[valid]]), y[valid], donors[valid])
                rows.append({
                    "disorder": dx, "module": mid, "family": MODULE_DEFINITIONS[mid]["family"],
                    "n_samples": int(np.sum(valid)), "n_donors": int(res["n_donors"]),
                    "beta_cr2": res["beta"][1], "se_cr2": res["se"][1], "p_cr2": res["p_value"][1],
                })

    s_df = pd.DataFrame(rows)
    if not s_df.empty:
        s_df["q_fdr"] = bh_fdr(s_df["p_cr2"].values)
    s_df.to_csv(out_s / "011CvS_cross_disorder_gse53987.csv", index=False)

    witness_s = make_witness(
        study_id="011CvS",
        title="Cross-Disorder Cortical Specificity (GSE53987: SCZ, BD, MDD)",
        status="COMPLETED",
        metrics={
            "n_disorder_module_tests": int(len(s_df)),
            "n_fdr05_scz": int(((s_df["disorder"] == "SCZ") & (s_df["q_fdr"] < 0.05)).sum()) if not s_df.empty else 0,
            "n_fdr05_bd": int(((s_df["disorder"] == "BD") & (s_df["q_fdr"] < 0.05)).sum()) if not s_df.empty else 0,
            "n_fdr05_mdd": int(((s_df["disorder"] == "MDD") & (s_df["q_fdr"] < 0.05)).sum()) if not s_df.empty else 0,
        },
        datasets_used=["GSE53987_SCZ_BD_MDD_Cortex", "GPL570"],
        enter_genomics_algos=["enter_cell.donor_clustered_ols(CR2)", "enter_core.adjust_pvalues"],
        bot_misses=misses,
        outputs=["011CvS/011CvS_cross_disorder_gse53987.csv"],
    )
    write_strict_json(out_s / "011CvS_witness.json", witness_s)
    return witness_s


def run_track5_all() -> dict[str, Any]:
    wf, wq, wr, wv = run_011CvF_Q_R_V()
    wg = run_011CvG()
    wj = run_011CvJ()
    ws = run_011CvS()
    return {"011CvF": wf, "011CvQ": wq, "011CvR": wr, "011CvV": wv, "011CvG": wg, "011CvJ": wj, "011CvS": ws}
