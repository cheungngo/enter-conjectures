"""Real GEO microarray/RNA-seq, GTEx v8, AnAge, and human intervention transcriptomics engine."""
import gzip
import os
import re
import zipfile
from typing import Any, Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy import stats


def parse_gpl_annot(annot_gz_path: str) -> Dict[str, str]:
    """Parse GEO .annot.gz (GPL96, GPL570, GPL571) into probe_id -> primary HGNC symbol."""
    mapping: Dict[str, str] = {}
    in_table = False
    header = None
    sym_idx = None
    with gzip.open(annot_gz_path, "rt", encoding="utf-8", errors="replace") as fp:
        for line in fp:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if header is None:
                header = parts
                for i, h in enumerate(header):
                    if h.strip().lower() in ("gene symbol", "gene_symbol", "symbol"):
                        sym_idx = i
                        break
            elif sym_idx is not None and len(parts) > sym_idx:
                pid = parts[0].strip()
                raw_sym = parts[sym_idx].strip()
                if raw_sym and raw_sym != "---":
                    sym = raw_sym.split("///")[0].strip().upper()
                    if sym:
                        mapping[pid] = sym
    return mapping


def parse_gpl_tsv(tsv_path: str) -> Dict[str, str]:
    """Parse extracted two-column probe_id -> GENE_SYMBOL TSV (GPL16699)."""
    mapping: Dict[str, str] = {}
    with open(tsv_path, "r", encoding="utf-8") as fp:
        next(fp, None)
        for line in fp:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2 and parts[1].strip():
                mapping[parts[0].strip()] = parts[1].strip().split("///")[0].strip().upper()
    return mapping


def parse_geo_series_matrix(matrix_gz_path: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse a GEO series_matrix.txt.gz into (sample_metadata_df, expression_df[probe x sample])."""
    sample_ids: List[str] = []
    titles: List[str] = []
    sources: List[str] = []
    char_rows: List[List[str]] = []
    data_lines: List[List[str]] = []
    in_table = False
    table_header: Optional[List[str]] = None

    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="replace") as fp:
        for line in fp:
            s = line.rstrip("\r\n")
            if s.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_title"):
                titles = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_source_name_ch1"):
                sources = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in s.split("\t")[1:]])
            elif s.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            elif s.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                parts = [x.strip('"') for x in s.split("\t")]
                if table_header is None:
                    table_header = parts
                else:
                    data_lines.append(parts)

    n_samp = len(sample_ids)
    meta_dict: Dict[str, List[str]] = {
        "gsm": sample_ids,
        "title": titles if len(titles) == n_samp else [""] * n_samp,
        "source": sources if len(sources) == n_samp else [""] * n_samp,
    }
    for ci, row in enumerate(char_rows):
        if len(row) == n_samp:
            meta_dict[f"char_{ci}"] = row
    meta_df = pd.DataFrame(meta_dict)

    if not table_header or not data_lines:
        return meta_df, pd.DataFrame()

    cols = table_header[1:]
    probes = [r[0] for r in data_lines]
    arr = np.full((len(data_lines), len(cols)), np.nan, dtype=np.float64)
    for ri, r in enumerate(data_lines):
        for ci in range(min(len(cols), len(r) - 1)):
            val = r[ci + 1]
            if val not in ("", "null", "NA", "NaN"):
                try:
                    arr[ri, ci] = float(val)
                except ValueError:
                    pass
    expr_df = pd.DataFrame(arr, index=probes, columns=cols)
    # Log2-transform if raw intensity scale (> 100 max)
    finite = expr_df.values[np.isfinite(expr_df.values)]
    if finite.size > 0 and np.nanpercentile(finite, 99) > 50.0:
        min_v = np.nanmin(finite)
        shift = (1.0 - min_v) if min_v <= 0 else 0.0
        expr_df = np.log2(expr_df + shift + 1.0)
    return meta_df, expr_df


def collapse_probes_to_genes(expr_df: pd.DataFrame, probe_map: Dict[str, str]) -> pd.DataFrame:
    """Map probes to HGNC gene symbols and collapse duplicate probes by highest IQR (or mean)."""
    mapped = expr_df.index.map(lambda p: probe_map.get(str(p), None))
    valid_mask = pd.notna(mapped)
    sub = expr_df.loc[valid_mask].copy()
    sub["__gene__"] = mapped[valid_mask]
    # Use mean across probes per gene (deterministic, zero-leakage)
    gene_df = sub.groupby("__gene__", sort=True).mean(numeric_only=True)
    return gene_df


def welch_gene_de(gene_df: pd.DataFrame, case_cols: List[str], ctrl_cols: List[str]) -> pd.DataFrame:
    """Compute Welch two-sample t-test and log2FC per gene on donor-level columns."""
    x1 = gene_df[case_cols].values
    x0 = gene_df[ctrl_cols].values
    m1 = np.nanmean(x1, axis=1)
    m0 = np.nanmean(x0, axis=1)
    v1 = np.nanvar(x1, axis=1, ddof=1)
    v0 = np.nanvar(x0, axis=1, ddof=1)
    n1 = np.sum(np.isfinite(x1), axis=1)
    n0 = np.sum(np.isfinite(x0), axis=1)
    se = np.sqrt(v1 / np.maximum(n1, 1) + v0 / np.maximum(n0, 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        t_stat = (m1 - m0) / se
        num = (v1 / np.maximum(n1, 1) + v0 / np.maximum(n0, 1)) ** 2
        den = ((v1 / np.maximum(n1, 1)) ** 2) / np.maximum(n1 - 1, 1) + ((v0 / np.maximum(n0, 1)) ** 2) / np.maximum(n0 - 1, 1)
        df_w = num / den
    pvals = 2.0 * stats.t.sf(np.abs(t_stat), np.maximum(df_w, 1.0))
    return pd.DataFrame({
        "gene": gene_df.index,
        "log2fc": m1 - m0,
        "t_stat": t_stat,
        "pvalue": pvals,
        "n_case": n1,
        "n_ctrl": n0,
    }).dropna(subset=["t_stat", "pvalue"]).set_index("gene")


def paired_donor_de(gene_df: pd.DataFrame, post_cols: List[str], pre_cols: List[str]) -> pd.DataFrame:
    """Paired within-donor t-test (post - pre) for participant-blocked designs."""
    diff = gene_df[post_cols].values - gene_df[pre_cols].values
    m = np.nanmean(diff, axis=1)
    sd = np.nanstd(diff, axis=1, ddof=1)
    n = np.sum(np.isfinite(diff), axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t_stat = m / (sd / np.sqrt(np.maximum(n, 1)))
    pvals = 2.0 * stats.t.sf(np.abs(t_stat), np.maximum(n - 1, 1))
    return pd.DataFrame({
        "gene": gene_df.index,
        "log2fc": m,
        "t_stat": t_stat,
        "pvalue": pvals,
        "n_pairs": n,
    }).dropna(subset=["t_stat", "pvalue"]).set_index("gene")


def module_z_scores(de_df: pd.DataFrame, modules: Dict[str, List[str]]) -> pd.DataFrame:
    """Competitive module-level Stouffer/mean-t Z-scores against genome-wide background."""
    bg_t = de_df["t_stat"].values
    bg_mean = float(np.nanmean(bg_t))
    bg_sd = float(np.nanstd(bg_t, ddof=1))
    if bg_sd <= 0 or not np.isfinite(bg_sd):
        bg_sd = 1.0
    rows = []
    for mod_id in sorted(modules.keys()):
        g_in = [g for g in modules[mod_id] if g in de_df.index]
        k = len(g_in)
        if k < 3:
            rows.append({"module_id": mod_id, "n_tested": k, "mean_t": None, "z_score": None, "pvalue": None})
            continue
        vals = de_df.loc[g_in, "t_stat"].values
        mt = float(np.mean(vals))
        z = (mt - bg_mean) / (bg_sd / np.sqrt(k))
        pv = float(2.0 * stats.norm.sf(abs(z)))
        rows.append({"module_id": mod_id, "n_tested": k, "mean_t": mt, "z_score": z, "pvalue": pv})
    return pd.DataFrame(rows)


def parse_gse2240_af(cache_dir: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta, expr = parse_geo_series_matrix(os.path.join(cache_dir, "GSE2240_matrix.txt.gz"))
    pmap = parse_gpl_annot(os.path.join(cache_dir, "GPL96.annot.gz"))
    gdf = collapse_probes_to_genes(expr, pmap)
    # Classify AF vs SR from title/source/characteristics
    labels = []
    for _, r in meta.iterrows():
        txt = " ".join(str(v) for v in r.values).lower()
        t_low = str(r["title"]).lower()
        if "atrial fibrillation" in t_low:
            labels.append("AF")
        elif "sinus rhythm" in t_low:
            labels.append("SR")
        else:
            labels.append("OTHER")
    meta["group"] = labels
    meta["donor_id"] = meta["gsm"]  # 1 sample per patient in GSE2240
    return meta, gdf


def parse_gse79768_af(cache_dir: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta, expr = parse_geo_series_matrix(os.path.join(cache_dir, "GSE79768_matrix.txt.gz"))
    pmap = parse_gpl_annot(os.path.join(cache_dir, "GPL570.annot.gz"))
    gdf = collapse_probes_to_genes(expr, pmap)
    groups, chambers, donors = [], [], []
    for _, r in meta.iterrows():
        t = str(r["title"])
        txt = " ".join(str(v) for v in r.values).lower()
        groups.append("AF" if ("atrial fibrillation" in txt or "af" in t.lower()) else "SR")
        chambers.append("LA" if ("left atrial" in txt or "_la" in t.lower() or "la_" in t.lower() or "left" in t.lower()) else "RA")
        # Extract numeric patient ID for paired LA/RA donor grouping
        m = re.search(r"(\d+)", t)
        donors.append(f"P{m.group(1)}_{groups[-1]}" if m else str(r["gsm"]))
    meta["group"] = groups
    meta["chamber"] = chambers
    meta["donor_id"] = donors
    return meta, gdf


def parse_gse122063_vad_ad(cache_dir: str) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Parse GSE122063 and COLLAPSE technical replicates (TechRep1..4) to donor x region."""
    meta, expr = parse_geo_series_matrix(os.path.join(cache_dir, "GSE122063_matrix.txt.gz"))
    pmap = parse_gpl_tsv(os.path.join(cache_dir, "GPL16699_probe_map.tsv"))
    gdf = collapse_probes_to_genes(expr, pmap)

    groups, regions, donors = [], [], []
    for _, r in meta.iterrows():
        t = str(r["title"])
        row_txt = " ".join(str(v) for v in r.values).lower()
        if "vascular dementia" in row_txt or t.lower().startswith("vad"):
            groups.append("VaD")
        elif "alzheimer" in row_txt or t.lower().startswith("ad"):
            groups.append("AD")
        else:
            groups.append("CTRL")
        regions.append("Frontal" if "frontal" in row_txt else ("Temporal" if "temporal" in row_txt else "Other"))
        # Use explicit subject id from char_3 if present
        subj = str(r.get("char_3", ""))
        m_subj = re.search(r"subject id:\s*(\S+)", subj, flags=re.IGNORECASE)
        if m_subj:
            donors.append(f"S{m_subj.group(1)}_{groups[-1]}")
        else:
            m_t = re.search(r"Sample(\d+)", t, flags=re.IGNORECASE)
            donors.append(f"S{m_t.group(1)}_{groups[-1]}" if m_t else str(r["gsm"]))
    meta["group"] = groups
    meta["region"] = regions
    meta["donor_id"] = donors
    meta["donor_region"] = meta["donor_id"] + "__" + meta["region"]

    # Collapse technical replicates to donor x region first, then also provide donor-level mean
    n_raw_samples = len(meta)
    n_donor_region = meta["donor_region"].nunique()
    n_unique_donors = meta["donor_id"].nunique()

    # Donor-level collapsed expression (averaging technical replicates AND regions per donor for strict donor-level DE/ML)
    donor_cols = {}
    donor_meta_rows = []
    for did, grp in meta.groupby("donor_id", sort=True):
        gsms = [g for g in grp["gsm"].tolist() if g in gdf.columns]
        if not gsms:
            continue
        donor_cols[did] = gdf[gsms].mean(axis=1)
        donor_meta_rows.append({
            "donor_id": did,
            "group": grp["group"].iloc[0],
            "n_raw_samples": len(gsms),
            "regions": ",".join(sorted(grp["region"].unique())),
        })
    donor_expr = pd.DataFrame(donor_cols, index=gdf.index)
    donor_meta = pd.DataFrame(donor_meta_rows)

    # Also build region-stratified donor expression (Frontal vs Temporal)
    reg_info = {
        "n_raw_samples": n_raw_samples,
        "n_donor_region_units": n_donor_region,
        "n_unique_donors": n_unique_donors,
        "donor_counts_by_group": donor_meta["group"].value_counts().to_dict(),
        "raw_meta": meta,
        "raw_gene_expr": gdf,
    }
    return donor_meta, donor_expr, reg_info


def parse_gse13162_ftld(cache_dir: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta, expr = parse_geo_series_matrix(os.path.join(cache_dir, "GSE13162_matrix.txt.gz"))
    pmap = parse_gpl_annot(os.path.join(cache_dir, "GPL571.annot.gz"))
    gdf = collapse_probes_to_genes(expr, pmap)
    groups, regions, donors = [], [], []
    for _, r in meta.iterrows():
        t = str(r["title"])
        row_txt = " ".join(str(v) for v in r.values).lower()
        groups.append("CTRL" if "normal" in row_txt else "FTLD_U")
        if "frontal" in row_txt:
            regions.append("Frontal")
        elif "hippocampus" in row_txt:
            regions.append("Hippocampus")
        elif "cerebellum" in row_txt:
            regions.append("Cerebellum")
        else:
            regions.append("Other")
        # Title format: N1A Normal-frontal, S10A Sporadic-frontal, G1A GRN-frontal -> donor = N1, S10, G1
        m = re.match(r"^([A-Za-z]+\d+)", t.strip())
        donors.append(m.group(1) if m else str(r["gsm"]))
    meta["group"] = groups
    meta["region"] = regions
    meta["donor_id"] = donors
    return meta, gdf


def parse_gtex_median_tpm(gct_gz_path: str) -> pd.DataFrame:
    """Parse GTEx v8 median tissue TPM GCT.GZ into gene_symbol x tissue DataFrame."""
    df = pd.read_csv(gct_gz_path, sep="\t", skiprows=2)
    df["Description"] = df["Description"].astype(str).str.upper()
    tissues = [c for c in df.columns if c not in ("Name", "Description")]
    gdf = df.groupby("Description", sort=True)[tissues].mean()
    return np.log2(gdf + 1.0)


def parse_anage(zip_path: str) -> pd.DataFrame:
    with zipfile.ZipFile(zip_path, "r") as zf:
        txt_files = [n for n in zf.namelist() if n.endswith(".txt")]
        with zf.open(txt_files[0]) as fp:
            df = pd.read_csv(fp, sep="\t", low_memory=False)
    return df
