import tempfile
#!/usr/bin/env python3
"""
Phase 1a: Download remaining compact GEO files (GSE64018, GSE102741, GSE118697, GSE204682_peaks)
and parse BrainSpan (DS07), Bulk Cortex (DS14/15/16), DevImmune (DS09), and Wamsley (DS05) into clean caches.
"""
import os, sys, json, gzip, zipfile, subprocess, time, re
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy import sparse

UA = 'Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)'
WORK = Path(os.environ.get('EC2026_011D_WORK_DIR', str(Path(tempfile.gettempdir()) / 'ec2026_011d_work')))
DATA = WORK / 'data'
CACHE = WORK / 'cache'
RES = WORK / 'results' / '011D'

with open(RES / '011Dv0' / '011D_FROZEN_48_MODULES.json') as f:
    FM = json.load(f)['modules']
ALL_GENES = sorted({g for m in FM.values() for g in m['genes']})
ALL_SET = set(ALL_GENES)

def dl(url, dest):
    if dest.exists() and dest.stat().st_size > 100:
        return True
    r = subprocess.run(['curl', '-4', '-fSL', '--retry', '3', '--max-time', '120', '-A', UA, '-o', str(dest), url],
                       capture_output=True, text=True)
    return r.returncode == 0 and dest.exists() and dest.stat().st_size > 100

# Download GSE64018, GSE102741, GSE118697, GSE204682 peaks, GPL570/GPL6244/GPL10558/GPL13534 annotations as needed
jobs = [
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE64nnn/GSE64018/suppl/GSE64018_adjfpkm_12asd_12ctl.txt.gz', DATA / 'DS15_GSE64018_adjfpkm.txt.gz'),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102741/suppl/GSE102741_log2RPKMcounts.xlsx', DATA / 'DS16_GSE102741_log2RPKM.xlsx'),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102741/matrix/GSE102741_series_matrix.txt.gz', DATA / 'DS16_GSE102741_meta.txt.gz'),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118697/suppl/GSE118697_UMI_count_1_month_organoids.csv.gz', DATA / 'DS35_GSE118697_1m.csv.gz'),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118697/suppl/GSE118697_sample_barcode_metadata_1_month_organoids.csv.gz', DATA / 'DS35_GSE118697_1m_meta.csv.gz'),
    ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE204nnn/GSE204682/suppl/GSE204682_peaks.bed.gz', DATA / 'DS10_GSE204682_peaks.bed.gz'),
    ('https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz', DATA / 'DS43_Homo_sapiens.gene_info.gz'),
]
for url, dest in jobs:
    ok = dl(url, dest)
    sz = dest.stat().st_size/1e6 if dest.exists() else 0
    print(f"  DL {dest.name:36s}: ok={ok} ({sz:.2f} MB)")

# --- 1. Parse BrainSpan (DS07) ---
bs_cache = CACHE / 'brainspan_48modules.parquet'
if not bs_cache.exists():
    with zipfile.ZipFile(DATA / 'DS07_brainspan.zip') as zf:
        print("[BrainSpan] ZIP contents:", zf.namelist())
        rows_meta = pd.read_csv(zf.open('rows_metadata.csv'))
        cols_meta = pd.read_csv(zf.open('columns_metadata.csv'))
        expr = pd.read_csv(zf.open('expression_matrix.csv'), header=None, index_col=0)
    expr.index = rows_meta['gene_symbol'].values
    expr = expr[~expr.index.isna()]
    # Log2(RPKM + 1)
    expr_log = np.log2(expr.groupby(expr.index).mean() + 1.0)
    expr_log.columns = [f"S{i}" for i in range(expr_log.shape[1])]
    cols_meta['sample_id'] = expr_log.columns

    # Parse age to post-conception weeks (pcw) and log_age_pcw
    def parse_age_pcw(a):
        s = str(a).strip()
        if 'pcw' in s:
            return float(s.split()[0])
        elif 'mos' in s:
            return 38.0 + float(s.split()[0]) * 4.345
        elif 'yrs' in s:
            return 38.0 + float(s.split()[0]) * 52.143
        return np.nan

    cols_meta['age_pcw'] = cols_meta['age'].apply(parse_age_pcw)
    cols_meta['log_age_pcw'] = np.log10(cols_meta['age_pcw'].clip(lower=1.0))
    cols_meta['is_postnatal'] = (cols_meta['age_pcw'] >= 38.0).astype(int)

    # Z-score each gene across samples, then compute 48 module scores
    z = expr_log.sub(expr_log.mean(axis=1), axis=0).div(expr_log.std(axis=1).replace(0, np.nan), axis=0)
    mod_scores = {}
    for mid, m in FM.items():
        gs = [g for g in m['genes'] if g in z.index]
        if gs:
            mod_scores[mid] = z.loc[gs].mean(axis=0).values
    mod_df = pd.DataFrame(mod_scores, index=expr_log.columns)
    # Also store key individual genes (SLC12A5, SLC12A2, PVALB, SLC1A2, GLUL, SLC38A3, GLS, LRRK2)
    for g in ['SLC12A5','SLC12A2','PVALB','SLC1A2','SLC1A3','GLUL','SLC38A3','SLC38A5','SLC38A1','SLC38A2','GLS','LRRK2','NAMPT','SIRT3','AQP4','MBP','P2RY12','C1QA']:
        if g in z.index:
            mod_df[f'GENE_{g}'] = z.loc[g].values
    bs_full = pd.concat([cols_meta.set_index('sample_id'), mod_df], axis=1)
    bs_full.to_parquet(bs_cache)
    # Also save gene-level mean expression in BrainSpan for negative-control matching
    expr_log.mean(axis=1).to_frame('brainspan_mean_log2rpkm').to_csv(CACHE / 'brainspan_gene_means.csv')
    print(f"[BrainSpan] Saved {bs_cache}: shape={bs_full.shape}, donors={bs_full['donor_id'].nunique()}")

# --- 2. Parse DS09 DevImmune H5AD (donor-level pseudobulk across developmental ages!) ---
di_cache = CACHE / 'dev_immune_pseudobulk.parquet'
if not di_cache.exists():
    with h5py.File(DATA / 'DS09_dev_immune.h5ad', 'r') as f:
        def read_h5_col(grp, key):
            obj = grp[key]
            if isinstance(obj, h5py.Group) and 'categories' in obj and 'codes' in obj:
                cats = [x.decode() if isinstance(x, bytes) else str(x) for x in obj['categories'][:]]
                codes = obj['codes'][:]
                return np.array([cats[c] if c >= 0 else 'NA' for c in codes])
            arr = obj[:]
            if arr.dtype.kind in ('S', 'O'):
                return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])
            return arr

        var_genes = read_h5_col(f['var'], '_index')
        donors = read_h5_col(f['obs'], 'donor_id')
        ages = read_h5_col(f['obs'], 'age_years_postgestation')
        log_ages = read_h5_col(f['obs'], 'log_age_yrs')
        annots = read_h5_col(f['obs'], 'merged_annotation')
        n_cells_tot = len(donors)
        print(f"[DevImmune] n_cells={n_cells_tot}, n_genes={len(var_genes)}, n_donors={len(np.unique(donors))}")
        print(f"[DevImmune] Top annotations: {pd.Series(annots).value_counts().head(8).to_dict()}")

        # Map target genes
        keep_idx = [i for i, g in enumerate(var_genes) if g in ALL_SET]
        keep_syms = [var_genes[i] for i in keep_idx]
        print(f"[DevImmune] Matched {len(keep_syms)}/{len(ALL_SET)} frozen module genes")

        X_grp = f['X']
        data = X_grp['data'][:]
        indices = X_grp['indices'][:]
        indptr = X_grp['indptr'][:]
        # Determine CSR vs CSC
        if len(indptr) == n_cells_tot + 1:
            mat = sparse.csr_matrix((data, indices, indptr), shape=(n_cells_tot, len(var_genes)))
        else:
            mat = sparse.csc_matrix((data, indices, indptr), shape=(n_cells_tot, len(var_genes))).tocsr()

        sub = mat[:, keep_idx].toarray()
        obs_df = pd.DataFrame({'donor_id': donors, 'age_yrs': pd.to_numeric(ages, errors='coerce'),
                               'log_age_yrs': pd.to_numeric(log_ages, errors='coerce'), 'annot': annots})
        obs_df['grp'] = obs_df['donor_id'].astype(str) + '|' + obs_df['annot'].astype(str)
        # Aggregate mean expression per donor x annotation
        sub_df = pd.DataFrame(sub, columns=keep_syms)
        sub_df['grp'] = obs_df['grp'].values
        pb_mean = sub_df.groupby('grp').mean()
        meta_grp = obs_df.groupby('grp').agg(
            donor_id=('donor_id', 'first'),
            annot=('annot', 'first'),
            age_yrs=('age_yrs', 'mean'),
            log_age_yrs=('log_age_yrs', 'mean'),
            n_cells=('donor_id', 'size')
        ).loc[pb_mean.index]
        # Compute 48 module scores (z-scored across donor x annot groups)
        z_di = pb_mean.sub(pb_mean.mean(axis=0), axis=1).div(pb_mean.std(axis=0).replace(0, np.nan), axis=1)
        di_mods = {}
        for mid, m in FM.items():
            gs = [g for g in m['genes'] if g in z_di.columns]
            if len(gs) >= 3:
                di_mods[mid] = z_di[gs].mean(axis=1).values
        di_out = pd.concat([meta_grp, pd.DataFrame(di_mods, index=pb_mean.index)], axis=1)
        di_out.to_parquet(di_cache)
        print(f"[DevImmune] Saved {di_cache}: shape={di_out.shape}, donors={di_out['donor_id'].nunique()}")

# --- 3. Parse DS05 Wamsley DEG table ---
wam_cache = CACHE / 'wamsley_deg_summary.parquet'
if not wam_cache.exists():
    wdf = pd.read_excel(DATA / 'DS05_wamsley_deg.xlsx', sheet_name='Neuronal_Glialclusters_DE_genes')
    print(f"[Wamsley] shape={wdf.shape}, cols={list(wdf.columns)[:12]}")
    wdf.to_parquet(wam_cache)
    print(f"[Wamsley] Saved {wam_cache}")

print("[Phase1a] Complete.")
