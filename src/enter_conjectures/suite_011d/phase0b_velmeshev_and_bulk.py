import tempfile
#!/usr/bin/env python3
"""
Phase 0b:
1. Stream/extract Velmeshev et al. (DS01 + DS02) raw UMI counts into donor x region x cell_type pseudobulk
   for all 1,146 frozen 48-module genes + total UMI library size + cell counts, then delete the 755MB zip.
2. Download GSE64018, GSE102741, GSE118697 (SHANK3 organoid), and GPL13534/GPL10558/GPL570/GPL6244 probe maps.
3. Inspect DS09_dev_immune.h5ad, DS05_wamsley_deg.xlsx, and DS37_gene_sets.zip.
"""
import os, sys, json, gzip, zipfile, subprocess, time, re
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.io
import h5py

UA = 'Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)'
WORK = Path(os.environ.get('EC2026_011D_WORK_DIR', str(Path(tempfile.gettempdir()) / 'ec2026_011d_work')))
DATA = WORK / 'data'
CACHE = WORK / 'cache'
CACHE.mkdir(parents=True, exist_ok=True)
RES = WORK / 'results' / '011D'

with open(RES / '011Dv0' / '011D_FROZEN_48_MODULES.json') as f:
    fm = json.load(f)
ALL_GENES = sorted({g for m in fm['modules'].values() for g in m['genes']})
ALL_GENES_SET = set(ALL_GENES)

# Also include key marker genes for deconvolution (neuronal, astrocyte, microglia, oligo, OPC, endo, PV, SST, VIP, L2/3, L5/6)
EXTRA_MARKERS = [
    'RBFOX3','SNAP25','SYT1','SLC17A7','CAMK2A','GAD1','GAD2','PVALB','SST','VIP','LAMP5',
    'AQP4','GFAP','ALDH1L1','SLC1A2','SLC1A3','GLUL','SLC38A3','SLC38A5','SLC38A1','SLC38A2','GLS',
    'CX3CR1','P2RY12','TMEM119','AIF1','C1QA','C1QB','C1QC','C3','TREM2','TYROBP',
    'MBP','PLP1','MOG','MOBP','OLIG1','OLIG2','PDGFRA','CSPG4','SOX10',
    'CLDN5','FLT1','PECAM1','SLC12A5','SLC12A2','LRRK2','SLC2A13','SHANK3','NRXN1','NLGN3',
    'CUX2','RORB','TBR1','BCL11B','FEZF2','SATB2','DCX','PAX6','SOX2','MAPK3'
]
TARGET_GENES = sorted(ALL_GENES_SET | set(EXTRA_MARKERS))
TARGET_SET = set(TARGET_GENES)
print(f"[Phase0b] Tracking {len(TARGET_GENES)} target genes for Velmeshev pseudobulk")

# --- 1. Velmeshev DS01 rawMatrix.zip -> donor x region x cluster pseudobulk ---
pb_out = CACHE / 'velmeshev_pseudobulk_counts.parquet'
pb_meta_out = CACHE / 'velmeshev_pseudobulk_meta.csv'
if not pb_out.exists():
    t0 = time.time()
    zip_path = DATA / 'DS01_velmeshev_rawMatrix.zip'
    print("[Phase0b] Downloading Velmeshev rawMatrix.zip (755 MB)...")
    r = subprocess.run(['curl', '-4', '-fSL', '--retry', '3', '-A', UA, '-o', str(zip_path),
                        'https://cells.ucsc.edu/autism/rawMatrix.zip'], capture_output=True, text=True)
    if not (r.returncode == 0 and zip_path.exists()):
        raise RuntimeError(f"Velmeshev download failed: {r.stderr[:200]}")
    print(f"[Phase0b] Downloaded {zip_path.stat().st_size/1e6:.1f} MB in {time.time()-t0:.1f}s")

    meta = pd.read_csv(DATA / 'DS02_velmeshev_meta.tsv', sep='\t')
    print(f"[Phase0b] Velmeshev meta shape={meta.shape}, cols={list(meta.columns)}")
    # Identify barcode, donor, diagnosis, region, cluster columns
    cell_col = meta.columns[0]
    meta_idx = meta.set_index(cell_col)

    with zipfile.ZipFile(zip_path) as zf:
        names = zf.namelist()
        print("[Phase0b] rawMatrix.zip contents:", names)
        barcodes_name = [n for n in names if 'barcodes' in n.lower()][0]
        genes_name = [n for n in names if 'genes' in n.lower() or 'features' in n.lower()][0]
        mtx_name = [n for n in names if n.endswith('.mtx') or n.endswith('.mtx.gz')][0]

        def open_member(name):
            raw = zf.open(name)
            return gzip.open(raw, 'rt') if name.endswith('.gz') else (line.decode('utf-8') for line in raw)

        barcodes = [line.strip().split('\t')[0] for line in open_member(barcodes_name)]
        gene_rows = [line.strip().split('\t') for line in open_member(genes_name)]
        gene_symbols = [row[1] if len(row) > 1 else row[0] for row in gene_rows]
        print(f"[Phase0b] n_barcodes={len(barcodes)}, n_genes={len(gene_symbols)}")

        # Map target genes to 1-based MTX row indices
        gene_to_idx = {}
        for idx, sym in enumerate(gene_symbols, start=1):
            if sym in TARGET_SET and sym not in gene_to_idx:
                gene_to_idx[sym] = idx
        idx_to_pos = {idx: pos for pos, (sym, idx) in enumerate(sorted(gene_to_idx.items()))}
        ordered_syms = [sym for sym, _ in sorted(gene_to_idx.items())]
        print(f"[Phase0b] Matched {len(ordered_syms)}/{len(TARGET_GENES)} target genes in Velmeshev rawMatrix")

        # Map 1-based MTX column indices to donor x region x cluster group IDs
        # Align barcodes with meta
        meta_aligned = meta_idx.reindex(barcodes)
        # Build group key
        grp_keys = (meta_aligned['individual'].astype(str) + '|' +
                    meta_aligned['region'].astype(str) + '|' +
                    meta_aligned['cluster'].astype(str)).values
        unique_grps, col_to_grp = np.unique(grp_keys, return_inverse=True)
        n_grps = len(unique_grps)
        n_genes_keep = len(ordered_syms)
        print(f"[Phase0b] Aggregating {len(barcodes)} cells into {n_grps} donor x region x cluster pseudobulk groups...")

        # Stream MTX directly without loading full sparse matrix into RAM!
        pb_mat = np.zeros((n_grps, n_genes_keep), dtype=np.int64)
        total_umi = np.zeros(n_grps, dtype=np.int64)
        cell_counts = np.bincount(col_to_grp, minlength=n_grps)

        # Build fast lookup array for 1-based gene idx -> compact pos (-1 if not kept)
        max_gene_idx = len(gene_symbols) + 2
        row_lookup = np.full(max_gene_idx, -1, dtype=np.int32)
        for g_idx, pos in idx_to_pos.items():
            row_lookup[g_idx] = pos

        raw_mtx = zf.open(mtx_name)
        f_mtx = gzip.open(raw_mtx, 'rt') if mtx_name.endswith('.gz') else (b.decode('utf-8') for b in raw_mtx)
        header_skipped = False
        n_entries = 0
        t1 = time.time()
        for line in f_mtx:
            if line.startswith('%'):
                continue
            if not header_skipped:
                header_skipped = True
                continue
            parts = line.split()
            r_idx = int(parts[0])
            c_idx = int(parts[1]) - 1
            val = int(float(parts[2]))
            g_id = col_to_grp[c_idx]
            total_umi[g_id] += val
            pos = row_lookup[r_idx]
            if pos >= 0:
                pb_mat[g_id, pos] += val
            n_entries += 1
        print(f"[Phase0b] Streamed {n_entries:,} nonzero UMI entries in {time.time()-t1:.1f}s")

    # Build pseudobulk DataFrame + metadata
    pb_df = pd.DataFrame(pb_mat, index=unique_grps, columns=ordered_syms)
    pb_df.index.name = 'group_id'
    pb_df.to_parquet(pb_out)

    # Metadata per group
    meta_aligned = meta_aligned.copy()
    meta_aligned['group_id'] = grp_keys
    grp_meta = meta_aligned.groupby('group_id').first().loc[unique_grps].reset_index()
    grp_meta['n_cells'] = cell_counts
    grp_meta['total_umi'] = total_umi
    grp_meta.to_csv(pb_meta_out, index=False)
    print(f"[Phase0b] Saved {pb_out} ({pb_out.stat().st_size/1e6:.2f} MB) & {pb_meta_out}")

    # Free 755MB zip immediately!
    zip_path.unlink()
    print("[Phase0b] Deleted rawMatrix.zip to preserve /tmp disk space.")

# --- 2. Quick inspect DS09_dev_immune.h5ad, DS05_wamsley_deg.xlsx, DS37_gene_sets.zip ---
print("\n=== INSPECTING DS09_dev_immune.h5ad ===")
with h5py.File(DATA / 'DS09_dev_immune.h5ad', 'r') as f:
    print("Top keys:", list(f.keys()))
    if 'obs' in f:
        print("obs keys:", list(f['obs'].keys())[:20])
    if 'var' in f:
        print("var keys:", list(f['var'].keys())[:10])
    if 'X' in f:
        print("X type:", type(f['X']), getattr(f['X'], 'shape', list(f['X'].keys()) if hasattr(f['X'], 'keys') else ''))

print("\n=== INSPECTING DS05_wamsley_deg.xlsx ===")
xl = pd.ExcelFile(DATA / 'DS05_wamsley_deg.xlsx')
print("Sheets:", xl.sheet_names[:15])

print("\n=== INSPECTING DS37_gene_sets.zip ===")
with zipfile.ZipFile(DATA / 'DS37_gene_sets.zip') as zf:
    print("Files:", zf.namelist()[:20])
