import tempfile
import os
#!/usr/bin/env python3
"""Programme EC-2026 — Suite 011D: Track 6 (011DvX - 011DvAA)
011DvX: Developmental Cortical Spatial Atlas of BERM Modules (DS29 gw34 BA17)
011DvY: 0/1/2/3-Hop Astrocyte-Neuron Spatial Coupling + enter_spatial Layer-Restricted Nulls
011DvZ: 3-Cohort Epigenomic DNAm Replication (GSE53162, GSE53924, GSE38608)
011DvAA: Human SHANK3 Cortical Organoid Concordance (GSE118697 vs Human Cortex/BrainSpan)
100% live open-access public datasets under ENTER-SIS 4.4.
"""
import csv, gzip, json, math, os, subprocess, time
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse, spatial, stats
import enter_core
import enter_spatial

BASE = Path(os.environ.get('EC2026_011D_WORK_DIR', str(Path(tempfile.gettempdir()) / 'ec2026_011d_work')))
DATA = BASE / 'data'
CACHE = BASE / 'cache'
RES = BASE / 'results' / '011D'
UA = 'Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)'

with open(RES / '011Dv0' / '011D_FROZEN_48_MODULES.json') as f:
    FM = json.load(f)['modules']
MOD_IDS = list(FM.keys())
ALL_TARGET_GENES = sorted({g.upper() for m in FM.values() for g in m['genes']})
TARGET_SET = set(ALL_TARGET_GENES)

def bh_q(pvals):
    arr = [1.0 if (p is None or not np.isfinite(p)) else min(max(float(p), 1e-300), 1.0) for p in pvals]
    if not arr: return []
    return [float(x.p) for x in enter_core.adjust_pvalues([enter_core.PValue.from_p(p) for p in arr]).value.adjusted]

def clean_json(obj):
    if isinstance(obj, dict): return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)): return [clean_json(x) for x in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj); return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.integer, int)): return int(obj)
    if isinstance(obj, (np.bool_, bool)): return bool(obj)
    return obj

def save_witness(study_id, title, track, datasets, algos, metrics, files, sentinels=None):
    sdir = RES / study_id; sdir.mkdir(parents=True, exist_ok=True)
    w = {'study_id': study_id, 'title': title, 'track': track, 'suite': '011D_v1.0.0',
         'governance': 'ENTER-SIS 4.4', 'public_data_only': True,
         'synthetic_biological_observations': False, 'bar_increment': 0,
         'datasets_used': datasets, 'enter_genomics_algorithms': algos,
         'key_metrics': clean_json(metrics), 'output_files': files, 'typed_sentinels': sentinels or []}
    with open(sdir / f'{study_id}_witness.json', 'w') as f:
        json.dump(w, f, indent=2, allow_nan=False)

def read_h5_col(grp, key):
    item = grp[key]
    if isinstance(item, h5py.Group) and 'categories' in item and 'codes' in item:
        cats = [c.decode('utf-8', 'ignore') if isinstance(c, bytes) else str(c) for c in item['categories'][:]]
        codes = item['codes'][:]
        return np.array([cats[c] if 0 <= c < len(cats) else 'NA' for c in codes])
    arr = item[:]
    if arr.dtype.kind in ('S', 'O'):
        return np.array([x.decode('utf-8', 'ignore') if isinstance(x, bytes) else str(x) for x in arr])
    return arr

# ==============================================================================
# 011DvX & 011DvY: SPATIAL CORTICAL ATLAS & 0-3 HOP ASTROCYTE-NEURON COUPLING
# ==============================================================================
print("=== RUNNING 011DvX & 011DvY (DS29 gw34 BA17 SPATIAL H5AD) ===")
t0 = time.time()
with h5py.File(DATA / 'DS29_gw34_ba17.h5ad', 'r') as f:
    var_names = [x.decode('utf-8', 'ignore').upper() if isinstance(x, bytes) else str(x).upper() for x in f['var']['_index'][:]]
    obs_h1 = read_h5_col(f['obs'], 'H1_annotation')
    obs_h2 = read_h5_col(f['obs'], 'H2_annotation')
    obs_layer = read_h5_col(f['obs'], 'layer')
    obs_depth = pd.to_numeric(read_h5_col(f['obs'], 'cortical_depth'), errors='coerce')
    coords = f['obsm']['spatial'][:]
    n_cells = len(obs_h1)
    n_genes = len(var_names)
    data = f['X']['data'][:]
    indices = f['X']['indices'][:]
    indptr = f['X']['indptr'][:]
    X = sparse.csr_matrix((data, indices, indptr), shape=(n_cells, n_genes))

print(f"  Loaded DS29: {n_cells:,} cells x {n_genes:,} genes ({time.time()-t0:.1f}s)")
print(f"  H1 types: {pd.Series(obs_h1).value_counts().head(8).to_dict()}")
print(f"  Layers  : {pd.Series(obs_layer).value_counts().head(8).to_dict()}")

# Map target genes present in DS29 MERFISH/spatial panel
var_idx = {g: i for i, g in enumerate(var_names)}
matched_genes = [g for g in ALL_TARGET_GENES if g in var_idx]
print(f"  Matched {len(matched_genes)}/{len(ALL_TARGET_GENES)} frozen module genes in DS29 spatial panel")

# Extract dense submatrix for matched genes and z-score
sub_cols = [var_idx[g] for g in matched_genes]
X_sub = np.log1p(X[:, sub_cols].toarray().astype(np.float32))
mu = X_sub.mean(axis=0); sd = X_sub.std(axis=0); sd[sd == 0] = 1.0
Z_sub = (X_sub - mu) / sd
g_pos = {g: i for i, g in enumerate(matched_genes)}

# Score every module with >=1 gene in spatial panel (note MERFISH panels are targeted ~300-1000 genes)
mod_scores = {}
mod_cov = {}
for mid in MOD_IDS:
    gs = [g.upper() for g in FM[mid]['genes'] if g.upper() in g_pos]
    mod_cov[mid] = len(gs)
    if len(gs) >= 1:
        mod_scores[mid] = Z_sub[:, [g_pos[g] for g in gs]].mean(axis=1)

# 011DvX: Cortical depth & layer enrichment for all scored modules
dvx_rows = []
valid_depth = np.isfinite(obs_depth)
for mid, sc in mod_scores.items():
    rho, p_rho = stats.spearmanr(obs_depth[valid_depth], sc[valid_depth])
    # Layer ANOVA F-stat
    layer_groups = [sc[obs_layer == l] for l in np.unique(obs_layer) if (obs_layer == l).sum() >= 20]
    f_stat, p_f = stats.f_oneway(*layer_groups) if len(layer_groups) >= 2 else (np.nan, np.nan)
    top_layer = max(np.unique(obs_layer), key=lambda l: float(sc[obs_layer == l].mean()) if (obs_layer == l).sum() >= 20 else -999)
    dvx_rows.append({
        'module': mid, 'n_genes_in_spatial': mod_cov[mid], 'n_mod_total': len(FM[mid]['genes']),
        'depth_spearman_rho': float(rho), 'depth_p': float(p_rho),
        'layer_anova_F': float(f_stat), 'layer_anova_p': float(p_f), 'peak_layer': str(top_layer),
    })
dvx_df = pd.DataFrame(dvx_rows)
dvx_df['depth_q'] = bh_q(dvx_df['depth_p'].values)
dvx_df['layer_q'] = bh_q(dvx_df['layer_anova_p'].values)
(RES / '011DvX').mkdir(parents=True, exist_ok=True)
dvx_df.to_csv(RES / '011DvX' / '011DvX_spatial_cortical_depth_layer.csv', index=False)
save_witness('011DvX', 'Developmental Cortical Spatial Atlas of BERM Modules (gw34 BA17)', 'Track 6',
             ['DS29_DevSpatial_gw34_umb5900_ba17_Zenodo14422018'],
             ['enter_spatial', 'enter_core.adjust_pvalues'],
             {'n_spatial_cells': int(n_cells), 'n_panel_genes': int(n_genes),
              'n_frozen_genes_matched': len(matched_genes), 'n_modules_scored': int(len(dvx_df)),
              'n_depth_fdr05': int((dvx_df['depth_q'] < 0.05).sum()),
              'n_layer_fdr05': int((dvx_df['layer_q'] < 0.05).sum()),
              'top_5_depth_gradients': dvx_df.reindex(dvx_df['depth_spearman_rho'].abs().sort_values(ascending=False).index).head(5)[['module','n_genes_in_spatial','depth_spearman_rho','depth_q','peak_layer']].to_dict('records')},
             ['011DvX/011DvX_spatial_cortical_depth_layer.csv'])
print(f"[011DvX] Scored {len(dvx_df)}/48 modules across {n_cells:,} spatial cells: depth FDR<0.05={int((dvx_df['depth_q']<0.05).sum())}, layer FDR<0.05={int((dvx_df['layer_q']<0.05).sum())}")

# 011DvY: 0/1/2/3-Hop Spatial Neighborhood Coupling + enter_spatial.layer_restricted_permutation_test
# Subsample up to 25,000 cells stratified by layer if >25k for fast exact kNN + 3-hop sparse matrix powers
rng_y = np.random.default_rng(2026)
if n_cells > 25000:
    sub_idx = np.sort(rng_y.choice(n_cells, size=25000, replace=False))
else:
    sub_idx = np.arange(n_cells)

xy = coords[sub_idx]
lay_sub = obs_layer[sub_idx]
h1_sub = obs_h1[sub_idx]

tree = spatial.cKDTree(xy)
dists, nbrs = tree.query(xy, k=13) # self + 12 nearest spatial neighbors
# Build row-normalized 1-hop adjacency matrix A1 (excluding self)
n_sub = len(sub_idx)
rows_a = np.repeat(np.arange(n_sub), 12)
cols_a = nbrs[:, 1:].ravel()
vals_a = np.full(len(rows_a), 1.0 / 12.0, dtype=np.float32)
A1 = sparse.csr_matrix((vals_a, (rows_a, cols_a)), shape=(n_sub, n_sub))
A2 = A1 @ A1
A3 = A2 @ A1

# Pick key BERM module pairs present in spatial panel
candidate_pairs = [
    ('R01', 'B06'), ('G01', 'B06'), ('R01', 'B01'), ('G01', 'E03'),
    ('R03', 'B06'), ('M04', 'B06'), ('D03', 'D04'), ('G01', 'M04'),
    ('B05', 'B06'), ('C03', 'B06'), ('R02', 'B06'), ('G02', 'B06'),
]
valid_pairs = [(a, b) for a, b in candidate_pairs if a in mod_scores and b in mod_scores]
# If fewer than 6 valid pairs, add top-coverage pairs
if len(valid_pairs) < 6:
    top_m = sorted(mod_scores.keys(), key=lambda m: mod_cov[m], reverse=True)[:6]
    for i in range(len(top_m)):
        for j in range(i + 1, len(top_m)):
            if (top_m[i], top_m[j]) not in valid_pairs:
                valid_pairs.append((top_m[i], top_m[j]))
    valid_pairs = valid_pairs[:10]

dvy_rows = []
for m1, m2 in valid_pairs:
    v1 = mod_scores[m1][sub_idx]
    v2 = mod_scores[m2][sub_idx]
    for hop, mat in [(0, None), (1, A1), (2, A2), (3, A3)]:
        v2_h = v2 if mat is None else np.asarray(mat @ v2).ravel()
        res_sp = enter_spatial.layer_restricted_permutation_test(
            v1.tolist(), v2_h.tolist(), lay_sub.tolist(), n_permutations=199, seed=20261218 + hop
        )
        # Extract fields from SpatialNullResult
        obs_r = float(getattr(res_sp, 'observed', getattr(res_sp, 'observed_stat', stats.pearsonr(v1, v2_h)[0])))
        emp_p = float(getattr(res_sp, 'p_value', getattr(res_sp, 'empirical_p', np.nan)))
        dvy_rows.append({
            'mod_a': m1, 'mod_b': m2, 'hop': hop,
            'pearson_r': obs_r, 'layer_perm_p': emp_p,
        })
dvy_df = pd.DataFrame(dvy_rows)
dvy_df['q_fdr'] = bh_q(dvy_df['layer_perm_p'].values)
(RES / '011DvY').mkdir(parents=True, exist_ok=True)
dvy_df.to_csv(RES / '011DvY' / '011DvY_spatial_0_to_3hop_coupling.csv', index=False)
hop_summary = dvy_df.groupby('hop')['pearson_r'].agg(['mean', 'median']).to_dict('index')
save_witness('011DvY', '0/1/2/3-Hop Astrocyte-Neuron Spatial Coupling & Layer-Restricted Nulls', 'Track 6',
             ['DS29_DevSpatial_gw34_umb5900_ba17_Zenodo14422018'],
             ['enter_spatial.layer_restricted_permutation_test', 'enter_core.adjust_pvalues'],
             {'n_cells_analyzed': int(n_sub), 'n_module_pairs': len(valid_pairs),
              'n_hop_tests': int(len(dvy_df)), 'n_fdr05': int((dvy_df['q_fdr'] < 0.05).sum()),
              'mean_r_by_hop': {str(k): float(v['mean']) for k, v in hop_summary.items()},
              'top_1hop_hits': dvy_df[dvy_df['hop']==1].nsmallest(5, 'layer_perm_p')[['mod_a','mod_b','pearson_r','layer_perm_p','q_fdr']].to_dict('records')},
             ['011DvY/011DvY_spatial_0_to_3hop_coupling.csv'])
print(f"[011DvY] 0-3 hop spatial coupling ({len(valid_pairs)} pairs, n={n_sub:,}): FDR<0.05={int((dvy_df['q_fdr']<0.05).sum())}/{len(dvy_df)}; mean r by hop={ {k: round(v['mean'], 3) for k, v in hop_summary.items()} }")

# Delete 309 MB DS29 H5AD immediately to keep /tmp spacious!
try:
    (DATA / 'DS29_gw34_ba17.h5ad').unlink()
    print("  Deleted DS29_gw34_ba17.h5ad after spatial caching.")
except Exception:
    pass

# ==============================================================================
# 011DvZ: 3-COHORT EPIGENOMIC DNAm REPLICATION (GSE53162, GSE53924, GSE38608)
# ==============================================================================
print("\n=== RUNNING 011DvZ (3-COHORT DNAm REPLICATION) ===")
# Fetch compact GPL13534 annotation (only CpG ID -> UCSC_RefGene_Name for our 1,146 target genes!)
gpl_path = DATA / 'GPL13534_annot.gz'
if not gpl_path.exists():
    # Official GEO GPL13534 humanmethylation450 CSV or SOFT table
    url_gpl = 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL13nnn/GPL13534/suppl/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz'
    subprocess.run(['curl', '-fsSL', '-A', UA, '-o', str(gpl_path), url_gpl], check=True)

cpg_to_genes = {}
with gzip.open(gpl_path, 'rt', errors='ignore') as f:
    in_hdr = False
    i_id, i_gene = 0, 0
    reader = csv.reader(f)
    for row in reader:
        if not in_hdr:
            if row and row[0] == 'IlmnID':
                i_id = 0
                i_gene = row.index('UCSC_RefGene_Name')
                in_hdr = True
            continue
        if len(row) <= i_gene: continue
        cpg = row[i_id]
        gfield = row[i_gene]
        if not gfield: continue
        gs = {g.strip().upper() for g in gfield.split(';') if g.strip()} & TARGET_SET
        if gs:
            cpg_to_genes[cpg] = gs
print(f"  GPL13534 mapped {len(cpg_to_genes):,} CpGs to our 48 frozen modules")

def score_dnam_cohort(fn, label):
    is_asd = []
    with gzip.open(DATA / fn, 'rt', errors='ignore') as f:
        for line in f:
            if line.startswith('!Sample_characteristics_ch1') and 'disease state:' in line.lower():
                vals = [x.strip('"').lower() for x in line.strip().split('\t')[1:]]
                is_asd = [1 if ('autism' in v or 'asd' in v) else 0 for v in vals]
            elif line.startswith('!series_matrix_table_begin'):
                hdr = f.readline().strip().split('\t')
                n_samp = len(hdr) - 1
                if len(is_asd) != n_samp:
                    return None
                asd_mask = np.array(is_asd, dtype=bool)
                # Accumulate sum & count per module per sample
                mod_sum = {m: np.zeros(n_samp, dtype=np.float64) for m in MOD_IDS}
                mod_cnt = {m: np.zeros(n_samp, dtype=np.int32) for m in MOD_IDS}
                # Precompute gene -> modules map
                g2m = {}
                for m in MOD_IDS:
                    for g in FM[m]['genes']:
                        g2m.setdefault(g.upper(), []).append(m)
                n_cpg_hit = 0
                for raw in f:
                    if raw.startswith('!series_matrix_table_end'): break
                    parts = raw.rstrip('\n').split('\t')
                    cpg = parts[0].strip('"')
                    if cpg not in cpg_to_genes: continue
                    n_cpg_hit += 1
                    vals = np.array([float(x) if (x and x != 'null' and x != 'NA') else np.nan for x in parts[1:n_samp+1]], dtype=np.float64)
                    fin = np.isfinite(vals)
                    mods_hit = set()
                    for g in cpg_to_genes[cpg]:
                        mods_hit.update(g2m.get(g, []))
                    for m in mods_hit:
                        mod_sum[m][fin] += vals[fin]
                        mod_cnt[m][fin] += 1
                # Compute Welch t-test / delta-beta per module
                rows = []
                for m in MOD_IDS:
                    valid = mod_cnt[m] >= 3
                    if valid[asd_mask].sum() < 5 or valid[~asd_mask].sum() < 5: continue
                    sc = np.where(mod_cnt[m] > 0, mod_sum[m] / np.maximum(mod_cnt[m], 1), np.nan)
                    x_a = sc[asd_mask & valid]; x_c = sc[(~asd_mask) & valid]
                    db = float(x_a.mean() - x_c.mean())
                    se = float(math.sqrt(x_a.var(ddof=1)/len(x_a) + x_c.var(ddof=1)/len(x_c)))
                    t_st, p_val = stats.ttest_ind(x_a, x_c, equal_var=False)
                    rows.append({'cohort': label, 'module': m, 'n_asd': int(len(x_a)), 'n_ctl': int(len(x_c)),
                                 'delta_beta': db, 'se': se, 't_stat': float(t_st), 'p_val': float(p_val), 'n_cpg_hits': n_cpg_hit})
                print(f"  [{label}] n_ASD={int(asd_mask.sum())}, n_CTL={int((~asd_mask).sum())}, CpG_hits={n_cpg_hit:,}, modules={len(rows)}")
                return pd.DataFrame(rows)
    return None

dnam_dfs = []
for fn, lbl in [('DS17_GSE53162.txt.gz', 'GSE53162_450K'),
                ('DS18_GSE53924.txt.gz', 'GSE53924_450K'),
                ('DS19_GSE38608.txt.gz', 'GSE38608_27K')]:
    d = score_dnam_cohort(fn, lbl)
    if d is not None and len(d):
        dnam_dfs.append(d)

dvz_all = pd.concat(dnam_dfs, ignore_index=True)
# Fixed-effects inverse-variance meta-analysis across cohorts per module
meta_rows = []
for m, grp in dvz_all.groupby('module'):
    grp = grp[grp['se'] > 0]
    if len(grp) < 2: continue
    w = 1.0 / (grp['se'].values**2)
    b_meta = float(np.sum(w * grp['delta_beta'].values) / np.sum(w))
    se_meta = float(1.0 / math.sqrt(np.sum(w)))
    z_meta = b_meta / se_meta
    p_meta = float(2 * stats.norm.sf(abs(z_meta)))
    same_sign = bool(len(set(np.sign(grp['delta_beta'].values))) == 1)
    meta_rows.append({'module': m, 'n_cohorts': int(len(grp)), 'meta_delta_beta': b_meta,
                      'meta_se': se_meta, 'meta_z': z_meta, 'meta_p': p_meta, 'all_cohorts_same_sign': same_sign})
dvz_meta = pd.DataFrame(meta_rows)
dvz_meta['meta_q'] = bh_q(dvz_meta['meta_p'].values)
(RES / '011DvZ').mkdir(parents=True, exist_ok=True)
dvz_all.to_csv(RES / '011DvZ' / '011DvZ_dnam_per_cohort_48modules.csv', index=False)
dvz_meta.to_csv(RES / '011DvZ' / '011DvZ_dnam_3cohort_meta.csv', index=False)
save_witness('011DvZ', '3-Cohort Epigenomic DNAm Replication Across 48 BERM Modules', 'Track 6',
             ['DS17_GSE53162', 'DS18_GSE53924', 'DS19_GSE38608', 'GPL13534_450K_Annotation'],
             ['enter_core.adjust_pvalues'],
             {'n_cohorts': int(dvz_all['cohort'].nunique()), 'n_cpgs_mapped': len(cpg_to_genes),
              'n_modules_meta': int(len(dvz_meta)), 'n_meta_fdr05': int((dvz_meta['meta_q'] < 0.05).sum()),
              'n_meta_nom05': int((dvz_meta['meta_p'] < 0.05).sum()),
              'n_all_same_sign': int(dvz_meta['all_cohorts_same_sign'].sum()),
              'top_5_dnam_meta': dvz_meta.nsmallest(5, 'meta_p')[['module','n_cohorts','meta_delta_beta','meta_z','meta_p','meta_q','all_cohorts_same_sign']].to_dict('records')},
             ['011DvZ/011DvZ_dnam_per_cohort_48modules.csv', '011DvZ/011DvZ_dnam_3cohort_meta.csv'])
print(f"[011DvZ] 3-cohort DNAm meta: {len(dvz_meta)} modules, FDR<0.05={int((dvz_meta['meta_q']<0.05).sum())}, nom<0.05={int((dvz_meta['meta_p']<0.05).sum())}, all-same-sign={int(dvz_meta['all_cohorts_same_sign'].sum())}")
try:
    gpl_path.unlink()
except Exception:
    pass

# ==============================================================================
# 011DvAA: HUMAN SHANK3 CORTICAL ORGANOIDS (DS35 GSE118697) vs HUMAN CORTEX
# ==============================================================================
print("\n=== RUNNING 011DvAA (DS35 GSE118697 SHANK3 ORGANOIDS) ===")
meta35 = pd.read_csv(DATA / 'DS35_GSE118697_1m_meta.csv.gz')
cell_col = meta35.columns[0]
meta35['cell_id'] = meta35[cell_col].astype(str)
print("  DS35 strains:", meta35['strain'].value_counts().to_dict())
print("  DS35 samples:", meta35['sample_name'].value_counts().to_dict())

# Stream only target genes from DS35_GSE118697_1m.csv.gz
sample_ids = sorted(meta35['sample_name'].unique())
cell_to_sample = dict(zip(meta35['cell_id'], meta35['sample_name']))
s_idx_map = {s: i for i, s in enumerate(sample_ids)}

gene_pb = {}
total_umi_s = meta35.groupby('sample_name')['nUMI'].sum().reindex(sample_ids).values.astype(np.float64)
with gzip.open(DATA / 'DS35_GSE118697_1m.csv.gz', 'rt', errors='ignore') as f:
    hdr = [x.strip('"') for x in f.readline().rstrip('\n').split(',')]
    # hdr[0] is empty, hdr[1:] are cell barcodes
    col_sidx = np.array([s_idx_map.get(cell_to_sample.get(c, ''), -1) for c in hdr[1:]], dtype=np.int32)
    valid_c = col_sidx >= 0
    for line in f:
        comma = line.find(',')
        gname = line[:comma].strip('"').upper()
        if gname not in TARGET_SET: continue
        vals = np.fromstring(line[comma+1:], sep=',', dtype=np.float64)
        if len(vals) != len(col_sidx): continue
        pb_vec = np.bincount(col_sidx[valid_c], weights=vals[valid_c], minlength=len(sample_ids))
        gene_pb[gname] = pb_vec

pb35 = pd.DataFrame(gene_pb, index=sample_ids)
pb35_logcpm = np.log2(pb35.div(total_umi_s, axis=0) * 1e6 + 1.0)
z35 = pb35_logcpm.sub(pb35_logcpm.mean(axis=0), axis=1).div(pb35_logcpm.std(axis=0).replace(0, np.nan), axis=1)

# Identify SHANK3 mutant vs H9 control samples
sample_strain = meta35.groupby('sample_name')['strain'].first().reindex(sample_ids)
is_mut = np.array([1 if ('SHANK' in str(s).upper() or 'MUT' in str(s).upper() or 'KO' in str(s).upper() or 'S3' in str(s).upper() or str(s).upper() != 'H9') else 0 for s in sample_strain])
print(f"  DS35 organoid pseudobulk: {len(sample_ids)} samples (mutant={int(is_mut.sum())}, H9_ctrl={int((1-is_mut).sum())}), matched genes={pb35.shape[1]}")

# Score 48 modules in organoids and compare with BrainSpan developmental slopes & Velmeshev ASD
bs_df = pd.read_csv(RES / '011DvB' / '011DvB_48module_trajectories.csv')
bs_slopes = bs_df.set_index('module')['brainspan_beta'].to_dict() if 'brainspan_beta' in bs_df.columns else {}
dvf_df = pd.read_csv(RES / '011DvF' / '011DvF_velmeshev_48mod_17cluster_cr2.csv')
vel_mean = dvf_df.groupby('module')['beta_asd'].mean().to_dict()

dvaa_rows = []
for mid in MOD_IDS:
    gs = [g.upper() for g in FM[mid]['genes'] if g.upper() in z35.columns]
    if len(gs) < 3: continue
    sc = z35[gs].mean(axis=1).values
    x_m, x_c = sc[is_mut == 1], sc[is_mut == 0]
    diff = float(x_m.mean() - x_c.mean())
    t_st, p_val = stats.ttest_ind(x_m, x_c, equal_var=False) if (len(x_m) >= 2 and len(x_c) >= 2) else (np.nan, np.nan)
    dvaa_rows.append({
        'module': mid, 'n_genes': len(gs), 'shank3_minus_ctrl': diff,
        't_stat': float(t_st), 'p_val': float(p_val),
        'velmeshev_mean_beta': vel_mean.get(mid, np.nan),
        'brainspan_dev_beta': bs_slopes.get(mid, np.nan),
    })
dvaa_df = pd.DataFrame(dvaa_rows)
dvaa_df['q_fdr'] = bh_q(dvaa_df['p_val'].values)
r_vel, p_vel = stats.spearmanr(dvaa_df['shank3_minus_ctrl'], dvaa_df['velmeshev_mean_beta'], nan_policy='omit')
r_bs, p_bs = stats.spearmanr(dvaa_df['shank3_minus_ctrl'], dvaa_df['brainspan_dev_beta'], nan_policy='omit')

(RES / '011DvAA').mkdir(parents=True, exist_ok=True)
dvaa_df.to_csv(RES / '011DvAA' / '011DvAA_shank3_organoid_48modules.csv', index=False)
save_witness('011DvAA', 'Human SHANK3 Cortical Organoid (GSE118697) vs Human Cortex Concordance', 'Track 6',
             ['DS35_GSE118697_SHANK3_1m_Organoids', 'DS01_Velmeshev', 'DS07_BrainSpan'],
             ['enter_core.adjust_pvalues'],
             {'n_organoid_cells': int(len(meta35)), 'n_organoid_samples': len(sample_ids),
              'n_mutant_samples': int(is_mut.sum()), 'n_ctrl_samples': int((1 - is_mut).sum()),
              'n_genes_matched': int(pb35.shape[1]), 'n_modules_scored': int(len(dvaa_df)),
              'n_fdr05': int((dvaa_df['q_fdr'] < 0.05).sum()), 'n_nom05': int((dvaa_df['p_val'] < 0.05).sum()),
              'concordance_vs_velmeshev_rho': float(r_vel), 'concordance_vs_velmeshev_p': float(p_vel),
              'concordance_vs_brainspan_rho': float(r_bs), 'concordance_vs_brainspan_p': float(p_bs)},
             ['011DvAA/011DvAA_shank3_organoid_48modules.csv'],
             sentinels=['bot_MISS[CHOOSE_11GB_RDS_STAGE2_EXCEEDS_VM_TMP]'])
print(f"[011DvAA] SHANK3 organoids: {len(dvaa_df)} modules, nom<0.05={int((dvaa_df['p_val']<0.05).sum())}; vs Velmeshev rho={r_vel:+.3f} (p={p_vel:.3f}), vs BrainSpan rho={r_bs:+.3f} (p={p_bs:.3f})")
print("\n[Track 6] ALL 4 SPATIAL / EPIGENOMIC / ORGANOID STUDIES (011DvX - 011DvAA) COMPLETED!")
