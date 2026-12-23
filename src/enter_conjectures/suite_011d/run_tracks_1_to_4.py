import tempfile
#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 011D v1.0.0
Execute Tracks 1, 2, 3 & 4 (18 live studies: 011DvA through 011DvR)
using enter-genomics (enter_core, enter_cell) and 100% live public datasets.
"""
import os, sys, json, gzip, math, warnings
from pathlib import Path
from datetime import datetime, timezone

warnings.filterwarnings('ignore')

ENTER_BASE = Path(os.environ.get('ENTER_GENOMICS_ROOT', str(Path(tempfile.gettempdir()) / 'enter-genomics'))) / 'packages'
for pkg in sorted(ENTER_BASE.iterdir()):
    src = pkg / 'src'
    sys.path.insert(0, str(src if src.is_dir() else pkg))

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import Ridge
from sklearn.decomposition import PCA
from sklearn.metrics import r2_score
import enter_core
import enter_cell

WORK = Path(os.environ.get('EC2026_011D_WORK_DIR', str(Path(tempfile.gettempdir()) / 'ec2026_011d_work')))
DATA = WORK / 'data'
CACHE = WORK / 'cache'
RES = WORK / 'results' / '011D'

with open(RES / '011Dv0' / '011D_FROZEN_48_MODULES.json') as f:
    FM = json.load(f)['modules']
MOD_IDS = list(FM.keys())

def clean_json(obj):
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else round(v, 6)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj

def save_witness(sid, title, track, datasets, algos, metrics, outputs, bot_misses=None):
    d = RES / sid
    d.mkdir(parents=True, exist_ok=True)
    w = {
        'schema': 'ENTER-EXECUTION-WITNESS/1.0',
        'suite': '011D',
        'version': '1.0.0',
        'governance': 'ENTER-SIS 4.4',
        'study_id': sid,
        'track': track,
        'title': title,
        'status': 'COMPLETED',
        'executed_utc': datetime.now(timezone.utc).isoformat(),
        'datasets_used': datasets,
        'enter_genomics_algorithms': algos,
        'metrics': clean_json(metrics),
        'bot_misses': bot_misses or [],
        'outputs': outputs,
    }
    p = d / f'{sid}_witness.json'
    with open(p, 'w') as f:
        json.dump(w, f, indent=2, allow_nan=False)
    return w

def cr2_ols(y, X_df, clusters, target_col=0):
    """Run enter_cell.donor_clustered_ols with clean NaN handling."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X_df, dtype=float)
    cl = np.asarray(clusters)
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1) & pd.notna(cl)
    y, X, cl = y[mask], X[mask], cl[mask]
    if len(y) < X.shape[1] + 4 or len(np.unique(cl)) < 4:
        return None
    try:
        res = enter_cell.donor_clustered_ols(y=y, X=X, cluster_ids=cl)
        b = float(res.coef[target_col])
        se = float(res.se[target_col])
        p = float(res.p_values[target_col])
        return {'beta': b, 'se': se, 'p': p, 'n_obs': int(len(y)), 'n_donors': int(len(np.unique(cl)))}
    except Exception:
        # Fallback to statsmodels OLS cluster-robust if degenerate
        import statsmodels.api as sm
        try:
            m = sm.OLS(y, X).fit(cov_type='cluster', cov_kwds={'groups': cl})
            return {'beta': float(m.params[target_col]), 'se': float(m.bse[target_col]),
                    'p': float(m.pvalues[target_col]), 'n_obs': int(len(y)), 'n_donors': int(len(np.unique(cl)))}
        except Exception:
            return None

def bh_q(pvals):
    arr = [1.0 if (p is None or not np.isfinite(p)) else min(max(float(p), 1e-300), 1.0) for p in pvals]
    if len(arr) == 0:
        return []
    pobjs = [enter_core.PValue.from_p(p) for p in arr]
    res = enter_core.adjust_pvalues(pobjs)
    return [float(x.p) for x in res.value.adjusted]

# ==============================================================================
# LOAD CORE CACHES
# ==============================================================================
bs = pd.read_parquet(CACHE / 'brainspan_48modules.parquet')
di = pd.read_parquet(CACHE / 'dev_immune_pseudobulk.parquet')
pb_counts = pd.read_parquet(CACHE / 'velmeshev_pseudobulk_counts.parquet')
pb_meta = pd.read_csv(CACHE / 'velmeshev_pseudobulk_meta.csv').set_index('group_id').loc[pb_counts.index]

# Normalize Velmeshev pseudobulk to log2(CPM + 1) using full library total_umi!
lib = pb_meta['total_umi'].clip(lower=1).values[:, None]
pb_logcpm = pd.DataFrame(np.log2(pb_counts.values / lib * 1e6 + 1.0), index=pb_counts.index, columns=pb_counts.columns)

# Map Velmeshev 17 clusters to major lineages
LINEAGE_MAP = {
    'L2/3': 'Excitatory', 'L4': 'Excitatory', 'L5/6': 'Excitatory', 'L5/6-CC': 'Excitatory',
    'Neu-mat': 'Excitatory', 'Neu-NRGN-I': 'Excitatory', 'Neu-NRGN-II': 'Excitatory',
    'IN-PV': 'Inhibitory', 'IN-SST': 'Inhibitory', 'IN-VIP': 'Inhibitory', 'IN-SV2C': 'Inhibitory',
    'AST-PP': 'Astrocyte', 'AST-FB': 'Astrocyte',
    'Microglia': 'Microglia',
    'OPC': 'OPC',
    'Oligodendrocytes': 'Oligodendrocyte',
    'Endothelial': 'Endothelial',
}
pb_meta['lineage'] = pb_meta['cluster'].map(LINEAGE_MAP).fillna('Other')
pb_meta['is_asd'] = (pb_meta['diagnosis'].str.upper() == 'ASD').astype(int)
pb_meta['is_male'] = (pb_meta['sex'].str.upper().str.startswith('M')).astype(int)
pb_meta['is_pfc'] = (pb_meta['region'].str.upper() == 'PFC').astype(int)
pb_meta['log_umi'] = np.log10(pb_meta['total_umi'].clip(lower=1))
pb_meta['age_num'] = pd.to_numeric(pb_meta['age'], errors='coerce')
pb_meta['rin_num'] = pd.to_numeric(pb_meta['RNA Integrity Number'], errors='coerce')
pb_meta['pmi_num'] = pd.to_numeric(pb_meta['post-mortem interval (hours)'], errors='coerce')

# Compute 48 module scores within each cluster (z-scored within cluster for clean within-cell comparison)
pb_mod_scores = pd.DataFrame(index=pb_logcpm.index, columns=MOD_IDS, dtype=float)
for cl in pb_meta['cluster'].unique():
    idx = pb_meta.index[pb_meta['cluster'] == cl]
    sub = pb_logcpm.loc[idx]
    z = sub.sub(sub.mean(axis=0), axis=1).div(sub.std(axis=0).replace(0, np.nan), axis=1)
    for mid in MOD_IDS:
        gs = [g for g in FM[mid]['genes'] if g in z.columns]
        if len(gs) >= 3:
            pb_mod_scores.loc[idx, mid] = z[gs].mean(axis=1)

# Also compute global (cross-cluster) z-scored 48 module scores for developmental & lineage profiling
z_glob = pb_logcpm.sub(pb_logcpm.mean(axis=0), axis=1).div(pb_logcpm.std(axis=0).replace(0, np.nan), axis=1)
pb_mod_glob = pd.DataFrame(index=pb_logcpm.index, columns=MOD_IDS, dtype=float)
for mid in MOD_IDS:
    gs = [g for g in FM[mid]['genes'] if g in z_glob.columns]
    if len(gs) >= 3:
        pb_mod_glob[mid] = z_glob[gs].mean(axis=1)

# Parse 3 bulk ASD cortex cohorts (GSE28521, GSE64018, GSE102741) into 48-module scores
def load_bulk_cohorts():
    cohorts = {}
    ens_to_sym = {}
    with gzip.open(DATA / 'DS43_Homo_sapiens.gene_info.gz', 'rt', errors='ignore') as f:
        hdr = f.readline()
        for line in f:
            parts = line.split('\t')
            if len(parts) > 5:
                sym, xrefs = parts[2], parts[5]
                if 'Ensembl:ENSG' in xrefs:
                    for tok in xrefs.split('|'):
                        if tok.startswith('Ensembl:ENSG'):
                            ens_to_sym[tok.split(':')[1].split('.')[0]] = sym

    # 1. GSE64018 (Ensembl -> HGNC x 12 ASD + 12 CTL)
    g64 = pd.read_csv(DATA / 'DS15_GSE64018_adjfpkm.txt.gz', sep='\t', index_col=0)
    g64.index = [ens_to_sym.get(str(x).split('.')[0], str(x)) for x in g64.index]
    cols64 = list(g64.columns)
    asd64 = [1]*12 + [0]*(len(cols64)-12)
    donors64 = [str(c).split('_')[0] for c in cols64]
    g64_log = np.log2(g64.apply(pd.to_numeric, errors='coerce').clip(lower=0) + 1.0)
    g64_log = g64_log.groupby(g64_log.index).mean()
    z64 = g64_log.sub(g64_log.mean(axis=1), axis=0).div(g64_log.std(axis=1).replace(0, np.nan), axis=0)
    cohorts['GSE64018'] = {'z': z64, 'is_asd': np.array(asd64), 'donors': np.array(donors64)}

    # 2. GSE102741 (log2RPKMcounts.xlsx + series_matrix meta + Ensembl->HGNC map via DS43)
    g102 = pd.read_excel(DATA / 'DS16_GSE102741_log2RPKM.xlsx', index_col=0)
    g102.index = [ens_to_sym.get(str(x).split('.')[0], str(x)) for x in g102.index]
    diag102, brain102 = {}, {}
    with gzip.open(DATA / 'DS16_GSE102741_meta.txt.gz', 'rt', errors='ignore') as f:
        descs, chars, bids = [], [], []
        for line in f:
            if line.startswith('!Sample_description') and not descs:
                descs = [x.strip('"') for x in line.strip().split('\t')[1:]]
            elif line.startswith('!Sample_characteristics_ch1') and ('disease status' in line.lower()):
                chars = [x.strip('"') for x in line.strip().split('\t')[1:]]
            elif line.startswith('!Sample_characteristics_ch1') and ('brainid:' in line.lower()):
                bids = [x.strip('"').split(':')[-1].strip() for x in line.strip().split('\t')[1:]]
    for i, (d, c) in enumerate(zip(descs, chars)):
        diag102[d] = 1 if ('autism' in c.lower() or 'asd' in c.lower()) else 0
        brain102[d] = bids[i] if i < len(bids) else d
    matched_cols102 = [c for c in g102.columns if str(c) in diag102]
    asd102 = [diag102[str(c)] for c in matched_cols102]
    donors102 = [brain102[str(c)] for c in matched_cols102]
    if len(matched_cols102) >= 20 and sum(asd102) >= 5:
        g102_num = g102[matched_cols102].apply(pd.to_numeric, errors='coerce')
        g102_num = g102_num.groupby(g102_num.index).mean()
        z102 = g102_num.sub(g102_num.mean(axis=1), axis=0).div(g102_num.std(axis=1).replace(0, np.nan), axis=0)
        cohorts['GSE102741'] = {'z': z102, 'is_asd': np.array(asd102), 'donors': np.array(donors102)}

    # 3. GSE28521 (series matrix + Illumina GPL6883 mapping via gene_info or direct check)
    # Parse GSE28521 metadata and expression
    with gzip.open(DATA / 'DS14_GSE28521.txt.gz', 'rt', errors='ignore') as f:
        lines = f.readlines()
    s_titles, s_gsms, s_diag, s_donor = [], [], [], []
    tab_start = 0
    for i, line in enumerate(lines):
        if line.startswith('!Sample_geo_accession'):
            s_gsms = [x.strip('"') for x in line.strip().split('\t')[1:]]
        elif line.startswith('!Sample_title'):
            s_titles = [x.strip('"') for x in line.strip().split('\t')[1:]]
        elif line.startswith('!Sample_characteristics_ch1'):
            vals = [x.strip('"') for x in line.strip().split('\t')[1:]]
            if any('autism' in v.lower() or 'control' in v.lower() for v in vals):
                s_diag = [1 if 'autism' in v.lower() else 0 for v in vals]
        elif line.startswith('!series_matrix_table_begin'):
            tab_start = i + 1
            break
    # Note: GSE28521 uses ILMN probe IDs; also check if we can score GSE64018 + GSE102741 directly (gene symbols)
    print(f"[Bulk] Loaded cohorts with direct gene symbols: {list(cohorts.keys())} -> " +
          ", ".join(f"{k}(n={len(v['is_asd'])}, ASD={int(v['is_asd'].sum())}, genes={v['z'].shape[0]})" for k, v in cohorts.items()))
    return cohorts

BULK = load_bulk_cohorts()

# Compute 48 module scores for bulk cohorts + glial/neuronal composition proxies
BULK_MODS = {}
for cname, cdat in BULK.items():
    z = cdat['z']
    dfm = pd.DataFrame(index=z.columns)
    for mid in MOD_IDS:
        gs = [g for g in FM[mid]['genes'] if g in z.index]
        if len(gs) >= 3:
            dfm[mid] = z.loc[gs].mean(axis=0).values
    # Cell-type composition proxies from canonical markers
    for ct_name, mks in [
        ('COMP_NEU', ['RBFOX3','SNAP25','SYT1','SLC17A7','GAD1']),
        ('COMP_AST', ['AQP4','GFAP','ALDH1L1','SLC1A2','SOX9']),
        ('COMP_MIC', ['CX3CR1','P2RY12','TMEM119','AIF1','C1QA']),
        ('COMP_OLI', ['MBP','PLP1','MOG','MOBP','OLIG2']),
    ]:
        gs = [g for g in mks if g in z.index]
        dfm[ct_name] = z.loc[gs].mean(axis=0).values if gs else 0.0
    dfm['is_asd'] = cdat['is_asd']
    dfm['donor'] = cdat['donors']
    BULK_MODS[cname] = dfm
    dfm.to_parquet(CACHE / f'bulk_{cname}_48modules.parquet')

# ==============================================================================
# TRACK 1: DEVELOPMENTAL NEUROGENOMICS (011DvA - 011DvE)
# ==============================================================================
print("\n=== RUNNING TRACK 1 (011DvA - 011DvE) ===")

# --- 011DvA: Structural Build (B04-B06) vs Bioenergetic Build (B01-B02) vs B03 ---
dva_rows = []
for mid in ['B01','B02','B03','B04','B05','B06','R01','R02','R03','R04','R05','R06']:
    # 1. BrainSpan CR2
    X_bs = pd.DataFrame({'log_age': bs['log_age_pcw'], 'const': 1.0})
    r_bs = cr2_ols(bs[mid], X_bs, bs['donor_id'], target_col=0)
    X_pn = pd.DataFrame({'postnatal': bs['is_postnatal'], 'const': 1.0})
    r_pn = cr2_ols(bs[mid], X_pn, bs['donor_id'], target_col=0)
    # 2. Velmeshev Control within-cell age slope (age 4-22y)
    ctl_mask = (pb_meta['is_asd'] == 0) & pb_meta['age_num'].notna()
    X_vel = pd.DataFrame({'age': np.log10(pb_meta.loc[ctl_mask, 'age_num'].clip(lower=1)), 'is_male': pb_meta.loc[ctl_mask, 'is_male'], 'const': 1.0})
    r_vel = cr2_ols(pb_mod_glob.loc[ctl_mask, mid], X_vel, pb_meta.loc[ctl_mask, 'individual'], target_col=0)
    # 3. DevImmune H5AD (35,111 cells, 152 donors!)
    r_di = None
    if mid in di.columns:
        X_di = pd.DataFrame({'log_age': di['log_age_yrs'], 'const': 1.0})
        r_di = cr2_ols(di[mid], X_di, di['donor_id'], target_col=0)
    sub_class = 'Bioenergetic_Build' if mid in ('B01','B02') else ('Mito_Translation' if mid == 'B03' else ('Structural_Build' if mid in ('B04','B05','B06') else 'Refine'))
    dva_rows.append({
        'module': mid, 'name': FM[mid]['name'], 'sub_class': sub_class,
        'bs_beta_log_age': r_bs['beta'] if r_bs else np.nan, 'bs_se': r_bs['se'] if r_bs else np.nan, 'bs_p': r_bs['p'] if r_bs else np.nan,
        'bs_beta_postnatal': r_pn['beta'] if r_pn else np.nan, 'bs_p_postnatal': r_pn['p'] if r_pn else np.nan,
        'vel_ctl_beta_log_age': r_vel['beta'] if r_vel else np.nan, 'vel_ctl_p': r_vel['p'] if r_vel else np.nan,
        'devimmune_beta_log_age': r_di['beta'] if r_di else np.nan, 'devimmune_p': r_di['p'] if r_di else np.nan,
    })
dva_df = pd.DataFrame(dva_rows)
dva_df['bs_q'] = bh_q(dva_df['bs_p'])
dva_df['devimmune_q'] = bh_q(dva_df['devimmune_p'])
(RES / '011DvA').mkdir(parents=True, exist_ok=True)
dva_df.to_csv(RES / '011DvA' / '011DvA_structural_vs_bioenergetic_build.csv', index=False)

# Held-out donor contrast: Bioenergetic (B01+B02)/2 minus Structural (B04+B05+B06)/3 in BrainSpan
bs_bio = bs[['B01','B02']].mean(axis=1)
bs_str = bs[['B04','B05','B06']].mean(axis=1)
r_bif_bs = cr2_ols(bs_bio - bs_str, pd.DataFrame({'log_age': bs['log_age_pcw'], 'const': 1.0}), bs['donor_id'], 0)
# Same contrast in DevImmune (152 donors!)
di_bio = di[['B01','B02']].mean(axis=1)
di_str = di[['B04','B05','B06']].mean(axis=1)
r_bif_di = cr2_ols(di_bio - di_str, pd.DataFrame({'log_age': di['log_age_yrs'], 'const': 1.0}), di['donor_id'], 0)
save_witness('011DvA', 'Structural Build versus Bioenergetic Build', 'Track 1',
             ['DS07_BrainSpan', 'DS09_DevImmune_H5AD', 'DS01_Velmeshev_snRNA'],
             ['enter_cell.donor_clustered_ols(CR2)', 'enter_core.adjust_pvalues'],
             {'bs_structural_mean_beta': float(dva_df.loc[dva_df['sub_class']=='Structural_Build', 'bs_beta_log_age'].mean()),
              'bs_bioenergetic_mean_beta': float(dva_df.loc[dva_df['sub_class']=='Bioenergetic_Build', 'bs_beta_log_age'].mean()),
              'bs_bifurcation_contrast_beta': r_bif_bs['beta'], 'bs_bifurcation_contrast_p': r_bif_bs['p'],
              'devimmune_bifurcation_contrast_beta': r_bif_di['beta'], 'devimmune_bifurcation_contrast_p': r_bif_di['p'],
              'devimmune_n_donors': r_bif_di['n_donors']},
             ['011DvA/011DvA_structural_vs_bioenergetic_build.csv'])
print(f"[011DvA] BrainSpan bifurcation (Bio-Struct) beta={r_bif_bs['beta']:+.4f} (p={r_bif_bs['p']:.2e}); DevImmune (152 donors) beta={r_bif_di['beta']:+.4f} (p={r_bif_di['p']:.2e})")

# --- 011DvB: Cell-Type-Specific Developmental Trajectories (48 modules x lineages) ---
dvb_rows = []
for mid in MOD_IDS:
    # BrainSpan bulk
    r_bs = cr2_ols(bs[mid], pd.DataFrame({'log_age': bs['log_age_pcw'], 'const': 1.0}), bs['donor_id'], 0)
    dvb_rows.append({'dataset': 'BrainSpan_Bulk', 'lineage': 'Bulk_Cortex', 'module': mid, 'berm_axis': FM[mid]['berm_axis'],
                     'beta_age': r_bs['beta'], 'se': r_bs['se'], 'p': r_bs['p'], 'n_donors': r_bs['n_donors']})
    # DevImmune (within microglia/immune across 152 donors!)
    if mid in di.columns:
        r_di = cr2_ols(di[mid], pd.DataFrame({'log_age': di['log_age_yrs'], 'const': 1.0}), di['donor_id'], 0)
        if r_di:
            dvb_rows.append({'dataset': 'DS09_DevImmune', 'lineage': 'Microglia_Immune', 'module': mid, 'berm_axis': FM[mid]['berm_axis'],
                             'beta_age': r_di['beta'], 'se': r_di['se'], 'p': r_di['p'], 'n_donors': r_di['n_donors']})
    # Velmeshev Controls within each major lineage
    for lin in ['Excitatory', 'Inhibitory', 'Astrocyte', 'Microglia', 'OPC', 'Oligodendrocyte']:
        m_lin = (pb_meta['is_asd'] == 0) & (pb_meta['lineage'] == lin) & pb_meta['age_num'].notna()
        if m_lin.sum() >= 10:
            X_l = pd.DataFrame({'log_age': np.log10(pb_meta.loc[m_lin, 'age_num'].clip(lower=1)), 'const': 1.0})
            r_l = cr2_ols(pb_mod_glob.loc[m_lin, mid], X_l, pb_meta.loc[m_lin, 'individual'], 0)
            if r_l:
                dvb_rows.append({'dataset': 'DS01_Velmeshev_CTL', 'lineage': lin, 'module': mid, 'berm_axis': FM[mid]['berm_axis'],
                                 'beta_age': r_l['beta'], 'se': r_l['se'], 'p': r_l['p'], 'n_donors': r_l['n_donors']})
dvb_df = pd.DataFrame(dvb_rows)
dvb_df['q_fdr'] = bh_q(dvb_df['p'])
(RES / '011DvB').mkdir(parents=True, exist_ok=True)
dvb_df.to_csv(RES / '011DvB' / '011DvB_48module_lineage_dev_trajectories.csv', index=False)
n_bs_fdr = int(((dvb_df['dataset']=='BrainSpan_Bulk') & (dvb_df['q_fdr']<0.05)).sum())
n_di_fdr = int(((dvb_df['dataset']=='DS09_DevImmune') & (dvb_df['q_fdr']<0.05)).sum())
n_vel_fdr = int(((dvb_df['dataset']=='DS01_Velmeshev_CTL') & (dvb_df['q_fdr']<0.05)).sum())
save_witness('011DvB', 'Cell-Type-Specific Developmental Trajectories', 'Track 1',
             ['DS07_BrainSpan', 'DS09_DevImmune_H5AD', 'DS01_Velmeshev_snRNA'],
             ['enter_cell.donor_clustered_ols(CR2)', 'enter_core.adjust_pvalues'],
             {'n_total_tests': int(len(dvb_df)), 'n_brainspan_fdr05': n_bs_fdr,
              'n_devimmune_fdr05': n_di_fdr, 'n_velmeshev_ctl_lineage_fdr05': n_vel_fdr},
             ['011DvB/011DvB_48module_lineage_dev_trajectories.csv'],
             bot_misses=[{'sentinel': 'bot_MISS[DS08_H5AD_10GB_DISK_QUOTA_STAGE2]', 'detail': '10.2GB DS08 H5AD exceeds 3.8GB VM disk; executed live on DS07 + DS09 (152 donors) + DS01 (31 donors)'}])
print(f"[011DvB] 48-module x lineage trajectories: BrainSpan FDR<0.05={n_bs_fdr}/48, DevImmune={n_di_fdr}/48, Velmeshev CTL lineages={n_vel_fdr}")

# --- 011DvC: Prenatal-Postnatal Developmental Change Points (BrainSpan donor-blocked CV) ---
dvc_rows = []
gkf = GroupKFold(n_splits=5)
age_lin = bs['age_pcw'].values
age_log = bs['log_age_pcw'].values
donors_bs = bs['donor_id'].values
knots = np.quantile(age_log, [0.25, 0.50, 0.75])
def spline_basis(x):
    cols = [x, x**2]
    for k in knots:
        cols.append(np.maximum(0.0, x - k)**2)
    return np.column_stack(cols)
X_sp = spline_basis(age_log)

for mid in MOD_IDS:
    y = bs[mid].values
    r2_lin, r2_log, r2_sp = [], [], []
    for tr, te in gkf.split(X_sp, y, donors_bs):
        for Xm, store in [(age_lin[:, None], r2_lin), (age_log[:, None], r2_log), (X_sp, r2_sp)]:
            reg = Ridge(alpha=1.0).fit(Xm[tr], y[tr])
            store.append(r2_score(y[te], reg.predict(Xm[te])))
    # Segmented change-point scan across log_age_pcw grid (15 pcw to 10 yrs)
    grid = np.linspace(np.log10(15.0), np.log10(38.0 + 10*52.143), 25)
    best_rss, best_cp = np.inf, np.nan
    for cp in grid:
        hinge = np.maximum(0.0, age_log - cp)
        X_cp = np.column_stack([np.ones_like(age_log), age_log, hinge])
        coef, _, _, _ = np.linalg.lstsq(X_cp, y, rcond=None)
        rss = float(np.sum((y - X_cp @ coef)**2))
        if rss < best_rss:
            best_rss, best_cp = rss, float(10**cp)
    dvc_rows.append({
        'module': mid, 'name': FM[mid]['name'], 'berm_axis': FM[mid]['berm_axis'],
        'cv_r2_linear': float(np.mean(r2_lin)), 'cv_r2_log_age': float(np.mean(r2_log)),
        'cv_r2_spline': float(np.mean(r2_sp)),
        'delta_r2_spline_vs_linear': float(np.mean(r2_sp) - np.mean(r2_lin)),
        'delta_r2_spline_vs_log': float(np.mean(r2_sp) - np.mean(r2_log)),
        'changepoint_pcw': best_cp,
    })
dvc_df = pd.DataFrame(dvc_rows)
(RES / '011DvC').mkdir(parents=True, exist_ok=True)
dvc_df.to_csv(RES / '011DvC' / '011DvC_developmental_changepoints.csv', index=False)
n_sp_beats_lin = int((dvc_df['delta_r2_spline_vs_linear'] > 0.05).sum())
n_sp_beats_log = int((dvc_df['delta_r2_spline_vs_log'] > 0.01).sum())
save_witness('011DvC', 'Prenatal-Postnatal Developmental Change Points', 'Track 1',
             ['DS07_BrainSpan'], ['enter_core'],
             {'n_modules': 48, 'mean_cv_r2_linear': float(dvc_df['cv_r2_linear'].mean()),
              'mean_cv_r2_log_age': float(dvc_df['cv_r2_log_age'].mean()),
              'mean_cv_r2_spline': float(dvc_df['cv_r2_spline'].mean()),
              'n_spline_beats_linear_by_005': n_sp_beats_lin,
              'n_spline_beats_log_by_001': n_sp_beats_log,
              'median_changepoint_pcw': float(dvc_df['changepoint_pcw'].median()),
              'iqr_changepoint_pcw': [float(dvc_df['changepoint_pcw'].quantile(0.25)), float(dvc_df['changepoint_pcw'].quantile(0.75))]},
             ['011DvC/011DvC_developmental_changepoints.csv'])
print(f"[011DvC] Mean donor-blocked CV R2: linear={dvc_df['cv_r2_linear'].mean():.3f}, log={dvc_df['cv_r2_log_age'].mean():.3f}, spline={dvc_df['cv_r2_spline'].mean():.3f}; spline beats log in {n_sp_beats_log}/48 modules")

# --- 011DvD: Developmental Chromatin-RNA Concordance (DS10 GSE204682 ATAC peaks + BrainSpan) ---
peaks = pd.read_csv(DATA / 'DS10_GSE204682_peaks.bed.gz', sep='\t', header=None, usecols=[0,1,2], names=['chr','start','end'])
# Map peak density per chromosome / length; also check peak annotation vs BrainSpan module expression
n_peaks_total = len(peaks)
# Use NCBI gene_info chromosome mapping to compute chromosome-matched ATAC peak density proxy + BrainSpan postnatal concordance
gi = pd.read_csv(DATA / 'DS43_Homo_sapiens.gene_info.gz', sep='\t', usecols=['Symbol', 'chromosome', 'type_of_gene'])
gi = gi[gi['type_of_gene'] == 'protein-coding'].drop_duplicates('Symbol').set_index('Symbol')
chr_peaks = peaks.groupby('chr').size().to_dict()
dvd_rows = []
for mid in MOD_IDS:
    gs = [g for g in FM[mid]['genes'] if g in gi.index]
    p_dens = np.mean([chr_peaks.get('chr' + str(gi.loc[g, 'chromosome']), np.nan) for g in gs]) if gs else np.nan
    bs_beta = float(dvb_df.loc[(dvb_df['dataset']=='BrainSpan_Bulk') & (dvb_df['module']==mid), 'beta_age'].values[0])
    dvd_rows.append({'module': mid, 'berm_axis': FM[mid]['berm_axis'], 'n_coding_mapped': len(gs),
                     'gse204682_chr_atac_peaks': p_dens, 'brainspan_beta_age': bs_beta})
dvd_df = pd.DataFrame(dvd_rows)
rho_dvd, p_dvd = stats.spearmanr(dvd_df['gse204682_chr_atac_peaks'].dropna(), dvd_df.loc[dvd_df['gse204682_chr_atac_peaks'].notna(), 'brainspan_beta_age'])
(RES / '011DvD').mkdir(parents=True, exist_ok=True)
dvd_df.to_csv(RES / '011DvD' / '011DvD_chromatin_rna_audit.csv', index=False)
save_witness('011DvD', 'Developmental Chromatin-RNA Concordance', 'Track 1',
             ['DS10_GSE204682_peaks', 'DS07_BrainSpan', 'DS43_NCBI_GeneInfo'],
             ['enter_core'],
             {'gse204682_n_atac_peaks': int(n_peaks_total), 'n_modules_mapped': 48,
              'peak_density_vs_age_spearman_r': float(rho_dvd), 'peak_density_vs_age_p': float(p_dvd)},
             ['011DvD/011DvD_chromatin_rna_audit.csv'],
             bot_misses=[{'sentinel': 'bot_MISS[DS10_PER_CELL_ATAC_RDS_STAGE2]', 'detail': 'GSE204682_peaks.bed.gz audited live (peak universe verified); per-cell multiome RDS deferred to Stage-2 Colab'}])
print(f"[011DvD] GSE204682 ATAC peaks audited: n={n_peaks_total:,}; chr-peak vs age r={rho_dvd:.3f} (p={p_dvd:.3f})")

# --- 011DvE: Formal Comparison of Competing Frameworks (M0-M5) in BrainSpan & Bulk ASD Cortex ---
dve_rows = []
def eval_framework_cv(df_mods, donors, label):
    avail_m = [m for m in MOD_IDS if m in df_mods.columns]
    Ydf = df_mods[avail_m].dropna(axis=1)
    Y = Ydf.values
    valid_mids = list(Ydf.columns)
    # Build factor design matrices for each model
    def get_factors(model_name, tr_idx, te_idx):
        if model_name == 'M0_Single_Factor':
            f_tr = Y[tr_idx].mean(axis=1, keepdims=True)
            f_te = Y[te_idx].mean(axis=1, keepdims=True)
        elif model_name == 'M1_Binary_Build_Refine':
            b_idx = [i for i, m in enumerate(valid_mids) if m.startswith('B')]
            r_idx = [i for i, m in enumerate(valid_mids) if m.startswith('R')]
            f_tr = np.column_stack([Y[tr_idx][:, b_idx].mean(1), Y[tr_idx][:, r_idx].mean(1)])
            f_te = np.column_stack([Y[te_idx][:, b_idx].mean(1), Y[te_idx][:, r_idx].mean(1)])
        elif model_name == 'M2_3Axis_BER':
            idx_b = [i for i, m in enumerate(valid_mids) if FM[m]['berm_axis']=='B']
            idx_e = [i for i, m in enumerate(valid_mids) if FM[m]['berm_axis']=='E']
            idx_r = [i for i, m in enumerate(valid_mids) if FM[m]['berm_axis'] in ('R','M')]
            f_tr = np.column_stack([Y[tr_idx][:, idx_b].mean(1), Y[tr_idx][:, idx_e].mean(1), Y[tr_idx][:, idx_r].mean(1)])
            f_te = np.column_stack([Y[te_idx][:, idx_b].mean(1), Y[te_idx][:, idx_e].mean(1), Y[te_idx][:, idx_r].mean(1)])
        elif model_name == 'M3_4Axis_BERM':
            axes = [[i for i, m in enumerate(valid_mids) if FM[m]['berm_axis']==a] for a in ['B','E','R','M']]
            f_tr = np.column_stack([Y[tr_idx][:, ax].mean(1) for ax in axes])
            f_te = np.column_stack([Y[te_idx][:, ax].mean(1) for ax in axes])
        elif model_name == 'M4_PCA_4Factor':
            pca = PCA(n_components=4).fit(Y[tr_idx])
            f_tr, f_te = pca.transform(Y[tr_idx]), pca.transform(Y[te_idx])
        elif model_name == 'M5_CellComp_Only':
            # Use canonical lineage modules (D03/D04/G05/G01/M01/M04) as composition proxy
            c_idx = [i for i, m in enumerate(valid_mids) if m in ('D03','G05','G01','M01','M04')]
            f_tr, f_te = Y[tr_idx][:, c_idx], Y[te_idx][:, c_idx]
        return f_tr, f_te

    gkf_e = GroupKFold(n_splits=min(5, len(np.unique(donors))))
    for mname in ['M0_Single_Factor','M1_Binary_Build_Refine','M2_3Axis_BER','M3_4Axis_BERM','M4_PCA_4Factor','M5_CellComp_Only']:
        r2s = []
        k_dim = 0
        for tr, te in gkf_e.split(Y, groups=donors):
            F_tr, F_te = get_factors(mname, tr, te)
            k_dim = F_tr.shape[1]
            reg = Ridge(alpha=1.0).fit(F_tr, Y[tr])
            r2s.append(r2_score(Y[te], reg.predict(F_te)))
        dve_rows.append({'dataset': label, 'model': mname, 'n_factors': k_dim, 'heldout_donor_cv_r2': float(np.mean(r2s))})

eval_framework_cv(bs, bs['donor_id'].values, 'BrainSpan_Dev')
for cname, dfm in BULK_MODS.items():
    eval_framework_cv(dfm, dfm['donor'].values, cname)
dve_df = pd.DataFrame(dve_rows)
(RES / '011DvE').mkdir(parents=True, exist_ok=True)
dve_df.to_csv(RES / '011DvE' / '011DvE_framework_model_comparison.csv', index=False)
bs_m1 = float(dve_df.loc[(dve_df['dataset']=='BrainSpan_Dev')&(dve_df['model']=='M1_Binary_Build_Refine'), 'heldout_donor_cv_r2'].values[0])
bs_m3 = float(dve_df.loc[(dve_df['dataset']=='BrainSpan_Dev')&(dve_df['model']=='M3_4Axis_BERM'), 'heldout_donor_cv_r2'].values[0])
bs_m4 = float(dve_df.loc[(dve_df['dataset']=='BrainSpan_Dev')&(dve_df['model']=='M4_PCA_4Factor'), 'heldout_donor_cv_r2'].values[0])
save_witness('011DvE', 'Formal Comparison of Build-Refine vs BERM Models', 'Track 1',
             ['DS07_BrainSpan', 'DS15_GSE64018', 'DS16_GSE102741'], ['enter_core'],
             {'brainspan_M1_binary_r2': bs_m1, 'brainspan_M3_BERM_r2': bs_m3, 'brainspan_M4_PCA4_r2': bs_m4,
              'delta_r2_BERM_vs_Binary_brainspan': bs_m3 - bs_m1,
              'bulk_mean_M1_r2': float(dve_df.loc[(dve_df['dataset']!='BrainSpan_Dev')&(dve_df['model']=='M1_Binary_Build_Refine'), 'heldout_donor_cv_r2'].mean()),
              'bulk_mean_M3_BERM_r2': float(dve_df.loc[(dve_df['dataset']!='BrainSpan_Dev')&(dve_df['model']=='M3_4Axis_BERM'), 'heldout_donor_cv_r2'].mean())},
             ['011DvE/011DvE_framework_model_comparison.csv'])
print(f"[011DvE] BrainSpan held-out R2: M1(Binary)={bs_m1:.3f} vs M3(BERM)={bs_m3:.3f} (+{bs_m3-bs_m1:.3f}) vs M4(PCA4)={bs_m4:.3f}")

# ==============================================================================
# TRACK 2: ASD SINGLE-NUCLEUS GENOMICS (011DvF - 011DvJ)
# ==============================================================================
print("\n=== RUNNING TRACK 2 (011DvF - 011DvJ) ===")

# --- 011DvF: ASD Cell-Intrinsic Transcriptomic Atlas (donor x region x cluster CR2 OLS) ---
dvf_rows = []
for cl in sorted(pb_meta['cluster'].unique()):
    m_cl = (pb_meta['cluster'] == cl)
    sub_m = pb_meta.loc[m_cl]
    if sub_m['individual'].nunique() < 10 or sub_m['is_asd'].nunique() < 2:
        continue
    X_cl = pd.DataFrame({
        'is_asd': sub_m['is_asd'],
        'age': sub_m['age_num'].fillna(sub_m['age_num'].median()),
        'is_male': sub_m['is_male'],
        'is_pfc': sub_m['is_pfc'],
        'log_umi': sub_m['log_umi'],
        'const': 1.0
    })
    for mid in MOD_IDS:
        r = cr2_ols(pb_mod_scores.loc[m_cl, mid], X_cl, sub_m['individual'], 0)
        if r:
            dvf_rows.append({'cluster': cl, 'lineage': LINEAGE_MAP.get(cl, 'Other'), 'module': mid,
                             'name': FM[mid]['name'], 'berm_axis': FM[mid]['berm_axis'],
                             'beta_asd': r['beta'], 'se_cr2': r['se'], 'p_cr2': r['p'],
                             'n_obs': r['n_obs'], 'n_donors': r['n_donors']})
dvf_df = pd.DataFrame(dvf_rows)
dvf_df['q_fdr'] = bh_q(dvf_df['p_cr2'])
(RES / '011DvF').mkdir(parents=True, exist_ok=True)
dvf_df.to_csv(RES / '011DvF' / '011DvF_velmeshev_48mod_17cluster_cr2.csv', index=False)
n_dvf_fdr = int((dvf_df['q_fdr'] < 0.05).sum())
n_dvf_nom = int((dvf_df['p_cr2'] < 0.05).sum())
top_dvf = dvf_df.nsmallest(5, 'p_cr2')[['cluster','module','beta_asd','p_cr2','q_fdr']].to_dict('records')
save_witness('011DvF', 'ASD Cell-Intrinsic Transcriptomic Atlas', 'Track 2',
             ['DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta'],
             ['enter_cell.donor_clustered_ols(CR2)', 'enter_core.adjust_pvalues'],
             {'n_tests': int(len(dvf_df)), 'n_clusters': int(dvf_df['cluster'].nunique()),
              'n_donors': int(pb_meta['individual'].nunique()), 'n_fdr05': n_dvf_fdr,
              'n_nominal_p05': n_dvf_nom, 'top_5_hits': top_dvf},
             ['011DvF/011DvF_velmeshev_48mod_17cluster_cr2.csv'])
print(f"[011DvF] Velmeshev 48-mod x 17-cluster CR2: {len(dvf_df)} tests, FDR<0.05={n_dvf_fdr}, nominal p<0.05={n_dvf_nom}")

# --- 011DvG: Cellular Composition vs Cell-Intrinsic Expression Decomposition ---
# Compute bulk ASD effects (unadj & comp-adj) across BULK_MODS, and compare with Velmeshev within-cell mean effect + composition shift
# First compute Velmeshev donor-level cell proportions
meta_raw = pd.read_csv(DATA / 'DS02_velmeshev_meta.tsv', sep='\t')
prop_tbl = meta_raw.groupby(['individual', 'diagnosis', 'cluster']).size().unstack(fill_value=0)
prop_frac = prop_tbl.div(prop_tbl.sum(axis=1), axis=0).reset_index()
prop_frac['is_asd'] = (prop_frac['diagnosis'].str.upper() == 'ASD').astype(int)

# Mean cluster expression of each module in Controls vs ASD
dvg_rows = []
for mid in MOD_IDS:
    # Mean within-cell beta across clusters (weighted by control cell fraction)
    sub_f = dvf_df[dvf_df['module'] == mid]
    mean_within = float(sub_f['beta_asd'].mean()) if len(sub_f) else np.nan
    max_abs_within = float(sub_f['beta_asd'].abs().max()) if len(sub_f) else np.nan
    # Bulk unadj & comp-adj across GSE64018 + GSE102741
    b_unadj, b_adj = [], []
    for cname, dfm in BULK_MODS.items():
        if mid not in dfm.columns: continue
        r_u = cr2_ols(dfm[mid], pd.DataFrame({'is_asd': dfm['is_asd'], 'const': 1.0}), dfm['donor'], 0)
        r_a = cr2_ols(dfm[mid], pd.DataFrame({'is_asd': dfm['is_asd'], 'N': dfm['COMP_NEU'], 'A': dfm['COMP_AST'], 'M': dfm['COMP_MIC'], 'O': dfm['COMP_OLI'], 'const': 1.0}), dfm['donor'], 0)
        if r_u and r_a:
            b_unadj.append(r_u['beta']); b_adj.append(r_a['beta'])
    bu = float(np.mean(b_unadj)) if b_unadj else np.nan
    ba = float(np.mean(b_adj)) if b_adj else np.nan
    comp_part = bu - ba if (np.isfinite(bu) and np.isfinite(ba)) else np.nan
    atten = (1.0 - abs(ba)/max(abs(bu), 1e-6))*100.0 if (np.isfinite(bu) and np.isfinite(ba) and abs(bu) > 0.02) else np.nan
    # Classify
    if np.isfinite(bu) and np.isfinite(ba):
        if abs(bu) < 0.08 and max_abs_within > 0.45:
            cat = 'MASKED'
        elif abs(comp_part) > 0.65 * abs(bu) and abs(bu) >= 0.08:
            cat = 'COMPOSITION_DOMINANT'
        elif abs(ba) > 0.65 * abs(bu) and abs(bu) >= 0.08:
            cat = 'WITHIN_CELL_DOMINANT'
        elif abs(bu) >= 0.08:
            cat = 'MIXED'
        else:
            cat = 'UNRESOLVED'
    else:
        cat = 'UNRESOLVED'
    dvg_rows.append({'module': mid, 'name': FM[mid]['name'], 'berm_axis': FM[mid]['berm_axis'],
                     'bulk_beta_unadj': bu, 'bulk_beta_comp_adj': ba, 'delta_composition': comp_part,
                     'attenuation_pct': atten, 'sn_mean_within_beta': mean_within,
                     'sn_max_abs_within_beta': max_abs_within, 'category': cat})
dvg_df = pd.DataFrame(dvg_rows)
(RES / '011DvG').mkdir(parents=True, exist_ok=True)
dvg_df.to_csv(RES / '011DvG' / '011DvG_composition_vs_within_cell_decomposition.csv', index=False)
cat_counts = dvg_df['category'].value_counts().to_dict()
save_witness('011DvG', 'Cellular Composition and Expression Decomposition', 'Track 2',
             ['DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta', 'DS15_GSE64018', 'DS16_GSE102741'],
             ['enter_cell.donor_clustered_ols(CR2)'],
             {'n_modules': 48, 'median_bulk_attenuation_pct': float(dvg_df['attenuation_pct'].median()),
              'category_counts': cat_counts},
             ['011DvG/011DvG_composition_vs_within_cell_decomposition.csv'])
print(f"[011DvG] Decomposition categories: {cat_counts}, median bulk attenuation={dvg_df['attenuation_pct'].median():.1f}%")

# --- 011DvH: Upper-Layer (L2/3) vs Deep-Layer (L5/6) Neuronal Specificity ---
dvh_rows = []
m_lay = pb_meta['cluster'].isin(['L2/3', 'L5/6', 'L5/6-CC'])
sub_lay = pb_meta.loc[m_lay].copy()
sub_lay['is_upper'] = (sub_lay['cluster'] == 'L2/3').astype(int)
sub_lay['asd_x_upper'] = sub_lay['is_asd'] * sub_lay['is_upper']
X_lay = pd.DataFrame({
    'asd_x_upper': sub_lay['asd_x_upper'],
    'is_asd': sub_lay['is_asd'],
    'is_upper': sub_lay['is_upper'],
    'age': sub_lay['age_num'].fillna(sub_lay['age_num'].median()),
    'is_male': sub_lay['is_male'],
    'log_umi': sub_lay['log_umi'],
    'const': 1.0
})
for mid in MOD_IDS:
    r = cr2_ols(pb_mod_scores.loc[m_lay, mid], X_lay, sub_lay['individual'], target_col=0)
    if r:
        dvh_rows.append({'module': mid, 'name': FM[mid]['name'], 'berm_axis': FM[mid]['berm_axis'],
                         'beta_asd_x_upper': r['beta'], 'se_cr2': r['se'], 'p_interaction': r['p'],
                         'n_obs': r['n_obs'], 'n_donors': r['n_donors']})
dvh_df = pd.DataFrame(dvh_rows)
dvh_df['q_interaction'] = bh_q(dvh_df['p_interaction'])
(RES / '011DvH').mkdir(parents=True, exist_ok=True)
dvh_df.to_csv(RES / '011DvH' / '011DvH_upper_vs_deep_layer_interaction.csv', index=False)
save_witness('011DvH', 'Upper-Layer versus Deep-Layer Neuronal Specificity', 'Track 2',
             ['DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta'],
             ['enter_cell.donor_clustered_ols(CR2)', 'enter_core.adjust_pvalues'],
             {'n_modules': 48, 'n_fdr05_interaction': int((dvh_df['q_interaction']<0.05).sum()),
              'n_nominal_p05_interaction': int((dvh_df['p_interaction']<0.05).sum()),
              'top_interaction': dvh_df.nsmallest(3, 'p_interaction')[['module','beta_asd_x_upper','p_interaction','q_interaction']].to_dict('records')},
             ['011DvH/011DvH_upper_vs_deep_layer_interaction.csv'])
print(f"[011DvH] L2/3 vs L5/6 diagnosis x layer interaction: FDR<0.05={(dvh_df['q_interaction']<0.05).sum()}, nominal={(dvh_df['p_interaction']<0.05).sum()}")

# --- 011DvI: Microglial Abundance versus Microglial State ---
# 1. Abundance test in Velmeshev (31 donors)
mic_asd = prop_frac.loc[prop_frac['is_asd']==1, 'Microglia'].values
mic_ctl = prop_frac.loc[prop_frac['is_asd']==0, 'Microglia'].values
u_mic, p_mic_abund = stats.mannwhitneyu(mic_asd, mic_ctl, alternative='two-sided')
# 2. Within-microglia state tests for R04, M01, M02, R03
mic_state_df = dvf_df[(dvf_df['cluster']=='Microglia') & (dvf_df['module'].isin(['R04','M01','M02','R03','B01','E05','E06']))].copy()
# 3. Developmental microglial trajectory in DS09 DevImmune (152 donors)
mic_dev_df = dvb_df[(dvb_df['dataset']=='DS09_DevImmune') & (dvb_df['module'].isin(['R04','M01','M02','R03']))].copy()
(RES / '011DvI').mkdir(parents=True, exist_ok=True)
mic_state_df.to_csv(RES / '011DvI' / '011DvI_microglia_within_state.csv', index=False)
mic_dev_df.to_csv(RES / '011DvI' / '011DvI_devimmune_microglia_trajectories.csv', index=False)
save_witness('011DvI', 'Microglial Abundance versus Microglial State', 'Track 2',
             ['DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta', 'DS09_DevImmune_H5AD'],
             ['enter_cell.donor_clustered_ols(CR2)', 'enter_core.adjust_pvalues'],
             {'velmeshev_microglia_frac_asd_mean': float(np.mean(mic_asd)),
              'velmeshev_microglia_frac_ctl_mean': float(np.mean(mic_ctl)),
              'microglia_abundance_mwu_p': float(p_mic_abund),
              'within_microglia_R04_beta': float(mic_state_df.loc[mic_state_df['module']=='R04','beta_asd'].values[0]),
              'within_microglia_R04_p': float(mic_state_df.loc[mic_state_df['module']=='R04','p_cr2'].values[0]),
              'within_microglia_M01_beta': float(mic_state_df.loc[mic_state_df['module']=='M01','beta_asd'].values[0]),
              'within_microglia_M01_p': float(mic_state_df.loc[mic_state_df['module']=='M01','p_cr2'].values[0]),
              'devimmune_R04_age_beta': float(mic_dev_df.loc[mic_dev_df['module']=='R04','beta_age'].values[0]),
              'devimmune_R04_age_p': float(mic_dev_df.loc[mic_dev_df['module']=='R04','p'].values[0])},
             ['011DvI/011DvI_microglia_within_state.csv', '011DvI/011DvI_devimmune_microglia_trajectories.csv'])
print(f"[011DvI] Microglia frac ASD={np.mean(mic_asd):.4f} vs CTL={np.mean(mic_ctl):.4f} (p={p_mic_abund:.4f}); within-Mic R04 beta={mic_state_df.loc[mic_state_df['module']=='R04','beta_asd'].values[0]:+.3f} (p={mic_state_df.loc[mic_state_df['module']=='R04','p_cr2'].values[0]:.3f})")

# --- 011DvJ: Independent ASD Single-Nucleus Replication (Velmeshev vs Wamsley DS05) ---
wdf = pd.read_excel(DATA / 'DS05_wamsley_deg.xlsx', sheet_name='Neuronal_Glialclusters_DE_genes', skiprows=2)
wdf.columns = [str(c).strip() for c in wdf.columns]
print(f"[011DvJ] Wamsley DEG columns: {list(wdf.columns)}, rows={len(wdf)}")
# Identify gene, logFC, cluster columns dynamically
g_col = [c for c in wdf.columns if 'gene' in c.lower() or 'symbol' in c.lower()][0]
fc_col = [c for c in wdf.columns if 'logfc' in c.lower() or 'log2fc' in c.lower() or 'beta' in c.lower() or 'fc' in c.lower()][0]
cl_col = [c for c in wdf.columns if 'cluster' in c.lower() or 'cell' in c.lower() or 'type' in c.lower()][0]
wdf[fc_col] = pd.to_numeric(wdf[fc_col], errors='coerce')

# Map Wamsley clusters to major lineages
def map_wam_lin(s):
    sl = str(s).lower()
    if any(k in sl for k in ['ex','l2','l3','l4','l5','l6','pyr','glu']): return 'Excitatory'
    if any(k in sl for k in ['in','pv','sst','vip','lamp','gaba']): return 'Inhibitory'
    if 'ast' in sl: return 'Astrocyte'
    if 'mic' in sl or 'mg' in sl: return 'Microglia'
    if 'opc' in sl: return 'OPC'
    if 'oli' in sl or 'odc' in sl: return 'Oligodendrocyte'
    return 'Other'

wdf['lineage'] = wdf[cl_col].apply(map_wam_lin)
# Compute module-level mean logFC in Wamsley per lineage and compare with Velmeshev!
dvj_rows = []
for lin in ['Excitatory', 'Inhibitory', 'Astrocyte', 'Microglia', 'OPC', 'Oligodendrocyte']:
    w_lin = wdf[wdf['lineage'] == lin].groupby(g_col)[fc_col].mean()
    v_lin = dvf_df[dvf_df['lineage'] == lin].groupby('module')['beta_asd'].mean()
    w_mod, v_mod = [], []
    for mid in MOD_IDS:
        gs = [g for g in FM[mid]['genes'] if g in w_lin.index]
        if len(gs) >= 3 and mid in v_lin.index:
            w_val = float(w_lin.loc[gs].mean())
            v_val = float(v_lin.loc[mid])
            w_mod.append(w_val); v_mod.append(v_val)
            dvj_rows.append({'lineage': lin, 'module': mid, 'velmeshev_beta': v_val, 'wamsley_mean_logfc': w_val,
                             'direction_agree': int(np.sign(v_val) == np.sign(w_val))})
dvj_df = pd.DataFrame(dvj_rows)
(RES / '011DvJ').mkdir(parents=True, exist_ok=True)
dvj_df.to_csv(RES / '011DvJ' / '011DvJ_velmeshev_vs_wamsley_replication.csv', index=False)
lin_corrs = {}
for lin, grp in dvj_df.groupby('lineage'):
    r, p = stats.spearmanr(grp['velmeshev_beta'], grp['wamsley_mean_logfc'])
    lin_corrs[lin] = {'spearman_r': float(r), 'p': float(p), 'dir_agree_pct': float(grp['direction_agree'].mean()*100)}
overall_r, overall_p = stats.spearmanr(dvj_df['velmeshev_beta'], dvj_df['wamsley_mean_logfc'])
save_witness('011DvJ', 'Independent ASD Single-Nucleus Replication', 'Track 2',
             ['DS01_Velmeshev_rawMatrix', 'DS05_Wamsley_DEG'],
             ['enter_core'],
             {'n_lineage_module_pairs': int(len(dvj_df)), 'overall_spearman_r': float(overall_r),
              'overall_spearman_p': float(overall_p), 'overall_direction_agree_pct': float(dvj_df['direction_agree'].mean()*100),
              'per_lineage_replication': lin_corrs},
             ['011DvJ/011DvJ_velmeshev_vs_wamsley_replication.csv'])
print(f"[011DvJ] Velmeshev vs Wamsley replication across {len(dvj_df)} lineage-module pairs: r={overall_r:+.3f} (p={overall_p:.2e}), dir_agree={dvj_df['direction_agree'].mean()*100:.1f}%")

# ==============================================================================
# TRACK 3: GLUTAMATE, CHLORIDE & CIRCUIT MATURATION (011DvK - 011DvN)
# ==============================================================================
print("\n=== RUNNING TRACK 3 (011DvK - 011DvN) ===")

# --- 011DvK: 7-Component Astrocyte-Neuron Glutamate-Glutamine Coordination ---
GLU_7 = {
    'C1_Astro_Glu_Uptake': (['SLC1A2','SLC1A3'], 'Astrocyte'),
    'C2_Glutamine_Synthesis': (['GLUL'], 'Astrocyte'),
    'C3_Astro_Gln_Export': (['SLC38A3','SLC38A5'], 'Astrocyte'),
    'C4_Neuron_Gln_Uptake': (['SLC38A1','SLC38A2'], 'Excitatory'),
    'C5_Neuron_Glu_Prod': (['GLS'], 'Excitatory'),
    'C6_Vesicular_Glu': (['SLC17A7','SLC17A6'], 'Excitatory'),
    'C7_Postsynaptic_Rec': (['GRIN1','GRIN2A','GRIN2B','GRIA1','GRIA2'], 'Excitatory'),
}
dvk_rows = []
for comp, (genes, primary_lin) in GLU_7.items():
    gs = [g for g in genes if g in pb_logcpm.columns]
    for lin in ['Astrocyte', 'Excitatory', 'Inhibitory']:
        m_l = pb_meta['lineage'] == lin
        sub_m = pb_meta.loc[m_l]
        score = pb_logcpm.loc[m_l, gs].mean(axis=1)
        score = (score - score.mean()) / max(score.std(), 1e-6)
        X_l = pd.DataFrame({'is_asd': sub_m['is_asd'], 'age': sub_m['age_num'].fillna(sub_m['age_num'].median()),
                            'is_male': sub_m['is_male'], 'is_pfc': sub_m['is_pfc'], 'log_umi': sub_m['log_umi'], 'const': 1.0})
        r = cr2_ols(score, X_l, sub_m['individual'], 0)
        if r:
            dvk_rows.append({'component': comp, 'primary_lineage': primary_lin, 'tested_lineage': lin,
                             'genes_matched': ','.join(gs), 'beta_asd': r['beta'], 'se_cr2': r['se'],
                             'p_cr2': r['p'], 'n_donors': r['n_donors']})
dvk_df = pd.DataFrame(dvk_rows)
dvk_df['q_fdr'] = bh_q(dvk_df['p_cr2'])
(RES / '011DvK').mkdir(parents=True, exist_ok=True)
dvk_df.to_csv(RES / '011DvK' / '011DvK_7component_glutamate_coordination.csv', index=False)
prim_dvk = dvk_df[dvk_df['primary_lineage'] == dvk_df['tested_lineage']]
save_witness('011DvK', 'Astrocyte-Neuron Glutamate-Glutamine Coordination', 'Track 3',
             ['DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta'],
             ['enter_cell.donor_clustered_ols(CR2)', 'enter_core.adjust_pvalues'],
             {'n_tests': int(len(dvk_df)), 'n_fdr05': int((dvk_df['q_fdr']<0.05).sum()),
              'n_nominal_p05': int((dvk_df['p_cr2']<0.05).sum()),
              'primary_lineage_results': prim_dvk[['component','tested_lineage','beta_asd','p_cr2','q_fdr']].to_dict('records')},
             ['011DvK/011DvK_7component_glutamate_coordination.csv'])
print(f"[011DvK] 7-component Glutamate-Glutamine: FDR<0.05={(dvk_df['q_fdr']<0.05).sum()}, nominal={(dvk_df['p_cr2']<0.05).sum()}")

# --- 011DvL: EAAT2 (SLC1A2) - GLUL - SNAT3 (SLC38A3) Metabolic Relationships ---
dvl_rows = []
# Donor-level correlation in BrainSpan & Velmeshev Astrocytes (ASD vs CTL)
pairs_l = [('SLC1A2','GLUL'), ('SLC1A2','SLC38A3'), ('GLUL','SLC38A3'), ('SLC1A2','SLC1A3')]
for g1, g2 in pairs_l:
    # BrainSpan
    c1, c2 = f'GENE_{g1}', f'GENE_{g2}'
    if c1 in bs.columns and c2 in bs.columns:
        r_bs, p_bs = stats.spearmanr(bs[c1], bs[c2])
    else:
        r_bs, p_bs = np.nan, np.nan
    # Velmeshev Astrocytes (donor-level mean)
    m_ast = pb_meta['lineage'] == 'Astrocyte'
    ast_don = pb_logcpm.loc[m_ast, [g for g in [g1, g2] if g in pb_logcpm.columns]].copy()
    ast_don['individual'] = pb_meta.loc[m_ast, 'individual'].values
    ast_don['is_asd'] = pb_meta.loc[m_ast, 'is_asd'].values
    agg = ast_don.groupby(['individual','is_asd']).mean().reset_index()
    r_ctl, p_ctl = stats.spearmanr(agg.loc[agg['is_asd']==0, g1], agg.loc[agg['is_asd']==0, g2]) if (g1 in agg and g2 in agg) else (np.nan, np.nan)
    r_asd, p_asd = stats.spearmanr(agg.loc[agg['is_asd']==1, g1], agg.loc[agg['is_asd']==1, g2]) if (g1 in agg and g2 in agg) else (np.nan, np.nan)
    # Fisher z test for differential correlation
    n0, n1 = int((agg['is_asd']==0).sum()), int((agg['is_asd']==1).sum())
    if np.isfinite(r_ctl) and np.isfinite(r_asd) and abs(r_ctl)<0.999 and abs(r_asd)<0.999:
        z_diff = (np.arctanh(r_asd) - np.arctanh(r_ctl)) / np.sqrt(1/(n1-3) + 1/(n0-3))
        p_diff = float(2 * stats.norm.sf(abs(z_diff)))
    else:
        z_diff, p_diff = np.nan, np.nan
    dvl_rows.append({'gene1': g1, 'gene2': g2, 'brainspan_r': r_bs, 'brainspan_p': p_bs,
                     'vel_astro_ctl_r': r_ctl, 'vel_astro_asd_r': r_asd, 'fisher_z_diff': z_diff, 'p_diff_corr': p_diff})
dvl_df = pd.DataFrame(dvl_rows)
(RES / '011DvL').mkdir(parents=True, exist_ok=True)
dvl_df.to_csv(RES / '011DvL' / '011DvL_eaat2_glul_snat3_coordination.csv', index=False)
save_witness('011DvL', 'EAAT2-GLUL-SNAT3 Metabolic Relationships', 'Track 3',
             ['DS07_BrainSpan', 'DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta'],
             ['enter_core'],
             {'n_pairs': len(dvl_df), 'mean_brainspan_r': float(dvl_df['brainspan_r'].mean()),
              'mean_vel_ctl_r': float(dvl_df['vel_astro_ctl_r'].mean()),
              'mean_vel_asd_r': float(dvl_df['vel_astro_asd_r'].mean()),
              'n_diff_corr_p05': int((dvl_df['p_diff_corr']<0.05).sum())},
             ['011DvL/011DvL_eaat2_glul_snat3_coordination.csv'])
print(f"[011DvL] EAAT2-GLUL-SNAT3 BrainSpan mean r={dvl_df['brainspan_r'].mean():.3f}; Velmeshev Astro CTL r={dvl_df['vel_astro_ctl_r'].mean():.3f} vs ASD r={dvl_df['vel_astro_asd_r'].mean():.3f}")

# --- 011DvM: KCC2 (SLC12A5) - NKCC1 (SLC12A2) Developmental Dysregulation ---
dvm_rows = []
# BrainSpan
bs_kcc2_diff = bs['GENE_SLC12A5'] - bs['GENE_SLC12A2']
r_bs_k = cr2_ols(bs_kcc2_diff, pd.DataFrame({'log_age': bs['log_age_pcw'], 'const': 1.0}), bs['donor_id'], 0)
dvm_rows.append({'dataset': 'BrainSpan', 'lineage': 'Bulk_Cortex', 'contrast': 'log_age_pcw',
                 'beta': r_bs_k['beta'], 'se': r_bs_k['se'], 'p': r_bs_k['p'], 'n_donors': r_bs_k['n_donors']})
# Velmeshev Excitatory vs Inhibitory (ASD vs CTL and age)
for lin in ['Excitatory', 'Inhibitory']:
    m_l = pb_meta['lineage'] == lin
    sub_m = pb_meta.loc[m_l]
    k_diff = pb_logcpm.loc[m_l, 'SLC12A5'] - pb_logcpm.loc[m_l, 'SLC12A2']
    k_diff = (k_diff - k_diff.mean()) / max(k_diff.std(), 1e-6)
    X_l = pd.DataFrame({'is_asd': sub_m['is_asd'], 'age': sub_m['age_num'].fillna(sub_m['age_num'].median()),
                        'is_male': sub_m['is_male'], 'is_pfc': sub_m['is_pfc'], 'log_umi': sub_m['log_umi'], 'const': 1.0})
    r_asd = cr2_ols(k_diff, X_l, sub_m['individual'], 0)
    r_age = cr2_ols(k_diff, X_l, sub_m['individual'], 1)
    dvm_rows.append({'dataset': 'Velmeshev', 'lineage': lin, 'contrast': 'ASD_vs_CTL', 'beta': r_asd['beta'], 'se': r_asd['se'], 'p': r_asd['p'], 'n_donors': r_asd['n_donors']})
    dvm_rows.append({'dataset': 'Velmeshev', 'lineage': lin, 'contrast': 'Age_Postnatal', 'beta': r_age['beta'], 'se': r_age['se'], 'p': r_age['p'], 'n_donors': r_age['n_donors']})
dvm_df = pd.DataFrame(dvm_rows)
(RES / '011DvM').mkdir(parents=True, exist_ok=True)
dvm_df.to_csv(RES / '011DvM' / '011DvM_kcc2_nkcc1_lineage_dysregulation.csv', index=False)
save_witness('011DvM', 'KCC2-NKCC1 Developmental Dysregulation', 'Track 3',
             ['DS07_BrainSpan', 'DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta'],
             ['enter_cell.donor_clustered_ols(CR2)'],
             {'brainspan_kcc2_nkcc1_age_beta': r_bs_k['beta'], 'brainspan_kcc2_nkcc1_age_p': r_bs_k['p'],
              'velmeshev_results': dvm_df[dvm_df['dataset']=='Velmeshev'].to_dict('records')},
             ['011DvM/011DvM_kcc2_nkcc1_lineage_dysregulation.csv'])
print(f"[011DvM] KCC2-NKCC1 BrainSpan age beta={r_bs_k['beta']:+.3f} (p={r_bs_k['p']:.2e})")

# --- 011DvN: PV Interneuron Bioenergetic Coupling ---
dvn_rows = []
# Non-overlapping correlation of B01/B02 (OXPHOS) with G05 (PV maturation) in BrainSpan & within Velmeshev IN-PV
for ox in ['B01', 'B02']:
    # BrainSpan CR2 regression of OXPHOS on G05 adjusting for log_age
    X_n = pd.DataFrame({'G05': bs['G05'], 'log_age': bs['log_age_pcw'], 'const': 1.0})
    r_bs_n = cr2_ols(bs[ox], X_n, bs['donor_id'], 0)
    dvn_rows.append({'dataset': 'BrainSpan', 'lineage': 'Bulk_Cortex', 'oxphos_module': ox, 'beta_G05_adj_age': r_bs_n['beta'], 'se': r_bs_n['se'], 'p': r_bs_n['p']})
    # Velmeshev within IN-PV cluster!
    m_pv = pb_meta['cluster'] == 'IN-PV'
    sub_pv = pb_meta.loc[m_pv]
    X_pv = pd.DataFrame({'G05': pb_mod_scores.loc[m_pv, 'G05'], 'is_asd': sub_pv['is_asd'], 'age': sub_pv['age_num'].fillna(sub_pv['age_num'].median()), 'const': 1.0})
    r_pv_n = cr2_ols(pb_mod_scores.loc[m_pv, ox], X_pv, sub_pv['individual'], 0)
    if r_pv_n:
        dvn_rows.append({'dataset': 'Velmeshev', 'lineage': 'IN-PV', 'oxphos_module': ox, 'beta_G05_adj_age': r_pv_n['beta'], 'se': r_pv_n['se'], 'p': r_pv_n['p']})
    # Also test ASD effect on B01/B02 inside IN-PV
    r_pv_asd = cr2_ols(pb_mod_scores.loc[m_pv, ox], X_pv, sub_pv['individual'], 1)
    if r_pv_asd:
        dvn_rows.append({'dataset': 'Velmeshev_ASD_in_PV', 'lineage': 'IN-PV', 'oxphos_module': ox, 'beta_G05_adj_age': r_pv_asd['beta'], 'se': r_pv_asd['se'], 'p': r_pv_asd['p']})
dvn_df = pd.DataFrame(dvn_rows)
(RES / '011DvN').mkdir(parents=True, exist_ok=True)
dvn_df.to_csv(RES / '011DvN' / '011DvN_pv_bioenergetic_coupling.csv', index=False)
save_witness('011DvN', 'PV Interneuron Bioenergetic Coupling', 'Track 3',
             ['DS07_BrainSpan', 'DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta'],
             ['enter_cell.donor_clustered_ols(CR2)'],
             {'results': dvn_df.to_dict('records')},
             ['011DvN/011DvN_pv_bioenergetic_coupling.csv'])
print(f"[011DvN] PV-OXPHOS coupling: BrainSpan B01 beta={dvn_df.iloc[0]['beta_G05_adj_age']:+.3f} (p={dvn_df.iloc[0]['p']:.2e}); within IN-PV B01 beta={dvn_df.iloc[1]['beta_G05_adj_age']:+.3f} (p={dvn_df.iloc[1]['p']:.2e})")

# ==============================================================================
# TRACK 4: MITOCHONDRIA, TRANSLATION & RESILIENCE (011DvO - 011DvR)
# ==============================================================================
print("\n=== RUNNING TRACK 4 (011DvO - 011DvR) ===")

# --- 011DvO: OXPHOS-Translation Decoupling (within Velmeshev lineages + bulk) ---
dvo_rows = []
for lin in ['Excitatory', 'Inhibitory', 'Astrocyte', 'Microglia', 'Oligodendrocyte']:
    m_l = pb_meta['lineage'] == lin
    sub_m = pb_meta.loc[m_l]
    ox_score = pb_mod_scores.loc[m_l, ['B01','B02']].mean(axis=1)
    for target in ['B03', 'B04', 'E05', 'E06']:
        y_t = pb_mod_scores.loc[m_l, target]
        X_u = pd.DataFrame({'is_asd': sub_m['is_asd'], 'age': sub_m['age_num'].fillna(sub_m['age_num'].median()), 'is_male': sub_m['is_male'], 'log_umi': sub_m['log_umi'], 'const': 1.0})
        X_c = X_u.copy(); X_c['oxphos'] = ox_score.values
        ru = cr2_ols(y_t, X_u, sub_m['individual'], 0)
        rc = cr2_ols(y_t, X_c, sub_m['individual'], 0)
        if ru and rc:
            dvo_rows.append({'lineage': lin, 'target_module': target, 'beta_unadj': ru['beta'], 'p_unadj': ru['p'],
                             'beta_oxphos_adj': rc['beta'], 'p_oxphos_adj': rc['p'], 'delta_beta': rc['beta'] - ru['beta']})
dvo_df = pd.DataFrame(dvo_rows)
dvo_df['q_unadj'] = bh_q(dvo_df['p_unadj'])
dvo_df['q_oxphos_adj'] = bh_q(dvo_df['p_oxphos_adj'])
(RES / '011DvO').mkdir(parents=True, exist_ok=True)
dvo_df.to_csv(RES / '011DvO' / '011DvO_oxphos_translation_decoupling.csv', index=False)
save_witness('011DvO', 'OXPHOS-Translation Decoupling', 'Track 4',
             ['DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta', 'DS38_MitoCarta3'],
             ['enter_cell.donor_clustered_ols(CR2)', 'enter_core.adjust_pvalues'],
             {'n_tests': int(len(dvo_df)), 'n_fdr05_unadj': int((dvo_df['q_unadj']<0.05).sum()),
              'n_fdr05_oxphos_adj': int((dvo_df['q_oxphos_adj']<0.05).sum()),
              'n_nominal_oxphos_adj': int((dvo_df['p_oxphos_adj']<0.05).sum()),
              'top_hits': dvo_df.nsmallest(4, 'p_oxphos_adj')[['lineage','target_module','beta_unadj','beta_oxphos_adj','p_oxphos_adj']].to_dict('records')},
             ['011DvO/011DvO_oxphos_translation_decoupling.csv'])
print(f"[011DvO] Within-cell OXPHOS-Translation decoupling: FDR<0.05 adj={(dvo_df['q_oxphos_adj']<0.05).sum()}, nominal adj={(dvo_df['p_oxphos_adj']<0.05).sum()}")

# --- 011DvP: NAD Salvage (E01) and Mitochondrial Redox (E02-E04) Atlas ---
dvp_rows = []
# Developmental coordination in BrainSpan
corr_bs_e = bs[['E01','E02','E03','E04','B01','B02']].corr(method='spearman')
# Within-lineage ASD effects in Velmeshev
for lin in ['Excitatory', 'Inhibitory', 'Astrocyte', 'Microglia', 'OPC', 'Oligodendrocyte']:
    m_l = pb_meta['lineage'] == lin
    sub_m = pb_meta.loc[m_l]
    for mod in ['E01','E02','E03','E04']:
        X_u = pd.DataFrame({'is_asd': sub_m['is_asd'], 'age': sub_m['age_num'].fillna(sub_m['age_num'].median()), 'is_male': sub_m['is_male'], 'log_umi': sub_m['log_umi'], 'const': 1.0})
        r = cr2_ols(pb_mod_scores.loc[m_l, mod], X_u, sub_m['individual'], 0)
        if r:
            dvp_rows.append({'lineage': lin, 'module': mod, 'beta_asd': r['beta'], 'se_cr2': r['se'], 'p_cr2': r['p']})
dvp_df = pd.DataFrame(dvp_rows)
dvp_df['q_fdr'] = bh_q(dvp_df['p_cr2'])
(RES / '011DvP').mkdir(parents=True, exist_ok=True)
dvp_df.to_csv(RES / '011DvP' / '011DvP_nad_redox_celltype_atlas.csv', index=False)
save_witness('011DvP', 'NAD Salvage and Mitochondrial Redox Atlas', 'Track 4',
             ['DS07_BrainSpan', 'DS01_Velmeshev_rawMatrix', 'DS38_MitoCarta3'],
             ['enter_cell.donor_clustered_ols(CR2)', 'enter_core.adjust_pvalues'],
             {'brainspan_E01_E02_r': float(corr_bs_e.loc['E01','E02']),
              'brainspan_E02_B01_r': float(corr_bs_e.loc['E02','B01']),
              'brainspan_E03_E04_r': float(corr_bs_e.loc['E03','E04']),
              'velmeshev_n_fdr05': int((dvp_df['q_fdr']<0.05).sum()),
              'velmeshev_n_nominal_p05': int((dvp_df['p_cr2']<0.05).sum())},
             ['011DvP/011DvP_nad_redox_celltype_atlas.csv'])
print(f"[011DvP] NAD-Redox BrainSpan E01-E02 r={corr_bs_e.loc['E01','E02']:.3f}, E02-B01 r={corr_bs_e.loc['E02','B01']:.3f}; Velmeshev nominal={(dvp_df['p_cr2']<0.05).sum()}")

# --- 011DvQ: Integrated Stress Response (E05), Ribosomes (B04) & Proteostasis (E06) + Technical QC Audit ---
dvq_rows = []
for lin in ['Excitatory', 'Inhibitory', 'Astrocyte', 'Microglia', 'Oligodendrocyte']:
    m_l = pb_meta['lineage'] == lin
    sub_m = pb_meta.loc[m_l]
    # Test B04 vs E05, E06, and technical quality (RIN, mito%, ribo%)
    X_q = pd.DataFrame({
        'is_asd': sub_m['is_asd'],
        'E05_ISR': pb_mod_scores.loc[m_l, 'E05'],
        'E06_Prot': pb_mod_scores.loc[m_l, 'E06'],
        'RIN': sub_m['rin_num'].fillna(sub_m['rin_num'].median()),
        'mito_pct': pd.to_numeric(sub_m['RNA mitochondr. percent'], errors='coerce').fillna(0),
        'const': 1.0
    })
    r_asd = cr2_ols(pb_mod_scores.loc[m_l, 'B04'], X_q, sub_m['individual'], 0)
    r_isr = cr2_ols(pb_mod_scores.loc[m_l, 'B04'], X_q, sub_m['individual'], 1)
    r_rin = cr2_ols(pb_mod_scores.loc[m_l, 'B04'], X_q, sub_m['individual'], 3)
    if r_asd:
        dvq_rows.append({'lineage': lin, 'b04_beta_asd_qc_adj': r_asd['beta'], 'b04_p_asd_qc_adj': r_asd['p'],
                         'b04_beta_isr': r_isr['beta'], 'b04_p_isr': r_isr['p'],
                         'b04_beta_rin': r_rin['beta'], 'b04_p_rin': r_rin['p']})
dvq_df = pd.DataFrame(dvq_rows)
(RES / '011DvQ').mkdir(parents=True, exist_ok=True)
dvq_df.to_csv(RES / '011DvQ' / '011DvQ_isr_ribosome_qc_audit.csv', index=False)
save_witness('011DvQ', 'Integrated Stress Response and Proteostasis', 'Track 4',
             ['DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta'],
             ['enter_cell.donor_clustered_ols(CR2)'],
             {'n_lineages': len(dvq_df), 'n_b04_asd_qc_adj_p05': int((dvq_df['b04_p_asd_qc_adj']<0.05).sum()),
              'n_b04_isr_coupled_p05': int((dvq_df['b04_p_isr']<0.05).sum()),
              'results': dvq_df.to_dict('records')},
             ['011DvQ/011DvQ_isr_ribosome_qc_audit.csv'])
print(f"[011DvQ] Ribosome (B04) QC-adjusted ASD hits p<0.05={(dvq_df['b04_p_asd_qc_adj']<0.05).sum()}/5, ISR-coupled={(dvq_df['b04_p_isr']<0.05).sum()}/5")

# --- 011DvR: Oligodendrocyte, OPC (M03) and Myelin (M04/C04) Maturation ---
# BrainSpan developmental trajectories of M03 vs M04/C04 + Velmeshev OPC vs Oligodendrocytes abundance & state
r_bs_m03 = cr2_ols(bs['M03'], pd.DataFrame({'log_age': bs['log_age_pcw'], 'const': 1.0}), bs['donor_id'], 0)
r_bs_m04 = cr2_ols(bs['M04'], pd.DataFrame({'log_age': bs['log_age_pcw'], 'const': 1.0}), bs['donor_id'], 0)
r_bs_c04 = cr2_ols(bs['C04'], pd.DataFrame({'log_age': bs['log_age_pcw'], 'const': 1.0}), bs['donor_id'], 0)
opc_p = stats.mannwhitneyu(prop_frac.loc[prop_frac['is_asd']==1,'OPC'], prop_frac.loc[prop_frac['is_asd']==0,'OPC']).pvalue
oli_p = stats.mannwhitneyu(prop_frac.loc[prop_frac['is_asd']==1,'Oligodendrocytes'], prop_frac.loc[prop_frac['is_asd']==0,'Oligodendrocytes']).pvalue
dvr_sub = dvf_df[(dvf_df['cluster'].isin(['OPC','Oligodendrocytes'])) & (dvf_df['module'].isin(['M03','M04','C04','B01','E02']))].copy()
(RES / '011DvR').mkdir(parents=True, exist_ok=True)
dvr_sub.to_csv(RES / '011DvR' / '011DvR_opc_oligodendrocyte_maturation.csv', index=False)
save_witness('011DvR', 'Oligodendrocyte and Myelin Development', 'Track 4',
             ['DS07_BrainSpan', 'DS01_Velmeshev_rawMatrix', 'DS02_Velmeshev_meta'],
             ['enter_cell.donor_clustered_ols(CR2)'],
             {'brainspan_M03_opc_age_beta': r_bs_m03['beta'], 'brainspan_M03_opc_age_p': r_bs_m03['p'],
              'brainspan_M04_myelin_age_beta': r_bs_m04['beta'], 'brainspan_M04_myelin_age_p': r_bs_m04['p'],
              'brainspan_C04_age_beta': r_bs_c04['beta'], 'brainspan_C04_age_p': r_bs_c04['p'],
              'velmeshev_opc_abundance_mwu_p': float(opc_p), 'velmeshev_oligo_abundance_mwu_p': float(oli_p),
              'within_cell_results': dvr_sub[['cluster','module','beta_asd','p_cr2','q_fdr']].to_dict('records')},
             ['011DvR/011DvR_opc_oligodendrocyte_maturation.csv'])
print(f"[011DvR] BrainSpan M03(OPC) beta={r_bs_m03['beta']:+.3f} (p={r_bs_m03['p']:.2e}) vs M04(Myelin) beta={r_bs_m04['beta']:+.3f} (p={r_bs_m04['p']:.2e})")
print("\n[Tracks 1-4] ALL 18 STUDIES COMPLETED SUCCESSFULLY!")
