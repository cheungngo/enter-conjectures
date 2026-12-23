#!/usr/bin/env python3
"""
Suite 113B-R1 Stage 1: 113Bv0 (Governance, Pinned Commits, CGR-PUBLIC24, Overlap Graph),
                       113BvA (BA9 RNA-seq + Proteomics Concordance + GSE20168 Replication),
                       113BvB (Nigrostriatal Paired Regional Interaction + Animal LID GSE55096/GSE88726)
"""
from __future__ import annotations
import os, sys, gzip, csv, json, math, re
from collections import defaultdict, Counter
import numpy as np
from scipy import stats
import rdata


from enter_conjectures.suite_113b.config import (
    DATA_DIR, RESULTS_DIR, ENTER_CONJECTURES_REPO, ENTER_GENOMICS_REPO,
    CGR_PUBLIC24, CGR_PUBLIC24_NAMES, CGR_EXACT_STATUS, CGR_PRIMARY_ANCHORS,
    STUDIES_13, HYPOTHESES_20, GOVERNANCE_HEADER,
    git_head_sha, sha256_file, save_study_json, utc_now,
)
from enter_core.study_stats import bh_fdr_array
from enter_cell.inference import paired_donor_contrast, donor_clustered_ols, ClusterVarianceKind


def unwrap(x):
    if x is None: return None
    if x.__class__.__name__ == 'Lifted':
        is_m = x.is_missing() if callable(getattr(x, 'is_missing', None)) else bool(getattr(x, 'is_missing', False))
        return None if is_m else float(x.unwrap())
    v = float(x)
    return None if (math.isnan(v) or math.isinf(v)) else v


def bh_q_floats(pvals):
    if not pvals: return []
    clean = [min(max(float(p), 1e-300), 1.0) if (p is not None and not math.isnan(p)) else 1.0 for p in pvals]
    res = bh_fdr_array(clean)
    return [unwrap(q) for q in res.q_values]


def load_gpl_annot(path: str) -> dict[str, str]:
    p2g = {}
    if not os.path.exists(path): return p2g
    with gzip.open(path, 'rt', encoding='utf-8', errors='ignore') as f:
        in_table, sym_idx = False, None
        for ln in f:
            if ln.startswith('!platform_table_begin'):
                in_table = True
                hdr = [h.lower() for h in f.readline().rstrip('\n').split('\t')]
                for cand in ('gene symbol', 'symbol', 'gene_symbol', 'gene_assignment'):
                    if cand in hdr: sym_idx = hdr.index(cand); break
                if sym_idx is None:
                    for i, h in enumerate(hdr):
                        if 'symbol' in h: sym_idx = i; break
                continue
            if ln.startswith('!platform_table_end'): break
            if not in_table or sym_idx is None: continue
            p = ln.rstrip('\n').split('\t')
            if len(p) <= sym_idx: continue
            raw = p[sym_idx].strip()
            if not raw or raw in ('---', 'NA'): continue
            sym = raw.split('//')[1].split(' ')[0].upper() if '//' in raw and len(raw.split('//')) >= 2 else raw.split('///')[0].split(';')[0].strip().upper()
            if sym and sym != '---':
                p2g[p[0].strip()] = sym
    return p2g


def load_series_matrix(path: str, p2g: dict[str, str], keep_all: bool = False, target_genes: set[str] | None = None):
    meta = {'titles': [], 'geo_accession': [], 'chars': [], 'source': []}
    gene_probes = defaultdict(list)
    with gzip.open(path, 'rt', encoding='utf-8', errors='ignore') as f:
        in_tbl = False
        for ln in f:
            if ln.startswith('!Sample_title'):
                meta['titles'] = [x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
            elif ln.startswith('!Sample_geo_accession'):
                meta['geo_accession'] = [x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
            elif ln.startswith('!Sample_source_name_ch1'):
                meta['source'] = [x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
            elif ln.startswith('!Sample_characteristics_ch1'):
                meta['chars'].append([x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]])
            elif ln.startswith('!series_matrix_table_begin'):
                in_tbl = True; _ = f.readline(); continue
            elif ln.startswith('!series_matrix_table_end'):
                break
            elif in_tbl:
                p = ln.rstrip('\n').split('\t')
                if len(p) < 2: continue
                g = p2g.get(p[0].strip('"'))
                if not g: continue
                if keep_all or (target_genes and g in target_genes):
                    try:
                        vals = np.array([float(x) if x not in ('', 'null', 'NA', 'NaN') else np.nan for x in p[1:]], dtype=np.float64)
                        gene_probes[g].append(vals)
                    except ValueError:
                        continue
    n_s = len(meta['titles'])
    gene_expr = {}
    all_max = 0.0
    for g, arrs in gene_probes.items():
        best = max(arrs, key=lambda a: float(np.nanmean(a)) if not np.all(np.isnan(a)) else -1e9)
        if best.size == n_s:
            gene_expr[g] = best
            m = float(np.nanmax(best)) if not np.all(np.isnan(best)) else 0.0
            if m > all_max: all_max = m
    if all_max > 100.0:
        for g in gene_expr:
            gene_expr[g] = np.log2(np.maximum(gene_expr[g], 0.0) + 1.0)
    return meta, gene_expr


def zscore_mod_matrix(gene_expr: dict[str, np.ndarray], modules: dict[str, list[str]]) -> dict[str, np.ndarray]:
    out = {}
    for mid, genes in modules.items():
        zs = []
        for g in genes:
            if g in gene_expr:
                v = gene_expr[g]
                sd = float(np.nanstd(v))
                if sd > 1e-8:
                    zs.append((v - float(np.nanmean(v))) / sd)
        if len(zs) >= 2:
            with np.errstate(all='ignore'):
                out[mid] = np.nanmean(np.stack(zs, axis=0), axis=0)
    return out


def hedges_g_welch(v1: np.ndarray, v0: np.ndarray):
    v1, v0 = v1[~np.isnan(v1)], v0[~np.isnan(v0)]
    n1, n0 = len(v1), len(v0)
    if n1 < 2 or n0 < 2: return None
    m1, m0 = float(v1.mean()), float(v0.mean())
    s1, s0 = float(v1.std(ddof=1)), float(v0.std(ddof=1))
    sp = math.sqrt(((n1 - 1) * s1 * s1 + (n0 - 1) * s0 * s0) / max(n1 + n0 - 2, 1))
    if sp < 1e-9: return None
    g = ((m1 - m0) / sp) * (1.0 - 3.0 / max(4.0 * (n1 + n0 - 2) - 1.0, 1.0))
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    t, p = stats.ttest_ind(v1, v0, equal_var=False)
    return {'g': round(g, 4), 'se': round(se, 4), 'delta': round(m1 - m0, 4), 't': round(float(t), 4), 'p': float(p), 'n1': n1, 'n0': n0}


def main():
    print('=== Suite 113B-R1 Stage 1: 113Bv0, 113BvA, 113BvB ===')
    rng = np.random.default_rng(GOVERNANCE_HEADER['RANDOM_SEED'])
    all_cgr_mods = {**CGR_PUBLIC24, **CGR_PRIMARY_ANCHORS}
    all_cgr_genes = set(g for gs in all_cgr_mods.values() for g in gs)

    # === 113Bv0: Governance, Pinned Commits, CGR-PUBLIC24 & Sample-Overlap Audit ===
    data_files = sorted(f for f in os.listdir(DATA_DIR) if os.path.isfile(os.path.join(DATA_DIR, f)))
    file_manifest = [{'filename': f, 'bytes': os.path.getsize(os.path.join(DATA_DIR, f)), 'sha256': sha256_file(os.path.join(DATA_DIR, f))} for f in data_files]

    p2g_96 = load_gpl_annot(os.path.join(DATA_DIR, 'GPL96.annot.gz'))
    p2g_1261 = load_gpl_annot(os.path.join(DATA_DIR, 'GPL1261.annot.gz'))
    p2g_10741 = load_gpl_annot(os.path.join(DATA_DIR, 'GPL10741_family.soft.gz'))

    m20168, e20168 = load_series_matrix(os.path.join(DATA_DIR, 'GSE20168_series_matrix.txt.gz'), p2g_96, keep_all=True)
    m20291, e20291 = load_series_matrix(os.path.join(DATA_DIR, 'GSE20291_series_matrix.txt.gz'), p2g_96, keep_all=False, target_genes=all_cgr_genes | {'TH', 'SLC6A3', 'RBFOX3', 'GFAP', 'AIF1', 'MOBP'})
    m20292, e20292 = load_series_matrix(os.path.join(DATA_DIR, 'GSE20292_series_matrix.txt.gz'), p2g_96, keep_all=False, target_genes=all_cgr_genes | {'TH', 'SLC6A3', 'RBFOX3', 'GFAP', 'AIF1', 'MOBP'})

    # Exact donor ID extraction for GSE20295 SuperSeries overlap audit
    d_ba9 = {t.split()[0] for t in m20168['titles']}
    d_put = {t.split()[0] for t in m20291['titles']}
    d_sn = {t.split()[0] for t in m20292['titles']}
    overlap_graph = {
        'GSE20295_SuperSeries_Constraint': {
            'subseries': ['GSE20168 (BA9)', 'GSE20291 (Putamen)', 'GSE20292 (SNpc)'],
            'n_donors_ba9': len(d_ba9), 'n_donors_putamen': len(d_put), 'n_donors_snpc': len(d_sn),
            'n_shared_ba9_putamen': len(d_ba9 & d_put),
            'n_shared_ba9_snpc': len(d_ba9 & d_sn),
            'n_shared_putamen_snpc': len(d_put & d_sn),
            'n_shared_all_three_regions': len(d_ba9 & d_put & d_sn),
            'rule': 'GSE20168 and GSE20295 are NEVER counted as independent cortical replications; shared donor IDs are modeled as paired within-donor regional contrasts.',
        },
        'GSE68719_RNA_Proteomics_Overlap': {
            'rna_n': 73, 'proteomics_n': 24,
            'rule': 'GSE68719 proteomics (12 PD, 12 Ctrl) is an orthogonal molecular assay on a donor subset of GSE68719 RNA-seq, NOT an independent replication cohort.',
        },
    }

    save_study_json('113Bv0', {
        'study_id': '113Bv0',
        'title': 'Governance, Pinned Commit Registry, CGR-PUBLIC24 Freeze & Sample-Overlap Audit',
        'pinned_commits': {
            'cheungngo/enter-conjectures': git_head_sha(ENTER_CONJECTURES_REPO),
            'cheungngo/enter-genomics': git_head_sha(ENTER_GENOMICS_REPO),
        },
        'cgr_exact_status': CGR_EXACT_STATUS,
        'cgr_public24_n_modules': len(CGR_PUBLIC24),
        'cgr_public24_unique_genes': len(set(g for gs in CGR_PUBLIC24.values() for g in gs)),
        'sample_overlap_graph': overlap_graph,
        'hypotheses_20_frozen': [{'id': h, 'study': s, 'statement': st} for h, s, st in HYPOTHESES_20],
        'public_dataset_manifest': file_manifest,
        'timestamp_utc': utc_now(),
    })
    print(f"  113Bv0: Overlap audit verified {len(d_ba9 & d_put & d_sn)} donors shared across all 3 regions of GSE20295 (BA9/Putamen/SNpc).")

    # === 113BvA: BA9 RNA-seq (GSE68719) + Proteomics Concordance + GSE20168 Replication ===
    # 1. Parse GSE68719 normalized counts (N=73: C_xxxx Ctrl, P_xxxx PD)
    nc_path = os.path.join(DATA_DIR, 'GSE68719_mlpd_PCG_DESeq2_norm_counts.txt.gz')
    e68719 = {}
    with gzip.open(nc_path, 'rt', encoding='utf-8') as f:
        hdr = [x.strip('"') for x in f.readline().rstrip('\n').split('\t')]
        sample_ids = hdr[2:]
        pd68 = np.array([s.startswith('P_') for s in sample_ids])
        ct68 = np.array([s.startswith('C_') for s in sample_ids])
        for ln in f:
            p = ln.rstrip('\n').split('\t')
            sym = p[1].strip('"').upper()
            if not sym: continue
            vals = np.log2(np.array([float(x) for x in p[2:]], dtype=np.float64) + 1.0)
            if sym not in e68719:
                e68719[sym] = vals

    # 2. Parse GSE68719 PMI+Age+RIN adjusted DESeq2 DE results
    de68 = {}
    with gzip.open(os.path.join(DATA_DIR, 'GSE68719_mlpd_DESeq2_diffexp_pmi_age_rin_default.txt.gz'), 'rt') as f:
        _ = f.readline()
        for ln in f:
            p = [x.strip('"') for x in ln.rstrip('\n').split('\t')]
            if len(p) >= 8 and p[1]:
                try:
                    de68[p[1].upper()] = {'log2fc': float(p[3]), 'stat': float(p[5]), 'p': float(p[6]), 'padj': float(p[7]) if p[7] != 'NA' else None}
                except ValueError:
                    continue

    # 3. Parse GSE68719 BA9 proteomics (3,558 proteins x 24 donors: 12 PD, 12 Ctrl)
    with gzip.open(os.path.join(DATA_DIR, 'GSE68719_proteomics_dataset.RData.gz'), 'rb') as f:
        conv = rdata.conversion.convert(rdata.parser.parse_data(f.read()))
    p_mat = np.asarray(conv['normdata'], dtype=np.float64)  # (3558, 24)
    p_exp = conv['expdata']
    p_genes = [str(g).strip().upper() for g in conv['genename']['gene']]
    p_grp = [str(g).strip().upper() for g in p_exp['group']]
    prot_pd = np.array(['PD' in g for g in p_grp])
    prot_ct = ~prot_pd
    prot_de = {}
    for i, g in enumerate(p_genes):
        if not g or g == 'NAN': continue
        r = hedges_g_welch(p_mat[i, prot_pd], p_mat[i, prot_ct])
        if r and (g not in prot_de or abs(r['t']) > abs(prot_de[g]['t'])):
            prot_de[g] = r

    # 4. GSE20168 BA9 microarray labels
    c0_168 = m20168['chars'][0] if m20168['chars'] else m20168['titles']
    pd168 = np.array(['parkinson' in x.lower() for x in c0_168])
    ct168 = np.array(['control' in x.lower() for x in c0_168])

    ms68 = zscore_mod_matrix(e68719, all_cgr_mods)
    ms168 = zscore_mod_matrix(e20168, all_cgr_mods)

    # Neuronal & glial composition proxies in GSE68719 (RBFOX3/SYN1/SNAP25 neuron proxy, GFAP/AIF1/MOBP glial proxy)
    neu_genes = [g for g in ['RBFOX3', 'SYN1', 'SNAP25', 'SYP', 'MAP2'] if g in e68719]
    neu_proxy_68 = np.mean([((e68719[g] - e68719[g].mean()) / max(e68719[g].std(), 1e-6)) for g in neu_genes], axis=0)

    ba9_rows = []
    for mid, genes in all_cgr_mods.items():
        r68 = hedges_g_welch(ms68[mid][pd68], ms68[mid][ct68]) if mid in ms68 else None
        r168 = hedges_g_welch(ms168[mid][pd168], ms168[mid][ct168]) if mid in ms168 else None
        # Adjusted DE mean stat from PMI+Age+RIN DESeq2
        adj_stats = [de68[g]['stat'] for g in genes if g in de68]
        adj_mean_stat = round(float(np.mean(adj_stats)), 4) if adj_stats else None
        # Composition-adjusted OLS beta in GSE68719 (adjusting for neuronal proxy)
        comp_beta, comp_p, atten_pct = None, None, None
        if mid in ms68 and r68:
            y = ms68[mid]
            X = np.column_stack([np.ones(len(y)), pd68.astype(float), neu_proxy_68])
            b = np.linalg.lstsq(X, y, rcond=None)[0]
            resid = y - X @ b
            s2 = float(np.sum(resid ** 2)) / (len(y) - 3)
            se = math.sqrt(max(s2 * np.linalg.pinv(X.T @ X)[1, 1], 1e-12))
            t_c = b[1] / se
            comp_beta = round(float(b[1]), 4)
            comp_p = float(2.0 * stats.t.sf(abs(t_c), len(y) - 3))
            atten_pct = round((1.0 - abs(b[1]) / max(abs(r68['delta']), 1e-6)) * 100.0, 1)
        # Proteomics module mean Hedges g
        prot_gs = [prot_de[g]['g'] for g in genes if g in prot_de]
        prot_mean_g = round(float(np.mean(prot_gs)), 4) if len(prot_gs) >= 2 else None
        # Leave-one-gene-out driver stability in GSE68719
        logo_stable = None
        if mid in ms68 and r68:
            present_g = [g for g in genes if g in e68719]
            if len(present_g) >= 4:
                signs = []
                for drop_g in present_g:
                    sub = [((e68719[g] - e68719[g].mean()) / max(e68719[g].std(), 1e-6)) for g in present_g if g != drop_g]
                    sv = np.mean(sub, axis=0)
                    signs.append((sv[pd68].mean() - sv[ct68].mean()) * r68['delta'] > 0)
                logo_stable = all(signs)
        ba9_rows.append({
            'module': mid, 'name': CGR_PUBLIC24_NAMES.get(mid, mid),
            'gse68719_g': r68['g'] if r68 else None, 'gse68719_p': r68['p'] if r68 else None,
            'gse68719_pmi_age_rin_mean_stat': adj_mean_stat,
            'gse68719_comp_adj_beta': comp_beta, 'gse68719_comp_adj_p': comp_p, 'composition_attenuation_pct': atten_pct,
            'gse68719_prot_n_genes': len(prot_gs), 'gse68719_prot_mean_g': prot_mean_g,
            'gse20168_rep_g': r168['g'] if r168 else None, 'gse20168_rep_p': r168['p'] if r168 else None,
            'same_direction_replication': bool(r68 and r168 and (r68['g'] * r168['g'] > 0)),
            'logo_driver_sign_stable': logo_stable,
        })
    for r, q in zip(ba9_rows, bh_q_floats([x['gse68719_p'] if x['gse68719_p'] is not None else 1.0 for x in ba9_rows])):
        r['gse68719_q_bh'] = q

    # RNA-protein gene-level concordance on CGR genes vs 500 matched random gene panels
    shared_rp = sorted(set(de68.keys()) & set(prot_de.keys()))
    cgr_rp = [g for g in shared_rp if g in all_cgr_genes]
    obs_rp_rho = float(stats.spearmanr([de68[g]['stat'] for g in cgr_rp], [prot_de[g]['g'] for g in cgr_rp]).statistic) if len(cgr_rp) >= 10 else 0.0
    obs_rp_p = float(stats.spearmanr([de68[g]['stat'] for g in cgr_rp], [prot_de[g]['g'] for g in cgr_rp]).pvalue) if len(cgr_rp) >= 10 else 1.0
    null_rp = []
    all_stat_arr = np.array([de68[g]['stat'] for g in shared_rp])
    all_prot_arr = np.array([prot_de[g]['g'] for g in shared_rp])
    for _ in range(500):
        idx = rng.choice(len(shared_rp), size=len(cgr_rp), replace=False)
        null_rp.append(float(stats.spearmanr(all_stat_arr[idx], all_prot_arr[idx]).statistic))
    rp_null_p = float(np.mean(np.array(null_rp) >= obs_rp_rho))

    save_study_json('113BvA', {
        'study_id': '113BvA',
        'title': 'PD Prefrontal Cortical (BA9) CGR Transcriptome-Proteome Concordance (GSE68719, GSE20168)',
        'cohorts': {'GSE68719_RNA': {'n_pd': int(pd68.sum()), 'n_ctrl': int(ct68.sum())},
                    'GSE68719_Proteomics': {'n_pd': int(prot_pd.sum()), 'n_ctrl': int(prot_ct.sum()), 'n_proteins': len(prot_de)},
                    'GSE20168_BA9': {'n_pd': int(pd168.sum()), 'n_ctrl': int(ct168.sum())}},
        'rna_protein_concordance_cgr': {
            'n_shared_cgr_genes': len(cgr_rp), 'n_shared_bg_genes': len(shared_rp),
            'cgr_spearman_rho': round(obs_rp_rho, 4), 'cgr_spearman_p': obs_rp_p,
            'matched_null_500_mean_rho': round(float(np.mean(null_rp)), 4), 'matched_null_500_p_greater': round(rp_null_p, 4),
        },
        'ba9_module_results': ba9_rows,
        'timestamp_utc': utc_now(),
    })
    print(f"  113BvA BA9: CGR RNA-Protein rho={obs_rp_rho:+.3f} (p={obs_rp_p:.4f}, n={len(cgr_rp)}, 500-null p={rp_null_p:.3f}); "
          f"CGR01 g68={next(r['gse68719_g'] for r in ba9_rows if r['module']=='CGR01_NMDA_AMPA_LTP')}, "
          f"g168={next(r['gse20168_rep_g'] for r in ba9_rows if r['module']=='CGR01_NMDA_AMPA_LTP')}")

    # === 113BvB: Nigrostriatal CGR Coupling (Paired Regional) + Animal LID (GSE55096, GSE88726) ===
    c0_291 = m20291['chars'][0] if m20291['chars'] else m20291['titles']
    pd291 = np.array(['parkinson' in x.lower() for x in c0_291]); ct291 = np.array(['control' in x.lower() for x in c0_291])
    c0_292 = m20292['chars'][0] if m20292['chars'] else m20292['titles']
    pd292 = np.array(['parkinson' in x.lower() for x in c0_292]); ct292 = np.array(['control' in x.lower() for x in c0_292])
    ms291 = zscore_mod_matrix(e20291, all_cgr_mods)
    ms292 = zscore_mod_matrix(e20292, all_cgr_mods)

    # Donor-clustered CR2 PD x Region interaction across BA9 (0), Putamen (1), SNpc (2)
    reg_interaction_rows = []
    for mid in ['CGR01_NMDA_AMPA_LTP', 'CGR02_DARPP32_STRIATAL', 'CGR03_BDNF_TRKB_CREB', 'CGR04_ASTRO_GLUTAMATE', 'CGR09_SIGMA1_ER_MITO'] + list(CGR_PUBLIC24.keys())[:8]:
        if not (mid in ms168 and mid in ms291 and mid in ms292): continue
        X_rows, y_rows, d_rows = [], [], []
        for reg_code, meta_r, ms_r, pd_r in [(0, m20168, ms168[mid], pd168), (1, m20291, ms291[mid], pd291), (2, m20292, ms292[mid], pd292)]:
            for idx_s, t in enumerate(meta_r['titles']):
                did = t.split()[0]
                is_pd = float(pd_r[idx_s])
                is_sn = 1.0 if reg_code == 2 else 0.0
                is_put = 1.0 if reg_code == 1 else 0.0
                X_rows.append([1.0, is_pd, is_put, is_sn, is_pd * is_put, is_pd * is_sn])
                y_rows.append(float(ms_r[idx_s]))
                d_rows.append(did)
        try:
            ols_r = donor_clustered_ols(np.array(X_rows), np.array(y_rows), np.array(d_rows), variance_kind=ClusterVarianceKind.CR2)
            betas = getattr(ols_r, 'betas', getattr(ols_r, 'coef', []))
            pvals = getattr(ols_r, 'p_values', getattr(ols_r, 'pvals', []))
            reg_interaction_rows.append({
                'module': mid, 'n_obs': len(y_rows), 'n_unique_donors': len(set(d_rows)),
                'ba9_g': hedges_g_welch(ms168[mid][pd168], ms168[mid][ct168])['g'],
                'putamen_g': hedges_g_welch(ms291[mid][pd291], ms291[mid][ct291])['g'],
                'snpc_g': hedges_g_welch(ms292[mid][pd292], ms292[mid][ct292])['g'],
                'beta_pd_x_putamen_cr2': unwrap(betas[4]) if len(betas) > 4 else None,
                'p_pd_x_putamen_cr2': unwrap(pvals[4]) if len(pvals) > 4 else None,
                'beta_pd_x_snpc_cr2': unwrap(betas[5]) if len(betas) > 5 else None,
                'p_pd_x_snpc_cr2': unwrap(pvals[5]) if len(pvals) > 5 else None,
            })
        except Exception as e:
            reg_interaction_rows.append({'module': mid, 'error': str(e)})

    # Direct Animal LID Datasets: GSE55096 (Mouse D1/D2 striatal SPNs) & GSE88726 (Rat Dyskinetic vs Non-Dyskinetic)
    lid_anchors = ['PPP1R1B', 'DRD1', 'DRD2', 'ADORA2A', 'GRIN2B', 'GRIA1', 'CAMK2A', 'CREB1', 'FOSB', 'MAPK3', 'BDNF', 'ARC', 'EGR1', 'FOS', 'HOMER1', 'NR4A1']
    m55, e55 = load_series_matrix(os.path.join(DATA_DIR, 'GSE55096_series_matrix.txt.gz'), p2g_1261, keep_all=False, target_genes=all_cgr_genes | set(lid_anchors))
    m88, e88 = load_series_matrix(os.path.join(DATA_DIR, 'GSE88726_series_matrix.txt.gz'), p2g_10741, keep_all=False, target_genes=all_cgr_genes | set(lid_anchors))

    # Parse GSE55096 (6-OHDA + L-DOPA vs Saline; D1 vs D2)
    blobs55 = [' | '.join([m55['titles'][i]] + [row[i] for row in m55['chars'] if i < len(row)]).lower() for i in range(len(m55['titles']))]
    d1_55 = np.array(['drd1' in b or 'd1' in b or 'direct' in b or 'ch_' in b for b in blobs55])
    d2_55 = np.array(['drd2' in b or 'd2' in b or 'indirect' in b or 'cs_' in b for b in blobs55])
    ldopa_55 = np.array(['l-dopa' in b or 'ldopa' in b or 'levodopa' in b or 'chronic' in b for b in blobs55])
    sal_55 = np.array(['saline' in b or 'vehicle' in b or 'ascorbate' in b for b in blobs55])
    ms55 = zscore_mod_matrix(e55, CGR_PRIMARY_ANCHORS)
    gse55096_res = {
        'n_samples': len(blobs55), 'n_d1': int(d1_55.sum()), 'n_d2': int(d2_55.sum()), 'n_ldopa': int(ldopa_55.sum()), 'n_saline': int(sal_55.sum()),
        'd1_vs_d2_under_ldopa': {m: hedges_g_welch(ms55[m][d1_55 & ldopa_55], ms55[m][d2_55 & ldopa_55]) for m in ms55},
        'ldopa_vs_saline_d1': {m: hedges_g_welch(ms55[m][d1_55 & ldopa_55], ms55[m][d1_55 & sal_55]) for m in ms55},
        'fosb_d1_ldopa_vs_saline': hedges_g_welch(e55['FOSB'][d1_55 & ldopa_55], e55['FOSB'][d1_55 & sal_55]) if 'FOSB' in e55 else None,
    }

    # Parse GSE88726 (Rat Striatum: dyskinetic vs nondyskinetic L-DOPA)
    blobs88 = [' | '.join([m88['titles'][i]] + [row[i] for row in m88['chars'] if i < len(row)]).lower() for i in range(len(m88['titles']))]
    dysk_88 = np.array([('dyskinetic' in b) and ('nondyskinetic' not in b) and ('non-dyskinetic' not in b) for b in blobs88])
    nondysk_88 = np.array([('nondyskinetic' in b) or ('non-dyskinetic' in b) for b in blobs88])
    ms88 = zscore_mod_matrix(e88, CGR_PRIMARY_ANCHORS)
    gse88726_res = {
        'n_samples': len(blobs88), 'n_dyskinetic': int(dysk_88.sum()), 'n_nondyskinetic': int(nondysk_88.sum()),
        'n_cgr_genes_mapped': len(e88),
        'dyskinetic_vs_nondyskinetic_modules': {m: hedges_g_welch(ms88[m][dysk_88], ms88[m][nondysk_88]) for m in ms88},
        'anchor_genes_dysk_vs_nondysk': {g: hedges_g_welch(e88[g][dysk_88], e88[g][nondysk_88]) for g in lid_anchors if g in e88},
    }

    save_study_json('113BvB', {
        'study_id': '113BvB',
        'title': 'Nigrostriatal CGR Coupling (GSE20168/20291/20292) & Direct Animal LID Audit (GSE55096/GSE88726)',
        'human_donor_clustered_pd_x_region': reg_interaction_rows,
        'preclinical_lid_gse55096_mouse_d1_d2': gse55096_res,
        'preclinical_lid_gse88726_rat_dysk_vs_nondysk': gse88726_res,
        'scientific_boundary': 'Preclinical rodent LID datasets are analyzed strictly separately and NEVER pooled with human postmortem endpoints.',
        'timestamp_utc': utc_now(),
    })
    print(f"  113BvB: Human PDxRegion ({len(reg_interaction_rows)} mods); Mouse GSE55096 (n={len(blobs55)}); Rat GSE88726 ({int(dysk_88.sum())} dysk vs {int(nondysk_88.sum())} nondysk, {len(e88)} genes).")
    print('Stage 1 complete (113Bv0, 113BvA, 113BvB).')


if __name__ == '__main__':
    main()
