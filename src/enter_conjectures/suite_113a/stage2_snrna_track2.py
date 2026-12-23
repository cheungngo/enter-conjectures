#!/usr/bin/env python3
"""
Suite 113A Stage 2: Track II — Single-Nucleus Human Midbrain & Composition Decomposition
Studies: 113AvH through 113AvO (8 studies)
Live Data: D02 GSE157783 (Smajic et al. 2022 Brain, 41,435 human midbrain nuclei, 5 iPD vs 6 Ctrl)
Algorithms: enter_cell (kitagawa_composition_decomposition, donor_clustered_ols CR2, paired_donor_contrast),
            enter_core (bh_fdr_array)
"""
from __future__ import annotations
import os, tempfile, sys, json, tarfile, io, math, urllib.request
import numpy as np
from scipy import stats

sys.path.insert(0, os.environ.get('SUITE_113A_SRC', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.join(os.environ.get('ENTER_GENOMICS_ROOT', os.path.join(tempfile.gettempdir(), 'enter-genomics')), 'packages', 'enter-core', 'src'))
sys.path.insert(0, os.path.join(os.environ.get('ENTER_GENOMICS_ROOT', os.path.join(tempfile.gettempdir(), 'enter-genomics')), 'packages', 'enter-cell', 'src'))

from enter_conjectures.suite_113a.config import (
    DATA_DIR, RESULTS_DIR, MODULES_48, PRIORITY_TARGETS_60, GOVERNANCE_HEADER,
    UA, save_study_json, utc_now,
)
from enter_core.study_stats import bh_fdr_array
from enter_cell.decomposition import kitagawa_composition_decomposition
from enter_cell.inference import donor_clustered_ols, paired_donor_contrast, ClusterVarianceKind


def unwrap(x):
    if x is None:
        return None
    if x.__class__.__name__ == 'Lifted':
        is_m = x.is_missing() if callable(getattr(x, 'is_missing', None)) else bool(getattr(x, 'is_missing', False))
        return None if is_m else float(x.unwrap())
    if isinstance(x, (int, float, np.floating, np.integer)):
        v = float(x)
        return None if (math.isnan(v) or math.isinf(v)) else v
    return x


def bh_q_floats(pvals):
    if not pvals:
        return []
    clean = [min(max(float(p), 1e-300), 1.0) if (p is not None and not math.isnan(p)) else 1.0 for p in pvals]
    res = bh_fdr_array(clean)
    return [unwrap(q) for q in res.q_values]


def resolve_symbols_to_ensembl(symbols: list[str]) -> dict[str, str]:
    ens_to_sym = {}
    uniq = sorted(set(symbols))
    for i in range(0, len(uniq), 200):
        chunk = uniq[i:i + 200]
        body = json.dumps({'q': chunk, 'scopes': 'symbol,alias', 'fields': 'ensembl.gene,symbol', 'species': 'human'}).encode('utf-8')
        req = urllib.request.Request('https://mygene.info/v3/query', data=body, headers={'Content-Type': 'application/json', 'User-Agent': UA})
        try:
            with urllib.request.urlopen(req, timeout=45) as r:
                rows = json.loads(r.read().decode('utf-8'))
            for row in rows:
                q = row.get('query', '').upper()
                ens = row.get('ensembl')
                if isinstance(ens, list):
                    for e in ens:
                        if isinstance(e, dict) and e.get('gene'):
                            ens_to_sym.setdefault(e['gene'], q)
                elif isinstance(ens, dict) and ens.get('gene'):
                    ens_to_sym.setdefault(ens['gene'], q)
        except Exception as e:
            print(f'  MyGene chunk {i} warn: {e}')
    return ens_to_sym


def main():
    print('=== Stage 2: Track II Single-Nucleus Human Midbrain (113AvH-113AvO) ===')
    seed = GOVERNANCE_HEADER['RANDOM_SEED']
    cell_tar = os.path.join(DATA_DIR, 'GSE157783_IPDCO_hg_midbrain_cell.tar.gz')
    gene_tar = os.path.join(DATA_DIR, 'GSE157783_IPDCO_hg_midbrain_genes.tar.gz')
    umi_tar = os.path.join(DATA_DIR, 'GSE157783_IPDCO_hg_midbrain_UMI.tar.gz')

    barcodes, cell_ct, cell_donor = [], [], []
    with tarfile.open(cell_tar, 'r:gz') as tf:
        f = io.TextIOWrapper(tf.extractfile(tf.getmembers()[0]), encoding='utf-8')
        _ = f.readline()
        for ln in f:
            p = ln.strip().split('\t')
            if len(p) >= 3:
                barcodes.append(p[0]); cell_ct.append(p[1]); cell_donor.append(p[2])
    n_cells = len(barcodes)
    donors = sorted(set(cell_donor))
    pd_donors = sorted([d for d in donors if d.startswith('PD')])
    ctrl_donors = sorted([d for d in donors if d.startswith('C')])
    cell_types = sorted(set(cell_ct))
    donor_idx = {d: i for i, d in enumerate(donors)}
    ct_idx = {c: i for i, c in enumerate(cell_types)}
    n_donors, n_cts = len(donors), len(cell_types)
    print(f'  Loaded {n_cells:,} nuclei across {n_donors} donors ({len(pd_donors)} iPD, {len(ctrl_donors)} Ctrl) & {n_cts} cell types.')

    cell_group = np.array([donor_idx[d] * n_cts + ct_idx[c] for d, c in zip(cell_donor, cell_ct)], dtype=np.int32)
    n_groups = n_donors * n_cts
    group_ncells = np.bincount(cell_group, minlength=n_groups).reshape(n_donors, n_cts)
    donor_ncells = group_ncells.sum(axis=1)
    donor_props = group_ncells / np.maximum(donor_ncells[:, None], 1)

    extra_markers = [
        'AGTR1', 'SOX6', 'CALB1', 'TH', 'SLC6A3', 'DDC', 'CADPS2', 'NR4A2', 'ALDH1A1',
        'AIF1', 'TREM2', 'P2RY12', 'C1QA', 'C1QB', 'C1QC', 'TYROBP', 'GPNMB', 'CD74',
        'SLC1A2', 'SLC1A3', 'GLUL', 'GFAP', 'AQP4', 'VIM', 'CD44',
        'MOBP', 'MBP', 'PLP1', 'MAG', 'MOG', 'OLIG1', 'OLIG2', 'PDGFRA',
        'CLDN5', 'PECAM1', 'VWF', 'PDGFRB', 'ABCB1', 'CD40', 'HSPA1A', 'HSP90AA1',
    ]
    all_target_syms = sorted(set(
        [g for genes in MODULES_48.values() for g in genes]
        + [t['gene'] for t in PRIORITY_TARGETS_60]
        + extra_markers
    ))
    ens_to_sym = resolve_symbols_to_ensembl(all_target_syms)

    with tarfile.open(gene_tar, 'r:gz') as tf:
        f = io.TextIOWrapper(tf.extractfile(tf.getmembers()[0]), encoding='utf-8')
        _ = f.readline()
        gene_list = [ln.strip().split('\t')[0].strip('"') for ln in f if ln.strip()]
    row_to_sym = {r_i: ens_to_sym[ens] for r_i, ens in enumerate(gene_list) if ens in ens_to_sym}
    print(f'  Matched {len(row_to_sym)} Ensembl rows ({len(set(row_to_sym.values()))} unique symbols) out of {len(gene_list):,} genes.')

    group_total_umi = np.zeros(n_groups, dtype=np.float64)
    sym_group_counts = {}
    with tarfile.open(umi_tar, 'r:gz') as tf:
        f = io.TextIOWrapper(tf.extractfile(tf.getmembers()[0]), encoding='utf-8')
        _ = f.readline()
        for r_i, ln in enumerate(f):
            is_target = r_i in row_to_sym
            is_norm = (r_i % 10 == 0)
            if not (is_target or is_norm):
                continue
            arr = np.fromstring(ln, dtype=np.int32, sep='\t')
            if arr.size != n_cells:
                continue
            grp_sum = np.bincount(cell_group, weights=arr, minlength=n_groups)
            if is_norm:
                group_total_umi += grp_sum * 10.0
            if is_target:
                sym = row_to_sym[r_i]
                if sym in sym_group_counts:
                    sym_group_counts[sym] += grp_sum
                else:
                    sym_group_counts[sym] = grp_sum.copy()
    print(f'  Streamed {len(gene_list):,} genes; est. total UMIs = {group_total_umi.sum():,.0f}; captured {len(sym_group_counts)} target genes.')

    grp_umi_2d = group_total_umi.reshape(n_donors, n_cts)
    gene_pb = {}
    for sym, vec in sym_group_counts.items():
        mat = vec.reshape(n_donors, n_cts)
        cpm = np.where(grp_umi_2d > 0, (mat / np.maximum(grp_umi_2d, 1.0)) * 1e6, np.nan)
        gene_pb[sym] = np.log2(cpm + 1.0)

    pd_mask = np.array([d.startswith('PD') for d in donors])
    ctrl_mask = ~pd_mask

    def module_matrix(genes):
        present = [g for g in genes if g in gene_pb]
        if not present:
            return None, []
        stack = np.stack([gene_pb[g] for g in present], axis=0)
        with np.errstate(all='ignore'):
            return np.nanmean(stack, axis=0), present

    # === 113AvH ===
    ct_comp_tests = []
    for j, ct in enumerate(cell_types):
        p_pd, p_ct = donor_props[pd_mask, j], donor_props[ctrl_mask, j]
        t_stat, p_val = stats.ttest_ind(p_pd, p_ct, equal_var=False)
        ct_comp_tests.append({
            'cell_type': ct, 'total_nuclei': int(group_ncells[:, j].sum()),
            'ctrl_mean_prop': round(float(p_ct.mean()), 5), 'pd_mean_prop': round(float(p_pd.mean()), 5),
            'delta_prop': round(float(p_pd.mean() - p_ct.mean()), 5),
            'log2_fc_prop': round(float(math.log2((p_pd.mean() + 1e-5) / (p_ct.mean() + 1e-5))), 4),
            'welch_t': round(float(t_stat), 4) if not math.isnan(t_stat) else None,
            'p_value': float(p_val) if not math.isnan(p_val) else 1.0,
        })
    for r, q in zip(ct_comp_tests, bh_q_floats([r['p_value'] for r in ct_comp_tests])):
        r['q_bh'] = q

    kitagawa_rows, cr2_rows = [], []
    for mod_id, genes in MODULES_48.items():
        mat, present = module_matrix(genes)
        if mat is None:
            continue
        mat_k = mat.copy()
        for j in range(n_cts):
            for mask in (ctrl_mask, pd_mask):
                vals = mat_k[mask, j]
                if np.any(np.isnan(vals)):
                    fill = float(np.nanmean(vals)) if not np.all(np.isnan(vals)) else 0.0
                    mat_k[mask & np.isnan(mat_k[:, j]), j] = fill
        try:
            kres = kitagawa_composition_decomposition(
                donor_means_g0=mat_k[ctrl_mask], donor_props_g0=donor_props[ctrl_mask],
                donor_means_g1=mat_k[pd_mask], donor_props_g1=donor_props[pd_mask],
                n_bootstrap=300, seed=seed, confound_threshold=0.5,
            )
            kitagawa_rows.append({
                'module': mod_id, 'n_genes_present': len(present),
                'total_delta': unwrap(getattr(kres, 'total_delta', getattr(kres, 'delta_total', None))),
                'rate_component': unwrap(getattr(kres, 'rate_component', getattr(kres, 'delta_rate', None))),
                'composition_component': unwrap(getattr(kres, 'composition_component', getattr(kres, 'delta_comp', None))),
                'interaction_component': unwrap(getattr(kres, 'interaction_component', getattr(kres, 'delta_inter', None))),
                'composition_share': unwrap(getattr(kres, 'composition_share', getattr(kres, 'f_comp', None))),
                'composition_confounded': bool(getattr(kres, 'is_composition_confounded', getattr(kres, 'confounded', False))),
            })
        except Exception as e:
            kitagawa_rows.append({'module': mod_id, 'n_genes_present': len(present), 'error': str(e)})

        rows_X, rows_y, rows_d = [], [], []
        for i in range(n_donors):
            for j in range(n_cts):
                if group_ncells[i, j] >= 3 and not math.isnan(mat[i, j]):
                    rows_X.append([1.0, float(pd_mask[i]), float(donor_props[i, j])])
                    rows_y.append(float(mat[i, j]))
                    rows_d.append(donors[i])
        if len(rows_y) >= 15:
            try:
                ols_res = donor_clustered_ols(np.array(rows_X), np.array(rows_y), np.array(rows_d), variance_kind=ClusterVarianceKind.CR2)
                betas = getattr(ols_res, 'betas', getattr(ols_res, 'coef', None))
                pvals = getattr(ols_res, 'p_values', getattr(ols_res, 'pvals', None))
                cr2_rows.append({
                    'module': mod_id, 'n_obs': len(rows_y), 'n_donors': len(set(rows_d)),
                    'beta_pd_cr2': unwrap(betas[1]) if betas is not None and len(betas) > 1 else None,
                    'p_pd_cr2': unwrap(pvals[1]) if pvals is not None and len(pvals) > 1 else None,
                })
            except Exception as e:
                cr2_rows.append({'module': mod_id, 'error': str(e)})
    for r, q in zip(cr2_rows, bh_q_floats([r.get('p_pd_cr2', 1.0) for r in cr2_rows])):
        r['q_bh_cr2'] = q

    save_study_json('113AvH', {
        'study_id': '113AvH',
        'title': 'Human Midbrain snRNA-seq Composition Census & Kitagawa Decomposition (GSE157783)',
        'dataset': 'D02 GSE157783 (Smajic et al. 2022 Brain)',
        'n_nuclei': n_cells, 'n_donors': n_donors, 'n_pd': len(pd_donors), 'n_ctrl': len(ctrl_donors),
        'cell_type_composition_tests': ct_comp_tests,
        'kitagawa_decomposition_48_modules': kitagawa_rows,
        'donor_clustered_cr2_ols': cr2_rows,
        'n_modules_composition_confounded': sum(1 for r in kitagawa_rows if r.get('composition_confounded')),
        'timestamp_utc': utc_now(),
    })

    def celltype_de(target_cts: list[str], gene_panel: list[str], mod_panel: list[str]):
        c_idxs = [ct_idx[c] for c in target_cts if c in ct_idx]
        tot_u = grp_umi_2d[:, c_idxs].sum(axis=1)
        tot_n = group_ncells[:, c_idxs].sum(axis=1)
        g_rows = []
        for g in gene_panel:
            if g not in sym_group_counts:
                continue
            mat = sym_group_counts[g].reshape(n_donors, n_cts)[:, c_idxs].sum(axis=1)
            expr = np.where(tot_u > 0, np.log2((mat / np.maximum(tot_u, 1.0)) * 1e6 + 1.0), np.nan)
            v_pd, v_ct = expr[pd_mask & ~np.isnan(expr)], expr[ctrl_mask & ~np.isnan(expr)]
            if len(v_pd) >= 2 and len(v_ct) >= 2:
                t, p = stats.ttest_ind(v_pd, v_ct, equal_var=False)
                g_rows.append({
                    'gene': g, 'ctrl_mean_log2cpm': round(float(v_ct.mean()), 4), 'pd_mean_log2cpm': round(float(v_pd.mean()), 4),
                    'log2fc': round(float(v_pd.mean() - v_ct.mean()), 4),
                    'welch_t': round(float(t), 4) if not math.isnan(t) else 0.0,
                    'p_value': float(p) if not math.isnan(p) else 1.0,
                })
        for r, q in zip(g_rows, bh_q_floats([r['p_value'] for r in g_rows])):
            r['q_bh'] = q
        g_rows.sort(key=lambda x: x['p_value'])

        m_rows = []
        for mid in mod_panel:
            genes = [g for g in MODULES_48.get(mid, []) if g in sym_group_counts]
            if not genes:
                continue
            scores = []
            for g in genes:
                mat = sym_group_counts[g].reshape(n_donors, n_cts)[:, c_idxs].sum(axis=1)
                scores.append(np.where(tot_u > 0, np.log2((mat / np.maximum(tot_u, 1.0)) * 1e6 + 1.0), np.nan))
            with np.errstate(all='ignore'):
                ms = np.nanmean(np.stack(scores, axis=0), axis=0)
            v_pd, v_ct = ms[pd_mask & ~np.isnan(ms)], ms[ctrl_mask & ~np.isnan(ms)]
            if len(v_pd) >= 2 and len(v_ct) >= 2:
                t, p = stats.ttest_ind(v_pd, v_ct, equal_var=False)
                m_rows.append({
                    'module': mid, 'n_genes': len(genes),
                    'ctrl_mean': round(float(v_ct.mean()), 4), 'pd_mean': round(float(v_pd.mean()), 4),
                    'delta': round(float(v_pd.mean() - v_ct.mean()), 4),
                    'welch_t': round(float(t), 4) if not math.isnan(t) else 0.0,
                    'p_value': float(p) if not math.isnan(p) else 1.0,
                })
        for r, q in zip(m_rows, bh_q_floats([r['p_value'] for r in m_rows])):
            r['q_bh'] = q
        m_rows.sort(key=lambda x: x['p_value'])
        return {'target_cell_types': target_cts, 'total_nuclei': int(tot_n.sum()), 'gene_de': g_rows, 'module_de': m_rows}

    # === 113AvI ===
    da_de = celltype_de(
        ['DaNs', 'CADPS2+ neurons'],
        ['TH', 'SLC6A3', 'DDC', 'SNCA', 'AGTR1', 'SOX6', 'CALB1', 'CADPS2', 'NR4A2', 'ALDH1A1',
         'NDUFS2', 'NDUFS1', 'PINK1', 'PRKN', 'NMNAT2', 'SARM1', 'GBA1', 'LRRK2', 'TMEM175', 'MAPT', 'PARK7'],
        ['PD01', 'PD02', 'PD03', 'PD04', 'PD09', 'PD10', 'PD12', 'PD15', 'PD18', 'CGR01', 'CGR03', 'CGR04'],
    )
    paired_contrasts = []
    vuln_idxs = [ct_idx[c] for c in ['DaNs', 'CADPS2+ neurons'] if c in ct_idx]
    resil_idxs = [ct_idx[c] for c in ['Excitatory', 'Inhibitory', 'GABA'] if c in ct_idx]
    for mid in ['PD01', 'PD02', 'PD04', 'PD09', 'PD10', 'PD12', 'PD15', 'CGR01', 'CGR03', 'CGR04']:
        genes = [g for g in MODULES_48[mid] if g in sym_group_counts]
        if not genes: continue
        vu, ru = grp_umi_2d[:, vuln_idxs].sum(axis=1), grp_umi_2d[:, resil_idxs].sum(axis=1)
        v_sc, r_sc = [], []
        for g in genes:
            m = sym_group_counts[g].reshape(n_donors, n_cts)
            v_sc.append(np.where(vu > 0, np.log2((m[:, vuln_idxs].sum(axis=1) / np.maximum(vu, 1.0)) * 1e6 + 1.0), np.nan))
            r_sc.append(np.where(ru > 0, np.log2((m[:, resil_idxs].sum(axis=1) / np.maximum(ru, 1.0)) * 1e6 + 1.0), np.nan))
        with np.errstate(all='ignore'):
            va, ra = np.nanmean(np.stack(v_sc, axis=0), axis=0), np.nanmean(np.stack(r_sc, axis=0), axis=0)
        ok = ~np.isnan(va) & ~np.isnan(ra)
        if ok.sum() >= 5:
            try:
                pc = paired_donor_contrast(va[ok], ra[ok], group_a='DaN_CADPS2', group_b='NonDA_Neurons')
                paired_contrasts.append({
                    'module': mid, 'n_paired_donors': int(ok.sum()),
                    'mean_diff': unwrap(getattr(pc, 'mean_diff', getattr(pc, 'delta', float(np.mean(va[ok] - ra[ok]))))),
                    'p_value': unwrap(getattr(pc, 'p_value', getattr(pc, 'p_wilcoxon', None))),
                })
            except Exception as e:
                paired_contrasts.append({'module': mid, 'error': str(e)})
    save_study_json('113AvI', {
        'study_id': '113AvI', 'title': 'Vulnerable Midbrain DaN & CADPS2+ Neurons vs Resilient Non-DA Neurons',
        'dataset': 'D02 GSE157783', 'dans_cadps2_de': da_de, 'paired_donor_contrasts_vuln_vs_resil': paired_contrasts,
        'timestamp_utc': utc_now(),
    })

    # === 113AvJ ===
    save_study_json('113AvJ', {
        'study_id': '113AvJ', 'title': 'Midbrain Microglia Activation, OPTN/TBK1/TREM2 & Complement Axis in iPD',
        'dataset': 'D02 GSE157783',
        **celltype_de(
            ['Microglia'],
            ['OPTN', 'TBK1', 'TREM2', 'AIF1', 'P2RY12', 'C1QA', 'C1QB', 'C1QC', 'TYROBP', 'LRRK2', 'GPNMB', 'CD74', 'GBA1', 'CTSB', 'GRN', 'SNCA', 'NLRP3', 'IL1B', 'TNF', 'APOE'],
            ['PD03', 'PD04', 'PD05', 'PD06', 'PD07', 'PD14', 'PD20', 'CGR11', 'CGR13'],
        ), 'timestamp_utc': utc_now(),
    })

    # === 113AvK ===
    save_study_json('113AvK', {
        'study_id': '113AvK', 'title': 'Midbrain Astrocyte Glutamate Clearance (SLC1A2/EAAT2) & Reactivity in iPD',
        'dataset': 'D02 GSE157783',
        **celltype_de(
            ['Astrocytes'],
            ['SLC1A2', 'SLC1A3', 'GLUL', 'GFAP', 'AQP4', 'VIM', 'CD44', 'APOE', 'CLU', 'NFE2L2', 'SOD2', 'GPX4', 'PARK7', 'PINK1', 'GBA1', 'SNCA'],
            ['PD08', 'PD13', 'PD16', 'PD18', 'CGR05', 'CGR06', 'CGR08', 'CGR15'],
        ), 'timestamp_utc': utc_now(),
    })

    # === 113AvL ===
    save_study_json('113AvL', {
        'study_id': '113AvL', 'title': 'Midbrain Oligodendrocyte & OPC Stress, Myelin & SNCA Burden in iPD',
        'dataset': 'D02 GSE157783',
        **celltype_de(
            ['Oligodendrocytes', 'OPCs'],
            ['MOBP', 'MBP', 'PLP1', 'MAG', 'MOG', 'OLIG1', 'OLIG2', 'PDGFRA', 'SNCA', 'HSPA1A', 'HSP90AA1', 'MAPT', 'LRRK2', 'GBA1', 'PRKN', 'PINK1'],
            ['PD06', 'PD07', 'PD17', 'PD19', 'PD22', 'CGR17', 'CGR20'],
        ), 'timestamp_utc': utc_now(),
    })

    # === 113AvM ===
    save_study_json('113AvM', {
        'study_id': '113AvM', 'title': 'Midbrain Neurovascular Unit (Endothelial, Pericyte, Ependymal) & BBB Integrity',
        'dataset': 'D02 GSE157783',
        **celltype_de(
            ['Endothelial cells', 'Pericytes', 'Ependymal'],
            ['CLDN5', 'PECAM1', 'VWF', 'PDGFRB', 'ABCB1', 'CD40', 'ICAM1', 'VCAM1', 'VEGFA', 'APOE', 'LRRK2', 'SNCA', 'NOS3', 'HIF1A'],
            ['PD14', 'PD20', 'PD23', 'CGR13', 'CGR24'],
        ), 'timestamp_utc': utc_now(),
    })

    # === 113AvN ===
    ct_mito_lyso = []
    for ct in cell_types:
        res_ct = celltype_de([ct], ['NDUFS2', 'PINK1', 'PRKN', 'NMNAT2', 'SARM1', 'GBA1', 'TMEM175', 'SNCA', 'LRRK2'], ['PD01', 'PD02', 'PD04', 'PD09', 'PD10'])
        ct_mito_lyso.append({
            'cell_type': ct, 'n_nuclei': res_ct['total_nuclei'],
            'modules': {m['module']: {'delta': m['delta'], 'p': m['p_value']} for m in res_ct['module_de']},
        })
    save_study_json('113AvN', {
        'study_id': '113AvN', 'title': 'Cell-Type-Specific OXPHOS, Mitophagy, NAD+ & Lysosomal Vulnerability Across 12 Lineages',
        'dataset': 'D02 GSE157783', 'lineage_vulnerability_matrix': ct_mito_lyso, 'timestamp_utc': utc_now(),
    })

    # === 113AvO ===
    save_study_json('113AvO', {
        'study_id': '113AvO', 'title': 'Multi-Cohort Midbrain snRNA-seq & snATAC-seq Harmonization Ledger',
        'executed_cohorts': [{'dataset_id': 'D02', 'accession': 'GSE157783', 'citation': 'Smajic et al. 2022 Brain', 'status': 'EXECUTED_LIVE', 'n_nuclei': n_cells, 'n_donors': n_donors}],
        'stage2_colab_gated_cohorts': [
            {'dataset_id': 'D01', 'accession': 'GSE178265', 'citation': 'Kamath et al. 2022 Nat Neurosci', 'status': 'bot_MISS[stage2_multi_gb_archive]'},
            {'dataset_id': 'D03', 'accession': 'GSE243639', 'citation': 'Martirosyan et al. 2024 Mol Neurodegener', 'status': 'bot_MISS[stage2_multi_gb_archive]'},
            {'dataset_id': 'D04', 'accession': 'GSE193688', 'citation': 'Midbrain snATAC+snRNA multiome', 'status': 'bot_MISS[stage2_multi_gb_archive]'},
        ],
        'timestamp_utc': utc_now(),
    })

    print('  Top composition shifts (iPD vs Ctrl):')
    for r in sorted(ct_comp_tests, key=lambda x: x['p_value'])[:5]:
        print(f"    {r['cell_type']:20s}: ctrl={r['ctrl_mean_prop']:.4f} pd={r['pd_mean_prop']:.4f} log2FC={r['log2_fc_prop']:+.3f} p={r['p_value']:.4f}")
    print(f"  Kitagawa composition-confounded modules: {sum(1 for r in kitagawa_rows if r.get('composition_confounded'))}/{len(kitagawa_rows)}")
    print('Stage 2 complete (8 studies: 113AvH-113AvO).')


if __name__ == '__main__':
    main()
