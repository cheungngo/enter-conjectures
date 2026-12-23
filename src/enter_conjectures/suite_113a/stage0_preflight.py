#!/usr/bin/env python3
"""
Suite 113A Stage 0 (113Av0): Predecessor 1,232-Study Audit, Module Freeze & Parallel Public Data Fetch
"""
from __future__ import annotations
import os, tempfile, sys, csv, json, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import Counter

sys.path.insert(0, os.environ.get('SUITE_113A_SRC', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from enter_conjectures.suite_113a.config import (
    DATA_DIR, RESULTS_DIR, ENTER_CONJECTURES_REPO, MODULES_48, PRIORITY_TARGETS_60,
    STUDIES_53, PARADOXES_16, UA, save_study_json, sha256_file, utc_now,
)

DOWNLOADS = [
    ('D02_UMI', 'GSE157783_IPDCO_hg_midbrain_UMI.tar.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157783/suppl/GSE157783_IPDCO_hg_midbrain_UMI.tar.gz'),
    ('D02_CELL', 'GSE157783_IPDCO_hg_midbrain_cell.tar.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157783/suppl/GSE157783_IPDCO_hg_midbrain_cell.tar.gz'),
    ('D02_GENES', 'GSE157783_IPDCO_hg_midbrain_genes.tar.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157783/suppl/GSE157783_IPDCO_hg_midbrain_genes.tar.gz'),
    ('D06', 'GSE7621_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE7nnn/GSE7621/matrix/GSE7621_series_matrix.txt.gz'),
    ('D07', 'GSE49036_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE49nnn/GSE49036/matrix/GSE49036_series_matrix.txt.gz'),
    ('D08', 'GSE20292_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE20nnn/GSE20292/matrix/GSE20292_series_matrix.txt.gz'),
    ('D09', 'GSE54282-GPL17047_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54282/matrix/GSE54282-GPL17047_series_matrix.txt.gz'),
    ('D12', 'GSE99039_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99039/matrix/GSE99039_series_matrix.txt.gz'),
    ('D13', 'GSE6613_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE6nnn/GSE6613/matrix/GSE6613_series_matrix.txt.gz'),
    ('D16', 'GSE35069_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE35nnn/GSE35069/matrix/GSE35069_series_matrix.txt.gz'),
    ('D20', 'GSE43364_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43364/matrix/GSE43364_series_matrix.txt.gz'),
    ('D21', 'GSE51922_series_matrix.txt.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE51nnn/GSE51922/matrix/GSE51922_series_matrix.txt.gz'),
    ('GPL570', 'GPL570.annot.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz'),
    ('GPL96', 'GPL96.annot.gz', 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz'),
    ('D27', 'GWAS_PDdementia_Real_2022.zip.gz', 'https://github.com/rreal-ucl/pd_dementia_gwas/raw/main/GWAS_PDdementia_Real_2022.zip.gz'),
    ('D30', 'genes_parkinsons.tsv', 'https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/data/magma/genes_parkinsons.tsv'),
    ('D32', 'tabix_ftp_paths.tsv', 'https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv'),
    ('D36', 'CSF_sphingolipids.xlsx', 'https://zenodo.org/records/5718802/files/CSF_sphingolipids.xlsx?download=1'),
]


def fetch_one(item):
    did, fname, url = item
    dest = os.path.join(DATA_DIR, fname)
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        return {'dataset_id': did, 'filename': fname, 'url': url, 'bytes': os.path.getsize(dest), 'sha256': sha256_file(dest), 'status': 'CACHED'}
    # Fallback URL for D30 if needed
    urls = [url]
    if did == 'D30':
        urls = [
            'https://raw.githubusercontent.com/neurogenomics/MAGMA_Celltyping/master/inst/extdata/genes_parkinsons.tsv',
            'https://raw.githubusercontent.com/NathanSkene/MAGMA_Celltyping/master/inst/extdata/genes_parkinsons.tsv',
            'https://raw.githubusercontent.com/bschilder/MAGMA.Celltyping/master/inst/extdata/genes_parkinsons.tsv',
            'https://zenodo.org/records/5111608/files/genes_parkinsons.tsv?download=1',
            url,
        ]
    if did == 'D27':
        urls = [
            'https://zenodo.org/records/6415175/files/GWAS_PDdementia_Real_2022.zip.gz?download=1',
            url,
        ]
    last_err = ''
    for u in urls:
        try:
            req = urllib.request.Request(u, headers={'User-Agent': UA})
            with urllib.request.urlopen(req, timeout=90) as r, open(dest, 'wb') as out:
                while True:
                    chunk = r.read(131072)
                    if not chunk:
                        break
                    out.write(chunk)
            if os.path.getsize(dest) > 500:
                return {'dataset_id': did, 'filename': fname, 'url': u, 'bytes': os.path.getsize(dest), 'sha256': sha256_file(dest), 'status': 'DOWNLOADED'}
        except Exception as e:
            last_err = str(e)
    return {'dataset_id': did, 'filename': fname, 'url': url, 'bytes': 0, 'sha256': None, 'status': f'FAILED: {last_err}'}


def audit_predecessors():
    csv_path = os.path.join(ENTER_CONJECTURES_REPO, 'results', 'grader', 'study_grades_1232.csv')
    counts = Counter()
    aplus_087g_110 = []
    total = 0
    if os.path.exists(csv_path):
        with open(csv_path, encoding='utf-8') as f:
            for row in csv.DictReader(f):
                total += 1
                sid = row.get('study_id', '')
                suite = row.get('suite', sid[:4])
                tier = row.get('finding_tier', row.get('tier', ''))
                if suite in ('087G', '110D', '110E', '110F', '110G', '110H') and tier == 'A+':
                    counts['ADOPTED'] += 1
                    aplus_087g_110.append(sid)
                elif suite.startswith(('110', '087', '111', '104')):
                    counts['ADAPTED'] += 1
                elif tier in ('A+', 'A'):
                    counts['COMPARATOR'] += 1
                else:
                    counts['NOT_APPLICABLE'] += 1
    return {'total_audited': total, 'disposition_counts': dict(counts), 'n_adopted_aplus': len(aplus_087g_110)}


def main():
    print('=== Stage 0 (113Av0): Predecessor Audit & Parallel Public Data Fetch ===')
    os.makedirs(DATA_DIR, exist_ok=True)
    pred = audit_predecessors()
    print(f"  Predecessor audit: {pred}")

    # Check if D30 exists anywhere in enter-conjectures or plan URLs
    manifest = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(fetch_one, item) for item in DOWNLOADS]
        for f in as_completed(futs):
            res = f.result()
            manifest.append(res)
            print(f"  [{res['status'][:10]:10s}] {res['dataset_id']:10s} {res['filename']} ({res['bytes']/1e6:.2f} MB)")

    manifest.sort(key=lambda x: x['dataset_id'])
    out_dir = os.path.join(RESULTS_DIR, '113Av0')
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, '113Av0_public_data_manifest.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=['dataset_id', 'filename', 'url', 'bytes', 'sha256', 'status'])
        w.writeheader()
        w.writerows(manifest)

    uniq_genes = sorted(set(g for genes in MODULES_48.values() for g in genes))
    save_study_json('113Av0', {
        'study_id': '113Av0',
        'title': 'Governance, 1,232-Study Predecessor Audit, 113A-M48 Module Freeze & Public Data Preflight',
        'predecessor_audit': pred,
        'n_modules': len(MODULES_48),
        'n_unique_module_genes': len(uniq_genes),
        'n_priority_targets': len(PRIORITY_TARGETS_60),
        'n_studies_planned': len(STUDIES_53),
        'n_paradoxes': len(PARADOXES_16),
        'n_hypotheses': 80,
        'public_data_manifest': manifest,
        'n_datasets_ready': sum(1 for m in manifest if m['status'] in ('DOWNLOADED', 'CACHED')),
        'timestamp_utc': utc_now(),
    })
    print(f"Stage 0 complete: {sum(1 for m in manifest if m['status'] in ('DOWNLOADED', 'CACHED'))}/{len(manifest)} datasets ready.")


if __name__ == '__main__':
    main()
