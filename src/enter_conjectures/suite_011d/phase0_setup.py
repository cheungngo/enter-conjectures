import tempfile
#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 011D v1.0.0
Phase 0: 011Dv0 — Public Dataset Registry, Frozen 48-Module Lock,
Negative-Control Panels, and Compact Core Reference Downloads.
"""
import os, sys, json, csv, gzip, zipfile, hashlib, time, re, urllib.request, subprocess
from pathlib import Path
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor

# Wire enter-genomics packages
ENTER_BASE = Path(os.environ.get('ENTER_GENOMICS_ROOT', str(Path(tempfile.gettempdir()) / 'enter-genomics'))) / 'packages'
for pkg in sorted(ENTER_BASE.iterdir()):
    src = pkg / 'src'
    sys.path.insert(0, str(src if src.is_dir() else pkg))

import numpy as np
import pandas as pd
import networkx as nx
import enter_core
import enter_coloc
import enter_ldsc
import enter_cell
import enter_spatial
import enter_twas
import enter_mr
import enter_magma
import cgr_enter

UA = 'Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)'
WORK = Path(os.environ.get('EC2026_011D_WORK_DIR', str(Path(tempfile.gettempdir()) / 'ec2026_011d_work')))
DATA = WORK / 'data'
RES = WORK / 'results' / '011D'
for d in [DATA, RES, RES / '011Dv0', RES / 'figures', RES / 'atlas', RES / 'audits', RES / 'manifests']:
    d.mkdir(parents=True, exist_ok=True)

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()

def download(url: str, dest: Path, timeout: int = 120) -> dict:
    if dest.exists() and dest.stat().st_size > 100:
        return {'path': str(dest), 'bytes': dest.stat().st_size, 'sha256': sha256_file(dest), 'status': 'CACHED'}
    cmd = ['curl', '-4', '-fSL', '--retry', '3', '--max-time', str(timeout), '-A', UA, '-o', str(dest), url]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0 or not dest.exists() or dest.stat().st_size == 0:
        if dest.exists():
            dest.unlink()
        return {'path': str(dest), 'bytes': 0, 'sha256': None, 'status': f'FAILED:{r.returncode}:{r.stderr[:120]}'}
    # Verify not HTML error page if expecting data
    with open(dest, 'rb') as f:
        head = f.read(200)
    if dest.suffix not in ('.html', '.htm') and b'<!DOCTYPE html' in head[:100].lower():
        dest.unlink()
        return {'path': str(dest), 'bytes': 0, 'sha256': None, 'status': 'FAILED:HTML_ERROR_PAGE'}
    return {'path': str(dest), 'bytes': dest.stat().st_size, 'sha256': sha256_file(dest), 'status': 'OK'}

# 1. Load exact frozen 24 modules from 011C (zero label drift!)
with open(WORK / '011Cv0_FROZEN_MODULES.json') as f:
    m011c = json.load(f)['modules']

# Verify R01 vs R03 correction required by 011Dv0
if m011c['R01']['name'] != 'Astrocyte Glutamate Uptake':
    raise RuntimeError(f"Unexpected R01: {m011c['R01']['name']}")
if m011c['R03']['name'] != 'Complement-Associated Transcription':
    raise RuntimeError(f"Unexpected R03: {m011c['R03']['name']}")
print(f"[011Dv0] Verified 011C label lock: R01='{m011c['R01']['name']}' ({len(m011c['R01']['genes'])} genes), R03='{m011c['R03']['name']}' ({len(m011c['R03']['genes'])} genes)")

# 2. Define Layer B: 24 new BERM extension modules (D01-D06, E01-E06, G01-G06, M01-M06)
# Derived from public GO/Reactome/MitoCarta biological anchors & frozen before ASD outcome testing
LAYER_B = {
    'D01': {'name': 'Radial Glial Development', 'family': 'Build_BERM', 'berm_axis': 'B', 'genes': ['PAX6','HES1','HES5','SOX2','NES','VIM','FABP7','SLC1A3','PROM1','HOPX','TNC','PTPRZ1','FAM107A','LIFR','MOXD1','GLI3','EMX2','LHX2','NOTCH1','SOX9']},
    'D02': {'name': 'Cortical Neuronal Migration', 'family': 'Build_BERM', 'berm_axis': 'B', 'genes': ['DCX','RELN','DAB1','PAFAH1B1','NDEL1','NDE1','CDK5','CDK5R1','TUBA1A','TUBB2B','TUBB3','FLNA','ARX','ROBO1','ROBO2','SLIT1','SLIT2','CXCR4','CXCL12','LRP8']},
    'D03': {'name': 'Upper-Layer Cortical Development', 'family': 'Build_BERM', 'berm_axis': 'B', 'genes': ['CUX1','CUX2','SATB2','POU3F2','POU3F3','RORB','LAMP5','LINC00507','RASGRF2','CARTPT','CALB1','MFGE8','PRSS12','NEFH','ENC1','MEF2C','LMO4','LHX2','BHLHE22','PLXND1']},
    'D04': {'name': 'Deep-Layer Cortical Development', 'family': 'Build_BERM', 'berm_axis': 'B', 'genes': ['TBR1','BCL11B','FEZF2','SOX5','FOXP2','TLE4','NR4A2','CRYM','PCP4','SEMA3E','CRIM1','SULF2','OPRK1','HS3ST4','NFIB','NFIA','ETV1','LDB2','SYT6','ZFPM2']},
    'D05': {'name': 'Interneuron Developmental Lineage', 'family': 'Build_BERM', 'berm_axis': 'B', 'genes': ['DLX1','DLX2','DLX5','DLX6','LHX6','NKX2-1','ARX','SOX6','MAF','MAFB','PROX1','NR2F2','SP8','SP9','GAD1','GAD2','SLC32A1','ERBB4','ZEB2','SATB1']},
    'D06': {'name': 'Activity-Dependent Maturation', 'family': 'Refine_BERM', 'berm_axis': 'R', 'genes': ['ARC','EGR1','EGR2','EGR3','NPAS4','FOS','FOSB','JUNB','NR4A1','NR4A3','BDNF','HOMER1','NPTX2','IGF1','GADD45B','DUSP1','DUSP5','DUSP6','BTG2','IER2']},
    'E01': {'name': 'NAD Salvage', 'family': 'Energize_BERM', 'berm_axis': 'E', 'genes': ['NAMPT','NMNAT1','NMNAT2','NMNAT3','NAPRT','NADSYN1','NMRK1','NMRK2','QPRT','IDO1','KYNU','HAAO','CD38','BST1','SARM1','PARP1','PARP2','SIRT1','SIRT3','SIRT5']},
    'E02': {'name': 'Mitochondrial Redox Maintenance', 'family': 'Energize_BERM', 'berm_axis': 'E', 'genes': ['SIRT3','IDH2','SOD2','PRDX3','PRDX5','TXN2','TXNRD2','GPX1','GPX4','GLRX2','GSR','GCLC','GCLM','NNT','ME2','ME3','G6PD','CAT','NQO1','HMOX1']},
    'E03': {'name': 'Mitochondrial Dynamics', 'family': 'Energize_BERM', 'berm_axis': 'E', 'genes': ['OPA1','MFN1','MFN2','DNM1L','FIS1','MFF','MIEF1','MIEF2','GDAP1','OMA1','YME1L1','PARL','RHOT1','RHOT2','TRAK1','TRAK2','SLC25A46','MSTO1','MARCHF5','MTFP1']},
    'E04': {'name': 'Mitochondrial Quality Control', 'family': 'Energize_BERM', 'berm_axis': 'E', 'genes': ['PINK1','PRKN','BNIP3','BNIP3L','FUNDC1','OPTN','CALCOCO2','SQSTM1','TAX1BP1','TBK1','ULK1','ATG5','ATG7','MAP1LC3B','LONP1','CLPP','HSPA9','HSPD1','HSPE1','TRAP1']},
    'E05': {'name': 'Integrated Stress Response', 'family': 'Maintain_BERM', 'berm_axis': 'M', 'genes': ['EIF2AK3','EIF2AK1','EIF2AK2','EIF2AK4','ATF4','DDIT3','PPP1R15A','PPP1R15B','EIF2S1','TRIB3','ASNS','CHAC1','SESN2','GDF15','FGF21','PSAT1','PHGDH','SHMT2','MTHFD2','XBP1']},
    'E06': {'name': 'Proteostasis and Chaperones', 'family': 'Maintain_BERM', 'berm_axis': 'M', 'genes': ['HSPA8','HSP90AA1','HSP90AB1','HSPA1A','HSPA1B','HSPA5','HSPB1','CCT2','CCT3','CCT4','CCT5','CCT6A','CCT7','CCT8','TCP1','STIP1','BAG3','DNAJB1','DNAJA1','HSF1']},
    'G01': {'name': 'Astrocytic Glutamate Uptake', 'family': 'Refine_BERM', 'berm_axis': 'R', 'genes': ['SLC1A2','SLC1A3','SLC1A4','ATP1A2','ATP1B2','KCNJ10','AQP4','ALDH1L1','GFAP','S100B','GJA1','GJB6','SLC4A4','CA2','MLC1','HEPACAM','SOX9','FGFR3','BMPR1B','AGT']},
    'G02': {'name': 'Glutamine Export and Recycling', 'family': 'Refine_BERM', 'berm_axis': 'R', 'genes': ['GLUL','SLC38A3','SLC38A5','SLC7A11','SLC3A2','GLUD1','GOT1','GOT2','GPT2','BCAT1','BCAT2','PC','PYGB','ALDOC','PFKFB3','LDHA','SLC16A1','SLC16A3','GCLM','GSS']},
    'G03': {'name': 'Neuronal Glutamine Utilization', 'family': 'Refine_BERM', 'berm_axis': 'R', 'genes': ['GLS','GLS2','SLC38A1','SLC38A2','SLC38A7','SLC17A7','SLC17A6','SLC1A1','SLC1A6','SLC25A12','SLC25A13','SLC25A22','GOT1','GOT2','MDH1','MDH2','GAD1','GAD2','ABAT','ALDH5A1']},
    'G04': {'name': 'Chloride Homeostasis', 'family': 'Refine_BERM', 'berm_axis': 'R', 'genes': ['SLC12A5','SLC12A2','SLC12A4','SLC12A6','SLC12A7','WNK1','WNK2','WNK3','OXSR1','STK39','CLCN2','CLCN3','CLCN4','CLCN5','GABRA1','GABRA2','GABRA5','GABRB2','GABRB3','GABRG2']},
    'G05': {'name': 'PV Interneuron Maturation', 'family': 'Refine_BERM', 'berm_axis': 'R', 'genes': ['PVALB','GAD1','GAD2','KCNC1','KCNC2','SCN1A','SCN8A','SYT2','CPLX1','TAC1','ERBB4','NRG1','PPARGC1A','ESRRG','COX6A2','NEFH','BCAN','NCAN','ACAN','HAPLN1']},
    'G06': {'name': 'Synaptic Plasticity and LTP', 'family': 'Refine_BERM', 'berm_axis': 'R', 'genes': ['CAMK2A','CAMK2B','GRIN2A','GRIN2B','GRIA1','GRIA2','CREB1','PRKCA','PRKCG','PRKACB','MAPK1','MAPK3','PPP1CA','PPP3CA','DLG4','SHANK3','SYNGAP1','ARC','BDNF','NTRK2']},
    'M01': {'name': 'Homeostatic Microglia', 'family': 'Maintain_BERM', 'berm_axis': 'M', 'genes': ['P2RY12','TMEM119','CX3CR1','CSF1R','GPR34','SALL1','HEXB','OLFML3','TGFBR1','MERTK','PROS1','SIGLEC10','C1QA','AIF1','ITGAM','SPI1','IRF8','RUNX1','TREM2','TYROBP']},
    'M02': {'name': 'Complement and Immune Surveillance', 'family': 'Maintain_BERM', 'berm_axis': 'M', 'genes': ['C1QA','C1QB','C1QC','C1R','C1S','C2','C3','C4A','C4B','C5','CFH','CFI','CR1','ITGAM','ITGB2','CD47','SIRPA','CD55','CD59','SERPING1']},
    'M03': {'name': 'Oligodendrocyte Precursor Maturation', 'family': 'Maintain_BERM', 'berm_axis': 'M', 'genes': ['PDGFRA','CSPG4','OLIG1','OLIG2','SOX10','NKX2-2','GPR17','BCAN','VCAN','LHFPL3','PCDH15','PTPRZ1','MYT1','ASCL1','HES5','CNP','ENPP6','BCAS1','TCF7L2','MYRF']},
    'M04': {'name': 'Myelin Maintenance', 'family': 'Maintain_BERM', 'berm_axis': 'M', 'genes': ['MBP','PLP1','MOG','MAG','MOBP','CLDN11','CNP','ERMN','OPALIN','MAL','UGT8','FA2H','GAL3ST1','ASPA','TF','CAR2','PLLP','GJC2','TUBB4A','TRIM59']},
    'M05': {'name': 'Neurovascular Maintenance', 'family': 'Maintain_BERM', 'berm_axis': 'M', 'genes': ['CLDN5','TJP1','OCLN','PECAM1','CDH5','FLT1','KDR','TIE1','TEK','ERG','VWF','ABCB1','ABCG2','SLC2A1','MFSD2A','PDGFRB','RGS5','ACTA2','NOTCH3','COL4A1']},
    'M06': {'name': 'Synaptic Adhesion and Extracellular Organization', 'family': 'Maintain_BERM', 'berm_axis': 'M', 'genes': ['NRXN1','NRXN2','NRXN3','NLGN1','NLGN2','NLGN3','NLGN4X','SHANK1','SHANK2','SHANK3','CNTNAP2','CNTN4','CNTN6','CADM1','CADM2','LRRTM1','LRRTM2','PTPRD','PTPRS','IL1RAPL1']},
}

# Assign BERM axes to original 24 modules for competing-model comparison (011DvE)
BERM_MAP_011C = {
    'B01': 'E', 'B02': 'E', 'B03': 'E', 'B04': 'B', 'B05': 'B', 'B06': 'B',
    'R01': 'R', 'R02': 'R', 'R03': 'M', 'R04': 'M', 'R05': 'R', 'R06': 'M',
    'S01': 'R', 'S02': 'R', 'S03': 'R', 'S04': 'R', 'S05': 'R', 'S06': 'B',
    'C01': 'M', 'C02': 'E', 'C03': 'E', 'C04': 'M', 'C05': 'R', 'C06': 'M',
}

ALL_48_MODULES = {}
for k, v in m011c.items():
    ALL_48_MODULES[k] = {
        'layer': 'A_011C_FROZEN',
        'name': v['name'],
        'family_011c': v['family'],
        'berm_axis': BERM_MAP_011C[k],
        'genes': list(v['genes']),
    }
for k, v in LAYER_B.items():
    ALL_48_MODULES[k] = {
        'layer': 'B_011D_EXTENSION',
        'name': v['name'],
        'family_011c': v['family'],
        'berm_axis': v['berm_axis'],
        'genes': list(v['genes']),
    }

unique_011c = sorted({g for k, v in ALL_48_MODULES.items() if v['layer'] == 'A_011C_FROZEN' for g in v['genes']})
unique_all = sorted({g for v in ALL_48_MODULES.values() for g in v['genes']})
print(f"[011Dv0] Frozen 48 modules: 24 Layer A ({len(unique_011c)} unique genes) + 24 Layer B -> {len(unique_all)} total unique genes")

# Write GMT and crosswalk
with open(RES / '011Dv0' / '011D_MODULE_LOCK.gmt', 'w') as f:
    for mid, m in ALL_48_MODULES.items():
        f.write(f"{mid}\t{m['name']}|{m['layer']}|BERM:{m['berm_axis']}\t" + '\t'.join(m['genes']) + '\n')

crosswalk_rows = []
for mid, m in ALL_48_MODULES.items():
    gset = set(m['genes'])
    overlaps = []
    for mid2, m2 in ALL_48_MODULES.items():
        if mid2 != mid:
            ov = len(gset & set(m2['genes']))
            if ov > 0:
                overlaps.append(f"{mid2}:{ov}")
    crosswalk_rows.append({
        'module_id': mid, 'name': m['name'], 'layer': m['layer'],
        'family_011c': m['family_011c'], 'berm_axis': m['berm_axis'],
        'n_genes': len(m['genes']), 'overlap_summary': ';'.join(overlaps[:8])
    })
pd.DataFrame(crosswalk_rows).to_csv(RES / '011Dv0' / '011D_MODULE_CROSSWALK.tsv', sep='\t', index=False)

with open(RES / '011Dv0' / '011D_FROZEN_48_MODULES.json', 'w') as f:
    json.dump({'n_modules': 48, 'n_unique_011c_genes': len(unique_011c), 'n_unique_all_genes': len(unique_all), 'modules': ALL_48_MODULES}, f, indent=2)

# 3. Inspect CGR v2 anchors from cgr_enter and cgr-v2.grok.me
cgr_anchors_info = {'cgr_enter_version': getattr(cgr_enter, '__version__', '?')}
pillar_map = getattr(cgr_enter, 'CGR_V2_PILLAR_MAP', {})
cgr_anchors_info['cgr_enter_pillar_keys'] = list(pillar_map.keys()) if isinstance(pillar_map, dict) else []
# Check cgr-v2.grok.me JS bundle for anchor genes
cgr_js_path = DATA / 'cgr_v2_index.js'
dl_cgr = download('https://cgr-v2.grok.me/assets/index-C2mj_4-j.js', cgr_js_path, timeout=30)
cgr_extracted_genes = []
if dl_cgr['status'] in ('OK', 'CACHED'):
    js_txt = cgr_js_path.read_text(errors='ignore')
    # Look for gene arrays or known CGR anchor symbols in JS
    cgr_anchors_info['js_bytes'] = len(js_txt)
    # Match gene symbols mentioned in structured objects like gene:"SLC1A2" or symbol:"GRIN2A"
    found = sorted(set(re.findall(r'(?:gene|symbol|anchor)["\']?\s*:\s*["\']([A-Z0-9-]{2,12})["\']', js_txt)))
    cgr_extracted_genes = [g for g in found if g in set(unique_all) or re.match(r'^[A-Z][A-Z0-9-]{1,10}$', g)]
    cgr_anchors_info['js_extracted_symbols_n'] = len(cgr_extracted_genes)
    cgr_anchors_info['js_extracted_sample'] = cgr_extracted_genes[:25]
print("[011Dv0] CGR anchor check:", cgr_anchors_info)

# 4. Download core compact public datasets in parallel
DOWNLOAD_JOBS = [
    ('DS02_Velmeshev_meta', 'https://cells.ucsc.edu/autism/meta.tsv', DATA / 'DS02_velmeshev_meta.tsv'),
    ('DS05_Wamsley_DEG', 'https://zenodo.org/records/10516524/files/Data_S1_CELLTYPE-SPECIFIC_RAW_DEG.xlsx?download=1', DATA / 'DS05_wamsley_deg.xlsx'),
    ('DS07_BrainSpan', 'https://www.brainspan.org/api/v2/well_known_file_download/267666525', DATA / 'DS07_brainspan.zip'),
    ('DS09_DevImmune_H5AD', 'https://zenodo.org/records/21375950/files/Immunecells_15072026.h5ad?download=1', DATA / 'DS09_dev_immune.h5ad'),
    ('DS14_GSE28521', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28521/matrix/GSE28521_series_matrix.txt.gz', DATA / 'DS14_GSE28521.txt.gz'),
    ('DS17_GSE53162_DNAm', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53162/matrix/GSE53162_series_matrix.txt.gz', DATA / 'DS17_GSE53162.txt.gz'),
    ('DS18_GSE53924_DNAm', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53924/matrix/GSE53924_series_matrix.txt.gz', DATA / 'DS18_GSE53924.txt.gz'),
    ('DS19_GSE38608_DNAm', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE38nnn/GSE38608/matrix/GSE38608_series_matrix.txt.gz', DATA / 'DS19_GSE38608.txt.gz'),
    ('DS20_GSE53987_CrossDx', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz', DATA / 'DS20_GSE53987.txt.gz'),
    ('DS27_LDSC_EUR', 'https://zenodo.org/records/7768714/files/1000G_Phase3_ldscores.tgz?download=1', DATA / 'DS27_1000G_ldscores.tgz'),
    ('DS27_LDSC_Weights', 'https://zenodo.org/records/7768714/files/1000G_Phase3_weights_hm3_no_MHC.tgz?download=1', DATA / 'DS27_1000G_weights.tgz'),
    ('DS37_RareVarSets', 'https://zenodo.org/records/21922243/files/gene_sets.zip?download=1', DATA / 'DS37_gene_sets.zip'),
    ('DS38_MitoCarta3', 'https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx', DATA / 'DS38_MitoPathways3.0.gmx'),
    ('DS40_HPA_Subcell', 'https://www.proteinatlas.org/download/tsv/subcellular_location.tsv.zip', DATA / 'DS40_hpa_subcell.tsv.zip'),
    ('DS45_GSE18123_570', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE18nnn/GSE18123/matrix/GSE18123-GPL570_series_matrix.txt.gz', DATA / 'DS45_GSE18123_GPL570.txt.gz'),
    ('DS45_GSE18123_6244', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE18nnn/GSE18123/matrix/GSE18123-GPL6244_series_matrix.txt.gz', DATA / 'DS45_GSE18123_GPL6244.txt.gz'),
    ('DS46_GSE42133', 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42133/matrix/GSE42133_series_matrix.txt.gz', DATA / 'DS46_GSE42133.txt.gz'),
]

def run_dl(job):
    ds_id, url, dest = job
    t0 = time.time()
    res = download(url, dest, timeout=180)
    res['dataset_id'] = ds_id
    res['url'] = url
    res['elapsed_s'] = round(time.time() - t0, 2)
    return res

with ThreadPoolExecutor(max_workers=6) as ex:
    dl_results = list(ex.map(run_dl, DOWNLOAD_JOBS))

for r in dl_results:
    print(f"  {r['dataset_id']:22s} | {r['status']:10s} | {r['bytes']/1e6:7.2f} MB | {r['elapsed_s']:5.1f}s")

with open(RES / '011Dv0' / '011D_DATASET_ACCESS_AUDIT.json', 'w') as f:
    json.dump({'timestamp_utc': datetime.now(timezone.utc).isoformat(), 'cgr_check': cgr_anchors_info, 'downloads': dl_results}, f, indent=2)
print("[011Dv0] Phase 0 core downloads complete.")
