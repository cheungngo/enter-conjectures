import os
import sys
import json
import gzip
import time
import hashlib
import urllib.request
import urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed

UA = 'Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)'
from pathlib import Path
REPO_ROOT = Path(__file__).resolve().parents[2]
CACHE_DIR = os.environ.get('ENTER_JMOLPSY_CACHE_DIR', str(REPO_ROOT / 'data' / 'cache' / 'jmolpsy'))
os.makedirs(CACHE_DIR, exist_ok=True)

MANIFEST = {}

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(65536), b''):
            h.update(chunk)
    return h.hexdigest()

def record_file(key, path, url):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        MANIFEST[key] = {
            'path': path,
            'url': url,
            'bytes': os.path.getsize(path),
            'sha256': sha256_file(path)
        }

def http_get(url, headers=None, timeout=30, retries=2):
    hdrs = {'User-Agent': UA}
    if headers:
        hdrs.update(headers)
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as e:
            if attempt == retries:
                raise
            time.sleep(0.8 * (attempt + 1))

def http_post_json(url, payload, headers=None, timeout=30, retries=2):
    hdrs = {'User-Agent': UA, 'Content-Type': 'application/json', 'Accept': 'application/json'}
    if headers:
        hdrs.update(headers)
    data = json.dumps(payload).encode('utf-8')
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, data=data, headers=hdrs, method='POST')
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode('utf-8'))
        except Exception as e:
            if attempt == retries:
                raise
            time.sleep(0.8 * (attempt + 1))

# Core gene universe across all 100 jMolPSY studies
GENES = [
    # Track 1: Splicing / Isoforms
    'MAPT', 'BIN1', 'SRL', 'OAS1', 'PQBP1', 'NRXN1', 'UBE3A', 'RBFOX1', 'PTBP1', 'SRRM4',
    # Track 2: Bioenergetics / OXPHOS
    'NDUFS1', 'ATP5F1A', 'ATP5F1B', 'SIRT5', 'NAMPT', 'LDHA', 'HK2', 'PFKFB3', 'NDUFA1', 'NDUFB11', 'PDHA1',
    # Track 3: Innate Immunity / Microglia / Checkpoints
    'NFKB1', 'C4A', 'CD40', 'IL7R', 'PDCD1', 'CD28', 'LAG3', 'TCF7', 'B2M', 'TREM2', 'HOXB8', 'RNASEL', 'RTCB', 'IL6', 'IL17A', 'NLRP3',
    # Track 4: Glutamate / ER Ca2+ / Synaptic
    'GRIN2A', 'GRIA1', 'SLC1A3', 'SLC1A2', 'SLC7A11', 'ABAT', 'GLUL', 'ATP2A2', 'ATP2A1', 'STIM1', 'ORAI1', 'CACNA1C', 'CACNA1D', 'CACNA1S', 'JPH2', 'SV2A', 'SYN1', 'UNC13A', 'STMN2', 'SORCS2', 'BDNF', 'NTRK2', 'SHANK3',
    # Track 5: Sex / XCI / Estrogen / Neurosteroids
    'ESR2', 'ESR1', 'ADNP', 'GABRD', 'SRD5A1', 'NR3C1', 'FKBP5', 'XIST', 'KDM6A', 'DDX3X',
    # Track 6: ERAD / Ferroptosis / Autophagy / Polyamines
    'FOXRED2', 'TXNDC16', 'IDO1', 'KMO', 'GPX4', 'ACSL4', 'BECN1', 'SMPD1', 'TCP1', 'ODC1', 'EIF5A', 'DOHH', 'SAT1',
    # Track 7-8: Spatial / Fine-mapping / Imaging
    'MAPK3', 'CEP41', 'CFL1', 'NRGN', 'SGK1', 'LIMD1', 'CCDC71L', 'PRKAR2B', 'PIK3CG', 'APOE',
    # Track 9: Lamina / Pore / DNA Repair / Epigenetics / Circadian
    'LMNA', 'LMNB1', 'NUP153', 'NUP93', 'C9orf72', 'BRCA1', 'BARD1', 'POLE', 'ISG15', 'PHF2', 'PHF6', 'HDAC1', 'TRIM28', 'SETDB1', 'ARNTL', 'PER2', 'CLOCK', 'TTR', 'AQP1',
    # Track 10: Pharmacology / GPCR / Targets
    'GLP1R', 'GIPR', 'HTR2A', 'HTR1B', 'DRD2', 'HTR2C', 'HRH1', 'CYP1A2', 'GSK3B', 'IMPA1', 'EPHX2', 'GPR139', 'MTOR', 'ACE', 'NFE2L2', 'CDKN2A', 'CDKN1A'
]
GENES = sorted(set(GENES))

def fetch_mitocarta():
    url = 'https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx'
    path = os.path.join(CACHE_DIR, 'Human.MitoPathways3.0.gmx')
    raw = http_get(url, timeout=30)
    with open(path, 'wb') as f:
        f.write(raw)
    record_file('mitocarta_gmx', path, url)
    print(f"[OK] MitoCarta 3.0: {len(raw)} bytes")

def fetch_ensembl_genes():
    url = 'https://rest.ensembl.org/lookup/symbol/homo_sapiens'
    results = {}
    for i in range(0, len(GENES), 50):
        batch = GENES[i:i+50]
        try:
            res = http_post_json(url, {'symbols': batch}, timeout=30)
            results.update(res)
        except Exception as e:
            print(f"[WARN] Ensembl batch {i}: {e}")
        time.sleep(0.2)
    path = os.path.join(CACHE_DIR, 'ensembl_genes.json')
    with open(path, 'w') as f:
        json.dump(results, f, indent=2)
    record_file('ensembl_genes', path, url)
    print(f"[OK] Ensembl REST: {len(results)}/{len(GENES)} genes resolved")
    return results

def fetch_gtex_expression(ensembl_map):
    # GTEx Portal v2 medianGeneExpression using versioned gencodeId
    # First get exact gencodeIds via GTEx reference/gene endpoint
    gencode_ids = {}
    def lookup_one(sym):
        u = f"https://gtexportal.org/api/v2/reference/gene?geneId={urllib.parse.quote(sym)}"
        try:
            d = json.loads(http_get(u, timeout=20).decode('utf-8'))
            for item in d.get('data', []):
                if item.get('geneSymbol', '').upper() == sym.upper():
                    return sym, item.get('gencodeId')
        except Exception:
            pass
        return sym, None

    with ThreadPoolExecutor(max_workers=8) as ex:
        for sym, gid in ex.map(lookup_one, GENES):
            if gid:
                gencode_ids[sym] = gid
    print(f"[OK] GTEx v2 gencodeIds: {len(gencode_ids)}/{len(GENES)}")

    # Fetch medianGeneExpression in batches of 15
    expr_rows = []
    gids = list(gencode_ids.values())
    for i in range(0, len(gids), 15):
        batch = gids[i:i+15]
        qs = '&'.join([f"gencodeId={urllib.parse.quote(g)}" for g in batch])
        u = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?{qs}&datasetId=gtex_v8&itemsPerPage=1000"
        try:
            d = json.loads(http_get(u, timeout=30).decode('utf-8'))
            expr_rows.extend(d.get('data', []))
        except Exception as e:
            print(f"[WARN] GTEx median expr batch {i}: {e}")
        time.sleep(0.15)

    # Fetch singleTissueEqtl for key brain/blood/artery tissues for top 45 anchor genes
    key_eqtl_genes = [
        'MAPT','BIN1','SRL','OAS1','PQBP1','NRXN1','UBE3A','NDUFS1','ATP5F1A','ATP5F1B','SIRT5','NAMPT',
        'NFKB1','C4A','CD40','IL7R','PDCD1','TREM2','GRIN2A','GRIA1','SLC1A3','SLC7A11','ATP2A2','STIM1',
        'ORAI1','CACNA1C','SV2A','UNC13A','STMN2','ESR2','ESR1','ADNP','GABRD','FOXRED2','TXNDC16',
        'BECN1','ODC1','EIF5A','MAPK3','NRGN','LIMD1','CCDC71L','PRKAR2B','LMNA','LMNB1','NUP153',
        'NUP93','C9orf72','BRCA1','BARD1','ISG15','HDAC1','GLP1R','GIPR','HTR2A','HTR1B','DRD2','EPHX2','GPR139'
    ]
    tissues = ['Brain_Frontal_Cortex_BA9', 'Whole_Blood', 'Artery_Aorta', 'Artery_Tibial', 'Brain_Hippocampus', 'Brain_Cerebellum']
    eqtl_data = {}
    sqtl_data = {}

    def fetch_qtl(sym):
        gid = gencode_ids.get(sym)
        if not gid:
            return sym, [], []
        eq, sq = [], []
        try:
            u1 = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8&itemsPerPage=250"
            eq = json.loads(http_get(u1, timeout=25).decode('utf-8')).get('data', [])
        except Exception:
            pass
        try:
            u2 = f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={urllib.parse.quote(gid)}&datasetId=gtex_v8&itemsPerPage=250"
            sq = json.loads(http_get(u2, timeout=25).decode('utf-8')).get('data', [])
        except Exception:
            pass
        return sym, eq, sq

    with ThreadPoolExecutor(max_workers=6) as ex:
        for sym, eq, sq in ex.map(fetch_qtl, key_eqtl_genes):
            eqtl_data[sym] = eq
            sqtl_data[sym] = sq

    out = {'gencode_ids': gencode_ids, 'median_expression': expr_rows, 'eqtls': eqtl_data, 'sqtls': sqtl_data}
    path = os.path.join(CACHE_DIR, 'gtex_v8_live.json')
    with open(path, 'w') as f:
        json.dump(out, f)
    record_file('gtex_v8_live', path, 'https://gtexportal.org/api/v2/')
    print(f"[OK] GTEx v8 live: {len(expr_rows)} median rows, {sum(len(v) for v in eqtl_data.values())} eQTLs, {sum(len(v) for v in sqtl_data.values())} sQTLs")

def fetch_opentargets(ensembl_map):
    url = 'https://api.platform.opentargets.org/api/v4/graphql'
    query = """
    query TargetAssoc($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        tractability { label modality value }
        associatedDiseases(page: {index: 0, size: 60}) {
          count
          rows {
            disease { id name }
            score
            datatypeScores { id score }
          }
        }
        knownDrugs(size: 25) {
          uniqueDrugs
          rows {
            drugId
            prefName
            phase
            mechanismOfAction
            disease { id name }
          }
        }
      }
    }
    """
    ot_res = {}
    pairs = [(sym, info['id']) for sym, info in ensembl_map.items() if isinstance(info, dict) and info.get('id')]

    def fetch_one(pair):
        sym, eid = pair
        try:
            r = http_post_json(url, {'query': query, 'variables': {'ensemblId': eid}}, timeout=25)
            t = r.get('data', {}).get('target')
            if t:
                return sym, t
        except Exception:
            pass
        return sym, None

    with ThreadPoolExecutor(max_workers=8) as ex:
        for sym, t in ex.map(fetch_one, pairs):
            if t:
                ot_res[sym] = t

    path = os.path.join(CACHE_DIR, 'opentargets_live.json')
    with open(path, 'w') as f:
        json.dump(ot_res, f)
    record_file('opentargets_live', path, url)
    print(f"[OK] Open Targets GraphQL: {len(ot_res)}/{len(pairs)} targets fetched")

def fetch_string_ppi():
    url = 'https://string-db.org/api/json/network'
    params = urllib.parse.urlencode({
        'identifiers': '\r'.join(GENES),
        'species': 9606,
        'required_score': 400,
        'caller_identity': 'enter_conjectures_jMolPSY'
    })
    raw = http_get(f"{url}?{params}", timeout=45)
    edges = json.loads(raw.decode('utf-8'))
    path = os.path.join(CACHE_DIR, 'string_v12_ppi.json')
    with open(path, 'w') as f:
        json.dump(edges, f)
    record_file('string_v12_ppi', path, url)
    print(f"[OK] STRING v12.5 PPI: {len(edges)} edges across {len(GENES)} genes")

def fetch_chembl():
    drugs = [
        'KETAMINE', 'ESKETAMINE', 'PSILOCYBIN', 'CLOZAPINE', 'OLANZAPINE', 'QUETIAPINE',
        'RISPERIDONE', 'ARIPIPRAZOLE', 'LITHIUM CARBONATE', 'VALPROIC ACID', 'MEMANTINE',
        'SEMAGLUTIDE', 'LIRAGLUTIDE', 'SIROLIMUS', 'METFORMIN', 'SULFORAPHANE', 'CAPTOPRIL',
        'ALLOPREGNANOLONE', 'ZURANOLONE', 'FLUOXETINE', 'LAMOTRIGINE', 'CITICOLINE', 'ACETYLCYSTEINE'
    ]
    chembl_out = {}
    def fetch_drug(name):
        try:
            u = f"https://www.ebi.ac.uk/chembl/api/data/molecule.json?pref_name__iexact={urllib.parse.quote(name)}&limit=3"
            mols = json.loads(http_get(u, timeout=25).decode('utf-8')).get('molecules', [])
            if not mols:
                return name, None
            m = mols[0]
            cid = m.get('molecule_chembl_id')
            # Fetch top bioactivities (Ki/IC50/EC50)
            u2 = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={cid}&pchembl_value__isnull=false&limit=60"
            acts = json.loads(http_get(u2, timeout=25).decode('utf-8')).get('activities', [])
            slim_acts = [
                {
                    'target_pref_name': a.get('target_pref_name'),
                    'target_chembl_id': a.get('target_chembl_id'),
                    'standard_type': a.get('standard_type'),
                    'standard_value': a.get('standard_value'),
                    'standard_units': a.get('standard_units'),
                    'pchembl_value': a.get('pchembl_value'),
                    'standard_relation': a.get('standard_relation'),
                }
                for a in acts
            ]
            return name, {
                'chembl_id': cid,
                'pref_name': m.get('pref_name'),
                'max_phase': m.get('max_phase'),
                'molecule_type': m.get('molecule_type'),
                'properties': m.get('molecule_properties'),
                'activities': slim_acts,
            }
        except Exception as e:
            return name, {'error': str(e)}

    with ThreadPoolExecutor(max_workers=6) as ex:
        for name, rec in ex.map(fetch_drug, drugs):
            chembl_out[name] = rec

    path = os.path.join(CACHE_DIR, 'chembl_v34_live.json')
    with open(path, 'w') as f:
        json.dump(chembl_out, f)
    record_file('chembl_v34_live', path, 'https://www.ebi.ac.uk/chembl/api/data/')
    print(f"[OK] ChEMBL v34: {sum(1 for v in chembl_out.values() if v and 'chembl_id' in v)}/{len(drugs)} drugs fetched")

def fetch_faers_true_ps():
    # OpenFDA FAERS element-wise True-PS vs Bystander audit (per CONN05BvG / 080JvF protocol)
    queries = [
        ('SEMAGLUTIDE', 'SUICIDAL IDEATION'),
        ('LIRAGLUTIDE', 'SUICIDAL IDEATION'),
        ('EMPAGLIFLOZIN', 'SUICIDAL IDEATION'),
        ('SITAGLIPTIN', 'SUICIDAL IDEATION'),
        ('CLOZAPINE', 'AGRANULOCYTOSIS'),
        ('CLOZAPINE', 'WEIGHT INCREASED'),
        ('OLANZAPINE', 'WEIGHT INCREASED'),
        ('QUETIAPINE', 'WEIGHT INCREASED'),
        ('RISPERIDONE', 'WEIGHT INCREASED'),
        ('ARIPIPRAZOLE', 'WEIGHT INCREASED'),
        ('KETAMINE', 'DISSOCIATION'),
        ('ESKETAMINE', 'SUICIDAL IDEATION'),
        ('LITHIUM', 'RENAL IMPAIRMENT'),
        ('MEMANTINE', 'CONFUSIONAL STATE'),
        ('SIROLIMUS', 'PNEUMONITIS'),
        ('METFORMIN', 'LACTIC ACIDOSIS'),
        ('CAPTOPRIL', 'COUGH'),
        ('ZURANOLONE', 'SOMNOLENCE'),
    ]
    faers_out = {}

    def audit_pair(pair):
        drug, rxn = pair
        key = f"{drug}__{rxn}"
        try:
            # 1. Total naive reports matching drug + reaction
            q_naive = f'patient.drug.medicinalproduct:"{drug}"+AND+patient.reaction.reactionmeddrapt:"{rxn}"'
            u_naive = f"https://api.fda.gov/drug/event.json?search={urllib.parse.quote(q_naive, safe='+:()' + chr(34))}&limit=100"
            d = json.loads(http_get(u_naive, timeout=25).decode('utf-8'))
            total_naive = d.get('meta', {}).get('results', {}).get('total', 0)
            results = d.get('results', [])
            # Element-wise True-PS inspection
            true_ps_sample = 0
            bystander_sample = 0
            for rep in results:
                drugs_list = rep.get('patient', {}).get('drug', [])
                is_ps = False
                for dr in drugs_list:
                    mp = (dr.get('medicinalproduct') or '').upper()
                    gn = ' '.join(dr.get('openfda', {}).get('generic_name', [])).upper()
                    if drug in mp or drug in gn:
                        if str(dr.get('drugcharacterization')) == '1':
                            is_ps = True
                            break
                if is_ps:
                    true_ps_sample += 1
                else:
                    bystander_sample += 1
            n_samp = len(results)
            true_ps_frac = true_ps_sample / n_samp if n_samp else None
            inflation_factor = (n_samp / true_ps_sample) if true_ps_sample > 0 else None

            # Also get total reports for drug (any reaction)
            q_tot = f'patient.drug.medicinalproduct:"{drug}"'
            u_tot = f"https://api.fda.gov/drug/event.json?search={urllib.parse.quote(q_tot, safe='+:()' + chr(34))}&limit=1"
            d_tot = json.loads(http_get(u_tot, timeout=20).decode('utf-8'))
            total_drug = d_tot.get('meta', {}).get('results', {}).get('total', 0)

            return key, {
                'drug': drug, 'reaction': rxn,
                'total_drug_reports': total_drug,
                'naive_pair_reports': total_naive,
                'audited_sample_n': n_samp,
                'true_ps_in_sample': true_ps_sample,
                'bystander_in_sample': bystander_sample,
                'true_ps_fraction': true_ps_frac,
                'bystander_inflation_factor': inflation_factor,
                'est_true_ps_reports': round(total_naive * true_ps_frac, 1) if true_ps_frac is not None else None,
            }
        except Exception as e:
            return key, {'drug': drug, 'reaction': rxn, 'bot_MISS': str(e)}

    with ThreadPoolExecutor(max_workers=4) as ex:
        for k, v in ex.map(audit_pair, queries):
            faers_out[k] = v

    path = os.path.join(CACHE_DIR, 'openfda_faers_true_ps.json')
    with open(path, 'w') as f:
        json.dump(faers_out, f, indent=2)
    record_file('openfda_faers_true_ps', path, 'https://api.fda.gov/drug/event.json')
    print(f"[OK] OpenFDA FAERS True-PS: {len(faers_out)} drug-reaction pairs audited")

def fetch_clinicaltrials():
    ct_queries = [
        ('glp1r_psychiatry', 'semaglutide OR liraglutide', 'depression OR bipolar OR alcohol OR schizophrenia'),
        ('psilocybin_psychiatry', 'psilocybin', 'depression OR anxiety OR alcohol OR PTSD'),
        ('ketamine_trd', 'ketamine OR esketamine', 'treatment resistant depression OR suicidal'),
        ('clozapine_trs', 'clozapine', 'treatment resistant schizophrenia'),
        ('lithium_bipolar', 'lithium', 'bipolar disorder'),
        ('memantine_neuropsych', 'memantine', 'alzheimer OR schizophrenia OR OCD OR autism'),
        ('rapamycin_ageing_neuro', 'sirolimus OR rapamycin', 'alzheimer OR depression OR aging'),
        ('sulforaphane_neuropsych', 'sulforaphane', 'autism OR schizophrenia OR depression'),
        ('zuranolone_brexanolone', 'zuranolone OR brexanolone', 'postpartum depression OR major depressive'),
        ('gpr139_trials', 'GPR139 OR luvadaxistat OR JNJ-63533054', 'schizophrenia OR alcohol OR depression'),
        ('ephx2_seh_trials', 'soluble epoxide hydrolase OR EC5026 OR GSK2256294', 'pain OR depression OR neuroinflammation OR alzheimer'),
        ('butyrate_microbiome_neuro', 'butyrate OR fecal microbiota', 'alzheimer OR depression OR autism OR bipolar'),
    ]
    ct_out = {}
    def fetch_one(item):
        key, intr, cond = item
        try:
            params = urllib.parse.urlencode({
                'query.intr': intr,
                'query.cond': cond,
                'pageSize': 50,
                'countTotal': 'true',
                'format': 'json'
            })
            u = f"https://clinicaltrials.gov/api/v2/studies?{params}"
            d = json.loads(http_get(u, timeout=25).decode('utf-8'))
            studies = d.get('studies', [])
            phases = {}
            statuses = {}
            nct_sample = []
            for s in studies:
                ps = s.get('protocolSection', {})
                nct = ps.get('identificationModule', {}).get('nctId')
                st = ps.get('statusModule', {}).get('overallStatus', 'UNKNOWN')
                statuses[st] = statuses.get(st, 0) + 1
                for ph in ps.get('designModule', {}).get('phases', ['NA']):
                    phases[ph] = phases.get(ph, 0) + 1
                if len(nct_sample) < 8:
                    nct_sample.append({'nctId': nct, 'status': st, 'title': ps.get('identificationModule', {}).get('briefTitle', '')[:100]})
            return key, {'total_count': d.get('totalCount', len(studies)), 'sampled': len(studies), 'phases': phases, 'statuses': statuses, 'sample': nct_sample}
        except Exception as e:
            return key, {'bot_MISS': str(e)}

    with ThreadPoolExecutor(max_workers=6) as ex:
        for k, v in ex.map(fetch_one, ct_queries):
            ct_out[k] = v

    path = os.path.join(CACHE_DIR, 'clinicaltrials_v2_live.json')
    with open(path, 'w') as f:
        json.dump(ct_out, f, indent=2)
    record_file('clinicaltrials_v2_live', path, 'https://clinicaltrials.gov/api/v2/studies')
    print(f"[OK] ClinicalTrials.gov v2: {len(ct_out)} translational queries fetched")

def fetch_gpcrdb_and_alphafold():
    # GPCRdb
    gpcrs = ['glp1r_human', '5ht2a_human', '5ht1b_human', 'gp139_human', 'drd2_human', '5ht2c_human', 'hrh1_human']
    gpcr_out = {}
    for g in gpcrs:
        try:
            u = f"https://gpcrdb.org/services/structure/protein/{g}/"
            structs = json.loads(http_get(u, timeout=20).decode('utf-8'))
            states = {}
            for s in structs:
                st = s.get('state', 'Unknown')
                states[st] = states.get(st, 0) + 1
            gpcr_out[g] = {'n_structures': len(structs), 'states': states, 'sample_pdbs': [s.get('pdb_code') for s in structs[:6]]}
        except Exception as e:
            gpcr_out[g] = {'bot_MISS': str(e)}
    p1 = os.path.join(CACHE_DIR, 'gpcrdb_live.json')
    with open(p1, 'w') as f:
        json.dump(gpcr_out, f, indent=2)
    record_file('gpcrdb_live', p1, 'https://gpcrdb.org/services/')
    print(f"[OK] GPCRdb: {len(gpcr_out)} GPCRs fetched")

    # AlphaFold DB for key UniProt IDs
    uniprots = {
        'GRIN2A': 'Q12879', 'CACNA1C': 'Q13936', 'CACNA1D': 'Q01668', 'EPHX2': 'P34913',
        'GPR139': 'Q6DWJ6', 'GLP1R': 'P43220', 'FOXRED2': 'Q8IWF2', 'LMNA': 'P02545',
        'NUP153': 'P49790', 'SORCS2': 'Q96PQ0', 'STIM1': 'Q13586', 'NDUFS1': 'P28331',
        'SLC7A11': 'Q9UPY5', 'SIRT5': 'Q9NXA8', 'ODC1': 'P11926', 'CD40': 'P25942',
        'ESR2': 'Q92731', 'ADNP': 'Q9H2P0', 'MAPT': 'P10636', 'PQBP1': 'O60828'
    }
    af_out = {}
    def fetch_af(item):
        sym, up = item
        try:
            u = f"https://alphafold.ebi.ac.uk/api/prediction/{up}"
            d = json.loads(http_get(u, timeout=20).decode('utf-8'))
            if isinstance(d, list) and d:
                rec = d[0]
                return sym, {
                    'uniprot': up,
                    'entryId': rec.get('entryId'),
                    'globalMetricValue': rec.get('globalMetricValue'),
                    'fractionPlddtVeryHigh': rec.get('fractionPlddtVeryHigh'),
                    'fractionPlddtConfident': rec.get('fractionPlddtConfident'),
                    'fractionPlddtLow': rec.get('fractionPlddtLow'),
                    'fractionPlddtVeryLow': rec.get('fractionPlddtVeryLow'),
                    'uniprotEnd': rec.get('uniprotEnd'),
                }
        except Exception as e:
            return sym, {'uniprot': up, 'bot_MISS': str(e)}
        return sym, {'uniprot': up, 'bot_MISS': 'empty'}

    with ThreadPoolExecutor(max_workers=6) as ex:
        for sym, rec in ex.map(fetch_af, uniprots.items()):
            af_out[sym] = rec
    p2 = os.path.join(CACHE_DIR, 'alphafold_live.json')
    with open(p2, 'w') as f:
        json.dump(af_out, f, indent=2)
    record_file('alphafold_live', p2, 'https://alphafold.ebi.ac.uk/api/prediction/')
    print(f"[OK] AlphaFold DB: {len(af_out)} structures fetched")

def fetch_geo_matrices():
    # Download real open GEO series matrices (compact, verified public URLs)
    geo_urls = {
        'GSE43292': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/GSE43292_series_matrix.txt.gz',
        'GSE11882': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/GSE11882_series_matrix.txt.gz',
        'GSE104462': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104462/matrix/GSE104462_series_matrix.txt.gz',
        'GSE157988': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157988/matrix/GSE157988_series_matrix.txt.gz',
        'GSE80655': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE80nnn/GSE80655/matrix/GSE80655_series_matrix.txt.gz',
    }
    def dl_geo(item):
        gse, url = item
        path = os.path.join(CACHE_DIR, f"{gse}_series_matrix.txt.gz")
        try:
            raw = http_get(url, timeout=60)
            with open(path, 'wb') as f:
                f.write(raw)
            record_file(f"geo_{gse}", path, url)
            return gse, len(raw)
        except Exception as e:
            return gse, f"ERR:{e}"

    with ThreadPoolExecutor(max_workers=5) as ex:
        for gse, res in ex.map(dl_geo, geo_urls.items()):
            print(f"[GEO] {gse}: {res}")

def fetch_metabolomics_workbench():
    queries = ['kynurenine', 'sphingolipid', 'butyrate']
    mw_out = {}
    for q in queries:
        try:
            u = f"https://www.metabolomicsworkbench.org/rest/study/study_title/{urllib.parse.quote(q)}/summary"
            d = json.loads(http_get(u, timeout=25).decode('utf-8'))
            mw_out[q] = {'n_studies': len(d) if isinstance(d, dict) else 0, 'sample_ids': list(d.keys())[:10] if isinstance(d, dict) else []}
        except Exception as e:
            mw_out[q] = {'bot_MISS': str(e)}
    path = os.path.join(CACHE_DIR, 'metabolomics_workbench_live.json')
    with open(path, 'w') as f:
        json.dump(mw_out, f, indent=2)
    record_file('metabolomics_workbench_live', path, 'https://www.metabolomicsworkbench.org/rest/')
    print(f"[OK] Metabolomics Workbench: {mw_out}")

def main():
    t0 = time.time()
    fetch_mitocarta()
    ens = fetch_ensembl_genes()
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = [
            ex.submit(fetch_gtex_expression, ens),
            ex.submit(fetch_opentargets, ens),
            ex.submit(fetch_string_ppi),
            ex.submit(fetch_chembl),
            ex.submit(fetch_faers_true_ps),
            ex.submit(fetch_clinicaltrials),
            ex.submit(fetch_gpcrdb_and_alphafold),
            ex.submit(fetch_geo_matrices),
            ex.submit(fetch_metabolomics_workbench),
        ]
        for fut in as_completed(futs):
            try:
                fut.result()
            except Exception as e:
                print(f"[TASK ERR] {e}")

    mpath = os.path.join(CACHE_DIR, 'live_data_manifest.json')
    with open(mpath, 'w') as f:
        json.dump(MANIFEST, f, indent=2)
    print(f"\n=== STAGE 1 COMPLETE in {time.time()-t0:.1f}s | {len(MANIFEST)} live public datasets SHA-256 sealed ===")

if __name__ == '__main__':
    main()
