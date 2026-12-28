#!/usr/bin/env python3
"""Stage 1 Wave 4: Live Open-Access Public Data Acquisition & SHA-256 Sealing for ECW4_001-ECW4_100 (jMolPSY301-jMolPSY400)."""
import hashlib
import json
import os
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
W3_DIR = os.environ.get("ENTER_JMOLPSY_W3_DATA", "data/cache/jmolpsy_w3")
W4_DIR = os.environ.get("ENTER_JMOLPSY_W4_DATA", "data/cache/jmolpsy_w4")
os.makedirs(W4_DIR, exist_ok=True)


def http_json(url, method="GET", payload=None, timeout=25, retries=3):
    headers = {"User-Agent": UA, "Accept": "application/json"}
    data = None
    if payload is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(payload).encode("utf-8")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers, method=method)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            if attempt == retries - 1:
                return {"__error__": str(e)}
            time.sleep(0.5 * (attempt + 1))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


with open(f"{W3_DIR}/ensembl_w3_genes.json") as f:
    w3_ens = json.load(f)
with open(f"{W3_DIR}/opentargets_w3_live.json") as f:
    w3_ot = json.load(f)

CURATED_W4_GENES = sorted(set([
    # Track 1: Protein Stability, DMS & Allosteric Pockets
    "SYNGAP1", "SHANK3", "DLG4", "CDK5", "GSK3B", "MAPT", "SNCA", "FUS", "SCN2A", "GRIN2A",
    "GRIN2B", "SETD1A", "DYRK1A", "CLK1", "TAOK2", "TARDBP", "SYN1", "TRIO", "CUL1", "XPO7", "SP4",
    # Track 2: Ion Channels & SLC Transporters
    "SLC6A4", "SLC6A3", "SLC6A2", "SLC1A2", "SLC1A3", "KCNQ2", "KCNQ3", "KCNB1", "KCND2",
    "GABRA1", "GABRA2", "GABRA5", "GABRB3", "GABRG2", "GABRD", "CACNA1C", "CACNA1I",
    "HCN1", "HCN2", "HCN4", "SLC7A5", "SLC16A1", "SLC2A1", "TRPV1", "TRPM2", "TRPC4", "TRPA1", "KCNH2",
    # Track 3: Somatic Mosaicism, CHIP & Retrotransposons
    "DNMT3A", "TET2", "ASXL1", "JAK2", "IL1B", "NLRP3", "MTOR", "PIK3CA", "AKT3", "DEPDC5",
    "TSC1", "TSC2", "RBFOX1", "CNTNAP2", "NRXN1", "DLG2", "ZNF91", "ZNF93", "TRIM28", "SETDB1",
    "MORC2", "TASOR", "MPHOSPH8", "LSAMP", "CSMD1", "PTPRD", "CADM2", "BRAF", "MAP2K1", "MAPK1",
    "PTPN11", "CHRNA7", "SMN1", "PMS2",
    # Track 4: Epitranscriptomics, APA & Ribosome Stalling
    "METTL3", "METTL14", "WTAP", "FTO", "ALKBH5", "YTHDF1", "YTHDF2", "YTHDF3", "YTHDC2",
    "IRX3", "IRX5", "RPGRIP1L", "RBFOX2", "FMR1", "PTBP1", "KHDRBS1", "CYFIP1", "NSUN2",
    "NSUN6", "ALYREF", "ANG", "TRDMT1", "PUS1", "PUS3", "PUS7", "DKC1", "UPF1", "UPF3B",
    "SMG6", "EIF4A3", "HOMER1", "RIMS1", "SLC8A1",
    # Track 5: Neuro-Oncology & Cancer-Psychiatry Pleiotropy
    "NLGN3", "GRIA2", "GRIA4", "BDNF", "NTRK2", "KCNN4", "IDH1", "IDH2", "KMT2A", "KDM6A",
    "TP53", "PTEN", "PIN1", "CDKN2A", "ATM", "MDM2", "NF1", "MGMT", "MSH2", "MSH6", "MLH1",
    "GRIN1", "LGI1", "DPP6", "GABBR1", "APOE", "COMT", "ABCB1", "SLCO1B1", "ABCG2",
    # Track 6: Nutritional Genomics, Cofactors & Longevity
    "FOXO3", "CETP", "KL", "IGF1R", "SIRT1", "SIRT6", "FADS1", "FADS2", "ELOVL2", "MTHFR",
    "MTR", "MTRR", "BHMT", "PEMT", "CBS", "SLC19A1", "SLC30A8", "SLC39A8", "TFRC", "HFE",
    "SLC40A1", "ATP7A", "ATP7B", "ADORA2A", "CYP2D6", "CYP3A4", "CYP2C19", "CYP1A2",
    "NAMPT", "NMNAT2", "SARM1", "CD38", "PARP1", "AHR", "ADH1B", "ALDH2",
    # Track 7: Myelin, Oligodendrocytes & Perineuronal Nets
    "OLIG2", "SOX10", "MYRF", "NKX2-2", "PDGFRA", "CSPG4", "TCF7L2", "MBP", "PLP1", "MOG",
    "MAG", "CNP", "NCAN", "BCAN", "ACAN", "VCAN", "HAPLN1", "TNR", "MMP9", "ADAMTS4",
    "CNTNAP1", "NFASC", "CNTN1", "ANK3", "SPTBN4", "KCNA1", "KCNA2", "SCN8A", "CHRM1",
    "LINGO1", "UGT8", "FA2H", "GAL3ST1", "PLLP", "SPTLC1", "ELOVL1", "SLC16A7", "BSG", "LDHA", "LDHB",
    # Track 8: Neuroendocrinology & HPA/Thyroid Axis
    "NR3C1", "FKBP5", "CRHR1", "NR3C2", "DIO2", "DIO3", "SLC16A2", "THRA", "THRB", "TSHR",
    "POMC", "CRH", "PRL", "PRLR", "GH1", "CYP11B1", "CYP19A1", "SHBG", "ESR1", "ESR2", "AR",
    "FSHB", "DENND1A", "GATA4", "DRD2", "NPY", "NPY1R", "GAL", "GALR1", "TAC1", "TACR1",
    "HCRTR1", "HCRTR2", "IGF1", "IGFBP3", "GHR", "OXTR", "AVPR1A",
    # Track 9-10: PGS, Pharmacogenomics & Rare-Common Convergence
    "AKAP11", "HERC1", "HLA-B", "HLA-A", "HTR2A", "GRIA3", "CACNA1G", "RB1CC1"
]))
print(f"Total curated Wave-4 genes: {len(CURATED_W4_GENES)}")

# 1. Ensembl batch POST for new Wave-4 genes
missing_ens = [g for g in CURATED_W4_GENES if g not in w3_ens or "id" not in w3_ens.get(g, {})]
print(f"Fetching Ensembl for {len(missing_ens)} new Wave-4 genes...")
w4_ens = dict(w3_ens)
for i in range(0, len(missing_ens), 80):
    batch = missing_ens[i:i+80]
    res = http_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", method="POST", payload={"symbols": batch})
    if isinstance(res, dict) and "__error__" not in res:
        for sym, info in res.items():
            if isinstance(info, dict) and "id" in info:
                w4_ens[sym] = {
                    "id": info["id"], "seq_region_name": info.get("seq_region_name"),
                    "start": info.get("start"), "end": info.get("end"), "biotype": info.get("biotype")
                }
with open(f"{W4_DIR}/ensembl_w4_genes.json", "w") as f:
    json.dump(w4_ens, f, indent=2)
ens_ok = sum(1 for g in CURATED_W4_GENES if g in w4_ens and "id" in w4_ens[g])
print(f"Ensembl W4 resolved: {ens_ok}/{len(CURATED_W4_GENES)}")

# 2. Open Targets GraphQL for new Wave-4 genes
OT_QUERY = """
query targetInfo($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id approvedSymbol
    geneticConstraint { constraintType score oe oeLower oeUpper }
    tractability { label modality value }
    associatedDiseases(page: {index: 0, size: 12}) {
      count
      rows { score disease { id name } }
    }
  }
}
"""
w4_ot = dict(w3_ot)
missing_ot = [g for g in CURATED_W4_GENES if g not in w4_ot and g in w4_ens and "id" in w4_ens[g]]
print(f"Fetching Open Targets for {len(missing_ot)} new Wave-4 genes...")


def fetch_ot(sym):
    eid = w4_ens[sym]["id"]
    res = http_json("https://api.platform.opentargets.org/api/v4/graphql", method="POST",
                    payload={"query": OT_QUERY, "variables": {"ensemblId": eid}}, timeout=25)
    t = (res.get("data") or {}).get("target") if isinstance(res, dict) else None
    if t:
        return sym, t
    return sym, None


with ThreadPoolExecutor(max_workers=10) as ex:
    for sym, t in ex.map(fetch_ot, missing_ot):
        if t:
            w4_ot[sym] = t
with open(f"{W4_DIR}/opentargets_w4_live.json", "w") as f:
    json.dump(w4_ot, f, indent=2)
ot_ok = sum(1 for g in CURATED_W4_GENES if g in w4_ot)
print(f"Open Targets W4 resolved: {ot_ok}/{len(CURATED_W4_GENES)}")

# 3. STRING v12.5 PPI Network across Wave-4 genes
print("Fetching STRING v12.5 PPI edges for Wave-4 genes...")
str_edges = []
batch_size = 150
for i in range(0, len(CURATED_W4_GENES), batch_size):
    chunk = CURATED_W4_GENES[i:i+batch_size]
    q = urllib.parse.urlencode({
        "identifiers": "%0d".join(chunk),
        "species": 9606,
        "required_score": 400,
        "caller_identity": "enter_conjectures_w4"
    })
    res = http_json(f"https://string-db.org/api/json/network?{q}", timeout=35)
    if isinstance(res, list):
        str_edges.extend(res)
# Deduplicate edges
seen = set()
uniq_edges = []
for e in str_edges:
    a, b = e.get("preferredName_A"), e.get("preferredName_B")
    if a and b:
        key = tuple(sorted([a, b]))
        if key not in seen:
            seen.add(key)
            uniq_edges.append(e)
with open(f"{W4_DIR}/string_v12_w4_ppi.json", "w") as f:
    json.dump(uniq_edges, f, indent=2)
print(f"STRING v12.5 W4 unique edges: {len(uniq_edges)}")

# 4. ChEMBL v35 live drug profiles for Wave-4 pharmacology
W4_DRUGS = [
    "PERAMPANEL", "VORASIDENIB", "CLEMASTINE", "RAPAMYCIN", "ACARBOSE", "METFORMIN",
    "LITHIUM", "FLUOXETINE", "RISPERIDONE", "ARIPIPRAZOLE", "CLOZAPINE", "SUVOREXANT",
    "DARIDOREXANT", "ZURANOLONE", "RETIGABINE", "NIMODIPINE", "MEMANTINE", "APREPITANT",
    "CAFFEINE", "TEMOZOLOMIDE"
]
print(f"Fetching ChEMBL for {len(W4_DRUGS)} Wave-4 drugs...")


def fetch_chembl(name):
    url = f"https://www.ebi.ac.uk/chembl/api/data/molecule/search.json?q={urllib.parse.quote(name)}&limit=3"
    res = http_json(url, timeout=25)
    mols = res.get("molecules") if isinstance(res, dict) else None
    if mols:
        m = mols[0]
        props = m.get("molecule_properties") or {}
        return name, {
            "chembl_id": m.get("molecule_chembl_id"),
            "pref_name": m.get("pref_name"),
            "max_phase": m.get("max_phase"),
            "mw_freebase": props.get("mw_freebase"),
            "alogp": props.get("alogp"),
            "psa": props.get("psa"),
            "qed_weighted": props.get("qed_weighted"),
            "ro3_pass": props.get("ro3_pass")
        }
    return name, {"__missing__": True}


chembl_w4 = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    for k, v in ex.map(fetch_chembl, W4_DRUGS):
        chembl_w4[k] = v
with open(f"{W4_DIR}/chembl_w4_live.json", "w") as f:
    json.dump(chembl_w4, f, indent=2)
ch_ok = sum(1 for v in chembl_w4.values() if "chembl_id" in v)
print(f"ChEMBL W4 resolved: {ch_ok}/{len(W4_DRUGS)}")

# 5. AlphaFold DB v4 live structural profiles for Wave-4 targets (UniProt accessions)
W4_AF_UNIPROTS = {
    "SYNGAP1": "Q96PV0", "SHANK3": "Q9BYB0", "SCN2A": "Q99250", "GRIN2A": "Q12879",
    "SLC6A4": "P31645", "SLC1A2": "P43004", "KCNQ2": "O43526", "GABRA1": "P14867",
    "CACNA1C": "Q13936", "HCN1": "O60741", "KCNH2": "Q12809", "TET2": "Q6N021",
    "METTL3": "Q86U44", "FTO": "Q9C0B1", "NLGN3": "Q9NZ94", "IDH1": "O75874",
    "PTEN": "P60484", "FOXO3": "O43524", "NCAN": "O14594", "NR3C1": "P04150"
}
print(f"Fetching AlphaFold DB v4 for {len(W4_AF_UNIPROTS)} Wave-4 targets...")


def fetch_af(item):
    sym, acc = item
    res = http_json(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=20)
    if isinstance(res, list) and res:
        r = res[0]
        return sym, {
            "uniprot": acc, "entryId": r.get("entryId"), "modelCreatedDate": r.get("modelCreatedDate"),
            "globalMetricValue": r.get("globalMetricValue"), "fractionPlddtVeryHigh": r.get("fractionPlddtVeryHigh"),
            "pdbUrl": r.get("pdbUrl")
        }
    return sym, {"uniprot": acc, "__missing__": True}


af_w4 = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    for k, v in ex.map(fetch_af, W4_AF_UNIPROTS.items()):
        af_w4[k] = v
with open(f"{W4_DIR}/alphafold_w4_live.json", "w") as f:
    json.dump(af_w4, f, indent=2)
af_ok = sum(1 for v in af_w4.values() if "entryId" in v)
print(f"AlphaFold DB v4 W4 resolved: {af_ok}/{len(W4_AF_UNIPROTS)}")

# 6. ClinicalTrials.gov v2 live queries for Wave-4 translational tracks
CT_QUERIES = [
    ("glioma_synapse_perampanel", "glioma perampanel OR memantine"),
    ("idh1_vorasidenib", "IDH1 vorasidenib glioma"),
    ("remyelination_clemastine", "remyelination clemastine"),
    ("kcnq2_depression_epilepsy", "KCNQ2 OR Kv7 depression OR epilepsy"),
    ("neurosteroid_zuranolone", "zuranolone depression"),
    ("orexin_insomnia_depression", "orexin antagonist depression OR insomnia"),
    ("longevity_rapamycin_metformin", "rapamycin OR metformin aging cognition"),
    ("thyroid_depression_t3", "liothyronine OR thyroid depression"),
    ("pcos_depression", "polycystic ovary syndrome depression"),
    ("chemobrain_cognition", "chemotherapy cognitive impairment"),
    ("nmda_grin2a_autism", "GRIN2A OR NMDA neurodevelopmental"),
    ("chip_clonal_hematopoiesis", "clonal hematopoiesis cardiovascular OR neurologic")
]
print(f"Fetching ClinicalTrials.gov v2 for {len(CT_QUERIES)} Wave-4 queries...")


def fetch_ct(item):
    key, term = item
    url = f"https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(term)}&pageSize=10&countTotal=true"
    res = http_json(url, timeout=25)
    if isinstance(res, dict) and "studies" in res:
        studies = res.get("studies") or []
        phases = {}
        statuses = {}
        for s in studies:
            ps = (s.get("protocolSection") or {})
            st = (ps.get("statusModule") or {}).get("overallStatus", "UNKNOWN")
            statuses[st] = statuses.get(st, 0) + 1
            for ph in (ps.get("designModule") or {}).get("phases", ["NA"]):
                phases[ph] = phases.get(ph, 0) + 1
        return key, {"totalCount": res.get("totalCount", len(studies)), "sampled": len(studies),
                     "phases": phases, "statuses": statuses}
    return key, {"__missing__": True}


ct_w4 = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_ct, CT_QUERIES):
        ct_w4[k] = v
with open(f"{W4_DIR}/clinicaltrials_w4_live.json", "w") as f:
    json.dump(ct_w4, f, indent=2)
ct_ok = sum(1 for v in ct_w4.values() if "totalCount" in v)
print(f"ClinicalTrials.gov v2 W4 resolved: {ct_ok}/{len(CT_QUERIES)}")

# 7. PGS Catalog REST API live psychiatric polygenic score inventory (Track 9)
PGS_TRAITS = [
    ("schizophrenia", "EFO_0000692"),
    ("bipolar_disorder", "EFO_0000289"),
    ("major_depressive_disorder", "EFO_0003761"),
    ("alzheimers_disease", "MONDO_0004975"),
    ("parkinsons_disease", "MONDO_0005180"),
    ("adhd", "EFO_0003888"),
    ("autism_spectrum_disorder", "EFO_0003756"),
    ("hypothyroidism", "EFO_0004705")
]
print(f"Fetching PGS Catalog REST API for {len(PGS_TRAITS)} traits...")


def fetch_pgs(item):
    name, efo = item
    res = http_json(f"https://www.pgscatalog.org/rest/trait/{efo}", timeout=25)
    if isinstance(res, dict) and "id" in res:
        return name, {
            "efo_id": res.get("id"),
            "label": res.get("label"),
            "associated_pgs_count": len(res.get("associated_pgs_ids") or []),
            "child_associated_pgs_count": len(res.get("child_associated_pgs_ids") or []),
            "sample_pgs_ids": (res.get("associated_pgs_ids") or [])[:5]
        }
    return name, {"efo_id": efo, "__missing__": True}


pgs_w4 = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_pgs, PGS_TRAITS):
        pgs_w4[k] = v
with open(f"{W4_DIR}/pgs_catalog_w4_live.json", "w") as f:
    json.dump(pgs_w4, f, indent=2)
pgs_ok = sum(1 for v in pgs_w4.values() if "associated_pgs_count" in v)
print(f"PGS Catalog W4 resolved: {pgs_ok}/{len(PGS_TRAITS)}")

# 8. RCSB PDB Search API live structural counts for Track 1-2 biophysics targets
PDB_UNIPROTS = ["P31645", "Q12879", "O43526", "P14867", "Q13936", "O60741", "Q12809", "P49841", "P60484", "O75874", "P04150", "P14416"]
print(f"Fetching RCSB PDB structural counts for {len(PDB_UNIPROTS)} Wave-4 UniProt targets...")


def fetch_pdb_count(acc):
    q = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": acc
            }
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 5}}
    }
    res = http_json("https://search.rcsb.org/rcsbsearch/v2/query", method="POST", payload=q, timeout=20)
    if isinstance(res, dict) and "total_count" in res:
        return acc, {"total_pdb_entries": res["total_count"], "sample_ids": [r.get("identifier") for r in (res.get("result_set") or [])[:5]]}
    return acc, {"total_pdb_entries": None, "__missing__": True}


pdb_w4 = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_pdb_count, PDB_UNIPROTS):
        pdb_w4[k] = v
with open(f"{W4_DIR}/rcsb_pdb_w4_live.json", "w") as f:
    json.dump(pdb_w4, f, indent=2)
pdb_ok = sum(1 for v in pdb_w4.values() if v.get("total_pdb_entries") is not None)
print(f"RCSB PDB W4 resolved: {pdb_ok}/{len(PDB_UNIPROTS)}")

# 9. CPIC live pharmacogenes API (Track 6/9/10)
print("Fetching CPIC pharmacogenes...")
cpic_res = http_json("https://api.cpicpgx.org/v1/gene?limit=200", timeout=25)
cpic_w4 = cpic_res if isinstance(cpic_res, list) else {"__missing__": True}
with open(f"{W4_DIR}/cpic_w4_live.json", "w") as f:
    json.dump(cpic_w4, f, indent=2)
print(f"CPIC genes resolved: {len(cpic_w4) if isinstance(cpic_w4, list) else 0}")

# 10. OpenFDA FAERS live safety pairs (strict bot_MISS on throttle, zero imputation)
FAERS_PAIRS = [
    ("RISPERIDONE", "HYPERPROLACTINAEMIA"),
    ("ARIPIPRAZOLE", "HYPERPROLACTINAEMIA"),
    ("HALOPERIDOL", "QT PROLONGATION"),
    ("CLOZAPINE", "AGRANULOCYTOSIS"),
    ("PERAMPANEL", "AGGRESSION"),
    ("FLUOXETINE", "SEROTONIN SYNDROME"),
    ("CARBAMAZEPINE", "STEVENS-JOHNSON SYNDROME"),
    ("PACLITAXEL", "PERIPHERAL NEUROPATHY")
]
print(f"Fetching OpenFDA FAERS for {len(FAERS_PAIRS)} Wave-4 safety pairs...")
faers_w4 = {}
for drug, event in FAERS_PAIRS:
    q = f'patient.drug.medicinalproduct:"{drug}"+AND+patient.reaction.reactionmeddrapt:"{event}"'
    safe_chars = "+:+"
    url = "https://api.fda.gov/drug/event.json?search=" + urllib.parse.quote(q, safe=safe_chars) + "&limit=1"
    res = http_json(url, timeout=15, retries=1)
    if isinstance(res, dict) and "meta" in res:
        faers_w4[f"{drug}__{event}"] = {"count": res["meta"]["results"]["total"], "status": "LIVE"}
    else:
        faers_w4[f"{drug}__{event}"] = {"count": "bot_MISS", "status": "bot_MISS"}
    time.sleep(0.35)
with open(f"{W4_DIR}/openfda_faers_w4_live.json", "w") as f:
    json.dump(faers_w4, f, indent=2)
faers_ok = sum(1 for v in faers_w4.values() if v["status"] == "LIVE")
print(f"OpenFDA FAERS W4 resolved: {faers_ok}/{len(FAERS_PAIRS)}")

# Seal Wave-4 live data manifest
files = sorted(f for f in os.listdir(W4_DIR) if f.endswith(".json") and f != "live_data_w4_manifest.json")
manifest = {
    "schema": "ENTER-SHA256-MANIFEST/2.0",
    "wave": "jMolPSY_R4",
    "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "curated_gene_count": len(CURATED_W4_GENES),
    "files": {fn: {"bytes": os.path.getsize(f"{W4_DIR}/{fn}"), "sha256": sha256_file(f"{W4_DIR}/{fn}")} for fn in files}
}
with open(f"{W4_DIR}/live_data_w4_manifest.json", "w") as f:
    json.dump(manifest, f, indent=2)
print(f"Sealed {len(files)} Wave-4 live public files into {W4_DIR}/live_data_w4_manifest.json")
