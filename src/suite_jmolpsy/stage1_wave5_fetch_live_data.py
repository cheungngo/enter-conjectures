#!/usr/bin/env python3
"""Stage 1 Wave 5: Live Open-Access Public Data Acquisition & SHA-256 Sealing for ECW5_001-ECW5_100 (jMolPSY401-jMolPSY500)."""
import hashlib
import json
import os
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
W4_DIR = os.environ.get("ENTER_JMOLPSY_W4_DATA", "data/cache/jmolpsy_w4")
W5_DIR = os.environ.get("ENTER_JMOLPSY_W5_DATA", "data/cache/jmolpsy_w5")
os.makedirs(W5_DIR, exist_ok=True)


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


with open(f"{W4_DIR}/ensembl_w4_genes.json") as f:
    w4_ens = json.load(f)
with open(f"{W4_DIR}/opentargets_w4_live.json") as f:
    w4_ot = json.load(f)

CURATED_W5_GENES = sorted(set([
    # Track 1 (T41): Substance Use, Endocannabinoids & Opioid-Reward
    "OPRM1", "OPRK1", "OPRD1", "OPRL1", "PDYN", "CNR1", "CNR2", "FAAH", "MGLL", "DAGLA",
    "NAPEPLD", "CHRNA5", "CHRNA3", "CHRNB4", "CHRNA4", "CHRNB2", "CHRNA2", "PDE4B", "DRD2",
    "CADM2", "FTO", "SLC39A8", "ADH1B", "ADH1C", "ALDH2", "CYP2A6", "TAAR1", "SLC18A2",
    "KLB", "GCKR", "GLP1R", "GIPR", "PDE10A", "GRM2", "GRM3", "FOXP2",
    # Track 2 (T42): Pain, Nociception, Migraine & Interoception
    "SCN9A", "SCN10A", "SCN11A", "SCN1A", "SCN2A", "SCN8A", "CALCA", "CALCRL", "RAMP1",
    "HTR1F", "LRP1", "PRDM16", "PHACTR1", "FHL5", "TRPM8", "DCC", "CAMK1D", "AMIGO3",
    "PIEZO1", "PIEZO2", "ASIC1", "ASIC3", "P2RX7", "P2RX4", "NGF", "NTRK1", "CACNA2D1",
    "CACNA2D2", "CACNA1B", "THBS1", "THBS2", "COMT", "GCH1", "SPR", "PTS", "QDPR",
    "TRPM3", "SLC6A4", "HTR2A", "RNF123", "CAMK2A", "PNPLA6", "ABHD6", "ABHD11",
    # Track 3 (T43): Neurodevelopment, Organoids & Pediatric Epilepsy
    "CHD8", "ADNP", "ARID1B", "KMT2A", "POGZ", "GRIN2A", "CACNA1C", "DLG4", "SNAP25",
    "ASPM", "MCPH1", "CDK5RAP2", "WDR62", "PAX6", "ADGRG1", "DCX", "PAFAH1B1", "RELN",
    "DLX1", "DLX2", "LHX6", "NKX2-1", "ERBB4", "NRG1", "ARX", "STXBP1", "CDKL5", "FOXG1",
    "MECP2", "SYNGAP1", "KCNQ2", "ROBO1", "ROBO2", "SLIT2", "SEMA3A", "NTN1", "EPHA4",
    "CTNNB1", "APC", "GSK3B", "TCF4", "DVL1", "AXIN1", "NOTCH1", "NOTCH2", "NOTCH3",
    "HES1", "RBPJ", "CD47", "SIRPA", "CX3CL1", "CX3CR1", "TREM2", "C4A", "C1QA", "C3",
    "PGK1", "LDHA", "ENO1", "VEGFA", "DDIT3", "HSPA5", "ARCN1", "GORASP2",
    # Track 4 (T44): Sensory Systems (Auditory, Visual, Olfactory, Vestibular)
    "GJB2", "TRIOBP", "EYA4", "CLRN1", "CDH23", "MYO7A", "CFH", "ARMS2", "APOE", "TMCO1",
    "SIX6", "CAV1", "OPTN", "TBK1", "ANOS1", "PROKR2", "FGFR1", "SNCA", "MAPT", "APP",
    "LRRK2", "COL11A1", "RCOR1", "GMPPB", "KCTD12", "OTOG", "TECTA", "SLC26A4", "GJD2",
    "RASGRF1", "LAMA2", "PRSS56", "USH2A", "PCDH15", "ADGRV1", "OPN4", "OPN3", "OPN5",
    "RPE65", "CRX", "GNAQ", "PLCB4", "TRPC6", "TRPC7",
    # Track 5 (T45): Adaptive Immunity (T/B Cells, HLA, Autoantibodies)
    "HLA-DRB1", "HLA-DQB1", "HLA-B", "HLA-C", "HLA-A", "C4B", "IL2RA", "CTLA4", "PTPN22",
    "CD40", "BANK1", "FOXP3", "IKZF2", "TIGIT", "VEGFC", "FLT4", "PROX1", "LYVE1", "PDPN",
    "CCR7", "CCL21", "MS4A1", "CD19", "BTK", "TNFSF13B", "FCGR2B", "FCGR3A", "CXCR3",
    "CXCL10", "CD8A", "GZMB", "PRF1", "PDCD1", "LAG3", "OAS1", "RNASEL", "TREX1", "IFIH1",
    "RNASEH2A", "SAMHD1", "ADAR", "STING1", "STAT1", "IFNAR1",
    # Track 6 (T46): Cellular Senescence, Telomeres & Neuro-Gerontology
    "CDKN2A", "CDKN1A", "TP53", "SERPINE1", "GDF15", "IL6", "MMP3", "IGFBP7", "TERT",
    "TERC", "STN1", "RTEL1", "POT1", "NAF1", "BCL2", "BCL2L1", "BCL2L2", "SRC", "PIK3CD",
    "HSP90AA1", "VHL", "CRBN", "SOX2", "NES", "NEUROD1", "ASCL1", "BDNF", "EOMES",
    "GFRAL", "RET", "POU5F1", "KLF4", "MYC", "KL", "FGF23", "GRIN2B", "MTOR", "RPTOR",
    "TSC1", "TSC2", "RHEB", "RPS6KB1", "EIF4EBP1", "RICTOR", "MAPKAP1",
    # Track 7 (T47): Lipidomics, Cholesterol, Ceramides & LDAM
    "CYP46A1", "ABCA1", "ABCG1", "LDLR", "SOAT1", "CH25H", "PCSK9", "APOB", "CETP",
    "SPTLC1", "SPTLC2", "CERS1", "CERS2", "SMPD1", "ASAH1", "SGPL1", "GBA1", "GNPAT",
    "AGPS", "FAR1", "PEX7", "PEX1", "ABCD1", "TMEM189", "HMGCR", "NPC1L1", "PIK3CA",
    "INPP5D", "SYNJ1", "IMPA1", "INPP1", "OCRL", "PLIN2", "PLIN3", "DGAT1", "DGAT2",
    "PNPLA2", "ACSL1", "ABHD5",
    # Track 8 (T48): Environmental Toxicogenomics, Heavy Metals & GxE
    "AHR", "ARNT", "CYP1A1", "CYP1B1", "NFE2L2", "KEAP1", "NQO1", "HMOX1", "MT1A", "MT2A",
    "MT3", "SLC11A2", "ALAD", "SLC30A10", "ABCC1", "GCLC", "GCLM", "PON1", "ACHE", "BCHE",
    "NDUFS1", "PINK1", "PRKN", "ESR1", "ESR2", "PPARG", "THRA", "THRB", "NR3C1", "AR",
    "GSTM1", "GSTT1", "GSTP1", "GSS", "UGT1A1", "NAT2", "GPX4", "CLDN5", "OCLN", "TJP1",
    "TJP2", "CDH5", "MFSD2A", "PLVAP", "TLR3", "TLR4", "IL6R", "IL6ST", "IL17RA", "STAT3", "NFKB1",
    # Track 9-10 (T49-50): Biologics, AAV, ASO, BBB Shuttles & Foundation Models
    "TFRC", "INSR", "SLC3A2", "BSG", "CA4", "IGF1R", "COL4A1", "HTRA1", "CLU", "CR1",
    "SMN2", "SOD1", "HTT", "ATXN2", "FUS", "KIAA0319L", "GPR108", "LY6E", "SLC35A2",
    "FCGR1A", "GRN", "TH", "DDC", "NR4A2", "FOXA2", "LMX1A", "GAD1", "B2M", "CIITA",
    "HLA-E", "SCARB1", "ITGAV", "CD63", "CD81", "TSG101", "ASGR1", "C5", "SHANK3"
]))
print(f"Total curated Wave-5 genes: {len(CURATED_W5_GENES)}")

# 1. Ensembl batch POST for new Wave-5 genes
missing_ens = [g for g in CURATED_W5_GENES if g not in w4_ens or "id" not in w4_ens.get(g, {})]
print(f"Fetching Ensembl for {len(missing_ens)} new Wave-5 genes...")
w5_ens = dict(w4_ens)
for i in range(0, len(missing_ens), 80):
    batch = missing_ens[i:i+80]
    res = http_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", method="POST", payload={"symbols": batch})
    if isinstance(res, dict) and "__error__" not in res:
        for sym, info in res.items():
            if isinstance(info, dict) and "id" in info:
                w5_ens[sym] = {
                    "id": info["id"], "seq_region_name": info.get("seq_region_name"),
                    "start": info.get("start"), "end": info.get("end"), "biotype": info.get("biotype")
                }
with open(f"{W5_DIR}/ensembl_w5_genes.json", "w") as f:
    json.dump(w5_ens, f, indent=2)
ens_ok = sum(1 for g in CURATED_W5_GENES if g in w5_ens and "id" in w5_ens[g])
print(f"Ensembl W5 resolved: {ens_ok}/{len(CURATED_W5_GENES)}")

# 2. Open Targets GraphQL for new Wave-5 genes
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
w5_ot = dict(w4_ot)
missing_ot = [g for g in CURATED_W5_GENES if g not in w5_ot and g in w5_ens and "id" in w5_ens[g]]
print(f"Fetching Open Targets for {len(missing_ot)} new Wave-5 genes...")


def fetch_ot(sym):
    eid = w5_ens[sym]["id"]
    res = http_json("https://api.platform.opentargets.org/api/v4/graphql", method="POST",
                    payload={"query": OT_QUERY, "variables": {"ensemblId": eid}}, timeout=25)
    t = (res.get("data") or {}).get("target") if isinstance(res, dict) else None
    if t:
        return sym, t
    return sym, None


with ThreadPoolExecutor(max_workers=10) as ex:
    for sym, t in ex.map(fetch_ot, missing_ot):
        if t:
            w5_ot[sym] = t
with open(f"{W5_DIR}/opentargets_w5_live.json", "w") as f:
    json.dump(w5_ot, f, indent=2)
ot_ok = sum(1 for g in CURATED_W5_GENES if g in w5_ot)
print(f"Open Targets W5 resolved: {ot_ok}/{len(CURATED_W5_GENES)}")

# 3. STRING v12.5 PPI Network across Wave-5 genes
print("Fetching STRING v12.5 PPI edges for Wave-5 genes...")
str_edges = []
batch_size = 150
for i in range(0, len(CURATED_W5_GENES), batch_size):
    chunk = CURATED_W5_GENES[i:i+batch_size]
    q = urllib.parse.urlencode({
        "identifiers": "%0d".join(chunk),
        "species": 9606,
        "required_score": 400,
        "caller_identity": "enter_conjectures_w5"
    })
    res = http_json(f"https://string-db.org/api/json/network?{q}", timeout=35)
    if isinstance(res, list):
        str_edges.extend(res)
seen = set()
uniq_edges = []
for e in str_edges:
    a, b = e.get("preferredName_A"), e.get("preferredName_B")
    if a and b:
        key = tuple(sorted([a, b]))
        if key not in seen:
            seen.add(key)
            uniq_edges.append(e)
with open(f"{W5_DIR}/string_v12_w5_ppi.json", "w") as f:
    json.dump(uniq_edges, f, indent=2)
print(f"STRING v12.5 W5 unique edges: {len(uniq_edges)}")

# 4. ChEMBL v35 live drug & biologic profiles for Wave-5 pharmacology
W5_DRUGS = [
    "NALTREXONE", "VALBENAZINE", "SEMAGLUTIDE", "GABAPENTIN", "PREGABALIN", "RIMEGEPANT",
    "ERENUMAB", "TANEZUMAB", "OCRELIZUMAB", "TOLEBRUTINIB", "DASATINIB", "QUERCETIN",
    "NAVITOCLAX", "ATORVASTATIN", "EVOLOCUMAB", "EFAVIRENZ", "LECANEMAB", "DONANEMAB",
    "NUSINERSEN", "TOFERSEN"
]
print(f"Fetching ChEMBL for {len(W5_DRUGS)} Wave-5 drugs/biologics...")


def fetch_chembl(name):
    url = "https://www.ebi.ac.uk/chembl/api/data/molecule/search.json?q=" + urllib.parse.quote(name) + "&limit=3"
    res = http_json(url, timeout=25)
    mols = res.get("molecules") if isinstance(res, dict) else None
    if mols:
        m = mols[0]
        props = m.get("molecule_properties") or {}
        return name, {
            "chembl_id": m.get("molecule_chembl_id"),
            "pref_name": m.get("pref_name"),
            "molecule_type": m.get("molecule_type"),
            "max_phase": m.get("max_phase"),
            "mw_freebase": props.get("mw_freebase"),
            "alogp": props.get("alogp"),
            "psa": props.get("psa"),
            "qed_weighted": props.get("qed_weighted")
        }
    return name, {"__missing__": True}


chembl_w5 = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    for k, v in ex.map(fetch_chembl, W5_DRUGS):
        chembl_w5[k] = v
with open(f"{W5_DIR}/chembl_w5_live.json", "w") as f:
    json.dump(chembl_w5, f, indent=2)
ch_ok = sum(1 for v in chembl_w5.values() if "chembl_id" in v)
print(f"ChEMBL W5 resolved: {ch_ok}/{len(W5_DRUGS)}")

# 5. AlphaFold DB v4 live structural profiles for Wave-5 targets
W5_AF_UNIPROTS = {
    "OPRK1": "P41145", "CNR1": "P21554", "FAAH": "O00519", "SCN10A": "Q9Y5Y9",
    "PIEZO2": "Q9H5I5", "CHD8": "Q9HCK8", "ERBB4": "Q15303", "OPTN": "Q96CV9",
    "BTK": "Q06187", "CDKN2A": "P42771", "GDF15": "Q99988", "BCL2L1": "Q07817",
    "CYP46A1": "Q9Y6A2", "SMPD1": "P17405", "ACSL1": "P33121", "PON1": "P27169",
    "TFRC": "P02786", "MFSD2A": "Q8NA29", "KIAA0319L": "Q8IZA0", "INPP5D": "Q92835"
}
print(f"Fetching AlphaFold DB v4 for {len(W5_AF_UNIPROTS)} Wave-5 targets...")


def fetch_af(item):
    sym, acc = item
    res = http_json(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=20)
    if isinstance(res, list) and res:
        r = res[0]
        return sym, {
            "uniprot": acc, "entryId": r.get("entryId"), "modelCreatedDate": r.get("modelCreatedDate"),
            "globalMetricValue": r.get("globalMetricValue"), "fractionPlddtVeryHigh": r.get("fractionPlddtVeryHigh")
        }
    return sym, {"uniprot": acc, "__missing__": True}


af_w5 = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    for k, v in ex.map(fetch_af, W5_AF_UNIPROTS.items()):
        af_w5[k] = v
with open(f"{W5_DIR}/alphafold_w5_live.json", "w") as f:
    json.dump(af_w5, f, indent=2)
af_ok = sum(1 for v in af_w5.values() if "entryId" in v)
print(f"AlphaFold DB v4 W5 resolved: {af_ok}/{len(W5_AF_UNIPROTS)}")

# 6. ClinicalTrials.gov v2 live queries for Wave-5 tracks
CT_QUERIES = [
    ("kappa_opioid_anhedonia", "navacaprant OR aticaprant depression"),
    ("glp1_addiction", "semaglutide alcohol OR opioid use disorder"),
    ("nav18_suzetrigine_pain", "suzetrigine OR VX-548 pain"),
    ("cgrp_migraine_depression", "erenumab OR rimegepant migraine depression"),
    ("tanezumab_ngf_pain", "tanezumab osteoarthritis pain"),
    ("low_dose_il2_neuro", "low-dose IL-2 OR aldesleukin Alzheimer OR ALS OR depression"),
    ("btk_ms_neuro", "tolebrutinib OR fenebrutinib multiple sclerosis"),
    ("senolytic_dq_aging", "dasatinib quercetin Alzheimer OR aging"),
    ("lecanemab_aria", "lecanemab OR donanemab ARIA Alzheimer"),
    ("aso_cns_neuro", "nusinersen OR tofersen OR zorevunersen"),
    ("aav_cns_gene_therapy", "AAV9 gene therapy neurologic"),
    ("ipsc_parkinsons_epilepsy", "bemdaneprocel OR NRTX-1001")
]
print(f"Fetching ClinicalTrials.gov v2 for {len(CT_QUERIES)} Wave-5 queries...")


def fetch_ct(item):
    key, term = item
    url = "https://clinicaltrials.gov/api/v2/studies?query.term=" + urllib.parse.quote(term) + "&pageSize=10&countTotal=true"
    res = http_json(url, timeout=25)
    if isinstance(res, dict) and "studies" in res:
        studies = res.get("studies") or []
        return key, {"totalCount": res.get("totalCount", len(studies)), "sampled": len(studies)}
    return key, {"__missing__": True}


ct_w5 = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_ct, CT_QUERIES):
        ct_w5[k] = v
with open(f"{W5_DIR}/clinicaltrials_w5_live.json", "w") as f:
    json.dump(ct_w5, f, indent=2)
ct_ok = sum(1 for v in ct_w5.values() if "totalCount" in v)
print(f"ClinicalTrials.gov v2 W5 resolved: {ct_ok}/{len(CT_QUERIES)}")

# 7. RCSB PDB live structural counts for Wave-5 targets
PDB_UNIPROTS = ["P41145", "P21554", "Q9Y5Y9", "Q9H5I5", "Q06187", "Q07817", "Q9Y6A2", "P17405", "P02786", "P27169"]
print(f"Fetching RCSB PDB structural counts for {len(PDB_UNIPROTS)} Wave-5 targets...")


def fetch_pdb_count(acc):
    q = {
        "query": {
            "type": "terminal", "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match", "value": acc
            }
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 5}}
    }
    res = http_json("https://search.rcsb.org/rcsbsearch/v2/query", method="POST", payload=q, timeout=20)
    if isinstance(res, dict) and "total_count" in res:
        return acc, {"total_pdb_entries": res["total_count"]}
    return acc, {"total_pdb_entries": None, "__missing__": True}


pdb_w5 = {}
with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_pdb_count, PDB_UNIPROTS):
        pdb_w5[k] = v
with open(f"{W5_DIR}/rcsb_pdb_w5_live.json", "w") as f:
    json.dump(pdb_w5, f, indent=2)
pdb_ok = sum(1 for v in pdb_w5.values() if v.get("total_pdb_entries") is not None)
print(f"RCSB PDB W5 resolved: {pdb_ok}/{len(PDB_UNIPROTS)}")

# 8. OpenFDA FAERS live safety pairs (strict bot_MISS on throttle, zero imputation)
FAERS_PAIRS = [
    ("LECANEMAB", "CEREBRAL HAEMORRHAGE"),
    ("ATORVASTATIN", "MEMORY IMPAIRMENT"),
    ("GABAPENTIN", "RESPIRATORY DEPRESSION"),
    ("DASATINIB", "THROMBOCYTOPENIA"),
    ("VALBENAZINE", "SOMNOLENCE"),
    ("ERENUMAB", "CONSTIPATION"),
    ("OCRELIZUMAB", "INFECTION"),
    ("ONASEMNOGENE ABEPARVOVEC", "HEPATOTOXICITY")
]
print(f"Fetching OpenFDA FAERS for {len(FAERS_PAIRS)} Wave-5 safety pairs...")
faers_w5 = {}
safe_chars = '+:+"'
for drug, event in FAERS_PAIRS:
    q = f'patient.drug.medicinalproduct:"{drug}"+AND+patient.reaction.reactionmeddrapt:"{event}"'
    url = "https://api.fda.gov/drug/event.json?search=" + urllib.parse.quote(q, safe=safe_chars) + "&limit=1"
    res = http_json(url, timeout=15, retries=1)
    if isinstance(res, dict) and "meta" in res:
        faers_w5[f"{drug}__{event}"] = {"count": res["meta"]["results"]["total"], "status": "LIVE"}
    else:
        faers_w5[f"{drug}__{event}"] = {"count": "bot_MISS", "status": "bot_MISS"}
    time.sleep(0.35)
with open(f"{W5_DIR}/openfda_faers_w5_live.json", "w") as f:
    json.dump(faers_w5, f, indent=2)
faers_ok = sum(1 for v in faers_w5.values() if v["status"] == "LIVE")
print(f"OpenFDA FAERS W5 resolved: {faers_ok}/{len(FAERS_PAIRS)}")

# Seal Wave-5 live data manifest
files = sorted(f for f in os.listdir(W5_DIR) if f.endswith(".json") and f != "live_data_w5_manifest.json")
manifest = {
    "schema": "ENTER-SHA256-MANIFEST/2.0",
    "wave": "jMolPSY_R5",
    "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "curated_gene_count": len(CURATED_W5_GENES),
    "files": {fn: {"bytes": os.path.getsize(f"{W5_DIR}/{fn}"), "sha256": sha256_file(f"{W5_DIR}/{fn}")} for fn in files}
}
with open(f"{W5_DIR}/live_data_w5_manifest.json", "w") as f:
    json.dump(manifest, f, indent=2)
print(f"Sealed {len(files)} Wave-5 live public files into {W5_DIR}/live_data_w5_manifest.json")
