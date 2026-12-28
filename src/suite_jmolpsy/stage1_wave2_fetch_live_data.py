#!/usr/bin/env python3
"""Stage 1 Wave 2: Live Open-Access Public Data Acquisition & SHA-256 Sealing for ECNEXT001-ECNEXT100 (jMolPSY101-jMolPSY200)."""
import hashlib
import json
import os
import re
import subprocess
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
W1_DIR = os.environ.get("JMOLPSY_W1_DIR", str(Path.cwd() / "jmolpsy_data"))
W2_DIR = os.environ.get("JMOLPSY_W2_DIR", str(Path.cwd() / "jmolpsy_w2_data"))
os.makedirs(W2_DIR, exist_ok=True)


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


# 1. Extract all unique gene symbols from Wave 2 plan + curated core list
MD_PATH = "artifacts/file_generation/ttl=63d/output/Enter_Conjectures_Wave2_100_Bioinformatics_Genomics_Study_Plans.md"
with open(MD_PATH) as f:
    md_text = f.read()

# Load W1 ensembl genes to know what we already have
with open(f"{W1_DIR}/ensembl_genes.json") as f:
    w1_ens = json.load(f)

CURATED_W2_GENES = sorted(set([
    # Track 1
    "NFKB1", "NFKBIA", "RELA", "TNFAIP3", "SLC7A11", "NDUFS1", "GCLC", "GCLM", "GPX4", "GSS",
    "CD40", "CD40LG", "TRAF2", "TRAF6", "SDHA", "SIRT5", "PDCD1", "LAG3", "HAVCR2", "CPS1",
    "IL6", "IL1B", "TNF", "IFNG", "CCL2", "CRP", "IL6R", "STAT3", "FOXRED2", "FOXRED1",
    "TXNDC16", "HSPA5", "DDIT3", "ERN1", "XBP1", "ATF4", "NLRP3", "CASP1", "PPARGC1A", "TFAM",
    "LMNA", "LMNB1", "AHRR", "PHGDH",
    # Track 2
    "ABAT", "ALDH5A1", "GAD1", "GAD2", "SUCLA2", "ATP2A2", "PLN", "RYR2", "ITPR1", "C4A",
    "CSMD1", "CR1", "C1QA", "C9orf72", "SMCR8", "WDR41", "TBK1", "OPTN", "SQSTM1", "CCDC71L",
    "GPR139", "DRD2", "OPRM1", "CHRNA5", "EIF5A", "DHPS", "DOHH", "ODC1", "SRM", "SMS",
    "GLP1R", "GIPR", "HDAC1", "HDAC2", "IL7R", "JAK3", "NAMPT", "NMNAT1", "NMNAT2", "PARP1",
    "ORAI1", "STIM1", "SARM1", "MAP3K12", "TCP1", "CCT2", "CCT4", "CCT8",
    # Track 3
    "NUP153", "NUP93", "NUP107", "TPR", "XPO1", "STMN2", "UNC13A", "TARDBP", "SRL", "CASQ2",
    "CACNA1C", "MAPT", "KANSL1", "CRHR1", "BIN1", "PICALM", "CD2AP", "CLU", "OAS1", "OAS2",
    "OAS3", "RNASEL", "RTCB", "RBFOX1", "RBFOX3", "PTBP1", "NEK4", "GNL3", "PBRM1", "GLT8D1",
    "ITIH3", "NRXN1", "NLGN1", "NLGN3", "UPF1", "SCN1A", "SYNGAP1", "SHANK3", "GRIN2A",
    # Track 4 & 5
    "SATB2", "RORB", "PVALB", "SST", "VIP", "HTR2A", "HTR2C", "SLC6A4", "MBP", "PLP1",
    "OLIG2", "MAG", "ERBB4", "CLDN5", "ABCB1", "PDGFRB", "MFSD2A", "SLC2A1", "LRP1",
    "TUFM", "GFM1", "POLG", "CD38", "SIRT1", "SIRT3", "SIRT4", "SOD2", "IDH2", "MTHFR",
    "MTR", "SHMT2", "MTHFD2", "PINK1", "PRKN", "BNIP3", "FUNDC1", "FGF21", "GDF15", "EIF2AK3",
    "DELE1", "OMA1", "CDKN2A", "CDKN1A", "BCL2", "TAFAZZIN", "CRLS1", "PLA2G6",
    # Track 6 & 7
    "ESR1", "ESR2", "GPER1", "CYP19A1", "SHBG", "KDM6A", "KDM5C", "DDX3X", "USP9X", "XIST",
    "MAOA", "GABRA3", "GRIA3", "MECP2", "SRD5A1", "AKR1C2", "TSPO", "GABRA4", "GABRD", "AR",
    "TLR7", "IRAK1", "OGT", "NR3C1", "STIM2", "ORAI2", "SARAF", "SLC1A2", "SLC1A3", "GLUL",
    "GLS", "SLC17A7", "GRIN1", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "CACNB2", "VDAC1", "HSPA9",
    "MFN2", "VAPB", "SIGMAR1", "SLC12A5", "SLC12A2", "GRM2", "GRM3", "GRM5", "HOMER1", "NFE2L2",
    # Track 8, 9 & 10
    "BRCA1", "BARD1", "BRCA2", "RAD51", "ATM", "CHEK2", "TP53", "LIMD1", "VHL", "HIF1A",
    "AGO2", "XRCC1", "OGG1", "MYC", "APOBEC3A", "TRIM5", "SAMHD1", "BST2", "MX1", "ISG15",
    "TREX1", "CGAS", "STING1", "TERT", "DNMT3A", "TET2", "ASXL1", "TRIM28", "SETDB1",
    "FURIN", "TCF4", "SORCS3", "APOE", "PCSK9", "HMGCR", "LDLR", "FADS1",
    "HRH1", "HTR1B", "OPRK1", "CNR1", "ADRA2A", "CHRM1", "CHRM4", "TAAR1", "HCRTR1",
    "CYP2D6", "CYP2C19", "CYP3A4", "EPHX2", "FAAH", "MGLL"
]))

print(f"Total curated Wave-2 genes: {len(CURATED_W2_GENES)}")

# 1. Ensembl batch POST lookup for missing genes
missing_ens = [g for g in CURATED_W2_GENES if g not in w1_ens or "id" not in w1_ens.get(g, {})]
print(f"Fetching Ensembl for {len(missing_ens)} new genes...")
w2_ens = dict(w1_ens)
for i in range(0, len(missing_ens), 80):
    batch = missing_ens[i:i+80]
    res = http_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", method="POST", payload={"symbols": batch})
    if isinstance(res, dict) and "__error__" not in res:
        for sym, info in res.items():
            if isinstance(info, dict) and "id" in info:
                w2_ens[sym] = {
                    "id": info["id"],
                    "seq_region_name": info.get("seq_region_name"),
                    "start": info.get("start"),
                    "end": info.get("end"),
                    "biotype": info.get("biotype"),
                    "description": info.get("description", "")
                }
with open(f"{W2_DIR}/ensembl_w2_genes.json", "w") as f:
    json.dump(w2_ens, f, indent=2)
ens_resolved = sum(1 for g in CURATED_W2_GENES if g in w2_ens and "id" in w2_ens[g])
print(f"Ensembl resolved: {ens_resolved}/{len(CURATED_W2_GENES)}")

# 2. Open Targets GraphQL (tractability + geneticConstraint + associatedDiseases) for new genes
with open(f"{W1_DIR}/opentargets_live.json") as f:
    w1_ot = json.load(f)
w2_ot = dict(w1_ot)

OT_QUERY = """
query targetInfo($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    geneticConstraint { constraintType oe oeUpper score }
    tractability { label modality value }
    associatedDiseases(page: {index: 0, size: 12}) {
      count
      rows {
        disease { id name }
        score
        datatypeScores { id score }
      }
    }
  }
}
"""

def fetch_ot(sym):
    eid = w2_ens.get(sym, {}).get("id")
    if not eid:
        return sym, None
    res = http_json("https://api.platform.opentargets.org/api/v4/graphql", method="POST",
                    payload={"query": OT_QUERY, "variables": {"ensemblId": eid}}, timeout=20)
    if isinstance(res, dict) and "data" in res and res["data"] and res["data"].get("target"):
        return sym, res["data"]["target"]
    return sym, None

need_ot = [g for g in CURATED_W2_GENES if g in w2_ens and "id" in w2_ens[g] and (g not in w2_ot or "geneticConstraint" not in w2_ot.get(g, {}))]
print(f"Fetching Open Targets (+gnomAD constraint) for {len(need_ot)} genes...")
with ThreadPoolExecutor(max_workers=10) as ex:
    for sym, data in ex.map(fetch_ot, need_ot):
        if data:
            w2_ot[sym] = data
with open(f"{W2_DIR}/opentargets_w2_live.json", "w") as f:
    json.dump(w2_ot, f, indent=2)
ot_resolved = sum(1 for g in CURATED_W2_GENES if g in w2_ot)
print(f"Open Targets resolved: {ot_resolved}/{len(CURATED_W2_GENES)}")

# 3. STRING v12.5 PPI network for Wave-2 genes
print("Fetching STRING v12.5 PPI network...")
str_url = "https://string-db.org/api/json/network"
# Query in 2 chunks of ~120 genes + full combined high-confidence
genes_str = "%0d".join(CURATED_W2_GENES[:195])
str_res = http_json(f"{str_url}?identifiers={genes_str}&species=9606&required_score=400&caller_identity=enter_conjectures_w2", timeout=35)
if not isinstance(str_res, list):
    str_res = []
genes_str2 = "%0d".join(CURATED_W2_GENES[100:])
str_res2 = http_json(f"{str_url}?identifiers={genes_str2}&species=9606&required_score=400&caller_identity=enter_conjectures_w2", timeout=35)
if isinstance(str_res2, list):
    seen = {(e.get("preferredName_A"), e.get("preferredName_B")) for e in str_res}
    for e in str_res2:
        k = (e.get("preferredName_A"), e.get("preferredName_B"))
        if k not in seen:
            str_res.append(e)
            seen.add(k)
with open(f"{W2_DIR}/string_v12_w2_ppi.json", "w") as f:
    json.dump(str_res, f)
print(f"STRING v12.5 W2 edges: {len(str_res)}")

# 4. GPCRdb 18 GPCRs (Class A + Class B + Class C)
GPCR_ENTRIES = [
    "glp1r_human", "5ht2a_human", "drd2_human", "hrh1_human", "5ht2c_human", "5ht1b_human",
    "gp139_human", "oprm_human", "oprk_human", "cnr1_human", "ada2a_human", "acm1_human",
    "acm4_human", "taar1_human", "ox1r_human", "grm2_human", "grm3_human", "grm5_human"
]
print(f"Fetching GPCRdb structures for {len(GPCR_ENTRIES)} GPCRs...")
gpcr_data = {}
def fetch_gpcr(entry):
    res = http_json(f"https://gpcrdb.org/services/structure/protein/{entry}/", timeout=20)
    if isinstance(res, list):
        states = {}
        for s in res:
            st = s.get("state", "Unknown")
            states[st] = states.get(st, 0) + 1
        return entry, {"n_structures": len(res), "states": states, "sample_pdbs": [s.get("pdb_code") for s in res[:5]]}
    return entry, {"n_structures": 0, "states": {}, "bot_MISS": True}

with ThreadPoolExecutor(max_workers=8) as ex:
    for entry, info in ex.map(fetch_gpcr, GPCR_ENTRIES):
        gpcr_data[entry] = info
with open(f"{W2_DIR}/gpcrdb_w2_live.json", "w") as f:
    json.dump(gpcr_data, f, indent=2)
print("GPCRdb total structures:", sum(v["n_structures"] for v in gpcr_data.values()))

# 5. OpenFDA FAERS Element-Wise True-PS Audit (16 Wave-2 pairs)
FAERS_W2_PAIRS = [
    ("SEMAGLUTIDE", "SUICIDAL IDEATION"),
    ("SEMAGLUTIDE", "DEPRESSION"),
    ("TIRZEPATIDE", "DEPRESSION"),
    ("LIRAGLUTIDE", "SUICIDAL IDEATION"),
    ("CLOZAPINE", "AGRANULOCYTOSIS"),
    ("LAMOTRIGINE", "STEVENS-JOHNSON SYNDROME"),
    ("LITHIUM", "RENAL IMPAIRMENT"),
    ("RILUZOLE", "HEPATOTOXICITY"),
    ("VERAPAMIL", "BRADYCARDIA"),
    ("OLAPARIB", "ANAEMIA"),
    ("FLUVOXAMINE", "SEROTONIN SYNDROME"),
    ("CARIPRAZINE", "AKATHISIA"),
    ("LUMATEPERONE", "SOMNOLENCE"),
    ("ARIPIPRAZOLE", "AKATHISIA"),
    ("RISPERIDONE", "HYPERPROLACTINAEMIA"),
    ("ESKETAMINE", "DISSOCIATION"),
]
print(f"Fetching OpenFDA FAERS True-PS for {len(FAERS_W2_PAIRS)} pairs...")
def fetch_faers(pair):
    drug, rxn = pair
    q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug}" AND patient.reaction.reactionmeddrapt:"{rxn}"')
    url = f"https://api.fda.gov/drug/event.json?search={q}&limit=100"
    res = http_json(url, timeout=20)
    if isinstance(res, dict) and "meta" in res and "results" in res:
        total = res["meta"]["results"]["total"]
        sample = res["results"]
        ps_count = 0
        for rec in sample:
            drugs = rec.get("patient", {}).get("drug", [])
            is_ps = any(drug in str(d.get("medicinalproduct", "")).upper() and str(d.get("drugcharacterization")) == "1" for d in drugs)
            if is_ps:
                ps_count += 1
        frac = round(ps_count / len(sample), 4) if sample else None
        infl = round(1.0 / frac, 3) if frac and frac > 0 else None
        return f"{drug}__{rxn}", {"drug": drug, "reaction": rxn, "naive_total": total, "sample_n": len(sample), "true_ps_n": ps_count, "true_ps_frac": frac, "inflation_factor": infl}
    return f"{drug}__{rxn}", {"drug": drug, "reaction": rxn, "bot_MISS": True}

faers_w2 = {}
with ThreadPoolExecutor(max_workers=4) as ex:
    for k, v in ex.map(fetch_faers, FAERS_W2_PAIRS):
        faers_w2[k] = v
with open(f"{W2_DIR}/openfda_faers_w2_true_ps.json", "w") as f:
    json.dump(faers_w2, f, indent=2)
print("FAERS W2 pairs resolved:", sum(1 for v in faers_w2.values() if not v.get("bot_MISS")))

# 6. ClinicalTrials.gov v2 (12 Wave-2 queries)
CT_W2_QUERIES = {
    "xanomeline_karxt": "xanomeline OR KarXT",
    "ulotaront_taar1": "ulotaront OR SEP-363856",
    "mglur_psychiatry": "(mGluR2 OR mGluR5 OR pomaglumetad OR basimglurant) AND (schizophrenia OR depression OR fragile X)",
    "glp1r_addiction_mood": "(semaglutide OR liraglutide OR tirzepatide) AND (alcohol OR depression OR Alzheimer)",
    "sarm1_neuro": "SARM1 OR sterile alpha and TIR motif",
    "tdp43_als_ftd": "(TDP-43 OR STMN2 OR UNC13A OR C9orf72) AND ALS",
    "senolytic_aging_brain": "(dasatinib AND quercetin) OR fisetin AND (aging OR Alzheimer)",
    "nad_nmn_nr_cognition": "(nicotinamide riboside OR nicotinamide mononucleotide) AND (cognition OR aging OR Alzheimer)",
    "bumetanide_asd": "bumetanide AND autism",
    "parp_inhibitor_neuro": "(olaparib OR talazoparib) AND (glioblastoma OR brain)",
    "cgas_sting_trials": "STING agonist OR cGAS",
    "faah_inhibitor_neuropsych": "FAAH inhibitor AND (anxiety OR pain OR PTSD)"
}
print(f"Fetching ClinicalTrials.gov v2 for {len(CT_W2_QUERIES)} queries...")
ct_w2 = {}
def fetch_ct(item):
    key, q = item
    url = f"https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(q)}&countTotal=true&pageSize=10"
    res = http_json(url, timeout=20)
    if isinstance(res, dict) and "totalCount" in res:
        phases = {}
        statuses = {}
        for st in res.get("studies", []):
            ps = st.get("protocolSection", {})
            st_val = ps.get("statusModule", {}).get("overallStatus", "UNKNOWN")
            statuses[st_val] = statuses.get(st_val, 0) + 1
            for ph in ps.get("designModule", {}).get("phases", ["NA"]):
                phases[ph] = phases.get(ph, 0) + 1
        return key, {"query": q, "total_count": res["totalCount"], "sample_statuses": statuses, "sample_phases": phases}
    return key, {"query": q, "bot_MISS": True}

with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_ct, CT_W2_QUERIES.items()):
        ct_w2[k] = v
with open(f"{W2_DIR}/clinicaltrials_w2_live.json", "w") as f:
    json.dump(ct_w2, f, indent=2)
print("ClinicalTrials W2 resolved:", sum(1 for v in ct_w2.values() if not v.get("bot_MISS")))

# 7. ChEMBL v34/v35 Drug Properties for 20 Wave-2 drugs
CHEMBL_W2_DRUGS = [
    "XANOMELINE", "ULOTARONT", "LUMATEPERONE", "CARIPRAZINE", "RILUZOLE",
    "LAMOTRIGINE", "SEMAGLUTIDE", "TIRZEPATIDE", "LIRAGLUTIDE", "VERAPAMIL",
    "NIMODIPINE", "BUMETANIDE", "OLAPARIB", "DASATINIB", "QUERCETIN",
    "FLUVOXAMINE", "CITICOLINE", "SARCOSINE", "ARIPIPRAZOLE", "RISPERIDONE"
]
print(f"Fetching ChEMBL for {len(CHEMBL_W2_DRUGS)} Wave-2 drugs...")
chembl_w2 = {}
def fetch_chembl(name):
    url = f"https://www.ebi.ac.uk/chembl/api/data/molecule.json?pref_name__iexact={urllib.parse.quote(name)}&limit=1"
    res = http_json(url, timeout=20)
    if isinstance(res, dict) and res.get("molecules"):
        m = res["molecules"][0]
        props = m.get("molecule_properties") or {}
        return name, {
            "chembl_id": m.get("molecule_chembl_id"),
            "max_phase": m.get("max_phase"),
            "molecule_type": m.get("molecule_type"),
            "mw_freebase": props.get("mw_freebase"),
            "alogp": props.get("alogp"),
            "psa": props.get("psa"),
            "hba": props.get("hba"),
            "hbd": props.get("hbd"),
            "ro3_pass": props.get("ro3_pass"),
        }
    return name, {"bot_MISS": True}

with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_chembl, CHEMBL_W2_DRUGS):
        chembl_w2[k] = v
with open(f"{W2_DIR}/chembl_w2_live.json", "w") as f:
    json.dump(chembl_w2, f, indent=2)
print("ChEMBL W2 resolved:", sum(1 for v in chembl_w2.values() if not v.get("bot_MISS")))

# 8. AlphaFold DB v4 Live Predictions for 20 key Wave-2 targets
AF_TARGETS = {
    "NUP153": "P49790", "NUP93": "Q8N1F7", "STIM1": "Q13586", "ORAI1": "Q96D31",
    "ATP2A2": "P16615", "ESR2": "Q92731", "ESR1": "P03372", "BRCA1": "P38398",
    "BARD1": "Q99728", "LIMD1": "Q9UGP4", "C9orf72": "Q96LT7", "STMN2": "Q93045",
    "UNC13A": "Q9UPW8", "SARM1": "Q6SZW1", "EIF5A": "P63241", "ODC1": "P11926",
    "NAMPT": "P43490", "TAFAZZIN": "Q16635", "GRM3": "Q14832", "CHRM4": "P08173"
}
print(f"Fetching AlphaFold DB v4 for {len(AF_TARGETS)} targets...")
af_w2 = {}
def fetch_af(item):
    sym, up = item
    res = http_json(f"https://alphafold.ebi.ac.uk/api/prediction/{up}", timeout=20)
    if isinstance(res, list) and res:
        r = res[0]
        return sym, {
            "uniprot": up,
            "entryId": r.get("entryId"),
            "globalMetricValue": r.get("globalMetricValue"),
            "fractionPlddtVeryHigh": r.get("fractionPlddtVeryHigh"),
            "fractionPlddtVeryLow": r.get("fractionPlddtVeryLow"),
            "sequenceLength": r.get("uniprotEnd"),
            "pdbUrl": r.get("pdbUrl")
        }
    return sym, {"uniprot": up, "bot_MISS": True}

with ThreadPoolExecutor(max_workers=8) as ex:
    for k, v in ex.map(fetch_af, AF_TARGETS.items()):
        af_w2[k] = v
with open(f"{W2_DIR}/alphafold_w2_live.json", "w") as f:
    json.dump(af_w2, f, indent=2)
print("AlphaFold W2 resolved:", sum(1 for v in af_w2.values() if not v.get("bot_MISS")))

# 9. Download 3 new live GEO series matrices (GSE53987, GSE98793, GSE122063) via curl + gzip -t
GEO_W2 = {
    "GSE53987": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz",
    "GSE98793": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98793/matrix/GSE98793_series_matrix.txt.gz",
    "GSE122063": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/GSE122063_series_matrix.txt.gz",
}
for gse, url in GEO_W2.items():
    out = f"{W2_DIR}/{gse}_series_matrix.txt.gz"
    if not os.path.exists(out) or os.path.getsize(out) < 10000:
        print(f"Downloading {gse}...")
        cmd = ["curl", "-4", "-fSL", "--retry", "4", "--retry-all-errors", "--max-time", "90", "-A", UA, "-o", out, url]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0:
            chk = subprocess.run(["gzip", "-t", out], capture_output=True)
            if chk.returncode == 0:
                print(f"  {gse} OK ({os.path.getsize(out):,} bytes)")
            else:
                print(f"  {gse} gzip failed, removing")
                os.remove(out)
        else:
            print(f"  {gse} download failed: {r.stderr[:120]}")

# 10. Write Wave-2 SHA-256 live data manifest
manifest = {"schema": "ENTER-SHA256-MANIFEST/2.0", "suite": "jMolPSY_R2_Stage1", "files": {}}
for fn in sorted(os.listdir(W2_DIR)):
    p = os.path.join(W2_DIR, fn)
    if os.path.isfile(p) and fn != "live_data_w2_manifest.json":
        manifest["files"][fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
with open(f"{W2_DIR}/live_data_w2_manifest.json", "w") as f:
    json.dump(manifest, f, indent=2)
print(f"Stage 1 Wave 2 complete! Sealed {len(manifest['files'])} new live files in {W2_DIR}.")
