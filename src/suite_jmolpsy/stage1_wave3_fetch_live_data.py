#!/usr/bin/env python3
"""Stage 1 Wave 3: Live Open-Access Public Data Acquisition & SHA-256 Sealing for ECW3_001-ECW3_100 (jMolPSY201-jMolPSY300)."""
import hashlib
import json
import os
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
W2_DIR = os.environ.get("ENTER_JMOLPSY_W2_DATA", "data/cache/jmolpsy_w2")
W3_DIR = os.environ.get("ENTER_JMOLPSY_W3_DATA", "data/cache/jmolpsy_w3")
os.makedirs(W3_DIR, exist_ok=True)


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


with open(f"{W2_DIR}/ensembl_w2_genes.json") as f:
    w2_ens = json.load(f)
with open(f"{W2_DIR}/opentargets_w2_live.json") as f:
    w2_ot = json.load(f)

CURATED_W3_GENES = sorted(set([
    # Track 1: Circadian & Sleep
    "CLOCK", "ARNTL", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NPAS2", "CSNK1D", "CSNK1E",
    "NR1D1", "NR1D2", "RORA", "RORB", "DBP", "HCRTR1", "HCRTR2", "HCRT", "MTNR1A", "MTNR1B",
    "MEIS1", "BTBD9", "PTPRD", "HFE", "TMPRSS6", "GSK3B", "IMPA1", "BHLHE41", "ADRB1", "SIK3",
    "HIF1A", "EPAS1", "EGLN1", "VHL",
    # Track 2: Gut-Brain & Phytochemicals
    "LCT", "FFAR2", "FFAR3", "HCAR2", "SLC16A1", "SLC5A8", "AHR", "AHRR", "CYP1A1", "IDO1",
    "TDO2", "KMO", "KYNU", "TPH1", "TPH2", "NR1H4", "GPBAR1", "CYP7A1", "CYP46A1", "FMO3",
    "CD36", "ABCA1", "NFE2L2", "KEAP1", "NQO1", "HMOX1", "NOD2", "ATG16L1", "IL23R", "OCLN",
    "TJP1", "MUC2", "SNCA", "RET", "EDNRB", "FADS1", "FADS2", "ELOVL2", "GC", "DHCR7", "FUT2",
    # Track 3: 3D Chromatin & Non-coding
    "MIAT", "MALAT1", "NEAT1", "MEG3", "CTCF", "RAD21", "SMC1A", "SMC3", "YY1", "CHD8",
    "ARID1B", "KMT2A", "SETD1A", "KDM6B", "ADNP", "NUDT21", "CPSF6", "MECP2", "DNMT3A", "TET1",
    "TET2", "TET3", "METTL3", "METTL14", "FTO", "ALKBH5", "YTHDF1", "IRX3", "IRX5",
    # Track 4: pQTLs & PTMs
    "NEFL", "GFAP", "UCHL1", "S100B", "NRGN", "TREM2", "TYROBP", "ADAM10", "MS4A4A", "GPNMB",
    "CHI3L1", "CD33", "PLCG2", "NPTX2", "VGF", "SCG2", "SYT1", "SNAP25", "MAPT", "TARDBP",
    "CDK5", "FYN", "MGAT5", "ST6GAL1", "B4GALT1", "FUT8", "SLC39A8", "FURIN", "PCSK9", "BACE1",
    "BDNF", "MMP2", "MMP9", "MMP12", "TIMP1", "NCAN", "C1QA", "C3", "C4A", "CFH", "CR1",
    # Track 5: Autophagy & Lysosome
    "GBA1", "SMPD1", "ASAH1", "GALC", "PSAP", "SCARB2", "GRN", "TMEM106B", "SORT1", "CTSD",
    "LAMP2", "TFEB", "TFE3", "MTOR", "RPTOR", "MCOLN1", "LRRK2", "RAB8A", "RAB10", "VPS35",
    "PPM1H", "PSMB5", "PSMB8", "VCP", "BAG3", "STUB1", "SQSTM1", "ATP6V0A1", "ATP6V1A", "PSEN1",
    "APP", "SORL1", "HSF1", "HSPA1A", "HSP90AA1", "DNAJB6", "ULK1", "BECN1", "ATG5", "ATG7",
    "OPTN", "CUL3", "CUL4B", "FBXW7", "FUS", "HNRNPA1", "TIA1", "G3BP1", "ATXN2",
    # Track 6: Metabolic-Psychiatric
    "INSR", "IRS1", "IRS2", "TCF7L2", "PPARG", "SLC30A8", "BDH1", "OXCT1", "HMGCS2", "SLC16A7",
    "SLC2A1", "SLC2A3", "BCAT1", "BCAT2", "BCKDHA", "PPM1K", "SLC7A5", "SLC3A2", "LEP", "LEPR",
    "ADIPOQ", "ADIPOR1", "PRKAA1", "PRKAA2", "STK11", "TSC1", "TSC2", "PTEN", "PPARA", "FGF21",
    "KLB", "SLC5A2", "GIPR", "GLP1R", "APOE", "HMGCR", "LDLR", "LRP1", "SLC2A9", "ABCG2",
    "DIO2", "SLC16A2", "THRA", "THRB", "TSHR",
    # Track 7: CNVs, STRs & SCHEMA
    "TBX1", "COMT", "DGCR8", "PRODH", "KCTD13", "TAOK2", "MAPK3", "CHRNA7", "NRXN1", "HTT",
    "ATXN1", "ATXN3", "FMR1", "C9orf72", "DMPK", "FXN", "MRPL40", "SLC25A1", "TXNRD2", "TANGO2",
    "SCN1A", "SYNGAP1", "STXBP1", "KCNQ2", "GRIN2A", "SOD1", "CUL1", "XPO7", "TRIO", "CACNA1G",
    "SP4", "GRIA3", "HERC1", "RB1CC1", "SH2B1", "ALDOA", "PRRT2", "POLG", "TWNK", "TFAM",
    "OPA1", "MFN2", "PRKN", "PINK1", "ATP7B", "ABCA7",
    # Track 8: Neurovascular, Glymphatic & Vagal
    "AQP4", "SNTA1", "DAG1", "DTNA", "DMD", "GJA1", "KCNJ10", "NOTCH3", "HTRA1", "COL4A1",
    "COL4A2", "FOXF2", "TRIM47", "TMCO1", "SIX6", "MEF2C", "HCN4", "RGS6", "CHRM2", "ACHE",
    "ADRB2", "ACE", "AGT", "AGTR1", "CACNA1C", "NR3C2", "CALCA", "CALCRL", "RAMP1", "HTR1B",
    "TTR", "FOLR1", "AQP1", "KL", "VEGFA", "KDR", "FLT1", "TEK", "ANGPT2", "F2", "F5", "F11",
    "VWF", "ADAMTS13", "PLAT", "SERPINE1", "GJB2", "EYA4", "TRIOBP",
    # Track 9: Evolutionary, HARs & Zoonomia
    "OAS1", "TLR1", "BNC2", "HYAL2", "STAT2", "TNFAIP3", "SRGAP2C", "BOLA2", "ERAP2", "APOL1",
    "FOXP2", "FOXP1", "CNTNAP2", "ROBO1", "DCDC2", "KIAA0319", "TOMM40", "APOC1", "NECTIN2",
    "ARX", "SOX2", "PAX6", "BCL11A", "SATB2",
    # Track 10: PROTACs, ADAR, PharmGKB & Safety
    "CRBN", "MDM2", "BIRC2", "DCAF15", "RNF114", "TRIM9", "RNF182", "ADAR", "ADARB1", "ADARB2",
    "GRIA2", "HTR2C", "GABRA3", "GRIK2", "KCNA1", "CYP2D6", "CYP2C19", "CYP2B6", "CYP3A4",
    "SLC6A4", "HTR2A", "SHANK3", "STMN2", "TFRC", "BSG", "CA4", "KCNH2", "SCN5A", "KCNQ1",
    "ABCB11", "ABCC2", "UGT1A1", "SOD2"
]))
print(f"Total curated Wave-3 genes: {len(CURATED_W3_GENES)}")

# 1. Ensembl batch POST for new genes
missing_ens = [g for g in CURATED_W3_GENES if g not in w2_ens or "id" not in w2_ens.get(g, {})]
print(f"Fetching Ensembl for {len(missing_ens)} new Wave-3 genes...")
w3_ens = dict(w2_ens)
for i in range(0, len(missing_ens), 80):
    batch = missing_ens[i:i+80]
    res = http_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens", method="POST", payload={"symbols": batch})
    if isinstance(res, dict) and "__error__" not in res:
        for sym, info in res.items():
            if isinstance(info, dict) and "id" in info:
                w3_ens[sym] = {
                    "id": info["id"], "seq_region_name": info.get("seq_region_name"),
                    "start": info.get("start"), "end": info.get("end"), "biotype": info.get("biotype")
                }
with open(f"{W3_DIR}/ensembl_w3_genes.json", "w") as f:
    json.dump(w3_ens, f, indent=2)
print(f"Ensembl W3 resolved: {sum(1 for g in CURATED_W3_GENES if g in w3_ens and 'id' in w3_ens[g])}/{len(CURATED_W3_GENES)}")

# 2. Open Targets (+ gnomAD constraint + tractability) for new Wave-3 genes
w3_ot = dict(w2_ot)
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
    eid = w3_ens.get(sym, {}).get("id")
    if not eid:
        return sym, None
    res = http_json("https://api.platform.opentargets.org/api/v4/graphql", method="POST",
                    payload={"query": OT_QUERY, "variables": {"ensemblId": eid}}, timeout=20)
    if isinstance(res, dict) and "data" in res and res["data"] and res["data"].get("target"):
        return sym, res["data"]["target"]
    return sym, None

need_ot = [g for g in CURATED_W3_GENES if g in w3_ens and "id" in w3_ens[g] and (g not in w3_ot or "geneticConstraint" not in w3_ot.get(g, {}))]
print(f"Fetching Open Targets for {len(need_ot)} new Wave-3 genes...")
with ThreadPoolExecutor(max_workers=12) as ex:
    for sym, data in ex.map(fetch_ot, need_ot):
        if data:
            w3_ot[sym] = data
with open(f"{W3_DIR}/opentargets_w3_live.json", "w") as f:
    json.dump(w3_ot, f, indent=2)
print(f"Open Targets W3 resolved: {sum(1 for g in CURATED_W3_GENES if g in w3_ot)}/{len(CURATED_W3_GENES)}")

# 3. STRING v12.5 PPI network (2 chunks covering all 320+ Wave-3 genes)
print("Fetching STRING v12.5 W3 PPI network...")
str_edges = []
seen = set()
for chunk in [CURATED_W3_GENES[:180], CURATED_W3_GENES[140:]]:
    q = "%0d".join(chunk)
    res = http_json(f"https://string-db.org/api/json/network?identifiers={q}&species=9606&required_score=400&caller_identity=enter_conjectures_w3", timeout=35)
    if isinstance(res, list):
        for e in res:
            k = (e.get("preferredName_A"), e.get("preferredName_B"))
            if k not in seen:
                str_edges.append(e)
                seen.add(k)
with open(f"{W3_DIR}/string_v12_w3_ppi.json", "w") as f:
    json.dump(str_edges, f)
print(f"STRING v12.5 W3 edges: {len(str_edges)}")

# 4. GPCRdb 12 Wave-3 GPCRs
GPCR_W3 = [
    "ox1r_human", "ox2r_human", "mtr1a_human", "mtr1b_human", "ffar2_human",
    "ffar3_human", "hcar2_human", "gpbar_human", "calrl_human", "adrb1_human",
    "adrb2_human", "acm2_human"
]
gpcr_w3 = {}
def fetch_gpcr(entry):
    res = http_json(f"https://gpcrdb.org/services/structure/protein/{entry}/", timeout=20)
    if isinstance(res, list):
        st = {}
        for s in res:
            k = s.get("state", "Unknown")
            st[k] = st.get(k, 0) + 1
        return entry, {"n_structures": len(res), "states": st}
    return entry, {"n_structures": 0, "states": {}, "bot_MISS": True}

with ThreadPoolExecutor(max_workers=8) as ex:
    for entry, info in ex.map(fetch_gpcr, GPCR_W3):
        gpcr_w3[entry] = info
with open(f"{W3_DIR}/gpcrdb_w3_live.json", "w") as f:
    json.dump(gpcr_w3, f, indent=2)
print("GPCRdb W3 structures:", sum(v["n_structures"] for v in gpcr_w3.values()))

# 5. ChEMBL v34/v35 20 Wave-3 Drugs
CHEMBL_W3 = [
    "SUVOREXANT", "LEMBOREXANT", "DARIDOREXANT", "ZOLPIDEM", "MELATONIN",
    "BERBERINE", "CURCUMIN", "RESVERATROL", "DIMETHYL FUMARATE", "SIROLIMUS",
    "PIOGLITAZONE", "EMPAGLIFLOZIN", "ERENUMAB", "RIMEGEPANT", "ZIPRASIDONE",
    "HALOPERIDOL", "CITALOPRAM", "VALPROIC ACID", "DULOXETINE", "CARBAMAZEPINE"
]
chembl_w3 = {}
def fetch_chembl(name):
    res = http_json(f"https://www.ebi.ac.uk/chembl/api/data/molecule.json?pref_name__iexact={urllib.parse.quote(name)}&limit=1", timeout=20)
    if isinstance(res, dict) and res.get("molecules"):
        m = res["molecules"][0]
        p = m.get("molecule_properties") or {}
        return name, {
            "chembl_id": m.get("molecule_chembl_id"), "max_phase": m.get("max_phase"),
            "mw_freebase": p.get("mw_freebase"), "alogp": p.get("alogp"), "psa": p.get("psa"), "hbd": p.get("hbd")
        }
    return name, {"bot_MISS": True}

with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_chembl, CHEMBL_W3):
        chembl_w3[k] = v
with open(f"{W3_DIR}/chembl_w3_live.json", "w") as f:
    json.dump(chembl_w3, f, indent=2)
print("ChEMBL W3 resolved:", sum(1 for v in chembl_w3.values() if not v.get("bot_MISS")))

# 6. OpenFDA FAERS Element-Wise True-PS (12 Wave-3 pairs, paced cleanly at 0.35s)
FAERS_W3 = [
    ("SUVOREXANT", "SOMNOLENCE"), ("ZOLPIDEM", "SOMNAMBULISM"),
    ("ZIPRASIDONE", "ELECTROCARDIOGRAM QT PROLONGED"), ("CITALOPRAM", "ELECTROCARDIOGRAM QT PROLONGED"),
    ("HALOPERIDOL", "TORSADE DE POINTES"), ("VALPROIC ACID", "HEPATOTOXICITY"),
    ("CARBAMAZEPINE", "STEVENS-JOHNSON SYNDROME"), ("PIOGLITAZONE", "OEDEMA PERIPHERAL"),
    ("EMPAGLIFLOZIN", "DIABETIC KETOACIDOSIS"), ("ERENUMAB", "CONSTIPATION"),
    ("DIMETHYL FUMARATE", "LYMPHOPENIA"), ("SIROLIMUS", "STOMATITIS")
]
faers_w3 = {}
for drug, rxn in FAERS_W3:
    time.sleep(0.35)
    q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug}" AND patient.reaction.reactionmeddrapt:"{rxn}"')
    res = http_json(f"https://api.fda.gov/drug/event.json?search={q}&limit=100", timeout=20, retries=2)
    if isinstance(res, dict) and "meta" in res and "results" in res:
        total = res["meta"]["results"]["total"]
        sample = res["results"]
        ps_n = sum(1 for rec in sample if any(drug in str(d.get("medicinalproduct", "")).upper() and str(d.get("drugcharacterization")) == "1" for d in rec.get("patient", {}).get("drug", [])))
        frac = round(ps_n / len(sample), 4) if sample else None
        infl = round(1.0 / frac, 3) if frac and frac > 0 else None
        faers_w3[f"{drug}__{rxn}"] = {"drug": drug, "reaction": rxn, "naive_total": total, "sample_n": len(sample), "true_ps_n": ps_n, "true_ps_frac": frac, "inflation_factor": infl}
    else:
        faers_w3[f"{drug}__{rxn}"] = {"drug": drug, "reaction": rxn, "bot_MISS": True}
with open(f"{W3_DIR}/openfda_faers_w3_true_ps.json", "w") as f:
    json.dump(faers_w3, f, indent=2)
print("FAERS W3 resolved:", sum(1 for v in faers_w3.values() if not v.get("bot_MISS")), "/", len(FAERS_W3))

# 7. ClinicalTrials.gov v2 (12 Wave-3 queries)
CT_W3 = {
    "orexin_dora": "suvorexant OR lemborexant OR daridorexant",
    "microbiome_psychiatry": "fecal microbiota AND (depression OR autism OR Parkinson)",
    "lrrk2_parkinson": "LRRK2 AND Parkinson",
    "gba1_parkinson": "GBA1 OR glucocerebrosidase AND Parkinson",
    "progranulin_ftd": "progranulin OR GRN AND frontotemporal",
    "ketogenic_psychiatry": "ketogenic diet AND (bipolar OR schizophrenia OR depression)",
    "sglt2_dementia": "(empagliflozin OR dapagliflozin) AND (dementia OR cognition OR Alzheimer)",
    "cgrp_migraine": "erenumab OR rimegepant OR galcanezumab",
    "tofersen_aso_neuro": "tofersen OR BIIB080 OR tominersen",
    "tfrc_brain_shuttle": "trontinemab OR brain shuttle OR transferrin receptor",
    "protac_neuro": "PROTAC AND (neurodegeneration OR tau OR alpha-synuclein)",
    "pharmacogenomics_psych": "pharmacogenomics AND (CYP2D6 OR CYP2C19) AND depression"
}
ct_w3 = {}
def fetch_ct(item):
    k, q = item
    res = http_json(f"https://clinicaltrials.gov/api/v2/studies?query.term={urllib.parse.quote(q)}&countTotal=true&pageSize=10", timeout=20)
    if isinstance(res, dict) and "totalCount" in res:
        return k, {"query": q, "total_count": res["totalCount"]}
    return k, {"query": q, "bot_MISS": True}

with ThreadPoolExecutor(max_workers=6) as ex:
    for k, v in ex.map(fetch_ct, CT_W3.items()):
        ct_w3[k] = v
with open(f"{W3_DIR}/clinicaltrials_w3_live.json", "w") as f:
    json.dump(ct_w3, f, indent=2)
print("ClinicalTrials W3 resolved:", sum(1 for v in ct_w3.values() if not v.get("bot_MISS")))

# 8. AlphaFold DB v4 (20 Wave-3 targets)
AF_W3 = {
    "ARNTL": "O00327", "HCRTR2": "O43614", "GBA1": "P04062", "GRN": "P28799",
    "TMEM106B": "Q9NUM4", "LRRK2": "Q5S007", "TFEB": "P19484", "AQP4": "P55087",
    "NOTCH3": "Q9UM47", "KL": "Q9UEF7", "FOXP2": "O15409", "CRBN": "Q96SW2",
    "TRIM9": "Q9C026", "RNF182": "Q8N6D2", "ADARB1": "P78563", "TFRC": "P02786",
    "KCNH2": "Q12809", "ABCB11": "O95342", "SLC5A2": "P31639", "FTO": "Q9C0B1"
}
af_w3 = {}
def fetch_af(item):
    sym, up = item
    res = http_json(f"https://alphafold.ebi.ac.uk/api/prediction/{up}", timeout=20)
    if isinstance(res, list) and res:
        r = res[0]
        return sym, {"uniprot": up, "globalMetricValue": r.get("globalMetricValue"), "fractionPlddtVeryHigh": r.get("fractionPlddtVeryHigh"), "sequenceLength": r.get("uniprotEnd")}
    return sym, {"uniprot": up, "bot_MISS": True}

with ThreadPoolExecutor(max_workers=8) as ex:
    for k, v in ex.map(fetch_af, AF_W3.items()):
        af_w3[k] = v
with open(f"{W3_DIR}/alphafold_w3_live.json", "w") as f:
    json.dump(af_w3, f, indent=2)
print("AlphaFold W3 resolved:", sum(1 for v in af_w3.values() if not v.get("bot_MISS")))

# 9. SHA-256 Live Data Manifest
manifest = {"schema": "ENTER-SHA256-MANIFEST/2.0", "suite": "jMolPSY_R3_Stage1", "files": {}}
for fn in sorted(os.listdir(W3_DIR)):
    p = os.path.join(W3_DIR, fn)
    if os.path.isfile(p) and fn != "live_data_w3_manifest.json":
        manifest["files"][fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
with open(f"{W3_DIR}/live_data_w3_manifest.json", "w") as f:
    json.dump(manifest, f, indent=2)
print(f"Stage 1 Wave 3 complete! Sealed {len(manifest['files'])} new live files in {W3_DIR}.")
