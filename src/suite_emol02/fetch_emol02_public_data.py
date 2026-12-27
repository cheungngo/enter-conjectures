#!/usr/bin/env python3
"""
Suite EMOL02 — 100% Open-Access Live Public Data Harvester (PUBLIC_DATA_ONLY = True).
Downloads and SHA-256 seals live records across 15+ open biomedical/molecular repositories.
"""
from __future__ import annotations

import concurrent.futures
import gzip
import hashlib
import json
import os
import time
import urllib.parse
from pathlib import Path
from typing import Any

import requests

PUBLIC_DATA_ONLY = True
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
BASE_DIR = Path(os.environ.get("EMOL02_WORK_DIR", "<repo_root>/results/EMOL02"))
CACHE_DIR = BASE_DIR / "cache"

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": UA, "Accept": "application/json, */*"})


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_url(url: str, dest: Path, timeout: int = 30, method: str = "GET", json_body: dict | None = None) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 10:
        return {"url": url, "path": str(dest), "status": "CACHED", "bytes": dest.stat().st_size, "sha256": sha256_file(dest)}
    for attempt in range(3):
        try:
            if method == "POST":
                r = SESSION.post(url, json=json_body, timeout=timeout)
            else:
                r = SESSION.get(url, timeout=timeout)
            if r.status_code == 200 and len(r.content) > 0:
                dest.write_bytes(r.content)
                return {
                    "url": url,
                    "path": str(dest),
                    "status": "DOWNLOADED",
                    "http_status": r.status_code,
                    "bytes": len(r.content),
                    "sha256": sha256_file(dest),
                }
            elif r.status_code == 404:
                return {"url": url, "path": str(dest), "status": "HTTP_404", "http_status": 404, "bytes": 0}
        except Exception as exc:
            if attempt == 2:
                return {"url": url, "path": str(dest), "status": f"ERROR:{type(exc).__name__}", "bytes": 0}
        time.sleep(0.5 * (attempt + 1))
    return {"url": url, "path": str(dest), "status": "FAILED", "bytes": 0}


# 56 human targets: 48 EMOL01 targets + 8 new EMOL02 cross-suite hubs (TBK1, TARDBP, FUS, SOD1, CD38, CD40, NT5E, SLC12A5)
TARGETS = [
    # Core Atlas v9 + EMOL01 Pareto + Bridges
    ("LMNA", "P02545", "ENSG00000160789"),
    ("GLP1R", "P43220", "ENSG00000112164"),
    ("SARM1", "Q6SZW1", "ENSG00000004139"),
    ("NAMPT", "P43490", "ENSG00000105835"),
    ("HDAC1", "Q13547", "ENSG00000116478"),
    ("ABAT", "P80404", "ENSG00000183044"),
    ("SIRT5", "Q9NXA8", "ENSG00000124523"),
    ("ODC1", "P11926", "ENSG00000115758"),
    ("DOHH", "Q9BU89", "ENSG00000129932"),
    ("HTR2A", "P28223", "ENSG00000102468"),
    ("HTR2B", "P41595", "ENSG00000135914"),
    ("PIK3CG", "P48736", "ENSG00000105851"),
    ("KRAS", "P01116", "ENSG00000133703"),
    ("GPR139", "Q6DWJ6", "ENSG00000180269"),
    ("ORAI1", "Q96D31", "ENSG00000276045"),
    ("STIM1", "Q13586", "ENSG00000167323"),
    ("ATP2A2", "P16615", "ENSG00000174437"),
    ("CACNA1S", "Q13698", "ENSG00000081248"),
    ("BRCA1", "P38398", "ENSG00000012048"),
    ("BCL2L1", "Q07817", "ENSG00000171552"),
    ("SRL", "Q86TD4", "ENSG00000185739"),
    ("MAPT", "P10636", "ENSG00000186868"),
    ("BIN1", "O00499", "ENSG00000136717"),
    ("OAS1", "P00973", "ENSG00000089127"),
    ("FOXRED2", "Q8IWF2", "ENSG00000100350"),
    ("TXNDC16", "Q9P2K2", "ENSG00000087301"),
    ("EIF5A", "P63241", "ENSG00000132507"),
    ("KEAP1", "Q14145", "ENSG00000079999"),
    ("GPX4", "P36969", "ENSG00000167468"),
    ("NQO1", "P15559", "ENSG00000181019"),
    ("HMOX1", "P09601", "ENSG00000100292"),
    ("SLC7A11", "Q9UPY5", "ENSG00000151012"),
    ("NMNAT1", "Q9HAN9", "ENSG00000173614"),
    ("NMNAT2", "Q9BZQ4", "ENSG00000157064"),
    ("ISG15", "P05161", "ENSG00000187608"),
    ("NFKB1", "P19838", "ENSG00000109320"),
    ("PRKAR2B", "P31323", "ENSG00000005249"),
    ("ARNTL", "O00327", "ENSG00000133794"),
    ("UCP1", "P25874", "ENSG00000109424"),
    ("LPA", "P08519", "ENSG00000198670"),
    # 110H ALS/MND + CONN07A + REV002C + rDrugN hubs
    ("TBK1", "Q9UHD2", "ENSG00000183735"),
    ("TARDBP", "Q13148", "ENSG00000120948"),
    ("FUS", "P35637", "ENSG00000089280"),
    ("SOD1", "P00441", "ENSG00000142168"),
    ("SQSTM1", "Q13501", "ENSG00000161011"),
    ("UNC13A", "Q9UPW8", "ENSG00000130477"),
    ("CD38", "P28907", "ENSG00000004468"),
    ("CD40", "P25942", "ENSG00000101017"),
    ("NT5E", "P21589", "ENSG00000135318"),
    ("SLC12A5", "Q9H2X9", "ENSG00000124140"),
    ("GABRA5", "P31644", "ENSG00000186297"),
    ("LIMD1", "Q9UGP4", "ENSG00000144791"),
    ("LARS2", "Q15031", "ENSG00000011376"),
    ("TCP1", "P17987", "ENSG00000120438"),
    ("NDUFS1", "P28331", "ENSG00000023228"),
    ("MTOR", "P42345", "ENSG00000198793"),
]

RODENT_ORTHOLOGS = [
    ("HTR2A_RAT", "P14842"),
    ("HTR2A_MOUSE", "P35363"),
    ("GLP1R_RAT", "P32301"),
    ("GPR139_MOUSE", "Q80UC8"),
    ("SARM1_MOUSE", "Q6PDS3"),
]

CHEMBL_TARGETS = {
    "GLP1R": "CHEMBL1784",
    "HTR2A": "CHEMBL224",
    "HTR2A_RAT": "CHEMBL322",
    "HTR2B": "CHEMBL1833",
    "NAMPT": "CHEMBL1744525",
    "HDAC1": "CHEMBL325",
    "ABAT": "CHEMBL2652",
    "SIRT5": "CHEMBL6164",
    "ODC1": "CHEMBL1869",
    "PIK3CG": "CHEMBL3267",
    "KRAS": "CHEMBL2189121",
    "GPR139": "CHEMBL3714079",
    "SARM1": "CHEMBL4523545",
    "CD38": "CHEMBL4427",
    "TBK1": "CHEMBL5408",
    "CYP2D6": "CHEMBL289",
    "CYP3A4": "CHEMBL340",
    "hERG": "CHEMBL240",
    "ABCB1": "CHEMBL4302",
}

PDB_IDS = [
    "6X18", "6LN2", "6A93", "7RAN", "7CM5", "7CM6", "7LD0",
    "1E8X", "1YH3", "2GVJ", "4BKX", "1OHY", "6OIM", "6UT0",
    "4IG8", "1D7K", "4IM0", "1IFR", "4HKR", "1F88",
]

COMPOUNDS = [
    "6-bromotryptophan", "L-tryptophan", "nicotinamide riboside", "nicotinamide mononucleotide",
    "urolithin A", "berberine", "citicoline", "memantine", "metformin", "sulforaphane",
    "riluzole", "rapamycin", "cyclosporine", "colchicine", "sotorasib", "adagrasib",
    "vigabatrin", "vorinostat", "pimavanserin", "dextromethorphan", "bupropion",
    "fluoxetine", "quinidine", "withaferin A", "curcumin", "epitalon", "semax", "lithium carbonate",
]

FAERS_DRUGS = [
    "RILUZOLE", "EDARAVONE", "TOFERSEN", "METFORMIN", "COLCHICINE", "SEMAGLUTIDE",
    "BERBERINE", "ASHWAGANDHA", "TURMERIC", "DEXTROMETHORPHAN", "BUPROPION",
    "FLUOXETINE", "QUINIDINE", "TRASTUZUMAB DERUXTECAN", "SIROLIMUS", "LITHIUM",
    "MEMANTINE", "VORINOSTAT", "SOTORASIB", "PIMAVANSERIN", "EPITALON", "SEMAX",
]

OT_QUERY = """
query TargetInfo($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    tractability { label modality value }
    geneticConstraint { constraintType exp obs oe score }
    knownDrugs(size: 10) {
      uniqueDrugs
      rows { phase drugId prefName mechanismOfAction }
    }
    associatedDiseases(page: {index: 0, size: 5}) {
      count
      rows { score disease { id name } }
    }
  }
}
"""


def main() -> None:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, Any]] = []
    tasks: list[tuple[str, str, Path, str, dict | None]] = []

    # 1. Core Zenodo & FreeSolv benchmarks
    tasks.append(("zenodo_core_score", "https://zenodo.org/records/25012062/files/CORE_Score_poses.csv.gz", CACHE_DIR / "core_score" / "CORE_Score_poses.csv.gz", "GET", None))
    tasks.append(("zenodo_core_meta", "https://zenodo.org/api/records/25012062", CACHE_DIR / "zenodo" / "record_25012062_corescore.json", "GET", None))
    tasks.append(("zenodo_posebench_meta", "https://zenodo.org/api/records/19138652", CACHE_DIR / "zenodo" / "record_19138652_posebench.json", "GET", None))
    tasks.append(("zenodo_bioemu_meta", "https://zenodo.org/api/records/15672282", CACHE_DIR / "zenodo" / "record_15672282_bioemu.json", "GET", None))
    tasks.append(("zenodo_alphamissense_meta", "https://zenodo.org/api/records/10255502", CACHE_DIR / "zenodo" / "record_10255502_alphamissense.json", "GET", None))
    tasks.append(("zenodo_spice2_meta", "https://zenodo.org/api/records/10835749", CACHE_DIR / "zenodo" / "record_10835749_spice2.json", "GET", None))
    tasks.append(("freesolv_v052", "https://raw.githubusercontent.com/MobleyLab/FreeSolv/v0.52/database.json", CACHE_DIR / "freesolv" / "database.json", "GET", None))

    # 2. HuggingFace Datasets Server REST API (Tahoe-100M, OpenADMET, ether0)
    tasks.append(("hf_tahoe_drugs", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=drug_metadata&split=train&offset=0&length=100", CACHE_DIR / "hf" / "tahoe100m_drug_metadata_0_100.json", "GET", None))
    tasks.append(("hf_tahoe_drugs2", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=drug_metadata&split=train&offset=100&length=100", CACHE_DIR / "hf" / "tahoe100m_drug_metadata_100_200.json", "GET", None))
    tasks.append(("hf_tahoe_genes", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=gene_metadata&split=train&offset=0&length=100", CACHE_DIR / "hf" / "tahoe100m_gene_metadata.json", "GET", None))
    tasks.append(("hf_tahoe_cells", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=cell_line_metadata&split=train&offset=0&length=100", CACHE_DIR / "hf" / "tahoe100m_cell_line_metadata.json", "GET", None))
    tasks.append(("hf_ether0_0", "https://datasets-server.huggingface.co/rows?dataset=futurehouse/ether0-benchmark&config=default&split=test&offset=0&length=100", CACHE_DIR / "hf" / "ether0_rows_0_100.json", "GET", None))
    tasks.append(("hf_ether0_info", "https://datasets-server.huggingface.co/info?dataset=futurehouse/ether0-benchmark", CACHE_DIR / "hf" / "ether0_info.json", "GET", None))
    tasks.append(("hf_openadmet_info", "https://datasets-server.huggingface.co/info?dataset=openadmet/ASAP_Polaris_OpenADMET_challenge", CACHE_DIR / "hf" / "openadmet_info.json", "GET", None))
    tasks.append(("hf_openadmet_rows", "https://datasets-server.huggingface.co/rows?dataset=openadmet/ASAP_Polaris_OpenADMET_challenge&config=default&split=train&offset=0&length=100", CACHE_DIR / "hf" / "openadmet_rows_0_100.json", "GET", None))

    # 3. MoleculeNet public CSVs (DeepChem S3 mirror)
    for ds_name, url in [
        ("BBBP.csv", "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv"),
        ("clintox.csv.gz", "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/clintox.csv.gz"),
        ("Lipophilicity.csv", "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/Lipophilicity.csv"),
    ]:
        tasks.append((f"molnet_{ds_name}", url, CACHE_DIR / "moleculenet" / ds_name, "GET", None))

    # 4. UniProtKB (56 human + 5 rodent)
    for sym, acc, _ in TARGETS:
        tasks.append((f"uniprot_{sym}", f"https://rest.uniprot.org/uniprotkb/{acc}.json", CACHE_DIR / "uniprot" / f"{sym}_{acc}.json", "GET", None))
    for sym, acc in RODENT_ORTHOLOGS:
        tasks.append((f"uniprot_{sym}", f"https://rest.uniprot.org/uniprotkb/{acc}.json", CACHE_DIR / "uniprot" / f"{sym}_{acc}.json", "GET", None))

    # 5. RCSB PDB structures (20 experimental structures)
    for pdb_id in PDB_IDS:
        tasks.append((f"pdb_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb", CACHE_DIR / "pdb" / f"{pdb_id}.pdb", "GET", None))

    # 6. AlphaFold DB v4 API metadata for key structural targets
    af_subset = ["P02545", "P43220", "Q6SZW1", "P43490", "Q13547", "P80404", "P28223", "P48736", "P28907", "Q9UHD2", "P00973", "Q86TD4", "P10636", "O00499", "P21589", "Q96D31"]
    for acc in af_subset:
        tasks.append((f"af_meta_{acc}", f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", CACHE_DIR / "alphafold" / f"AF_{acc}.json", "GET", None))

    # 7. ATLAS MD API summaries for representative PDB chains
    for atlas_id in ["1e8x_A", "1yh3_A", "4ig8_A", "1ifr_A", "4bkx_B"]:
        tasks.append((f"atlas_{atlas_id}", f"https://www.dsimb.inserm.fr/ATLAS/api/ATLAS/protein/{atlas_id}", CACHE_DIR / "atlas" / f"{atlas_id}.json", "GET", None))

    # 8. ChEMBL REST API bioactivities (up to 400 quantitative rows per target)
    for name, tid in CHEMBL_TARGETS.items():
        url = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=400"
        tasks.append((f"chembl_{name}", url, CACHE_DIR / "chembl" / f"{name}_{tid}.json", "GET", None))

    # 9. PubChem PUG-REST properties
    props = "MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,HeavyAtomCount"
    for comp in COMPOUNDS:
        enc = urllib.parse.quote(comp)
        safe = comp.lower().replace(" ", "_")
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{enc}/property/{props}/JSON"
        tasks.append((f"pubchem_{safe}", url, CACHE_DIR / "pubchem" / f"{safe}.json", "GET", None))

    # 10. Open Targets Platform v4 GraphQL (all 56 targets)
    for sym, _, ensg in TARGETS:
        tasks.append((
            f"ot_{sym}",
            "https://api.platform.opentargets.org/api/v4/graphql",
            CACHE_DIR / "opentargets" / f"{sym}_{ensg}.json",
            "POST",
            {"query": OT_QUERY, "variables": {"ensemblId": ensg}},
        ))

    # 11. GTEx v2 API (gtex_v10 median expression & sQTLs for key loci)
    gtex_genes = [
        ("GLP1R", "ENSG00000112164.16"), ("GPR139", "ENSG00000180269.6"), ("OAS1", "ENSG00000089127.13"),
        ("MAPT", "ENSG00000186868.16"), ("BIN1", "ENSG00000136717.15"), ("SRL", "ENSG00000185739.15"),
        ("NT5E", "ENSG00000135318.12"), ("ABAT", "ENSG00000183044.16"), ("HDAC1", "ENSG00000116478.10"),
        ("NAMPT", "ENSG00000105835.12"), ("SARM1", "ENSG00000004139.14"), ("CD38", "ENSG00000004468.13"),
        ("NMNAT2", "ENSG00000157064.14"), ("UNC13A", "ENSG00000130477.14"), ("CD40", "ENSG00000101017.14"),
    ]
    for sym, gid in gtex_genes:
        url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={gid}&datasetId=gtex_v10&itemsPerPage=60"
        tasks.append((f"gtex_expr_{sym}", url, CACHE_DIR / "gtex" / f"expr_{sym}.json", "GET", None))

    # 12. OpenFDA FAERS (total reports + element-wise 100-report samples) & Drug Label DDI
    for drug in FAERS_DRUGS:
        enc = urllib.parse.quote(f'patient.drug.medicinalproduct:"{drug}"')
        safe = drug.lower().replace(" ", "_")
        tasks.append((f"faers_{safe}", f"https://api.fda.gov/drug/event.json?search={enc}&limit=100", CACHE_DIR / "faers" / f"{safe}.json", "GET", None))
    for ddi_drug in ["dextromethorphan", "bupropion", "fluoxetine", "quinidine", "colchicine", "metformin", "memantine", "riluzole", "sirolimus", "lithium", "sotorasib", "pimavanserin"]:
        enc = urllib.parse.quote(f'openfda.generic_name:"{ddi_drug}"')
        tasks.append((f"fda_ddi_{ddi_drug}", f"https://api.fda.gov/drug/label.json?search={enc}&limit=3", CACHE_DIR / "fda_ddi" / f"{ddi_drug}.json", "GET", None))

    # 13. ClinicalTrials.gov v2 API
    for sym, _, _ in TARGETS:
        enc = urllib.parse.quote(sym)
        tasks.append((f"ctgov_{sym}", f"https://clinicaltrials.gov/api/v2/studies?query.term={enc}&countTotal=true&pageSize=20", CACHE_DIR / "ctgov" / f"{sym}.json", "GET", None))
    for gray in ["Epitalon", "Semax", "Urolithin A", "Sulforaphane"]:
        enc = urllib.parse.quote(gray)
        safe = gray.lower().replace(" ", "_")
        tasks.append((f"ctgov_{safe}", f"https://clinicaltrials.gov/api/v2/studies?query.term={enc}&countTotal=true&pageSize=20", CACHE_DIR / "ctgov" / f"{safe}.json", "GET", None))

    # 14. Europe PMC REST API (peer-reviewed + preprints 2024-2026)
    epmc_queries = [
        ("cofolding", '("PoseBusters" OR "PLINDER" OR "Boltz-2") AND PUB_YEAR:[2024 TO 2026]'),
        ("bioemu", '("BioEmu" OR "equilibrium ensemble" OR "ATLAS molecular dynamics") AND PUB_YEAR:[2024 TO 2026]'),
        ("tahoe_perturb", '("Tahoe-100M" OR "Perturb-seq" OR "Cell Painting") AND PUB_YEAR:[2024 TO 2026]'),
        ("openadmet", '("OpenADMET" OR "conformal prediction" "ADMET" OR "TxGemma") AND PUB_YEAR:[2024 TO 2026]'),
        ("sarm1_oas1", '("SARM1" OR "OAS1" "prenylation" OR "UNC13A") AND PUB_YEAR:[2024 TO 2026]'),
        ("serotonin_ddi", '("5-HT2B" "valvulopathy" OR "dextromethorphan" "bupropion" "FAERS") AND PUB_YEAR:[2024 TO 2026]'),
        ("sulforaphane_ua", '("sulforaphane" "GPX4" OR "urolithin A" "mitophagy") AND PUB_YEAR:[2024 TO 2026]'),
    ]
    for tag, q in epmc_queries:
        enc = urllib.parse.quote(q)
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={enc}&format=json&pageSize=35&resultType=core"
        tasks.append((f"epmc_{tag}", url, CACHE_DIR / "epmc" / f"{tag}.json", "GET", None))

    print(f"Launching {len(tasks)} live public data downloads (PUBLIC_DATA_ONLY={PUBLIC_DATA_ONLY})...")
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(fetch_url, url, dest, 35, method, body): tag for tag, url, dest, method, body in tasks}
        for fut in concurrent.futures.as_completed(futs):
            tag = futs[fut]
            res = fut.result()
            res["tag"] = tag
            manifest.append(res)

    ok = [m for m in manifest if m["status"] in ("DOWNLOADED", "CACHED")]
    total_bytes = sum(m["bytes"] for m in ok)
    summary = {
        "public_data_only": PUBLIC_DATA_ONLY,
        "total_requests": len(manifest),
        "succeeded": len(ok),
        "http_404_or_empty": len(manifest) - len(ok),
        "total_mb": round(total_bytes / (1024 * 1024), 3),
        "records": sorted(manifest, key=lambda x: x["tag"]),
    }
    (CACHE_DIR / "PUBLIC_DATA_MANIFEST.json").write_text(json.dumps(summary, indent=2))
    print(f"DONE: {len(ok)}/{len(manifest)} public files cached ({summary['total_mb']} MB)")
    fails = [m for m in manifest if m["status"] not in ("DOWNLOADED", "CACHED")]
    if fails:
        print("Non-200 / expected-empty endpoints (sample 15):", [(m["tag"], m["status"]) for m in fails[:15]])


if __name__ == "__main__":
    main()
