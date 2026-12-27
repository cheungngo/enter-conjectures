import os
#!/usr/bin/env python3
"""Supplemental live public data fetch for EMOL07_R1 (retrying rate-limited/schema endpoints & rebuilding SHA-256 manifest)."""
from __future__ import annotations

import hashlib
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
RAW_DIR = Path(os.environ.get("EMOL07_WORKDIR", "results/EMOL07"))


def http_get(url: str, timeout: int = 35, headers: dict | None = None) -> bytes:
    req_headers = {"User-Agent": UA}
    if headers:
        req_headers.update(headers)
    req = urllib.request.Request(url, headers=req_headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def http_post_json(url: str, payload: dict, timeout: int = 35) -> bytes:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=data,
        headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def save(rel_path: str, data: bytes, url: str, cat: str) -> dict:
    p = RAW_DIR / rel_path
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(data)
    return {"file": rel_path, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest(), "source_url": url, "category": cat, "status": "OK"}


extra_records = []

def try_get(rel, url, cat, headers=None):
    try:
        data = http_get(url, headers=headers)
        rec = save(rel, data, url, cat)
        extra_records.append(rec)
        print("OK:", rel, len(data), "bytes")
    except Exception as e:
        print("ERR:", rel, type(e).__name__, e)


def try_post(rel, url, payload, cat):
    try:
        data = http_post_json(url, payload)
        rec = save(rel, data, url, cat)
        extra_records.append(rec)
        print("OK:", rel, len(data), "bytes")
    except Exception as e:
        print("ERR:", rel, type(e).__name__, e)


# 1. Open Targets GraphQL v26.12 (valid schema)
ot_ids = [
    "ENSG00000160789", "ENSG00000253276", "ENSG00000112164", "ENSG00000124789",
    "ENSG00000102900", "ENSG00000152234", "ENSG00000110955", "ENSG00000113368",
    "ENSG00000109320", "ENSG00000276045", "ENSG00000023228", "ENSG00000174437",
    "ENSG00000081248", "ENSG00000149596", "ENSG00000167323", "ENSG00000124523",
    "ENSG00000105835", "ENSG00000132507", "ENSG00000115758", "ENSG00000091831",
    "ENSG00000140009", "ENSG00000134086", "ENSG00000012048", "ENSG00000138376",
    "ENSG00000177084", "ENSG00000185739", "ENSG00000186868", "ENSG00000136717",
    "ENSG00000089127", "ENSG00000104435",
]
ot_q = """
query TargetsBatch($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    id
    approvedSymbol
    biotype
    tractability { label modality value }
    geneticConstraint { constraintType score exp obs }
    associatedDiseases(page: {index: 0, size: 5}) {
      count
      rows { score disease { id name } }
    }
    knownDrugs(size: 15) {
      count
      rows { drugId prefName drugType phase mechanismOfAction disease { name } }
    }
  }
}
"""
try_post("open_targets/atlas_hubs_30.json", "https://api.platform.opentargets.org/api/v4/graphql", {"query": ot_q, "variables": {"ids": ot_ids}}, "OpenTargets_v26_12")

# 2. ChEMBL retries + drug_indication + natural products slice
try_get("chembl/activities_PARP1_CHEMBL3105.json", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL3105&standard_type=IC50&limit=80", "ChEMBL_v37", {"Accept": "application/json"})
try_get("chembl/activities_CDK4_CHEMBL331.json", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL331&standard_type=IC50&limit=80", "ChEMBL_v37", {"Accept": "application/json"})
try_get("chembl/drug_indications_200.json", "https://www.ebi.ac.uk/chembl/api/data/drug_indication.json?limit=200", "ChEMBL_v37", {"Accept": "application/json"})
try_get("chembl/natural_products_100.json", "https://www.ebi.ac.uk/chembl/api/data/molecule.json?natural_product=1&limit=100", "ChEMBL_v37", {"Accept": "application/json"})

# 3. eQTL Catalogue v3 API
try_get("eqtl_catalogue/datasets_catalog_v3.json", "https://www.ebi.ac.uk/eqtl/api/v3/datasets?size=200", "eQTL_Catalogue_R8", {"Accept": "application/json"})

# 4. OpenFDA Drugs@FDA smaller batch
try_get("openfda/drugsfda_50.json", "https://api.fda.gov/drug/drugsfda.json?search=products.dosage_form:TABLET&limit=50", "OpenFDA_DrugsFDA")

# 5. CPIC live REST API (PostgREST)
try_get("cpic/cpic_pairs_live.json", "https://api.cpicpgx.org/v1/pair?select=genesymbol,drugid,cpiclevel,pgxtesting,guidelineid&limit=500", "CPIC_PGx", {"Accept": "application/json"})

# 6. PubChem throttled retries (salts vs parents)
for cname in ["metformin hydrochloride", "tamoxifen citrate", "fulvestrant", "venetoclax", "palbociclib"]:
    time.sleep(0.4)
    slug = cname.replace(" ", "_")
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(cname)}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,HeavyAtomCount,Complexity/JSON"
    try_get(f"pubchem/prop_{slug}.json", url, "PubChem_PUG")

# 7. Open Reaction Database metadata + HARIBOSS + PoseBusters metadata
try_get("ord/ord_retired_datasets.csv", "https://raw.githubusercontent.com/open-reaction-database/ord-data/main/retired_datasets.csv", "ORD_Reactions")
try_get("flab/jain2017_hec_expression.csv", "https://raw.githubusercontent.com/Graylab/FLAb/main/data/expression/jain2017biophysical_HEK.csv", "FLAb_Antibodies")
try_get("posebusters/posebusters_readme.md", "https://raw.githubusercontent.com/maabuu/posebusters/main/README.md", "PoseBusters_v2")

# Rebuild consolidated SHA-256 manifest over ALL files currently in RAW_DIR
manifest_path = RAW_DIR.parent / "ENTER-SHA256-MANIFEST.json"
old = json.loads(manifest_path.read_text())
by_file = {r["file"]: r for r in old["files"]}
for r in extra_records:
    by_file[r["file"]] = r
all_files = sorted(by_file.values(), key=lambda x: x["file"])
total_bytes = sum(r["bytes"] for r in all_files)
leaf_hashes = sorted(f"{r['file']}:{r['sha256']}" for r in all_files)
merkle = hashlib.sha256("\n".join(leaf_hashes).encode("utf-8")).hexdigest()
new_manifest = {
    "schema": "ENTER-SHA256-MANIFEST/2.0",
    "suite": "EMOL07_R1",
    "public_data_only": True,
    "controlled_access_data": False,
    "synthetic_biological_observations": False,
    "n_fetched_ok": len(all_files),
    "total_bytes": total_bytes,
    "merkle_root": merkle,
    "files": all_files,
}
manifest_path.write_text(json.dumps(new_manifest, indent=2))
print(f"\nConsolidated ENTER-SHA256-MANIFEST/2.0: {len(all_files)} sealed public files ({total_bytes/1e6:.2f} MB), Merkle={merkle}")
