import os
#!/usr/bin/env python3
"""Fetch and SHA-256-seal 100% live public datasets for Programme EC-2026 Series EMOL07_R1."""
from __future__ import annotations

import concurrent.futures
import hashlib
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
RAW_DIR = Path(os.environ.get("EMOL07_WORKDIR", "results/EMOL07"))
RAW_DIR.mkdir(parents=True, exist_ok=True)


def http_get(url: str, timeout: int = 25, headers: dict | None = None) -> bytes:
    req_headers = {"User-Agent": UA}
    if headers:
        req_headers.update(headers)
    req = urllib.request.Request(url, headers=req_headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def http_post_json(url: str, payload: dict, timeout: int = 25) -> bytes:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=data,
        headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def save_file(rel_path: str, content: bytes, source_url: str, category: str) -> dict:
    out = RAW_DIR / rel_path
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(content)
    digest = hashlib.sha256(content).hexdigest()
    return {
        "file": rel_path,
        "bytes": len(content),
        "sha256": digest,
        "source_url": source_url,
        "category": category,
        "status": "OK",
    }


def fetch_job(job: tuple) -> dict:
    kind, rel_path, url, category, extra = job
    try:
        if kind == "GET":
            data = http_get(url, timeout=25, headers=extra)
        elif kind == "POST_JSON":
            data = http_post_json(url, extra, timeout=25)
        else:
            raise ValueError(f"Unknown kind: {kind}")
        return save_file(rel_path, data, url, category)
    except Exception as e:
        return {
            "file": rel_path,
            "bytes": 0,
            "sha256": None,
            "source_url": url,
            "category": category,
            "status": f"ERROR: {type(e).__name__}: {e}",
        }


def build_jobs() -> list[tuple]:
    jobs = []

    # 1. ChEMBL v37 REST API: target lookup & bioactivities for Atlas v9 + enter-conjectures hubs
    chembl_targets = [
        ("ORAI1", "CHEMBL2363067"),
        ("GLP1R", "CHEMBL1784"),
        ("ESR1", "CHEMBL206"),
        ("ESR2", "CHEMBL242"),
        ("NFKB1", "CHEMBL3251"),
        ("SIRT5", "CHEMBL2163176"),
        ("NAMPT", "CHEMBL1744525"),
        ("ODC1", "CHEMBL1869"),
        ("ATP2A2", "CHEMBL1914266"),
        ("VHL", "CHEMBL4523680"),
        ("ABAT", "CHEMBL2028"),
        ("NFE2L2", "CHEMBL1075094"),
        ("PARP1", "CHEMBL3105"),
        ("BCL2", "CHEMBL4860"),
        ("CDK4", "CHEMBL331"),
        ("HDAC1", "CHEMBL325"),
        ("MTOR", "CHEMBL2842"),
        ("EGFR", "CHEMBL203"),
    ]
    for sym, tid in chembl_targets:
        url = (
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?"
            f"target_chembl_id={tid}&standard_type__in=IC50,Ki,EC50,Kd&limit=100"
        )
        jobs.append(("GET", f"chembl/activities_{sym}_{tid}.json", url, "ChEMBL_v37", {"Accept": "application/json"}))

    # ChEMBL drug mechanisms (approved drugs)
    jobs.append((
        "GET",
        "chembl/mechanisms_sample.json",
        "https://www.ebi.ac.uk/chembl/api/data/mechanism.json?limit=200",
        "ChEMBL_v37",
        {"Accept": "application/json"},
    ))

    # 2. Open Targets Platform GraphQL API (live v26.12)
    ot_ensembl = {
        "LMNA": "ENSG00000160789",
        "CCDC71L": "ENSG00000253276",
        "GLP1R": "ENSG00000112164",
        "NUP153": "ENSG00000124789",
        "NUP93": "ENSG00000102900",
        "ATP5F1A": "ENSG00000152234",
        "ATP5F1B": "ENSG00000110955",
        "LMNB1": "ENSG00000113368",
        "NFKB1": "ENSG00000109320",
        "ORAI1": "ENSG00000276045",
        "NDUFS1": "ENSG00000023228",
        "ATP2A2": "ENSG00000174437",
        "CACNA1S": "ENSG00000081248",
        "JPH2": "ENSG00000149596",
        "STIM1": "ENSG00000167323",
        "SIRT5": "ENSG00000124523",
        "NAMPT": "ENSG00000105835",
        "EIF5A": "ENSG00000132507",
        "ODC1": "ENSG00000115758",
        "ESR1": "ENSG00000091831",
        "ESR2": "ENSG00000140009",
        "VHL": "ENSG00000134086",
        "BRCA1": "ENSG00000012048",
        "BARD1": "ENSG00000138376",
        "POLE": "ENSG00000177084",
        "SRL": "ENSG00000185739",
        "MAPT": "ENSG00000186868",
        "BIN1": "ENSG00000136717",
        "OAS1": "ENSG00000089127",
        "STMN2": "ENSG00000104435",
    }
    ot_query = """
    query TargetsBatch($ids: [String!]!) {
      targets(ensemblIds: $ids) {
        id
        approvedSymbol
        biotype
        tractability { label modality value }
        geneticConstraint { constraintType score exp obs upperRank }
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
    jobs.append((
        "POST_JSON",
        "open_targets/atlas_hubs_30.json",
        "https://api.platform.opentargets.org/api/v4/graphql",
        "OpenTargets_v26_12",
        {"query": ot_query, "variables": {"ids": list(ot_ensembl.values())}},
    ))

    # 3. GTEx Portal API v2: median tissue expression for key targets
    gtex_genes = [
        "ENSG00000112164.13",  # GLP1R
        "ENSG00000091831.18",  # ESR1
        "ENSG00000140009.16",  # ESR2
        "ENSG00000276045.5",   # ORAI1
        "ENSG00000167323.14",  # STIM1
        "ENSG00000174437.16",  # ATP2A2
        "ENSG00000160789.20",  # LMNA
        "ENSG00000124789.13",  # NUP153
        "ENSG00000124523.16",  # SIRT5
        "ENSG00000186868.15",  # MAPT
        "ENSG00000104435.13",  # STMN2
    ]
    gtex_tissues = [
        "Brain_Substantia_nigra",
        "Brain_Cortex",
        "Brain_Frontal_Cortex_BA9",
        "Heart_Left_Ventricle",
        "Liver",
        "Whole_Blood",
    ]
    gtex_q = urllib.parse.urlencode(
        [("gencodeId", g) for g in gtex_genes]
        + [("tissueSiteDetailId", t) for t in gtex_tissues]
        + [("datasetId", "gtex_v8")]
    )
    jobs.append((
        "GET",
        "gtex/median_expression_v8.json",
        f"https://gtexportal.org/api/v2/expression/medianGeneExpression?{gtex_q}",
        "GTEx_v8_API",
        {"Accept": "application/json"},
    ))
    # GTEx gene info lookup by symbol
    gtex_sym_q = urllib.parse.urlencode([("geneId", s) for s in ["GLP1R", "ESR1", "ESR2", "ORAI1", "STIM1", "ATP2A2", "LMNA", "NUP153", "SIRT5", "SRL", "STMN2"]])
    jobs.append((
        "GET",
        "gtex/reference_genes.json",
        f"https://gtexportal.org/api/v2/reference/gene?{gtex_sym_q}",
        "GTEx_v8_API",
        {"Accept": "application/json"},
    ))

    # 4. eQTL Catalogue REST API v2: dataset catalog (eQTL + sQTL)
    jobs.append((
        "GET",
        "eqtl_catalogue/datasets_catalog.json",
        "https://www.ebi.ac.uk/eqtl/api/v2/datasets?size=200",
        "eQTL_Catalogue_R8",
        {"Accept": "application/json"},
    ))

    # 5. STRING v12 REST API: human PPI network around enter-conjectures convergence hubs
    hub_genes = [
        "LMNA", "NUP93", "NUP153", "SIRT5", "NAMPT", "CCT2", "CCT3", "EIF5A",
        "ODC1", "ORAI1", "STIM1", "ATP2A2", "ESR1", "ESR2", "BRCA1", "BARD1",
        "VHL", "POLE", "NFKB1", "GLP1R", "FOXRED2", "TXNDC16", "OAS1", "RNASEL", "RTCB",
    ]
    str_q = urllib.parse.urlencode({"identifiers": "\r".join(hub_genes), "species": 9606, "required_score": 400})
    jobs.append((
        "GET",
        "string/hub_network_human.json",
        f"https://string-db.org/api/json/network?{str_q}",
        "STRING_v12",
        None,
    ))
    jobs.append((
        "GET",
        "string/hub_enrichment_human.json",
        f"https://string-db.org/api/json/enrichment?{urllib.parse.urlencode({'identifiers': chr(13).join(hub_genes), 'species': 9606})}",
        "STRING_v12",
        None,
    ))

    # 6. OpenFDA FAERS (role_cod==PS vs All-Suspect) + Drugs@FDA
    faers_drugs = [
        "QUERCETIN", "CURCUMIN", "BERBERINE", "RESVERATROL", "METFORMIN",
        "SIROLIMUS", "SEMAGLUTIDE", "TAMOXIFEN", "FULVESTRANT", "OLAPARIB",
        "VENETOCLAX", "PALBOCICLIB", "IMATINIB", "DASATINIB", "SORAFENIB",
        "VORINOSTAT", "ACETAMINOPHEN", "AMIODARONE", "ISONIAZID", "VALPROIC ACID",
    ]
    for drug in faers_drugs:
        enc = urllib.parse.quote(f'"{drug}"')
        url_all = f"https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:{enc}&count=patient.reaction.reactionmeddrapt.exact&limit=10"
        url_ps = f"https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:{enc}+AND+patient.drug.drugcharacterization:1&count=patient.reaction.reactionmeddrapt.exact&limit=10"
        slug = drug.lower().replace(" ", "_")
        jobs.append(("GET", f"openfda/faers_all_{slug}.json", url_all, "OpenFDA_FAERS", None))
        jobs.append(("GET", f"openfda/faers_ps_{slug}.json", url_ps, "OpenFDA_FAERS", None))

    jobs.append((
        "GET",
        "openfda/drugsfda_sample.json",
        "https://api.fda.gov/drug/drugsfda.json?search=products.dosage_form:TABLET&limit=100",
        "OpenFDA_DrugsFDA",
        None,
    ))

    # 7. ClinicalTrials.gov v2 REST API
    ct_queries = [
        ("semaglutide_glp1r", "semaglutide"),
        ("olaparib_parp1", "olaparib"),
        ("venetoclax_bcl2", "venetoclax"),
        ("fulvestrant_esr1", "fulvestrant"),
        ("sirolimus_mtor", "sirolimus"),
        ("dasatinib_quercetin_senolytic", "dasatinib quercetin"),
        ("berberine_metabolic", "berberine"),
        ("curcumin_botanical", "curcumin"),
        ("auxora_orai1", "ORAI1 OR Auxora OR CM4620"),
        ("vorinostat_hdac", "vorinostat"),
    ]
    for slug, q in ct_queries:
        url = f"https://clinicaltrials.gov/api/v2/studies?query.intr={urllib.parse.quote(q)}&pageSize=50&countTotal=true"
        jobs.append(("GET", f"clinicaltrials/ct_{slug}.json", url, "ClinicalTrials_v2", {"Accept": "application/json"}))

    # 8. RCSB PDB Search API v2: PROTAC ternary (VHL/CRBN), RNA-ligand, post-2025 antibody-antigen, pre-2021 vs post-2025 ligand complexes
    pdb_queries = {
        "protac_vhl_ternary": {
            "query": {"type": "terminal", "service": "full_text", "parameters": {"value": "PROTAC VHL ternary complex"}},
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": 50}},
        },
        "protac_crbn_ternary": {
            "query": {"type": "terminal", "service": "full_text", "parameters": {"value": "PROTAC cereblon CRBN ternary"}},
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": 50}},
        },
        "rna_small_molecule": {
            "query": {"type": "terminal", "service": "full_text", "parameters": {"value": "riboswitch small molecule ligand RNA"}},
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": 50}},
        },
        "antibody_post2025": {
            "query": {
                "type": "group",
                "logical_operator": "and",
                "nodes": [
                    {"type": "terminal", "service": "full_text", "parameters": {"value": "antibody antigen complex"}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.initial_release_date", "operator": "greater", "value": "2025-06-01T00:00:00Z"}},
                ],
            },
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": 50}},
        },
    }
    for name, qobj in pdb_queries.items():
        jobs.append(("POST_JSON", f"pdb/search_{name}.json", "https://search.rcsb.org/rcsbsearch/v2/query", "RCSB_PDB", qobj))

    # 9. PubChem PUG-REST: physicochemical properties for 16 compounds (natural products, salts vs parents, repurposing drugs)
    pc_names = [
        "quercetin", "curcumin", "berberine", "resveratrol", "metformin",
        "metformin hydrochloride", "sirolimus", "tamoxifen", "tamoxifen citrate",
        "fulvestrant", "olaparib", "venetoclax", "palbociclib", "dasatinib",
        "imatinib", "imatinib mesylate",
    ]
    for cname in pc_names:
        slug = cname.replace(" ", "_")
        url = (
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(cname)}"
            f"/property/MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,HeavyAtomCount,Complexity/JSON"
        )
        jobs.append(("GET", f"pubchem/prop_{slug}.json", url, "PubChem_PUG", None))

    # 10. Tahoe-100M Hugging Face Datasets Server API (live drug_metadata & cell_line_metadata)
    jobs.append((
        "GET",
        "tahoe100m/drug_metadata_100.json",
        "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=drug_metadata&split=train&offset=0&length=100",
        "Tahoe_100M_HF",
        None,
    ))
    jobs.append((
        "GET",
        "tahoe100m/cell_line_metadata_50.json",
        "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=cell_line_metadata&split=train&offset=0&length=50",
        "Tahoe_100M_HF",
        None,
    ))

    # 11. CPIC GitHub raw data, Graylab/FLAb GitHub raw antibody datasets, HARIBOSS GitHub raw CSV, HAGR DrugAge ZIP
    jobs.append((
        "GET",
        "cpic/cpic_gene_drug_pairs.csv",
        "https://raw.githubusercontent.com/cpicpgx/cpic-data/master/data/cpic_gene-drug_pairs.csv",
        "CPIC_PGx",
        None,
    ))
    jobs.append((
        "GET",
        "flab/flab_data_readme.md",
        "https://raw.githubusercontent.com/Graylab/FLAb/main/data/README.md",
        "FLAb_Antibodies",
        None,
    ))
    jobs.append((
        "GET",
        "flab/jain2017_polyreactivity.csv",
        "https://raw.githubusercontent.com/Graylab/FLAb/main/data/polyreactivity/jain2017biophysical_PSR.csv",
        "FLAb_Antibodies",
        None,
    ))
    jobs.append((
        "GET",
        "flab/jain2017_thermostability.csv",
        "https://raw.githubusercontent.com/Graylab/FLAb/main/data/thermostability/jain2017biophysical_Tm.csv",
        "FLAb_Antibodies",
        None,
    ))
    jobs.append((
        "GET",
        "hagr/drugage_dataset.zip",
        "https://genomics.senescence.info/drugs/dataset.zip",
        "HAGR_DrugAge",
        None,
    ))
    jobs.append((
        "GET",
        "dilirank/dilirank2_github.csv",
        "https://raw.githubusercontent.com/Nalysnyck/hepatox-noise/main/data/01_raw/dilirank2.csv",
        "FDA_DILIrank_2",
        None,
    ))
    return jobs


def main():
    t0 = time.time()
    jobs = build_jobs()
    print(f"Launching {len(jobs)} live public dataset fetches...")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        for res in ex.map(fetch_job, jobs):
            results.append(res)
    ok = [r for r in results if r["status"] == "OK"]
    err = [r for r in results if r["status"] != "OK"]
    total_bytes = sum(r["bytes"] for r in ok)
    # Build Merkle root over sorted file hashes
    leaf_hashes = sorted(f"{r['file']}:{r['sha256']}" for r in ok)
    merkle = hashlib.sha256("\n".join(leaf_hashes).encode("utf-8")).hexdigest()
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite": "EMOL07_R1",
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "n_fetched_ok": len(ok),
        "n_errors": len(err),
        "total_bytes": total_bytes,
        "merkle_root": merkle,
        "files": ok,
        "errors": err,
    }
    (RAW_DIR.parent / "ENTER-SHA256-MANIFEST.json").write_text(json.dumps(manifest, indent=2))
    print(f"Done in {time.time()-t0:.1f}s: {len(ok)}/{len(jobs)} OK ({total_bytes/1e6:.2f} MB), {len(err)} errors. Merkle={merkle[:20]}...")
    for e in err:
        print("  ERR:", e["file"], "->", e["status"][:100])


if __name__ == "__main__":
    main()
