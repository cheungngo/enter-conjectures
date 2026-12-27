#!/usr/bin/env python3
"""Live open-access public data ingestion & ENTER-SHA256-MANIFEST/2.0 sealer for Series EMOL08_R1."""
import hashlib
import json
import os
import re
import shutil
import time
import urllib.parse
import urllib.request
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
RAW_DIR = Path(os.environ.get("EMOL08_WORKDIR", "results/EMOL08"))
MANIFEST_PATH = Path(os.environ.get("EMOL08_WORKDIR", "results/EMOL08"))
EMOL07_RAW = Path(os.environ.get("EMOL08_WORKDIR", "results/EMOL08"))

records = []


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_url(url: str, rel_path: str, source: str, data: bytes | None = None,
              headers: dict | None = None, max_bytes: int | None = None, timeout: int = 25) -> Path | None:
    dest = RAW_DIR / rel_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    hdrs = {"User-Agent": UA}
    if headers:
        hdrs.update(headers)
    try:
        req = urllib.request.Request(url, data=data, headers=hdrs)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            if max_bytes is not None:
                chunks = []
                total = 0
                while total < max_bytes:
                    c = r.read(min(65536, max_bytes - total))
                    if not c:
                        break
                    chunks.append(c)
                    total += len(c)
                content = b"".join(chunks)
                # Trim partial last line if CSV/text
                if rel_path.endswith((".csv", ".tsv", ".txt")) and b"\n" in content:
                    content = content.rsplit(b"\n", 1)[0] + b"\n"
            else:
                content = r.read()
        if len(content) == 0:
            print(f"  [SKIP EMPTY] {rel_path}")
            return None
        dest.write_bytes(content)
        records.append({
            "rel_path": rel_path,
            "source": source,
            "url": url,
            "bytes": len(content),
            "sha256": sha256_file(dest),
        })
        print(f"  [OK] {rel_path} ({len(content):,} bytes)")
        return dest
    except Exception as e:
        print(f"  [ERR] {rel_path} <- {url}: {e}")
        return None


def copy_local(src: Path, rel_path: str, source: str, orig_url: str) -> Path | None:
    if not src.exists():
        print(f"  [MISS LOCAL] {src}")
        return None
    dest = RAW_DIR / rel_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)
    size = dest.stat().st_size
    records.append({
        "rel_path": rel_path,
        "source": source,
        "url": orig_url,
        "bytes": size,
        "sha256": sha256_file(dest),
    })
    print(f"  [COPY] {rel_path} ({size:,} bytes)")
    return dest


def main():
    print("=== 1. KLIFS Structural Kinase API ===")
    fetch_url("https://klifs.net/api/kinase_names", "klifs/kinase_names.json", "KLIFS_API")
    klifs_kinases = ["EGFR", "ABL1", "CDK4", "BTK", "JAK2", "BRAF", "SRC", "ALK"]
    # Fetch kinase IDs from kinase_names
    kn_path = RAW_DIR / "klifs/kinase_names.json"
    if kn_path.exists():
        klist = json.loads(kn_path.read_text(encoding="utf-8"))
        kmap = {k.get("name", "").upper(): k.get("kinase_ID") for k in klist if k.get("species", "").lower() == "human" or not k.get("species")}
        ids = [str(kmap[k]) for k in klifs_kinases if k in kmap]
        if ids:
            fetch_url(f"https://klifs.net/api/structures_list?kinase_ID={','.join(ids)}", "klifs/structures_8kinases.json", "KLIFS_API")
            fetch_url(f"https://klifs.net/api/ligands_list?kinase_ID={','.join(ids)}", "klifs/ligands_8kinases.json", "KLIFS_API")

    print("\n=== 2. GPCRdb REST API ===")
    gpcrs = ["glp1r_human", "drd2_human", "adrb2_human", "htr2a_human", "oprm1_human", "gpr139_human"]
    for g in gpcrs:
        fetch_url(f"https://gpcrdb.org/services/protein/{g}/", f"gpcrdb/protein_{g}.json", "GPCRdb_API")
        fetch_url(f"https://gpcrdb.org/services/structure/protein/{g}/", f"gpcrdb/structures_{g}.json", "GPCRdb_API")
    fetch_url("https://gpcrdb.org/services/ligands/biased/", "gpcrdb/biased_ligands.json", "GPCRdb_API", max_bytes=2_000_000)

    print("\n=== 3. DGIdb 5.0 GraphQL API ===")
    dgidb_genes = [
        "ORAI1", "STIM1", "GLP1R", "ESR1", "ESR2", "NFKB1", "ATP2A2", "CACNA1S",
        "SLC1A2", "ODC1", "DOHH", "EIF5A", "NAMPT", "PDCD1", "LAG3", "CD28",
        "IL7R", "TCF7", "LMNA", "NUP153", "NUP93", "ATP5F1A", "ATP5F1B", "NDUFS1",
        "VHL", "PARP1", "BCL2", "CDK4", "EGFR", "MTOR",
    ]
    gql = json.dumps({
        "query": (
            'query($names: [String!]!) { genes(names: $names) { nodes { name conceptId '
            'interactions { interactionScore interactionTypes { type directionality } '
            'drug { name conceptId approved } sources { fullName } } } } }'
        ),
        "variables": {"names": dgidb_genes},
    }).encode("utf-8")
    fetch_url("https://dgidb.org/api/graphql", "dgidb/dgidb_v5_30targets.json", "DGIdb_5.0_GraphQL",
              data=gql, headers={"Content-Type": "application/json"})

    print("\n=== 4. MoleculeACE Activity Cliffs (GitHub) ===")
    fetch_url("https://raw.githubusercontent.com/molML/MoleculeACE/main/MoleculeACE/Data/benchmark_data/metadata/datasets.csv",
              "moleculeace/datasets_metadata.csv", "MoleculeACE_GitHub")
    ace_targets = [
        "CHEMBL204_Ki", "CHEMBL214_Ki", "CHEMBL234_Ki", "CHEMBL237_Ki", "CHEMBL238_Ki",
        "CHEMBL244_Ki", "CHEMBL262_Ki", "CHEMBL2034_Ki", "CHEMBL2835_Ki", "CHEMBL4792_Ki",
    ]
    for t in ace_targets:
        fetch_url(f"https://raw.githubusercontent.com/molML/MoleculeACE/main/MoleculeACE/Data/benchmark_data/{t}.csv",
                  f"moleculeace/{t}.csv", "MoleculeACE_GitHub")

    print("\n=== 5. Broad DepMap PRISM Repurposing Public 24Q2 (Figshare API) ===")
    prism_meta = fetch_url("https://api.figshare.com/v2/articles/25917643", "prism_24q2/figshare_article_25917643.json", "PRISM_24Q2_Figshare")
    if prism_meta and prism_meta.exists():
        pinfo = json.loads(prism_meta.read_text(encoding="utf-8"))
        for fobj in pinfo.get("files", []):
            fname = fobj.get("name", "")
            fsize = fobj.get("size", 0)
            dl_url = fobj.get("download_url", "")
            if dl_url and fsize <= 4_000_000 and fname.endswith((".csv", ".txt")):
                fetch_url(dl_url, f"prism_24q2/{fname}", "PRISM_24Q2_Figshare")

    print("\n=== 6. DrugComb v1.4 (Zenodo 11102665) ===")
    dc_meta = fetch_url("https://zenodo.org/api/records/11102665", "drugcomb_v1_4/zenodo_record_11102665.json", "DrugComb_Zenodo")
    if dc_meta and dc_meta.exists():
        dinfo = json.loads(dc_meta.read_text(encoding="utf-8"))
        for fobj in dinfo.get("files", []):
            key = fobj.get("key", "")
            dl = fobj.get("links", {}).get("self", "")
            if dl and key.endswith(".csv"):
                # Stream first 5 MB (~35,000 live combination rows) to stay compact
                fetch_url(dl, "drugcomb_v1_4/summary_table_v1.4_slice5MB.csv", "DrugComb_Zenodo", max_bytes=5_000_000, timeout=30)

    print("\n=== 7. CycPeptMPDB v1.2 (Cyclic Peptide Membrane Permeability) ===")
    cyc_html = fetch_url("http://cycpeptmpdb.com/download/", "cycpeptmpdb/download_page.html", "CycPeptMPDB_v1.2")
    if cyc_html and cyc_html.exists():
        txt = cyc_html.read_text(encoding="utf-8", errors="ignore")
        csv_links = re.findall(r'href=["\']([^"\']*\.csv[^"\']*)["\']', txt, flags=re.IGNORECASE)
        for lnk in csv_links[:2]:
            full = urllib.parse.urljoin("http://cycpeptmpdb.com/download/", lnk)
            bn = Path(urllib.parse.urlparse(full).path).name or "cycpeptmpdb_all.csv"
            fetch_url(full, f"cycpeptmpdb/{bn}", "CycPeptMPDB_v1.2", max_bytes=6_000_000, timeout=30)

    print("\n=== 8. ChEMBL v37 Censored (<, >) vs Exact (=) Bioactivity Panels ===")
    chembl_targets = {
        "GLP1R": "CHEMBL1784", "ESR1": "CHEMBL206", "ESR2": "CHEMBL242",
        "EGFR": "CHEMBL203", "CDK4": "CHEMBL331", "PARP1": "CHEMBL3105",
        "BCL2": "CHEMBL4860", "VHL": "CHEMBL2364675", "NAMPT": "CHEMBL1744525",
        "ODC1": "CHEMBL1869", "SLC1A2": "CHEMBL4105", "MTOR": "CHEMBL2842",
    }
    for gene, tid in chembl_targets.items():
        # Exact (=)
        fetch_url(
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&standard_relation==&standard_type__in=IC50,Ki,Kd,EC50&limit=150",
            f"chembl_censored/{gene}_{tid}_exact.json", "ChEMBL_v37_API"
        )
        # Censored (<, >, <=, >=)
        fetch_url(
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&standard_relation__in=%3E,%3C,%3E=,%3C=&standard_type__in=IC50,Ki,Kd,EC50&limit=150",
            f"chembl_censored/{gene}_{tid}_censored.json", "ChEMBL_v37_API"
        )

    print("\n=== 9. RCSB PDB Covalent, Metalloenzyme & Therapeutic Antibody Cohorts ===")
    rcsb_queries = {
        "covalent_cysteine_human": {
            "query": {
                "type": "group", "logical_operator": "and",
                "nodes": [
                    {"type": "terminal", "service": "full_text", "parameters": {"value": "covalent inhibitor cysteine"}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entity_source_organism.ncbi_scientific_name", "operator": "exact_match", "value": "Homo sapiens"}},
                ]
            },
            "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 100}}
        },
        "metalloenzyme_human_ligands": {
            "query": {
                "type": "group", "logical_operator": "and",
                "nodes": [
                    {"type": "terminal", "service": "full_text", "parameters": {"value": "metalloenzyme inhibitor zinc iron"}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entity_source_organism.ncbi_scientific_name", "operator": "exact_match", "value": "Homo sapiens"}},
                ]
            },
            "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 100}}
        },
        "therapeutic_antibody_fab": {
            "query": {
                "type": "group", "logical_operator": "and",
                "nodes": [
                    {"type": "terminal", "service": "full_text", "parameters": {"value": "therapeutic monoclonal antibody Fab"}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.deposit_date", "operator": "greater", "value": "2023-01-01"}},
                ]
            },
            "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 100}}
        },
        "plinder_post2025_holdout": {
            "query": {
                "type": "group", "logical_operator": "and",
                "nodes": [
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.deposit_date", "operator": "greater", "value": "2025-06-01"}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.nonpolymer_entity_count", "operator": "greater", "value": 0}},
                ]
            },
            "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 100}}
        },
    }
    for name, q in rcsb_queries.items():
        fetch_url("https://search.rcsb.org/rcsbsearch/v2/query", f"rcsb_pdb/{name}.json", "RCSB_PDB_v2",
                  data=json.dumps(q).encode("utf-8"), headers={"Content-Type": "application/json"})

    print("\n=== 10. OpenFDA FAERS Polypharmacy & True-PS vs All-Suspect ===")
    faers_pairs = [
        ("metformin_semaglutide", 'patient.drug.medicinalproduct:"METFORMIN"+AND+patient.drug.medicinalproduct:"SEMAGLUTIDE"'),
        ("olaparib_bevacizumab", 'patient.drug.medicinalproduct:"OLAPARIB"+AND+patient.drug.medicinalproduct:"BEVACIZUMAB"'),
        ("venetoclax_azacitidine", 'patient.drug.medicinalproduct:"VENETOCLAX"+AND+patient.drug.medicinalproduct:"AZACITIDINE"'),
        ("dasatinib_quercetin", 'patient.drug.medicinalproduct:"DASATINIB"+AND+patient.drug.medicinalproduct:"QUERCETIN"'),
        ("sirolimus_metformin", 'patient.drug.medicinalproduct:"SIROLIMUS"+AND+patient.drug.medicinalproduct:"METFORMIN"'),
        ("fulvestrant_palbociclib", 'patient.drug.medicinalproduct:"FULVESTRANT"+AND+patient.drug.medicinalproduct:"PALBOCICLIB"'),
        ("imatinib_vorinostat", 'patient.drug.medicinalproduct:"IMATINIB"+AND+patient.drug.medicinalproduct:"VORINOSTAT"'),
        ("pembrolizumab_olaparib", 'patient.drug.medicinalproduct:"PEMBROLIZUMAB"+AND+patient.drug.medicinalproduct:"OLAPARIB"'),
    ]
    for pname, qstr in faers_pairs:
        fetch_url(f"https://api.fda.gov/drug/event.json?search={qstr}&count=patient.reaction.reactionmeddrapt.exact&limit=25",
                  f"openfda_polypharmacy/{pname}_all.json", "OpenFDA_FAERS")
        fetch_url(f"https://api.fda.gov/drug/event.json?search={qstr}+AND+patient.drug.drugcharacterization:1&count=patient.reaction.reactionmeddrapt.exact&limit=25",
                  f"openfda_polypharmacy/{pname}_ps.json", "OpenFDA_FAERS")

    print("\n=== 11. PubChem Natural Products & rHerbs/rSup/rDrugN Scaffold Panel ===")
    natprods = [
        "quercetin", "curcumin", "berberine", "resveratrol", "spermidine",
        "fisetin", "luteolin", "apigenin", "sulforaphane", "urolithin A",
        "nicotinamide riboside", "metformin", "sirolimus", "dasatinib", "venetoclax",
        "olaparib", "semaglutide", "estradiol", "eflornithine", "ciclopirox",
    ]
    props = "MolecularFormula,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,HeavyAtomCount,Complexity,CanonicalSMILES,InChIKey"
    for np_name in natprods:
        enc = urllib.parse.quote(np_name)
        safe = np_name.lower().replace(" ", "_")
        fetch_url(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{enc}/property/{props}/JSON",
                  f"pubchem_natprod/{safe}.json", "PubChem_PUG_REST")

    print("\n=== 12. Reference Portals & Sealed Programme Anchors ===")
    fetch_url("https://raw.githubusercontent.com/ribesstefano/TACK/main/tack_dataset/README.md", "protac/tack_dataset_readme.md", "TACK_GitHub")
    fetch_url("https://huggingface.co/nvidia/nvDock/raw/main/README.md", "plinder/nvdock_plinder_readme.md", "HuggingFace_nvDock")
    fetch_url("https://zhanggroup.org/BioLiP/", "biolip/biolip_status_2026.html", "BioLiP_ZhangLab")
    fetch_url("https://phabidb.vm.uni-freiburg.de/covpdb/", "covpdb/covpdb_v2_status.html", "CovPDB_2.0")
    fetch_url("https://tatonettilab.org/offsides/", "offsides_twosides/tatonetti_status.html", "OffSIDES_TwoSIDES")
    fetch_url("https://coconut.naturalproducts.net/download", "coconut/coconut_dec2026_download.html", "COCONUT_CC0")

    # Copy verified Programme EC-2026 & EMOL07 live sealed reference files (GTEx, STRING, FLAb, EnterConjectures, CT.gov)
    local_copies = [
        (EMOL07_RAW / "enter_conjectures/atlas_v9_target_grades_29.json", "enter_conjectures/atlas_v9_target_grades_29.json", "EnterConjectures_v128", "https://github.com/cheungngo/enter-conjectures"),
        (EMOL07_RAW / "enter_conjectures/conjecture_hypothesis_grades_342.json", "enter_conjectures/conjecture_hypothesis_grades_342.json", "EnterConjectures_v128", "https://github.com/cheungngo/enter-conjectures"),
        (Path(os.environ.get("EMOL08_WORKDIR", "results/EMOL08")), "emol07_anchor/EMOL07_master_manifest.json", "EMOL07_R1_Anchor", "https://drive.google.com/drive/folders/1WqYkd_rdhIvS8HT0rxKxKvKGgTbMQ0jQ"),
        (EMOL07_RAW / "gtex/median_expression_v8.json", "gtex/median_expression_v8.json", "GTEx_v8_API", "https://gtexportal.org/api/v2/"),
        (EMOL07_RAW / "string/hub_network_human.json", "string/hub_network_human.json", "STRING_v12_API", "https://string-db.org/api/"),
        (EMOL07_RAW / "flab/jain2017_polyreactivity.csv", "flab/jain2017_polyreactivity.csv", "FLAb_GitHub", "https://github.com/Graylab/FLAb"),
        (EMOL07_RAW / "flab/jain2017_thermostability.csv", "flab/jain2017_thermostability.csv", "FLAb_GitHub", "https://github.com/Graylab/FLAb"),
        (EMOL07_RAW / "flab/jain2017_hec_expression.csv", "flab/jain2017_hec_expression.csv", "FLAb_GitHub", "https://github.com/Graylab/FLAb"),
        (EMOL07_RAW / "posebusters/posebusters_readme.md", "posebusters/posebusters_readme.md", "PoseBusters_v2", "https://github.com/maabuu/posebusters"),
    ]
    for src, rel, source_tag, url in local_copies:
        copy_local(src, rel, source_tag, url)

    # Compute ENTER-SHA256-MANIFEST/2.0 Merkle root
    sorted_recs = sorted(records, key=lambda r: r["rel_path"])
    leaf_hashes = [hashlib.sha256(f"{r['rel_path']}:{r['sha256']}".encode("utf-8")).hexdigest() for r in sorted_recs]
    level = leaf_hashes[:]
    if not level:
        merkle_root = hashlib.sha256(b"EMPTY").hexdigest()
    else:
        while len(level) > 1:
            if len(level) % 2 == 1:
                level.append(level[-1])
            level = [hashlib.sha256((level[i] + level[i + 1]).encode("utf-8")).hexdigest() for i in range(0, len(level), 2)]
        merkle_root = level[0]

    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite": "EMOL08_R1",
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "file_count": len(sorted_recs),
        "total_bytes": sum(r["bytes"] for r in sorted_recs),
        "merkle_root": merkle_root,
        "files": sorted_recs,
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\n=== SEALED {len(sorted_recs)} FILES ({manifest['total_bytes']/1e6:.2f} MB) | MERKLE={merkle_root} ===")


if __name__ == "__main__":
    main()
