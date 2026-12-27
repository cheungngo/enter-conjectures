#!/usr/bin/env python3
"""EMOL11 Live Public Data Ingestion & ENTER-SHA256-MANIFEST/2.0 Sealer.
Zero synthetic biological observations; 100% live open-access public endpoints.
"""
import concurrent.futures
import hashlib
import json
import os
import shutil
import subprocess
import time
import urllib.request
import zipfile

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
EMOL11_RES_DIR = os.environ.get("EMOL11_RES_DIR", os.path.join(REPO_ROOT, "results", "EMOL11"))
RAW_DIR = os.environ.get("EMOL11_RAW_DIR", os.path.join(EMOL11_RES_DIR, "raw_data"))
os.makedirs(RAW_DIR, exist_ok=True)
os.makedirs(EMOL11_RES_DIR, exist_ok=True)
os.makedirs(os.path.join(EMOL11_RES_DIR, "figures"), exist_ok=True)
os.makedirs(os.path.join(REPO_ROOT, "tests", "EMOL11"), exist_ok=True)

OBSTRUCTIONS = []
DOWNLOADS = []


def fetch_curl(name: str, url: str, out_path: str, timeout: int = 40, max_bytes: int = 35_000_000):
    tmp_path = out_path + ".part"
    cmd = [
        "curl", "-sL", "--fail", "--max-time", str(timeout),
        "--max-filesize", str(max_bytes),
        "-A", UA, "-o", tmp_path, "-w", "%{http_code}", url,
    ]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 5)
        code = res.stdout.strip()
        if res.returncode == 0 and os.path.exists(tmp_path) and os.path.getsize(tmp_path) > 30:
            if out_path.endswith((".json", ".csv", ".tsv", ".txt", ".xml")):
                with open(tmp_path, "rb") as fh:
                    head = fh.read(200).lstrip().lower()
                if head.startswith(b"<!doctype html") or head.startswith(b"<html"):
                    os.remove(tmp_path)
                    return False, 0, f"HTML_INSTEAD_OF_DATA (HTTP {code})"
            os.replace(tmp_path, out_path)
            return True, os.path.getsize(out_path), f"HTTP {code}"
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        return False, 0, f"curl_rc={res.returncode} http={code}"
    except Exception as exc:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        return False, 0, str(exc)[:140]


def fetch_post_json(name: str, url: str, payload: dict, out_path: str, timeout: int = 25):
    try:
        req = urllib.request.Request(
            url,
            data=json.dumps(payload).encode("utf-8"),
            headers={"User-Agent": UA, "Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = resp.read()
        if len(data) > 20:
            with open(out_path, "wb") as fh:
                fh.write(data)
            return True, len(data), f"HTTP {resp.status}"
        return False, 0, "Empty response"
    except Exception as exc:
        return False, 0, str(exc)[:140]


def main():
    t0 = time.time()
    tasks = [
        # Track A: ProteinGym v1.3, MaveDB, SKEMPI 2.0
        ("proteingym_subs_ref", "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_substitutions.csv", "proteingym_DMS_substitutions.csv"),
        ("proteingym_indels_ref", "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_indels.csv", "proteingym_DMS_indels.csv"),
        ("proteingym_zenodo", "https://zenodo.org/api/records/13936340", "proteingym_zenodo_meta.json"),
        ("mavedb_zenodo", "https://zenodo.org/api/records/11201736", "mavedb_zenodo_meta.json"),
        ("skempi2_csv", "https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv", "skempi_v2.csv"),

        # Track B: GtoPdb, B3DB v1.1.1, FDA CiPA
        ("gtopdb_targets", "https://www.guidetopharmacology.org/DATA/targets_and_families.csv", "gtopdb_targets_and_families.csv"),
        ("gtopdb_ligands", "https://www.guidetopharmacology.org/DATA/ligands.csv", "gtopdb_ligands.csv"),
        ("gtopdb_interactions", "https://www.guidetopharmacology.org/DATA/interactions.csv", "gtopdb_interactions.csv"),
        ("gtopdb_peptides", "https://www.guidetopharmacology.org/DATA/peptides.csv", "gtopdb_peptides.csv"),
        ("b3db_classification", "https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_classification.tsv", "b3db_classification.tsv"),
        ("b3db_regression", "https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_regression.tsv", "b3db_regression.tsv"),
        ("cipa_readme", "https://raw.githubusercontent.com/FDA/CiPA/Model-Validation-2018/README.md", "fda_cipa_readme.md"),
        ("cipa_drug_list", "https://raw.githubusercontent.com/FDA/CiPA/Model-Validation-2018/Hill_fitting/data/drug_list.csv", "fda_cipa_drug_list.csv"),
        ("cipa_ic50_data", "https://raw.githubusercontent.com/FDA/CiPA/Model-Validation-2018/AP_simulation/data/drug_IC50.csv", "fda_cipa_ic50.csv"),

        # Track C: HAGR DrugAge, GenAge, CellAge, LongevityMap
        ("hagr_drugage_zip", "https://genomics.senescence.info/drugs/dataset.zip", "hagr_drugage.zip"),
        ("hagr_genage_human_zip", "https://genomics.senescence.info/genes/human_genes.zip", "hagr_genage_human.zip"),
        ("hagr_cellage_zip", "https://genomics.senescence.info/cells/cellAge.zip", "hagr_cellage.zip"),
        ("hagr_longevity_zip", "https://genomics.senescence.info/longevity/longevity_genes.zip", "hagr_longevity.zip"),

        # Track D: LOTUS, COCONUT & ChEMBL v37 Natural Products
        ("lotus_dataset_csv", "https://raw.githubusercontent.com/lotusnprod/lotus-processor/main/docs/dataset.csv", "lotus_processor_datasets.csv"),
        ("lotus_zenodo_5794106", "https://zenodo.org/api/records/5794106", "lotus_zenodo_meta.json"),
        ("coconut_zenodo_3778405", "https://zenodo.org/api/records/3778405", "coconut_zenodo_meta.json"),
        ("chembl_natural_products_p1", "https://www.ebi.ac.uk/chembl/api/data/molecule.json?natural_product=1&limit=250&offset=0", "chembl_natural_products_p1.json"),
        ("chembl_natural_products_p2", "https://www.ebi.ac.uk/chembl/api/data/molecule.json?natural_product=1&limit=250&offset=250", "chembl_natural_products_p2.json"),

        # Track E: PrimeKG-Plus (July 2026), Orphadata (July 2026), Broad Drug Repurposing Hub
        ("primekg_plus_readme", "https://raw.githubusercontent.com/DSDD-UCPH/PrimeKG-Plus/main/README.md", "primekg_plus_readme.md"),
        ("primekg_plus_zenodo", "https://zenodo.org/api/records/20796545", "primekg_plus_zenodo_meta.json"),
        ("primekg_orig_readme", "https://raw.githubusercontent.com/mims-harvard/PrimeKG/main/README.md", "primekg_orig_readme.md"),
        ("orphadata_en_product6", "https://www.orphadata.com/data/xml/en_product6.xml", "orphadata_en_product6.xml"),
        ("broad_repurposing_drugs", "https://s3.amazonaws.com/data.clue.io/repurposing/downloads/repurposing_drugs_20200324.txt", "broad_repurposing_drugs.txt"),
        ("broad_repurposing_samples", "https://s3.amazonaws.com/data.clue.io/repurposing/downloads/repurposing_samples_20200324.txt", "broad_repurposing_samples.txt"),

        # Track F: HARIBOSS RNA-Small Molecule Pockets
        ("hariboss_clean_csv", "https://raw.githubusercontent.com/LinTzuTang/hariboss/main/hariboss_clean_20240621_error_revised_non_rnasm_removed_rrna_removed.csv", "hariboss_clean_rna_sm.csv"),
        ("hariboss_zenodo", "https://zenodo.org/api/records/591637", "hariboss_zenodo_meta.json"),
    ]

    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = {}
        for name, url, fname in tasks:
            futs[ex.submit(fetch_curl, name, url, os.path.join(RAW_DIR, fname))] = (name, url, fname)
        for fut in concurrent.futures.as_completed(futs):
            name, url, fname = futs[fut]
            ok, nbytes, detail = fut.result()
            if ok:
                DOWNLOADS.append({"name": name, "file": fname, "url": url, "bytes": nbytes, "status": detail})
            else:
                OBSTRUCTIONS.append({"name": name, "url": url, "reason": detail})

    # Live MaveDB API v1 search for key druggable & Atlas v9 genes + download 2 live score-set CSVs
    for gene in ["TP53", "BRCA1", "PTEN", "CYP2C9"]:
        ok, nbytes, detail = fetch_post_json(
            f"mavedb_search_{gene}",
            "https://api.mavedb.org/api/v1/score-sets/search",
            {"text": gene, "limit": 15, "offset": 0},
            os.path.join(RAW_DIR, f"mavedb_search_{gene}.json"),
        )
        if ok:
            DOWNLOADS.append({"name": f"mavedb_search_{gene}", "file": f"mavedb_search_{gene}.json", "url": "https://api.mavedb.org/api/v1/score-sets/search", "bytes": nbytes, "status": detail})
        else:
            OBSTRUCTIONS.append({"name": f"mavedb_search_{gene}", "url": "https://api.mavedb.org/api/v1/score-sets/search", "reason": detail})

    # Download live MaveDB score CSV for a classic BRCA1/TP53 URN if found in search
    for gene in ["TP53", "BRCA1"]:
        sp = os.path.join(RAW_DIR, f"mavedb_search_{gene}.json")
        if os.path.exists(sp):
            try:
                sd = json.load(open(sp))
                ss = sd.get("scoreSets", [])
                if ss:
                    urn = ss[0].get("urn")
                    if urn:
                        url = f"https://api.mavedb.org/api/v1/score-sets/{urn}/scores"
                        ok, nb, det = fetch_curl(f"mavedb_scores_{gene}", url, os.path.join(RAW_DIR, f"mavedb_scores_{gene}.csv"), timeout=25)
                        if ok:
                            DOWNLOADS.append({"name": f"mavedb_scores_{gene}", "file": f"mavedb_scores_{gene}.csv", "url": url, "bytes": nb, "status": det})
                        else:
                            OBSTRUCTIONS.append({"name": f"mavedb_scores_{gene}", "url": url, "reason": det})
            except Exception as exc:
                OBSTRUCTIONS.append({"name": f"mavedb_scores_{gene}", "reason": str(exc)[:100]})

    # Live RCSB PDB Search API v2 for RNA-small molecule complexes (Track F)
    rcsb_rna_q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_RNA", "operator": "greater", "value": 0}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.nonpolymer_entity_count", "operator": "greater", "value": 0}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_protein", "operator": "equals", "value": 0}},
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 150}},
    }
    ok, nb, det = fetch_post_json("rcsb_rna_small_mol", "https://search.rcsb.org/rcsbsearch/v2/query", rcsb_rna_q, os.path.join(RAW_DIR, "rcsb_rna_small_mol.json"))
    if ok:
        DOWNLOADS.append({"name": "rcsb_rna_small_mol", "file": "rcsb_rna_small_mol.json", "url": "https://search.rcsb.org/rcsbsearch/v2/query", "bytes": nb, "status": det})
    else:
        OBSTRUCTIONS.append({"name": "rcsb_rna_small_mol", "reason": det})

    # Extract HAGR zip archives cleanly into RAW_DIR
    for zname in ["hagr_drugage.zip", "hagr_genage_human.zip", "hagr_cellage.zip", "hagr_longevity.zip"]:
        zp = os.path.join(RAW_DIR, zname)
        if os.path.exists(zp) and zipfile.is_zipfile(zp):
            with zipfile.ZipFile(zp) as zf:
                for member in zf.namelist():
                    if member.endswith((".csv", ".tsv", ".txt")) and not member.startswith("__MACOSX"):
                        out_name = zname.replace(".zip", "_") + os.path.basename(member)
                        with zf.open(member) as src, open(os.path.join(RAW_DIR, out_name), "wb") as dst:
                            shutil.copyfileobj(src, dst)

    # Copy sealed cross-series lineage files from EMOL10 (gnomAD v4.1.1, SIDER 4.1, enter-conjectures v128, EMOL10 manifest & TRACE 2.0)
    lineage_files = [
        (os.path.join(REPO_ROOT, "results", "EMOL10", "PUBLIC_DATA_MANIFEST.json"), "lineage_manifest_emol10.json"),
        (os.path.join(REPO_ROOT, "results", "EMOL10", "EMOL10_trace_v2_snapshot.json"), "lineage_emol10_trace_v2.json"),
        (os.path.join(REPO_ROOT, "README.md"), "lineage_enter_conjectures_v128_readme.md"),
        (os.path.join(os.environ.get("EMOL10_RAW_DIR", os.path.join(REPO_ROOT, "results", "EMOL10", "raw_data")), "gnomad_v4.1_canonical_constraint.tsv.gz"), "lineage_gnomad_v4.1_canonical_constraint.tsv.gz"),
        (os.path.join(os.environ.get("EMOL10_RAW_DIR", os.path.join(REPO_ROOT, "results", "EMOL10", "raw_data")), "sider_meddra_freq.tsv.gz"), "lineage_sider_meddra_freq.tsv.gz"),
        (os.path.join(os.environ.get("EMOL10_RAW_DIR", os.path.join(REPO_ROOT, "results", "EMOL10", "raw_data")), "sider_drug_names.tsv"), "lineage_sider_drug_names.tsv"),
    ]
    for src, dst_name in lineage_files:
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(RAW_DIR, dst_name))
            DOWNLOADS.append({"name": dst_name, "file": dst_name, "url": "local_sealed_lineage_emol10", "bytes": os.path.getsize(src), "status": "LINEAGE_COPY"})

    # Seal ENTER-SHA256-MANIFEST/2.0
    entries = []
    for fname in sorted(os.listdir(RAW_DIR)):
        fpath = os.path.join(RAW_DIR, fname)
        if not os.path.isfile(fpath) or fname == "manifest_emol11.json":
            continue
        h = hashlib.sha256()
        with open(fpath, "rb") as fh:
            for ch in iter(lambda: fh.read(65536), b""):
                h.update(ch)
        entries.append({"file": fname, "bytes": os.path.getsize(fpath), "sha256": h.hexdigest()})

    merkle_root = hashlib.sha256("".join(e["sha256"] for e in entries).encode("utf-8")).hexdigest()
    total_bytes = sum(e["bytes"] for e in entries)
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite": "EMOL11_R1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "file_count": len(entries),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 3),
        "merkle_root": merkle_root,
        "open_obstructions_count": len(OBSTRUCTIONS),
        "open_obstructions": OBSTRUCTIONS,
        "files": entries,
    }
    with open(os.path.join(RAW_DIR, "manifest_emol11.json"), "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    print(f"=== EMOL11 INGESTION COMPLETE in {time.time()-t0:.1f}s ===")
    print(f"Sealed files: {len(entries)} ({manifest['total_mb']:.2f} MB) | Merkle: {merkle_root}")
    print(f"OK: {len(DOWNLOADS)} | Obstructions: {len(OBSTRUCTIONS)}")
    for obs in OBSTRUCTIONS:
        print("  OBSTRUCTION:", obs["name"], "->", obs["reason"])


if __name__ == "__main__":
    main()
