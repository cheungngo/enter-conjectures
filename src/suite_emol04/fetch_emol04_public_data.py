#!/usr/bin/env python3
"""
Programme EC-2026 Series EMOL04 (EMOL04_R1) — Live Open-Access Public Data Harvester
Strictly PUBLIC_DATA_ONLY = True, SHA-256 sealed into cache/PUBLIC_DATA_MANIFEST.json.
Unavailable or license-restricted endpoints are explicitly logged as Lifted.missing.
"""
import hashlib
import json
import os
import sys
import time
import urllib.request
import urllib.parse
import urllib.error
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone

BASE_DIR = "<repo_root>/results/EMOL04"
CACHE_DIR = os.path.join(BASE_DIR, "cache")
os.makedirs(CACHE_DIR, exist_ok=True)

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

def fetch_url(name, url, relpath, timeout=35, post_json=None, max_bytes=25_000_000):
    out_path = os.path.join(CACHE_DIR, relpath)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
        return {
            "name": name, "relpath": relpath, "url": url, "status": "CACHED",
            "bytes": os.path.getsize(out_path), "sha256": sha256_file(out_path)
        }
    headers = {"User-Agent": UA}
    data = None
    if post_json is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(post_json).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            total = 0
            with open(out_path, "wb") as f:
                while True:
                    chunk = resp.read(65536)
                    if not chunk:
                        break
                    total += len(chunk)
                    if total > max_bytes:
                        f.close()
                        os.remove(out_path)
                        return {
                            "name": name, "relpath": relpath, "url": url,
                            "status": "LIFTED_MISSING",
                            "reason": f"EXCEEDS_MAX_BYTES_{max_bytes}"
                        }
                    f.write(chunk)
        if os.path.getsize(out_path) == 0:
            os.remove(out_path)
            return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING", "reason": "EMPTY_RESPONSE"}
        return {
            "name": name, "relpath": relpath, "url": url, "status": "DOWNLOADED",
            "bytes": os.path.getsize(out_path), "sha256": sha256_file(out_path)
        }
    except Exception as e:
        if os.path.exists(out_path):
            try:
                os.remove(out_path)
            except OSError:
                pass
        return {
            "name": name, "relpath": relpath, "url": url,
            "status": "LIFTED_MISSING", "reason": str(e)[:180]
        }

def main():
    t0 = time.time()
    tasks = []

    # 1. DS-01: FLAb clinical antibody developability (Graylab/FLAb)
    tasks.append(("flab_repo_tree", "https://api.github.com/repos/Graylab/FLAb/git/trees/main?recursive=1", "flab/flab_tree.json"))
    tasks.append(("flab_data_readme", "https://raw.githubusercontent.com/Graylab/FLAb/main/data/README.md", "flab/data_README.md"))

    # 2. DS-02: SAbDab / Thera-SAbDab + RCSB PDB antibodies & nanobodies
    tasks.append(("therasabdab_summary", "https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/summary/", "sabdab/therasabdab_summary.txt"))
    ab_pdbs = {
        "4CMH": "CD38_daratumumab_fab", "6PE8": "CD40_antibody", "3SQO": "PCSK9_evolocumab_fab",
        "6Y6C": "TREM2_antibody", "5VNV": "VHH_nanobody_1", "6B20": "VHH_nanobody_2",
        "7JOO": "VHH_nanobody_3", "7D2Z": "VHH_nanobody_4", "1MEL": "VHH_lysozyme_cleft",
        "1JTP": "IgG_Fab_lysozyme"
    }
    for pdb_id, label in ab_pdbs.items():
        tasks.append((f"pdb_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb", f"pdb/biologics/{pdb_id}_{label}.pdb"))
        tasks.append((f"pdb_meta_{pdb_id}", f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", f"pdb/biologics/{pdb_id}_meta.json"))

    # 3. DS-03 & DS-04: SKEMPI 2.0 & AB-Bind
    tasks.append(("skempi_v2", "https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv", "skempi/skempi_v2.csv"))
    tasks.append(("abbind_tree", "https://api.github.com/repos/sarahsirin/AB-Bind-Database/contents", "abbind/repo_contents.json"))
    tasks.append(("abbind_csv", "https://raw.githubusercontent.com/sarahsirin/AB-Bind-Database/master/AB-Bind_S645.csv", "abbind/AB-Bind_S645.csv"))

    # 4. DS-05: VDJdb (antigenomics/vdjdb-db)
    tasks.append(("vdjdb_releases", "https://api.github.com/repos/antigenomics/vdjdb-db/releases/latest", "vdjdb/latest_release.json"))
    tasks.append(("vdjdb_chunk_pmid37133356", "https://raw.githubusercontent.com/antigenomics/vdjdb-db/master/chunks/PMID_37133356.tsv", "vdjdb/PMID_37133356.tsv"))
    tasks.append(("vdjdb_chunk_doi2025", "https://raw.githubusercontent.com/antigenomics/vdjdb-db/master/chunks/DOI_10.64898_2025.12.19.695506.tsv", "vdjdb/DOI_10.64898_2025.12.19.695506.tsv"))

    # 5. DS-06: CryptoBench & Apo/Holo Cryptic Pocket PDB pairs
    tasks.append(("cryptobench_tree", "https://api.github.com/repos/skrhakv/CryptoBench/git/trees/master?recursive=1", "cryptobench/tree.json"))
    tasks.append(("cryptobench_readme", "https://raw.githubusercontent.com/skrhakv/CryptoBench/master/README.md", "cryptobench/README.md"))
    cryptic_pdbs = [
        ("1JWP", "TEM1_apo"), ("1PZO", "TEM1_holo_cryptic"),
        ("1M47", "IL2_apo"), ("1M48", "IL2_holo_cryptic"),
        ("4OBE", "KRAS_apo"), ("6OIM", "KRAS_G12C_holo_cryptic"),
        ("2HNP", "PTP1B_apo"), ("1T49", "PTP1B_holo_allosteric"),
        ("1R2D", "BCLXL_apo"), ("2YXJ", "BCLXL_holo_cryptic")
    ]
    for pdb_id, label in cryptic_pdbs:
        tasks.append((f"cryptic_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb", f"pdb/cryptic/{pdb_id}_{label}.pdb"))

    # 6. DS-07: Fragalysis / XChem Open Fragment Troves
    tasks.append(("fragalysis_targets", "https://fragalysis.diamond.ac.uk/api/targets/", "xchem/fragalysis_targets.json"))
    # RCSB Search v2 for XChem fragment-screened structures
    xchem_query = {
        "query": {"type": "terminal", "service": "full_text", "parameters": {"value": "XChem fragment"}},
        "request_options": {"paginate": {"start": 0, "rows": 250}},
        "return_type": "entry"
    }
    tasks.append(("rcsb_xchem_search", "https://search.rcsb.org/rcsbsearch/v2/query", "xchem/rcsb_xchem_entries.json"))

    # 7. DS-08: HARIBOSS / RNA-binding small molecules
    tasks.append(("hariboss_tree", "https://api.github.com/repos/LinTzuTang/hariboss/git/trees/main?recursive=1", "rna/hariboss_tree.json"))
    tasks.append(("smartbind_tree", "https://api.github.com/repos/AIDD-LiLab/SMARTBind/git/trees/main?recursive=1", "rna/smartbind_tree.json"))
    # RCSB PDB RNA-ligand complexes
    rna_pdbs = ["1F27", "1Q8N", "2GDI", "3D2V", "4FE5", "5BTP", "6U8D", "7EOP"]
    for pdb_id in rna_pdbs:
        tasks.append((f"rna_pdb_{pdb_id}", f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", f"rna/pdb_{pdb_id}_meta.json"))
        tasks.append((f"rna_nonpoly_{pdb_id}", f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb_id}/1", f"rna/pdb_{pdb_id}_nonpoly.json"))

    # 8. DS-09: Open RCSB PDB PROTAC Ternary Complexes (PROTAC-DB quarantined under SEP-009)
    protac_pdbs = ["5T35", "6BOY", "6BN7", "6HAX", "7JTO", "6SIS"]
    for pdb_id in protac_pdbs:
        tasks.append((f"protac_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb", f"pdb/protac/{pdb_id}.pdb"))
        tasks.append((f"protac_meta_{pdb_id}", f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", f"pdb/protac/{pdb_id}_meta.json"))

    # 9. DS-10: ProteinGym v1.3 metadata & 217-assay benchmark CSVs
    tasks.append(("proteingym_dms_ref", "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_substitutions.csv", "proteingym/DMS_substitutions.csv"))
    tasks.append(("proteingym_clin_ref", "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/clinical_substitutions.csv", "proteingym/clinical_substitutions.csv"))
    tasks.append(("proteingym_spearman", "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/benchmarks/DMS_zero_shot/substitutions/Spearman/DMS_substitutions_Spearman_merged.csv", "proteingym/DMS_substitutions_Spearman_merged.csv"))
    tasks.append(("proteingym_auc", "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/benchmarks/DMS_zero_shot/substitutions/AUC/DMS_substitutions_AUC_merged.csv", "proteingym/DMS_substitutions_AUC_merged.csv"))
    tasks.append(("proteingym_zenodo_meta", "https://zenodo.org/api/records/13936340", "proteingym/zenodo_13936340.json"))

    # 10. DS-11: Tsuboyama Mega-Scale Stability (Zenodo 7992926)
    tasks.append(("tsuboyama_zenodo_meta", "https://zenodo.org/api/records/7992926", "tsuboyama/zenodo_7992926.json"))
    tasks.append(("tsuboyama_fig_tables", "https://zenodo.org/api/records/7992926/files/Data_tables_for_figs.zip/content", "tsuboyama/Data_tables_for_figs.zip"))

    # 11. DS-12: CIViC Nightly TSVs (CC0) + Oncology Resistance Holo PDBs
    tasks.append(("civic_evidence", "https://civicdb.org/downloads/nightly/nightly-ClinicalEvidenceSummaries.tsv", "civic/nightly-ClinicalEvidenceSummaries.tsv"))
    tasks.append(("civic_variants", "https://civicdb.org/downloads/nightly/nightly-VariantSummaries.tsv", "civic/nightly-VariantSummaries.tsv"))
    tasks.append(("civic_assertions", "https://civicdb.org/downloads/nightly/nightly-AssertionSummaries.tsv", "civic/nightly-AssertionSummaries.tsv"))
    onc_pdbs = [
        ("4HJO", "EGFR_erlotinib"), ("2HYY", "ABL1_imatinib"), ("2XP2", "ALK_crizotinib"),
        ("3OG7", "BRAF_vemurafenib"), ("5P9J", "BTK_ibrutinib"), ("4JPS", "PIK3CA_alpelisib"), ("3ERT", "ESR1_tamoxifen")
    ]
    for pdb_id, label in onc_pdbs:
        tasks.append((f"onc_{pdb_id}", f"https://files.rcsb.org/download/{pdb_id}.pdb", f"pdb/oncology/{pdb_id}_{label}.pdb"))

    # 12. DS-13: SAMPL6 Experimental pKa & logP
    tasks.append(("sampl6_pka", "https://raw.githubusercontent.com/samplchallenges/SAMPL6/master/physical_properties/pKa/experimental_data/SAMPL6_experimental_pkas.csv", "sampl6/SAMPL6_experimental_pkas.csv"))
    tasks.append(("sampl6_logp", "https://raw.githubusercontent.com/samplchallenges/SAMPL6/master/physical_properties/logP/experimental_data/SAMPL6_experimental_logP.csv", "sampl6/SAMPL6_experimental_logP.csv"))
    tasks.append(("sampl6_pka_smiles", "https://raw.githubusercontent.com/samplchallenges/SAMPL6/master/physical_properties/pKa/molecule_ID_and_SMILES.csv", "sampl6/molecule_ID_and_SMILES.csv"))

    # 13. DS-14: AqSolDB (Harvard Dataverse 10.7910/DVN/OVHAW8)
    tasks.append(("aqsoldb_dv_meta", "https://dataverse.harvard.edu/api/datasets/:persistentId/?persistentId=doi:10.7910/DVN/OVHAW8", "aqsoldb/dataverse_meta.json"))
    tasks.append(("aqsoldb_gh_tree", "https://api.github.com/repos/mcsorkun/AqSolDB/git/trees/master?recursive=1", "aqsoldb/gh_tree.json"))

    # 14. DS-15: B3DB v1.1.1 (CC0-1.0)
    tasks.append(("b3db_class", "https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_classification.tsv", "b3db/B3DB_classification.tsv"))
    tasks.append(("b3db_reg", "https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_regression.tsv", "b3db/B3DB_regression.tsv"))

    # 15. DS-16: OpenFF Protein-Ligand Benchmark (FEP Congeneric Series)
    tasks.append(("openff_plb_tree", "https://api.github.com/repos/openforcefield/protein-ligand-benchmark/git/trees/main?recursive=1", "openff_plb/tree.json"))

    # 16. DS-17: JUMP Cell Painting metadata
    tasks.append(("jump_profile_index", "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/manifests/profile_index.json", "jump/profile_index.json"))
    tasks.append(("jump_compound_meta", "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/compound.csv.gz", "jump/compound.csv.gz"))
    tasks.append(("jump_crispr_meta", "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/crispr.csv.gz", "jump/crispr.csv.gz"))

    # 17. DS-18: DrugComb / JointSyn (O'Neil & NCI-ALMANAC synergy)
    tasks.append(("jointsyn_tree", "https://api.github.com/repos/LiHongCSBLab/JointSyn/git/trees/main?recursive=1", "drugcomb/jointsyn_tree.json"))
    tasks.append(("drugcomb_api_summary", "https://api.drugcomb.fimm.fi/summary", "drugcomb/drugcomb_api_summary.json"))

    # 18. DS-19: Zimmermann et al. Nature 2019 (Microbiome Drug Metabolism)
    tasks.append(("zimmermann_pmc_meta", "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:31158845&format=json&resultType=core", "microbiome/zimmermann_epmc.json"))
    tasks.append(("zimmermann_supp_t2", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1291-3/MediaObjects/41586_2019_1291_MOESM3_ESM.xlsx", "microbiome/41586_2019_1291_MOESM3_ESM.xlsx"))
    tasks.append(("zimmermann_supp_t4", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1291-3/MediaObjects/41586_2019_1291_MOESM5_ESM.xlsx", "microbiome/41586_2019_1291_MOESM5_ESM.xlsx"))

    # 19. DS-20: OnSIDES v3.2.1 (Four-Agency Label ADEs)
    tasks.append(("onsides_release", "https://api.github.com/repos/tatonetti-lab/onsides/releases/latest", "onsides/latest_release.json"))
    tasks.append(("onsides_readme", "https://raw.githubusercontent.com/tatonetti-lab/onsides/main/README.md", "onsides/README.md"))

    # 20. DS-21: PrimeKG (Harvard Dataverse)
    tasks.append(("primekg_dv_meta", "https://dataverse.harvard.edu/api/datasets/:persistentId/?persistentId=doi:10.7910/DVN/IXA7BM", "primekg/dataverse_meta.json"))
    tasks.append(("primekg_drug_feat", "https://dataverse.harvard.edu/api/access/datafile/6180618", "primekg/drug_features.csv"))
    tasks.append(("primekg_disease_feat", "https://dataverse.harvard.edu/api/access/datafile/6180619", "primekg/disease_features.csv"))

    # 21. DS-22: FDA Orange Book + ChEMBL FDA mechanisms + Europe PMC 2025-2026
    tasks.append(("fda_orange_book", "https://www.fda.gov/media/76860/download", "orange_book/EOBZIP.zip"))
    tasks.append(("chembl_fda_drugs", "https://www.ebi.ac.uk/chembl/api/data/molecule.json?max_phase=4&molecule_type=Small%20molecule&limit=500", "chembl/fda_small_molecules_500.json"))
    tasks.append(("chembl_mechanisms", "https://www.ebi.ac.uk/chembl/api/data/mechanism.json?limit=500", "chembl/mechanisms_500.json"))

    epmc_queries = {
        "antibody_developability": "antibody developability polyreactivity AC-SINS PUB_YEAR:[2024 TO 2026]",
        "cryptic_pockets": "\"cryptic pocket\" allosteric drug discovery PUB_YEAR:[2024 TO 2026]",
        "rna_small_molecule": "\"RNA-targeting\" \"small molecule\" binding PUB_YEAR:[2024 TO 2026]",
        "dms_stability": "\"deep mutational scanning\" folding stability ddG PUB_YEAR:[2024 TO 2026]",
        "microbiome_drug": "\"gut microbiome\" \"drug metabolism\" biotransformation PUB_YEAR:[2024 TO 2026]",
        "onsides_pharmacovigilance": "OnSIDES OR \"adverse drug\" label extraction FDA EMA PUB_YEAR:[2024 TO 2026]",
        "green_solvents": "\"solvent selection guide\" pharmaceutical green chemistry PUB_YEAR:[2024 TO 2026]",
        "fep_congeneric": "\"free energy perturbation\" congeneric series benchmark PUB_YEAR:[2024 TO 2026]",
    }
    for k, q in epmc_queries.items():
        u = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={urllib.parse.quote(q)}&format=json&pageSize=35"
        tasks.append((f"epmc_{k}", u, f"epmc/{k}.json"))

    # Execute parallel downloads
    results = []
    # Handle POST task separately
    post_res = fetch_url("rcsb_xchem_search", "https://search.rcsb.org/rcsbsearch/v2/query", "xchem/rcsb_xchem_entries.json", post_json=xchem_query)
    results.append(post_res)
    tasks = [t for t in tasks if t[0] != "rcsb_xchem_search"]

    with ThreadPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(fetch_url, n, u, p) for (n, u, p) in tasks]
        for fut in as_completed(futs):
            results.append(fut.result())

    # Second-stage targeted fetches using discovered tree/metadata files
    stage2 = []
    # FLAb CSVs from tree
    flab_tree_p = os.path.join(CACHE_DIR, "flab/flab_tree.json")
    if os.path.exists(flab_tree_p):
        tree = json.load(open(flab_tree_p)).get("tree", [])
        csvs = [item["path"] for item in tree if item["path"].startswith("data/") and item["path"].endswith(".csv")]
        jain_csvs = [p for p in csvs if "jain2017" in p.lower()][:12]
        for p in jain_csvs:
            fname = os.path.basename(p)
            stage2.append((f"flab_{fname}", f"https://raw.githubusercontent.com/Graylab/FLAb/main/{p}", f"flab/csvs/{fname}"))

    # OpenFF PLB ligands.yml for congeneric series
    plb_tree_p = os.path.join(CACHE_DIR, "openff_plb/tree.json")
    if os.path.exists(plb_tree_p):
        tree = json.load(open(plb_tree_p)).get("tree", [])
        ymls = [item["path"] for item in tree if item["path"].endswith("ligands.yml")][:12]
        for p in ymls:
            target = p.split("/")[-2]
            stage2.append((f"plb_{target}", f"https://raw.githubusercontent.com/openforcefield/protein-ligand-benchmark/main/{p}", f"openff_plb/{target}_ligands.yml"))

    # AqSolDB direct file from Dataverse metadata
    aq_meta_p = os.path.join(CACHE_DIR, "aqsoldb/dataverse_meta.json")
    if os.path.exists(aq_meta_p):
        try:
            dm = json.load(open(aq_meta_p))
            for fobj in dm.get("data", {}).get("latestVersion", {}).get("files", []):
                lbl = fobj.get("label", "")
                fid = fobj.get("dataFile", {}).get("id")
                if "curated-solubility-dataset" in lbl and fid:
                    stage2.append(("aqsoldb_curated_csv", f"https://dataverse.harvard.edu/api/access/datafile/{fid}", "aqsoldb/curated-solubility-dataset.csv"))
        except Exception:
            pass

    # HARIBOSS CSV from tree
    hb_tree_p = os.path.join(CACHE_DIR, "rna/hariboss_tree.json")
    if os.path.exists(hb_tree_p):
        tree = json.load(open(hb_tree_p)).get("tree", [])
        for item in tree:
            if item["path"].endswith(".csv") or item["path"].endswith(".tsv"):
                fn = os.path.basename(item["path"])
                stage2.append((f"hariboss_{fn}", f"https://raw.githubusercontent.com/LinTzuTang/hariboss/main/{item['path']}", f"rna/hariboss_{fn}"))

    # CryptoBench data files from tree
    cb_tree_p = os.path.join(CACHE_DIR, "cryptobench/tree.json")
    if os.path.exists(cb_tree_p):
        tree = json.load(open(cb_tree_p)).get("tree", [])
        for item in tree:
            if item["path"].endswith((".json", ".csv", ".tsv")) and item.get("size", 0) < 5_000_000:
                fn = os.path.basename(item["path"])
                stage2.append((f"cryptobench_{fn}", f"https://raw.githubusercontent.com/skrhakv/CryptoBench/master/{item['path']}", f"cryptobench/{fn}"))

    # Open Targets v4 GraphQL for EMOL04 oncology/immune/healthspan targets
    ot_targets = {
        "EGFR": "ENSG00000146648", "KRAS": "ENSG00000133703", "ABL1": "ENSG00000097007",
        "ALK": "ENSG00000171094", "BRAF": "ENSG00000157764", "BTK": "ENSG00000010671",
        "PIK3CA": "ENSG00000121879", "ESR1": "ENSG00000091831", "TP53": "ENSG00000141510",
        "BRCA1": "ENSG00000012048", "PTEN": "ENSG00000171862", "CD38": "ENSG00000004468",
        "CD40": "ENSG00000101017", "IL6R": "ENSG00000160712", "PCSK9": "ENSG00000169174",
        "TREM2": "ENSG00000095970", "MTOR": "ENSG00000198793", "SARM1": "ENSG00000004139",
        "MAPT": "ENSG00000186868", "BCL2L1": "ENSG00000171552"
    }
    ot_q = """query($id: String!){ target(ensemblId: $id){ id approvedSymbol tractability{ label modality value } associatedDiseases(page:{index:0,size:5}){ count rows{ score disease{ name } } } knownDrugs(size:20){ count rows{ drug{ name maximumClinicalTrialPhase drugType } } } } }"""
    for sym, ens in ot_targets.items():
        res = fetch_url(f"ot_{sym}", "https://api.platform.opentargets.org/api/v4/graphql", f"opentargets/{sym}.json",
                        post_json={"query": ot_q, "variables": {"id": ens}})
        results.append(res)

    if stage2:
        with ThreadPoolExecutor(max_workers=8) as ex:
            futs = [ex.submit(fetch_url, n, u, p) for (n, u, p) in stage2]
            for fut in as_completed(futs):
                results.append(fut.result())

    # Quarantine explicit PROTAC-DB entry under SEP-009
    results.append({
        "name": "protac_db_quarantined",
        "relpath": None,
        "url": "https://cadd.zju.edu.cn/protacdb/downloads",
        "status": "LIFTED_MISSING",
        "reason": "SEP-009_LICENSE_QUARANTINE_CLICKTHROUGH_NO_REDISTRIBUTION"
    })

    ok = [r for r in results if r["status"] in ("DOWNLOADED", "CACHED")]
    miss = [r for r in results if r["status"] == "LIFTED_MISSING"]
    total_bytes = sum(r.get("bytes", 0) for r in ok)

    manifest = {
        "schema": "ENTER-PUBLIC-DATA-MANIFEST/2.0",
        "suite": "EMOL04_R1",
        "public_data_only": True,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "total_files_sealed": len(ok),
        "total_lifted_missing": len(miss),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 3),
        "elapsed_sec": round(time.time() - t0, 2),
        "files": sorted(ok, key=lambda x: x["name"]),
        "lifted_missing": sorted(miss, key=lambda x: x["name"]),
    }
    with open(os.path.join(CACHE_DIR, "PUBLIC_DATA_MANIFEST.json"), "w") as f:
        json.dump(manifest, f, indent=2, allow_nan=False)

    print(f"SEALED: {len(ok)} files ({manifest['total_mb']} MB), LIFTED_MISSING: {len(miss)}, elapsed: {manifest['elapsed_sec']}s")
    for m in miss:
        print(f"  MISSING: {m['name']} -> {m['reason']}")

if __name__ == "__main__":
    main()
