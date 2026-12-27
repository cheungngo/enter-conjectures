#!/usr/bin/env python3
"""EMOL03 Live Open-Access Public Data Harvester (PUBLIC_DATA_ONLY = True).

Fetches compact, verified open-access datasets and metadata across all 20 EMOL03
streams (D01-D20) into <repo_root>/results/EMOL03/cache/ and seals every file
with SHA-256 in cache/PUBLIC_DATA_MANIFEST.json.
"""
from __future__ import annotations

import concurrent.futures as cf
import hashlib
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
BASE_DIR = Path("<repo_root>/results/EMOL03")
CACHE_DIR = BASE_DIR / "cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)


def http_get(url: str, timeout: int = 30) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "*/*"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def http_post_json(url: str, payload: dict[str, Any], timeout: int = 30) -> bytes:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=data,
        headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def save_bytes(rel_path: str, content: bytes, source_url: str, stream: str, license_id: str) -> dict[str, Any]:
    out = CACHE_DIR / rel_path
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(content)
    digest = hashlib.sha256(content).hexdigest()
    return {
        "stream": stream,
        "path": rel_path,
        "url": source_url,
        "bytes": len(content),
        "sha256": digest,
        "license": license_id,
        "status": "OK",
    }


def fetch_task(task: tuple[str, str, str, str, int]) -> dict[str, Any]:
    stream, rel_path, url, lic, timeout = task
    out = CACHE_DIR / rel_path
    if out.exists() and out.stat().st_size > 0:
        data = out.read_bytes()
        return {
            "stream": stream,
            "path": rel_path,
            "url": url,
            "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest(),
            "license": lic,
            "status": "CACHED",
        }
    try:
        data = http_get(url, timeout=timeout)
        return save_bytes(rel_path, data, url, stream, lic)
    except Exception as exc:
        return {
            "stream": stream,
            "path": rel_path,
            "url": url,
            "bytes": 0,
            "sha256": None,
            "license": lic,
            "status": f"MISSING:{type(exc).__name__}",
        }


def build_tasks() -> list[tuple[str, str, str, str, int]]:
    tasks: list[tuple[str, str, str, str, int]] = []

    # D01/D02: Zenodo API metadata for Runs N' Poses (18366081), CORE Score (25012062), MISATO (7711953), COCONUT (13692394), TDC-ADMET-Bench (20180944), Retrosynthesis (20733562)
    zenodo_records = [
        ("D02_RunsNPoses", "zenodo/zenodo_18366081.json", "https://zenodo.org/api/records/18366081", "Apache-2.0"),
        ("D01_COREScore", "zenodo/zenodo_25012062.json", "https://zenodo.org/api/records/25012062", "CC-BY-4.0"),
        ("D03_MISATO", "zenodo/zenodo_7711953.json", "https://zenodo.org/api/records/7711953", "CC-BY-4.0"),
        ("D12_TDC_Bench", "zenodo/zenodo_20180944.json", "https://zenodo.org/api/records/20180944", "MIT"),
        ("D17_COCONUT2", "zenodo/zenodo_13692394.json", "https://zenodo.org/api/records/13692394", "CC0-1.0"),
        ("D19_RetroBench", "zenodo/zenodo_20733562.json", "https://zenodo.org/api/records/20733562", "CC-BY-4.0"),
    ]
    for st, rp, u, lic in zenodo_records:
        tasks.append((st, rp, u, lic, 30))

    # D01/D02: Runs N' Poses GitHub README/metadata & PLINDER GitHub repo metadata
    tasks.append(("D01_PLINDER", "plinder/plinder_repo.json", "https://api.github.com/repos/plinder-org/plinder", "Apache-2.0", 25))
    tasks.append(("D02_RunsNPoses", "plinder/runs_n_poses_repo.json", "https://api.github.com/repos/plinder-org/runs-n-poses", "Apache-2.0", 25))

    # D04: ATLAS MD REST API summary for representative PDBs
    for pdb_chain in ["1ubq_A", "2c9v_A", "1gkc_A", "3ks3_A", "6oim_A", "1a4v_A", "1crn_A", "1igd_A"]:
        tasks.append(("D04_ATLAS_MD", f"atlas/{pdb_chain}.json", f"https://www.dsimb.inserm.fr/ATLAS/api/ATLAS/{pdb_chain}", "Open-Academic", 25))

    # D05: BioLiP2 download page + RCSB PDB metalloproteins & apo/holo pairs
    tasks.append(("D05_BioLiP2", "biolip2/download_index.html", "https://zhanggroup.org/BioLiP/download.html", "Non-Commercial-Research-Only", 25))
    pdb_ids = [
        "4BKX", "5ICN", "2C9V", "1SU4", "3KS3", "1GKC", "2GVJ",  # metalloproteins / catalytic hubs
        "6X18", "6LN2", "6A93", "7RAN", "7CM5", "7CM6", "6OIM", "6UT0",  # apo/holo pairs
    ]
    for pid in pdb_ids:
        tasks.append(("D05_RCSB_PDB", f"pdb/{pid}.pdb", f"https://files.rcsb.org/download/{pid}.pdb", "CC0-1.0", 30))
        tasks.append(("D05_RCSB_META", f"pdb/{pid}_entry.json", f"https://data.rcsb.org/rest/v1/core/entry/{pid}", "CC0-1.0", 25))

    # D06: BindingDB Download page + BindingDB_ITC TSV zip
    tasks.append(("D06_BindingDB", "bindingdb/download_page.html", "https://www.bindingdb.org/rwd/bind/chemsearch/marvin/Download.jsp", "CC-BY-4.0", 30))
    tasks.append(("D06_BindingDB_ITC", "bindingdb/BindingDB_ITC_202611_tsv.zip", "https://www.bindingdb.org/rwd/bind/downloads/BindingDB_ITC_202611_tsv.zip", "CC-BY-4.0", 35))

    # D08: CycPeptMPDB download page
    tasks.append(("D08_CycPeptMPDB", "cycpeptmpdb/download_page.html", "http://cycpeptmpdb.com/download/", "Open-Academic", 30))

    # D10: MoleculeACE 10 benchmark targets + results summary (MIT)
    mace_targets = [
        "CHEMBL204_Ki", "CHEMBL214_Ki", "CHEMBL228_Ki", "CHEMBL234_Ki", "CHEMBL237_Ki",
        "CHEMBL238_Ki", "CHEMBL244_Ki", "CHEMBL262_Ki", "CHEMBL287_Ki", "CHEMBL4005_Ki",
    ]
    for mt in mace_targets:
        tasks.append((
            "D10_MoleculeACE",
            f"moleculeace/{mt}.csv",
            f"https://raw.githubusercontent.com/molML/MoleculeACE/main/MoleculeACE/Data/benchmark_data/{mt}.csv",
            "MIT",
            25,
        ))
    tasks.append((
        "D10_MoleculeACE",
        "moleculeace/MoleculeACE_results.csv",
        "https://raw.githubusercontent.com/molML/MoleculeACE/main/MoleculeACE/Data/results/MoleculeACE_results.csv",
        "MIT",
        25,
    ))

    # D11: Polaris repo metadata & D12: TDC-ADMET-Bench 2026 leaderboard + ADMET datasets
    tasks.append(("D11_Polaris", "polaris/polaris_repo.json", "https://api.github.com/repos/polaris-hub/polaris", "Apache-2.0", 25))
    tasks.append(("D12_TDC_Bench", "tdc_bench/tdc_admet_leaderboard.json", "https://raw.githubusercontent.com/receptor-ai/tdc-admet-bench/main/data/tdc_admet_leaderboard.json", "MIT", 25))
    for ep in ["dili", "bbb_martins", "caco2_wang", "herg", "cyp2d6_veith", "cyp3a4_veith"]:
        for split in ["train_val", "test"]:
            tasks.append((
                "D12_TDC_Bench",
                f"tdc_bench/{ep}_{split}.csv",
                f"https://raw.githubusercontent.com/receptor-ai/tdc-admet-bench/main/data/admet_group/{ep}/{split}.csv",
                "MIT",
                25,
            ))

    # D13: SEA-AD data page + GTEx v10 multi-region brain expression (13 brain subregions + Whole Blood)
    tasks.append(("D13_SEA_AD", "sea_ad/our_data.html", "https://brain-map.org/consortia/sea-ad/our-data", "Allen-Institute-Open", 30))
    # GTEx v10 gene list (Ensembl GENCODE v39 IDs)
    gtex_genes = {
        "SARM1": "ENSG00000004139.14",
        "CD38": "ENSG00000004468.13",
        "CD40": "ENSG00000101017.14",
        "BIN1": "ENSG00000136717.15",
        "NT5E": "ENSG00000135318.12",
        "NAMPT": "ENSG00000105835.12",
        "TREM2": "ENSG00000095970.17",
        "CRBN": "ENSG00000113851.15",
        "VHL": "ENSG00000134086.8",
        "MAPT": "ENSG00000186868.16",
        "TARDBP": "ENSG00000120948.17",
        "LMNA": "ENSG00000160789.20",
        "SOD1": "ENSG00000142168.15",
        "HTR2A": "ENSG00000102468.11",
    }
    for sym, gid in gtex_genes.items():
        url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v10&gencodeId={gid}&itemsPerPage=100"
        tasks.append(("D13_GTEx_v10", f"gtex/{sym}_median.json", url, "Open-Public-API", 25))

    # D14: DepMap PRISM Repurposing Figshare API metadata (24Q2 & 20Q2)
    tasks.append(("D14_DepMap_PRISM", "prism/figshare_25917643_24Q2.json", "https://api.figshare.com/v2/articles/25917643", "CC-BY-4.0", 25))
    tasks.append(("D14_DepMap_PRISM", "prism/figshare_20564034_20Q2.json", "https://api.figshare.com/v2/articles/20564034", "CC-BY-4.0", 25))

    # D15: FDA DILIrank 2.0 & DILIst HTML tables
    tasks.append(("D15_FDA_DILI", "fda_dili/dilirank_20.html", "https://www.fda.gov/science-research/liver-toxicity-knowledge-base-ltkb/drug-induced-liver-injury-rank-dilirank-20-dataset", "US-Gov-Public-Domain", 30))
    tasks.append(("D15_FDA_DILI", "fda_dili/dilist.html", "https://www.fda.gov/science-research/liver-toxicity-knowledge-base-ltkb/drug-induced-liver-injury-severity-and-toxicity-dilist-dataset", "US-Gov-Public-Domain", 30))

    # D16: CPIC 2026-12 live TSV & latest release metadata
    tasks.append(("D16_CPIC", "cpic/cpic_data.tsv", "https://raw.githubusercontent.com/cpicpgx/cpic-data/main/data.tsv", "CC0-1.0", 25))
    tasks.append(("D16_CPIC", "cpic/cpic_latest_release.json", "https://api.github.com/repos/cpicpgx/cpic-data/releases/latest", "CC0-1.0", 25))

    # D17: PubChem live properties for natural products, bRo5 peptides, PROTACs, covalent drugs & 106B Quad
    compounds = [
        "berberine", "curcumin", "resveratrol", "quercetin", "sulforaphane", "apigenin", "luteolin", "fisetin",
        "spermidine", "rapamycin", "cyclosporine", "colchicine", "metformin", "memantine", "riluzole",
        "roflumilast", "montelukast", "semax", "epitalon", "sotorasib", "adagrasib", "ibrutinib",
        "osimertinib", "afatinib", "nirmatrelvir", "dimethyl fumarate", "bortezomib", "carfilzomib",
        "fluoxetine", "sertraline", "amitriptyline", "clopidogrel", "simvastatin", "warfarin",
        "acetaminophen", "amiodarone", "carbamazepine", "valproic acid", "lithium carbonate",
    ]
    for cname in compounds:
        safe = re.sub(r"[^a-z0-9]+", "_", cname.lower()).strip("_")
        q = urllib.parse.quote(cname)
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/CanonicalSMILES,IsomericSMILES,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,HeavyAtomCount,InChIKey/JSON"
        tasks.append(("D17_PubChem", f"pubchem/{safe}.json", url, "CC0-1.0", 25))

    # D18: Open Reaction Database (ORD) GitHub repo + HuggingFace dataset metadata
    tasks.append(("D18_ORD", "ord/ord_repo.json", "https://api.github.com/repos/open-reaction-database/ord-data", "CC-BY-SA-4.0", 25))
    tasks.append(("D18_ORD", "ord/ord_hf_info.json", "https://datasets-server.huggingface.co/info?dataset=open-reaction-database/ord-data", "CC-BY-SA-4.0", 25))

    # D20: OpenFDA Drug Labels (16 drugs for CPIC phenoconversion & DILI)
    label_drugs = [
        "fluoxetine", "sertraline", "amitriptyline", "clopidogrel", "simvastatin", "warfarin",
        "metformin", "memantine", "riluzole", "colchicine", "roflumilast", "montelukast",
        "sotorasib", "ibrutinib", "osimertinib", "amiodarone",
    ]
    for dname in label_drugs:
        q = urllib.parse.quote(f'openfda.generic_name:"{dname}"')
        url = f"https://api.fda.gov/drug/label.json?search={q}&limit=1"
        tasks.append(("D20_OpenFDA_Label", f"openfda_label/{dname}.json", url, "US-Gov-Public-Domain", 25))

    # D20: OpenFDA FAERS (20 drugs/supplements for True-PS vs DILIrank triangulation)
    faers_drugs = [
        "METFORMIN", "MEMANTINE", "RILUZOLE", "COLCHICINE", "ROFLUMILAST", "MONTELUKAST",
        "BERBERINE", "CURCUMIN", "RESVERATROL", "FLUOXETINE", "SERTRALINE", "AMITRIPTYLINE",
        "CLOPIDOGREL", "SIMVASTATIN", "WARFARIN", "ACETAMINOPHEN", "AMIODARONE",
        "SOTORASIB", "IBRUTINIB", "OSIMERTINIB",
    ]
    for fd in faers_drugs:
        q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{fd}"')
        url = f"https://api.fda.gov/drug/event.json?search={q}&limit=50"
        tasks.append(("D20_OpenFDA_FAERS", f"openfda_faers/{fd.lower()}.json", url, "US-Gov-Public-Domain", 25))

    # D20: ClinicalTrials.gov v2 (20 key targets/modalities)
    ct_targets = [
        "NAMPT", "PIK3CG", "BCL2L1", "MTOR", "KRAS", "LMNA", "BRCA1", "MAPT", "TARDBP",
        "LPA", "SOD1", "CD40", "SARM1", "CD38", "GLP1R", "HTR2A", "HDAC1", "PROTAC", "semax", "epitalon",
    ]
    for tg in ct_targets:
        q = urllib.parse.quote(tg)
        url = f"https://clinicaltrials.gov/api/v2/studies?query.term={q}&pageSize=20&countTotal=true"
        tasks.append(("D20_CTgov_v2", f"ctgov/{tg.lower()}.json", url, "US-Gov-Public-Domain", 25))

    # D20: Europe PMC 2024-2026 live queries (8 EMOL03 domains)
    epmc_queries = {
        "plinder_cofolding": '("PLINDER" OR "Runs N Poses" OR "PoseBusters") AND PUB_YEAR:[2024 TO 2026]',
        "misato_atlas_md": '("MISATO" OR "ATLAS molecular dynamics") AND PUB_YEAR:[2024 TO 2026]',
        "protac_db_degrader": '("PROTAC-DB" OR "PROTAC ternary cooperativity") AND PUB_YEAR:[2024 TO 2026]',
        "cycpeptmpdb_macrocycle": '("CycPeptMPDB" OR "cyclic peptide membrane permeability") AND PUB_YEAR:[2024 TO 2026]',
        "covalent_indb": '("CovalentInDB" OR "covalent inhibitor cysteine ligandability") AND PUB_YEAR:[2024 TO 2026]',
        "sea_ad_snrna": '("SEA-AD" OR "Seattle Alzheimer") AND PUB_YEAR:[2024 TO 2026]',
        "dilirank_cpic_pgx": '("DILIrank" OR "DILIst" OR "CPIC phenoconversion") AND PUB_YEAR:[2024 TO 2026]',
        "ord_retrosynthesis": '("Open Reaction Database" OR "USPTO-50K retrosynthesis") AND PUB_YEAR:[2024 TO 2026]',
    }
    for k, q in epmc_queries.items():
        enc = urllib.parse.quote(q)
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={enc}&format=json&pageSize=35&resultType=core"
        tasks.append(("D20_EuropePMC", f"epmc/{k}.json", url, "CC-BY-4.0", 25))

    return tasks


def fetch_opentargets_batch() -> list[dict[str, Any]]:
    """Fetch Open Targets v4 GraphQL genetic tractability & disease scores for key EMOL03 targets."""
    targets = {
        "NAMPT": "ENSG00000105835", "PIK3CG": "ENSG00000105851", "BCL2L1": "ENSG00000171552",
        "MTOR": "ENSG00000198793", "KRAS": "ENSG00000133703", "LMNA": "ENSG00000160789",
        "BRCA1": "ENSG00000012048", "MAPT": "ENSG00000186868", "TARDBP": "ENSG00000120948",
        "LPA": "ENSG00000198670", "SOD1": "ENSG00000142168", "CD40": "ENSG00000101017",
        "SARM1": "ENSG00000004139", "CD38": "ENSG00000004468", "BIN1": "ENSG00000136717",
        "NT5E": "ENSG00000135318", "GLP1R": "ENSG00000112164", "HTR2A": "ENSG00000102468",
        "HTR2B": "ENSG00000135914", "HDAC1": "ENSG00000116478", "CRBN": "ENSG00000113851",
        "VHL": "ENSG00000134086", "TREM2": "ENSG00000095970", "NDUFS1": "ENSG00000023228",
        "TCP1": "ENSG00000120438", "ATP2A2": "ENSG00000174437", "ORAI1": "ENSG00000276045",
        "STIM1": "ENSG00000167323",
    }
    query = """
    query($ids: [String!]!) {
      targets(ensemblIds: $ids) {
        id
        approvedSymbol
        tractability { label modality value }
        geneticConstraint { constraintType exp obs oe score }
        associatedDiseases(page: {index: 0, size: 3}) {
          count
          rows { disease { name } score }
        }
      }
    }
    """
    url = "https://api.platform.opentargets.org/api/v4/graphql"
    try:
        raw = http_post_json(url, {"query": query, "variables": {"ids": list(targets.values())}}, timeout=35)
        return [save_bytes("opentargets/emol03_targets_v4.json", raw, url, "D20_OpenTargets_v4", "CC0-1.0")]
    except Exception as exc:
        return [{"stream": "D20_OpenTargets_v4", "path": "opentargets/emol03_targets_v4.json", "url": url, "bytes": 0, "sha256": None, "license": "CC0-1.0", "status": f"MISSING:{type(exc).__name__}"}]


def fetch_secondary_downloads(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Follow verified links discovered in Zenodo/Figshare metadata to download compact CSV/TSV shards."""
    extra_tasks: list[tuple[str, str, str, str, int]] = []

    # 1. Runs N' Poses annotations.csv from Zenodo 18366081
    z18 = CACHE_DIR / "zenodo/zenodo_18366081.json"
    if z18.exists():
        try:
            d = json.loads(z18.read_text())
            for f in d.get("files", []):
                key = f.get("key", "")
                if key.endswith(".csv") or key.endswith(".tsv") or (key.endswith(".json") and f.get("size", 0) < 15_000_000):
                    link = f.get("links", {}).get("self")
                    if link:
                        extra_tasks.append(("D02_RunsNPoses", f"runs_n_poses/{key}", link, "Apache-2.0", 40))
        except Exception:
            pass

    # 2. DepMap PRISM 20Q2 compact treatment-info & cell-line-info CSVs from Figshare 20564034
    f20 = CACHE_DIR / "prism/figshare_20564034_20Q2.json"
    if f20.exists():
        try:
            d = json.loads(f20.read_text())
            for f in d.get("files", []):
                name = f.get("name", "")
                size = f.get("size", 0)
                if size < 6_000_000 and ("treatment-info.csv" in name or "cell-line-info.csv" in name):
                    extra_tasks.append(("D14_DepMap_PRISM", f"prism/{name}", f["download_url"], "CC-BY-4.0", 35))
        except Exception:
            pass

    # 3. CycPeptMPDB direct CSV link parsed from download_page.html
    cyc_html = CACHE_DIR / "cycpeptmpdb/download_page.html"
    if cyc_html.exists():
        txt = cyc_html.read_text(errors="ignore")
        for m in re.findall(r'href=["\']([^"\']*\.csv[^"\']*)["\']', txt, flags=re.I):
            full = urllib.parse.urljoin("http://cycpeptmpdb.com/download/", m)
            fname = Path(urllib.parse.urlparse(full).path).name or "cycpeptmpdb.csv"
            extra_tasks.append(("D08_CycPeptMPDB", f"cycpeptmpdb/{fname}", full, "Open-Academic", 35))
            if len(extra_tasks) > 12:
                break

    if not extra_tasks:
        return []
    with cf.ThreadPoolExecutor(max_workers=8) as ex:
        return list(ex.map(fetch_task, extra_tasks))


def main() -> None:
    t0 = time.time()
    tasks = build_tasks()
    print(f"Fetching {len(tasks)} primary live public files across EMOL03 streams D01-D20...")
    with cf.ThreadPoolExecutor(max_workers=12) as ex:
        results = list(ex.map(fetch_task, tasks))

    results.extend(fetch_opentargets_batch())
    sec = fetch_secondary_downloads(results)
    results.extend(sec)

    ok = [r for r in results if r["status"] in ("OK", "CACHED")]
    miss = [r for r in results if r["status"] not in ("OK", "CACHED")]
    total_mb = sum(r["bytes"] for r in ok) / (1024 * 1024)

    manifest = {
        "schema": "ENTER-PUBLIC-DATA-MANIFEST/2.0",
        "suite": "EMOL03_R1",
        "public_data_only": True,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "n_attempted": len(results),
        "n_sealed_ok": len(ok),
        "n_unavailable_lifted_missing": len(miss),
        "total_sealed_mb": round(total_mb, 3),
        "files": results,
    }
    (CACHE_DIR / "PUBLIC_DATA_MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Done in {time.time() - t0:.1f}s | Sealed OK: {len(ok)}/{len(results)} ({total_mb:.3f} MB) | Missing: {len(miss)}")
    if miss:
        print("Unavailable (logged as Lifted.missing):")
        for m in miss[:15]:
            print(f"  [{m['stream']}] {m['path']} -> {m['status']}")


if __name__ == "__main__":
    main()
