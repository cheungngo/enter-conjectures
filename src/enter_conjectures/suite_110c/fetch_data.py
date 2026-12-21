#!/usr/bin/env python3
"""Fetch and symlink live public datasets for Programme EC-2026 Suite 110C (110C-R2)."""
from __future__ import annotations

import json
import os
import re
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import requests

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
HEADERS = {"User-Agent": UA, "Accept": "application/json"}

BASE = Path(os.environ.get("EC2026_110C_BASE", str(Path.cwd())))
RAW = BASE / "programme_110c" / "raw"
RAW.mkdir(parents=True, exist_ok=True)
(RAW / "api").mkdir(exist_ok=True)
(RAW / "geo").mkdir(exist_ok=True)
(RAW / "ref").mkdir(exist_ok=True)


def safe_symlink(src: Path, dst: Path) -> bool:
    if not src.exists():
        return False
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    dst.symlink_to(src)
    return True


def curl_download(url: str, dst: Path, timeout: int = 90) -> Dict[str, Any]:
    if dst.exists() and dst.stat().st_size > 100:
        return {"url": url, "path": str(dst), "status": "cached", "bytes": dst.stat().st_size}
    dst.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "curl", "-sSL", "--fail", "--max-time", str(timeout),
        "-A", UA, "-o", str(dst), url
    ]
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    dt = round(time.time() - t0, 2)
    if proc.returncode == 0 and dst.exists() and dst.stat().st_size > 0:
        # Verify gzip integrity if .gz
        if dst.suffix == ".gz":
            chk = subprocess.run(["gzip", "-t", str(dst)], capture_output=True)
            if chk.returncode != 0:
                dst.unlink(missing_ok=True)
                return {"url": url, "path": str(dst), "status": "corrupt_gz", "bytes": 0, "sec": dt}
        return {"url": url, "path": str(dst), "status": "downloaded", "bytes": dst.stat().st_size, "sec": dt}
    dst.unlink(missing_ok=True)
    return {"url": url, "path": str(dst), "status": "failed", "error": proc.stderr[:200], "bytes": 0, "sec": dt}


def fetch_json(url: str, dst: Path, params: Dict[str, Any] | None = None, timeout: int = 30) -> Dict[str, Any]:
    if dst.exists() and dst.stat().st_size > 20:
        return {"url": url, "path": str(dst), "status": "cached", "bytes": dst.stat().st_size}
    try:
        r = requests.get(url, headers=HEADERS, params=params, timeout=timeout)
        if r.status_code == 200:
            data = r.json()
            dst.write_text(json.dumps(data, indent=2, allow_nan=False))
            return {"url": r.url, "path": str(dst), "status": "ok", "http": 200, "bytes": dst.stat().st_size}
        return {"url": r.url, "path": str(dst), "status": f"http_{r.status_code}", "http": r.status_code, "bytes": 0}
    except Exception as exc:
        return {"url": url, "path": str(dst), "status": "error", "error": str(exc)[:200], "bytes": 0}


def list_ftp_dir(url: str) -> List[str]:
    try:
        r = requests.get(url, headers={"User-Agent": UA}, timeout=20)
        if r.status_code != 200:
            return []
        return sorted(set(re.findall(r'href="([^"/][^"]*)"', r.text)))
    except Exception:
        return []


def main() -> None:
    log: Dict[str, Any] = {
        "fetched_utc": datetime.now(timezone.utc).isoformat(),
        "symlinks": {},
        "downloads": [],
        "apis": [],
    }

    # 1. Symlink existing verified local public caches
    symlinks = {
        RAW / "ref" / "GTEx_v8_gene_median_tpm.gct.gz": BASE / "00_Studies/083_Longevity_ThreeArm/083DvF_v4_cache/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
        RAW / "ref" / "eQTL_Catalogue_release8.tsv": BASE / "programme_083f_v2/geo_cache/eQTL_Catalogue_release8.tsv",
        RAW / "geo" / "GSE167186_counts.csv.gz": BASE / "programme_083f_v2/geo_cache/GSE167186_counts.csv.gz",
        RAW / "geo" / "GSE167186_SimplifiedMetadataSheet.xlsx": BASE / "programme_083f_v2/geo_cache/GSE167186_SimplifiedMetadataSheet.xlsx",
        RAW / "geo" / "GSE167186-GPL20301_series_matrix.txt.gz": BASE / "programme_083f_v2/geo_cache/GSE167186-GPL20301_series_matrix.txt.gz",
        RAW / "geo" / "GSE167186-GPL24676_series_matrix.txt.gz": BASE / "programme_083f_v2/geo_cache/GSE167186-GPL24676_series_matrix.txt.gz",
        RAW / "geo" / "GSE224900_19565R_counts.txt.gz": BASE / "programme_083f_v2/geo_cache/GSE224900_19565R_counts.txt.gz",
        RAW / "geo" / "GSE224900_20063R_counts.txt.gz": BASE / "programme_083f_v2/geo_cache/GSE224900_20063R_counts.txt.gz",
        RAW / "geo" / "GSE224900_series_matrix.txt.gz": BASE / "programme_083f_v2/geo_cache/GSE224900_series_matrix.txt.gz",
        RAW / "geo" / "GSE157988_NMN_all.gene_counts.xlsx": BASE / "00_Studies_083E/083_Longevity_ThreeArm/083EvF_v2_cache/GSE157988_NMN_all.gene_counts.xlsx",
        RAW / "geo" / "GSE157988_series_matrix.txt.gz": BASE / "00_Studies_083E/083_Longevity_ThreeArm/083EvF_v2_cache/GSE157988_series_matrix.txt.gz",
        RAW / "geo" / "GSE330098_organ_chip_rnaseq_raw_counts.csv.gz": BASE / "00_Studies_083E/083_Longevity_ThreeArm/083EvG_v1_cache/GSE330098_organ_chip_rnaseq_raw_counts.csv.gz",
        RAW / "geo" / "GSE330098_series_matrix.txt.gz": BASE / "00_Studies_083E/083_Longevity_ThreeArm/083EvG_v1_cache/GSE330098_series_matrix.txt.gz",
        RAW / "tcga_cbioportal": BASE / "programme_109b/raw/tcga_cbioportal",
    }
    for dst, src in symlinks.items():
        log["symlinks"][dst.name] = safe_symlink(src, dst)

    # 2. Compact reference & GEO direct HTTPS downloads
    downloads = [
        ("https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
         RAW / "ref" / "GTEx_v10_gene_median_tpm.gct.gz"),
        ("https://www.proteinatlas.org/download/tsv/rna_brain_region_hpa.tsv.zip",
         RAW / "ref" / "rna_brain_region_hpa.tsv.zip"),
        ("https://genomics.senescence.info/species/dataset.zip",
         RAW / "ref" / "anage_dataset.zip"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199536/matrix/GSE199536_series_matrix.txt.gz",
         RAW / "geo" / "GSE199536_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25453/matrix/GSE25453_series_matrix.txt.gz",
         RAW / "geo" / "GSE25453_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140393/suppl/GSE140393_rldnormalized_nuclei.txt.gz",
         RAW / "geo" / "GSE140393_rldnormalized_nuclei.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140393/matrix/GSE140393_series_matrix.txt.gz",
         RAW / "geo" / "GSE140393_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216877/suppl/GSE216877_DG_RNAseq_data_processed_annotations.csv.gz",
         RAW / "geo" / "GSE216877_annotations.csv.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216877/matrix/GSE216877_series_matrix.txt.gz",
         RAW / "geo" / "GSE216877_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125583/matrix/GSE125583_series_matrix.txt.gz",
         RAW / "geo" / "GSE125583_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/GSE11882_series_matrix.txt.gz",
         RAW / "geo" / "GSE11882_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53890/matrix/GSE53890_series_matrix.txt.gz",
         RAW / "geo" / "GSE53890_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/suppl/GSE174367_snRNA-seq_cell_meta.csv.gz",
         RAW / "geo" / "GSE174367_snRNA_cell_meta.csv.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/suppl/GSE174367_snATAC-seq_cell_meta.csv.gz",
         RAW / "geo" / "GSE174367_snATAC_cell_meta.csv.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/matrix/GSE174367_series_matrix.txt.gz",
         RAW / "geo" / "GSE174367_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254205/matrix/GSE254205_series_matrix.txt.gz",
         RAW / "geo" / "GSE254205_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135779/suppl/GSE135779_genes.tsv.gz",
         RAW / "geo" / "GSE135779_genes.tsv.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135779/matrix/GSE135779_series_matrix.txt.gz",
         RAW / "geo" / "GSE135779_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE310nnn/GSE310344/suppl/GSE310344_Partek_GC-AS-10307_Normalization_CPM.txt.gz",
         RAW / "geo" / "GSE310344_CPM.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE310nnn/GSE310344/matrix/GSE310344_series_matrix.txt.gz",
         RAW / "geo" / "GSE310344_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68719/matrix/GSE68719_series_matrix.txt.gz",
         RAW / "geo" / "GSE68719_series_matrix.txt.gz"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180240/suppl/GSE180240_RAW.tar",
         RAW / "geo" / "GSE180240_RAW.tar"),
        ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180240/matrix/GSE180240_series_matrix.txt.gz",
         RAW / "geo" / "GSE180240_series_matrix.txt.gz"),
    ]
    for url, dst in downloads:
        res = curl_download(url, dst)
        log["downloads"].append(res)
        print(f"  [{res['status']:10s}] {dst.name:48s} ({res['bytes']:,} B)")

    # 3. Inspect supplementary directories for GSE125583, GSE68719, GSE254205 to grab compact count/proteomics files
    suppl_dirs = {
        "GSE125583": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125583/suppl/",
        "GSE68719": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68719/suppl/",
        "GSE254205": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254205/suppl/",
    }
    suppl_listings: Dict[str, List[str]] = {}
    for acc, url in suppl_dirs.items():
        files = list_ftp_dir(url)
        suppl_listings[acc] = files
        print(f"  [SUPPL {acc}] {files}")
        for fn in files:
            # Download compact text/tsv/csv/xlsx expression/proteomics files (avoid huge .h5ad / .tar)
            if fn.endswith((".tar", ".h5ad.gz", ".h5", ".bam", ".bw")):
                continue
            if any(k in fn.lower() for k in ("count", "norm", "fpkm", "tpm", "prot", "deseq", "expr", "matrix", "meta", "table", "txt.gz", "tsv.gz", "csv.gz")):
                res = curl_download(url + fn, RAW / "geo" / fn, timeout=120)
                log["downloads"].append(res)
                print(f"    -> [{res['status']:10s}] {fn} ({res['bytes']:,} B)")
    (RAW / "api" / "geo_suppl_listings.json").write_text(json.dumps(suppl_listings, indent=2, allow_nan=False))

    # 4. Live REST API queries
    apis = [
        ("pdb_9m42.json", "https://data.rcsb.org/rest/v1/core/entry/9M42", None),
        ("ensembl_linc03112.json", "https://rest.ensembl.org/lookup/id/ENSG00000289007", {"expand": "1", "content-type": "application/json"}),
        ("ensembl_srl.json", "https://rest.ensembl.org/lookup/symbol/homo_sapiens/SRL", {"expand": "1", "content-type": "application/json"}),
        ("ensembl_lmna.json", "https://rest.ensembl.org/lookup/symbol/homo_sapiens/LMNA", {"expand": "1", "content-type": "application/json"}),
        ("ensembl_mapt.json", "https://rest.ensembl.org/lookup/symbol/homo_sapiens/MAPT", {"expand": "1", "content-type": "application/json"}),
        ("uniprot_gpr139.json", "https://rest.uniprot.org/uniprotkb/Q6DWJ6.json", None),
        ("alphafold_gpr139.json", "https://alphafold.ebi.ac.uk/api/prediction/Q6DWJ6", None),
        ("chembl_gpr139.json", "https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL3632455.json", None),
        ("chembl_gpr139_acts.json", "https://www.ebi.ac.uk/chembl/api/data/activity.json", {"target_chembl_id": "CHEMBL3632455", "limit": 50}),
        ("chembl_glp1r.json", "https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL1784.json", None),
        ("chembl_glp1r_acts.json", "https://www.ebi.ac.uk/chembl/api/data/activity.json", {"target_chembl_id": "CHEMBL1784", "limit": 50}),
        ("chembl_orai1.json", "https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL2366516.json", None),
        ("chembl_sarm1.json", "https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL4295692.json", None),
        ("ctgov_gpr139.json", "https://clinicaltrials.gov/api/v2/studies", {"query.term": "GPR139", "pageSize": 25}),
        ("ctgov_semaglutide.json", "https://clinicaltrials.gov/api/v2/studies", {"query.term": "semaglutide AND (aging OR Alzheimer OR sarcopenia)", "pageSize": 25}),
        ("ctgov_nmn.json", "https://clinicaltrials.gov/api/v2/studies", {"query.term": "nicotinamide mononucleotide", "pageSize": 25}),
        ("ctgov_sarm1.json", "https://clinicaltrials.gov/api/v2/studies", {"query.term": "SARM1", "pageSize": 25}),
        ("ctgov_orai1.json", "https://clinicaltrials.gov/api/v2/studies", {"query.term": "ORAI1 OR CRAC channel", "pageSize": 25}),
        ("faers_semaglutide.json", "https://api.fda.gov/drug/event.json", {"search": 'patient.drug.medicinalproduct:"SEMAGLUTIDE" AND patient.drug.drugcharacterization:1', "count": "patient.reaction.reactionmeddrapt.exact", "limit": 20}),
        ("faers_metformin.json", "https://api.fda.gov/drug/event.json", {"search": 'patient.drug.medicinalproduct:"METFORMIN" AND patient.drug.drugcharacterization:1', "count": "patient.reaction.reactionmeddrapt.exact", "limit": 20}),
        ("faers_niacinamide.json", "https://api.fda.gov/drug/event.json", {"search": 'patient.drug.medicinalproduct:"NIACINAMIDE" AND patient.drug.drugcharacterization:1', "count": "patient.reaction.reactionmeddrapt.exact", "limit": 20}),
        ("faers_total.json", "https://api.fda.gov/drug/event.json", {"count": "patient.reaction.reactionmeddrapt.exact", "limit": 20}),
        ("gdc_projects.json", "https://api.gdc.cancer.gov/projects", {"size": 100, "format": "json"}),
        ("zenodo_zenin_1302861.json", "https://zenodo.org/api/records/1302861", None),
        ("eqtl_cat_datasets.json", "https://www.ebi.ac.uk/eqtl/api/v2/datasets", {"size": 200}),
        ("uniprot_sponge_his_text.json", "https://rest.uniprot.org/uniprotkb/search", {"query": "(taxonomy_id:6040) AND (histidine)", "size": 50, "format": "json"}),
        ("uniprot_cnidaria_iglr.json", "https://rest.uniprot.org/uniprotkb/search", {"query": "(taxonomy_id:6073) AND (xref:pfam-PF00060)", "size": 50, "format": "json"}),
        ("uniprot_hippo_ig.json", "https://rest.uniprot.org/uniprotkb/search", {"query": "(taxonomy_id:9833) AND (immunoglobulin)", "size": 50, "format": "json"}),
        ("uniprot_camelid_vhh.json", "https://rest.uniprot.org/uniprotkb/search", {"query": "(taxonomy_id:9835) AND (xref:pfam-PF07686)", "size": 50, "format": "json"}),
        ("uniprot_shark_ig.json", "https://rest.uniprot.org/uniprotkb/search", {"query": "(taxonomy_id:7777) AND (xref:pfam-PF07686)", "size": 50, "format": "json"}),
        ("uniprot_human_igh.json", "https://rest.uniprot.org/uniprotkb/search", {"query": "(taxonomy_id:9606) AND (reviewed:true) AND (xref:pfam-PF07686) AND (protein_name:immunoglobulin heavy)", "size": 50, "format": "json"}),
        ("ncbi_mammals_refseq.json", "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/40674/dataset_report", {"filters.reference_only": "true", "filters.assembly_source": "refseq", "page_size": 200}),
    ]
    for fn, url, params in apis:
        res = fetch_json(url, RAW / "api" / fn, params=params)
        log["apis"].append(res)
        print(f"  [API {res['status']:8s}] {fn:35s} ({res['bytes']:,} B)")

    (RAW / "fetch_log_110c.json").write_text(json.dumps(log, indent=2, allow_nan=False))
    print("Fetch complete.")


if __name__ == "__main__":
    main()
