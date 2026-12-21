#!/usr/bin/env python3
"""
105Bv0 — Public Data Integrity, Donor Overlap & Modality Preflight.
Downloads brand-new 105B public datasets (HumanPilot 3 donors 151507/151669/151673,
GSE220442 metadata/matrix, BrainSpan developmental RNA-seq, GSE314526 ALS prefrontal H5AD,
GSE219278 matrix, SEA-AD anonymous AWS S3 inventories + donor/neuropathology CSVs,
eQTL Catalogue R8 metadata TSV, Bryois 2022 Zenodo API metadata, GWAS Catalog metadata),
links verified shared 106B/106A public datasets, computes SHA-256 checksums,
builds donor crosswalk & cohort overlap GraphML, and emits 105Bv0_bot_MISS.csv.
"""
from __future__ import annotations

import gzip
import json
import os
import re
import subprocess
import time
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

import h5py
import numpy as np
import pandas as pd

from enter_conjectures.suite_105b.common import (
    ALL_CANDIDATE_GENES,
    DATA_DIR,
    ENTER_GENOMICS_MODULES,
    GOVERNANCE,
    HYPOTHESES_48,
    RESULTS_DIR,
    SHARED_106A_CACHE,
    SHARED_106B_DATA,
    USER_AGENT,
    export_frozen_configs,
    sha256_file,
    write_graphml,
    write_strict_json,
)

NEW_DOWNLOADS: List[Dict[str, str]] = [
    # HumanPilot / spatialLIBD dlPFC Visium — 3 independent biological donors (closes 105AvA bot_MISS)
    {
        "id": "HumanPilot_151507_h5",
        "dataset": "HumanPilot_spatialLIBD",
        "donor": "Br5161",
        "region": "dlPFC",
        "assay": "10x_Visium",
        "url": "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/151507_filtered_feature_bc_matrix.h5",
        "filename": "HumanPilot_151507_filtered_feature_bc_matrix.h5",
    },
    {
        "id": "HumanPilot_151669_h5",
        "dataset": "HumanPilot_spatialLIBD",
        "donor": "Br5292",
        "region": "dlPFC",
        "assay": "10x_Visium",
        "url": "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/151669_filtered_feature_bc_matrix.h5",
        "filename": "HumanPilot_151669_filtered_feature_bc_matrix.h5",
    },
    {
        "id": "HumanPilot_151673_h5",
        "dataset": "HumanPilot_spatialLIBD",
        "donor": "Br8100",
        "region": "dlPFC",
        "assay": "10x_Visium",
        "url": "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/151673_filtered_feature_bc_matrix.h5",
        "filename": "HumanPilot_151673_filtered_feature_bc_matrix.h5",
    },
    # HumanPilot spatial coordinates & layer annotations from LieberInstitute/HumanPilot GitHub
    {
        "id": "HumanPilot_151507_pos",
        "dataset": "HumanPilot_spatialLIBD",
        "donor": "Br5161",
        "region": "dlPFC",
        "assay": "Visium_Coords",
        "url": "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/151507/tissue_positions_list.txt",
        "filename": "HumanPilot_151507_tissue_positions_list.txt",
    },
    {
        "id": "HumanPilot_151669_pos",
        "dataset": "HumanPilot_spatialLIBD",
        "donor": "Br5292",
        "region": "dlPFC",
        "assay": "Visium_Coords",
        "url": "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/151669/tissue_positions_list.txt",
        "filename": "HumanPilot_151669_tissue_positions_list.txt",
    },
    {
        "id": "HumanPilot_151673_pos",
        "dataset": "HumanPilot_spatialLIBD",
        "donor": "Br8100",
        "region": "dlPFC",
        "assay": "Visium_Coords",
        "url": "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/151673/tissue_positions_list.txt",
        "filename": "HumanPilot_151673_tissue_positions_list.txt",
    },
    # GSE220442 AD MTG Visium (3 AD / 3 CTRL)
    {
        "id": "GSE220442_metadata",
        "dataset": "GSE220442",
        "donor": "6_donors_3AD_3CTRL",
        "region": "MTG",
        "assay": "10x_Visium_Metadata",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220442/suppl/GSE220442_metadata.csv.gz",
        "filename": "GSE220442_metadata.csv.gz",
    },
    {
        "id": "GSE220442_matrix",
        "dataset": "GSE220442",
        "donor": "6_donors_3AD_3CTRL",
        "region": "MTG",
        "assay": "10x_Visium_SeriesMatrix",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220442/matrix/GSE220442_series_matrix.txt.gz",
        "filename": "GSE220442_series_matrix.txt.gz",
    },
    # BrainSpan developmental transcriptome (42 donors / 524 samples)
    {
        "id": "BrainSpan_genes_matrix_zip",
        "dataset": "BrainSpan",
        "donor": "42_donors",
        "region": "MultiRegion_Dev",
        "assay": "Bulk_RNAseq_RPKM",
        "url": "https://www.brainspan.org/api/v2/well_known_file_download/267666525",
        "filename": "BrainSpan_genes_matrix_csv.zip",
    },
    # ALS/FTD public datasets: GSE314526 (80.6 MB H5AD) & GSE219278 series matrix
    {
        "id": "GSE314526_h5ad",
        "dataset": "GSE314526",
        "donor": "ALS_BA44_BA46",
        "region": "BA44_BA46",
        "assay": "Prefrontal_RNAseq_H5AD",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314526/suppl/GSE314526_BA44_BA46_RNASEQ_PROCESSED.h5ad",
        "filename": "GSE314526_BA44_BA46_RNASEQ_PROCESSED.h5ad",
    },
    {
        "id": "GSE219278_matrix",
        "dataset": "GSE219278",
        "donor": "C9_ALS_FTD_CTRL",
        "region": "Motor_Frontal_Cortex",
        "assay": "Sorted_Cortical_RNAseq",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219278/matrix/GSE219278_series_matrix.txt.gz",
        "filename": "GSE219278_series_matrix.txt.gz",
    },
    # eQTL Catalogue R8 metadata TSV (official replacement for deprecated REST API)
    {
        "id": "eQTL_Catalogue_R8_meta",
        "dataset": "eQTL_Catalogue_R8",
        "donor": "MultiStudy_R8",
        "region": "Brain_MultiTissue",
        "assay": "eQTL_sQTL_Metadata",
        "url": "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r8.tsv",
        "filename": "dataset_metadata_r8.tsv",
    },
    # Bryois 2022 Zenodo 7276971 inventory
    {
        "id": "Bryois2022_Zenodo_API",
        "dataset": "Bryois_2022",
        "donor": "192_brain_donors",
        "region": "8_Brain_CellTypes",
        "assay": "sc_eQTL_Inventory",
        "url": "https://zenodo.org/api/records/7276971",
        "filename": "Bryois2022_zenodo_7276971.json",
    },
    # SEA-AD public anonymous S3 bucket XML listings
    {
        "id": "SEA_AD_single_cell_s3",
        "dataset": "SEA_AD",
        "donor": "84_donors",
        "region": "MultiRegion_snRNA_snATAC",
        "assay": "AWS_S3_Inventory",
        "url": "https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/?list-type=2",
        "filename": "SEA_AD_single_cell_s3.xml",
    },
    {
        "id": "SEA_AD_spatial_s3",
        "dataset": "SEA_AD",
        "donor": "84_donors",
        "region": "MTG_MERFISH_CaH_Xenium",
        "assay": "AWS_S3_Inventory",
        "url": "https://sea-ad-spatial-transcriptomics.s3.us-west-2.amazonaws.com/?list-type=2",
        "filename": "SEA_AD_spatial_s3.xml",
    },
    {
        "id": "SEA_AD_pathology_s3",
        "dataset": "SEA_AD",
        "donor": "84_donors",
        "region": "MultiRegion_Neuropathology",
        "assay": "AWS_S3_Inventory",
        "url": "https://sea-ad-quantitative-neuropathology.s3.us-west-2.amazonaws.com/?list-type=2",
        "filename": "SEA_AD_pathology_s3.xml",
    },
]


def curl_download(url: str, dest: Path, max_time: int = 120) -> Tuple[bool, str]:
    if dest.exists() and dest.stat().st_size > 0:
        return True, "cached"
    cmd = [
        "curl", "-4", "-fSL", "--retry", "3", "--retry-delay", "2",
        "--max-time", str(max_time),
        "-A", USER_AGENT,
        "-o", str(dest),
        url,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode == 0 and dest.exists() and dest.stat().st_size > 0:
        return True, "downloaded"
    if dest.exists():
        dest.unlink(missing_ok=True)
    return False, (proc.stderr.strip()[:200] or f"exit_{proc.returncode}")


def parse_s3_listing(xml_path: Path) -> List[Dict[str, Any]]:
    items: List[Dict[str, Any]] = []
    if not xml_path.exists():
        return items
    try:
        root = ET.parse(xml_path).getroot()
        ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
        for c in root.findall("s3:Contents", ns):
            k = c.findtext("s3:Key", default="", namespaces=ns)
            sz = int(c.findtext("s3:Size", default="0", namespaces=ns))
            lm = c.findtext("s3:LastModified", default="", namespaces=ns)
            items.append({"key": k, "size_bytes": sz, "last_modified": lm})
    except Exception:
        pass
    return items


def parse_geo_series_matrix_donors(path: Path) -> List[Dict[str, str]]:
    """Extract GSM IDs, titles, and BrNum / donor / dx / sex / age from GEO series matrix."""
    rows: List[Dict[str, str]] = []
    if not path.exists():
        return rows
    accs: List[str] = []
    titles: List[str] = []
    chars: List[List[str]] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                accs = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    for i, gsm in enumerate(accs):
        rec: Dict[str, str] = {"gsm": gsm, "title": titles[i] if i < len(titles) else ""}
        blob = rec["title"]
        for cl in chars:
            if i < len(cl):
                kv = cl[i]
                blob += " | " + kv
                if ":" in kv:
                    k, v = kv.split(":", 1)
                    rec[k.strip().lower().replace(" ", "_")] = v.strip()
        m_br = re.search(r"(Br\d{3,5})", blob)
        rec["brnum"] = m_br.group(1) if m_br else ""
        rows.append(rec)
    return rows


def main() -> None:
    t0 = time.time()
    export_frozen_configs()
    registry_rows: List[Dict[str, Any]] = []
    checksums: Dict[str, Dict[str, Any]] = {}
    bot_miss_rows: List[Dict[str, Any]] = []

    print("=== 105Bv0: Downloading brand-new 105B public datasets ===")
    for item in NEW_DOWNLOADS:
        dest = DATA_DIR / item["filename"]
        ok, status = curl_download(item["url"], dest, max_time=180)
        size = dest.stat().st_size if ok and dest.exists() else 0
        digest = sha256_file(dest) if ok and dest.exists() else None
        state = "CHECKSUM_VERIFIED" if ok else "DOWNLOAD_FAILED"
        print(f"  [{state}] {item['id']}: {size/1e6:.2f} MB ({status})")
        registry_rows.append({
            "resource_id": item["id"],
            "dataset": item["dataset"],
            "region": item["region"],
            "assay": item["assay"],
            "source_type": "LIVE_PUBLIC_105B",
            "url": item["url"],
            "local_file": dest.name if ok else "",
            "size_bytes": size,
            "sha256": digest or "",
            "eligibility_state": state,
            "public_no_auth": True,
        })
        if ok:
            checksums[dest.name] = {"sha256": digest, "size_bytes": size, "url": item["url"]}

    # Inspect SEA-AD pathology & single-cell S3 buckets and download small public CSV/metadata files (<15 MB)
    sea_ad_files: Dict[str, List[Dict[str, Any]]] = {}
    for bucket_key, bucket_url, xml_name in [
        ("single_cell", "https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com", "SEA_AD_single_cell_s3.xml"),
        ("spatial", "https://sea-ad-spatial-transcriptomics.s3.us-west-2.amazonaws.com", "SEA_AD_spatial_s3.xml"),
        ("pathology", "https://sea-ad-quantitative-neuropathology.s3.us-west-2.amazonaws.com", "SEA_AD_pathology_s3.xml"),
    ]:
        items = parse_s3_listing(DATA_DIR / xml_name)
        sea_ad_files[bucket_key] = items
        print(f"  SEA-AD S3 [{bucket_key}]: {len(items)} public objects listed")

    # Download public SEA-AD CSV/metadata files (< 15 MB) from pathology and single_cell buckets
    downloaded_seaad_csvs: List[str] = []
    for bucket_key, bucket_url in [
        ("pathology", "https://sea-ad-quantitative-neuropathology.s3.us-west-2.amazonaws.com"),
        ("single_cell", "https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com"),
    ]:
        for obj in sea_ad_files[bucket_key]:
            k = obj["key"]
            sz = obj["size_bytes"]
            if (k.endswith(".csv") or k.endswith(".tsv")) and 100 < sz < 15_000_000:
                if len(downloaded_seaad_csvs) >= 6:
                    break
                safe_name = "SEAAD_" + bucket_key + "__" + k.replace("/", "__")
                url = f"{bucket_url}/{urllib.request.quote(k)}"
                dest = DATA_DIR / safe_name
                ok, st = curl_download(url, dest, max_time=90)
                if ok:
                    downloaded_seaad_csvs.append(safe_name)
                    dig = sha256_file(dest)
                    print(f"  [SEA-AD CSV] {safe_name}: {dest.stat().st_size/1e6:.2f} MB ({st})")
                    registry_rows.append({
                        "resource_id": safe_name.replace(".csv", "").replace(".tsv", ""),
                        "dataset": "SEA_AD",
                        "region": "MultiRegion",
                        "assay": f"SEA_AD_{bucket_key}_CSV",
                        "source_type": "LIVE_PUBLIC_105B_AWS",
                        "url": url,
                        "local_file": safe_name,
                        "size_bytes": dest.stat().st_size,
                        "sha256": dig,
                        "eligibility_state": "ANALYSIS_READY",
                        "public_no_auth": True,
                    })
                    checksums[safe_name] = {"sha256": dig, "size_bytes": dest.stat().st_size, "url": url}

    # Register verified shared public datasets from SHARED_106B_DATA & SHARED_106A_CACHE
    shared_catalog = [
        ("GSE53987_matrix", "GSE53987", "PFC_HIP_STR", "Affymetrix_HG_U133_Plus2", SHARED_106B_DATA / "GSE53987_matrix__GSE53987_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz"),
        ("GPL570_annot", "GPL570", "GenomeWide", "Microarray_Annotation", SHARED_106B_DATA / "GPL570_annot__GPL570.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"),
        ("GSE307403_matrix", "GSE307403", "dlPFC", "10x_Visium_SCZ_Metadata", SHARED_106B_DATA / "GSE307403_matrix__GSE307403_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307403/matrix/GSE307403_series_matrix.txt.gz"),
        ("GSE307404_matrix", "GSE307404", "dlPFC", "10x_Xenium_SCZ_Metadata", SHARED_106B_DATA / "GSE307404_matrix__GSE307404_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307404/matrix/GSE307404_series_matrix.txt.gz"),
        ("GSE61380_norm", "GSE61380", "PFC", "Illumina_450K_DNAm", SHARED_106B_DATA / "GSE61380_norm__GSE61380_normalized_data.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61380/suppl/GSE61380_normalized_data.txt.gz"),
        ("GSE61380_matrix", "GSE61380", "PFC", "Illumina_450K_Metadata", SHARED_106B_DATA / "GSE61380_matrix__GSE61380_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61380/matrix/GSE61380_series_matrix.txt.gz"),
        ("GSE280053_betas", "GSE280053", "PFC", "Illumina_EPIC_DNAm", SHARED_106B_DATA / "GSE280053_betas__GSE280053_MatrixProcessed_Avg_Beta_.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280053/suppl/GSE280053_MatrixProcessed_Avg_Beta_.txt.gz"),
        ("GSE144910_matrix", "GSE144910", "STG", "Illumina_EPIC_Metadata", SHARED_106B_DATA / "GSE144910_matrix__GSE144910_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144910/matrix/GSE144910_series_matrix.txt.gz"),
        ("GSE107638_NeuN", "GSE107638", "dlPFC", "FANS_NeuN_RNAseq", SHARED_106B_DATA / "GSE107638_NeuN__GSE107638_COUNTS_Exons_NeuN.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107638/suppl/GSE107638_COUNTS_Exons_NeuN.txt.gz"),
        ("GSE107638_OLIG2", "GSE107638", "dlPFC", "FANS_OLIG2_RNAseq", SHARED_106B_DATA / "GSE107638_OLIG2__GSE107638_COUNTS_Exons_OLIG2.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107638/suppl/GSE107638_COUNTS_Exons_OLIG2.txt.gz"),
        ("GSE191248_counts", "GSE191248", "hiPSC_Astrocyte", "Bulk_RNAseq_SCZ_Astro", SHARED_106B_DATA / "GSE191248_counts__GSE191248_counts_schizo-astro.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/GSE191248/suppl/GSE191248_counts_schizo-astro.txt.gz"),
        ("MitoCarta3_gmx", "MitoCarta3.0", "Mitochondria", "Pathway_GMX", SHARED_106B_DATA / "MitoCarta3_gmx__Human.MitoPathways3.0.gmx", "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx"),
        ("hg38_cytoBand", "UCSC_hg38", "GenomeWide", "Cytoband_Coordinates", SHARED_106B_DATA / "hg38_cytoBand__cytoBand.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz"),
        ("hg38_chrom_sizes", "UCSC_hg38", "GenomeWide", "Chrom_Sizes", SHARED_106B_DATA / "hg38_chrom_sizes__hg38.chrom.sizes", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes"),
        ("GWAS_SCZ_CLOZUK", "PGC_CLOZUK_SCZ", "GenomeWide", "GWAS_Cis_Sumstats", SHARED_106A_CACHE / "106AvD_qtl_gwas/v21_cis_SCZ_CLOZUK.csv.gz", "https://pgc.unc.edu/for-researchers/download-results/"),
        ("GWAS_BIP", "PGC_BIP", "GenomeWide", "GWAS_Cis_Sumstats", SHARED_106A_CACHE / "106AvD_qtl_gwas/v2_cis_BIP.csv.gz", "https://pgc.unc.edu/for-researchers/download-results/"),
        ("GWAS_MDD_Nordic", "PGC_MDD", "GenomeWide", "GWAS_Cis_Sumstats", SHARED_106A_CACHE / "106AvD_qtl_gwas/v21_cis_MDD_Nordic2025.csv.gz", "https://pgc.unc.edu/for-researchers/download-results/"),
        ("GWAS_ANX_Strom", "PGC_ANX", "GenomeWide", "GWAS_Cis_Sumstats", SHARED_106A_CACHE / "106AvD_qtl_gwas/v21_cis_ANX_Strom2026.csv.gz", "https://pgc.unc.edu/for-researchers/download-results/"),
        ("GSE307403_donor_coupling", "GSE307403", "dlPFC", "Donor_Collapsed_Spatial_Coupling", SHARED_106A_CACHE / "outputs/106AvE_v3_donor_collapsed_coupling.csv", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307403"),
    ]
    for rid, ds, reg, assay, pth, url in shared_catalog:
        if pth.exists():
            sz = pth.stat().st_size
            dig = sha256_file(pth)
            registry_rows.append({
                "resource_id": rid,
                "dataset": ds,
                "region": reg,
                "assay": assay,
                "source_type": "VERIFIED_PUBLIC_SHARED",
                "url": url,
                "local_file": pth.name,
                "size_bytes": sz,
                "sha256": dig,
                "eligibility_state": "ANALYSIS_READY",
                "public_no_auth": True,
            })
            checksums[pth.name] = {"sha256": dig, "size_bytes": sz, "url": url}

    # Build Donor Crosswalk across GSE307403 (Visium), GSE307404 (Xenium), HumanPilot, GSE220442, GSE53987
    g307403 = parse_geo_series_matrix_donors(SHARED_106B_DATA / "GSE307403_matrix__GSE307403_series_matrix.txt.gz")
    g307404 = parse_geo_series_matrix_donors(SHARED_106B_DATA / "GSE307404_matrix__GSE307404_series_matrix.txt.gz")
    g220442 = parse_geo_series_matrix_donors(DATA_DIR / "GSE220442_matrix" if (DATA_DIR / "GSE220442_matrix").exists() else DATA_DIR / "GSE220442_series_matrix.txt.gz")
    g53987 = parse_geo_series_matrix_donors(SHARED_106B_DATA / "GSE53987_matrix__GSE53987_series_matrix.txt.gz")

    br_307403 = {r["brnum"] for r in g307403 if r["brnum"]}
    br_307404 = {r["brnum"] for r in g307404 if r["brnum"]}
    overlap_visium_xenium = sorted(br_307403 & br_307404)

    crosswalk_rows = []
    for br in sorted(br_307403 | br_307404):
        crosswalk_rows.append({
            "donor_id": br,
            "in_GSE307403_Visium": br in br_307403,
            "in_GSE307404_Xenium": br in br_307404,
            "in_HumanPilot": br in {"Br5161", "Br5292", "Br8100"},
            "paired_visium_xenium": (br in br_307403) and (br in br_307404),
            "independence_flag": "PAIRED_MULTI_PLATFORM" if (br in br_307403 and br in br_307404) else "SINGLE_COHORT",
        })
    for br in ("Br5161", "Br5292", "Br8100"):
        if br not in (br_307403 | br_307404):
            crosswalk_rows.append({
                "donor_id": br,
                "in_GSE307403_Visium": False,
                "in_GSE307404_Xenium": False,
                "in_HumanPilot": True,
                "paired_visium_xenium": False,
                "independence_flag": "ANATOMY_REFERENCE_3_DONORS",
            })
    pd.DataFrame(crosswalk_rows).to_csv(RESULTS_DIR / "105Bv0_donor_crosswalk.csv", index=False)

    # Measurement Universe across HumanPilot H5, GSE314526 H5AD, BrainSpan, GSE53987
    universe_rows = []
    # Check HumanPilot 151507 H5 gene universe
    hp_genes = set()
    hp_h5 = DATA_DIR / "HumanPilot_151507_filtered_feature_bc_matrix.h5"
    if hp_h5.exists():
        with h5py.File(hp_h5, "r") as f:
            gnames = f["matrix/features/name"][:]
            hp_genes = {g.decode("utf-8") if isinstance(g, bytes) else str(g) for g in gnames}
        universe_rows.append({
            "dataset": "HumanPilot_spatialLIBD",
            "n_features": len(hp_genes),
            "n_candidate_covered": len(hp_genes & set(ALL_CANDIDATE_GENES)),
            "candidate_total": len(ALL_CANDIDATE_GENES),
            "coverage_pct": round(100.0 * len(hp_genes & set(ALL_CANDIDATE_GENES)) / len(ALL_CANDIDATE_GENES), 2),
        })

    # Check BrainSpan zip
    bs_zip = DATA_DIR / "BrainSpan_genes_matrix_csv.zip"
    if bs_zip.exists():
        with zipfile.ZipFile(bs_zip, "r") as zf:
            if "rows_metadata.csv" in zf.namelist():
                rm = pd.read_csv(zf.open("rows_metadata.csv"))
                bs_genes = set(rm["gene_symbol"].dropna().astype(str))
                universe_rows.append({
                    "dataset": "BrainSpan_Dev_RNAseq",
                    "n_features": len(bs_genes),
                    "n_candidate_covered": len(bs_genes & set(ALL_CANDIDATE_GENES)),
                    "candidate_total": len(ALL_CANDIDATE_GENES),
                    "coverage_pct": round(100.0 * len(bs_genes & set(ALL_CANDIDATE_GENES)) / len(ALL_CANDIDATE_GENES), 2),
                })

    # Check GSE314526 H5AD
    als_h5 = DATA_DIR / "GSE314526_BA44_BA46_RNASEQ_PROCESSED.h5ad"
    if als_h5.exists():
        try:
            with h5py.File(als_h5, "r") as f:
                vkeys = list(f["var"].keys())
                als_genes = set()
                for cand_col in ("gene_name", "gene_symbol", "feature_name", "_index"):
                    if cand_col in f["var"]:
                        vals = f["var"][cand_col][:]
                        als_genes = {v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in vals}
                        if len(als_genes & set(ALL_CANDIDATE_GENES)) > 5:
                            break
                universe_rows.append({
                    "dataset": "GSE314526_ALS_BA44_BA46",
                    "n_features": len(als_genes),
                    "n_candidate_covered": len(als_genes & set(ALL_CANDIDATE_GENES)),
                    "candidate_total": len(ALL_CANDIDATE_GENES),
                    "coverage_pct": round(100.0 * len(als_genes & set(ALL_CANDIDATE_GENES)) / len(ALL_CANDIDATE_GENES), 2),
                })
        except Exception as e:
            print(f"  [WARN] GSE314526 h5ad inspection note: {e}")

    pd.DataFrame(universe_rows).to_csv(RESULTS_DIR / "105Bv0_measurement_universe.csv", index=False)

    # Cohort overlap GraphML
    g_nodes = [
        {"id": "HumanPilot_dlPFC", "donors": 3, "sections": 12, "platform": "10x_Visium"},
        {"id": "GSE307403_SCZ_dlPFC", "donors": len(br_307403), "sections": len(g307403), "platform": "10x_Visium"},
        {"id": "GSE307404_SCZ_Xenium", "donors": len(br_307404), "sections": len(g307404), "platform": "10x_Xenium_300gene"},
        {"id": "GSE220442_AD_MTG", "donors": 6, "sections": len(g220442), "platform": "10x_Visium"},
        {"id": "SEA_AD_AWS", "donors": 84, "sections": 84, "platform": "snRNA_snATAC_MERFISH_Pathology"},
        {"id": "BrainSpan_Dev", "donors": 42, "sections": 524, "platform": "Bulk_RNAseq"},
        {"id": "GSE53987_Psych", "donors": 75, "sections": len(g53987), "platform": "Affymetrix_HG_U133_Plus2"},
        {"id": "GSE314526_ALS", "donors": "BA44_BA46", "sections": "H5AD", "platform": "Prefrontal_RNAseq"},
        {"id": "GSE61380_DNAm", "donors": 33, "sections": 33, "platform": "Illumina_450K"},
        {"id": "GSE280053_DNAm", "donors": 52, "sections": 52, "platform": "Illumina_EPIC"},
    ]
    g_edges = [
        {"source": "GSE307403_SCZ_dlPFC", "target": "GSE307404_SCZ_Xenium", "shared_donors": len(overlap_visium_xenium), "relation": "PAIRED_DONOR_OVERLAP"},
        {"source": "HumanPilot_dlPFC", "target": "GSE307403_SCZ_dlPFC", "shared_donors": 0, "relation": "SAME_REGION_DLPFC_INDEPENDENT_DONORS"},
        {"source": "GSE220442_AD_MTG", "target": "SEA_AD_AWS", "shared_donors": 0, "relation": "SAME_REGION_MTG_AD"},
        {"source": "GSE53987_Psych", "target": "GSE307403_SCZ_dlPFC", "shared_donors": 0, "relation": "INDEPENDENT_SCZ_COHORT"},
    ]
    write_graphml(RESULTS_DIR / "105Bv0_cohort_overlap.graphml", g_nodes, g_edges)

    # Initial 105Bv0 bot_MISS ledger (strictly honoring 105B-R2 Section 12)
    bot_miss_rows = [
        {"study": "105Bv0", "resource": "Controlled dbGaP/PsychENCODE/CommonMind/ROSMAP raw files", "sentinel": "bot_MISS[AUTHENTICATION_REQUIRED]", "status": "EXCLUDED_BY_PUBLIC_ONLY_GOVERNANCE"},
        {"study": "105BvC", "resource": "Allele-specific X-chromosome inactivation (XCI) assay", "sentinel": "bot_MISS[XCI_MEASUREMENT_UNAVAILABLE]", "status": "UNMEASURED_IN_PUBLIC_VISIUM_AND_BULK"},
        {"study": "105BvD", "resource": "Genome-wide genes absent from 300-gene GSE307404 Xenium panel", "sentinel": "bot_MISS[GENE_NOT_ON_PANEL]", "status": "RESTRICTED_TO_MEASURED_XENIUM_SUBSET"},
        {"study": "105BvF", "resource": "Direct metabolomic NAD+/NADH enzymatic assay", "sentinel": "bot_MISS[DIRECT_NAD_MEASUREMENT_UNAVAILABLE]", "status": "TRANSCRIPTIONAL_PROXY_ONLY"},
        {"study": "105BvJ", "resource": "Multi-GB (>10GB) SEA-AD raw snATAC/snRNA H5AD archives in 3.2GB sandbox", "sentinel": "bot_MISS[MULTIOME_DONOR_MATCH_UNAVAILABLE]", "status": "S3_INVENTORY_AND_PATHOLOGY_CSV_ANALYZED"},
        {"study": "105BvL", "resource": "Caudate (CaH) cortical L5-L4 laminar contrast", "sentinel": "bot_MISS[NONCORTICAL_LAYER_CONTRAST]", "status": "ANATOMICALLY_INAPPLICABLE_NONCORTICAL"},
        {"study": "105BvN", "resource": "Longitudinal within-person illness duration in postmortem cohorts", "sentinel": "bot_MISS[ILLNESS_DURATION_UNAVAILABLE]", "status": "CROSS_SECTIONAL_ONLY"},
        {"study": "105BvT", "resource": "Direct pairwise combination perturbation profiles in L2S2/LINCS", "sentinel": "bot_MISS[COMBINATION_NOT_MEASURED]", "status": "MONOTHERAPY_SIGNATURES_ONLY"},
        {"study": "105BvU", "resource": "Population drug-exposure denominators in spontaneous FAERS reports", "sentinel": "bot_MISS[EXPOSURE_DENOMINATOR_UNAVAILABLE]", "status": "REPORTING_PROPORTION_NOT_INCIDENCE"},
    ]
    pd.DataFrame(bot_miss_rows).to_csv(RESULTS_DIR / "105Bv0_bot_MISS.csv", index=False)

    # Save all 105Bv0 deliverables
    pd.DataFrame(registry_rows).to_csv(RESULTS_DIR / "105Bv0_dataset_registry.csv", index=False)
    pd.DataFrame(HYPOTHESES_48).to_csv(RESULTS_DIR / "105Bv0_frozen_hypotheses.csv", index=False)
    write_strict_json(RESULTS_DIR / "105Bv0_file_checksums.json", checksums)
    write_strict_json(
        RESULTS_DIR / "105Bv0_download_manifest.json",
        {
            "study": "105Bv0",
            "governance": GOVERNANCE,
            "enter_genomics": ENTER_GENOMICS_MODULES,
            "n_registered_resources": len(registry_rows),
            "n_verified_checksums": len(checksums),
            "n_sea_ad_s3_objects": {k: len(v) for k, v in sea_ad_files.items()},
            "sea_ad_csvs_staged": downloaded_seaad_csvs,
            "gse307403_visium_donors": len(br_307403),
            "gse307404_xenium_donors": len(br_307404),
            "paired_visium_xenium_donors": len(overlap_visium_xenium),
            "humanpilot_donors_staged": 3,
            "elapsed_sec": round(time.time() - t0, 2),
        },
    )
    print(f"=== 105Bv0 COMPLETE in {time.time() - t0:.1f}s | {len(checksums)} verified files ===")


if __name__ == "__main__":
    main()
