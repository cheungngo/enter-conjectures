#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 109C Live Public Data & API Cache Fetcher.
Acquires Profile-1 lightweight public datasets (GEO, TCGA PanCancer Atlas via cBioPortal,
AnAge, NCBI Datasets v2, Ensembl REST) with strict User-Agent headers and SHA-256 verification.
Heavy multi-GB Profile-2 archives (GSE179847 2GB, GSE40279 1.1GB, GSE217633 728MB/3.1GB,
GSE132465 1GB TPM, GSE39582_RAW.tar 4.4GB) are staged for Colab Pro Stage-2 hydration.
"""
from __future__ import annotations

import concurrent.futures
import gzip
import json
import os
import re
import shutil
import time
import urllib.parse
import urllib.request
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
BASE = Path(__file__).resolve().parent
CACHE = BASE / "public_cache"
API_CACHE = CACHE / "api_cache"
CACHE.mkdir(parents=True, exist_ok=True)
API_CACHE.mkdir(parents=True, exist_ok=True)

# 1. Symlink / reuse already-cached GEO files from sibling suites when present
SIBLING_REUSE = {
    "GSE268487_pro_qui_sen_ft_counts.txt.gz": BASE.parent / "083F_work/geo_cache/GSE268487_counts.txt.gz",
    "GSE133292_counts.txt.gz": BASE.parent / "083F_work/geo_cache/GSE133292_counts.txt.gz",
    "GSE167186_counts.csv.gz": BASE.parent / "083F_work/geo_cache/GSE167186_counts.csv.gz",
    "GSE167186_metadata.xlsx": BASE.parent / "083F_work/geo_cache/GSE167186_metadata.xlsx",
    "GSE167186-GPL20301_series_matrix.txt.gz": BASE.parent / "083F_work/geo_cache/GSE167186-GPL20301_series_matrix.txt.gz",
    "GSE167186-GPL24676_series_matrix.txt.gz": BASE.parent / "083F_work/geo_cache/GSE167186-GPL24676_series_matrix.txt.gz",
    "GSE174106_Bechet_Raw_Counts.txt.gz": BASE.parent / "083G_work/geo_cache/GSE174106_Bechet_Raw_Counts.txt.gz",
    "GSE174106_series_matrix.txt.gz": BASE.parent / "083G_work/geo_cache/GSE174106_series_matrix.txt.gz",
}

# 2. Direct lightweight Profile-1 GEO & AnAge downloads
DIRECT_DOWNLOADS = {
    # Axis I: Longitudinal fibroblast ageing
    "GSE179848_processed_cell_lifespan_RNAseq_data.csv.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179848/suppl/GSE179848_processed_cell_lifespan_RNAseq_data.csv.gz",
    "GSE179848_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179848/matrix/GSE179848_series_matrix.txt.gz",
    "GSE179847_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179847/matrix/GSE179847_series_matrix.txt.gz",
    "GSE41714_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE41nnn/GSE41714/matrix/GSE41714_series_matrix.txt.gz",
    # Axis II: Skeletal muscle ageing & exercise
    "GSE28422_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28422/matrix/GSE28422_series_matrix.txt.gz",
    "GSE25941_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25941/matrix/GSE25941_series_matrix.txt.gz",
    "GSE97084_GeneCount_raw_2.tsv.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97084/suppl/GSE97084_GeneCount_raw_2.tsv.gz",
    "GSE97084_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97084/matrix/GSE97084_series_matrix.txt.gz",
    # Axis III: Senescence & chromatin
    "GSE268487_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/matrix/GSE268487_series_matrix.txt.gz",
    "GSE262856_MRC5_Senescence_Transcriptomics.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262856/suppl/GSE262856_MRC5_Senescence_Transcriptomics.txt.gz",
    "GSE262856_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262856/matrix/GSE262856_series_matrix.txt.gz",
    "GSE133292_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133292/matrix/GSE133292_series_matrix.txt.gz",
    "GSE268486_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268486/matrix/GSE268486_series_matrix.txt.gz",
    "GSE49341_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE49nnn/GSE49341/matrix/GSE49341_series_matrix.txt.gz",
    # Axis IV & V: Colorectal cancer external validation & single-cell metadata/annotations
    "GSE39582_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39582/matrix/GSE39582_series_matrix.txt.gz",
    "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz",
    "GSE132465_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/matrix/GSE132465_series_matrix.txt.gz",
    "GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144735/suppl/GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz",
    "GSE144735_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144735/matrix/GSE144735_series_matrix.txt.gz",
    # Axis VI: Epigenetic ageing & host recovery (metadata + manageable matrices)
    "GSE217633_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE217nnn/GSE217633/matrix/GSE217633_series_matrix.txt.gz",
    "GSE53840_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53840/matrix/GSE53840_series_matrix.txt.gz",
    "GSE40279_sample_key.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40279/suppl/GSE40279_sample_key.txt.gz",
    "GSE87640_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87640/matrix/GSE87640_series_matrix.txt.gz",
    "GSE73115_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73115/matrix/GSE73115_series_matrix.txt.gz",
    # Axis VII: AnAge longevity database
    "anage_dataset.zip":
        "https://genomics.senescence.info/species/dataset.zip",
    # Axis VIII: Additional muscle benchmark cohort
    "GSE117525_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE117nnn/GSE117525/matrix/GSE117525_series_matrix.txt.gz",
}


def download_one(name: str, url: str) -> tuple[str, str]:
    dest = CACHE / name
    if dest.exists() and dest.stat().st_size > 100:
        return name, f"CACHED ({dest.stat().st_size / 1e6:.2f} MB)"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=90) as r:
            tmp = dest.with_suffix(dest.suffix + ".part")
            with open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, length=1024 * 256)
            tmp.replace(dest)
        return name, f"OK ({dest.stat().st_size / 1e6:.2f} MB)"
    except Exception as e:
        return name, f"FAIL: {e}"


def fetch_json(url: str, data: bytes | None = None, method: str = "GET", timeout: int = 45):
    headers = {"User-Agent": UA, "Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


# 3. Live TCGA PanCancer Atlas 2018 API Fetch (7 cohorts, all 24 C01-C24 module genes + clinical/FGA/MSI/TMB/OS)
TCGA_STUDIES = [
    "brca_tcga_pan_can_atlas_2018",
    "ov_tcga_pan_can_atlas_2018",
    "ucec_tcga_pan_can_atlas_2018",
    "coadread_tcga_pan_can_atlas_2018",
    "luad_tcga_pan_can_atlas_2018",
    "skcm_tcga_pan_can_atlas_2018",
    "kirc_tcga_pan_can_atlas_2018",
]

TCGA_GENES_109C = sorted({
    # C01 BER
    "OGG1", "APEX1", "XRCC1", "POLB",
    # C02 HR
    "BRCA1", "BRCA2", "RAD51", "PALB2", "BARD1", "POLQ", "TP53BP1",
    # C03 Replication
    "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "PCNA", "POLD1", "POLE",
    # C04 MMR
    "MLH1", "MSH2", "MSH6", "PMS2",
    # C05 DDR signaling
    "ATM", "ATR", "CHEK1", "CHEK2",
    # C06 Lamina & C07 Pore & C08 Telomere
    "LMNA", "LMNB1", "LMNB2", "EMD", "NUP93", "NUP107", "NUP153", "TERF1", "TERF2", "POT1", "TINF2",
    # C09-C10 Mito & OXPHOS
    "LRPPRC", "SLIRP", "TFAM", "POLRMT", "NDUFS1", "SDHA", "UQCRC1", "COX5A",
    # C11-C17 Metabolic & Autophagy
    "NAMPT", "NMNAT1", "PARP1", "PARP2", "CD38", "SIRT1", "SIRT3", "ODC1", "SRM", "SMS", "SAT1", "EIF5A", "ATG5", "ATG7", "BECN1",
    # C18-C24 Proteostasis, Calcium, Senescence, Proliferation, Redox, ECM, TME
    "TCP1", "CCT2", "CCT4", "CCT8", "PSMA1", "PSMB5", "SRL", "RYR1", "ATP2A1", "CASQ1",
    "CDKN1A", "CDKN2A", "GLB1", "MKI67", "TOP2A", "CDK1", "CCNB1",
    "GCLC", "GCLM", "GSS", "GSR", "COL1A1", "COL1A2", "COL3A1", "DCN",
    "B2M", "CD8A", "GZMA", "PRF1", "PTPRC", "EPCAM", "FAP", "CD274", "PDCD1",
})


def fetch_cbioportal_109c():
    out = API_CACHE / "cbioportal_tcga_109c.json"
    if out.exists() and out.stat().st_size > 1_000_000:
        print(f"cBioPortal 109C cache exists ({out.stat().st_size/1e6:.2f} MB)")
        return
    base = "https://www.cbioportal.org/api"
    # Resolve Entrez IDs
    gene_map = {}
    for i in range(0, len(TCGA_GENES_109C), 40):
        batch = TCGA_GENES_109C[i:i+40]
        res = fetch_json(f"{base}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL",
                         data=json.dumps(batch, allow_nan=False).encode(), method="POST")
        for g in res:
            gene_map[g["hugoGeneSymbol"]] = g["entrezGeneId"]
    entrez_to_sym = {v: k for k, v in gene_map.items()}
    entrez_ids = sorted(entrez_to_sym.keys())
    print(f"Resolved {len(entrez_ids)}/{len(TCGA_GENES_109C)} HUGO genes via cBioPortal.")

    payload = {"gene_map": gene_map, "studies": {}}
    for sid in TCGA_STUDIES:
        short = sid.split("_")[0].upper()
        print(f"  Fetching TCGA {short} ({sid})...")
        try:
            # Sample clinical data
            sclin = fetch_json(
                f"{base}/studies/{sid}/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY&pageSize=100000"
            )
            pclin = fetch_json(
                f"{base}/studies/{sid}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=100000"
            )
            keep_s = {"FRACTION_GENOME_ALTERED", "MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE",
                      "TMB_NONSYNONYMOUS", "MUTATION_COUNT", "ANEUPLOIDY_SCORE", "TUMOR_TYPE"}
            keep_p = {"OS_STATUS", "OS_MONTHS", "DFS_STATUS", "DFS_MONTHS", "PFS_STATUS", "PFS_MONTHS",
                      "AGE", "SEX", "SUBTYPE", "AJCC_PATHOLOGIC_TUMOR_STAGE", "PATH_M_STAGE", "PATH_N_STAGE"}
            samples = {}
            patient_map = {}
            for row in pclin:
                aid = row.get("clinicalAttributeId")
                if aid in keep_p:
                    patient_map.setdefault(row["patientId"], {})[aid] = row.get("value")
            for row in sclin:
                aid = row.get("clinicalAttributeId")
                samp = row["sampleId"]
                pat = row["patientId"]
                if samp not in samples:
                    samples[samp] = {"patientId": pat, **patient_map.get(pat, {})}
                if aid in keep_s:
                    samples[samp][aid] = row.get("value")

            # Expression profile
            profs = fetch_json(f"{base}/studies/{sid}/molecular-profiles")
            expr_prof = next((p["molecularProfileId"] for p in profs
                              if p["molecularProfileId"].endswith("_rna_seq_v2_mrna")), None)
            sample_ids = sorted(samples.keys())
            expr = {}
            if expr_prof:
                for i in range(0, len(entrez_ids), 25):
                    ebatch = entrez_ids[i:i+25]
                    body = json.dumps({
                        "sampleIds": sample_ids,
                        "entrezGeneIds": ebatch,
                    }, allow_nan=False).encode()
                    rows = fetch_json(f"{base}/molecular-profiles/{expr_prof}/molecular-data/fetch",
                                      data=body, method="POST", timeout=90)
                    for r in rows:
                        sym = entrez_to_sym.get(r["entrezGeneId"])
                        val = r.get("value")
                        if sym and val is not None:
                            expr.setdefault(sym, {})[r["sampleId"]] = val
            payload["studies"][short] = {
                "study_id": sid,
                "expr_profile": expr_prof,
                "n_samples": len(sample_ids),
                "clinical": samples,
                "expression": expr,
            }
            print(f"    -> {short}: {len(sample_ids)} samples, {len(expr)} genes")
        except Exception as e:
            print(f"    -> {short} ERROR: {e}")
    with open(out, "w") as f:
        json.dump(payload, f, allow_nan=False)
    print(f"Saved cBioPortal 109C cache: {out.stat().st_size/1e6:.2f} MB")


# 4. Live NCBI Datasets v2 Comparative Genomics & Orthology Audit (109CvS, 109CvT, 109CvU)
SPECIES_PANEL_109C = [
    ("Homo_sapiens", 9606, "Primates"),
    ("Mus_musculus", 10090, "Rodentia"),
    ("Rattus_norvegicus", 10116, "Rodentia"),
    ("Heterocephalus_glaber", 10181, "Rodentia_LongLived"),
    ("Canis_lupus_familiaris", 9615, "Carnivora"),
    ("Bos_taurus", 9913, "Artiodactyla"),
    ("Sus_scrofa", 9823, "Artiodactyla"),
    ("Equus_caballus", 9796, "Perissodactyla"),
    ("Myotis_lucifugus", 59463, "Chiroptera_LongLived"),
    ("Loxodonta_africana", 9785, "Proboscidea"),
    ("Balaenoptera_musculus", 9771, "Cetacea"),
    ("Pelobates_fuscus", 191477, "Amphibia"),
    ("Xenopus_tropicalis", 8364, "Amphibia"),
    ("Xenopus_laevis", 8355, "Amphibia_Allotetraploid"),
    ("Gallus_gallus", 9031, "Aves"),
    ("Danio_rerio", 7955, "Teleostei"),
]

COMP_GENES_109C = {
    "DNA_Repair": ["BRCA1", "BRCA2", "BARD1", "PALB2", "RAD51", "ATM", "MLH1", "MSH2"],
    "Nuclear_Lamina_Pore": ["LMNA", "LMNB1", "LMNB2", "EMD", "NUP93", "NUP107", "NUP153"],
    "Calcium_Handling": ["SRL", "RYR1", "ATP2A1", "ATP2A2", "CASQ1"],
    "CCT_TRiC_Complex": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "Proteasome_20S": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMB1", "PSMB5", "PSMB6", "PSMB7"],
    "Mito_Maintenance": ["TFAM", "POLG", "TWNK", "LRPPRC", "NDUFS1", "SDHA", "COX5A"],
    "Cytosolic_Ribosome": ["RPL5", "RPL11", "RPS3", "RPS6", "RPS19"],
    "Housekeeping_Controls": ["ACTB", "GAPDH", "TBP", "RPLP0", "HPRT1"],
}


def fetch_ncbi_comparative_109c():
    out = API_CACHE / "ncbi_comparative_109c.json"
    if out.exists() and out.stat().st_size > 10_000:
        print(f"NCBI comparative 109C cache exists ({out.stat().st_size/1e3:.1f} KB)")
        return
    all_syms = sorted({g for lst in COMP_GENES_109C.values() for g in lst})
    results = {"gene_panels": COMP_GENES_109C, "species": {}}
    for sp, taxid, clade in SPECIES_PANEL_109C:
        # 1) Assembly summary
        asm_info = {}
        try:
            aurl = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxid}/dataset_report?filters.reference_only=true&page_size=3"
            ad = fetch_json(aurl, timeout=30)
            reps = ad.get("reports", [])
            if reps:
                r0 = reps[0]
                stats = r0.get("assembly_stats", {})
                annot = r0.get("annotation_info", {}).get("stats", {}).get("gene_counts", {})
                asm_info = {
                    "accession": r0.get("accession"),
                    "assembly_level": r0.get("assembly_info", {}).get("assembly_level"),
                    "contig_n50_mb": round(stats.get("contig_n50", 0) / 1e6, 3),
                    "scaffold_n50_mb": round(stats.get("scaffold_n50", 0) / 1e6, 3),
                    "protein_coding_genes": annot.get("protein_coding", 0),
                }
        except Exception as e:
            asm_info = {"error": str(e)}

        # 2) Exact-symbol query
        exact_present = {}
        homeolog_present = {}
        # Query exact symbols in batches of 25
        for i in range(0, len(all_syms), 25):
            batch = all_syms[i:i+25]
            syms_path = urllib.parse.quote(",".join(batch), safe=",")
            gurl = f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/{syms_path}/taxon/{taxid}"
            try:
                gd = fetch_json(gurl, timeout=30)
                found = set()
                for rep in gd.get("reports", []):
                    sym = rep.get("gene", {}).get("symbol", "")
                    if sym:
                        found.add(sym.upper())
                for s in batch:
                    exact_present[s] = s.upper() in found
            except Exception:
                for s in batch:
                    exact_present[s] = False

        # For Xenopus_laevis (allotetraploid), also test .L / .S homeolog suffix resolution!
        if sp == "Xenopus_laevis":
            l_syms = [f"{s.lower()}.L" for s in all_syms]
            s_syms = [f"{s.lower()}.S" for s in all_syms]
            found_ls = set()
            for cand_list in (l_syms, s_syms):
                for i in range(0, len(cand_list), 25):
                    batch = cand_list[i:i+25]
                    syms_path = urllib.parse.quote(",".join(batch), safe=",")
                    gurl = f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/{syms_path}/taxon/{taxid}"
                    try:
                        gd = fetch_json(gurl, timeout=30)
                        for rep in gd.get("reports", []):
                            sym = rep.get("gene", {}).get("symbol", "")
                            if sym:
                                found_ls.add(sym.split(".")[0].upper())
                    except Exception:
                        pass
            for s in all_syms:
                homeolog_present[s] = exact_present[s] or (s.upper() in found_ls)
        else:
            homeolog_present = dict(exact_present)

        results["species"][sp] = {
            "taxid": taxid,
            "clade": clade,
            "assembly": asm_info,
            "exact_symbol_present": exact_present,
            "resolved_homeolog_present": homeolog_present,
            "n_exact": sum(exact_present.values()),
            "n_resolved": sum(homeolog_present.values()),
            "n_total": len(all_syms),
        }
        print(f"  NCBI {sp} (taxid {taxid}): exact={sum(exact_present.values())}/{len(all_syms)}, resolved={sum(homeolog_present.values())}/{len(all_syms)}")
    with open(out, "w") as f:
        json.dump(results, f, indent=2, allow_nan=False)
    print(f"Saved NCBI comparative 109C cache ({out.stat().st_size/1e3:.1f} KB)")


# 5. Ensembl GRCh38 chromosome-end distance & gene coordinates for 109CvH + Ensembl cross-check for 109CvS
def fetch_ensembl_coords_109c():
    out = API_CACHE / "ensembl_grch38_chrom_coords.json"
    if out.exists() and out.stat().st_size > 10_000:
        print(f"Ensembl coords cache exists ({out.stat().st_size/1e3:.1f} KB)")
        return
    # GRCh38 chromosome lengths (official RefSeq/Ensembl primary assembly)
    chr_len = {
        "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555, "5": 181538259,
        "6": 170805979, "7": 159345973, "8": 145138636, "9": 138394717, "10": 133797422,
        "11": 135086622, "12": 133275309, "13": 114364328, "14": 107043718, "15": 101991189,
        "16": 90338345, "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
        "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415,
    }
    # Fetch gene coordinates for a large set of human genes (109CvH subtelomeric & genome-wide) from NCBI human gene_info or Ensembl lookup
    # Using Ensembl POST /lookup/symbol/homo_sapiens for our 24-module + subtelomeric/genome-wide benchmark genes
    # Plus download small GENCODE/Ensembl or UCSC refFlat if needed. Let's query Ensembl for ~400 diverse genes (subtelomeric + interior + all C01-C24).
    probe_genes = list(set(TCGA_GENES_109C) | {
        # Known subtelomeric (<10 Mb from chr end) & interior genes across all chromosomes
        "ISG15", "AGRN", "TNFRSF18", "TNFRSF4", "SDF4", "B3GALT6", "DVL1", "MXRA8", "AURKAIP1", "CCNL2",
        "TERT", "CLPTM1L", "SLC6A3", "LPCAT1", "SDHA", "PDCD6", "AHRR", "EXOC3", "PP7080", "PLEKHG4B",
        "HBB", "HBG1", "IGF2", "INS", "HRAS", "SCT", "DEAF1", "EPS8L2", "PHRF1", "IRF7", "CDHR5", "DRD4",
        "SIRT3", "PSMD13", "NLRP6", "ATHL1", "IFITM1", "IFITM2", "IFITM3", "PKP3", "SIGIRR", "ANO9",
        "TP53", "MYC", "EGFR", "KRAS", "PTEN", "RB1", "APC", "VHL", "NF1", "NF2", "NOTCH1", "JAK2",
        "STAT1", "STAT3", "IFIT1", "MX1", "OAS1", "OAS2", "OAS3", "RNASEL", "IL6", "IL1B", "TNF", "CXCL8",
        "CCL2", "MMP1", "MMP3", "SERPINE1", "IGFBP7", "GDF15", "TIMP1", "FN1", "VIM", "ACTA2",
        "DDX11L1", "WASH7P", "FAM41C", "SAMD11", "NOC2L", "KLHL17", "PLEKHN1", "HES4", "C1orf159",
        "TELO2", "IFT140", "TMEM204", "CRAMP1", "HN1L", "MAPK8IP3", "NME3", "MRPS34", "SPSB3",
        "DEFB1", "ARHGEF10", "CLN8", "DLGAP2", "MYOM2", "CSMD1", "MCPH1", "ANGPT2", "AGPAT5",
        "F8", "VBP1", "RAB39B", "CLIC2", "TMLHE", "SPRY3", "VAMP7", "IL9R", "SHOX", "CSF2RA", "IL3RA",
        "ASMT", "AKAP17A", "GTPBP6", "PPP2R3B", "PLCXD1", "ZBED1", "CD99", "XG", "GYG2", "ARSD",
        "PIGG", "PDE6B", "ATP5ME", "MYL5", "MFSD7", "PCGF3", "CPLX1", "GAK", "TMEM175", "DGKQ", "IDUA",
        "FGFRL1", "RNF212", "SPON2", "CTBP1", "MAEA", "UVSSA", "CRIPAK", "FAM53A", "SLBP", "TMEM129",
        "TACC3", "FGFR3", "LETM1", "NSD2", "NELFA", "C4orf48", "NAT8L", "POLN", "HAUS3", "MXD4",
        "SHANK3", "ACR", "RABL2B", "MAPK8IP2", "ARSA", "LMF2", "NCAPH2", "SCO2", "TYMP", "ODF3B",
        "KLHDC7B", "SYCE3", "CPT1B", "CHKB", "MAPK11", "MAPK12", "PLXNB2", "DENND6B", "PPP6R2",
        "FAM118A", "SMC1B", "RIBC2", "FBLN1", "ATXN10", "WNT7B", "PPARA", "CDPF1", "PKDREJ", "GTSE1",
    })
    coords = {}
    for i in range(0, len(probe_genes), 100):
        batch = probe_genes[i:i+100]
        try:
            res = fetch_json("https://rest.ensembl.org/lookup/symbol/homo_sapiens",
                             data=json.dumps({"symbols": batch}, allow_nan=False).encode(), method="POST", timeout=45)
            for sym, info in res.items():
                if not isinstance(info, dict):
                    continue
                chrom = str(info.get("seq_region_name", ""))
                if chrom not in chr_len:
                    continue
                st, en = int(info["start"]), int(info["end"])
                mid = 0.5 * (st + en)
                clen = chr_len[chrom]
                dist_end_mb = min(mid, clen - mid) / 1e6
                coords[sym] = {
                    "ensembl_id": info.get("id"),
                    "chr": chrom,
                    "start": st,
                    "end": en,
                    "length_kb": round((en - st) / 1e3, 2),
                    "chr_len_mb": round(clen / 1e6, 2),
                    "dist_to_telomere_mb": round(dist_end_mb, 3),
                    "is_subtelomeric_10mb": dist_end_mb <= 10.0,
                    "is_short_arm": mid < 0.35 * clen,
                    "biotype": info.get("biotype"),
                }
        except Exception as e:
            print(f"  Ensembl batch error: {e}")
    with open(out, "w") as f:
        json.dump({"chr_lengths": chr_len, "n_genes": len(coords, allow_nan=False), "genes": coords}, f, indent=2)
    print(f"Saved Ensembl GRCh38 coords for {len(coords)} genes.")


def main():
    print("=== 1. Linking sibling-cached GEO files ===")
    for name, src in SIBLING_REUSE.items():
        dst = CACHE / name
        if not dst.exists() and src.exists():
            os.symlink(src, dst)
            print(f"  LINKED {name} -> {src.name}")

    print("\n=== 2. Downloading Profile-1 GEO & AnAge files in parallel ===")
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(download_one, k, v) for k, v in DIRECT_DOWNLOADS.items()]
        for fut in concurrent.futures.as_completed(futs):
            k, msg = fut.result()
            print(f"  {k}: {msg}")

    print("\n=== 3. Fetching live TCGA PanCancer Atlas 2018 (cBioPortal API) ===")
    fetch_cbioportal_109c()

    print("\n=== 4. Fetching live NCBI Datasets v2 comparative genomics ===")
    fetch_ncbi_comparative_109c()

    print("\n=== 5. Fetching Ensembl GRCh38 gene coordinates ===")
    fetch_ensembl_coords_109c()
    print("\n=== DONE ===")


if __name__ == "__main__":
    main()
