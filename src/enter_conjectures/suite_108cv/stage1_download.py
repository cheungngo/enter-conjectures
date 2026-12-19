#!/usr/bin/env python3
"""Stage 1: Download core public datasets for Programme 108Cv with SHA-256 provenance."""
import hashlib, json, os, time, zipfile
from pathlib import Path
import requests

UA = {"User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"}
BASE = Path("artifacts/file_generation/ttl=63d/intermediate/EC2026_108Cv")
RAW = BASE / "01_raw_public_data"
REG = BASE / "00_registry"
RAW.mkdir(parents=True, exist_ok=True)
REG.mkdir(parents=True, exist_ok=True)

FILES = {
    # Fibroblast ageing
    "GSE113957_fpkm.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/suppl/GSE113957_fpkm.txt.gz",
    "GSE113957_matrix_18573.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/matrix/GSE113957-GPL18573_series_matrix.txt.gz",
    "GSE113957_matrix_16791.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/matrix/GSE113957-GPL16791_series_matrix.txt.gz",
    "GSE226189_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226189/matrix/GSE226189_series_matrix.txt.gz",
    "GSE226189_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226189/suppl/GSE226189_RAW.tar",
    "GSE307377_tpm.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307377/suppl/GSE307377_tpm.txt.gz",
    "GSE307377_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307377/matrix/GSE307377_series_matrix.txt.gz",
    # Muscle ageing, frailty, exercise, sarcopenia
    "GSE97084_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97084/suppl/GSE97084_GeneCount_raw.tsv.gz",
    "GSE97084_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97084/matrix/GSE97084_series_matrix.txt.gz",
    "GSE117525_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE117nnn/GSE117525/matrix/GSE117525_series_matrix.txt.gz",
    "GSE167186_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167186/suppl/GSE167186_counts.csv.gz",
    "GSE167186_meta.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167186/suppl/GSE167186_SimplifiedMetadataSheet.xlsx",
    "GSE330697_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330697/suppl/GSE330697_Final_raw_gene_counts_GEO.tsv.gz",
    "GSE330697_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330697/matrix/GSE330697_series_matrix.txt.gz",
    "GSE165630_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165630/matrix/GSE165630_series_matrix.txt.gz",
    "GSE165630_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165630/suppl/GSE165630_RAW.tar",
    # Senescence & Ribosome profiling
    "GSE268487_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_pro_qui_sen_ft_counts.txt.gz",
    "GSE268487_sen_pro.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_sen_pro_out.txt.gz",
    "GSE268487_qui_pro.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_qui_pro_out.txt.gz",
    "GSE268487_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/matrix/GSE268487_series_matrix.txt.gz",
    "GSE262856_mrc5.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262856/suppl/GSE262856_MRC5_Senescence_Transcriptomics.txt.gz",
    "GSE42509_rna_rp.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42509/suppl/GSE42509_PQST_rna_rp_fpkms.txt.gz",
    "GSE42509_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42509/matrix/GSE42509_series_matrix.txt.gz",
    "GSE63577_rpkm.xls.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63577/suppl/GSE63577_exVivo_counts_RPKMs_II.xls.gz",
    "GSE63577_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63577/matrix/GSE63577_series_matrix.txt.gz",
    # Immune & Familial longevity
    "GSE65515_expr.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65515/suppl/GSE65515_All_sample_gene_expression_information.txt.gz",
    "GSE65515_dmr_40v90.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65515/suppl/GSE65515_All_sample_DMR_information_40yvs90y.txt.gz",
    "GSE237029_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE237nnn/GSE237029/matrix/GSE237029_series_matrix.txt.gz",
    "GSE16717_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE16nnn/GSE16717/matrix/GSE16717_series_matrix.txt.gz",
    # Comparative mammalian longevity
    "GSE227359_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE227nnn/GSE227359/suppl/GSE227359_RNAseq_raw_counts.csv.gz",
    "GSE75606_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE75nnn/GSE75606/suppl/GSE75606_counts.csv.gz",
    "anage_dataset.zip": "https://genomics.senescence.info/species/dataset.zip",
    # Correct Ensembl SRL transcript architecture (ENSG00000185739)
    "ensembl_SRL_ENSG00000185739.json": "https://rest.ensembl.org/lookup/id/ENSG00000185739?expand=1;content-type=application/json",
    # GSE268218 metadata (methylation matrix streamed separately)
    "GSE268218_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268218/matrix/GSE268218_series_matrix.txt.gz",
}

manifest = {}
for fname, url in FILES.items():
    dst = RAW / fname
    if dst.exists() and dst.stat().st_size > 100:
        h = hashlib.sha256(dst.read_bytes()).hexdigest()
        manifest[fname] = {"url": url, "bytes": dst.stat().st_size, "sha256": h, "status": "CACHED"}
        continue
    try:
        with requests.get(url, headers=UA, stream=True, timeout=60) as r:
            r.raise_for_status()
            hasher = hashlib.sha256()
            nbytes = 0
            with open(dst, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 18):
                    if chunk:
                        f.write(chunk)
                        hasher.update(chunk)
                        nbytes += len(chunk)
        manifest[fname] = {"url": url, "bytes": nbytes, "sha256": hasher.hexdigest(), "status": "OK"}
        print(f"[OK] {fname}: {nbytes/1e6:.2f} MB", flush=True)
    except Exception as e:
        manifest[fname] = {"url": url, "bytes": 0, "sha256": None, "status": f"ERR:{e}"}
        print(f"[ERR] {fname}: {e}", flush=True)

# Unzip AnAge
if (RAW / "anage_dataset.zip").exists():
    with zipfile.ZipFile(RAW / "anage_dataset.zip") as zf:
        zf.extractall(RAW / "anage")

(REG / "input_sha256.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
ok_cnt = sum(1 for v in manifest.values() if v["status"] in ("OK", "CACHED"))
print(f"\nDownloaded/Verified {ok_cnt}/{len(manifest)} core files.", flush=True)
