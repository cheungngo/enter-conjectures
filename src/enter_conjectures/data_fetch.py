#!/usr/bin/env python3
"""Self-contained public data downloader for enter-conjectures (Suite 108BvA-108BvL)."""
from __future__ import annotations

import argparse
import urllib.request
import zipfile
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

PUBLIC_FILES = {
    "GSE97084_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97084/suppl/GSE97084_GeneCount_raw.tsv.gz",
    "GSE97084_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97084/matrix/GSE97084_series_matrix.txt.gz",
    "GSE330697_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330697/suppl/GSE330697_Final_raw_gene_counts_GEO.tsv.gz",
    "GSE330697_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330697/matrix/GSE330697_series_matrix.txt.gz",
    "GSE257558_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE257nnn/GSE257558/suppl/GSE257558_read_counts_healty.csv.gz",
    "GSE257558_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE257nnn/GSE257558/matrix/GSE257558_series_matrix.txt.gz",
    "GSE113957_fpkm.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/suppl/GSE113957_fpkm.txt.gz",
    "GSE262856_mrc5.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262856/suppl/GSE262856_MRC5_Senescence_Transcriptomics.txt.gz",
    "GSE268487_sen_pro.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_sen_pro_out.txt.gz",
    "GSE268487_qui_pro.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_qui_pro_out.txt.gz",
    "GSE65515_expr.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65515/suppl/GSE65515_All_sample_gene_expression_information.txt.gz",
    "GSE65515_dmr_40v90.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65515/suppl/GSE65515_40yvs90y_DMRs.txt.gz",
    "GSE268218_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268218/matrix/GSE268218_series_matrix.txt.gz",
    "GSE276957_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE276nnn/GSE276957/matrix/GSE276957_series_matrix.txt.gz",
    "EPIC_gencode_v36.tsv.gz": "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/EPIC/EPIC.hg38.manifest.gencode.v36.tsv.gz",
    "Homo_sapiens.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "anage_dataset.zip": "https://genomics.senescence.info/species/dataset.zip",
    "ensembl_SRL_ENSG00000185739.json": "https://rest.ensembl.org/lookup/id/ENSG00000185739?expand=1;content-type=application/json",
}

def fetch_all(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for fname, url in PUBLIC_FILES.items():
        dest = out_dir / fname
        if dest.exists() and dest.stat().st_size > 0:
            continue
        print(f"[FETCH] {fname} ...", flush=True)
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=180) as r, open(dest, "wb") as f:
            while True:
                chunk = r.read(1 << 16)
                if not chunk:
                    break
                f.write(chunk)
        if fname == "anage_dataset.zip":
            with zipfile.ZipFile(dest) as zf:
                zf.extractall(out_dir)
    print(f"[DONE] Cached {len(PUBLIC_FILES)} public datasets in {out_dir}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, default=Path("./data"))
    args = ap.parse_args()
    fetch_all(args.out_dir)
