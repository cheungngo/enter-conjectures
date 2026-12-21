#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 111D (Revision 111D-R1, ENTER-SIS 4.4)
Operational Multi-Profile Data Hydrator (111D-AUDIT-06 Compliant)

Profile 1 (default ON): Lightweight discovery & audit datasets (~50-60 MB new beyond 111C cache)
Profile 2 (toggleable): Expanded genomics & epigenomics (GSE254293 EPIC 420MB, GSE74193 450K, GSE152027, Bryois eQTL Zenodo 7276971, PGC3 autosomal)
Profile 3 (toggleable): Single-nucleus & spatial transcriptomics (GSE254569 10.7GB, Zenodo 6921620 14.7GB)
Profile 4 (toggleable): Full integration (Zenodo 14027849 eRNA-GReX 25.3GB, Zenodo 18672395, Zenodo 15007457)
"""
import os
import re
import json
import gzip
import shutil
import hashlib
import urllib.request
import urllib.error
from pathlib import Path
from typing import Dict, List, Optional, Tuple

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / "public_cache"
RAW_DIR = CACHE_DIR / "raw"
API_DIR = CACHE_DIR / "api_cache"

for sub in ["GEO", "GTEx", "BrainSpan", "HPA", "MitoCarta", "PGC3", "GENCODE", "UCSC", "eQTL_Catalogue", "Zenodo"]:
    (RAW_DIR / sub).mkdir(parents=True, exist_ok=True)
API_DIR.mkdir(parents=True, exist_ok=True)


def _req(url: str, timeout: int = 60):
    return urllib.request.Request(url, headers={"User-Agent": UA})


def head_size_bytes(url: str, timeout: int = 20) -> Optional[int]:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA}, method="HEAD")
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return int(cl) if cl and cl.isdigit() else None
    except Exception:
        return None


def download_file(url: str, dest: Path, max_mb: Optional[float] = None, timeout: int = 120) -> Dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100:
        return {"status": "cached", "path": str(dest), "bytes": dest.stat().st_size, "url": url}
    if max_mb is not None:
        sz = head_size_bytes(url)
        if sz is not None and sz > max_mb * 1024 * 1024:
            return {"status": "skipped_size_limit", "path": str(dest), "remote_bytes": sz, "max_mb": max_mb, "url": url}
    try:
        tmp = dest.with_suffix(dest.suffix + ".part")
        with urllib.request.urlopen(_req(url, timeout=timeout), timeout=timeout) as resp, open(tmp, "wb") as f:
            total = 0
            limit = int(max_mb * 1024 * 1024) if max_mb is not None else None
            while True:
                chunk = resp.read(262144)
                if not chunk:
                    break
                total += len(chunk)
                if limit is not None and total > limit:
                    f.close()
                    tmp.unlink(missing_ok=True)
                    return {"status": "aborted_size_limit", "path": str(dest), "bytes_read": total, "max_mb": max_mb, "url": url}
                f.write(chunk)
        tmp.replace(dest)
        return {"status": "downloaded", "path": str(dest), "bytes": dest.stat().st_size, "url": url}
    except Exception as e:
        return {"status": "error", "error": str(e), "path": str(dest), "url": url}


def list_ftp_dir(url: str, timeout: int = 30) -> List[str]:
    try:
        with urllib.request.urlopen(_req(url, timeout=timeout), timeout=timeout) as resp:
            html = resp.read().decode("utf-8", errors="ignore")
        hrefs = re.findall(r'href="([^"]+)"', html)
        return [h for h in hrefs if not h.startswith("?") and not h.startswith("/") and h != "../"]
    except Exception:
        return []


def fetch_json(url: str, dest: Path, timeout: int = 30) -> Dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 20:
        return {"status": "cached", "path": str(dest), "bytes": dest.stat().st_size, "url": url}
    try:
        with urllib.request.urlopen(_req(url, timeout=timeout), timeout=timeout) as resp:
            raw = resp.read()
        data = json.loads(raw.decode("utf-8"))
        with open(dest, "w") as f:
            json.dump(data, f, indent=2, allow_nan=False)
        return {"status": "downloaded", "path": str(dest), "bytes": dest.stat().st_size, "url": url}
    except Exception as e:
        return {"status": "error", "error": str(e), "path": str(dest), "url": url}


def fetch_compact_gpl(gpl_id: str) -> Dict:
    """Stream-download compact GPL probe-to-symbol table via NCBI acc.cgi (avoids huge SOFT archives)."""
    dest = RAW_DIR / "GEO" / f"{gpl_id}_compact.tsv.gz"
    if dest.exists() and dest.stat().st_size > 500:
        return {"status": "cached", "path": str(dest), "bytes": dest.stat().st_size}
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl_id}&targ=self&form=text&view=full"
    try:
        in_table = False
        header = None
        keep_idx = []
        n_rows = 0
        with urllib.request.urlopen(_req(url, timeout=120), timeout=120) as resp, gzip.open(dest, "wt", encoding="utf-8") as out:
            for raw_line in resp:
                line = raw_line.decode("utf-8", errors="ignore").rstrip("\r\n")
                if line == "!platform_table_begin":
                    in_table = True
                    continue
                if line == "!platform_table_end":
                    break
                if not in_table:
                    continue
                parts = line.split("\t")
                if header is None:
                    header = parts
                    for i, col in enumerate(header):
                        cl = col.lower()
                        if i == 0 or any(k in cl for k in ["symbol", "gene_assignment", "entrez", "ensembl", "ilmn_gene", "orf", "gb_acc", "mrna"]):
                            keep_idx.append(i)
                    if not keep_idx:
                        keep_idx = list(range(min(6, len(header))))
                    out.write("\t".join(header[i] for i in keep_idx) + "\n")
                else:
                    vals = [parts[i] if i < len(parts) else "" for i in keep_idx]
                    out.write("\t".join(vals) + "\n")
                    n_rows += 1
        return {"status": "downloaded", "path": str(dest), "bytes": dest.stat().st_size, "rows": n_rows}
    except Exception as e:
        dest.unlink(missing_ok=True)
        return {"status": "error", "error": str(e), "gpl": gpl_id}


def download_profile1_lightweight() -> Dict:
    """Profile 1: Lightweight discovery & audit datasets (<= ~65 MB new total)."""
    log = {}
    geo_matrices = {
        "GSE17612": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE17nnn/GSE17612/matrix/GSE17612_series_matrix.txt.gz",
        "GSE21935": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE21nnn/GSE21935/matrix/GSE21935_series_matrix.txt.gz",
        "GSE182875": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182875/matrix/GSE182875_series_matrix.txt.gz",
        "GSE165604": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165604/matrix/GSE165604_series_matrix.txt.gz",
        "GSE54913": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54913/matrix/GSE54913_series_matrix.txt.gz",
        "GSE191248": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/GSE191248/matrix/GSE191248_series_matrix.txt.gz",
        "GSE6467": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE6nnn/GSE6467/matrix/GSE6467_series_matrix.txt.gz",
        "GSE6511": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE6nnn/GSE6511/matrix/GSE6511_series_matrix.txt.gz",
        "GSE225815": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225815/matrix/GSE225815_series_matrix.txt.gz",
        "GSE225816": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225816/matrix/GSE225816_series_matrix.txt.gz",
        "GSE225814": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225814/matrix/GSE225814_series_matrix.txt.gz",
    }
    for gse, url in geo_matrices.items():
        log[f"{gse}_matrix"] = download_file(url, RAW_DIR / "GEO" / gse / Path(url).name, max_mb=35)

    # Direct lightweight supplementary files
    suppl_direct = {
        "GSE182875_counts": (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182875/suppl/GSE182875_counts.csv.gz",
            RAW_DIR / "GEO" / "GSE182875" / "GSE182875_counts.csv.gz",
            15,
        ),
        "GSE165604_counts": (
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165604/suppl/GSE165604_Guidotti_RawCounts_3combined.xlsx",
            RAW_DIR / "GEO" / "GSE165604" / "GSE165604_Guidotti_RawCounts_3combined.xlsx",
            15,
        ),
        "UCSC_hg38_cytoBand": (
            "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz",
            RAW_DIR / "UCSC" / "hg38_cytoBand.txt.gz",
            5,
        ),
    }
    for k, (url, dest, max_mb) in suppl_direct.items():
        log[k] = download_file(url, dest, max_mb=max_mb)

    # Discover & fetch lightweight supplementary count/table files for GSE191248, GSE225815, GSE225816, GSE225814
    suppl_dirs = {
        "GSE191248": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/GSE191248/suppl/", 20),
        "GSE225815": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225815/suppl/", 15),
        "GSE225816": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225816/suppl/", 15),
        "GSE225814": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225814/suppl/", 15),
    }
    for gse, (surl, max_mb) in suppl_dirs.items():
        files = list_ftp_dir(surl)
        log[f"{gse}_suppl_listing"] = files
        for fname in files:
            fl = fname.lower()
            if any(skip in fl for skip in ["raw.tar", ".bam", ".bw", ".bigwig", ".fastq", ".idat", ".hic"]):
                continue
            if any(ext in fl for ext in [".csv", ".tsv", ".txt", ".xlsx", ".bed", ".gz"]):
                res = download_file(surl + fname, RAW_DIR / "GEO" / gse / fname, max_mb=max_mb)
                log[f"{gse}_suppl_{fname}"] = res

    # Zenodo API record metadata (JSON only in Profile 1; binary archives in Profiles 2/3/4)
    for rec_id in ["6921620", "14027849", "18672395", "7276971", "10190460", "15007457"]:
        log[f"zenodo_{rec_id}_meta"] = fetch_json(
            f"https://zenodo.org/api/records/{rec_id}",
            API_DIR / f"zenodo_{rec_id}_metadata.json",
        )

    return log


def download_profile2_genomics(max_gb: float = 4.0) -> Dict:
    """Profile 2 (Operational): Expanded epigenomics & brain eQTL resources (GSE254293 EPIC, Bryois eQTL Zenodo 7276971)."""
    free_gb = shutil.disk_usage(RAW_DIR).free / (1024 ** 3)
    if free_gb < 1.5:
        return {"status": "deferred_low_disk", "free_gb": round(free_gb, 2), "required_gb": 1.5}
    log = {}
    log["GSE254293_signals"] = download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254293/suppl/GSE254293_signals.txt.gz",
        RAW_DIR / "GEO" / "GSE254293" / "GSE254293_signals.txt.gz",
        max_mb=int(max_gb * 1024),
        timeout=600,
    )
    meta_path = API_DIR / "zenodo_7276971_metadata.json"
    if meta_path.exists():
        meta = json.loads(meta_path.read_text())
        for fobj in meta.get("files", [])[:4]:
            key = fobj.get("key", "")
            link = fobj.get("links", {}).get("self", "")
            if link and key:
                log[f"bryois_{key}"] = download_file(link, RAW_DIR / "Zenodo" / "7276971" / key, max_mb=1500, timeout=600)
    return log


def download_profile3_snrna_spatial() -> Dict:
    """Profile 3 (Operational): Single-nucleus RNA-seq (GSE254569 10.7GB) & Visium spatial (Zenodo 6921620 14.7GB)."""
    free_gb = shutil.disk_usage(RAW_DIR).free / (1024 ** 3)
    if free_gb < 28.0:
        return {"status": "deferred_low_disk", "free_gb": round(free_gb, 2), "required_gb": 28.0}
    log = {}
    log["GSE254569_h5ad"] = download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254569/suppl/GSE254569_adata_RNA.h5ad.gz",
        RAW_DIR / "GEO" / "GSE254569" / "GSE254569_adata_RNA.h5ad.gz",
        timeout=1800,
    )
    log["Zenodo_6921620_zip"] = download_file(
        "https://zenodo.org/records/6921620/files/snRNA-seq_and_spatial_transcriptomics.zip?download=1",
        RAW_DIR / "Zenodo" / "6921620" / "snRNA-seq_and_spatial_transcriptomics.zip",
        timeout=1800,
    )
    log["Zenodo_6921620_tables"] = download_file(
        "https://zenodo.org/records/6921620/files/Supplementary_Dataset_Tables_1-4.xlsx?download=1",
        RAW_DIR / "Zenodo" / "6921620" / "Supplementary_Dataset_Tables_1-4.xlsx",
        timeout=600,
    )
    return log


def download_profile4_full_integration() -> Dict:
    """Profile 4 (Operational): Full integration archives (Zenodo 14027849 eRNA-GReX 25.3GB, Zenodo 18672395)."""
    free_gb = shutil.disk_usage(RAW_DIR).free / (1024 ** 3)
    if free_gb < 30.0:
        return {"status": "deferred_low_disk", "free_gb": round(free_gb, 2), "required_gb": 30.0}
    log = {}
    log["Zenodo_14027849_erna_grex"] = download_file(
        "https://zenodo.org/records/14027849/files/erna-grex.zip?download=1",
        RAW_DIR / "Zenodo" / "14027849" / "erna-grex.zip",
        timeout=2400,
    )
    meta_path = API_DIR / "zenodo_18672395_metadata.json"
    if meta_path.exists():
        meta = json.loads(meta_path.read_text())
        for fobj in meta.get("files", []):
            key = fobj.get("key", "")
            link = fobj.get("links", {}).get("self", "")
            if link and key:
                log[f"zenodo_18672395_{key}"] = download_file(link, RAW_DIR / "Zenodo" / "18672395" / key, timeout=600)
    return log


if __name__ == "__main__":
    p1 = download_profile1_lightweight()
    out_log = BASE_DIR / "configs" / "hydration_log_111d.json"
    out_log.parent.mkdir(parents=True, exist_ok=True)
    with open(out_log, "w") as f:
        json.dump({"profile1": p1}, f, indent=2, allow_nan=False)
    for k, v in p1.items():
        if isinstance(v, dict):
            print(f"{k}: {v.get('status')} ({v.get('bytes', v.get('remote_bytes', 0))} B) {v.get('error', '')}")
        else:
            print(f"{k}: {len(v)} files listed")
