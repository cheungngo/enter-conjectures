#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 110B (Revision 110B-R1)
Stage 1 Public Data Discovery, Symlinking, and Lightweight Profile-1 Hydration.
Respects strict disk budget (<500 MB) and ENTER-SIS 4.4 provenance (SHA-256, User-Agent).
"""
import gzip
import hashlib
import json
import os
import re
import shutil
import ssl
import time
import urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CTX = ssl.create_default_context()

BASE = Path(os.environ.get("EC2026_110B_BASE_DIR", str(Path(__file__).resolve().parents[3])))
WORK = BASE / "110B_work"
CACHE = WORK / "public_cache"
RAW = CACHE / "raw"
GEO_DIR = RAW / "GEO"
GENCODE_DIR = RAW / "GENCODE"
UCSC_DIR = RAW / "UCSC"
GTEX_DIR = RAW / "GTEx"
API_DIR = CACHE / "api_cache"
RESULTS = WORK / "results"

for d in [WORK, CACHE, RAW, GEO_DIR, GENCODE_DIR, UCSC_DIR, GTEX_DIR, API_DIR, RESULTS]:
    d.mkdir(parents=True, exist_ok=True)

GEO_ACCESSIONS = [
    "GSE199536", "GSE25453", "GSE31718", "GSE56931", "GSE98566",
    "GSE253864", "GSE11882", "GSE53890", "GSE1572", "GSE104704",
    "GSE104687", "GSE264648", "GSE243292", "GSE59685", "GSE80970",
    "GSE117525", "GSE8479",
]


def geo_series_prefix(gse: str) -> str:
    num = gse.replace("GSE", "")
    if len(num) <= 3:
        return "GSEnnn"
    return "GSE" + num[:-3] + "nnn"


def http_get_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout, context=CTX) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_ftp_html_listing(html: str, base_url: str):
    """Parse NCBI FTP HTTPS directory listing into list of {name, size_str, url}."""
    items = []
    # Matches: <a href="filename">filename</a>   2021-01-01 12:00  123M
    for line in html.splitlines():
        m = re.search(r'<a href="([^"]+)">([^<]+)</a>\s+(\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2})\s+([0-9.]+[KMGTP]?|-)', line)
        if m:
            href, name, dt, sz = m.groups()
            if name in ("Parent Directory", "../", "./"):
                continue
            items.append({
                "name": name,
                "date": dt,
                "size_str": sz,
                "url": base_url.rstrip("/") + "/" + href,
            })
    return items


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dest: Path, timeout: int = 120) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return {
            "path": str(dest),
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "status": "cached",
        }
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    h = hashlib.sha256()
    nbytes = 0
    tmp = dest.with_suffix(dest.suffix + ".part")
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=CTX) as resp, open(tmp, "wb") as out:
            while True:
                chunk = resp.read(1 << 18)
                if not chunk:
                    break
                out.write(chunk)
                h.update(chunk)
                nbytes += len(chunk)
        tmp.replace(dest)
        return {"path": str(dest), "bytes": nbytes, "sha256": h.hexdigest(), "status": "downloaded"}
    except Exception as e:
        if tmp.exists():
            tmp.unlink()
        return {"path": str(dest), "error": str(e), "status": "failed"}


def setup_symlinks():
    links = [
        (BASE / "109C_work/public_cache/GSE117525_series_matrix.txt.gz",
         GEO_DIR / "GSE117525/GSE117525_series_matrix.txt.gz"),
        (BASE / "110A_work/public_cache/raw/GEO/GSE199536/GSE199536_series_matrix.txt.gz",
         GEO_DIR / "GSE199536/GSE199536_series_matrix.txt.gz"),
        (BASE / "110A_work/public_cache/raw/GTEx/GTEx_v8_gene_median_tpm.gct.gz",
         GTEX_DIR / "GTEx_v8_gene_median_tpm.gct.gz"),
        (BASE / "110A_work/public_cache/raw/GTEx/GTEx_v10_gene_median_tpm.gct.gz",
         GTEX_DIR / "GTEx_v10_gene_median_tpm.gct.gz"),
        (BASE / "109C_work/public_cache/api_cache/ensembl_grch38_chrom_coords.json",
         API_DIR / "ensembl_grch38_chrom_coords.json"),
        (BASE / "109C_work/public_cache/api_cache/probe_symbol_map_109c.json",
         API_DIR / "probe_symbol_map_109c.json"),
    ]
    linked = []
    for src, dst in links:
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.exists():
            if not dst.exists() and not dst.is_symlink():
                os.symlink(src, dst)
            linked.append((dst.name, src.stat().st_size))
        else:
            print(f"[WARN] Missing reusable file: {src}")
    print(f"[SYMLINK] Linked {len(linked)} reusable cached files.")
    return linked


def inventory_geo(gse: str) -> dict:
    pfx = geo_series_prefix(gse)
    mat_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pfx}/{gse}/matrix/"
    sup_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pfx}/{gse}/suppl/"
    rec = {"gse": gse, "matrix_url": mat_url, "suppl_url": sup_url, "matrix_files": [], "suppl_files": [], "errors": []}
    for kind, url in [("matrix_files", mat_url), ("suppl_files", sup_url)]:
        try:
            html = http_get_text(url, timeout=25)
            rec[kind] = parse_ftp_html_listing(html, url)
        except Exception as e:
            rec["errors"].append(f"{kind}: {e}")
    return rec


def parse_size_mb(sz: str) -> float:
    if not sz or sz == "-":
        return 0.0
    m = re.match(r"([0-9.]+)([KMGTP]?)", sz.strip())
    if not m:
        return 0.0
    val, unit = float(m.group(1)), m.group(2)
    mult = {"": 1e-6, "K": 1e-3, "M": 1.0, "G": 1024.0, "T": 1048576.0}
    return val * mult.get(unit, 1.0)


def main():
    t0 = time.time()
    setup_symlinks()

    print("[110Bv0] Running parallel GEO FTP inventory across 17 accessions...")
    inv = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(inventory_geo, g): g for g in GEO_ACCESSIONS}
        for f in as_completed(futs):
            g = futs[f]
            inv[g] = f.result()
            mf = [(x["name"], x["size_str"]) for x in inv[g]["matrix_files"]]
            sf = [(x["name"], x["size_str"]) for x in inv[g]["suppl_files"]]
            print(f"  {g}: matrix={mf} | suppl={sf[:4]}{'...' if len(sf)>4 else ''}")

    with open(CACHE / "geo_ftp_inventory.json", "w") as fp:
        json.dump(inv, fp, indent=2, allow_nan=False)

    # Download UCSC chrom sizes
    manifest = {}
    for name, url in [
        ("hg38.chrom.sizes", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes"),
        ("hg19.chrom.sizes", "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes"),
    ]:
        res = download_file(url, UCSC_DIR / name)
        manifest[name] = res
        print(f"[UCSC] {name}: {res.get('status')} ({res.get('bytes', 0)} B)")

    # Download all GEO series matrices <= 60 MB (metadata or expression)
    dl_tasks = []
    for g in GEO_ACCESSIONS:
        for item in inv[g]["matrix_files"]:
            mb = parse_size_mb(item["size_str"])
            if mb <= 60.0:
                dl_tasks.append((g, item["name"], item["url"], GEO_DIR / g / item["name"], mb))
            else:
                print(f"[SKIP-LARGE-MATRIX] {g}/{item['name']} ({item['size_str']} > 60 MB; will stream or stage)")

    # Also download small supplementary count/expression files <= 45 MB for RNA-seq/non-matrix studies
    # Specifically: GSE104704 suppl, GSE243292 suppl, GSE8479 NonNormalized CSV (36 MB), GSE253864 suppl
    for g in ["GSE104704", "GSE243292", "GSE8479", "GSE253864", "GSE264648"]:
        for item in inv[g]["suppl_files"]:
            nm = item["name"]
            mb = parse_size_mb(item["size_str"])
            if g == "GSE264648" and "microglia" in nm and mb <= 50.0:
                dl_tasks.append((g, nm, item["url"], GEO_DIR / g / nm, mb))
            elif g == "GSE8479" and "NonNormalized" in nm and mb <= 45.0:
                dl_tasks.append((g, nm, item["url"], GEO_DIR / g / nm, mb))
            elif g in ("GSE104704", "GSE243292", "GSE253864") and mb <= 30.0 and not nm.endswith(".tar"):
                dl_tasks.append((g, nm, item["url"], GEO_DIR / g / nm, mb))

    print(f"[DOWNLOAD] Fetching {len(dl_tasks)} Profile-1 files in parallel...")
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(download_file, url, dst): (g, nm, mb) for (g, nm, url, dst, mb) in dl_tasks}
        for f in as_completed(futs):
            g, nm, mb = futs[f]
            res = f.result()
            manifest[f"{g}/{nm}"] = res
            print(f"  {g}/{nm}: {res.get('status')} ({res.get('bytes', 0)/1e6:.2f} MB)")

    with open(CACHE / "download_manifest_stage1.json", "w") as fp:
        json.dump(manifest, fp, indent=2, allow_nan=False)
    print(f"[DONE] Stage 1 finished in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
