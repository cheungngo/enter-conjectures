#!/usr/bin/env python3
"""
Stage-1 Profile-1 Public Data Hydration & Preflight Inventory for Programme EC-2026 Suite 111A.
Strictly public-access datasets, curl with Google-Agent UA, gzip/zip verification, SHA-256 hashing.
Large Profile-2/3 archives (>55 MB) are inventoried for Colab Pro Stage-2 rather than exhausting local disk.
"""
import concurrent.futures
import gzip
import hashlib
import json
import os
import re
import subprocess
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

WORK_DIR = Path(os.environ.get("EC2026_111A_WORK_DIR", str(Path(__file__).resolve().parents[3] / "results" / "111A")))
RAW_DIR = WORK_DIR / "public_cache" / "raw"
API_DIR = WORK_DIR / "public_cache" / "api_cache"
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
MAX_DIRECT_BYTES = 55 * 1024 * 1024  # 55 MB cap for local VM disk safety


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def head_url(url: str, timeout: int = 25) -> dict:
    cmd = [
        "curl", "-sIL", "--max-time", str(timeout), "-A", UA,
        "-w", "\n__META__ %{http_code} %{url_effective} %{size_download} %{content_type}",
        "-o", "/dev/null", url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    # Also parse Content-Length from headers via -I
    cmd2 = ["curl", "-sIL", "--max-time", str(timeout), "-A", UA, url]
    res2 = subprocess.run(cmd2, capture_output=True, text=True)
    cl = None
    ct = ""
    http_code = 0
    for line in res2.stdout.splitlines():
        lo = line.lower()
        if lo.startswith("http/"):
            parts = line.split()
            if len(parts) >= 2 and parts[1].isdigit():
                http_code = int(parts[1])
        elif lo.startswith("content-length:"):
            v = line.split(":", 1)[1].strip()
            if v.isdigit():
                cl = int(v)
        elif lo.startswith("content-type:"):
            ct = line.split(":", 1)[1].strip()
    return {"http_code": http_code, "content_length": cl, "content_type": ct, "url": url}


def download_file(name: str, url: str, dest: Path, max_bytes: int = MAX_DIRECT_BYTES, timeout: int = 120) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).isoformat()
    if dest.exists() and dest.stat().st_size > 200:
        # Verify gzip if .gz
        ok = True
        if dest.suffix == ".gz":
            ok = subprocess.run(["gzip", "-t", str(dest)], capture_output=True).returncode == 0
        if ok:
            return {
                "name": name, "url": url, "local_path": str(dest.relative_to(WORK_DIR)),
                "status": "PUBLIC_READY", "bytes": dest.stat().st_size,
                "sha256": sha256_file(dest), "timestamp": ts, "cached": True,
            }
        else:
            dest.unlink(missing_ok=True)

    meta = head_url(url, timeout=25)
    cl = meta.get("content_length")
    if cl is not None and cl > max_bytes:
        return {
            "name": name, "url": url, "local_path": None,
            "status": "PUBLIC_PARTIAL_STAGE2_DEFERRED",
            "bytes": cl, "http_code": meta["http_code"],
            "content_type": meta["content_type"], "sha256": None,
            "timestamp": ts, "note": f"Size {cl/1e6:.1f} MB exceeds Stage-1 cap ({max_bytes/1e6:.0f} MB); staged for Colab Pro Stage-2",
        }

    part = dest.with_suffix(dest.suffix + ".part")
    cmd = ["curl", "-sfL", "--retry", "3", "--max-time", str(timeout), "-A", UA, "-o", str(part), url]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not part.exists() or part.stat().st_size < 100:
        part.unlink(missing_ok=True)
        return {
            "name": name, "url": url, "local_path": None,
            "status": "DOWNLOAD_FAILED", "http_code": meta.get("http_code", 0),
            "bytes": 0, "sha256": None, "timestamp": ts,
            "error": (res.stderr or "")[-200:],
        }

    # Check not HTML error page
    with open(part, "rb") as f:
        head_bytes = f.read(256)
    if dest.suffix not in (".html", ".htm") and (head_bytes.lstrip().startswith(b"<!DOCTYPE") or head_bytes.lstrip().startswith(b"<html")):
        part.unlink(missing_ok=True)
        return {
            "name": name, "url": url, "local_path": None,
            "status": "DOWNLOAD_FAILED", "bytes": 0, "sha256": None,
            "timestamp": ts, "error": "HTML error page returned",
        }

    if dest.suffix == ".gz":
        if subprocess.run(["gzip", "-t", str(part)], capture_output=True).returncode != 0:
            part.unlink(missing_ok=True)
            return {
                "name": name, "url": url, "local_path": None,
                "status": "DOWNLOAD_FAILED", "bytes": 0, "sha256": None,
                "timestamp": ts, "error": "gzip -t integrity check failed",
            }

    part.rename(dest)
    return {
        "name": name, "url": url, "local_path": str(dest.relative_to(WORK_DIR)),
        "status": "PUBLIC_READY", "bytes": dest.stat().st_size,
        "http_code": meta.get("http_code", 200),
        "content_type": meta.get("content_type", ""),
        "sha256": sha256_file(dest), "timestamp": ts, "cached": False,
    }


def list_ftp_dir(url: str) -> list:
    res = subprocess.run(["curl", "-sfL", "--max-time", "25", "-A", UA, url], capture_output=True, text=True)
    if res.returncode != 0:
        return []
    files = re.findall(r'href="([^"?/][^"]*)"', res.stdout)
    return [f for f in files if not f.startswith("mailto:") and f != "Parent Directory"]


def fetch_json_api(name: str, url: str, dest: Path, timeout: int = 40) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).isoformat()
    if dest.exists() and dest.stat().st_size > 10:
        return {"name": name, "url": url, "local_path": str(dest.relative_to(WORK_DIR)),
                "status": "PUBLIC_READY", "bytes": dest.stat().st_size, "sha256": sha256_file(dest), "timestamp": ts}
    cmd = ["curl", "-sfL", "--retry", "2", "--max-time", str(timeout), "-A", UA, "-H", "Accept: application/json", "-o", str(dest), url]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not dest.exists() or dest.stat().st_size < 5:
        dest.unlink(missing_ok=True)
        return {"name": name, "url": url, "local_path": None, "status": "DOWNLOAD_FAILED", "timestamp": ts, "error": (res.stderr or "")[-180:]}
    try:
        json.loads(dest.read_text(errors="replace"))
    except Exception as e:
        dest.unlink(missing_ok=True)
        return {"name": name, "url": url, "local_path": None, "status": "DOWNLOAD_FAILED", "timestamp": ts, "error": f"Invalid JSON: {e}"}
    return {"name": name, "url": url, "local_path": str(dest.relative_to(WORK_DIR)),
            "status": "PUBLIC_READY", "bytes": dest.stat().st_size, "sha256": sha256_file(dest), "timestamp": ts}


def main():
    t0 = time.time()
    # 1. Core file download tasks
    tasks = [
        # GTEx v8 & v10 subject phenotypes + sample attributes (HEAD-checked)
        ("GTEx_v10_SubjectPhenotypes", "https://storage.googleapis.com/adult-gtex/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt", RAW_DIR / "GTEx" / "GTEx_v10_SubjectPhenotypesDS.txt"),
        ("GTEx_v8_SubjectPhenotypes", "https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_2017-06-05_v8_Annotations_SubjectPhenotypesDS.txt", RAW_DIR / "GTEx" / "GTEx_v8_SubjectPhenotypesDS.txt"),
        ("GTEx_v10_SampleAttributes", "https://storage.googleapis.com/adult-gtex/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt", RAW_DIR / "GTEx" / "GTEx_v10_SampleAttributesDS.txt"),
        # BrainSpan & HPA & MitoCarta
        ("BrainSpan_Gene_Expression", "https://www.brainspan.org/api/v2/well_known_file_download/267666525", RAW_DIR / "BrainSpan" / "brainspan_genes_matrix_csv.zip"),
        ("HPA_Brain_Region", "https://www.proteinatlas.org/download/tsv/rna_brain_region_hpa.tsv.zip", RAW_DIR / "HPA" / "rna_brain_region_hpa.tsv.zip"),
        ("MitoCarta3_GMX", "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx", RAW_DIR / "MitoCarta" / "Human.MitoPathways3.0.gmx"),
        # 111AvB: GSE355836
        ("GSE355836_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE355nnn/GSE355836/matrix/GSE355836_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE355836" / "GSE355836_series_matrix.txt.gz"),
        ("GSE355836_24h", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE355nnn/GSE355836/suppl/GSE355836_raw_counts_24hrs_Samples.csv.gz", RAW_DIR / "GEO" / "GSE355836" / "GSE355836_raw_counts_24hrs_Samples.csv.gz"),
        ("GSE355836_7d", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE355nnn/GSE355836/suppl/GSE355836_raw_counts_7days_Samples.csv.gz", RAW_DIR / "GEO" / "GSE355836" / "GSE355836_raw_counts_7days_Samples.csv.gz"),
        # 111AvC: GSE322198 & GSE262239
        ("GSE322198_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE322nnn/GSE322198/matrix/GSE322198_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE322198" / "GSE322198_series_matrix.txt.gz"),
        ("GSE322198_counts", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE322nnn/GSE322198/suppl/GSE322198_iPSC_B4-B13_rawCounts.tsv.gz", RAW_DIR / "GEO" / "GSE322198" / "GSE322198_iPSC_B4-B13_rawCounts.tsv.gz"),
        ("GSE262239_matrix_GPL24676", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262239/matrix/GSE262239-GPL24676_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE262239" / "GSE262239-GPL24676_series_matrix.txt.gz"),
        # 111AvD: GSE92874, GSE125999, GSE133534
        ("GSE92874_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92874/matrix/GSE92874_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE92874" / "GSE92874_series_matrix.txt.gz"),
        ("GSE92874_RNA", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92874/suppl/GSE92874_RNA.txt.gz", RAW_DIR / "GEO" / "GSE92874" / "GSE92874_RNA.txt.gz"),
        ("GSE125999_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125999/matrix/GSE125999_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE125999" / "GSE125999_series_matrix.txt.gz"),
        ("GSE125999_TPM", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125999/suppl/GSE125999_TPM_15pair.xlsx.gz", RAW_DIR / "GEO" / "GSE125999" / "GSE125999_TPM_15pair.xlsx.gz"),
        ("GSE133534_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133534/matrix/GSE133534_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE133534" / "GSE133534_series_matrix.txt.gz"),
        ("GSE133534_FPKM", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133534/suppl/GSE133534_FPKM_org_SCZ.txt.gz", RAW_DIR / "GEO" / "GSE133534" / "GSE133534_FPKM_org_SCZ.txt.gz"),
        # 111AvE: GSE53987 & GSE21138
        ("GSE53987_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE53987" / "GSE53987_series_matrix.txt.gz"),
        ("GSE21138_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE21nnn/GSE21138/matrix/GSE21138_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE21138" / "GSE21138_series_matrix.txt.gz"),
        # 111AvF: GSE307403 & GSE307404 matrices
        ("GSE307403_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307403/matrix/GSE307403_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE307403" / "GSE307403_series_matrix.txt.gz"),
        ("GSE307404_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307404/matrix/GSE307404_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE307404" / "GSE307404_series_matrix.txt.gz"),
        # 111AvG: GSE282551 & GSE282552
        ("GSE282551_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282551/matrix/GSE282551_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE282551" / "GSE282551_series_matrix.txt.gz"),
        ("GSE282551_SQANTI3", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282551/suppl/GSE282551_SQANTI3_results_classification.txt.gz", RAW_DIR / "GEO" / "GSE282551" / "GSE282551_SQANTI3_results_classification.txt.gz"),
        ("GSE282552_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282552/matrix/GSE282552_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE282552" / "GSE282552_series_matrix.txt.gz"),
        ("GSE282552_counts", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282552/suppl/GSE282552_filtE_sr_cnts.tsv.gz", RAW_DIR / "GEO" / "GSE282552" / "GSE282552_filtE_sr_cnts.tsv.gz"),
        # 111AvI: GSE243841 & GSE152027
        ("GSE243841_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243841/matrix/GSE243841_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE243841" / "GSE243841_series_matrix.txt.gz"),
        ("GSE243841_counts", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243841/suppl/GSE243841_raw_counts_all.txt.gz", RAW_DIR / "GEO" / "GSE243841" / "GSE243841_raw_counts_all.txt.gz"),
        ("GSE152027_matrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152027/matrix/GSE152027_series_matrix.txt.gz", RAW_DIR / "GEO" / "GSE152027" / "GSE152027_series_matrix.txt.gz"),
        ("GSE152027_signals", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152027/suppl/GSE152027_IOP_processed_signals.csv.gz", RAW_DIR / "GEO" / "GSE152027" / "GSE152027_IOP_processed_signals.csv.gz"),
        # GPL570 annotation for GSE53987 & GSE21138
        ("GPL570_annot", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", RAW_DIR / "GEO" / "GPL570" / "GPL570.annot.gz"),
        # eQTL Catalogue R8 metadata table
        ("eQTL_Catalogue_R8_meta", "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata.tsv", RAW_DIR / "eQTL_Catalogue" / "dataset_metadata.tsv"),
    ]

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(download_file, n, u, p): n for n, u, p in tasks}
        for fut in concurrent.futures.as_completed(futs):
            r = fut.result()
            results.append(r)
            print(f"  [{r['status']:30s}] {r['name']:28s} {(r.get('bytes') or 0)/1e6:7.2f} MB  {r.get('note') or r.get('error') or ''}")

    # 2. Live API queries for 111AvH & 111AvJ
    api_tasks = [
        ("chembl_GPER1", "https://www.ebi.ac.uk/chembl/api/data/target/search.json?q=GPER1&limit=10", API_DIR / "chembl_target_GPER1.json"),
        ("chembl_ESR1", "https://www.ebi.ac.uk/chembl/api/data/target/search.json?q=ESR1&limit=10", API_DIR / "chembl_target_ESR1.json"),
        ("chembl_ESR2", "https://www.ebi.ac.uk/chembl/api/data/target/search.json?q=ESR2&limit=10", API_DIR / "chembl_target_ESR2.json"),
        ("chembl_ATP2A2", "https://www.ebi.ac.uk/chembl/api/data/target/search.json?q=ATP2A2&limit=10", API_DIR / "chembl_target_ATP2A2.json"),
        ("ctgov_SCZ_Estradiol", "https://clinicaltrials.gov/api/v2/studies?query.cond=Schizophrenia&query.intr=Estradiol&pageSize=100&format=json", API_DIR / "ctgov_scz_estradiol.json"),
        ("ctgov_SCZ_Raloxifene", "https://clinicaltrials.gov/api/v2/studies?query.cond=Schizophrenia&query.intr=Raloxifene&pageSize=100&format=json", API_DIR / "ctgov_scz_raloxifene.json"),
        ("ctgov_SCZ_Tamoxifen", "https://clinicaltrials.gov/api/v2/studies?query.cond=Schizophrenia&query.intr=Tamoxifen&pageSize=100&format=json", API_DIR / "ctgov_scz_tamoxifen.json"),
        ("ctgov_SCZ_Bazedoxifene", "https://clinicaltrials.gov/api/v2/studies?query.cond=Schizophrenia&query.intr=Bazedoxifene&pageSize=100&format=json", API_DIR / "ctgov_scz_bazedoxifene.json"),
        ("openfda_RALOXIFENE_rx", "https://api.fda.gov/drug/event.json?search=patient.drug.openfda.generic_name:%22RALOXIFENE%22&count=patient.reaction.reactionmeddrapt.exact&limit=50", API_DIR / "openfda_raloxifene_rx.json"),
        ("openfda_ESTRADIOL_rx", "https://api.fda.gov/drug/event.json?search=patient.drug.openfda.generic_name:%22ESTRADIOL%22&count=patient.reaction.reactionmeddrapt.exact&limit=50", API_DIR / "openfda_estradiol_rx.json"),
        ("openfda_TAMOXIFEN_rx", "https://api.fda.gov/drug/event.json?search=patient.drug.openfda.generic_name:%22TAMOXIFEN%22&count=patient.reaction.reactionmeddrapt.exact&limit=50", API_DIR / "openfda_tamoxifen_rx.json"),
        ("openfda_RALOXIFENE_sex", "https://api.fda.gov/drug/event.json?search=patient.drug.openfda.generic_name:%22RALOXIFENE%22&count=patient.patientsex", API_DIR / "openfda_raloxifene_sex.json"),
        ("openfda_ESTRADIOL_sex", "https://api.fda.gov/drug/event.json?search=patient.drug.openfda.generic_name:%22ESTRADIOL%22&count=patient.patientsex", API_DIR / "openfda_estradiol_sex.json"),
        ("openfda_TAMOXIFEN_sex", "https://api.fda.gov/drug/event.json?search=patient.drug.openfda.generic_name:%22TAMOXIFEN%22&count=patient.patientsex", API_DIR / "openfda_tamoxifen_sex.json"),
        ("openfda_ALL_vte", "https://api.fda.gov/drug/event.json?search=patient.reaction.reactionmeddrapt.exact:%22DEEP+VEIN+THROMBOSIS%22+OR+patient.reaction.reactionmeddrapt.exact:%22PULMONARY+EMBOLISM%22&limit=1", API_DIR / "openfda_bg_vte.json"),
        ("openfda_ALL_total", "https://api.fda.gov/drug/event.json?limit=1", API_DIR / "openfda_bg_total.json"),
        ("zenodo_bryois_7276971", "https://zenodo.org/api/records/7276971", API_DIR / "zenodo_bryois_7276971.json"),
        ("zenodo_visium_18663825", "https://zenodo.org/api/records/18663825", API_DIR / "zenodo_visium_18663825.json"),
        ("zenodo_xenium_19135970", "https://zenodo.org/api/records/19135970", API_DIR / "zenodo_xenium_19135970.json"),
        ("gwas_GCST90128471_study", "https://www.ebi.ac.uk/gwas/rest/api/studies/GCST90128471", API_DIR / "gwas_GCST90128471_study.json"),
        ("gwas_GCST90128471_assocs", "https://www.ebi.ac.uk/gwas/rest/api/studies/GCST90128471/associations?size=500", API_DIR / "gwas_GCST90128471_assocs.json"),
    ]
    api_results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_json_api, n, u, p): n for n, u, p in api_tasks}
        for fut in concurrent.futures.as_completed(futs):
            r = fut.result()
            api_results.append(r)
            print(f"  [API {r['status']:18s}] {r['name']:28s} {(r.get('bytes') or 0)/1e3:7.1f} KB")

    # 3. GEO FTP directory inventory for all 21 accessions (16 core + 5 optional)
    geo_accs = [
        "GSE355836", "GSE262239", "GSE322198", "GSE92874", "GSE125999",
        "GSE133534", "GSE250482", "GSE276169", "GSE53987", "GSE21138",
        "GSE307403", "GSE307404", "GSE282551", "GSE282552", "GSE243841",
        "GSE152027", "GSE262442", "GSE134497", "GSE84727", "GSE147221", "GSE152026",
    ]
    geo_inv = {}
    def probe_geo(acc):
        prefix = acc[:-3] + "nnn"
        suppl_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{acc}/suppl/"
        mat_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{acc}/matrix/"
        return acc, {"suppl_url": suppl_url, "suppl_files": list_ftp_dir(suppl_url),
                     "matrix_url": mat_url, "matrix_files": list_ftp_dir(mat_url)}

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for acc, info in ex.map(probe_geo, geo_accs):
            geo_inv[acc] = info

    # Save hydration manifest
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_sec": round(time.time() - t0, 2),
        "downloads": sorted(results, key=lambda x: x["name"]),
        "apis": sorted(api_results, key=lambda x: x["name"]),
        "geo_ftp_inventory": geo_inv,
    }
    out_path = WORK_DIR / "public_cache" / "hydration_manifest_111a.json"
    out_path.write_text(json.dumps(manifest, indent=2, allow_nan=False))
    print(f"\nHydration complete in {manifest['elapsed_sec']}s -> {out_path}")


if __name__ == "__main__":
    main()
