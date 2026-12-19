import os, re, json, hashlib, requests
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
H = {"User-Agent": UA}
BASE = Path(os.environ.get("EC108F_BASE", "/tmp/suite_108F"))
DATA = BASE / "data"
DATA.mkdir(parents=True, exist_ok=True)

def dl(url, dest, max_mb=120):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 100:
        return {"url": url, "path": str(dest), "status": "CACHED", "bytes": dest.stat().st_size}
    try:
        with requests.get(url, headers=H, stream=True, timeout=45) as r:
            if r.status_code != 200:
                return {"url": url, "path": str(dest), "status": f"HTTP_{r.status_code}", "bytes": 0}
            cl = int(r.headers.get("Content-Length", "0") or 0)
            if cl > max_mb * 1024 * 1024:
                return {"url": url, "path": str(dest), "status": f"SKIP_TOO_LARGE_{cl}", "bytes": cl}
            tmp = dest.with_suffix(dest.suffix + ".part")
            n = 0
            with open(tmp, "wb") as f:
                for chunk in r.iter_content(chunk_size=131072):
                    if chunk:
                        f.write(chunk)
                        n += len(chunk)
                        if n > max_mb * 1024 * 1024:
                            f.close()
                            tmp.unlink(missing_ok=True)
                            return {"url": url, "path": str(dest), "status": f"ABORT_TOO_LARGE_{n}", "bytes": n}
            tmp.rename(dest)
            return {"url": url, "path": str(dest), "status": "OK", "bytes": n}
    except Exception as e:
        return {"url": url, "path": str(dest), "status": f"ERR_{type(e).__name__}", "bytes": 0}

# Discover eLife 74335 (PXD021652 octogenarians) xlsx URLs
elife_74335_urls = []
try:
    r = requests.get("https://api.elifesciences.org/articles/74335", headers=H, timeout=15)
    if r.status_code == 200:
        elife_74335_urls = list(dict.fromkeys(re.findall(r'https://cdn\.elifesciences\.org/articles/74335/[^"\s]+\.xlsx', r.text)))
except Exception:
    pass
print(f"eLife 74335 xlsx found: {len(elife_74335_urls)}", elife_74335_urls[:6])

JOBS = [
    # Proteomics: PXD011967 (eLife 49874)
    ("https://cdn.elifesciences.org/articles/49874/elife-49874-fig1-data2-v1.xlsx", DATA / "PXD011967_elife49874_fig1_data2.xlsx"),
    ("https://cdn.elifesciences.org/articles/49874/elife-49874-fig1-data3-v1.xlsx", DATA / "PXD011967_elife49874_fig1_data3.xlsx"),
    ("https://cdn.elifesciences.org/articles/49874/elife-49874-fig1-data4-v1.xlsx", DATA / "PXD011967_elife49874_fig1_data4.xlsx"),
    # Proteomics: PXD006182 (Murgia 2017 Cell Reports supplemental tables)
    ("https://ars.els-cdn.com/content/image/1-s2.0-S2211124717307118-mmc2.xlsx", DATA / "PXD006182_Murgia2017_mmc2.xlsx"),
    ("https://ars.els-cdn.com/content/image/1-s2.0-S2211124717307118-mmc3.xlsx", DATA / "PXD006182_Murgia2017_mmc3.xlsx"),
    ("https://ars.els-cdn.com/content/image/1-s2.0-S2211124717307118-mmc4.xlsx", DATA / "PXD006182_Murgia2017_mmc4.xlsx"),
    # GEO: 108FvE (MASTERS metformin + exercise)
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157585/matrix/GSE157585_series_matrix.txt.gz", DATA / "GSE157585_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157585/suppl/GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz", DATA / "GSE157585_MASTERS_raw_counts.txt.gz"),
    # GEO: 108FvF (MILES metformin muscle + adipose crossover)
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107894/matrix/GSE107894_series_matrix.txt.gz", DATA / "GSE107894_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107894/suppl/GSE107894_GEO_Kulkarni_et_al_Metformin_counts.txt.gz", DATA / "GSE107894_MILES_counts.txt.gz"),
    # GEO: 108FvQ / 108FvR (GSE8479, GSE164471, GSE5086)
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE8nnn/GSE8479/matrix/GSE8479_series_matrix.txt.gz", DATA / "GSE8479_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164471/matrix/GSE164471_series_matrix.txt.gz", DATA / "GSE164471_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164471/suppl/GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz", DATA / "GSE164471_ENSG_counts.csv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164471/suppl/GSE164471_GESTALT_Muscle_ENST_TPM_annotated.csv.gz", DATA / "GSE164471_ENST_TPM.csv.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE5nnn/GSE5086/matrix/GSE5086_series_matrix.txt.gz", DATA / "GSE5086_series_matrix.txt.gz"),
    # GEO: 108FvH / 108FvN (LINE-1 & multi-strain fibroblast senescence)
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109700/matrix/GSE109700_series_matrix.txt.gz", DATA / "GSE109700_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109700/suppl/GSE109700_LF1_Counts_HiSat2_FeatureCounts.txt.gz", DATA / "GSE109700_LF1_counts.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63577/matrix/GSE63577_series_matrix.txt.gz", DATA / "GSE63577_series_matrix.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63577/suppl/GSE63577_counts_rpkm_exvivo_jenage_data.xls.gz", DATA / "GSE63577_jenage_counts.xls.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE64nnn/GSE64553/suppl/GSE64553_counts_rpkm_exvivo_rotenone_data.txt.gz", DATA / "GSE64553_rotenone_counts.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_pro_qui_sen_ft_counts.txt.gz", DATA / "GSE268487_pro_qui_sen_counts.txt.gz"),
    # GEO: 108FvM (eIF5A/DOHH Ribo-seq + matched RNA-seq)
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132007/suppl/GSE132007_RPF_processed_HM62-63.1_.xlsx", DATA / "GSE132007_RPF.xlsx"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132008/suppl/GSE132008_RNAseq_processed_HM62-63.1_.xlsx", DATA / "GSE132008_RNAseq.xlsx"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145722/suppl/GSE145722_d5An.merge.1.txt.gz", DATA / "GSE145722_d5An.txt.gz"),
    # GEO: 108FvD (DeMicheli Human Muscle scRNA-seq Atlas)
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143704/suppl/GSE143704_DeMicheli_HumanMuscleAtlas_metadata.txt.gz", DATA / "GSE143704_metadata.txt.gz"),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143704/suppl/GSE143704_DeMicheli_HumanMuscleAtlas_normalizeddata.txt.gz", DATA / "GSE143704_normdata.txt.gz"),
    # Mendeley: 108FvK (Japanese Supercentenarian EWAS)
    ("https://data.mendeley.com/public-files/datasets/cg475bbzmf/files/552a02b4-074d-4459-98f7-8b32b0d4d4cf/file_downloaded", DATA / "Mendeley_ttest_100-110s.tsv"),
    ("https://data.mendeley.com/public-files/datasets/cg475bbzmf/files/09378638-2852-4f07-8686-eb7669b3ec92/file_downloaded", DATA / "Mendeley_ttest_20-70s.tsv"),
    ("https://data.mendeley.com/public-files/datasets/cg475bbzmf/files/1982381b-4158-4e0b-baf2-35723643ac69/file_downloaded", DATA / "Mendeley_readme.txt"),
    # OUKA 104062 readme
    ("https://ir.library.osaka-u.ac.jp/repo/ouka/all/104062/00.readme.txt", DATA / "OUKA104062_readme.txt"),
    # Repo 108CvO verified CpG table for exact replication in 108FvK
    ("https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/results/108Cv/108CvO_Exceptional_Longevity_Immune/108CvO_GSE276957_290cpg_diffmeth.csv", DATA / "108CvO_GSE276957_290cpg_diffmeth.csv"),
    ("https://raw.githubusercontent.com/cheungngo/enter-conjectures/main/results/108Cv/108CvT_30Module_Resilience_Atlas/108CvT_30Module_Resilience_Atlas.csv", DATA / "108CvT_30Module_Resilience_Atlas.csv"),
]

# Add eLife 74335 (PXD021652 octogenarians) source data files
for u in elife_74335_urls[:6]:
    fn = "PXD021652_" + u.split("/")[-1]
    JOBS.append((u, DATA / fn))

def main() -> None:
    with ThreadPoolExecutor(max_workers=8) as ex:
        results = list(ex.map(lambda j: dl(j[0], j[1]), JOBS))

    with open(BASE / "download_log.json", "w") as f:
        json.dump(results, f, indent=2)

    ok = [r for r in results if r["status"] in ("OK", "CACHED")]
    fail = [r for r in results if r["status"] not in ("OK", "CACHED")]
    print(f"\nDownloaded OK: {len(ok)} / {len(results)}")
    for r in ok:
        print(f"  OK   {Path(r['path']).name:48s} {r['bytes']/1e6:7.2f} MB")
    if fail:
        print(f"\nFailed / Skipped: {len(fail)}")
        for r in fail:
            print(f"  FAIL {Path(r['path']).name:48s} {r['status']}")


if __name__ == "__main__":
    main()
