#!/usr/bin/env python3
"""110Av0 & Profile-1 Public Data Acquisition for Programme EC-2026 Suite 110A (110A-R2, ENTER-SIS 4.4)."""
from __future__ import annotations

import hashlib
import json
import re
import time
import urllib.parse
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

WORK_DIR = Path(__file__).resolve().parent
CACHE_DIR = WORK_DIR / "public_cache"
RAW_GEO = CACHE_DIR / "raw" / "GEO"
RAW_GTEX = CACHE_DIR / "raw" / "GTEx"
RAW_OPENNEURO = CACHE_DIR / "raw" / "OpenNeuro" / "ds003768"
API_DIR = CACHE_DIR / "api_cache"
REG_DIR = CACHE_DIR / "registry"

for d in (RAW_GEO, RAW_GTEX, RAW_OPENNEURO, API_DIR, REG_DIR):
    d.mkdir(parents=True, exist_ok=True)

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def make_session() -> requests.Session:
    s = requests.Session()
    retry = Retry(total=3, backoff_factor=1.5, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET", "HEAD"])
    s.mount("https://", HTTPAdapter(max_retries=retry))
    s.mount("http://", HTTPAdapter(max_retries=retry))
    s.headers.update({"User-Agent": USER_AGENT})
    return s


SESSION = make_session()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def download_file(url: str, dst: Path, max_mb: float = 40.0) -> dict[str, Any]:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 100:
        return {"url": url, "path": str(dst.relative_to(WORK_DIR)), "bytes": dst.stat().st_size, "status": "CACHED"}
    try:
        r_head = SESSION.head(url, timeout=(10, 20), allow_redirects=True)
        clen = int(r_head.headers.get("Content-Length", "0") or 0)
        if clen > max_mb * 1e6:
            return {"url": url, "path": str(dst.relative_to(WORK_DIR)), "bytes": clen, "status": f"SKIPPED_OVER_{max_mb:.0f}MB"}
    except Exception:
        pass
    tmp = dst.with_suffix(dst.suffix + ".part")
    try:
        with SESSION.get(url, stream=True, timeout=(15, 120)) as r:
            r.raise_for_status()
            written = 0
            with tmp.open("wb") as f:
                for ch in r.iter_content(chunk_size=1 << 19):
                    if ch:
                        written += len(ch)
                        if written > max_mb * 1e6:
                            f.close()
                            tmp.unlink(missing_ok=True)
                            return {"url": url, "path": str(dst.relative_to(WORK_DIR)), "bytes": written, "status": f"ABORTED_OVER_{max_mb:.0f}MB"}
                        f.write(ch)
        tmp.replace(dst)
        return {"url": url, "path": str(dst.relative_to(WORK_DIR)), "bytes": dst.stat().st_size, "status": "DOWNLOADED", "sha256": sha256_file(dst)}
    except Exception as exc:
        tmp.unlink(missing_ok=True)
        return {"url": url, "path": str(dst.relative_to(WORK_DIR)), "bytes": 0, "status": f"ERROR:{str(exc)[:100]}"}


def geo_dir(gse: str, section: str = "suppl") -> str:
    prefix = gse[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/{section}/"


# 1. 110Av0 GEO Directory Discovery across all 17 accessions
GEO_REGISTRY = {
    "GSE226108": "110AvA",
    "GSE138002": "110AvA",
    "GSE130636": "110AvA",
    "GSE232669": "110AvB",
    "GSE180240": "110AvB",
    "GSE247456": "110AvB",
    "GSE166214": "110AvB",
    "GSE308359": "110AvB",
    "GSE272142": "110AvG",
    "GSE348596": "110AvG",
    "GSE140393": "110AvG",
    "GSE186334": "110AvG",
    "GSE216877": "110AvG",
    "GSE244651": "110AvH",
    "GSE199536": "110AvH",
    "GSE296769": "110AvI,110AvJ",
    "GSE254205": "110AvI,110AvJ",
}


def run_geo_discovery() -> None:
    inv_path = REG_DIR / "remote_file_inventory.tsv"
    aud_path = REG_DIR / "geo_access_audit.tsv"
    if inv_path.exists() and aud_path.exists():
        print("[110Av0] GEO discovery cached.")
        return
    inv_rows, aud_rows = [], []
    href_re = re.compile(r'href="([^"]+)"')
    for gse, study in GEO_REGISTRY.items():
        for sec in ("matrix", "suppl"):
            url = geo_dir(gse, sec)
            try:
                r = SESSION.get(url, timeout=(10, 30))
                r.raise_for_status()
                hrefs = [
                    h for h in href_re.findall(r.text)
                    if not h.startswith(("?", "#", "/", "..")) and not h.endswith("/") and h.startswith(("GSE", "GSM"))
                ]
                for h in hrefs:
                    inv_rows.append({
                        "study": study, "accession": gse, "section": sec, "filename": h,
                        "url": urllib.parse.urljoin(url, h), "status": "DIRECTORY_LISTED",
                        "verified_utc": datetime.now(timezone.utc).isoformat(),
                    })
                aud_rows.append({
                    "study": study, "accession": gse, "section": sec, "directory": url,
                    "http_status": r.status_code, "files_found": len(hrefs),
                    "status": "LISTED" if hrefs else "NO_FILES_DISCOVERED",
                })
            except Exception as exc:
                aud_rows.append({
                    "study": study, "accession": gse, "section": sec, "directory": url,
                    "http_status": getattr(getattr(exc, "response", None), "status_code", None),
                    "files_found": 0, "status": "ACCESS_UNRESOLVED", "error": str(exc)[:120],
                })
            time.sleep(0.15)
    pd.DataFrame(inv_rows).to_csv(inv_path, sep="\t", index=False)
    pd.DataFrame(aud_rows).to_csv(aud_path, sep="\t", index=False)
    print(f"[110Av0] GEO discovery complete: {len(inv_rows)} files across {len(GEO_REGISTRY)} accessions.")


# 2. Download Profile-1 Small/Medium Public Files (<40 MB each)
PROFILE1_GEO_FILES = [
    ("GSE138002", "suppl", "GSE138002_genes.csv.gz"),
    ("GSE138002", "suppl", "GSE138002_Final_barcodes.csv.gz"),
    ("GSE130636", "matrix", "GSE130636_series_matrix.txt.gz"),
    ("GSE226108", "matrix", "GSE226108_series_matrix.txt.gz"),
    ("GSE232669", "suppl", "GSE232669_D60_RNAseq_matrix.tsv.gz"),
    ("GSE232669", "suppl", "GSE232669_D60_Riboseq_matrix.tsv.gz"),
    ("GSE232669", "matrix", "GSE232669_series_matrix.txt.gz"),
    ("GSE180240", "matrix", "GSE180240_series_matrix.txt.gz"),
    ("GSE308359", "suppl", "GSE308359_Counts_Table_HEK.csv.gz"),
    ("GSE272142", "suppl", "GSE272142_genes.rawcount.anno.xlsx"),
    ("GSE272142", "suppl", "GSE272142_genes.fpkm.anno.xlsx"),
    ("GSE272142", "matrix", "GSE272142_series_matrix.txt.gz"),
    ("GSE186334", "matrix", "GSE186334_series_matrix.txt.gz"),
    ("GSE140393", "matrix", "GSE140393_series_matrix.txt.gz"),
    ("GSE244651", "suppl", "GSE244651_snoRNA_exceRpt_rawcounts.csv.gz"),
    ("GSE244651", "matrix", "GSE244651_series_matrix.txt.gz"),
    ("GSE199536", "matrix", "GSE199536_series_matrix.txt.gz"),
    ("GSE296769", "suppl", "GSE296769_counttab.txt.gz"),
    ("GSE296769", "matrix", "GSE296769_series_matrix.txt.gz"),
    ("GSE254205", "matrix", "GSE254205-GPL24676_series_matrix.txt.gz"),
]


def fetch_profile1_files() -> list[dict[str, Any]]:
    manifest = []
    # GTEx v8 median TPM (6.6 MB)
    gtex_v8_url = "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
    manifest.append(download_file(gtex_v8_url, RAW_GTEX / "GTEx_v8_gene_median_tpm.gct.gz", max_mb=30.0))

    # GTEx v10 median TPM (if available on GCS)
    gtex_v10_url = "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
    manifest.append(download_file(gtex_v10_url, RAW_GTEX / "GTEx_v10_gene_median_tpm.gct.gz", max_mb=30.0))

    for gse, sec, fname in PROFILE1_GEO_FILES:
        url = geo_dir(gse, sec) + fname
        res = download_file(url, RAW_GEO / gse / fname, max_mb=35.0)
        manifest.append(res)
        print(f"  [{res['status']}] {gse}/{fname} ({res['bytes']/1e6:.2f} MB)")

    # Also grab any small GSE180240 supplementary expression/ribo-seq files discovered in inventory
    inv_path = REG_DIR / "remote_file_inventory.tsv"
    if inv_path.exists():
        inv = pd.read_csv(inv_path, sep="\t")
        for gse in ("GSE180240", "GSE247456", "GSE199536", "GSE186334"):
            sub = inv[(inv["accession"] == gse) & (inv["section"] == "suppl")]
            for _, row in sub.head(4).iterrows():
                fname = str(row["filename"])
                if fname.endswith((".gz", ".tsv", ".csv", ".txt", ".xlsx")) and not fname.endswith(".tar"):
                    res = download_file(str(row["url"]), RAW_GEO / gse / fname, max_mb=20.0)
                    manifest.append(res)
                    print(f"  [{res['status']}] {gse}/{fname} ({res['bytes']/1e6:.2f} MB)")

    (REG_DIR / "profile1_download_manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return manifest


# 3. OpenNeuro ds003768 S3 Inventory & BIDS Metadata Audit (110AvD, 110AvE)
def fetch_openneuro_ds003768_audit() -> None:
    out_json = API_DIR / "openneuro_ds003768_audit.json"
    if out_json.exists():
        print("[110AvD/E] OpenNeuro ds003768 audit cached.")
        return
    base = "https://s3.amazonaws.com/openneuro.org/ds003768/"
    desc = SESSION.get(base + "dataset_description.json", timeout=(10, 30)).json()
    part_r = SESSION.get(base + "participants.tsv", timeout=(10, 30))
    if part_r.status_code == 200:
        (RAW_OPENNEURO / "participants.tsv").write_text(part_r.text, encoding="utf-8")
    readme_r = SESSION.get(base + "README", timeout=(10, 30))
    if readme_r.status_code == 200:
        (RAW_OPENNEURO / "README").write_text(readme_r.text, encoding="utf-8")

    # Paginate S3 ListObjectsV2 XML to get complete file inventory of ds003768
    all_keys: list[dict[str, Any]] = []
    token = None
    for _ in range(15):
        params = {"list-type": "2", "prefix": "ds003768/", "max-keys": "1000"}
        if token:
            params["continuation-token"] = token
        r = SESSION.get("https://s3.amazonaws.com/openneuro.org/", params=params, timeout=(15, 45))
        r.raise_for_status()
        root = ET.fromstring(r.text)
        ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
        for c in root.findall("s3:Contents", ns):
            k = c.findtext("s3:Key", "", ns)
            sz = int(c.findtext("s3:Size", "0", ns))
            all_keys.append({"key": k, "bytes": sz})
        is_trunc = root.findtext("s3:IsTruncated", "false", ns) == "true"
        token = root.findtext("s3:NextContinuationToken", None, ns)
        if not is_trunc or not token:
            break

    # Download lightweight BIDS sidecars (_bold.json, _eeg.json, _channels.tsv, _events.tsv) for up to 15 subjects
    events_downloaded = []
    sidecars_downloaded = []
    for item in all_keys:
        k = item["key"]
        rel = k.replace("ds003768/", "", 1)
        if k.endswith("_events.tsv") and "sleep" in k.lower() and len(events_downloaded) < 40 and item["bytes"] < 200_000:
            res = download_file("https://s3.amazonaws.com/openneuro.org/" + k, RAW_OPENNEURO / rel, max_mb=1.0)
            if res["status"] in ("DOWNLOADED", "CACHED"):
                events_downloaded.append(rel)
        elif k.endswith(("_bold.json", "_eeg.json", "_channels.tsv")) and "sub-01" in k and len(sidecars_downloaded) < 15:
            res = download_file("https://s3.amazonaws.com/openneuro.org/" + k, RAW_OPENNEURO / rel, max_mb=1.0)
            if res["status"] in ("DOWNLOADED", "CACHED"):
                sidecars_downloaded.append(rel)

    patterns = ["part-phase", "part-mag", "_bold.nii", "_physio", "_resp", "_ecg", "_eeg.", "_channels.tsv", "_events.tsv", "sourcedata/"]
    pat_counts = {p: sum(1 for x in all_keys if p in x["key"].lower()) for p in patterns}
    total_gb = sum(x["bytes"] for x in all_keys) / 1e9

    audit_obj = {
        "dataset_description": desc,
        "total_s3_objects": len(all_keys),
        "total_size_gb": round(total_gb, 3),
        "pattern_counts": pat_counts,
        "has_complex_phase_nifti": pat_counts["part-phase"] > 0,
        "events_files_downloaded": events_downloaded,
        "sidecars_downloaded": sidecars_downloaded,
        "sample_bold_keys": [x["key"] for x in all_keys if "_bold.nii" in x["key"].lower()][:5],
        "sample_eeg_keys": [x["key"] for x in all_keys if "_eeg." in x["key"].lower()][:5],
    }
    out_json.write_text(json.dumps(audit_obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"[110AvD/E] OpenNeuro ds003768 S3 audit: {len(all_keys)} objects ({total_gb:.2f} GB) | part-phase={pat_counts['part-phase']} | events_dl={len(events_downloaded)}")


# 4. NCBI Datasets v2 (LINC03112 + 9 Comparative Assemblies) + UniProt + RCSB PDB + eQTL Catalogue R8 + GWAS Catalog
def fetch_api_bundles() -> None:
    # 4a. LINC03112 NCBI Gene + Ensembl REST
    linc_path = API_DIR / "linc03112_locus_audit.json"
    if not linc_path.exists():
        ncbi_gene = SESSION.get("https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/101928092", timeout=(10, 30)).json()
        ens_1 = SESSION.get("https://rest.ensembl.org/lookup/id/ENSG00000289007?expand=1", headers={"Accept": "application/json"}, timeout=(10, 30))
        ens_2 = SESSION.get("https://rest.ensembl.org/lookup/id/ENSG00000292360?expand=1", headers={"Accept": "application/json"}, timeout=(10, 30))
        # PAR1 neighbors on chrX:2,500,000-2,700,000
        par1_overlap = SESSION.get(
            "https://rest.ensembl.org/overlap/region/human/X:2400000-2750000?feature=gene",
            headers={"Accept": "application/json"}, timeout=(10, 30),
        )
        linc_obj = {
            "ncbi_gene_101928092": ncbi_gene,
            "ensembl_ENSG00000289007": ens_1.json() if ens_1.status_code == 200 else {"http_status": ens_1.status_code},
            "ensembl_ENSG00000292360": ens_2.json() if ens_2.status_code == 200 else {"http_status": ens_2.status_code},
            "ensembl_par1_neighbors": par1_overlap.json() if par1_overlap.status_code == 200 else [],
        }
        linc_path.write_text(json.dumps(linc_obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print("[110AvA-0] LINC03112 NCBI + Ensembl PAR1 audit saved.")

    # 4b. Comparative Genome Assemblies via NCBI Datasets v2
    asm_path = API_DIR / "ncbi_comparative_assemblies_110a.json"
    if not asm_path.exists():
        accessions = [
            "GCF_052040795.2", "GCA_932526225.2", "GCF_037890685.1", "GCF_013753865.1",
            "GCF_037043375.1", "GCF_902713615.2", "GCF_017639515.1",
            "GCF_030028045.1", "GCF_000090795.2",
        ]
        asm_reports = {}
        for acc in accessions:
            r = SESSION.get(f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/dataset_report", timeout=(10, 30))
            asm_reports[acc] = r.json() if r.status_code == 200 else {"http_status": r.status_code}
            time.sleep(0.2)
        asm_path.write_text(json.dumps(asm_reports, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"[110AvF/H/K] Verified {len(asm_reports)} NCBI comparative assemblies.")

    # 4c. UniProt live comparative protein sequences:
    #     - Cnidarian iGluRs (110AvF)
    #     - Shark GPR139-like paralogs + Human GPR139 (110AvH)
    #     - Hippo / Camelid / Human Ig heavy chains + Sponge histidine pathway (110AvK)
    up_path = API_DIR / "uniprot_comparative_110a.json"
    if not up_path.exists():
        def up_search(query: str, size: int = 100) -> list[dict]:
            url = "https://rest.uniprot.org/uniprotkb/search"
            params = {
                "query": query,
                "fields": "accession,id,protein_name,gene_names,organism_name,organism_id,length,sequence,xref_interpro",
                "format": "json",
                "size": str(size),
            }
            r = SESSION.get(url, params=params, timeout=(15, 45))
            return r.json().get("results", []) if r.status_code == 200 else []

        up_data = {
            "cnidaria_iglur": up_search("(taxonomy_id:6073) AND (protein_name:glutamate receptor OR xref:pfam-PF00060)", size=120),
            "human_gria_kcn": up_search("(taxonomy_id:9606) AND (gene:GRIA2 OR gene:KCNJ2 OR gene:KCNQ2) AND reviewed:true", size=20),
            "human_gpr139": up_search("(taxonomy_id:9606) AND (gene:GPR139) AND reviewed:true", size=10),
            "chondrichthyes_gpr139": up_search("(taxonomy_id:7777) AND (protein_name:GPR139 OR gene:GPR139 OR protein_name:\"G-protein coupled receptor 139\")", size=150),
            "hippo_ig_heavy": up_search("(taxonomy_id:9833) AND (immunoglobulin heavy OR IGHV OR IGHG)", size=100),
            "camelid_vhh": up_search("(taxonomy_id:9835) AND (VHH OR \"heavy-chain antibody\" OR \"immunoglobulin heavy\") AND length:[90 TO 160]", size=80),
            "human_vh_ref": up_search("(taxonomy_id:9606) AND (gene:IGHV*) AND reviewed:true AND length:[95 TO 140]", size=60),
            "sponge_histidine": up_search("(taxonomy_id:400682) AND (histidine OR imidazoleglycerol OR histidinol OR phosphoribosyl)", size=60),
        }
        up_path.write_text(json.dumps(up_data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print("[110AvF/H/K] UniProt comparative sequences:", {k: len(v) for k, v in up_data.items()})

    # 4d. RCSB PDB Experimental Structures (GRIA2 3KG2, KcsA 1BL8, GPR139 9M42, Camelid VHH TfR1/Abeta)
    pdb_path = API_DIR / "rcsb_pdb_110a.json"
    if not pdb_path.exists():
        pdb_ids = ["3KG2", "1BL8", "9M42", "7Z1D", "6C5W", "5VNV"]
        pdb_data = {}
        for pid in pdb_ids:
            r = SESSION.get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", timeout=(10, 30))
            if r.status_code == 200:
                j = r.json()
                pdb_data[pid] = {
                    "title": j.get("struct", {}).get("title"),
                    "method": (j.get("exptl") or [{}])[0].get("method"),
                    "resolution": (j.get("rcsb_entry_info", {}).get("resolution_combined") or [None])[0],
                    "release_date": j.get("rcsb_accession_info", {}).get("initial_release_date"),
                }
            else:
                pdb_data[pid] = {"http_status": r.status_code}
        pdb_path.write_text(json.dumps(pdb_data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"[110AvF/H/K] RCSB PDB metadata verified for {len(pdb_data)} structures.")

    # 4e. eQTL Catalogue R8 Dataset Registry + GWAS Catalog PAR1 & AD/SCZ/MDD/AMD Audit (110AvC, 110AvJ)
    eqtl_path = API_DIR / "eqtl_gwas_audit_110a.json"
    if not eqtl_path.exists():
        r_eq = SESSION.get("https://www.ebi.ac.uk/eqtl/api/v2/datasets?size=500", timeout=(15, 45))
        eq_datasets = r_eq.json() if r_eq.status_code == 200 else []
        brain_myeloid = [
            d for d in eq_datasets
            if any(k in str(d.get("tissue_label", "")).lower() for k in ("brain", "microglia", "monocyte", "cortex", "retina", "macrophage", "blood"))
        ]
        # GWAS Catalog associations in PAR1 window chrX:2,500,000-2,700,000 + APOE/SARM1/ORAI1/CD38 regions
        r_gwas_par1 = SESSION.get(
            "https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/search/findByChromBpLocationRange?chrom=X&bpStart=2500000&bpEnd=2700000&size=50",
            timeout=(15, 45),
        )
        gwas_par1_n = 0
        if r_gwas_par1.status_code == 200:
            gwas_par1_n = len(r_gwas_par1.json().get("_embedded", {}).get("singleNucleotidePolymorphisms", []))

        # Check GTEx v2 API for LINC03112 (ENSG00000289007 / ENSG00000292360) and microglia/axonal genes
        gtex_api_check = {}
        for sym in ("LINC03112", "GPR139", "RNASEL", "RTCB", "ORAI1", "STIM1", "SARM1", "CD38"):
            rg = SESSION.get(f"https://gtexportal.org/api/v2/reference/gene?geneId={sym}", timeout=(10, 30))
            gtex_api_check[sym] = rg.json().get("data", []) if rg.status_code == 200 else []

        # Also query eQTL Catalogue v2 associations for ORAI1, STIM1, SARM1, CD38 in microglia/monocyte (QTD000559/QTD000021 etc.)
        eqtl_myeloid_hits = {}
        for gsym, gid in [("ORAI1", "ENSG00000276045"), ("STIM1", "ENSG00000167323"), ("SARM1", "ENSG00000004139"), ("CD38", "ENSG00000004468"), ("RNASEL", "ENSG00000135828"), ("RTCB", "ENSG00000100220")]:
            hits = []
            for ds in brain_myeloid[:12]:
                did = ds.get("dataset_id")
                if not did or ds.get("quant_method") != "ge":
                    continue
                ra = SESSION.get(f"https://www.ebi.ac.uk/eqtl/api/v2/datasets/{did}/associations?gene_id={gid}&size=5", timeout=(10, 25))
                if ra.status_code == 200:
                    arr = ra.json()
                    if isinstance(arr, list) and arr:
                        best = min(arr, key=lambda x: float(x.get("pvalue", 1.0)))
                        hits.append({
                            "dataset_id": did, "study": ds.get("study_label"), "tissue": ds.get("tissue_label"),
                            "rsid": best.get("rsid"), "variant": best.get("variant"),
                            "beta": best.get("beta"), "se": best.get("se"), "pvalue": best.get("pvalue"),
                        })
            eqtl_myeloid_hits[gsym] = hits

        eqtl_obj = {
            "eqtl_catalogue_total_datasets": len(eq_datasets),
            "eqtl_catalogue_brain_myeloid_datasets": len(brain_myeloid),
            "brain_myeloid_sample_ids": [
                {"dataset_id": d.get("dataset_id"), "study": d.get("study_label"), "tissue": d.get("tissue_label"), "quant": d.get("quant_method")}
                for d in brain_myeloid[:25]
            ],
            "gwas_catalog_par1_snps_X_2p5_2p7Mb": gwas_par1_n,
            "gtex_v2_api_gene_presence": gtex_api_check,
            "eqtl_myeloid_lead_associations": eqtl_myeloid_hits,
        }
        eqtl_path.write_text(json.dumps(eqtl_obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"[110AvC/J] eQTL Catalogue R8 ({len(eq_datasets)} datasets, {len(brain_myeloid)} brain/myeloid) + GWAS PAR1 audit saved.")


def main() -> None:
    t0 = time.time()
    run_geo_discovery()
    fetch_profile1_files()
    fetch_openneuro_ds003768_audit()
    fetch_api_bundles()
    print(f"Suite 110A Profile-1 acquisition finished in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
