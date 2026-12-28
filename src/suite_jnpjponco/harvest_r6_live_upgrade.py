#!/usr/bin/env python3
"""Live R6 Open-Access Recovery & Refresh Harvester for jnpjPONCO_ALL_R6 (001-500).
Retries all 6 deferred/timed-out Wave-5 endpoints + harvests fresh live oncology verification
streams, sealing every downloaded file with SHA-256 under ENTER-SIS 4.4 + ENTER-KIS 2.0.
"""
import hashlib
import json
import os
import urllib.request
from datetime import datetime, timezone

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
OUT = os.environ.get("JNPJPONCO_LIVE_DIR", os.path.join(os.getcwd(), "jnpjponco_r6", "live_data"))
os.makedirs(OUT, exist_ok=True)

STREAMS = [
    # 6 Wave-5 recovery / expansion targets
    ("Enrichr_CellMarker_2024", "enrichr_cellmarker_2024.gmt",
     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=CellMarker_2024"),
    ("Enrichr_miRTarBase_2017", "enrichr_mirtarbase_2017.gmt",
     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=miRTarBase_2017"),
    ("Enrichr_TargetScan_miRNA_2017", "enrichr_targetscan_2017.gmt",
     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TargetScan_microRNA_2017"),
    ("Enrichr_DSigDB", "enrichr_dsigdb.gmt",
     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=DSigDB"),
    ("IEDB_Epitope_API_200", "iedb_epitopes_200.json",
     "https://query-api.iedb.org/epitope_search?structure_type=eq.Linear%20peptide&limit=200"),
    ("OpenFDA_Drug_Shortages_100", "openfda_drug_shortages_100.json",
     "https://api.fda.gov/drug/shortages.json?limit=100"),
    # Core live verification anchors across Waves 1-5
    ("Enrichr_MSigDB_Hallmark_2020", "enrichr_hallmark_2020.gmt",
     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020"),
    ("Enrichr_KEGG_2021_Human", "enrichr_kegg_2021.gmt",
     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human"),
    ("Enrichr_TRRUST_TF_2019", "enrichr_trrust_2019.gmt",
     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TRRUST_Transcription_Factors_2019"),
    ("Enrichr_Reactome_2022", "enrichr_reactome_2022.gmt",
     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=Reactome_2022"),
    ("GDC_Top_Mutated_Genes_50", "gdc_top_genes_50.json",
     "https://api.gdc.cancer.gov/genes?size=50&sort=case_id:desc"),
    ("cBioPortal_CancerTypes", "cbioportal_cancer_types.json",
     "https://www.cbioportal.org/api/cancer-types"),
    ("ChEMBL_Drug_Warnings_200", "chembl_drug_warnings_200.json",
     "https://www.ebi.ac.uk/chembl/api/data/drug_warning.json?limit=200"),
    ("OpenFDA_Drug_Enforcement_100", "openfda_drug_enforcement_100.json",
     "https://api.fda.gov/drug/enforcement.json?limit=100"),
]

ok_files = []
failed = []
for key, fn, url in STREAMS:
    fp = os.path.join(OUT, fn)
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "*/*"})
        with urllib.request.urlopen(req, timeout=22) as resp:
            raw = resp.read()
        if len(raw) < 100:
            raise ValueError(f"Payload too small ({len(raw)} bytes)")
        open(fp, "wb").write(raw)
        sha = hashlib.sha256(raw).hexdigest()
        ok_files.append({
            "key": key, "file": fn, "url": url,
            "bytes": len(raw), "sha256": sha, "status": "OK"
        })
        print(f"  [OK] {key}: {len(raw):,} bytes ({sha[:12]}...)")
    except Exception as e:
        failed.append({"key": key, "url": url, "error": str(e)[:180]})
        print(f"  [FAIL] {key}: {str(e)[:120]}")

manifest = {
    "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "wave": "R6_Unified_Upgrade",
    "n_files": len(ok_files),
    "n_failed": len(failed),
    "total_bytes": sum(r["bytes"] for r in ok_files),
    "files": ok_files,
    "failed": failed,
}
open(os.path.join(OUT, "SHA256_DATA_MANIFEST_R6.json"), "w", encoding="utf-8").write(json.dumps(manifest, indent=2))
print(f"\nR6 Live Harvest Complete: {len(ok_files)} OK ({manifest['total_bytes']:,} bytes), {len(failed)} failed.")
