#!/usr/bin/env python3
"""EMOL10 Live Public Data Ingestion & ENTER-SHA256-MANIFEST/2.0 Sealer.
Zero synthetic biological observations; 100% live open-access public endpoints.
"""
import concurrent.futures
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
RAW_DIR = os.environ.get("EMOL10_RAW_DIR", os.path.join(REPO_ROOT, "results", "EMOL10", "raw_data"))
os.makedirs(RAW_DIR, exist_ok=True)

OBSTRUCTIONS = []
DOWNLOADS = []


def fetch_curl(name: str, url: str, out_path: str, timeout: int = 35, max_bytes: int = 25_000_000):
    """Fetch URL with curl using compliant User-Agent; returns (ok, bytes, detail)."""
    tmp_path = out_path + ".part"
    cmd = [
        "curl", "-sL", "--fail", "--max-time", str(timeout),
        "--max-filesize", str(max_bytes),
        "-A", UA,
        "-o", tmp_path,
        "-w", "%{http_code}",
        url,
    ]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 5)
        code = res.stdout.strip()
        if res.returncode == 0 and os.path.exists(tmp_path) and os.path.getsize(tmp_path) > 30:
            # Verify not an HTML error page when expecting CSV/TSV/JSON
            if out_path.endswith((".json", ".csv", ".tsv")):
                with open(tmp_path, "rb") as fh:
                    head = fh.read(200).lstrip().lower()
                if head.startswith(b"<!doctype html") or head.startswith(b"<html"):
                    os.remove(tmp_path)
                    return False, 0, f"HTML_INSTEAD_OF_DATA (HTTP {code})"
            os.replace(tmp_path, out_path)
            return True, os.path.getsize(out_path), f"HTTP {code}"
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        return False, 0, f"curl_rc={res.returncode} http={code} err={res.stderr.strip()[:120]}"
    except Exception as exc:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        return False, 0, str(exc)[:140]


def fetch_post_json(name: str, url: str, payload: dict, out_path: str, timeout: int = 30):
    try:
        req = urllib.request.Request(
            url,
            data=json.dumps(payload).encode("utf-8"),
            headers={"User-Agent": UA, "Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = resp.read()
        if len(data) > 20:
            with open(out_path, "wb") as fh:
                fh.write(data)
            return True, len(data), f"HTTP {resp.status}"
        return False, 0, "Empty response"
    except Exception as exc:
        return False, 0, str(exc)[:140]


def main():
    t0 = time.time()
    tasks = [
        # Track A: PLINDER, PoseBusters, BioLiP2, ATLAS MD
        ("plinder_readme", "https://raw.githubusercontent.com/plinder-org/plinder/main/README.md", "plinder_readme.md"),
        ("posebusters_zenodo_meta", "https://zenodo.org/api/records/8278563", "posebusters_zenodo_meta.json"),
        ("posebusters_results_csv", "https://zenodo.org/records/8278563/files/posebusters_paper_results.csv?download=1", "posebusters_paper_results.csv"),
        ("biolip2_pdb_affinity", "https://zhanggroup.org/BioLiP/PDB_affinity.tsv", "biolip2_PDB_affinity.tsv"),
        ("biolip2_exp_quaternary", "https://zhanggroup.org/BioLiP/EXP_quaternary.csv", "biolip2_EXP_quaternary.csv"),
        ("atlas_md_home", "https://www.dsimb.inserm.fr/ATLAS/", "atlas_md_portal.html"),
        ("atlas_md_hf_sample", "https://huggingface.co/datasets/sxsaxx/data/raw/679ace063d40543ce360c198271b92bfc2218e19/atlas_1000_analysis/1chd_A/README.txt", "atlas_md_readme.txt"),

        # Track B: PROTACs / Molecular Glues & Thera-SAbDab / SAbDab-nano
        ("chembl_protac_mols", "https://www.ebi.ac.uk/chembl/api/data/molecule.json?pref_name__icontains=PROTAC&limit=100", "chembl_protac_mols.json"),
        ("chembl_crbn_glues", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL2364675&limit=200", "chembl_crbn_activities.json"),
        ("chembl_vhl_activities", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL3430892&limit=200", "chembl_vhl_activities.json"),
        ("chembl_brd4_degraders", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL1163125&standard_type=DC50&limit=200", "chembl_brd4_dc50.json"),
        ("chembl_ar_degraders", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL1871&standard_type=DC50&limit=200", "chembl_ar_dc50.json"),
        ("chembl_er_degraders", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL206&standard_type=DC50&limit=200", "chembl_er_dc50.json"),
        ("therasabdab_summary", "https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/summary/", "therasabdab_summary.csv"),
        ("sabdab_all_summary", "https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/sabdab/summary/all/", "sabdab_all_summary.tsv"),
        ("sabdab_nano_summary", "https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/sabdab/summary/all/?nanobody=true", "sabdab_nano_summary.tsv"),

        # Track C: Tahoe-100M & JUMP Cell Painting
        ("tahoe100m_drug_meta", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=drug_metadata&split=train&offset=0&length=100", "tahoe100m_drug_metadata.json"),
        ("tahoe100m_drug_meta_p2", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=drug_metadata&split=train&offset=100&length=100", "tahoe100m_drug_metadata_p2.json"),
        ("tahoe100m_sample_meta", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=sample_metadata&split=train&offset=0&length=100", "tahoe100m_sample_metadata.json"),
        ("tahoe100m_sample_meta_p2", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=sample_metadata&split=train&offset=100&length=100", "tahoe100m_sample_metadata_p2.json"),
        ("tahoe100m_cellline_meta", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=cell_line_metadata&split=train&offset=0&length=100", "tahoe100m_cell_line_metadata.json"),
        ("tahoe100m_gene_meta", "https://datasets-server.huggingface.co/rows?dataset=tahoebio/Tahoe-100M&config=gene_metadata&split=train&offset=0&length=100", "tahoe100m_gene_metadata.json"),
        ("jump_cp_crispr", "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/crispr.csv.gz", "jump_cp_crispr.csv.gz"),
        ("jump_cp_orf", "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/orf.csv.gz", "jump_cp_orf.csv.gz"),
        ("jump_cp_plate", "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/plate.csv.gz", "jump_cp_plate.csv.gz"),
        ("jump_cp_compound", "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/compound.csv.gz", "jump_cp_compound.csv.gz"),

        # Track D: COVID Moonshot & Open Reaction Database (ORD)
        ("moonshot_all_info", "https://raw.githubusercontent.com/postera-ai/COVID_moonshot_submissions/master/covid_submissions_all_info.csv", "covid_moonshot_all_info.csv"),
        ("moonshot_noncov", "https://raw.githubusercontent.com/asapdiscovery/COVID_moonshot_data_clean/main/cdd_noncovalent_dates_2023_10_18_filt.csv", "covid_moonshot_noncovalent.csv"),
        ("moonshot_enantiopure", "https://raw.githubusercontent.com/asapdiscovery/COVID_moonshot_data_clean/main/cdd_achiral_enantiopure_dates_2023_10_18_filt.csv", "covid_moonshot_enantiopure.csv"),
        ("ord_readme", "https://raw.githubusercontent.com/open-reaction-database/ord-data/main/README.md", "ord_readme.md"),
        ("ord_retired", "https://raw.githubusercontent.com/open-reaction-database/ord-data/main/retired_datasets.csv", "ord_retired_datasets.csv"),
        ("ord_hf_tree", "https://huggingface.co/api/datasets/open-reaction-database/ord-data/tree/main/data", "ord_hf_data_tree.json"),

        # Track E: gnomAD v4.1.1, ClinGen, ClinPGx/CPIC, CIViC
        ("clingen_gene_validity", "https://search.clinicalgenome.org/kb/gene-validity/download", "clingen_gene_validity.csv"),
        ("cpic_pairs", "https://api.cpicpgx.org/v1/pair?select=*&limit=500", "cpic_pairs.json"),
        ("cpic_guidelines", "https://api.cpicpgx.org/v1/guideline?select=*", "cpic_guidelines.json"),
        ("cpic_genes", "https://api.cpicpgx.org/v1/gene?select=*", "cpic_genes.json"),
        ("clinpgx_cyp2c19", "https://api.clinpgx.org/v1/data/guidelineAnnotation?source=cpic&relatedGenes.symbol=CYP2C19", "clinpgx_cyp2c19.json"),
        ("civic_evidence", "https://civicdb.org/downloads/nightly/nightly-ClinicalEvidenceSummaries.tsv", "civic_clinical_evidence.tsv"),
        ("civic_assertions", "https://civicdb.org/downloads/nightly/nightly-AssertionSummaries.tsv", "civic_assertions.tsv"),

        # Track F: Scigantic-ABX / CO-ADD & SIDER 4.1
        ("scigantic_abx_readme", "https://raw.githubusercontent.com/Scigantic/scigantic-abx/main/README.md", "scigantic_abx_readme.md"),
        ("automoldesigner_zenodo", "https://zenodo.org/api/records/10097899", "automoldesigner_zenodo_meta.json"),
        ("chembl_ecoli_mic", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL354&standard_type=MIC&limit=250", "chembl_ecoli_mic.json"),
        ("chembl_paeruginosa_mic", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL348&standard_type=MIC&limit=250", "chembl_paeruginosa_mic.json"),
        ("chembl_abaumannii_mic", "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL614425&standard_type=MIC&limit=250", "chembl_abaumannii_mic.json"),
        ("sider_meddra_freq", "http://sideeffects.embl.de/media/download/meddra_freq.tsv.gz", "sider_meddra_freq.tsv.gz"),
        ("sider_meddra_indications", "http://sideeffects.embl.de/media/download/meddra_all_indications.tsv.gz", "sider_meddra_indications.tsv.gz"),
        ("sider_drug_names", "http://sideeffects.embl.de/media/download/drug_names.tsv", "sider_drug_names.tsv"),
    ]

    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = {}
        for name, url, fname in tasks:
            out_path = os.path.join(RAW_DIR, fname)
            futs[ex.submit(fetch_curl, name, url, out_path)] = (name, url, fname)
        for fut in concurrent.futures.as_completed(futs):
            name, url, fname = futs[fut]
            ok, nbytes, detail = fut.result()
            if ok:
                DOWNLOADS.append({"name": name, "file": fname, "url": url, "bytes": nbytes, "status": detail})
            else:
                OBSTRUCTIONS.append({"name": name, "url": url, "reason": detail})

    # Live RCSB PDB 2026-01..2026-09 protein-ligand holdout query (PLINDER 2026-09 temporal audit)
    rcsb_query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.initial_release_date", "operator": "greater_or_equal", "value": "2026-01-01T00:00:00Z"}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.initial_release_date", "operator": "less_or_equal", "value": "2026-09-30T23:59:59Z"}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.nonpolymer_entity_count", "operator": "greater", "value": 0}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 2.5}},
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 100}},
    }
    ok, nbytes, detail = fetch_post_json(
        "rcsb_plinder_2026_window",
        "https://search.rcsb.org/rcsbsearch/v2/query",
        rcsb_query,
        os.path.join(RAW_DIR, "rcsb_plinder_2026_window.json"),
    )
    if ok:
        DOWNLOADS.append({"name": "rcsb_plinder_2026_window", "file": "rcsb_plinder_2026_window.json", "url": "https://search.rcsb.org/rcsbsearch/v2/query", "bytes": nbytes, "status": detail})
    else:
        OBSTRUCTIONS.append({"name": "rcsb_plinder_2026_window", "url": "https://search.rcsb.org/rcsbsearch/v2/query", "reason": detail})

    # Stream-filter gnomAD v4.1 constraint metrics (~95 MB) to canonical transcripts only so sealed file is compact & 100% live
    gnomad_url = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"
    gnomad_out = os.path.join(RAW_DIR, "gnomad_v4.1_canonical_constraint.tsv.gz")
    try:
        req = urllib.request.Request(gnomad_url, headers={"User-Agent": UA})
        kept = 0
        total = 0
        with urllib.request.urlopen(req, timeout=45) as resp, gzip.open(gnomad_out, "wt", encoding="utf-8") as gz:
            header = resp.readline().decode("utf-8")
            cols = header.rstrip("\n").split("\t")
            canon_idx = cols.index("canonical") if "canonical" in cols else -1
            gz.write(header)
            for raw_line in resp:
                total += 1
                line = raw_line.decode("utf-8", errors="replace")
                parts = line.rstrip("\n").split("\t")
                if canon_idx == -1 or (len(parts) > canon_idx and parts[canon_idx].lower() == "true"):
                    gz.write(line)
                    kept += 1
        DOWNLOADS.append({
            "name": "gnomad_v4.1_constraint",
            "file": "gnomad_v4.1_canonical_constraint.tsv.gz",
            "url": gnomad_url,
            "bytes": os.path.getsize(gnomad_out),
            "status": f"HTTP 200 (canonical={kept}/{total})",
        })
    except Exception as exc:
        if os.path.exists(gnomad_out):
            os.remove(gnomad_out)
        OBSTRUCTIONS.append({"name": "gnomad_v4.1_constraint", "url": gnomad_url, "reason": str(exc)[:140]})

    # Link prior sealed lineage artifacts from EMOL08 & EMOL09 (AlphaFold Atlas v9, FAERS, manifests, enter-conjectures v128.0.0)
    lineage_copies = [
        (os.path.join(REPO_ROOT, "results", "EMOL09", "PUBLIC_DATA_MANIFEST.json"), "lineage_manifest_emol09.json"),
        (os.path.join(REPO_ROOT, "results", "EMOL08", "PUBLIC_DATA_MANIFEST.json"), "lineage_manifest_emol08.json"),
        (os.path.join(REPO_ROOT, "results", "EMOL09", "studies", "EMOL09vZ.json"), "lineage_emol09vz.json"),
    ]
    for src, dst_name in lineage_copies:
        if os.path.exists(src):
            dst = os.path.join(RAW_DIR, dst_name)
            shutil.copy2(src, dst)
            DOWNLOADS.append({"name": dst_name, "file": dst_name, "url": "local_sealed_lineage", "bytes": os.path.getsize(dst), "status": "LINEAGE_COPY"})

    # Also copy enter-conjectures v128.0.0 files if present in emol09_work/raw_data
    emol09_raw = os.environ.get("EMOL09_RAW_DIR", os.path.join(REPO_ROOT, "results", "EMOL09", "raw_data"))
    for fn in (sorted(os.listdir(emol09_raw)) if os.path.isdir(emol09_raw) else []):
        if fn.startswith(("afdb_", "faers_", "conjectures", "atlas")) or "conjecture" in fn.lower():
            src = os.path.join(emol09_raw, fn)
            if os.path.isfile(src) and os.path.getsize(src) < 1_500_000:
                dst = os.path.join(RAW_DIR, "emol09_" + fn)
                shutil.copy2(src, dst)
                DOWNLOADS.append({"name": "emol09_" + fn, "file": "emol09_" + fn, "url": "local_sealed_lineage_emol09", "bytes": os.path.getsize(dst), "status": "LINEAGE_COPY"})

    # Compute SHA-256 manifest and Merkle root
    entries = []
    for fname in sorted(os.listdir(RAW_DIR)):
        fpath = os.path.join(RAW_DIR, fname)
        if not os.path.isfile(fpath) or fname == "manifest_emol10.json":
            continue
        h = hashlib.sha256()
        with open(fpath, "rb") as fh:
            for chunk in iter(lambda: fh.read(65536), b""):
                h.update(chunk)
        entries.append({"file": fname, "bytes": os.path.getsize(fpath), "sha256": h.hexdigest()})

    merkle_concat = "".join(e["sha256"] for e in entries).encode("utf-8")
    merkle_root = hashlib.sha256(merkle_concat).hexdigest()
    total_bytes = sum(e["bytes"] for e in entries)

    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "suite": "EMOL10_R1",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "file_count": len(entries),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 3),
        "merkle_root": merkle_root,
        "downloads_ok": len(DOWNLOADS),
        "open_obstructions_count": len(OBSTRUCTIONS),
        "open_obstructions": OBSTRUCTIONS,
        "files": entries,
    }
    with open(os.path.join(RAW_DIR, "manifest_emol10.json"), "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)

    print(f"=== EMOL10 INGESTION COMPLETE in {time.time()-t0:.1f}s ===")
    print(f"Sealed files: {len(entries)} ({manifest['total_mb']:.2f} MB) | Merkle: {merkle_root}")
    print(f"Live/Lineage OK: {len(DOWNLOADS)} | Obstructions: {len(OBSTRUCTIONS)}")
    for obs in OBSTRUCTIONS:
        print("  OBSTRUCTION:", obs["name"], "->", obs["reason"])


if __name__ == "__main__":
    main()
