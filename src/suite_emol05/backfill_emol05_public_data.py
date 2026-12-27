#!/usr/bin/env python3
"""
Targeted backfill for EMOL05 public data streams:
1. Track A ChEMBL covalent targets (EGFR, BTK, KRAS, JAK3, FGFR4) + hERG + ADRB2
2. CPIC gene-drug pairs & allele tables from cpicpgx/cpic-data GitHub repo
3. FDA DILIrank 2.0 Excel file from fda_dilirank_page.html
4. GtoPdb REST API (JSON) for GPCRs, ion channels, transporters & interactions
Updates cache/PUBLIC_DATA_MANIFEST.json with SHA-256 seals.
"""
import concurrent.futures
import hashlib
import json
import os
import re
import subprocess
from datetime import datetime, timezone

BASE_DIR = os.environ.get("EMOL05_WORK_DIR", str(Path(__file__).resolve().parents[2] / "results" / "EMOL05"))
CACHE_DIR = os.path.join(BASE_DIR, "cache")
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def curl_fetch(name, url, relpath, timeout=45, expect_json=False):
    out_path = os.path.join(CACHE_DIR, relpath)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    cmd = ["curl", "-fsSL", "--retry", "2", "--retry-delay", "1",
           "--max-time", str(timeout), "-A", UA, "-o", out_path, url]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 10)
        if r.returncode == 0 and os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            if expect_json:
                with open(out_path, "r", encoding="utf-8", errors="replace") as f:
                    json.load(f)
            return {
                "name": name, "relpath": relpath, "url": url, "status": "DOWNLOADED",
                "bytes": os.path.getsize(out_path), "sha256": sha256_file(out_path),
            }
        if os.path.exists(out_path):
            os.remove(out_path)
        return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING",
                "reason": f"CURL_RC_{r.returncode}:{(r.stderr or '').strip()[:100]}"}
    except Exception as exc:
        if os.path.exists(out_path):
            os.remove(out_path)
        return {"name": name, "relpath": relpath, "url": url, "status": "LIFTED_MISSING",
                "reason": f"EXC:{str(exc)[:100]}"}


def main():
    jobs = []
    # 1. Working ChEMBL query syntax for Track A covalent targets + hERG + ADRB2
    for sym, tid, subdir in [
        ("EGFR", "CHEMBL203", "track_a"), ("BTK", "CHEMBL5251", "track_a"),
        ("KRAS", "CHEMBL2189121", "track_a"), ("JAK3", "CHEMBL2148", "track_a"),
        ("FGFR4", "CHEMBL3973", "track_a"), ("ERBB2", "CHEMBL1824", "track_a"),
        ("hERG", "CHEMBL240", "track_b"), ("ADRB2", "CHEMBL210", "track_b"),
    ]:
        jobs.append((
            f"chembl_{subdir}_{sym}",
            f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&pchembl_value__isnull=false&limit=300",
            f"{subdir}/chembl_{sym}_all.json", 45, True,
        ))

    # 2. GtoPdb live REST API JSON endpoints
    jobs.append(("gtopdb_api_gpcr", "https://www.guidetopharmacology.org/services/targets?type=GPCR", "track_b/gtopdb_gpcr.json", 45, True))
    jobs.append(("gtopdb_api_vgic", "https://www.guidetopharmacology.org/services/targets?type=VGIC", "track_b/gtopdb_vgic.json", 45, True))
    jobs.append(("gtopdb_api_transporter", "https://www.guidetopharmacology.org/services/targets?type=Transporter", "track_b/gtopdb_transporter.json", 45, True))
    jobs.append(("gtopdb_api_ligands_approved", "https://www.guidetopharmacology.org/services/ligands?approved=true", "track_b/gtopdb_ligands_approved.json", 45, True))

    # 3. CPIC gene-drug pairs & guidelines from cpicpgx/cpic-data
    jobs.append(("cpic_gene_drug_pairs", "https://raw.githubusercontent.com/cpicpgx/cpic-data/master/data/cpic_gene-drug_pairs.xlsx", "track_f/cpic_gene_drug_pairs.xlsx", 45, False))
    jobs.append(("cpic_data_dir", "https://api.github.com/repos/cpicpgx/cpic-data/contents/data", "track_f/cpic_data_dir.json", 35, True))

    # 4. Parse exact FDA DILIrank 2.0 download URL from fda_dilirank_page.html
    dili_html = os.path.join(CACHE_DIR, "track_f/fda_dilirank_page.html")
    if os.path.exists(dili_html):
        txt = open(dili_html, "r", encoding="utf-8", errors="replace").read()
        # FDA uses /media/<id>/download?attachment
        m_list = re.findall(r'href="(/media/\d+/download[^"]*)"', txt, re.I)
        print("FDA media links found:", m_list[:5])
        for idx, m in enumerate(m_list[:2]):
            jobs.append((f"fda_dilirank_2_0_xlsx_{idx}", f"https://www.fda.gov{m}", f"track_f/fda_dilirank_2_0_{idx}.xlsx", 45, False))

    # 5. PubChem SMILES for 24 FAERS/DILI/PGx sentinel drugs
    dili_drugs = [
        "acetaminophen", "amoxicillin", "isoniazid", "valproic+acid", "diclofenac",
        "carbamazepine", "allopurinol", "abacavir", "clopidogrel", "warfarin",
        "simvastatin", "codeine", "tamoxifen", "azathioprine", "fluorouracil",
        "amiodarone", "haloperidol", "ibrutinib", "osimertinib", "sotorasib",
        "metformin", "lisinopril", "levothyroxine", "omeprazole",
        "troglitazone", "bromfenac", "nefazodone", "ketoconazole", "flutamide",
        "bosentan", "telithromycin", "pemoline", "ticlopidine", "chlorpromazine",
        "metoprolol", "atenolol", "furosemide", "gabapentin", "sitagliptin", "albuterol",
    ]
    for nm in dili_drugs:
        safe = nm.replace("+", "_")
        jobs.append((
            f"pubchem_dili_{safe}",
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{nm}/property/MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,CanonicalSMILES/JSON",
            f"track_f/pubchem_{safe}.json", 30, True,
        ))

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(curl_fetch, name, url, rel, to, ej) for (name, url, rel, to, ej) in jobs]
        for f in concurrent.futures.as_completed(futs):
            results.append(f.result())

    # Merge into PUBLIC_DATA_MANIFEST.json
    mp = os.path.join(CACHE_DIR, "PUBLIC_DATA_MANIFEST.json")
    manifest = json.load(open(mp))
    by_name = {r["name"]: r for r in manifest["files"]}
    for r in results:
        by_name[r["name"]] = r
    merged = sorted(by_name.values(), key=lambda x: x["name"])
    ok = [r for r in merged if r["status"] in ("DOWNLOADED", "CACHED")]
    miss = [r for r in merged if r["status"] == "LIFTED_MISSING"]
    total_bytes = sum(r.get("bytes", 0) for r in ok)
    manifest.update({
        "updated_utc": datetime.now(timezone.utc).isoformat(),
        "n_total_jobs": len(merged),
        "n_sealed_files": len(ok),
        "n_lifted_missing": len(miss),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 2),
        "files": merged,
    })
    with open(mp, "w") as f:
        json.dump(manifest, f, indent=2)
    n_new_ok = sum(1 for r in results if r["status"] == "DOWNLOADED")
    print(f"Backfill complete: {n_new_ok}/{len(results)} new files downloaded. "
          f"Total sealed: {len(ok)} ({manifest['total_mb']} MB), {len(miss)} LIFTED_MISSING.")
    for r in results:
        if r["status"] != "DOWNLOADED":
            print(f"  MISS {r['name']}: {r.get('reason','')[:80]}")


if __name__ == "__main__":
    main()
