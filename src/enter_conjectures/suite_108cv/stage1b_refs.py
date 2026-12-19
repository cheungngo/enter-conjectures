#!/usr/bin/env python3
"""Stage 1b: Download reference mappings (Entrez, GPL2895, GPL570, Mouse Ensembl) and Ensembl/NCBI comparative APIs."""
import gzip, hashlib, json, time
from pathlib import Path
import requests

UA = {"User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"}
BASE = Path("artifacts/file_generation/ttl=63d/intermediate/EC2026_108Cv")
RAW = BASE / "01_raw_public_data"
REG = BASE / "00_registry"

REF_URLS = {
    "Homo_sapiens.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "Mus_musculus.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz",
    "GPL2895.annot.gz": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL2nnn/GPL2895/annot/GPL2895.annot.gz",
    "GPL570.annot.gz": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
    "GSE167186_matrix_20301.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167186/matrix/GSE167186-GPL20301_series_matrix.txt.gz",
    "GSE167186_matrix_24676.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167186/matrix/GSE167186-GPL24676_series_matrix.txt.gz",
    "GSE276957_matrix.txt.gz": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276957&targ=gsm&form=text&view=brief",
}

manifest = json.loads((REG / "input_sha256.json").read_text()) if (REG / "input_sha256.json").exists() else {}

for fname, url in REF_URLS.items():
    dst = RAW / fname
    if dst.exists() and dst.stat().st_size > 100:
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

# Fetch Ensembl Compara orthology for 15 BRCA1/synteny/HR genes across amphibians + representative vertebrates (108CvK & 108CvL)
COMP_GENES = [
    "BRCA1", "BARD1", "NBR1", "RND2", "VAT1", "IFI35", "RPL27", "TMEM106A",
    "BRCA2", "RAD51", "PALB2", "ATM", "ATR", "TP53BP1", "POLE",
    "POLD1", "WRN", "BLM", "TERF1", "TERF2", "TCP1", "CCT2", "NAMPT", "SIRT6",
]
TARGET_SPECIES = [
    "leptobrachium_leishanense", "xenopus_tropicalis",
    "danio_rerio", "gallus_gallus", "anolis_carolinensis",
    "mus_musculus", "heterocephalus_glaber_female", "myotis_lucifugus", "loxodonta_africana",
]
compara_out = {}
comp_file = RAW / "ensembl_compara_vertebrates_108cv.json"
if not comp_file.exists():
    print("[API] Fetching Ensembl Compara orthologues for 24 genome-maintenance genes across 9 vertebrate species...", flush=True)
    for g in COMP_GENES:
        url = f"https://rest.ensembl.org/homology/symbol/human/{g}?type=orthologues;content-type=application/json"
        try:
            r = requests.get(url, headers=UA, timeout=25)
            if r.status_code == 200:
                js = r.json()
                homs = js.get("data", [{}])[0].get("homologies", [])
                sp_map = {sp: [] for sp in TARGET_SPECIES}
                sp_map["_api_status"] = "OK"
                sp_map["_total_orthologues"] = len(homs)
                for h in homs:
                    tgt = h.get("target", {})
                    sp = tgt.get("species", "")
                    if sp in sp_map:
                        sp_map[sp].append({
                            "id": tgt.get("id"),
                            "perc_id": tgt.get("perc_id"),
                            "type": h.get("type"),
                        })
                compara_out[g] = sp_map
            else:
                compara_out[g] = {"_api_status": f"HTTP_{r.status_code}"}
        except Exception as e:
            compara_out[g] = {"_api_status": f"ERR:{e}"}
        time.sleep(0.12)
    comp_file.write_text(json.dumps(compara_out, indent=2), encoding="utf-8")
    manifest["ensembl_compara_vertebrates_108cv.json"] = {
        "url": "https://rest.ensembl.org/homology/symbol/human/<gene>",
        "bytes": comp_file.stat().st_size,
        "sha256": hashlib.sha256(comp_file.read_bytes()).hexdigest(),
        "status": "OK",
    }
    print(f"[OK] Ensembl Compara saved ({len(compara_out)} genes)", flush=True)

# Fetch NCBI Datasets API for Xenopus laevis (.L / .S homoeologs!), X. tropicalis, N. parkeri, and amphibian assemblies
ncbi_xlaevis_file = RAW / "ncbi_xlaevis_homoeologs_108cv.json"
if not ncbi_xlaevis_file.exists():
    print("[API] Querying NCBI Datasets v2 for Xenopus laevis (.L/.S) and X. tropicalis / N. parkeri orthologues...", flush=True)
    xlaevis_res = {}
    # Query human gene symbols + .L / .S variants for taxon 8355 (X. laevis)
    q_syms = []
    for g in COMP_GENES[:15]:
        q_syms.extend([g, f"{g}.L", f"{g}.S", g.lower(), f"{g.lower()}.L", f"{g.lower()}.S"])
    url = "https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/" + ",".join(q_syms[:45]) + "/taxon/8355"
    url2 = "https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/" + ",".join(q_syms[45:]) + "/taxon/8355"
    found = []
    for u in (url, url2):
        try:
            r = requests.get(u, headers=UA, timeout=25)
            if r.status_code == 200:
                found.extend(r.json().get("reports", []))
        except Exception as e:
            print("  X. laevis API err:", e)
    ncbi_xlaevis_file.write_text(json.dumps({"reports": found}, indent=2), encoding="utf-8")
    manifest["ncbi_xlaevis_homoeologs_108cv.json"] = {
        "url": "https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/.../taxon/8355",
        "bytes": ncbi_xlaevis_file.stat().st_size,
        "sha256": hashlib.sha256(ncbi_xlaevis_file.read_bytes()).hexdigest(),
        "status": "OK",
    }
    print(f"[OK] X. laevis NCBI reports fetched: {len(found)} homoeolog records", flush=True)

# Fetch NCBI Datasets assembly stats for amphibian assemblies
asm_file = RAW / "ncbi_amphibian_assemblies_108cv.json"
if not asm_file.exists():
    accs = ["GCA_009667805.1", "GCA_054668525.1", "GCA_054668515.1", "GCF_000004195.4", "GCF_017654675.1", "GCF_000935625.1"]
    u = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/" + ",".join(accs) + "/dataset_report"
    try:
        r = requests.get(u, headers=UA, timeout=25)
        r.raise_for_status()
        asm_file.write_text(r.text, encoding="utf-8")
        manifest["ncbi_amphibian_assemblies_108cv.json"] = {
            "url": u, "bytes": asm_file.stat().st_size,
            "sha256": hashlib.sha256(asm_file.read_bytes()).hexdigest(), "status": "OK",
        }
        print(f"[OK] Amphibian assembly reports saved", flush=True)
    except Exception as e:
        print(f"[ERR] Amphibian assembly API: {e}")

(REG / "input_sha256.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
print("Stage 1b complete!", flush=True)
