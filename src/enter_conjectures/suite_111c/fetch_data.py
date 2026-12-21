#!/usr/bin/env python3
"""Profile-1 Public Data Hydration for Programme EC-2026 — Study Suite 111C."""
import gzip
import hashlib
import json
import os
import subprocess
import time
import urllib.request
from pathlib import Path

WORK_DIR = Path(os.environ.get("SUITE_111C_WORK_DIR", str(Path(__file__).resolve().parents[3] / "results" / "111C")))
RAW = WORK_DIR / "public_cache" / "raw"
API = WORK_DIR / "public_cache" / "api_cache"
UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

DOWNLOADS = [
    ("GEO/GSE53890/GSE53890_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53890/matrix/GSE53890_series_matrix.txt.gz"),
    ("GEO/GSE93577/GSE93577_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE93nnn/GSE93577/matrix/GSE93577_series_matrix.txt.gz"),
    ("GEO/GSE93987/GSE93987_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE93nnn/GSE93987/matrix/GSE93987_series_matrix.txt.gz"),
    ("GEO/GSE87610/GSE87610_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87610/matrix/GSE87610_series_matrix.txt.gz"),
    ("GEO/GSE87194/GSE87194_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87194/matrix/GSE87194_series_matrix.txt.gz"),
    ("GEO/GSE87194/GSE87194_raw_counts.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87194/suppl/GSE87194_raw_counts.txt.gz"),
    ("GEO/GSE61380/GSE61380_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61380/matrix/GSE61380_series_matrix.txt.gz"),
    ("GEO/GSE61380/GSE61380_normalized_data.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE61nnn/GSE61380/suppl/GSE61380_normalized_data.txt.gz"),
    ("GEO/GSE74193/GSE74193_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE74nnn/GSE74193/matrix/GSE74193_series_matrix.txt.gz"),
    ("GEO/GSE254569/GSE254569_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254569/matrix/GSE254569_series_matrix.txt.gz"),
    ("GEO/GSE254293/GSE254293_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254293/matrix/GSE254293_series_matrix.txt.gz"),
]

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def curl_download(url: str, dest: Path, max_mb: int = 55) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100:
        return {"status": "cached", "bytes": dest.stat().st_size, "sha256": sha256_file(dest)}
    # Check Content-Length first via HEAD
    try:
        head = subprocess.run(
            ["curl", "-sIL", "--max-time", "20", "-A", UA, url],
            capture_output=True, text=True, check=False
        ).stdout
        cl = None
        for ln in head.splitlines():
            if ln.lower().startswith("content-length:"):
                try:
                    cl = int(ln.split(":", 1)[1].strip())
                except ValueError:
                    pass
        if cl is not None and cl > max_mb * 1024 * 1024:
            return {"status": "deferred_size", "bytes": cl, "url": url}
    except Exception:
        pass
    tmp = dest.with_suffix(dest.suffix + ".part")
    r = subprocess.run(
        ["curl", "-sfL", "--max-time", "120", "-A", UA, "-o", str(tmp), url],
        capture_output=True, text=True, check=False
    )
    if r.returncode != 0 or not tmp.exists() or tmp.stat().st_size < 100:
        if tmp.exists():
            tmp.unlink()
        return {"status": "failed", "returncode": r.returncode, "stderr": r.stderr[:200]}
    if dest.suffix == ".gz":
        chk = subprocess.run(["gzip", "-t", str(tmp)], capture_output=True, check=False)
        if chk.returncode != 0:
            tmp.unlink()
            return {"status": "corrupt_gz"}
    tmp.replace(dest)
    return {"status": "downloaded", "bytes": dest.stat().st_size, "sha256": sha256_file(dest)}

def fetch_open_targets_111c():
    out_path = API / "opentargets_111c_scz.json"
    existing = {}
    old_path = API / "opentargets_scz_targets.json"
    if old_path.exists():
        try:
            old_data = json.loads(old_path.read_text())
            if isinstance(old_data, dict):
                existing.update(old_data.get("genes", old_data))
        except Exception:
            pass
    if out_path.exists():
        try:
            existing.update(json.loads(out_path.read_text()).get("genes", {}))
        except Exception:
            pass

    genes_111c = [
        # Glutamate / plasticity / chloride / PV
        "SLC1A2", "SLC1A3", "GLUL", "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5",
        "GLS", "GLS2", "GLUD1", "GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "GRIA3",
        "CAMK2A", "CAMK2B", "CREB1", "BDNF", "NTRK2", "DLG4", "SHANK3", "HOMER1",
        "SLC12A5", "SLC12A2", "WNK1", "WNK3", "PVALB", "GAD1", "GAD2", "ERBB4",
        # Estrogen / Ca2+ / Mito / NAD / Polyamine / CCT / Oligo / DNA repair / Complement
        "ESR1", "ESR2", "GPER1", "ATP2A2", "ATP2A3", "RYR2", "ITPR1", "MCU", "MAPK3",
        "NAMPT", "NMNAT1", "NMNAT2", "CD38", "PARP1", "SARM1", "SIRT1", "SIRT3",
        "GCLC", "GCLM", "GSR", "GPX1", "IDH2", "NNT",
        "ODC1", "AMD1", "SAT1", "SMOX", "DHPS", "DOHH", "EIF5A",
        "TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8",
        "ABCA8", "ABCA1", "MBP", "PLP1", "MAG", "MOG", "SOX10", "PDGFRA", "OLIG2", "NR4A2",
        "POLG", "TFAM", "PNPT1", "SUPV3L1", "MRPL12", "MT-ND1", "NDUFS1", "ATP5MC3",
        "ATM", "ATR", "BRCA1", "XRCC1", "OGG1", "TERF1", "TERF2", "POT1",
        "C4A", "C1QA", "C3", "CLDN5", "CACNA1C", "DRD2", "FURIN", "SLC39A8", "SETD1A",
    ]
    gql_url = "https://api.platform.opentargets.org/api/v4/graphql"
    results = {}
    # Query search + disease association for EFO_0000692 (schizophrenia)
    q_search = """
    query($q: String!) {
      search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 3}) {
        hits { id name object { ... on Target { id approvedSymbol } } }
      }
    }
    """
    q_assoc = """
    query($ensg: String!) {
      target(ensemblId: $ensg) {
        id approvedSymbol biotype
        associatedDiseases(page: {index: 0, size: 150}) {
          rows {
            disease { id name }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    # Map any already-known ensembl IDs from GENCODE v39
    gencode_map = {}
    gc_path = RAW / "GENCODE" / "gencode_v39_genes.tsv.gz"
    if gc_path.exists():
        with gzip.open(gc_path, "rt", encoding="utf-8", errors="ignore") as f:
            hdr = f.readline().strip().split("\t")
            sym_idx = hdr.index("gene_name") if "gene_name" in hdr else (hdr.index("symbol") if "symbol" in hdr else 1)
            id_idx = hdr.index("gene_id") if "gene_id" in hdr else 0
            for ln in f:
                parts = ln.rstrip("\n").split("\t")
                if len(parts) > max(sym_idx, id_idx):
                    sym = parts[sym_idx]
                    gid = parts[id_idx].split(".")[0]
                    if sym in genes_111c and sym not in gencode_map:
                        gencode_map[sym] = gid

    for sym in genes_111c:
        ensg = gencode_map.get(sym)
        if not ensg:
            try:
                req = urllib.request.Request(
                    gql_url,
                    data=json.dumps({"query": q_search, "variables": {"q": sym}}).encode(),
                    headers={"Content-Type": "application/json", "User-Agent": UA},
                )
                with urllib.request.urlopen(req, timeout=15) as resp:
                    d = json.loads(resp.read().decode())
                for h in d.get("data", {}).get("search", {}).get("hits", []):
                    obj = h.get("object") or {}
                    if obj.get("approvedSymbol") == sym:
                        ensg = obj.get("id")
                        break
            except Exception:
                ensg = None
        if not ensg:
            results[sym] = {"ensembl_id": None, "status": "ensembl_unresolved",
                            "overall_score": None, "genetic_association": None,
                            "somatic_mutation": None, "known_drug": None, "literature": None}
            continue
        try:
            req = urllib.request.Request(
                gql_url,
                data=json.dumps({"query": q_assoc, "variables": {"ensg": ensg}}).encode(),
                headers={"Content-Type": "application/json", "User-Agent": UA},
            )
            with urllib.request.urlopen(req, timeout=20) as resp:
                d = json.loads(resp.read().decode())
            t = d.get("data", {}).get("target") or {}
            scz_row = None
            for row in (t.get("associatedDiseases") or {}).get("rows", []):
                dis = row.get("disease") or {}
                if dis.get("id") in ("MONDO_0005090", "EFO_0000692") or "schizophrenia" == (dis.get("name") or "").lower():
                    scz_row = row
                    break
            if scz_row is None:
                # Explicitly distinguish not-associated / absent from observed 0.0 (111C-AUDIT-14)
                results[sym] = {
                    "ensembl_id": ensg,
                    "status": "no_scz_association_in_top150",
                    "overall_score": None,
                    "genetic_association": None,
                    "known_drug": None,
                    "rna_expression": None,
                    "literature": None,
                }
            else:
                dt = {x["id"]: x["score"] for x in (scz_row.get("datatypeScores") or [])}
                results[sym] = {
                    "ensembl_id": ensg,
                    "status": "observed",
                    "disease_id": scz_row["disease"]["id"],
                    "overall_score": scz_row.get("score"),
                    "genetic_association": dt.get("genetic_association", None),
                    "known_drug": dt.get("known_drug", None),
                    "rna_expression": dt.get("rna_expression", None),
                    "literature": dt.get("literature", None),
                }
        except Exception as e:
            results[sym] = {"ensembl_id": ensg, "status": f"api_error:{type(e).__name__}",
                            "overall_score": None, "genetic_association": None}
        time.sleep(0.03)
    API.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps({"n_genes": len(results), "genes": results}, indent=2, allow_nan=False))
    obs = sum(1 for v in results.values() if v.get("status") == "observed")
    gen = sum(1 for v in results.values() if v.get("genetic_association") is not None)
    return {"total": len(results), "observed_scz": obs, "with_genetic_assoc": gen}

def fetch_figshare_metadata():
    out = {}
    for name, art_id in [("pgc3_bd_figshare_14102594", "14102594"), ("bryois_eqtl_figshare_7276971", "7276971")]:
        url = f"https://api.figshare.com/v2/articles/{art_id}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=20) as r:
                d = json.loads(r.read().decode())
            out[name] = {
                "id": art_id,
                "title": d.get("title"),
                "doi": d.get("doi"),
                "n_files": len(d.get("files", [])),
                "total_size_mb": round(sum(f.get("size", 0) for f in d.get("files", [])) / 1e6, 2),
                "files": [{"name": f.get("name"), "size_mb": round(f.get("size", 0) / 1e6, 2)} for f in d.get("files", [])[:15]],
            }
        except Exception as e:
            out[name] = {"id": art_id, "status": f"error:{e}"}
    (API / "figshare_111c_metadata.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    return out

if __name__ == "__main__":
    summary = {}
    for rel, url in DOWNLOADS:
        res = curl_download(url, RAW / rel, max_mb=55)
        summary[rel] = res
        print(f"[DL] {rel}: {res.get('status')} ({res.get('bytes', 0)/1e6:.2f} MB)")
    ot = fetch_open_targets_111c()
    print("[OT] Open Targets 111C:", ot)
    fs = fetch_figshare_metadata()
    print("[FS] Figshare metadata:", {k: (v.get("n_files"), v.get("total_size_mb")) for k, v in fs.items()})
    (API / "fetch_111c_summary.json").write_text(json.dumps({"downloads": summary, "open_targets": ot, "figshare": fs}, indent=2, allow_nan=False))
