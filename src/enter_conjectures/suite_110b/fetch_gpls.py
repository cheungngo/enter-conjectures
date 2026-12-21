import tempfile
#!/usr/bin/env python3
"""
Fetch probe-to-symbol mappings for all Suite 110B microarray GPL platforms
and CpG genomic coordinates for GPL13534 (Illumina 450K).
Uses GEO annot.gz / SOFT table streamed via curl -> compact JSON/TSV in api_cache/.
"""
import gzip
import json
import os
import re
import subprocess
from pathlib import Path

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
WORK = Path(os.environ.get("EC2026_110B_WORK_DIR", str(Path(__file__).resolve().parents[3] / "results" / "110B")))
API_DIR = WORK / "public_cache" / "api_cache"
API_DIR.mkdir(parents=True, exist_ok=True)

GPLS_EXPR = ["GPL570", "GPL8300", "GPL4133", "GPL6254", "GPL10379", "GPL6244", "GPL2700", "GPL16686"]


def gpl_prefix(gpl: str) -> str:
    num = gpl.replace("GPL", "")
    if len(num) <= 3:
        return "GPLnnn"
    return "GPL" + num[:-3] + "nnn"


def fetch_gpl_soft_table(gpl: str) -> Path | None:
    """Try GEO annot.gz first, then SOFT family.soft.gz, then acc.cgi view=data."""
    pfx = gpl_prefix(gpl)
    candidates = [
        (f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{pfx}/{gpl}/annot/{gpl}.annot.gz", str(Path(tempfile.gettempdir()) / f"{gpl}.annot.gz"), True),
        (f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{pfx}/{gpl}/soft/{gpl}_family.soft.gz", str(Path(tempfile.gettempdir()) / f"{gpl}.soft.gz"), True),
    ]
    for url, outp, is_gz in candidates:
        rc = subprocess.run(
            ["curl", "-sfL", "--max-time", "90", "-A", UA, url, "-o", outp],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        ).returncode
        if rc == 0 and os.path.exists(outp) and os.path.getsize(outp) > 5000:
            return Path(outp)
        if os.path.exists(outp):
            os.unlink(outp)
    return None


def extract_symbol_from_row(cols, sym_idx, assign_idx, desc_idx):
    if sym_idx is not None and sym_idx < len(cols):
        val = cols[sym_idx].strip().strip('"')
        if val and val not in ("---", "NA", "null", ""):
            # Take first symbol if '///' or ',' or ';'
            s = re.split(r"\s*///\s*|[,;\s]+", val)[0].strip()
            if s and re.match(r"^[A-Za-z0-9][A-Za-z0-9\-_.]*$", s):
                return s.upper()
    if assign_idx is not None and assign_idx < len(cols):
        val = cols[assign_idx].strip().strip('"')
        # Affymetrix gene_assignment: "NM_001 // SYMBOL // description // ..."
        if "//" in val:
            parts = [p.strip() for p in val.split("//")]
            if len(parts) >= 2 and parts[1] and parts[1] != "---":
                return parts[1].split()[0].upper()
    return ""


def parse_gpl_probe_map(gpl: str, fpath: Path) -> dict:
    pmap = {}
    in_tbl = False
    header = None
    id_idx = 0
    sym_idx = None
    assign_idx = None
    desc_idx = None
    try:
        with gzip.open(fpath, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("!platform_table_begin") or line.startswith("!Annotation_table_begin"):
                    in_tbl = True
                    header = None
                    continue
                if line.startswith("!platform_table_end") or line.startswith("!Annotation_table_end"):
                    break
                if not in_tbl:
                    continue
                cols = line.rstrip("\r\n").split("\t")
                if header is None:
                    header = [c.strip().strip('"').lower() for c in cols]
                    for i, c in enumerate(header):
                        if c in ("id", "id_ref"):
                            id_idx = i
                        if sym_idx is None and c in ("gene symbol", "gene_symbol", "symbol", "genesymbol", "ilmn_gene", "hgnc_symbol", "orf"):
                            sym_idx = i
                        if assign_idx is None and ("gene_assignment" in c or "mrna_assignment" in c):
                            assign_idx = i
                        if desc_idx is None and ("gene title" in c or "description" in c):
                            desc_idx = i
                    continue
                if len(cols) <= id_idx:
                    continue
                pid = cols[id_idx].strip().strip('"')
                if not pid:
                    continue
                sym = extract_symbol_from_row(cols, sym_idx, assign_idx, desc_idx)
                if sym:
                    pmap[pid] = sym
    except EOFError:
        pass
    return pmap


def fetch_gpl13534_450k():
    out_tsv = API_DIR / "GPL13534_450k_coords.tsv.gz"
    if out_tsv.exists() and out_tsv.stat().st_size > 100000:
        print(f"[GPL13534] Cached: {out_tsv.name}")
        return
    print("[GPL13534] Fetching 450K platform annotation...")
    fpath = fetch_gpl_soft_table("GPL13534")
    if not fpath:
        print("[GPL13534] FAILED to fetch")
        return
    n = 0
    in_tbl = False
    header = None
    idx = {}
    with gzip.open(fpath, "rt", encoding="utf-8", errors="replace") as fin, gzip.open(out_tsv, "wt", encoding="utf-8") as fout:
        fout.write("cpg_id\tchr\tmapinfo\tisland_rel\tgene\n")
        try:
            for line in fin:
                if line.startswith("!platform_table_begin") or line.startswith("!Annotation_table_begin"):
                    in_tbl = True
                    header = None
                    continue
                if line.startswith("!platform_table_end") or line.startswith("!Annotation_table_end"):
                    break
                if not in_tbl:
                    continue
                cols = line.rstrip("\r\n").split("\t")
                if header is None:
                    header = [c.strip().strip('"').lower() for c in cols]
                    for k, alts in [
                        ("id", ["id", "ilmnid"]),
                        ("chr", ["chr", "chromosome_36"]),
                        ("pos", ["mapinfo", "coordinate_36"]),
                        ("isl", ["relation_to_ucsc_cpg_island"]),
                        ("gene", ["ucsc_refgene_name"]),
                    ]:
                        for a in alts:
                            if a in header:
                                idx[k] = header.index(a)
                                break
                    continue
                if "id" not in idx or "chr" not in idx or "pos" not in idx:
                    continue
                if len(cols) <= max(idx["id"], idx["chr"], idx["pos"]):
                    continue
                cid = cols[idx["id"]].strip()
                chrom = cols[idx["chr"]].strip()
                pos = cols[idx["pos"]].strip()
                isl = cols[idx["isl"]].strip() if "isl" in idx and idx["isl"] < len(cols) else ""
                gene = cols[idx["gene"]].strip().split(";")[0] if "gene" in idx and idx["gene"] < len(cols) else ""
                if cid.startswith("cg") and chrom and pos.isdigit():
                    fout.write(f"{cid}\t{chrom}\t{pos}\t{isl}\t{gene}\n")
                    n += 1
        except EOFError:
            pass
    fpath.unlink(missing_ok=True)
    print(f"[GPL13534] Extracted {n} CpG coordinates -> {out_tsv.name} ({out_tsv.stat().st_size/1e6:.2f} MB)")


def main():
    out_json = API_DIR / "gpl_probe_maps_110b.json.gz"
    all_maps = {}
    if out_json.exists():
        with gzip.open(out_json, "rt", encoding="utf-8") as f:
            all_maps = json.load(f)

    for gpl in GPLS_EXPR:
        if gpl in all_maps and len(all_maps[gpl]) > 1000:
            print(f"[{gpl}] Cached ({len(all_maps[gpl])} probes)")
            continue
        fpath = fetch_gpl_soft_table(gpl)
        if not fpath:
            print(f"[{gpl}] FAILED to download")
            continue
        pmap = parse_gpl_probe_map(gpl, fpath)
        fpath.unlink(missing_ok=True)
        all_maps[gpl] = pmap
        print(f"[{gpl}] Mapped {len(pmap)} probes")

    with gzip.open(out_json, "wt", encoding="utf-8") as f:
        json.dump(all_maps, f, allow_nan=False)
    print(f"[DONE] Saved {out_json.name} ({out_json.stat().st_size/1e6:.2f} MB)")

    fetch_gpl13534_450k()


if __name__ == "__main__":
    main()
