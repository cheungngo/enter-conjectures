#!/usr/bin/env python3
"""
Suite 108G — Axis II: Human Germline Genetic Causality (Cis-MR & Wakefield Colocalization)
Studies: 108GvE, 108GvF, 108GvG
Governance: ENTER-SIS 4.2 | PUBLIC_DATA_ONLY=True | PALINDROME_EAF=[0.42, 0.58]
Pure-Python .tbi + HTTP Range BGZF slicer (IPv4 curl -4, zero giant downloads).
"""
from __future__ import annotations

import os

import gc
import gzip
import io
import json
import math
import re
import struct
import subprocess
import sys
import zlib
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.environ.get("ENTER_108G_ROOT", "."))
from core_108g import (
    CACHE, RES, UA_STRING, TARGETS_17_META,
    bh_fdr, curl_download, log_bot_miss, save_json, wakefield_coloc,
)

# ==============================================================================
# PURE-PYTHON TABIX (.tbi) + HTTP RANGE BGZF SLICER (RFC1952 / SAMTOOLS SPEC)
# ==============================================================================
def _reg2bins(beg: int, end: int) -> List[int]:
    """0-based [beg, end) to Tabix/BAI bin list."""
    end -= 1
    bins = [0]
    for k in range(1 + (beg >> 26), 1 + (end >> 26) + 1): bins.append(k)
    for k in range(9 + (beg >> 23), 9 + (end >> 23) + 1): bins.append(k)
    for k in range(73 + (beg >> 20), 73 + (end >> 20) + 1): bins.append(k)
    for k in range(585 + (beg >> 17), 585 + (end >> 17) + 1): bins.append(k)
    for k in range(4681 + (beg >> 14), 4681 + (end >> 14) + 1): bins.append(k)
    return bins

class PureTabixIndex:
    def __init__(self, tbi_path: Path):
        with gzip.open(tbi_path, "rb") as f:
            raw = f.read()
        pos = 0
        magic = raw[pos:pos+4]; pos += 4
        if magic != b"TBI\x01":
            raise ValueError(f"Not a TBI file: {magic}")
        n_ref, fmt, col_seq, col_beg, col_end, meta_char, skip, l_nm = struct.unpack_from("<8i", raw, pos)
        pos += 32
        names_raw = raw[pos:pos+l_nm]; pos += l_nm
        self.seq_names = [x.decode("utf-8") for x in names_raw.rstrip(b"\x00").split(b"\x00")]
        self.bins: Dict[str, Dict[int, List[Tuple[int, int]]]] = {}
        self.linear: Dict[str, List[int]] = {}
        for i in range(n_ref):
            sname = self.seq_names[i]
            n_bin, = struct.unpack_from("<i", raw, pos); pos += 4
            bdict = {}
            for _ in range(n_bin):
                b_id, n_chunk = struct.unpack_from("<Ii", raw, pos); pos += 8
                chunks = []
                for _ in range(n_chunk):
                    c_beg, c_end = struct.unpack_from("<QQ", raw, pos); pos += 16
                    chunks.append((c_beg, c_end))
                bdict[b_id] = chunks
            n_intv, = struct.unpack_from("<i", raw, pos); pos += 4
            lin = list(struct.unpack_from(f"<{n_intv}Q", raw, pos))
            pos += 8 * n_intv
            self.bins[sname] = bdict
            self.linear[sname] = lin

    def query_byte_ranges(self, chrom: str, beg_1based: int, end_1based: int) -> List[Tuple[int, int]]:
        cname = chrom if chrom in self.bins else (chrom.replace("chr", "") if chrom.replace("chr", "") in self.bins else f"chr{chrom}")
        if cname not in self.bins:
            return []
        beg0 = max(0, beg_1based - 1)
        end0 = max(beg0 + 1, end_1based)
        lin = self.linear[cname]
        min_off = lin[beg0 >> 14] if (beg0 >> 14) < len(lin) else 0
        bdict = self.bins[cname]
        chunks = []
        for b in _reg2bins(beg0, end0):
            for cb, ce in bdict.get(b, []):
                if ce > min_off:
                    chunks.append((cb, ce))
        if not chunks:
            return []
        chunks.sort()
        # Convert virtual offsets (coff = vo >> 16) to compressed file byte intervals and merge nearby
        intervals = []
        for cb, ce in chunks:
            b_start = cb >> 16
            b_end = (ce >> 16) + 65536  # include full final BGZF block
            if intervals and b_start <= intervals[-1][1] + 65536:
                intervals[-1] = (intervals[-1][0], max(intervals[-1][1], b_end))
            else:
                intervals.append((b_start, b_end))
        return intervals

def _decompress_bgzf_buffer(buf: bytes) -> str:
    """Decompress concatenated BGZF blocks from an arbitrary byte-range buffer."""
    out = []
    pos = 0
    n = len(buf)
    while pos + 18 <= n:
        if buf[pos] != 0x1f or buf[pos+1] != 0x8b or buf[pos+2] != 0x08:
            break
        flg = buf[pos+3]
        xlen = struct.unpack_from("<H", buf, pos+10)[0] if (flg & 4) else 0
        # Parse BC subfield for BSIZE
        bsize = None
        ep = pos + 12
        eend = ep + xlen
        while ep + 4 <= eend:
            si1, si2, slen = buf[ep], buf[ep+1], struct.unpack_from("<H", buf, ep+2)[0]
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", buf, ep+4)[0] + 1
                break
            ep += 4 + slen
        if bsize is None or pos + bsize > n:
            break
        cdata = buf[pos + 12 + xlen : pos + bsize - 8]
        try:
            out.append(zlib.decompress(cdata, -zlib.MAX_WBITS))
        except Exception:
            break
        pos += bsize
    return b"".join(out).decode("utf-8", errors="replace")

EQTL_COLS = [
    "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples",
    "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2", "molecular_trait_object_id",
    "gene_id", "median_tpm", "rsid"
]

def slice_eqtl_catalogue_gene(url_gz: str, tbi: PureTabixIndex, chrom: str, tss: int, ensg: str, window: int = 500_000) -> pd.DataFrame:
    beg, end = max(1, tss - window), tss + window
    ranges = tbi.query_byte_ranges(chrom, beg, end)
    if not ranges:
        return pd.DataFrame()
    rows = []
    for b0, b1 in ranges:
        # Cap individual range at 12 MB for safety
        if b1 - b0 > 12_000_000:
            b1 = b0 + 12_000_000
        cmd = ["curl", "-4", "-sL", "-A", UA_STRING, "--max-time", "30", "-r", f"{b0}-{b1}", url_gz]
        res = subprocess.run(cmd, capture_output=True)
        if res.returncode != 0 or len(res.stdout) < 28:
            continue
        txt = _decompress_bgzf_buffer(res.stdout)
        for line in txt.splitlines():
            if not line or line.startswith("molecular_trait_id"):
                continue
            if ensg not in line:
                continue
            parts = line.split("\t")
            if len(parts) >= 17:
                try:
                    pos_bp = int(parts[2])
                    if beg <= pos_bp <= end:
                        rows.append({
                            "gene_id": parts[16],
                            "chr": parts[1].replace("chr", ""),
                            "pos": pos_bp,
                            "ref": parts[3].upper(),
                            "alt": parts[4].upper(),
                            "maf": float(parts[7]) if parts[7] != "NA" else np.nan,
                            "pval": float(parts[8]),
                            "beta": float(parts[9]),
                            "se": float(parts[10]),
                            "rsid": parts[18] if len(parts) > 18 else "",
                        })
                except Exception:
                    continue
    return pd.DataFrame(rows)

# ==============================================================================
# GWAS WINDOW EXTRACTOR (STREAM/DOWNLOAD -> FILTER TO 25 LOCI -> DELETE RAW)
# ==============================================================================
def build_locus_windows(window: int = 500_000) -> Dict[str, List[Tuple[int, int, str]]]:
    wins: Dict[str, List[Tuple[int, int, str]]] = {}
    for g, m in TARGETS_17_META.items():
        c = str(m["chr"])
        wins.setdefault(c, []).append((max(1, m["tss"] - window), m["tss"] + window, g))
    return wins

def extract_gwas_windows(name: str, url: str, is_rsid_only: bool = False, target_rsids: Optional[set] = None) -> pd.DataFrame:
    out_csv = CACHE / f"gwas_windows_{name}.csv.gz"
    if out_csv.exists() and out_csv.stat().st_size > 100:
        return pd.read_csv(out_csv)
    raw_file = CACHE / f"raw_gwas_{name}.gz"
    print(f"  Downloading GWAS [{name}] -> filtering to 25 target loci...")
    curl_download(url, raw_file, timeout=300)
    wins = build_locus_windows(500_000)
    rows = []
    # Check magic bytes (gzip vs plain text)
    with open(raw_file, "rb") as fb:
        magic = fb.read(2)
    opener = gzip.open if magic == b"\x1f\x8b" else open
    with opener(raw_file, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().strip().split("\t")
        if len(hdr) < 4:
            hdr = re.split(r"\s+", hdr[0])
        hmap = {c.lower(): i for i, c in enumerate(hdr)}
        # Prefer hm_* columns in EBI harmonised files
        c_chr = hmap.get("hm_chrom", hmap.get("chromosome", hmap.get("chr", None)))
        c_pos = hmap.get("hm_pos", hmap.get("base_pair_location", hmap.get("pos", hmap.get("bp", None))))
        c_ea  = hmap.get("hm_effect_allele", hmap.get("effect_allele", hmap.get("a1", None)))
        c_oa  = hmap.get("hm_other_allele", hmap.get("other_allele", hmap.get("non_effect_allele", hmap.get("a2", None))))
        c_b   = hmap.get("hm_beta", hmap.get("beta", None))
        c_se  = hmap.get("standard_error", hmap.get("se", None))
        c_p   = hmap.get("p_value", hmap.get("p-value", hmap.get("pval", hmap.get("p", None))))
        c_rs  = hmap.get("hm_rsid", hmap.get("rsid", hmap.get("snp", hmap.get("variant_id", None))))
        c_eaf = hmap.get("hm_effect_allele_frequency", hmap.get("effect_allele_frequency", hmap.get("eaf", None)))

        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 5:
                parts = line.split()
            try:
                if is_rsid_only and target_rsids is not None and c_rs is not None:
                    rs = parts[c_rs]
                    if rs not in target_rsids:
                        continue
                    rows.append({
                        "rsid": rs,
                        "chr": parts[c_chr].replace("chr", "") if c_chr is not None else "",
                        "pos": int(float(parts[c_pos])) if (c_pos is not None and parts[c_pos] not in ("NA", "")) else -1,
                        "ea": parts[c_ea].upper() if c_ea is not None else "",
                        "oa": parts[c_oa].upper() if c_oa is not None else "",
                        "beta": float(parts[c_b]),
                        "se": float(parts[c_se]),
                        "pval": float(parts[c_p]),
                        "eaf": float(parts[c_eaf]) if (c_eaf is not None and parts[c_eaf] not in ("NA", "")) else np.nan,
                    })
                else:
                    if c_chr is None or c_pos is None:
                        continue
                    ch = parts[c_chr].replace("chr", "")
                    if ch not in wins:
                        continue
                    bp_s = parts[c_pos]
                    if bp_s in ("NA", ""):
                        continue
                    bp = int(float(bp_s))
                    matched = False
                    for w0, w1, _ in wins[ch]:
                        if w0 <= bp <= w1:
                            matched = True
                            break
                    if not matched:
                        continue
                    rows.append({
                        "rsid": parts[c_rs] if c_rs is not None else "",
                        "chr": ch, "pos": bp,
                        "ea": parts[c_ea].upper() if c_ea is not None else "",
                        "oa": parts[c_oa].upper() if c_oa is not None else "",
                        "beta": float(parts[c_b]),
                        "se": float(parts[c_se]),
                        "pval": float(parts[c_p]),
                        "eaf": float(parts[c_eaf]) if (c_eaf is not None and parts[c_eaf] not in ("NA", "")) else np.nan,
                    })
            except Exception:
                continue
    if raw_file.exists():
        raw_file.unlink()
    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False, compression="gzip")
    print(f"  GWAS [{name}]: extracted {len(df):,} locus variants")
    return df

# ==============================================================================
# HARMONIZE eQTL + GWAS & RUN CIS-MR + WAKEFIELD COLOC
# ==============================================================================
PALINDROMES = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

def harmonize_and_test(eqtl_df: pd.DataFrame, gwas_df: pd.DataFrame, match_by_rsid: bool = False) -> Dict[str, Any]:
    if eqtl_df.empty or gwas_df.empty:
        return {"n_overlap": 0}
    eqtl_df = eqtl_df.copy(); gwas_df = gwas_df.copy()
    eqtl_df["chr"] = eqtl_df["chr"].astype(str); gwas_df["chr"] = gwas_df["chr"].astype(str)
    if match_by_rsid:
        m = pd.merge(eqtl_df, gwas_df, on="rsid", suffixes=("_e", "_g"))
    else:
        eqtl_df["pos"] = pd.to_numeric(eqtl_df["pos"], errors="coerce"); gwas_df["pos"] = pd.to_numeric(gwas_df["pos"], errors="coerce")
        m = pd.merge(eqtl_df, gwas_df, on=["chr", "pos"], suffixes=("_e", "_g"))
    if m.empty:
        return {"n_overlap": 0}
    # Align alleles: eQTL effect allele is `alt`, ref is `ref`; GWAS effect allele is `ea`, other is `oa`
    aligned_bg = []
    keep = []
    for _, r in m.iterrows():
        ref, alt, ea, oa = r["ref"], r["alt"], r["ea"], r["oa"]
        eaf = r["eaf"] if np.isfinite(r["eaf"]) else r["maf"]
        if (ref, alt) in PALINDROMES and np.isfinite(eaf) and (0.42 <= eaf <= 0.58):
            keep.append(False); continue
        if alt == ea and ref == oa:
            aligned_bg.append(float(r["beta_g"])); keep.append(True)
        elif alt == oa and ref == ea:
            aligned_bg.append(-float(r["beta_g"])); keep.append(True)
        else:
            keep.append(False)
    m = m[keep].copy()
    if len(m) < 3:
        return {"n_overlap": int(len(m))}
    m["beta_g_aligned"] = aligned_bg
    m = m.dropna(subset=["beta_e", "se_e", "beta_g_aligned", "se_g", "pval_e"])
    m = m[(m["se_e"] > 0) & (m["se_g"] > 0)]
    if len(m) < 3:
        return {"n_overlap": int(len(m))}

    # Lead eQTL SNP Wald ratio MR (requiring F > 10, i.e., z^2 > 10)
    lead = m.loc[m["pval_e"].idxmin()]
    f_stat = float((lead["beta_e"] / lead["se_e"]) ** 2)
    mr_beta, mr_se, mr_p = np.nan, np.nan, np.nan
    if f_stat >= 10.0:
        mr_beta = float(lead["beta_g_aligned"] / lead["beta_e"])
        mr_se = float(abs(lead["se_g"] / lead["beta_e"]))
        z_mr = mr_beta / mr_se if mr_se > 0 else np.nan
        mr_p = float(2.0 * stats.norm.sf(abs(z_mr))) if np.isfinite(z_mr) else np.nan

    # Exact Wakefield ABF Colocalization at p12=1e-5 and p12=1e-6
    col5 = wakefield_coloc(m["beta_e"].values, m["se_e"].values, m["beta_g_aligned"].values, m["se_g"].values, p12=1e-5)
    col6 = wakefield_coloc(m["beta_e"].values, m["se_e"].values, m["beta_g_aligned"].values, m["se_g"].values, p12=1e-6)

    return {
        "n_overlap": int(len(m)),
        "lead_rsid": str(lead.get("rsid", lead.get("rsid_e", ""))),
        "lead_eqtl_p": float(lead["pval_e"]),
        "lead_f_stat": f_stat,
        "mr_wald_beta": mr_beta,
        "mr_wald_se": mr_se,
        "mr_wald_p": mr_p,
        "coloc_PP_H3_1e5": col5["PP.H3"],
        "coloc_PP_H4_1e5": col5["PP.H4"],
        "coloc_PP_H4_1e6": col6["PP.H4"],
    }

def run_axis2() -> Dict[str, Any]:
    print("\n=== Running Axis II: 108GvE (Cis-MR), 108GvF (Coloc), 108GvG (Immune Cell-Type MR/Coloc) ===")
    # 1. Fetch eQTL Catalogue tabix_ftp_paths.tsv to get exact Muscle/HeartLV/Blood/OneK1K/DICE URLs
    meta_path = CACHE / "eqtl_catalogue_tabix_paths.tsv"
    curl_download("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv", meta_path)
    em = pd.read_csv(meta_path, sep="\t")

    def find_qtd(study_id: str, tissue_pat: str, quant: str = "ge") -> Optional[Tuple[str, str]]:
        sub = em[(em["study_id"] == study_id) & (em["quant_method"] == quant)]
        hit = sub[sub["tissue_label"].astype(str).str.contains(tissue_pat, case=False, na=False) |
                  sub["sample_group"].astype(str).str.contains(tissue_pat, case=False, na=False)]
        if len(hit) == 0:
            return None
        r = hit.iloc[0]
        url = str(r["ftp_path"]).replace("ftp://", "http://")
        return str(r["dataset_id"]), url

    eqtl_sources = {
        "GTEx_Muscle_Skeletal": find_qtd("QTS000015", "muscle", "ge"),
        "GTEx_Heart_LV": find_qtd("QTS000015", "left ventricle", "ge"),
        "GTEx_Whole_Blood": ("QTD000356", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000356/QTD000356.all.tsv.gz"),
        "OneK1K_CD4_TEM": ("QTD000614", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000038/QTD000614/QTD000614.all.tsv.gz"),
        "DICE_CD4_Activated": ("QTD000484", "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000026/QTD000484/QTD000484.all.tsv.gz"),
    }
    print("  Resolved eQTL Catalogue sources:", {k: (v[0] if v else None) for k, v in eqtl_sources.items()})

    # 2. Slice cis-eQTL windows for all 25 targets across relevant tissues
    eqtl_cache: Dict[Tuple[str, str], pd.DataFrame] = {}
    all_rsids = set()
    immune_genes = {"PDCD1", "LAG3", "NFKB1", "TCF7", "CD28", "IL7R"}
    for tname, info in eqtl_sources.items():
        if info is None:
            continue
        qtd, url_gz = info
        tbi_path = CACHE / f"{qtd}.all.tsv.gz.tbi"
        try:
            curl_download(url_gz + ".tbi", tbi_path, timeout=90)
            tbi = PureTabixIndex(tbi_path)
        except Exception as e:
            print(f"  [WARN] TBI load failed for {tname} ({qtd}): {e}")
            log_bot_miss("108GvE", f"{tname}_{qtd}", str(e)[:120])
            continue

        genes_to_slice = sorted(immune_genes) if tname in ("OneK1K_CD4_TEM", "DICE_CD4_Activated") else sorted(TARGETS_17_META.keys())
        for g in genes_to_slice:
            gm = TARGETS_17_META[g]
            df_e = slice_eqtl_catalogue_gene(url_gz, tbi, gm["chr"], gm["tss"], gm["ensg"], window=500_000)
            eqtl_cache[(tname, g)] = df_e
            if not df_e.empty and "rsid" in df_e.columns:
                all_rsids.update(df_e["rsid"].dropna().unique().tolist())
        n_ok = sum(1 for g in genes_to_slice if not eqtl_cache.get((tname, g), pd.DataFrame()).empty)
        print(f"  Sliced {tname} ({qtd}): {n_ok}/{len(genes_to_slice)} genes non-empty")

    # 3. Extract 25-locus windows from open-access harmonised GRCh38 GWAS + Deelen 99th-pct Longevity
    gwas_urls = {
        "Frailty_GCST90020053": ("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90020001-GCST90021000/GCST90020053/harmonised/34431594-GCST90020053-EFO_0009885.h.tsv.gz", False),
        "LowGrip_GCST90007526": ("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90007001-GCST90008000/GCST90007526/harmonised/33510174-GCST90007526-EFO_0006941.h.tsv.gz", False),
        "ALM_GCST90000025":     ("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000025/harmonised/33097823-GCST90000025-EFO_0004980.h.tsv.gz", False),
        "HCM_GCST90435254":     ("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90435001-GCST90436000/GCST90435254/harmonised/GCST90435254.h.tsv.gz", False),
        "Longevity99_GCST008599": ("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008599/Results_99th_percentile.txt.gz", True),
    }
    gwas_data = {}
    for gname, (url, rsid_only) in gwas_urls.items():
        try:
            gwas_data[gname] = extract_gwas_windows(gname, url, is_rsid_only=rsid_only, target_rsids=all_rsids if rsid_only else None)
        except Exception as e:
            print(f"  [WARN] GWAS {gname} failed: {e}")
            log_bot_miss("108GvE", gname, str(e)[:120])
            gwas_data[gname] = pd.DataFrame()

    # 4. Compute 108GvE (17+ targets x Muscle/HeartLV/Blood x Frailty/LowGrip/ALM/Longevity)
    rows_e, rows_f, rows_g = [], [], []
    coloc_genes = {"LMNA", "LMNB1", "NUP93", "NUP153", "ATP5F1A", "ATP5F1B", "NDUFS1",
                   "SRL", "STIM1", "ORAI1", "ATP2A1", "ATP2A2", "JPH2", "CACNA1S"}
    for (tname, g), df_e in eqtl_cache.items():
        if df_e.empty:
            continue
        for gname, df_g in gwas_data.items():
            if df_g.empty:
                continue
            is_lon = (gname == "Longevity99_GCST008599")
            res = harmonize_and_test(df_e, df_g, match_by_rsid=is_lon)
            if res.get("n_overlap", 0) < 3:
                continue
            rec = {"tissue": tname, "gene": g, "axis": TARGETS_17_META[g]["axis"], "outcome": gname, **res}
            if tname in ("GTEx_Muscle_Skeletal", "GTEx_Heart_LV", "GTEx_Whole_Blood") and gname != "HCM_GCST90435254":
                rows_e.append(rec)
            if g in coloc_genes and tname in ("GTEx_Muscle_Skeletal", "GTEx_Heart_LV"):
                rows_f.append(rec)
            if g in immune_genes and tname in ("OneK1K_CD4_TEM", "DICE_CD4_Activated", "GTEx_Whole_Blood") and gname in ("Longevity99_GCST008599", "Frailty_GCST90020053"):
                rows_g.append(rec)

    # Save 108GvE
    df_e_out = pd.DataFrame(rows_e)
    if not df_e_out.empty:
        df_e_out["mr_fdr"] = bh_fdr(df_e_out["mr_wald_p"])
        df_e_out = df_e_out.sort_values("mr_wald_p")
        df_e_out.to_csv(RES / "108GvE_cisMR_17targets_ageing.csv", index=False)
    sE = {
        "study": "108GvE", "status": "LIVE_COMPLETE" if not df_e_out.empty else "PARTIAL",
        "total_tests": int(len(df_e_out)),
        "strong_instrument_tests_F_gt_10": int((df_e_out["lead_f_stat"] >= 10).sum()) if not df_e_out.empty else 0,
        "mr_nominal_p_lt_005": int((df_e_out["mr_wald_p"] < 0.05).sum()) if not df_e_out.empty else 0,
        "mr_fdr_lt_005": int((df_e_out["mr_fdr"] < 0.05).sum()) if not df_e_out.empty else 0,
        "top_mr_hits": df_e_out.head(12).to_dict(orient="records") if not df_e_out.empty else [],
    }
    save_json(sE, RES / "108GvE_summary.json")
    print(f"  108GvE DONE: {sE['total_tests']} tests, {sE['strong_instrument_tests_F_gt_10']} F>=10, {sE['mr_fdr_lt_005']} FDR<0.05")

    # Save 108GvF
    df_f_out = pd.DataFrame(rows_f)
    if not df_f_out.empty:
        df_f_out = df_f_out.sort_values("coloc_PP_H4_1e5", ascending=False)
        df_f_out.to_csv(RES / "108GvF_coloc_Lamina_OXPHOS_SOCE.csv", index=False)
    sF = {
        "study": "108GvF", "status": "LIVE_COMPLETE" if not df_f_out.empty else "PARTIAL",
        "total_loci_tested": int(len(df_f_out)),
        "coloc_PPH4_ge_080": int((df_f_out["coloc_PP_H4_1e5"] >= 0.80).sum()) if not df_f_out.empty else 0,
        "coloc_PPH4_ge_050": int((df_f_out["coloc_PP_H4_1e5"] >= 0.50).sum()) if not df_f_out.empty else 0,
        "bystander_PPH3_ge_050": int((df_f_out["coloc_PP_H3_1e5"] >= 0.50).sum()) if not df_f_out.empty else 0,
        "top_coloc": df_f_out.head(12).to_dict(orient="records") if not df_f_out.empty else [],
    }
    save_json(sF, RES / "108GvF_summary.json")
    print(f"  108GvF DONE: {sF['total_loci_tested']} locus-trait pairs, {sF['coloc_PPH4_ge_080']} PP.H4>=0.80, {sF['bystander_PPH3_ge_050']} PP.H3>=0.50")

    # Save 108GvG
    df_g_out = pd.DataFrame(rows_g)
    if not df_g_out.empty:
        df_g_out["mr_fdr"] = bh_fdr(df_g_out["mr_wald_p"])
        df_g_out = df_g_out.sort_values("mr_wald_p")
        df_g_out.to_csv(RES / "108GvG_immune_eQTL_MR_coloc.csv", index=False)
    sG = {
        "study": "108GvG", "status": "LIVE_COMPLETE" if not df_g_out.empty else "PARTIAL",
        "total_immune_tests": int(len(df_g_out)),
        "mr_nominal_p_lt_005": int((df_g_out["mr_wald_p"] < 0.05).sum()) if not df_g_out.empty else 0,
        "mr_fdr_lt_005": int((df_g_out["mr_fdr"] < 0.05).sum()) if not df_g_out.empty else 0,
        "top_immune_hits": df_g_out.head(12).to_dict(orient="records") if not df_g_out.empty else [],
    }
    save_json(sG, RES / "108GvG_summary.json")
    print(f"  108GvG DONE: {sG['total_immune_tests']} immune eQTL MR/coloc tests, {sG['mr_nominal_p_lt_005']} p<0.05, {sG['mr_fdr_lt_005']} FDR<0.05")
    return {"108GvE": sE, "108GvF": sF, "108GvG": sG}

if __name__ == "__main__":
    run_axis2()
