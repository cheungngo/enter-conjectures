#!/usr/bin/env python3
"""
Fast vectorized streaming of ALL 485,577 CpGs from GSE80970_series_matrix.txt.gz (~25s total)
and donor-by-region microglial pseudobulk extraction from GSE264648_counts_microglia.rds.gz
(12,220 microglia nuclei across 17 donors / 3 cortical regions).
"""
import gzip
import io
import json
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import rds2py
from scipy import stats

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
WORK = Path(os.environ.get("EC2026_110B_WORK_DIR", str(Path(__file__).resolve().parents[3] / "results" / "110B")))
GEO_80970 = WORK / "public_cache" / "raw" / "GEO" / "GSE80970"
GEO_264648 = WORK / "public_cache" / "raw" / "GEO" / "GSE264648"


def fast_stream_gse80970():
    out_stats = GEO_80970 / "GSE80970_cpg_stats.tsv.gz"
    meta_path = GEO_80970 / "GSE80970_sample_meta.json"
    meta = json.load(open(meta_path))
    samples = meta["samples"]
    n_s = len(samples)

    braak = np.full(n_s, np.nan)
    ad = np.full(n_s, np.nan)
    reg = []
    for i, s in enumerate(samples):
        for k, v in s.items():
            if "braak" in k:
                m = re.search(r"(\d+)", v)
                if m:
                    braak[i] = float(m.group(1))
            elif "disease" in k or "status" in k:
                vl = v.lower()
                if "alzheimer" in vl or vl == "ad":
                    ad[i] = 1.0
                elif "control" in vl or vl == "c":
                    ad[i] = 0.0
            elif "tissue" in k or "region" in k:
                reg.append(v.lower())
        if len(reg) <= i:
            reg.append(s.get("title", "").lower())

    is_pfc = np.array([("prefrontal" in r or "pfc" in r) for r in reg])
    is_stg = np.array([("superior temporal" in r or "stg" in r) for r in reg])
    pfc_ad = (ad == 1.0) & is_pfc
    pfc_ct = (ad == 0.0) & is_pfc
    stg_ad = (ad == 1.0) & is_stg
    stg_ct = (ad == 0.0) & is_stg

    x_b = braak
    xc = x_b - x_b.mean()
    xss = float(np.dot(xc, xc))
    df_b = n_s - 2

    def flush_batch(cids, mat, fout):
        # mat: (B, n_s) float64
        # Replace any NaN with row mean for fast vectorized OLS/t-test (450K has <0.05% missing)
        rmean = np.nanmean(mat, axis=1, keepdims=True)
        nan_mask = ~np.isfinite(mat)
        if nan_mask.any():
            mat = np.where(nan_mask, rmean, mat)
        mb = rmean[:, 0]

        # Vectorized Braak OLS
        yc = mat - rmean
        slope = (yc @ xc) / xss
        resid = yc - np.outer(slope, xc)
        se = np.sqrt(np.sum(resid ** 2, axis=1) / df_b / xss)
        t_b = np.where(se > 1e-12, slope / se, 0.0)
        p_b = 2.0 * stats.t.sf(np.abs(t_b), df_b)

        # Vectorized Welch t-test for PFC and STG
        def welch(m1, m2):
            n1, n2 = m1.shape[1], m2.shape[1]
            mu1, mu2 = m1.mean(axis=1), m2.mean(axis=1)
            v1, v2 = m1.var(axis=1, ddof=1) / n1, m2.var(axis=1, ddof=1) / n2
            se_w = np.sqrt(v1 + v2)
            diff = mu1 - mu2
            t_w = np.where(se_w > 1e-12, diff / se_w, 0.0)
            df_w = np.where(se_w > 1e-12, (v1 + v2) ** 2 / ((v1 ** 2) / (n1 - 1) + (v2 ** 2) / (n2 - 1) + 1e-30), n1 + n2 - 2)
            p_w = 2.0 * stats.t.sf(np.abs(t_w), np.maximum(df_w, 2.0))
            return diff, p_w

        d_pfc, p_pfc = welch(mat[:, pfc_ad], mat[:, pfc_ct])
        d_stg, p_stg = welch(mat[:, stg_ad], mat[:, stg_ct])

        lines = [
            f"{cids[i]}\t{mb[i]:.5f}\t{slope[i]:.6f}\t{p_b[i]:.4e}\t{d_pfc[i]:.6f}\t{p_pfc[i]:.4e}\t{d_stg[i]:.6f}\t{p_stg[i]:.4e}\n"
            for i in range(len(cids))
        ]
        fout.writelines(lines)

    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE80nnn/GSE80970/matrix/GSE80970_series_matrix.txt.gz"
    print("[GSE80970-FAST] Streaming full 485K matrix in 5,000-CpG vectorized batches...")
    t0 = time.time()
    proc = subprocess.Popen(
        ["curl", "-sfL", "--max-time", "240", "-A", UA, url],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
    )
    in_tbl = False
    header_skipped = False
    cids, rows = [], []
    total = 0
    with gzip.GzipFile(fileobj=proc.stdout, mode="rb") as gzf, gzip.open(out_stats, "wt", encoding="utf-8") as fout:
        fout.write("cpg_id\tmean_beta\tbeta_braak_all\tp_braak_all\tdelta_ad_pfc\tp_ad_pfc\tdelta_ad_stg\tp_ad_stg\n")
        txt = io.TextIOWrapper(gzf, encoding="utf-8", errors="replace")
        try:
            for line in txt:
                if not in_tbl:
                    if line.startswith("!series_matrix_table_begin"):
                        in_tbl = True
                    continue
                if line.startswith("!series_matrix_table_end"):
                    break
                if not header_skipped:
                    header_skipped = True
                    continue
                parts = line.rstrip("\r\n").split("\t")
                cid = parts[0].strip('"')
                if not cid.startswith("cg") or len(parts) != n_s + 1:
                    continue
                try:
                    vals = [float(x) if x not in ("", "NA", "null", "NaN") else np.nan for x in parts[1:]]
                except ValueError:
                    continue
                cids.append(cid)
                rows.append(vals)
                if len(cids) >= 5000:
                    flush_batch(cids, np.asarray(rows, dtype=np.float64), fout)
                    total += len(cids)
                    cids, rows = [], []
                    if total % 100000 == 0:
                        print(f"  {total} CpGs ({time.time()-t0:.1f}s)...")
        except EOFError:
            pass
        if cids:
            flush_batch(cids, np.asarray(rows, dtype=np.float64), fout)
            total += len(cids)
    proc.wait()
    print(f"[GSE80970-FAST] Done! {total} CpGs -> {out_stats.name} ({out_stats.stat().st_size/1e6:.2f} MB) in {time.time()-t0:.1f}s")


def extract_gse264648_pseudobulk():
    out_pb = GEO_264648 / "GSE264648_microglia_pseudobulk_cpm.csv.gz"
    out_meta = GEO_264648 / "GSE264648_microglia_pseudobulk_meta.csv"
    if out_pb.exists() and out_meta.exists():
        print(f"[GSE264648] Cached pseudobulk: {out_pb.name}")
        return

    print("[GSE264648] Extracting donor-by-region microglial pseudobulk from RDS...")
    t0 = time.time()

    def read_rds_gz(path):
        with gzip.open(path, "rb") as f:
            raw = f.read()
        with tempfile.NamedTemporaryFile(suffix=".rds", delete=False) as tf:
            tf.write(raw)
            tp = tf.name
        try:
            return rds2py.read_rds(tp)
        finally:
            os.unlink(tp)

    meta_obj = read_rds_gz(GEO_264648 / "GSE264648_metadata_microglia.rds.gz")
    colnames = meta_obj["attributes"]["names"]["data"]
    cell_ids = meta_obj["attributes"]["row.names"]["data"]
    cols_dict = {}
    for colname, col_obj in zip(colnames, meta_obj["data"]):
        if colname in ("individual", "diagnosis", "braak", "age", "sex", "PMI", "RIN", "brain_region", "individual_brain_region", "pTau", "aBeta", "subclusters_manual"):
            d = col_obj["data"]
            attrs = col_obj.get("attributes", {})
            if "levels" in attrs:
                lvls = attrs["levels"]["data"]
                d = [lvls[int(v) - 1] if (v is not None and 1 <= int(v) <= len(lvls)) else "NA" for v in d]
            cols_dict[colname] = list(d)
    meta_df = pd.DataFrame(cols_dict, index=cell_ids)
    print(f"  Microglia metadata: {meta_df.shape}, donors={meta_df['individual'].nunique()}, groups={meta_df['individual_brain_region'].nunique()}")
    print(f"  Diagnosis counts: {meta_df['diagnosis'].value_counts().to_dict()}")

    cnt_obj = read_rds_gz(GEO_264648 / "GSE264648_counts_microglia.rds.gz")
    print("  Counts RDS class:", cnt_obj.get("class_name"), "attr keys:", list(cnt_obj.get("attributes", {}).keys()))
    attrs = cnt_obj["attributes"]
    # dgCMatrix: i (row indices), p (col pointers), x (values), Dim (nrow, ncol), Dimnames ([genes, cells])
    i_idx = np.asarray(attrs["i"]["data"], dtype=np.int32)
    p_ptr = np.asarray(attrs["p"]["data"], dtype=np.int64)
    x_val = np.asarray(attrs["x"]["data"], dtype=np.float64)
    dims = attrs["Dim"]["data"]
    genes = list(attrs["Dimnames"]["data"][0]["data"])
    cells = list(attrs["Dimnames"]["data"][1]["data"])
    print(f"  Sparse matrix: {dims[0]} genes x {dims[1]} cells, nnz={len(x_val)}")

    # Aggregate raw counts per individual_brain_region
    meta_aligned = meta_df.reindex(cells)
    groups = meta_aligned["individual_brain_region"].astype(str).values
    uniq_groups = sorted([g for g in np.unique(groups) if g != "nan"])
    g2idx = {g: k for k, g in enumerate(uniq_groups)}
    pb_counts = np.zeros((len(genes), len(uniq_groups)), dtype=np.float64)
    cell_counts = np.zeros(len(uniq_groups), dtype=np.int32)

    for c_idx in range(len(cells)):
        g = groups[c_idx]
        if g not in g2idx:
            continue
        gi = g2idx[g]
        cell_counts[gi] += 1
        start, end = p_ptr[c_idx], p_ptr[c_idx + 1]
        if end > start:
            np.add.at(pb_counts[:, gi], i_idx[start:end], x_val[start:end])

    # Normalize to log2(CPM + 1)
    lib_sizes = pb_counts.sum(axis=0, keepdims=True)
    cpm = pb_counts / np.maximum(lib_sizes, 1.0) * 1e6
    log2_cpm = np.log2(cpm + 1.0)

    pb_df = pd.DataFrame(log2_cpm, index=genes, columns=uniq_groups)
    # Keep genes expressed in >= 3 pseudobulks
    keep = (pb_counts > 0).sum(axis=1) >= 3
    pb_df = pb_df.loc[keep]
    pb_df.to_csv(out_pb, compression="gzip", float_format="%.4f")

    # Build pseudobulk metadata
    pb_meta_rows = []
    for g, nc, ls in zip(uniq_groups, cell_counts, lib_sizes[0]):
        sub = meta_aligned[meta_aligned["individual_brain_region"].astype(str) == g].iloc[0]
        pb_meta_rows.append({
            "group_id": g,
            "individual": sub["individual"],
            "diagnosis": sub["diagnosis"],
            "braak": sub["braak"],
            "age": sub["age"],
            "sex": sub["sex"],
            "brain_region": sub["brain_region"],
            "pTau": sub.get("pTau", ""),
            "aBeta": sub.get("aBeta", ""),
            "n_nuclei": int(nc),
            "total_umi": float(ls),
        })
    pd.DataFrame(pb_meta_rows).to_csv(out_meta, index=False)
    print(f"[GSE264648] Saved pseudobulk {pb_df.shape} -> {out_pb.name} ({out_pb.stat().st_size/1e6:.2f} MB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    fast_stream_gse80970()
    extract_gse264648_pseudobulk()
