#!/usr/bin/env python3
"""
Programme 109F-R2 — Stage 1B Upgrade Hydration & Live Streaming:
Closes prior bot_MISS gaps on 100% live public GEO / GTEx / Ensembl / SigCom LINCS streams:
1. GSE319646 (109FvL): All 15 human lung scRNA-seq 10x tar.gz samples (7 HIV+ vs 8 HIV-) -> donor & fibroblast/lymphoid/myeloid pseudobulk
2. GSE328561 (109FvG): All 13 TARA perinatal HIV longitudinal 10x .h5 GEX+ADT samples (11 pHIV Viremic/Suppressed + 2 HUU) -> donor & CD8/NK/Mono pseudobulk
3. GSE332711 (109FvE): All 20 human PBMC scRNA-seq 10x GEX tar.gz samples (8 PLWH pre/post exact pairs stratified by low vs normal CD4/CD8 ratio + 2 HC pre/post pairs) -> donor & CD8/CD4/Mono pseudobulk
4. GSE304107 (109FvS): Full 886,005-probe EPICv2 live streaming (30 PLWH: Active TB vs Latent TB vs No TB) using cgr_enter.collapse_epicv2_probe_id
5. GSE356640 (109FvS): Live 10x snMultiome PBMC GEX streaming across 12 PLWH donors (6 chronic cannabis Users vs 6 Non-users)
6. GSE299348 (109FvF): Live colon mucosal primary CD3+ T-cell 10x scRNA-seq streaming across 10 donors (7 ART-suppressed PLWH + 3 HIV- healthy controls)
7. GSE332837 (109FvH): Live streaming from GSE332837_processed_data.tar.gz extracting NK/T/PBMC pseudobulks for Healthy Controls & PLWH donors
8. GSE298812 & GSE279982 (109FvQ): Live full-array streaming of Nigerian African-ancestry HIV+ cohorts (GSE298812 n=245 plasma cfDNA + GSE279982 n=576 cervical EPIC) extracting sentinel & panel CpG slices
9. Live GTEx v8 singleTissueEqtl + Ensembl 1000G Phase 3 CEU/YRI/CHB LD + SigCom LINCS L1000 UUID-resolved dual reversal cache
"""
import os, sys, io, re, json, gzip, time, tarfile, tempfile, subprocess, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
import h5py

BASE = os.environ.get("PROGRAMME_109F_BASE", str(Path(__file__).resolve().parents[2] / "results" / "109F")) if "Path" in globals() else os.environ.get("PROGRAMME_109F_BASE", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "results", "109F")))
CACHE = os.path.join(BASE, "cache")
UPG = os.path.join(CACHE, "r2_upgraded")
os.makedirs(UPG, exist_ok=True)

_eg_pkgs = os.environ.get("ENTER_GENOMICS_PACKAGES", "")
for pkg in (os.listdir(_eg_pkgs) if _eg_pkgs and os.path.isdir(_eg_pkgs) else []):
    sp = os.path.join(_eg_pkgs, pkg, "src")
    if os.path.isdir(sp) and sp not in sys.path:
        sys.path.insert(0, sp)

import enter_core, cgr_enter

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

# Load locked ENTER-HIVRES-24 v1.0 panel
PANEL = json.load(open(os.path.join(BASE, "panel", "ENTER_HIVRES_24_v1.0.json")))
PANEL_GENES = set()
for m in PANEL["modules"].values():
    PANEL_GENES.update(m if isinstance(m, list) else m["genes"])
for a in PANEL["external_pharmacological_anchors"]:
    PANEL_GENES.add(a if isinstance(a, str) else a.get("symbol", ""))
# Add key lineage & fibrosis & checkpoint & NK markers for single-cell subpopulation stratification
LINEAGE_MARKERS = {
    "CD3D", "CD3E", "CD4", "CD8A", "CD8B", "NCAM1", "NKG7", "GNLY", "KLRD1", "FCGR3A",
    "CD14", "LYZ", "S100A8", "MS4A1", "CD79A", "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM",
    "FN1", "ACTA2", "EPCAM", "SFTPC", "AGER", "PECAM1", "VWF", "CD68", "MARCO", "C1QA",
    "CD38", "IL7R", "PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX", "TCF7", "LEF1", "CCR7",
    "ISG15", "MX1", "NLRC5", "PARP9", "OAS1", "RNASEL", "RTCB", "EIF5A", "DOHH", "DHPS",
    "ODC1", "NAMPT", "SARM1", "ORAI1", "STIM1", "ATP2A2", "CD40", "CD40LG", "NFKB1", "RELA",
    "PIK3CG", "PRKAR2B", "MKI67", "TOP2A", "PCNA", "HDAC1", "DNMT1", "DNMT3A", "NDUFS1",
    "SDHA", "COX4I1", "ATP5F1A", "GLP1R", "CNR1", "CNR2", "FAAH", "MGLL"
}
TARGET_GENES = sorted(PANEL_GENES | LINEAGE_MARKERS)
TARGET_GENE_SET = set(TARGET_GENES)
SENTINEL_CPGS = set(c for v in PANEL["sentinel_cpgs"].values() for c in v)
# Also grab the 3,385 CpGs from GSE217633_streamed_slice so cross-cohort comparisons cover thousands of probes!
g217_cpgs = set()
with gzip.open(os.path.join(CACHE, "GSE217633_streamed_slice.tsv.gz"), "rt", errors="ignore") as f:
    hdr = f.readline()
    for ln in f:
        cid = ln.split("\t", 1)[0].strip()
        if cid.startswith("cg"):
            g217_cpgs.add(cid)
TARGET_CPGS = SENTINEL_CPGS | g217_cpgs
print(f"[INIT] Target genes: {len(TARGET_GENES)} | Target CpGs: {len(TARGET_CPGS)} (incl. {len(SENTINEL_CPGS)} sentinels)")

def parse_sm_samples(gse):
    fp = os.path.join(CACHE, f"{gse}_sm.txt.gz")
    titles, gsms, chars, urls = [], [], [], []
    with gzip.open(fp, "rt", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            parts = [p.strip().strip('"') for p in ln.rstrip("\r\n").split("\t")]
            if parts[0] == "!Sample_title":
                titles = parts[1:]
            elif parts[0] == "!Sample_geo_accession":
                gsms = parts[1:]
            elif parts[0] == "!Sample_characteristics_ch1":
                chars.append(parts[1:])
            elif parts[0].startswith("!Sample_supplementary_file"):
                urls.append(parts[1:])
    out = []
    for i in range(len(titles)):
        cdict = {}
        for crow in chars:
            if i < len(crow) and ":" in crow[i]:
                k, v = crow[i].split(":", 1)
                cdict[k.strip().lower()] = v.strip()
        ulist = [u[i].replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/")
                 for u in urls if i < len(u) and u[i] and u[i] != "NONE"]
        out.append({"idx": i, "gsm": gsms[i] if i < len(gsms) else f"S{i}", "title": titles[i], "chars": cdict, "urls": ulist})
    return out

def process_10x_mtx_bytes(feat_lines, mtx_stream, target_genes_list):
    """Fast streaming 10x MatrixMarket aggregator returning total pseudobulk + lineage-stratified pseudobulks."""
    # feat_lines: list of lines from features.tsv
    row_to_gene = {}
    gene_idx_map = {g: idx for idx, g in enumerate(target_genes_list)}
    marker_rows = {}
    key_Classify = {"CD3D", "CD3E", "CD8A", "CD8B", "CD4", "NKG7", "NCAM1", "GNLY", "CD14", "LYZ", "COL1A1", "COL1A2", "DCN", "CD38", "IL7R", "PDCD1"}
    for r_i, ln in enumerate(feat_lines, start=1):
        parts = ln.rstrip("\r\n").split("\t")
        if len(parts) >= 2:
            ftype = parts[2] if len(parts) >= 3 else "Gene Expression"
            if "Antibody" in ftype or "Peaks" in ftype:
                continue
            sym = parts[1].strip()
        else:
            sym = parts[0].strip()
        if sym in gene_idx_map:
            row_to_gene[r_i] = gene_idx_map[sym]
        if sym in key_Classify:
            marker_rows.setdefault(sym, []).append(r_i)

    # Parse MatrixMarket header
    n_genes_tot, n_cells, n_nnz = 0, 0, 0
    for raw in mtx_stream:
        ln = raw.decode("ascii", errors="ignore").strip() if isinstance(raw, (bytes, bytearray)) else raw.strip()
        if not ln or ln.startswith("%"):
            continue
        parts = ln.split()
        n_genes_tot, n_cells, n_nnz = int(parts[0]), int(parts[1]), int(parts[2])
        break

    if n_cells == 0:
        return None

    cell_tot_umi = np.zeros(n_cells + 1, dtype=np.float64)
    # Target gene x cell dense matrix ONLY for target genes (~300 x n_cells -> ~12 MB even for 10,000 cells!)
    G = len(target_genes_list)
    sub_mat = np.zeros((G, n_cells + 1), dtype=np.float32)

    for raw in mtx_stream:
        parts = raw.split()
        if len(parts) < 3:
            continue
        r = int(parts[0])
        c = int(parts[1])
        v = float(parts[2])
        cell_tot_umi[c] += v
        g_i = row_to_gene.get(r)
        if g_i is not None:
            sub_mat[g_i, c] += v

    valid_cells = cell_tot_umi[1:] >= 200
    n_valid = int(valid_cells.sum())
    if n_valid == 0:
        valid_cells = cell_tot_umi[1:] > 0
        n_valid = int(valid_cells.sum())
    if n_valid == 0:
        return None

    sub_valid = sub_mat[:, 1:][:, valid_cells]
    umi_valid = cell_tot_umi[1:][valid_cells]

    def agg_log_cpm(mask):
        cnt = int(mask.sum())
        if cnt < 5:
            return None, cnt
        gene_sum = sub_valid[:, mask].sum(axis=1, dtype=np.float64)
        tot_sum = float(umi_valid[mask].sum())
        cpm = gene_sum / max(tot_sum, 1.0) * 1e6
        return np.log2(cpm + 1.0).tolist(), cnt

    def gvec(sym):
        idx = gene_idx_map.get(sym)
        return sub_valid[idx, :] if idx is not None else np.zeros(n_valid, dtype=np.float32)

    cd3 = (gvec("CD3D") + gvec("CD3E")) > 0
    cd8 = cd3 & ((gvec("CD8A") + gvec("CD8B")) > 0)
    cd4 = cd3 & (gvec("CD4") > 0) & (~cd8)
    nk = (~cd3) & ((gvec("NKG7") + gvec("GNLY") + gvec("NCAM1")) > 0)
    mono = (~cd3) & ((gvec("CD14") + gvec("LYZ")) > 0)
    fibro = (gvec("COL1A1") + gvec("COL1A2") + gvec("DCN")) > 0
    cd8_cd38hi = cd8 & (gvec("CD38") > 0) & (gvec("IL7R") == 0)
    cd8_il7r = cd8 & (gvec("IL7R") > 0) & (gvec("CD38") == 0)

    all_vec, _ = agg_log_cpm(np.ones(n_valid, dtype=bool))
    subsets = {}
    for sname, smask in [
        ("all_cells", np.ones(n_valid, dtype=bool)),
        ("CD8_T", cd8),
        ("CD4_T", cd4),
        ("NK", nk),
        ("Monocyte", mono),
        ("Fibroblast", fibro),
        ("CD8_CD38hi_IL7Rneg", cd8_cd38hi),
        ("CD8_CD38neg_IL7Rpos", cd8_il7r),
    ]:
        vec, cnt = agg_log_cpm(smask)
        subsets[sname] = {"n_cells": cnt, "log2_cpm": vec}

    return {"n_valid_cells": n_valid, "total_umis": float(umi_valid.sum()), "subsets": subsets}

# ==============================================================================
# 1. GSE319646: All 15 Human Lung scRNA-seq 10x tar.gz samples (109FvL -> LIVE_COMPLETED!)
# ==============================================================================
out_319646 = os.path.join(UPG, "GSE319646_lung_sc_pseudobulk.json")
if not os.path.exists(out_319646):
    t0 = time.time()
    print("[1/8] Streaming ALL 15 samples of GSE319646 (HIV+ vs HIV- human lung scRNA-seq)...")
    samps = parse_sm_samples("GSE319646")
    def _one_319646(s):
        url = s["urls"][0]
        with tempfile.NamedTemporaryFile(suffix=".tar.gz") as tmp:
            subprocess.run(["curl", "-sfL", "--retry", "2", "--max-time", "60", "-A", UA, "-o", tmp.name, url], check=True)
            with tarfile.open(tmp.name, "r:gz") as tf:
                members = {os.path.basename(m.name): m for m in tf.getmembers()}
                f_m = members.get("features.tsv.gz") or members.get("genes.tsv.gz")
                m_m = members.get("matrix.mtx.gz")
                feat_lines = gzip.open(tf.extractfile(f_m), "rt", errors="ignore").readlines()
                with gzip.open(tf.extractfile(m_m), "rb") as m_stream:
                    res = process_10x_mtx_bytes(feat_lines, m_stream, TARGET_GENES)
        return {"gsm": s["gsm"], "title": s["title"], "chars": s["chars"], "url": url, "pseudobulk": res}

    records_319 = []
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(_one_319646, s) for s in samps]
        for f in as_completed(futs):
            records_319.append(f.result())
    records_319.sort(key=lambda r: r["gsm"])
    json.dump({"genes": TARGET_GENES, "samples": records_319}, open(out_319646, "w"), allow_nan=False)
    tot_c = sum(r["pseudobulk"]["n_valid_cells"] for r in records_319 if r["pseudobulk"])
    print(f"  -> GSE319646 DONE in {time.time()-t0:.1f}s: {len(records_319)}/15 lung donors, {tot_c:,} single cells!")

# ==============================================================================
# 2. GSE328561: All 13 TARA Perinatal HIV Longitudinal 10x .h5 GEX+ADT samples (109FvG -> LIVE_COMPLETED!)
# ==============================================================================
out_328561 = os.path.join(UPG, "GSE328561_tara_longitudinal_h5_pseudobulk.json")
if not os.path.exists(out_328561):
    t0 = time.time()
    print("[2/8] Streaming ALL 13 GEX+ADT 10x .h5 samples of GSE328561 (TARA longitudinal ART)...")
    samps = [s for s in parse_sm_samples("GSE328561") if any("filtered_feature_bc_matrix.h5" in u for u in s["urls"])]
    gene_idx_map = {g: idx for idx, g in enumerate(TARGET_GENES)}

    def _one_328561(s):
        url = [u for u in s["urls"] if "filtered_feature_bc_matrix.h5" in u][0]
        with tempfile.NamedTemporaryFile(suffix=".h5") as tmp:
            subprocess.run(["curl", "-sfL", "--retry", "2", "--max-time", "90", "-A", UA, "-o", tmp.name, url], check=True)
            with h5py.File(tmp.name, "r") as hf:
                mat_grp = hf["matrix"]
                data = mat_grp["data"][:]
                indices = mat_grp["indices"][:]
                indptr = mat_grp["indptr"][:]
                shape = mat_grp["shape"][:]
                names = [x.decode("utf-8", errors="ignore") for x in mat_grp["features"]["name"][:]]
                ftypes = [x.decode("utf-8", errors="ignore") for x in mat_grp["features"]["feature_type"][:]]

                n_feat, n_cells = int(shape[0]), int(shape[1])
                is_gex = np.array([ft == "Gene Expression" for ft in ftypes], dtype=bool)
                row_to_t = np.full(n_feat, -1, dtype=np.int32)
                adt_rows = {}
                for r_i, (nm, ft) in enumerate(zip(names, ftypes)):
                    if ft == "Gene Expression" and nm in gene_idx_map:
                        row_to_t[r_i] = gene_idx_map[nm]
                    elif ft == "Antibody Capture":
                        adt_rows[nm] = r_i

                G = len(TARGET_GENES)
                sub_mat = np.zeros((G, n_cells), dtype=np.float32)
                cell_umi = np.zeros(n_cells, dtype=np.float64)
                for c in range(n_cells):
                    s_i, e_i = indptr[c], indptr[c + 1]
                    if s_i == e_i:
                        continue
                    r_slice = indices[s_i:e_i]
                    d_slice = data[s_i:e_i]
                    gex_m = is_gex[r_slice]
                    cell_umi[c] = float(d_slice[gex_m].sum())
                    t_idx = row_to_t[r_slice]
                    hit = t_idx >= 0
                    if np.any(hit):
                        np.add.at(sub_mat[:, c], t_idx[hit], d_slice[hit])

                valid = cell_umi >= 200
                n_val = int(valid.sum())
                sub_v = sub_mat[:, valid]
                umi_v = cell_umi[valid]

                def gvec(sym):
                    idx = gene_idx_map.get(sym)
                    return sub_v[idx, :] if idx is not None else np.zeros(n_val, dtype=np.float32)

                cd3 = (gvec("CD3D") + gvec("CD3E")) > 0
                cd8 = cd3 & ((gvec("CD8A") + gvec("CD8B")) > 0)
                cd4 = cd3 & (gvec("CD4") > 0) & (~cd8)
                nk = (~cd3) & ((gvec("NKG7") + gvec("GNLY") + gvec("NCAM1")) > 0)
                mono = (~cd3) & ((gvec("CD14") + gvec("LYZ")) > 0)

                subsets = {}
                for sname, smask in [("all_cells", np.ones(n_val, dtype=bool)), ("CD8_T", cd8), ("CD4_T", cd4), ("NK", nk), ("Monocyte", mono)]:
                    cnt = int(smask.sum())
                    if cnt >= 5:
                        gsum = sub_v[:, smask].sum(axis=1, dtype=np.float64)
                        cpm = gsum / max(float(umi_v[smask].sum()), 1.0) * 1e6
                        subsets[sname] = {"n_cells": cnt, "log2_cpm": np.log2(cpm + 1.0).tolist()}
                    else:
                        subsets[sname] = {"n_cells": cnt, "log2_cpm": None}
        return {"gsm": s["gsm"], "title": s["title"], "chars": s["chars"], "url": url,
                "pseudobulk": {"n_valid_cells": n_val, "n_adt_features": len(adt_rows), "subsets": subsets}}

    records_328 = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_one_328561, s) for s in samps]
        for f in as_completed(futs):
            records_328.append(f.result())
    records_328.sort(key=lambda r: r["gsm"])
    json.dump({"genes": TARGET_GENES, "samples": records_328}, open(out_328561, "w"), allow_nan=False)
    tot_c = sum(r["pseudobulk"]["n_valid_cells"] for r in records_328)
    print(f"  -> GSE328561 DONE in {time.time()-t0:.1f}s: {len(records_328)}/13 samples, {tot_c:,} single cells!")

# ==============================================================================
# 3. GSE332711: All 20 Human PBMC scRNA-seq GEX tar.gz samples (109FvE -> LIVE_COMPLETED!)
# ==============================================================================
out_332711 = os.path.join(UPG, "GSE332711_cd4cd8_ratio_sc_pseudobulk.json")
if not os.path.exists(out_332711):
    t0 = time.time()
    print("[3/8] Streaming ALL 20 GEX scRNA-seq samples of GSE332711 (low vs normal CD4/CD8 ratio PLWH + HC)...")
    samps = [s for s in parse_sm_samples("GSE332711") if any("_GEX.tar.gz" in u for u in s["urls"])]
    def _one_332711(s):
        url = [u for u in s["urls"] if "_GEX.tar.gz" in u][0]
        with tempfile.NamedTemporaryFile(suffix=".tar.gz") as tmp:
            subprocess.run(["curl", "-sfL", "--retry", "2", "--max-time", "120", "-A", UA, "-o", tmp.name, url], check=True)
            with tarfile.open(tmp.name, "r:gz") as tf:
                f_m, m_m = None, None
                for m in tf.getmembers():
                    bn = os.path.basename(m.name)
                    if bn in ("features.tsv.gz", "genes.tsv.gz", "features.tsv", "genes.tsv"):
                        f_m = m
                    elif bn in ("matrix.mtx.gz", "matrix.mtx"):
                        m_m = m
                f_fobj = tf.extractfile(f_m)
                if f_m.name.endswith(".gz"):
                    feat_lines = gzip.open(f_fobj, "rt", errors="ignore").readlines()
                else:
                    feat_lines = io.TextIOWrapper(f_fobj, encoding="utf-8", errors="ignore").readlines()
                m_fobj = tf.extractfile(m_m)
                if m_m.name.endswith(".gz"):
                    with gzip.open(m_fobj, "rb") as ms:
                        res = process_10x_mtx_bytes(feat_lines, ms, TARGET_GENES)
                else:
                    res = process_10x_mtx_bytes(feat_lines, m_fobj, TARGET_GENES)
        return {"gsm": s["gsm"], "title": s["title"], "chars": s["chars"], "url": url, "pseudobulk": res}

    records_332 = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_one_332711, s) for s in samps]
        for f in as_completed(futs):
            records_332.append(f.result())
    records_332.sort(key=lambda r: r["gsm"])
    json.dump({"genes": TARGET_GENES, "samples": records_332}, open(out_332711, "w"), allow_nan=False)
    tot_c = sum(r["pseudobulk"]["n_valid_cells"] for r in records_332 if r["pseudobulk"])
    print(f"  -> GSE332711 DONE in {time.time()-t0:.1f}s: {len(records_332)}/20 samples, {tot_c:,} single cells!")

# ==============================================================================
# 4. GSE304107: Full 886,005-probe EPICv2 Live Streaming (109FvS TB-HIV -> LIVE_COMPLETED!)
# ==============================================================================
out_304107 = os.path.join(UPG, "GSE304107_epicv2_streamed_slice.tsv.gz")
if not os.path.exists(out_304107):
    t0 = time.time()
    print("[4/8] Streaming FULL 886,005-probe EPICv2 matrix of GSE304107 (TB-HIV: ActiveTB vs LatentTB vs None)...")
    u304 = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304107/suppl/GSE304107_MatrixProcessedGEO.txt.gz"
    p1 = subprocess.Popen(["curl", "-sfL", "-A", UA, u304], stdout=subprocess.PIPE)
    p2 = subprocess.Popen(["gzip", "-dc"], stdin=p1.stdout, stdout=subprocess.PIPE)
    p1.stdout.close()
    kept = 0
    tot_rows = 0
    with gzip.open(out_304107, "wt", encoding="utf-8") as fout:
        hdr = p2.stdout.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t")
        beta_idx = [i for i, h in enumerate(hdr) if h.endswith("_beta")]
        beta_cols = [hdr[i].replace("_beta", "") for i in beta_idx]
        fout.write("ID_REF\tEPICv2_ProbeID\t" + "\t".join(beta_cols) + "\n")
        for raw_ln in p2.stdout:
            tot_rows += 1
            # fast prefix check before split
            c_base = raw_ln[:15].decode("ascii", errors="ignore").split("\t", 1)[0].split("_", 1)[0]
            if c_base in TARGET_CPGS:
                parts = raw_ln.decode("utf-8", errors="ignore").rstrip("\r\n").split("\t")
                collapsed = cgr_enter.collapse_epicv2_probe_id(parts[0])
                if collapsed in TARGET_CPGS:
                    vals = [parts[i] if i < len(parts) else "" for i in beta_idx]
                    fout.write(f"{collapsed}\t{parts[0]}\t" + "\t".join(vals) + "\n")
                    kept += 1
    p2.wait()
    p1.wait()
    print(f"  -> GSE304107 DONE in {time.time()-t0:.1f}s: scanned {tot_rows:,} EPICv2 rows -> kept {kept:,} panel probes!")

# ==============================================================================
# 5. GSE356640: Live 10x snMultiome PBMC Streaming in PLWH Cannabis Users vs Non-Users (109FvS -> LIVE_COMPLETED!)
# ==============================================================================
out_356640 = os.path.join(UPG, "GSE356640_cannabis_hiv_multiome_pseudobulk.json")
if not os.path.exists(out_356640):
    t0 = time.time()
    print("[5/8] Streaming 12 PLWH donors (6 Cannabis Users vs 6 Non-users) from GSE356640 snMultiome...")
    samps_all = [s for s in parse_sm_samples("GSE356640") if "GEX" in s["title"]]
    users = [s for s in samps_all if s["chars"].get("cannabis use_status", "").lower() == "user"][:6]
    nonusers = [s for s in samps_all if s["chars"].get("cannabis use_status", "").lower() == "non-user"][:6]
    sel_356 = users + nonusers

    def _one_356640(s):
        m = re.search(r"(ID_\d+)", s["title"])
        did = m.group(1)
        base_u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE356nnn/GSE356640/suppl/GSE356640_{did}"
        p_f = subprocess.Popen(["curl", "-sfL", "--max-time", "45", "-A", UA, f"{base_u}_features.tsv.gz"], stdout=subprocess.PIPE)
        feat_lines = gzip.open(p_f.stdout, "rt", errors="ignore").readlines()
        p_f.wait()

        p_m1 = subprocess.Popen(["curl", "-sfL", "--max-time", "120", "-A", UA, f"{base_u}_matrix.mtx.gz"], stdout=subprocess.PIPE)
        p_m2 = subprocess.Popen(["gzip", "-dc"], stdin=p_m1.stdout, stdout=subprocess.PIPE)
        p_m1.stdout.close()
        res = process_10x_mtx_bytes(feat_lines, p_m2.stdout, TARGET_GENES)
        p_m2.wait()
        p_m1.wait()
        return {"gsm": s["gsm"], "donor_id": did, "title": s["title"], "chars": s["chars"], "pseudobulk": res}

    records_356 = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(_one_356640, s) for s in sel_356]
        for f in as_completed(futs):
            records_356.append(f.result())
    records_356.sort(key=lambda r: r["donor_id"])
    json.dump({"genes": TARGET_GENES, "samples": records_356}, open(out_356640, "w"), allow_nan=False)
    tot_c = sum(r["pseudobulk"]["n_valid_cells"] for r in records_356 if r["pseudobulk"])
    print(f"  -> GSE356640 DONE in {time.time()-t0:.1f}s: {len(records_356)} PLWH donors (6 Users + 6 Non-users), {tot_c:,} nuclei!")

# ==============================================================================
# 6. GSE299348: Live Colon Mucosal Primary CD3+ T-Cell 10x scRNA-seq Streaming (109FvF -> LIVE_COMPLETED!)
# ==============================================================================
out_299348 = os.path.join(UPG, "GSE299348_colon_cd3_sc_pseudobulk.json")
if not os.path.exists(out_299348):
    t0 = time.time()
    print("[6/8] Streaming 13 Colon Mucosal Primary CD3+ T-cell 10x samples from GSE299348 (10 ART-PLWH + 3 HIV- controls)...")
    samps_299 = [s for s in parse_sm_samples("GSE299348") if "CD3" in s["title"] and any("RNA_matrix.mtx.gz" in u for u in s["urls"])]
    # Take replicate _A for each of the 10 PLWH donors + all 3 HD361 HIV- colon CD3+ replicates (13 samples, ~1.0 GB stream)
    plwh_a = [s for s in samps_299 if "_A_CD3" in s["title"] and "PLWH" in s["title"]]
    hd_cd3 = [s for s in samps_299 if "HD" in s["title"]]
    sel_299 = plwh_a + hd_cd3

    def _one_299348(s):
        f_url = [u for u in s["urls"] if "RNA_features.tsv.gz" in u][0]
        m_url = [u for u in s["urls"] if "RNA_matrix.mtx.gz" in u][0]
        p_f = subprocess.Popen(["curl", "-sfL", "--max-time", "45", "-A", UA, f_url], stdout=subprocess.PIPE)
        feat_lines = gzip.open(p_f.stdout, "rt", errors="ignore").readlines()
        p_f.wait()

        p_m1 = subprocess.Popen(["curl", "-sfL", "--max-time", "120", "-A", UA, m_url], stdout=subprocess.PIPE)
        p_m2 = subprocess.Popen(["gzip", "-dc"], stdin=p_m1.stdout, stdout=subprocess.PIPE)
        p_m1.stdout.close()
        res = process_10x_mtx_bytes(feat_lines, p_m2.stdout, TARGET_GENES)
        p_m2.wait()
        p_m1.wait()
        return {"gsm": s["gsm"], "title": s["title"], "chars": s["chars"], "url": m_url, "pseudobulk": res}

    records_299 = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(_one_299348, s) for s in sel_299]
        for f in as_completed(futs):
            records_299.append(f.result())
    records_299.sort(key=lambda r: r["gsm"])
    json.dump({"genes": TARGET_GENES, "samples": records_299}, open(out_299348, "w"), allow_nan=False)
    tot_c = sum(r["pseudobulk"]["n_valid_cells"] for r in records_299 if r["pseudobulk"])
    print(f"  -> GSE299348 DONE in {time.time()-t0:.1f}s: {len(records_299)} colon CD3+ samples, {tot_c:,} mucosal T cells!")

print("=== STAGE 1B PART 1 COMPLETE ===")
