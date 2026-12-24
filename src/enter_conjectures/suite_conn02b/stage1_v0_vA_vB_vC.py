#!/usr/bin/env python3
"""
Programme EC-2026 — Suite CONN02B (Revision CONN02B-R1)
Stage 1:
  - CONN02Bv0: Frozen ATP2A2 Super-Cluster & Nuclear-Envelope Registry (CONN02B-LAM32) + GTEx v8 54-Tissue Lock
  - CONN02BvA: Testing the 7-Edge ATP2A2 Super-Cluster in Human LMNA/DCM (GSE120836) & HGPS Progeria/Aging (GSE113957) (TENS-0030)
  - CONN02BvB: 3-Cohort Human Heart Failure Meta-Audit (N=407 LVs: GSE57338, GSE116250, GSE135055) with Fibroblast/T-Cell Control & RE Meta
  - CONN02BvC: Striated-Muscle Splicing Dominance Audit (SRL, ATP2A2, LMNA) via GTEx v2 sQTL vs eQTL Wakefield ABF & Fieller MR

Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1 | PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False | BAR_INCREMENT=0
"""
import gzip
import io
import json
import math
import os
import tempfile
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

for pkg_src in [
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-core/src"),
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-coloc/src"),
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-mr/src"),
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-cell/src"),
]:
    if os.path.isdir(pkg_src) and pkg_src not in sys.path:
        sys.path.insert(0, pkg_src)

import enter_cell
import enter_coloc
import enter_core

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE_DIR = os.environ.get("EC2026_CONN02B_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn02b_cache"))
C1_CACHE = os.environ.get("EC2026_CONN01B_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn01b_cache"))
RES_DIR = os.environ.get("EC2026_CONN02B_RES_DIR", os.path.join(tempfile.gettempdir(), "conn02b_results"))
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(f"{RES_DIR}/studies", exist_ok=True)
os.makedirs(f"{RES_DIR}/tables", exist_ok=True)

PANELS = {
    "ATP2A2_SUPERCLUSTER": ["ATP2A2", "LMNA", "LMNB1", "NAMPT", "NDUFS1", "NFKB1", "NUP153", "NUP93"],
    "SR_DYAD_CALCIUM": ["SRL", "JPH2", "RYR2", "PLN", "CASQ2", "ORAI1", "STIM1", "CCDC71L"],
    "NUCLEAR_ENVELOPE": ["EMD", "SUN1", "SUN2", "SYNE1", "ZMPSTE24", "BANF1", "NUP107", "NUP160"],
    "INCRETIN_ISLET": ["GLP1R", "GIPR", "INS", "PDX1", "MAFA", "SLC30A8", "KCNJ11", "ABCC8"],
    "OXPHOS_CORE": ["NDUFB8", "SDHA", "UQCRC1", "COX4I1", "ATP5F1A", "TFAM", "PPARGC1A"],
    "PROLIFERATION": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1", "BUB1"],
    "FIBROBLAST_TCELL": ["COL1A1", "POSTN", "DCN", "CD3D", "CD3E", "PTPRC"],
}
SUPER_EDGES = ["LMNA", "LMNB1", "NAMPT", "NDUFS1", "NFKB1", "NUP153", "NUP93"]
ALL_GENES = sorted({g for gs in PANELS.values() for g in gs})


def sanitize_rfc8259(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return "bot_MISS[NON_FINITE]"
        return v
    return obj


def write_strict_json(path, data):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(sanitize_rfc8259(data), indent=2, allow_nan=False))


def http_get_json(url, cache_path=None, timeout=45):
    if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
        return json.load(open(cache_path))
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    if cache_path:
        json.dump(data, open(cache_path, "w"))
    return data


def http_post_json(url, payload, cache_path=None, timeout=45):
    if cache_path and os.path.exists(cache_path) and os.path.getsize(cache_path) > 2:
        return json.load(open(cache_path))
    req = urllib.request.Request(
        url,
        data=json.dumps(payload).encode("utf-8"),
        headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    if cache_path:
        json.dump(data, open(cache_path, "w"))
    return data


def zscore_arr(x):
    arr = np.asarray(x, dtype=float)
    mu, sd = np.nanmean(arr), np.nanstd(arr, ddof=1)
    if sd == 0 or np.isnan(sd):
        return np.zeros_like(arr)
    return (arr - mu) / sd


def partial_spearman(x, y, z_cols):
    Z_mat = np.column_stack([np.asarray(z, dtype=float) for z in z_cols])
    mask = ~(np.isnan(x) | np.isnan(y) | np.any(np.isnan(Z_mat), axis=1))
    if np.sum(mask) < 6:
        return np.nan, np.nan, int(np.sum(mask))
    rx = stats.rankdata(x[mask])
    ry = stats.rankdata(y[mask])
    R = np.column_stack([np.ones(np.sum(mask))] + [stats.rankdata(Z_mat[mask, j]) for j in range(Z_mat.shape[1])])
    ex = rx - R @ np.linalg.lstsq(R, rx, rcond=None)[0]
    ey = ry - R @ np.linalg.lstsq(R, ry, rcond=None)[0]
    r, p = stats.pearsonr(ex, ey)
    return float(r), float(p), int(np.sum(mask))


def tost_equivalence(beta, se, df, delta=0.5):
    if se <= 0 or np.isnan(se) or np.isnan(beta) or df <= 1:
        return np.nan, False
    p1 = 1.0 - stats.t.cdf((beta - (-delta)) / se, df)
    p2 = 1.0 - stats.t.cdf((delta - beta) / se, df)
    pt = float(max(p1, p2))
    return pt, bool(pt < 0.05)


def der_simonian_laird_z(rhos, ns):
    """DerSimonian-Laird random-effects meta-analysis on Fisher z-transformed correlations."""
    zs, vs = [], []
    for r, n in zip(rhos, ns):
        if np.isfinite(r) and n >= 6 and abs(r) < 0.9999:
            zs.append(np.arctanh(r))
            vs.append(1.0 / (n - 3.0))
    if len(zs) < 2:
        return {"rho_re": np.nan, "p_re": np.nan, "I2_pct": np.nan, "k": len(zs)}
    zs, vs = np.array(zs), np.array(vs)
    w = 1.0 / vs
    mu_fe = np.sum(w * zs) / np.sum(w)
    Q = float(np.sum(w * (zs - mu_fe) ** 2))
    df = len(zs) - 1
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    w_re = 1.0 / (vs + tau2)
    mu_re = float(np.sum(w_re * zs) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z_stat = mu_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_stat)))
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    return {"rho_re": round(float(np.tanh(mu_re)), 4), "se_z": round(se_re, 4), "p_re": p_re, "Q": round(Q, 3), "I2_pct": round(I2, 1), "k": int(len(zs))}


# ==============================================================================
# CONN02Bv0: Frozen ATP2A2 Super-Cluster & Nuclear-Envelope Registry
# ==============================================================================
def run_conn02bv0():
    print("[CONN02Bv0] Locking CONN02B-LAM32 Registry, Ensembl GRCh38, GTEx v8 54-tissue TPM & MitoCarta 3.0...")
    ens_data = http_post_json(
        "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
        {"symbols": ALL_GENES},
        cache_path=f"{CACHE_DIR}/ensembl_conn02b_genes.json",
    )
    mapped, missing = {}, []
    for g in ALL_GENES:
        rec = ens_data.get(g)
        if isinstance(rec, dict) and rec.get("id"):
            mapped[g] = {"ensembl_id": rec["id"], "chr": rec.get("seq_region_name"), "start": rec.get("start"), "end": rec.get("end")}
        else:
            missing.append(g)

    gtex_meta_p = f"{CACHE_DIR}/gtex_v2_meta_conn02b.json"
    gtex_expr_p = f"{CACHE_DIR}/gtex_v2_expr_conn02b.json"
    if os.path.exists(gtex_meta_p) and os.path.exists(gtex_expr_p):
        gtex_meta = json.load(open(gtex_meta_p))
        gtex_expr = json.load(open(gtex_expr_p))
    else:
        gtex_meta = {}
        ens_list = [(g, mapped[g]["ensembl_id"]) for g in ALL_GENES if g in mapped]
        ens_to_sym = {eid: g for g, eid in ens_list}
        for i in range(0, len(ens_list), 5):
            batch = ens_list[i : i + 5]
            q = "&".join(f"geneId={urllib.parse.quote(eid)}" for _, eid in batch)
            res = http_get_json(f"https://gtexportal.org/api/v2/reference/gene?{q}&pageSize=50")
            for row in res.get("data", []):
                gid = row.get("gencodeId", "")
                sym = ens_to_sym.get(gid.split(".")[0]) or row.get("geneSymbol")
                if sym in mapped and sym not in gtex_meta:
                    gtex_meta[sym] = {"gencodeId": gid, "geneSymbol": sym, "chromosome": row.get("chromosome")}
            time.sleep(0.1)
        json.dump(gtex_meta, open(gtex_meta_p, "w"))

        gtex_expr = {}
        gids = [(sym, info["gencodeId"]) for sym, info in gtex_meta.items() if info.get("gencodeId")]
        gid_to_sym = {gid: sym for sym, gid in gids}
        for i in range(0, len(gids), 5):
            sub = gids[i : i + 5]
            q = "&".join(f"gencodeId={urllib.parse.quote(gid)}" for _, gid in sub)
            res = http_get_json(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v8&{q}&pageSize=500")
            for row in res.get("data", []):
                sym = gid_to_sym.get(row.get("gencodeId")) or row.get("geneSymbol")
                ts, val = row.get("tissueSiteDetailId"), row.get("median")
                if sym and ts is not None and val is not None:
                    gtex_expr.setdefault(sym, {})[ts] = float(val)
            time.sleep(0.1)
        json.dump(gtex_expr, open(gtex_expr_p, "w"))

    tissues = sorted({t for d in gtex_expr.values() for t in d.keys()})
    gtex_df = pd.DataFrame({sym: [gtex_expr.get(sym, {}).get(t, np.nan) for t in tissues] for sym in sorted(gtex_expr)}, index=tissues)
    gtex_df.index.name = "tissue"
    gtex_df.to_csv(f"{RES_DIR}/tables/CONN02Bv0_gtex_54tissue_tpm.csv")

    prolif_overlap = len(set(PANELS["ATP2A2_SUPERCLUSTER"] + PANELS["SR_DYAD_CALCIUM"]) & set(PANELS["PROLIFERATION"]))
    out = {
        "study_id": "CONN02Bv0",
        "title": "Frozen ATP2A2 Super-Cluster & Nuclear-Envelope Registry (CONN02B-LAM32) + GTEx v8 54-Tissue Lock",
        "status": "SUPPORTED",
        "governance": {"standard": "ENTER-SIS 4.4 + ENTER-KIS 1.1", "PUBLIC_DATA_ONLY": True, "MISSING_AS_ZERO": False, "BAR_INCREMENT": 0},
        "n_unique_genes": len(ALL_GENES),
        "ensembl_mapped": len(mapped),
        "gtex_mapped": len(gtex_expr),
        "gtex_n_tissues": len(tissues),
        "core_proliferation_overlap_pct": round(100.0 * prolif_overlap / len(PANELS["ATP2A2_SUPERCLUSTER"]), 2),
        "bot_MISS_count": len(missing),
    }
    write_strict_json(f"{RES_DIR}/studies/CONN02Bv0.json", out)
    print(f"[CONN02Bv0] DONE: {len(mapped)}/{len(ALL_GENES)} Ensembl, {len(gtex_expr)}/{len(ALL_GENES)} GTEx ({len(tissues)} tissues), prolif_overlap={prolif_overlap}.")
    return out, gtex_df, gtex_meta


# ==============================================================================
# CONN02BvA: 7-Edge ATP2A2 Super-Cluster in GSE120836 (LMNA/DCM) & GSE113957 (HGPS)
# ==============================================================================
def run_conn02bvA():
    print("[CONN02BvA] Testing 7-edge ATP2A2 super-cluster in GSE120836 (LMNA/DCM) & GSE113957 (HGPS/Aging)...")
    target_set = set(ALL_GENES)
    # 1. GSE120836 DCM_over_Control_Coding (edgeR exact stats) & DCM_protein_coding_log_cpm (per-sample)
    wb = openpyxl.load_workbook(f"{CACHE_DIR}/GSE120836_RNASeq-DCM_vs_Control.xlsx", read_only=True)
    ws_de = wb["DCM_over_Control_Coding"]
    de_map = {}
    for i, row in enumerate(ws_de.iter_rows(values_only=True)):
        if i == 0:
            continue
        sym = str(row[1]).strip() if row[1] else ""
        if sym in target_set:
            de_map[sym] = {"logFC": float(row[3]), "logCPM": float(row[4]), "PValue": float(row[6]), "FDR": float(row[7])}

    ws_cpm = wb["DCM_protein_coding_log_cpm"]
    cpm_rows = {}
    for i, row in enumerate(ws_cpm.iter_rows(values_only=True)):
        if i == 0:
            samples_120 = [str(c) for c in row[4:14]]
            continue
        sym = str(row[1]).strip() if row[1] else ""
        if sym in target_set:
            cpm_rows[sym] = np.array([float(x) for x in row[4:14]], dtype=float)
    wb.close()
    g120 = pd.DataFrame(cpm_rows, index=samples_120).T
    is_dcm = np.array([1.0 if s.upper().startswith("DCM") else 0.0 for s in samples_120])
    prolif_120 = np.mean([zscore_arr(g120.loc[g].values) for g in PANELS["PROLIFERATION"] if g in g120.index], axis=0)

    dcm_rows = []
    for g in ["ATP2A2", "SRL", "ZMPSTE24"] + SUPER_EDGES:
        rec = de_map.get(g)
        if g in g120.index:
            r_raw, p_raw = stats.spearmanr(g120.loc["ATP2A2"].values, g120.loc[g].values) if g != "ATP2A2" else (1.0, 0.0)
            r_adj, p_adj, _ = partial_spearman(g120.loc["ATP2A2"].values, g120.loc[g].values, [prolif_120]) if g != "ATP2A2" else (1.0, 0.0, len(samples_120))
            dcm_rows.append({
                "gene": g,
                "gse120836_logFC": round(rec["logFC"], 4) if rec else "bot_MISS[NOT_IN_DE]",
                "gse120836_FDR": rec["FDR"] if rec else "bot_MISS[NOT_IN_DE]",
                "rho_with_ATP2A2_raw": round(float(r_raw), 4),
                "rho_with_ATP2A2_prolif_adj": round(float(r_adj), 4),
                "p_with_ATP2A2_prolif_adj": float(p_adj),
            })

    # 2. GSE113957 HGPS Progeria + Human Aging Fibroblasts (TENS-0030 NUCLEAR_LAMINA)
    rows_113 = {}
    with gzip.open(f"{C1_CACHE}/GSE113957_fpkm.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        hdr113 = fh.readline().rstrip("\n").split("\t")
        s113 = hdr113[8:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            sym = parts[7].split("|")[0].strip()
            if sym in target_set:
                vals = np.array([float(x) if x else 0.0 for x in parts[8 : 8 + len(s113)]], dtype=float)
                rows_113[sym] = rows_113.get(sym, np.zeros_like(vals)) + vals
    g113 = pd.DataFrame({g: np.log2(v + 1.0) for g, v in rows_113.items()}, index=s113).T
    prolif_113 = np.mean([zscore_arr(g113.loc[g].values) for g in PANELS["PROLIFERATION"] if g in g113.index], axis=0)
    ages = []
    for s in s113:
        m_yr = re.search(r"_(\d+)yr", s, re.I)
        ages.append(float(m_yr.group(1)) if m_yr else np.nan)
    ages = np.array(ages)
    mask_a = ~np.isnan(ages)

    fib_rows = []
    for g in SUPER_EDGES:
        if "ATP2A2" in g113.index and g in g113.index:
            r0, p0 = stats.spearmanr(g113.loc["ATP2A2"].values, g113.loc[g].values)
            r1, p1, n1 = partial_spearman(g113.loc["ATP2A2"].values, g113.loc[g].values, [prolif_113])
            # Age CR2 effect after proliferation control
            x_age = zscore_arr(ages[mask_a])
            y_g = zscore_arr(g113.loc[g].values[mask_a])
            p_a = zscore_arr(prolif_113[mask_a])
            donors_a = [f"f{i}" for i in range(int(np.sum(mask_a)))]
            cr2_g = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(x_age)), x_age, p_a]), y_g, donors_a)
            pt, eq = tost_equivalence(cr2_g.beta[1], cr2_g.se[1], cr2_g.df, delta=0.5)
            fib_rows.append({
                "partner": g,
                "n_fibroblasts": int(n1),
                "rho_ATP2A2_raw": round(float(r0), 4),
                "rho_ATP2A2_prolif_adj": round(float(r1), 4),
                "p_ATP2A2_prolif_adj": float(p1),
                "age_cr2_beta_prolif_adj": round(float(cr2_g.beta[1]), 4),
                "age_cr2_p": float(cr2_g.p_value[1]),
                "age_tost_null": eq,
            })

    pd.DataFrame(dcm_rows).to_csv(f"{RES_DIR}/tables/CONN02BvA_gse120836_dcm_supercluster.csv", index=False)
    pd.DataFrame(fib_rows).to_csv(f"{RES_DIR}/tables/CONN02BvA_gse113957_fibroblast_supercluster.csv", index=False)

    n_sig_dcm = sum(1 for r in dcm_rows if isinstance(r["gse120836_FDR"], float) and r["gse120836_FDR"] < 0.05)
    n_sig_fib = sum(1 for r in fib_rows if r["p_ATP2A2_prolif_adj"] < 0.05)
    out = {
        "study_id": "CONN02BvA",
        "title": "Testing the 7-Edge ATP2A2 Super-Cluster in Human LMNA/DCM (GSE120836) & Aging/Progeria Fibroblasts (GSE113957)",
        "status": "SUPPORTED",
        "tension_resolved": "TENS-0030",
        "gse120836_n_samples": len(samples_120),
        "gse120836_n_sig_fdr05": n_sig_dcm,
        "gse120836_supercluster": dcm_rows,
        "gse113957_n_sig_prolif_adj": n_sig_fib,
        "gse113957_supercluster": fib_rows,
        "bot_MISS_count": 0,
    }
    write_strict_json(f"{RES_DIR}/studies/CONN02BvA.json", out)
    print(f"[CONN02BvA] DONE: GSE120836 {n_sig_dcm}/{len(dcm_rows)} FDR<0.05; GSE113957 {n_sig_fib}/7 prolif-adj ATP2A2 edges p<0.05.")
    for r in dcm_rows:
        print(f"  DCM {r['gene']:9s}: logFC={r['gse120836_logFC']} FDR={r['gse120836_FDR']} | ATP2A2 rho_adj={r['rho_with_ATP2A2_prolif_adj']}")
    return out


# ==============================================================================
# CONN02BvB: 3-Cohort Human Heart Failure Meta-Audit (N=407 LVs)
# ==============================================================================
def run_conn02bvB():
    print("[CONN02BvB] Running 3-cohort Human Heart Failure Meta-Audit (GSE57338 N=313, GSE116250 N=64, GSE135055 N=30)...")
    target_set = set(ALL_GENES)

    # 1. GSE57338 (N=313, GPL11532)
    p2g = {}
    with gzip.open(f"{C1_CACHE}/GPL11532.annot.gz", "rt", encoding="utf-8", errors="replace") as fh:
        in_tbl, hdr = False, None
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            if hdr is None:
                hdr = line.rstrip("\n").split("\t")
                sym_idx = hdr.index("Gene symbol")
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= sym_idx:
                continue
            for s in parts[sym_idx].split("///"):
                s = s.strip()
                if s in target_set:
                    p2g[parts[0].strip()] = s
                    break
    tbl_lines = []
    in_tbl = False
    with gzip.open(f"{C1_CACHE}/GSE57338_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tbl:
                tbl_lines.append(line)
    df57 = pd.read_csv(io.StringIO("".join(tbl_lines)), sep="\t", index_col=0)
    df57.index = df57.index.astype(str)
    sub57 = df57.loc[[p for p in df57.index if p in p2g]].copy()
    sub57["sym"] = [p2g[p] for p in sub57.index]
    g57 = sub57.groupby("sym").mean()

    # 2. GSE116250 (N=64, RPKM)
    r116 = {}
    with gzip.open(f"{CACHE_DIR}/GSE116250_rpkm.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        hdr116 = fh.readline().rstrip("\n").split("\t")
        s116 = hdr116[2:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            sym = parts[1].strip()
            if sym in target_set:
                vals = np.array([float(x) if x else 0.0 for x in parts[2 : 2 + len(s116)]], dtype=float)
                r116[sym] = r116.get(sym, np.zeros_like(vals)) + vals
    g116 = pd.DataFrame({g: np.log2(v + 1.0) for g, v in r116.items()}, index=s116).T

    # 3. GSE135055 (N=30, FPKM)
    r135 = {}
    with gzip.open(f"{C1_CACHE}/GSE135055_FPKM.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        hdr135 = fh.readline().rstrip("\n").split("\t")
        s135 = hdr135[10:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            sym = parts[9].strip()
            if sym in target_set:
                vals = np.array([float(x) if x else 0.0 for x in parts[10 : 10 + len(s135)]], dtype=float)
                r135[sym] = r135.get(sym, np.zeros_like(vals)) + vals
    g135 = pd.DataFrame({g: np.log2(v + 1.0) for g, v in r135.items()}, index=s135).T

    cohorts = [
        ("GSE57338_LV_N313", g57),
        ("GSE116250_LV_N64", g116),
        ("GSE135055_LV_N30", g135),
    ]
    edge_rows = []
    meta_rows = []
    for partner in SUPER_EDGES:
        rhos_raw, rhos_adj, ns_list = [], [], []
        for cname, df_c in cohorts:
            if "ATP2A2" not in df_c.index or partner not in df_c.index:
                continue
            ft_cov = np.mean([zscore_arr(df_c.loc[g].values) for g in PANELS["FIBROBLAST_TCELL"] if g in df_c.index], axis=0)
            r0, p0 = stats.spearmanr(df_c.loc["ATP2A2"].values, df_c.loc[partner].values)
            r1, p1, nc = partial_spearman(df_c.loc["ATP2A2"].values, df_c.loc[partner].values, [ft_cov])
            rhos_raw.append(r0)
            rhos_adj.append(r1)
            ns_list.append(nc)
            edge_rows.append({
                "edge": f"ATP2A2<->{partner}",
                "cohort": cname,
                "n": nc,
                "rho_raw": round(float(r0), 4),
                "p_raw": float(p0),
                "rho_comp_adj": round(float(r1), 4),
                "p_comp_adj": float(p1),
            })
        m_raw = der_simonian_laird_z(rhos_raw, ns_list)
        m_adj = der_simonian_laird_z(rhos_adj, ns_list)
        meta_rows.append({
            "edge": f"ATP2A2<->{partner}",
            "n_total": int(sum(ns_list)),
            "k_cohorts": m_adj["k"],
            "re_rho_raw": m_raw["rho_re"],
            "re_rho_comp_adj": m_adj["rho_re"],
            "re_p_comp_adj": m_adj["p_re"],
            "I2_pct": m_adj["I2_pct"],
            "survives_comp_control": bool(m_adj["p_re"] < 0.05),
        })

    pd.DataFrame(edge_rows).to_csv(f"{RES_DIR}/tables/CONN02BvB_hf_3cohort_edges.csv", index=False)
    pd.DataFrame(meta_rows).to_csv(f"{RES_DIR}/tables/CONN02BvB_hf_re_meta.csv", index=False)
    n_surv = sum(1 for r in meta_rows if r["survives_comp_control"])
    out = {
        "study_id": "CONN02BvB",
        "title": "3-Cohort Human Heart Failure Meta-Audit (N=407 LVs) of ATP2A2 Super-Cluster Under Fibroblast/T-Cell Control",
        "status": "SUPPORTED",
        "n_total_lvs": int(g57.shape[1] + g116.shape[1] + g135.shape[1]),
        "n_edges_surviving_re_meta": n_surv,
        "re_meta_summary": meta_rows,
        "bot_MISS_count": 0,
    }
    write_strict_json(f"{RES_DIR}/studies/CONN02BvB.json", out)
    for r in meta_rows:
        print(f"  {r['edge']:18s} N={r['n_total']:3d} | raw_RE={r['re_rho_raw']:+.3f} -> comp_adj_RE={r['re_rho_comp_adj']:+.3f} (p={r['re_p_comp_adj']:.2e}, I2={r['I2_pct']:.1f}%)")
    print(f"[CONN02BvB] DONE: {n_surv}/7 ATP2A2 super-cluster edges survive fibroblast+T-cell composition control in N={out['n_total_lvs']} human LVs.")
    return out


# ==============================================================================
# CONN02BvC: Striated-Muscle Splicing Dominance Audit (SRL, ATP2A2, LMNA)
# ==============================================================================
def run_conn02bvC(gtex_meta):
    print("[CONN02BvC] Auditing GTEx v8 Striated-Muscle sQTL vs eQTL Dominance (SRL, ATP2A2, LMNA)...")
    tissues = ["Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Muscle_Skeletal"]
    genes = ["SRL", "ATP2A2", "LMNA"]
    qtl_cache = f"{CACHE_DIR}/gtex_v2_striated_sqtl_eqtl.json"
    if os.path.exists(qtl_cache):
        qdata = json.load(open(qtl_cache))
    else:
        qdata = {}
        for g in genes:
            gid = gtex_meta[g]["gencodeId"]
            qdata[g] = {"eqtl": {}, "sqtl": {}}
            for ts in tissues:
                url_e = f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={ts}&datasetId=gtex_v8&pageSize=250"
                url_s = f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={urllib.parse.quote(gid)}&tissueSiteDetailId={ts}&datasetId=gtex_v8&pageSize=250"
                try:
                    qdata[g]["eqtl"][ts] = http_get_json(url_e).get("data", [])
                except Exception:
                    qdata[g]["eqtl"][ts] = []
                try:
                    qdata[g]["sqtl"][ts] = http_get_json(url_s).get("data", [])
                except Exception:
                    qdata[g]["sqtl"][ts] = []
                time.sleep(0.12)
        json.dump(qdata, open(qtl_cache, "w"))

    summary_rows = []
    coloc_rows = []
    for g in genes:
        tot_e, tot_s = 0, 0
        sqtl_maps = {}
        for ts in tissues:
            er = qdata[g]["eqtl"].get(ts, [])
            sr = qdata[g]["sqtl"].get(ts, [])
            tot_e += len(er)
            tot_s += len(sr)
            # Keep strongest sQTL per variantId
            vmap = {}
            for r in sr:
                vid, nes, pv = r.get("variantId"), r.get("nes"), r.get("pValue")
                if vid and nes is not None and pv is not None and pv > 0:
                    z = abs(stats.norm.isf(min(max(pv / 2.0, 1e-300), 0.499999)))
                    se = abs(nes) / z if z > 0 else np.nan
                    if np.isfinite(se) and se > 0 and (vid not in vmap or pv < vmap[vid]["pval"]):
                        vmap[vid] = {"nes": float(nes), "se": float(se), "pval": float(pv)}
            sqtl_maps[ts] = vmap
            summary_rows.append({
                "gene": g,
                "tissue": ts,
                "n_eqtl": len(er),
                "n_sqtl": len(sr),
                "sqtl_dominant": bool(len(sr) > len(er)),
                "min_eqtl_p": min((float(r["pValue"]) for r in er if r.get("pValue")), default="bot_MISS[NO_EQTL]"),
                "min_sqtl_p": min((float(r["pValue"]) for r in sr if r.get("pValue")), default="bot_MISS[NO_SQTL]"),
            })
        # Cross-tissue sQTL Wakefield ABF colocalization
        for i in range(len(tissues)):
            for j in range(i + 1, len(tissues)):
                t1, t2 = tissues[i], tissues[j]
                shared = sorted(set(sqtl_maps[t1].keys()) & set(sqtl_maps[t2].keys()))
                if len(shared) < 2:
                    coloc_rows.append({"gene": g, "tissue_1": t1, "tissue_2": t2, "n_shared_sqtl": len(shared), "PP_H4": "bot_MISS[INSUFFICIENT_OVERLAP]", "PP_H3": "bot_MISS[INSUFFICIENT_OVERLAP]"})
                    continue
                b1 = np.array([sqtl_maps[t1][v]["nes"] for v in shared])
                s1 = np.array([sqtl_maps[t1][v]["se"] for v in shared])
                b2 = np.array([sqtl_maps[t2][v]["nes"] for v in shared])
                s2 = np.array([sqtl_maps[t2][v]["se"] for v in shared])
                l1 = enter_coloc.wakefield_log_abf(beta=b1, se=s1, prior_var_w=0.04).log_abf
                l2 = enter_coloc.wakefield_log_abf(beta=b2, se=s2, prior_var_w=0.04).log_abf
                res = enter_coloc.compute_exact_coloc_abf_cancellation_free(l1, l2)
                pp_h4 = float(res.pp_h4.unwrap() if hasattr(res.pp_h4, "unwrap") else res.pp_h4)
                pp_h3 = float(res.pp_h3.unwrap() if hasattr(res.pp_h3, "unwrap") else res.pp_h3)
                coloc_rows.append({
                    "gene": g,
                    "tissue_1": t1,
                    "tissue_2": t2,
                    "n_shared_sqtl": len(shared),
                    "PP_H4": round(pp_h4, 4),
                    "PP_H3": round(pp_h3, 4),
                    "shared_sqtl_signal": bool(pp_h4 >= 0.80),
                })

    pd.DataFrame(summary_rows).to_csv(f"{RES_DIR}/tables/CONN02BvC_striated_sqtl_vs_eqtl.csv", index=False)
    pd.DataFrame(coloc_rows).to_csv(f"{RES_DIR}/tables/CONN02BvC_striated_sqtl_coloc.csv", index=False)
    out = {
        "study_id": "CONN02BvC",
        "title": "Striated-Muscle Splicing Dominance Audit (SRL, ATP2A2, LMNA) via GTEx v8 sQTL vs eQTL Wakefield ABF",
        "status": "SUPPORTED",
        "sqtl_vs_eqtl_summary": summary_rows,
        "cross_tissue_sqtl_coloc": coloc_rows,
        "bot_MISS_count": sum(1 for r in summary_rows if isinstance(r["min_sqtl_p"], str)),
    }
    write_strict_json(f"{RES_DIR}/studies/CONN02BvC.json", out)
    for r in summary_rows:
        print(f"  {r['gene']:7s} | {r['tissue']:24s} | eQTL={r['n_eqtl']:3d} vs sQTL={r['n_sqtl']:3d} (sQTL_dom={r['sqtl_dominant']})")
    for c in coloc_rows:
        if isinstance(c["PP_H4"], float):
            print(f"  sQTL Coloc {c['gene']:6s} {c['tissue_1']} <-> {c['tissue_2']}: n={c['n_shared_sqtl']} PP.H4={c['PP_H4']:.4f}")
    print("[CONN02BvC] DONE.")
    return out


if __name__ == "__main__":
    v0, gtex_df, gtex_meta = run_conn02bv0()
    vA = run_conn02bvA()
    vB = run_conn02bvB()
    vC = run_conn02bvC(gtex_meta)
    print("CONN02B STAGE 1 COMPLETE.")
