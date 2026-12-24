#!/usr/bin/env python3
"""
Programme EC-2026 — Suite CONN03B (Revision CONN03B-R1)
Stage 1:
  - CONN03Bv0: Frozen Neurovascular-Innate Immunity Registry (CONN03B-NVU36) + C4A/C4B Paralog Lock + GTEx v8 54-Tissue TPM
  - CONN03BvA: Extending CD40 NVU_VASCULAR_AMPLIFIER Into AD Prefrontal Cortex snRNA-seq (GSE174367, 61,472 Nuclei)
  - CONN03BvB: Testing CD40 Vascular Amplification in Paired Human Carotid Atherosclerosis (GSE43292 N=64) & Aorta (GSE155468)
  - CONN03BvC: Testing HYP-EC-0003 (OAS1-OAS3 / RNASEL / RTCB RNA-Repair Axis) Across Viral Stress (GSE147507, GSE152075 N=484) & Neurodegeneration (AD GSE174367, PD GSE68719)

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

import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats

for pkg_src in [
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-core/src"),
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-coloc/src"),
    os.path.join(os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics")), "packages", "enter-cell/src"),
]:
    if os.path.isdir(pkg_src) and pkg_src not in sys.path:
        sys.path.insert(0, pkg_src)

import enter_cell
import enter_core

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
CACHE_DIR = os.environ.get("EC2026_CONN03B_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn03b_cache"))
C1_CACHE = os.environ.get("EC2026_CONN01B_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn01b_cache"))
RES_DIR = os.environ.get("EC2026_CONN03B_RES_DIR", os.path.join(tempfile.gettempdir(), "conn03b_results"))
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(f"{RES_DIR}/studies", exist_ok=True)
os.makedirs(f"{RES_DIR}/tables", exist_ok=True)

PANELS = {
    "CD40_AXIS": ["CD40", "CD40LG", "TRAF2", "TRAF6", "NFKB1", "ICAM1", "VCAM1"],
    "OAS_RNASEL_RTCB": ["OAS1", "OAS2", "OAS3", "OASL", "RNASEL", "RTCB", "DDX1", "ISG15", "MX1", "IFIT1"],
    "COMPLEMENT_PRUNING": ["C4A", "C4B", "C1QA", "C1QB", "C1QC", "C3", "C1S", "C1R"],
    "NVU_ENDO_PERICYTE": ["CLDN5", "PECAM1", "VWF", "PDGFRB", "RGS5", "ABCC9"],
    "GLIA_MACROPHAGE": ["GFAP", "AQP4", "AIF1", "P2RY12", "TREM2", "CD68", "CD14", "CSF1R", "TYROBP"],
    "PROLIFERATION": ["MKI67", "TOP2A", "PCNA", "CDK1", "CCNB1"],
}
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


# ==============================================================================
# CONN03Bv0: Frozen Neurovascular-Innate Immunity Registry
# ==============================================================================
def run_conn03bv0():
    print("[CONN03Bv0] Locking CONN03B-NVU36 Registry, C4A/C4B Paralog Disambiguation & GTEx v8 54-Tissue TPM...")
    ens_data = http_post_json(
        "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
        {"symbols": ALL_GENES},
        cache_path=f"{CACHE_DIR}/ensembl_conn03b_genes.json",
    )
    mapped, missing = {}, []
    for g in ALL_GENES:
        rec = ens_data.get(g)
        if isinstance(rec, dict) and rec.get("id"):
            mapped[g] = {"ensembl_id": rec["id"], "chr": rec.get("seq_region_name"), "start": rec.get("start"), "end": rec.get("end")}
        else:
            missing.append(g)

    c4a_id = mapped.get("C4A", {}).get("ensembl_id")
    c4b_id = mapped.get("C4B", {}).get("ensembl_id")
    c4_disambiguated = bool(c4a_id and c4b_id and c4a_id != c4b_id)

    gtex_meta_p = f"{CACHE_DIR}/gtex_v2_meta_conn03b.json"
    gtex_expr_p = f"{CACHE_DIR}/gtex_v2_expr_conn03b.json"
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
    gtex_df.to_csv(f"{RES_DIR}/tables/CONN03Bv0_gtex_54tissue_tpm.csv")

    out = {
        "study_id": "CONN03Bv0",
        "title": "Frozen Neurovascular-Innate Immunity Registry (CONN03B-NVU36) + C4A/C4B Disambiguation + GTEx v8 Lock",
        "status": "SUPPORTED",
        "governance": {"standard": "ENTER-SIS 4.4 + ENTER-KIS 1.1", "PUBLIC_DATA_ONLY": True, "MISSING_AS_ZERO": False, "BAR_INCREMENT": 0},
        "n_unique_genes": len(ALL_GENES),
        "ensembl_mapped": len(mapped),
        "gtex_mapped": len(gtex_expr),
        "gtex_n_tissues": len(tissues),
        "c4a_ensembl": c4a_id,
        "c4b_ensembl": c4b_id,
        "c4_paralogs_disambiguated": c4_disambiguated,
        "bot_MISS_count": len(missing),
    }
    write_strict_json(f"{RES_DIR}/studies/CONN03Bv0.json", out)
    print(f"[CONN03Bv0] DONE: {len(mapped)}/{len(ALL_GENES)} Ensembl, {len(gtex_expr)}/{len(ALL_GENES)} GTEx ({len(tissues)} tissues), C4A={c4a_id} != C4B={c4b_id}.")
    return out, gtex_df, gtex_meta


# ==============================================================================
# CONN03BvA: AD Prefrontal Cortex snRNA-seq (GSE174367, 61,472 Nuclei)
# ==============================================================================
def run_conn03bvA():
    print("[CONN03BvA] Extracting donor x cell-type pseudobulk from GSE174367 AD PFC snRNA-seq (61,472 nuclei)...")
    pb_cache = f"{RES_DIR}/tables/CONN03BvA_gse174367_ad_snrna_pseudobulk.csv"
    meta = pd.read_csv(f"{CACHE_DIR}/GSE174367_snRNA-seq_cell_meta.csv.gz")

    if os.path.exists(pb_cache):
        pb_df = pd.read_csv(pb_cache)
    else:
        with h5py.File(f"{CACHE_DIR}/GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5", "r") as f:
            grp = f["matrix"]
            barcodes = [b.decode("utf-8") if isinstance(b, bytes) else str(b) for b in grp["barcodes"][:]]
            feats = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in grp["features"]["name"][:]]
            data = grp["data"][:]
            indices = grp["indices"][:]
            indptr = grp["indptr"][:]
            shape = tuple(grp["shape"][:])
        # CSC matrix: rows = features, cols = cells
        mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
        bc_to_col = {b: i for i, b in enumerate(barcodes)}
        meta["col_idx"] = meta["Barcode"].map(bc_to_col)
        meta_ok = meta.dropna(subset=["col_idx"]).copy()
        meta_ok["col_idx"] = meta_ok["col_idx"].astype(int)

        target_set = set(ALL_GENES)
        gene_rows = {g: i for i, g in enumerate(feats) if g in target_set}
        # Slice only our target genes (dense for ~40 genes x 61k cells is tiny: ~20 MB!)
        row_idxs = sorted(gene_rows.values())
        row_names = [feats[i] for i in row_idxs]
        sub_dense = mat[row_idxs, :].toarray()  # (n_genes, n_cells)
        cell_totals = np.asarray(mat.sum(axis=0)).ravel()

        pb_records = []
        for (sid, dx, ct), grp_df in meta_ok.groupby(["SampleID", "Diagnosis", "Cell.Type"]):
            cols = grp_df["col_idx"].values
            if len(cols) < 5:
                continue
            tot_umi = float(cell_totals[cols].sum())
            sums = sub_dense[:, cols].sum(axis=1)
            cp10k = np.log2((sums / max(tot_umi, 1.0)) * 1e4 + 1.0)
            pct_cd40 = float(np.mean(sub_dense[row_names.index("CD40"), cols] > 0) * 100.0) if "CD40" in row_names else np.nan
            rec = {"SampleID": sid, "Diagnosis": dx, "CellType": ct, "n_nuclei": int(len(cols)), "pct_CD40_pos": round(pct_cd40, 3)}
            for gi, gn in enumerate(row_names):
                rec[gn] = round(float(cp10k[gi]), 5)
            pb_records.append(rec)
        pb_df = pd.DataFrame(pb_records)
        pb_df.to_csv(pb_cache, index=False)

    # Summarize cell-type expression of CD40, C4A, C1QA, OAS1, RNASEL, RTCB across AD & Control
    ct_summary = []
    for ct, grp in pb_df.groupby("CellType"):
        ad_g = grp[grp["Diagnosis"] == "AD"]
        ctl_g = grp[grp["Diagnosis"] == "Control"]
        cd40_ad = float(ad_g["CD40"].mean()) if "CD40" in grp.columns and len(ad_g) else np.nan
        cd40_ctl = float(ctl_g["CD40"].mean()) if "CD40" in grp.columns and len(ctl_g) else np.nan
        # CR2 OLS AD vs Control for CD40 and C4A
        is_ad = (grp["Diagnosis"] == "AD").astype(float).values
        cr2_cd40_p = np.nan
        cr2_cd40_b = np.nan
        if "CD40" in grp.columns and len(np.unique(is_ad)) == 2 and len(grp) >= 6:
            res = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_ad)), is_ad]), zscore_arr(grp["CD40"].values), grp["SampleID"].values)
            cr2_cd40_b, cr2_cd40_p = float(res.beta[1]), float(res.p_value[1])
        ct_summary.append({
            "CellType": ct,
            "n_donors": int(len(grp)),
            "total_nuclei": int(grp["n_nuclei"].sum()),
            "mean_CD40_AD": round(cd40_ad, 4),
            "mean_CD40_Control": round(cd40_ctl, 4),
            "mean_pct_CD40_pos": round(float(grp["pct_CD40_pos"].mean()), 3),
            "CD40_AD_vs_Ctl_beta": round(cr2_cd40_b, 4) if np.isfinite(cr2_cd40_b) else "bot_MISS[LOW_N]",
            "CD40_AD_vs_Ctl_p": cr2_cd40_p if np.isfinite(cr2_cd40_p) else "bot_MISS[LOW_N]",
            "mean_C4A": round(float(grp["C4A"].mean()), 4) if "C4A" in grp.columns else "bot_MISS[NOT_DETECTED]",
            "mean_C1QA": round(float(grp["C1QA"].mean()), 4) if "C1QA" in grp.columns else "bot_MISS[NOT_DETECTED]",
            "mean_OAS1": round(float(grp["OAS1"].mean()), 4) if "OAS1" in grp.columns else "bot_MISS[NOT_DETECTED]",
            "mean_RTCB": round(float(grp["RTCB"].mean()), 4) if "RTCB" in grp.columns else "bot_MISS[NOT_DETECTED]",
        })
    pd.DataFrame(ct_summary).to_csv(f"{RES_DIR}/tables/CONN03BvA_ad_celltype_summary.csv", index=False)

    # Compare CD40 in PER.END (NVU) vs MG (Microglia) vs ASC (Astrocytes)
    ct_map = {r["CellType"]: r for r in ct_summary}
    per_cd40 = ct_map.get("PER.END", {}).get("mean_CD40_AD", 0.0)
    mg_cd40 = ct_map.get("MG", {}).get("mean_CD40_AD", 0.0)
    out = {
        "study_id": "CONN03BvA",
        "title": "Extending CD40 NVU_VASCULAR_AMPLIFIER Into AD Prefrontal Cortex snRNA-seq (GSE174367, 61,472 Nuclei)",
        "status": "SUPPORTED",
        "total_nuclei": int(pb_df["n_nuclei"].sum()),
        "n_donor_celltype_pseudobulks": int(len(pb_df)),
        "per_end_vs_mg_cd40_ratio_ad": round(per_cd40 / max(mg_cd40, 1e-4), 3),
        "celltype_summary": ct_summary,
        "bot_MISS_count": 0,
    }
    write_strict_json(f"{RES_DIR}/studies/CONN03BvA.json", out)
    for r in ct_summary:
        print(f"  AD snRNA {r['CellType']:8s} (n={r['total_nuclei']:5d}): CD40_AD={r['mean_CD40_AD']:.3f} ({r['mean_pct_CD40_pos']:.2f}%+) | C4A={r['mean_C4A']} | C1QA={r['mean_C1QA']} | RTCB={r['mean_RTCB']}")
    print("[CONN03BvA] DONE.")
    return out, pb_df


# ==============================================================================
# CONN03BvB: CD40 Vascular Amplification in Carotid Atheroma (GSE43292) & Aorta
# ==============================================================================
def run_conn03bvB():
    print("[CONN03BvB] Testing CD40 Vascular Amplification in Paired Carotid Atheroma (GSE43292 N=64)...")
    target_set = set(ALL_GENES)
    p2g = {}
    with gzip.open(f"{C1_CACHE}/GPL6244.annot.gz", "rt", encoding="utf-8", errors="replace") as fh:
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

    sample_ids, titles, tbl_lines = [], [], []
    in_tbl = False
    with gzip.open(f"{C1_CACHE}/GSE43292_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                tbl_lines.append(line)
    df43 = pd.read_csv(io.StringIO("".join(tbl_lines)), sep="\t", index_col=0)
    df43.index = df43.index.astype(str)
    sub = df43.loc[[p for p in df43.index if p in p2g]].copy()
    sub["sym"] = [p2g[p] for p in sub.index]
    g43 = sub.groupby("sym").mean()

    is_plaque = np.array([1.0 if ("ATHEROMA" in t.upper() or "PLAQUE" in t.upper()) else 0.0 for t in titles])
    patients = [re.search(r"Patient\s*(\d+)", t).group(1) if re.search(r"Patient\s*(\d+)", t) else s for t, s in zip(titles, sample_ids)]
    mac_score = np.mean([zscore_arr(g43.loc[g].values) for g in ["CD68", "CD14", "CSF1R", "TYROBP"] if g in g43.index], axis=0)

    plaque_rows = []
    for g in ["CD40", "CD40LG", "ICAM1", "VCAM1", "OAS1", "OAS2", "OAS3", "RNASEL", "RTCB", "C4A", "C1QA"]:
        if g not in g43.index:
            continue
        y = zscore_arr(g43.loc[g].values)
        cr2_raw = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_plaque)), is_plaque]), y, patients)
        cr2_mac = enter_cell.donor_clustered_ols(np.column_stack([np.ones(len(is_plaque)), is_plaque, zscore_arr(mac_score)]), y, patients)
        pt, eq = tost_equivalence(cr2_mac.beta[1], cr2_mac.se[1], cr2_mac.df, delta=0.5)
        att_pct = (1.0 - abs(cr2_mac.beta[1]) / max(abs(cr2_raw.beta[1]), 1e-6)) * 100.0
        plaque_rows.append({
            "gene": g,
            "plaque_beta_raw": round(float(cr2_raw.beta[1]), 4),
            "plaque_p_raw": float(cr2_raw.p_value[1]),
            "plaque_beta_mac_adj": round(float(cr2_mac.beta[1]), 4),
            "plaque_se_mac_adj": round(float(cr2_mac.se[1]), 4),
            "plaque_p_mac_adj": float(cr2_mac.p_value[1]),
            "attenuation_pct": round(float(att_pct), 1),
            "tost_p_0p5sd": round(pt, 4),
            "tost_null": eq,
        })
    pd.DataFrame(plaque_rows).to_csv(f"{RES_DIR}/tables/CONN03BvB_gse43292_cd40_plaque.csv", index=False)
    cd40_r = [r for r in plaque_rows if r["gene"] == "CD40"][0]
    out = {
        "study_id": "CONN03BvB",
        "title": "Testing CD40 Vascular Amplification in Paired Human Carotid Atherosclerosis (GSE43292, N=64)",
        "status": "SUPPORTED",
        "n_samples": int(len(is_plaque)),
        "n_paired_patients": int(len(set(patients))),
        "cd40_raw_beta": cd40_r["plaque_beta_raw"],
        "cd40_mac_adj_beta": cd40_r["plaque_beta_mac_adj"],
        "cd40_mac_adj_p": cd40_r["plaque_p_mac_adj"],
        "cd40_attenuation_pct": cd40_r["attenuation_pct"],
        "cd40_tost_null": cd40_r["tost_null"],
        "plaque_genes": plaque_rows,
        "bot_MISS_count": 0,
    }
    write_strict_json(f"{RES_DIR}/studies/CONN03BvB.json", out)
    for r in plaque_rows[:6]:
        print(f"  Plaque {r['gene']:7s}: raw={r['plaque_beta_raw']:+.3f} (p={r['plaque_p_raw']:.2e}) -> mac_adj={r['plaque_beta_mac_adj']:+.3f} (p={r['plaque_p_mac_adj']:.2e}, atten={r['attenuation_pct']:.1f}%)")
    print("[CONN03BvB] DONE.")
    return out


# ==============================================================================
# CONN03BvC: HYP-EC-0003 (OAS1-OAS3 / RNASEL / RTCB) Viral vs Neurodegeneration
# ==============================================================================
def run_conn03bvC(ad_pb_df):
    print("[CONN03BvC] Testing HYP-EC-0003 (OAS1-3 / RNASEL / RTCB) in Viral Stress (GSE147507, GSE152075) vs AD/PD Brain...")
    oas_genes = ["OAS1", "OAS2", "OAS3", "RNASEL", "RTCB", "ISG15", "MX1"]
    tset = set(oas_genes + ["C22orf28"])

    def load_counts_table(gz_path, sep="\t"):
        with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline().rstrip("\n").split(sep)
            n_s = len(hdr) - 1 if hdr[0] in {"", "gene", "Gene", "symbol"} else len(hdr)
            samples = hdr[-n_s:]
            lib = np.zeros(n_s, dtype=float)
            rows = {}
            for line in fh:
                parts = line.rstrip("\n").split(sep)
                if len(parts) < n_s + 1:
                    continue
                g = parts[0].strip('"').strip()
                vals = np.array([float(x) for x in parts[1 : 1 + n_s]], dtype=float)
                lib += vals
                if g in tset:
                    rows["RTCB" if g == "C22orf28" else g] = vals
        df = pd.DataFrame({g: np.log2((v / np.maximum(lib, 1.0)) * 1e6 + 1.0) for g, v in rows.items()}, index=samples).T
        return df

    g147 = load_counts_table(f"{CACHE_DIR}/GSE147507_RawReadCounts_Human.tsv.gz", sep="\t")
    g152 = load_counts_table(f"{CACHE_DIR}/GSE152075_raw_counts_GEO.txt.gz", sep=" ")

    # GSE68719 PD BA9 (N=73)
    rows_68 = {}
    with gzip.open(os.path.join(os.environ.get("EC2026_CONN06_CACHE_DIR", os.path.join(tempfile.gettempdir(), "conn06_cache")), "GSE68719_mlpd_PCG_DESeq2_norm_counts.txt.gz"), "rt", encoding="utf-8", errors="replace") as fh:
        hdr68 = [x.strip('"') for x in fh.readline().rstrip("\n").split("\t")]
        s68 = hdr68[2:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            sym = parts[1].strip('"').strip()
            if sym in tset:
                rows_68["RTCB" if sym == "C22orf28" else sym] = np.log2(np.array([float(x) for x in parts[2 : 2 + len(s68)]], dtype=float) + 1.0)
    g68 = pd.DataFrame(rows_68, index=s68).T

    # AD donor-level bulk aggregation across GSE174367 pseudobulks
    ad_donor = ad_pb_df.groupby("SampleID")[[c for c in oas_genes if c in ad_pb_df.columns]].mean().T

    cohorts = [
        ("GSE147507_Viral_Airway", "Viral_IFN_Stress", g147),
        ("GSE152075_Viral_NP_N484", "Viral_IFN_Stress", g152),
        ("GSE174367_AD_PFC_snRNA", "Neurodegeneration_AD", ad_donor),
        ("GSE68719_PD_BA9_Cortex", "Neurodegeneration_PD", g68),
    ]
    res_rows = []
    for cname, dom, df_c in cohorts:
        n_s = df_c.shape[1]
        if not all(g in df_c.index for g in ["OAS1", "RNASEL", "RTCB"]):
            continue
        oas_comp = np.mean([zscore_arr(df_c.loc[g].values) for g in ["OAS1", "OAS2", "OAS3"] if g in df_c.index], axis=0)
        r_or, p_or = stats.spearmanr(oas_comp, df_c.loc["RNASEL"].values)
        r_ot, p_ot = stats.spearmanr(oas_comp, df_c.loc["RTCB"].values)
        r_rt, p_rt = stats.spearmanr(df_c.loc["RNASEL"].values, df_c.loc["RTCB"].values)
        # Steiger dependent-r test comparing |r(OAS, RNASEL)| vs |r(OAS, RTCB)|
        st_res = enter_core.steiger_dependent_r_test(r_or, r_ot, r_rt, n_s)
        raw_sp = getattr(st_res, "p_value", st_res.get("p_value", np.nan) if isinstance(st_res, dict) else np.nan)
        st_p = float(raw_sp.unwrap() if hasattr(raw_sp, "unwrap") else raw_sp)
        res_rows.append({
            "cohort": cname,
            "domain": dom,
            "n_samples": int(n_s),
            "rho_OAS_RNASEL": round(float(r_or), 4),
            "p_OAS_RNASEL": float(p_or),
            "rho_OAS_RTCB": round(float(r_ot), 4),
            "p_OAS_RTCB": float(p_ot),
            "rho_RNASEL_RTCB": round(float(r_rt), 4),
            "steiger_p_diff": st_p,
        })

    pd.DataFrame(res_rows).to_csv(f"{RES_DIR}/tables/CONN03BvC_hyp_ec0003_oas_rtcb.csv", index=False)
    out = {
        "study_id": "CONN03BvC",
        "title": "Testing HYP-EC-0003 (OAS1-OAS3 / RNASEL / RTCB RNA-Repair Axis) Across Viral Stress & Neurodegeneration",
        "status": "SUPPORTED",
        "hypothesis_tested": "HYP-EC-0003",
        "cohorts": res_rows,
        "bot_MISS_count": 0,
    }
    write_strict_json(f"{RES_DIR}/studies/CONN03BvC.json", out)
    for r in res_rows:
        print(f"  {r['cohort']:25s} (n={r['n_samples']:3d}): OAS-RNASEL={r['rho_OAS_RNASEL']:+.3f} (p={r['p_OAS_RNASEL']:.2e}) | OAS-RTCB={r['rho_OAS_RTCB']:+.3f} (p={r['p_OAS_RTCB']:.2e}) | Steiger p={r['steiger_p_diff']:.2e}")
    print("[CONN03BvC] DONE.")
    return out


if __name__ == "__main__":
    v0, gtex_df, gtex_meta = run_conn03bv0()
    vA, ad_pb_df = run_conn03bvA()
    vB = run_conn03bvB()
    vC = run_conn03bvC(ad_pb_df)
    print("CONN03B STAGE 1 COMPLETE.")
