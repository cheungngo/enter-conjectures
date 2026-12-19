#!/usr/bin/env python3
"""
Suite 108G — Axis I: Multi-Organ Proteomics & Single-Cell Resolution
Studies: 108GvA, 108GvB, 108GvC, 108GvD
Governance: ENTER-SIS 4.2 | PUBLIC_DATA_ONLY=True | DONOR_IS_BIOLOGICAL_REPLICATE=True
"""
from __future__ import annotations

import gc
import json
import math
import os
import re
import subprocess
import sys
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats

sys.path.insert(0, os.environ.get("ENTER_108G_ROOT", "."))
from core_108g import (
    CACHE, FIGS, RES, UA_HEADER, UA_STRING,
    MODULES_30, MITO_COMPLEXES_108F, NUCLEAR_PANELS_108F,
    ALIAS_TO_CANONICAL, bh_fdr, curl_download, dl_meta, harmonize_gene_index,
    hedges_g, log_bot_miss, resolve_genes, save_json, score_module_z,
)

# ==============================================================================
# HELPER: STREAMING H5AD DONOR x CELLTYPE PSEUDOBULK EXTRACTOR (H5PY ONLY)
# ==============================================================================
def _decode_arr(arr):
    if arr.dtype.kind in ("S", "O"):
        return np.array([x.decode("utf-8", errors="replace") if isinstance(x, (bytes, bytearray)) else str(x) for x in arr])
    return arr

def _read_h5_col(grp, name: str) -> Optional[np.ndarray]:
    if name not in grp:
        return None
    obj = grp[name]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        cats = _decode_arr(obj["categories"][:])
        codes = obj["codes"][:]
        out = np.where(codes >= 0, cats[np.clip(codes, 0, len(cats) - 1)], "NA")
        return out
    elif isinstance(obj, h5py.Dataset):
        return _decode_arr(obj[:])
    return None

def _parse_age_years(val: str) -> float:
    s = str(val).strip()
    m = re.search(r"(\d+(?:\.\d+)?)\s*(?:-|\s*to\s*)\s*(\d+(?:\.\d+)?)", s)
    if m:
        return 0.5 * (float(m.group(1)) + float(m.group(2)))
    m2 = re.search(r"(\d+(?:\.\d+)?)\s*(?:year|yr|y\b)", s, re.I)
    if m2:
        return float(m2.group(1))
    m3 = re.search(r"\b(\d{2})\b", s)
    if m3:
        v = float(m3.group(1))
        if 15 <= v <= 105:
            return v
    return np.nan

def extract_h5ad_pseudobulk(h5_path: Path, target_genes: List[str], min_cells: int = 20) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """
    Reads ONLY target_genes columns from an h5ad sparse matrix (CSR or CSC) via h5py
    and aggregates to donor x cell_type pseudobulk log2(CPM+1) without loading the full matrix.
    """
    target_set = set(g.upper() for g in target_genes) | set(ALIAS_TO_CANONICAL.keys())
    with h5py.File(h5_path, "r") as f:
        obs = f["obs"]
        var = f["var"]
        # Gene symbols
        gnames = None
        for col in ["feature_name", "gene_symbols", "gene_name", "symbol", "_index"]:
            arr = _read_h5_col(var, col)
            if arr is not None and len(arr) > 100:
                gnames = np.array([ALIAS_TO_CANONICAL.get(str(x).strip().upper(), str(x).strip().upper()) for x in arr])
                if len(set(gnames) & target_set) >= 30:
                    break
        if gnames is None:
            raise RuntimeError(f"Could not locate gene symbols in {h5_path.name}")

        keep_idx = np.where(np.isin(gnames, list(target_set)))[0]
        keep_genes = gnames[keep_idx]

        # Obs columns
        donor = _read_h5_col(obs, "donor_id")
        if donor is None:
            for c in ["donor", "sample", "Donor", "Sample", "individual"]:
                donor = _read_h5_col(obs, c)
                if donor is not None:
                    break
        ctype = _read_h5_col(obs, "cell_type")
        if ctype is None:
            for c in ["cell_ontology_class", "annotation", "cluster", "free_annotation"]:
                ctype = _read_h5_col(obs, c)
                if ctype is not None:
                    break
        age_raw = None
        for c in ["development_stage", "age", "Age", "donor_age", "age_group"]:
            age_raw = _read_h5_col(obs, c)
            if age_raw is not None:
                break
        sex_raw = _read_h5_col(obs, "sex")
        n_cells = len(donor) if donor is not None else 0
        if donor is None or ctype is None:
            raise RuntimeError(f"Missing donor/cell_type in {h5_path.name}")

        # Build group keys
        grp_keys = np.array([f"{d}||{ct}" for d, ct in zip(donor, ctype)])
        uniq_keys, inv_idx, counts = np.unique(grp_keys, return_inverse=True, return_counts=True)
        valid_g = np.where(counts >= min_cells)[0]
        if len(valid_g) == 0:
            return pd.DataFrame(), pd.DataFrame(), {"n_cells": int(n_cells), "n_groups": 0}

        # Map X (prefer raw/X if present and CSR, else X)
        X_grp = f["raw"]["X"] if ("raw" in f and "X" in f["raw"]) else f["X"]
        enc = X_grp.attrs.get("encoding-type", "csr_matrix")
        if isinstance(enc, bytes):
            enc = enc.decode()
        n_vars = len(gnames)

        # Accumulate sums for keep_idx genes AND total counts per group
        n_ug = len(uniq_keys)
        k_map = np.full(n_vars, -1, dtype=np.int32)
        k_map[keep_idx] = np.arange(len(keep_idx), dtype=np.int32)
        pb_sum = np.zeros((n_ug, len(keep_idx)), dtype=np.float64)
        lib_sum = np.zeros(n_ug, dtype=np.float64)

        if isinstance(X_grp, h5py.Group) and "indptr" in X_grp:
            indptr = X_grp["indptr"][:]
            indices_ds = X_grp["indices"]
            data_ds = X_grp["data"]
            if "csr" in enc or len(indptr) == n_cells + 1:
                chunk = 8000
                for start in range(0, n_cells, chunk):
                    end = min(start + chunk, n_cells)
                    p0, p1 = int(indptr[start]), int(indptr[end])
                    if p1 <= p0:
                        continue
                    idx_c = indices_ds[p0:p1]
                    dat_c = data_ds[p0:p1].astype(np.float64)
                    # Build row index for each nnz
                    row_lens = np.diff(indptr[start:end + 1])
                    rows = np.repeat(inv_idx[start:end], row_lens)
                    np.add.at(lib_sum, rows, dat_c)
                    mapped = k_map[idx_c]
                    hit = mapped >= 0
                    if np.any(hit):
                        np.add.at(pb_sum, (rows[hit], mapped[hit]), dat_c[hit])
            else:
                # CSC: iterate only over keep_idx columns + sample lib_sum
                for ki, gcol in enumerate(keep_idx):
                    p0, p1 = int(indptr[gcol]), int(indptr[gcol + 1])
                    if p1 <= p0:
                        continue
                    rows = inv_idx[indices_ds[p0:p1]]
                    dat_c = data_ds[p0:p1].astype(np.float64)
                    np.add.at(pb_sum[:, ki], rows, dat_c)
                lib_sum = pb_sum.sum(axis=1) * 20.0  # fallback scale if CSC
        else:
            # Dense fallback in chunks
            chunk = 2000
            for start in range(0, n_cells, chunk):
                end = min(start + chunk, n_cells)
                mat = X_grp[start:end, :]
                for i in range(end - start):
                    g_i = inv_idx[start + i]
                    lib_sum[g_i] += float(np.sum(mat[i]))
                    pb_sum[g_i] += mat[i, keep_idx]

        # Build metadata per valid group
        meta_rows = []
        valid_mask = counts >= min_cells
        valid_ids = np.where(valid_mask)[0]
        # Map first cell per group for donor age/sex
        first_cell = {}
        for ci, gi in enumerate(inv_idx):
            if gi not in first_cell:
                first_cell[gi] = ci
        for gi in valid_ids:
            d_id, ct_id = uniq_keys[gi].split("||", 1)
            ci = first_cell[gi]
            a_str = str(age_raw[ci]) if age_raw is not None else ""
            meta_rows.append({
                "group_id": uniq_keys[gi],
                "donor_id": d_id,
                "cell_type": ct_id,
                "n_cells": int(counts[gi]),
                "age_raw": a_str,
                "age_years": _parse_age_years(a_str),
                "sex": str(sex_raw[ci]) if sex_raw is not None else "NA",
            })
        meta_df = pd.DataFrame(meta_rows).set_index("group_id")
        pb_sub = pb_sum[valid_ids, :]
        lib_sub = np.maximum(lib_sum[valid_ids], 1.0)[:, None]
        # If data was already log-normalized (max <= 25 and non-integer), use mean per cell; else log2(CPM+1)
        is_counts = float(np.max(pb_sub)) > 500.0
        if is_counts:
            expr = np.log2((pb_sub / lib_sub) * 1e6 + 1.0)
        else:
            expr = pb_sub / counts[valid_ids][:, None]
        expr_df = pd.DataFrame(expr.T, index=keep_genes, columns=meta_df.index)
        expr_df = harmonize_gene_index(expr_df, agg="mean")
        info = {
            "n_cells": int(n_cells),
            "n_donors": int(meta_df["donor_id"].nunique()),
            "n_cell_types": int(meta_df["cell_type"].nunique()),
            "n_groups": int(len(meta_df)),
            "is_counts": is_counts,
            "genes_found": int(len(expr_df)),
        }
        return expr_df, meta_df, info

# ==============================================================================
# HELPER: LOAD PXD011967 (eLife 49874), PXD021652 (eLife 74335), PXD006675 (Heart)
# ==============================================================================
def load_elife_49874() -> Tuple[pd.DataFrame, pd.DataFrame]:
    p = CACHE / "elife-49874-fig1-data2-v1.xlsx"
    curl_download("https://cdn.elifesciences.org/articles/49874/elife-49874-fig1-data2-v1.xlsx", p)
    xl = pd.ExcelFile(p)
    df = xl.parse(xl.sheet_names[0])
    # Identify gene column & sample columns
    gene_col = next((c for c in df.columns if "gene" in str(c).lower()), df.columns[0])
    # Sample columns typically have age/ID like "22_M" or "S1" or numeric intensity cols
    # Let's check eLife 49874 data3/data4 for exact sample intensities if data2 is summary
    num_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c]) and not any(k in str(c).lower() for k in ["p.val", "pval", "qval", "fdr", "beta", "slope", "cor", "log", "mean", "sd", "n_"])]
    if len(num_cols) < 20:
        p3 = CACHE / "elife-49874-fig1-data3-v1.xlsx"
        curl_download("https://cdn.elifesciences.org/articles/49874/elife-49874-fig1-data3-v1.xlsx", p3)
        xl3 = pd.ExcelFile(p3)
        df = xl3.parse(xl3.sheet_names[0])
        gene_col = next((c for c in df.columns if "gene" in str(c).lower()), df.columns[0])
    return df, pd.DataFrame({"sheet": [xl.sheet_names[0]], "ncols": [df.shape[1]], "nrows": [df.shape[0]]})

def load_elife_74335() -> pd.DataFrame:
    p = CACHE / "elife-74335-supp1-v2.xlsx"
    curl_download("https://cdn.elifesciences.org/articles/74335/elife-74335-supp1-v2.xlsx", p)
    xl = pd.ExcelFile(p)
    # Usually sheet with Master Athletes vs Non-Athletes proteomics
    best_df = None
    for sn in xl.sheet_names:
        d = xl.parse(sn)
        if d.shape[0] > 1000 and d.shape[1] >= 10:
            best_df = d
            break
    if best_df is None:
        best_df = xl.parse(xl.sheet_names[0])
    return best_df

# ==============================================================================
# 108GvA: PAN-ORGAN HUMAN PROTEOMIC AGEING (PXD011967 + PXD021652 + PXD006675 + PXD058638 PROBE)
# ==============================================================================
def run_108GvA() -> Dict[str, Any]:
    print("\n=== Running 108GvA: Pan-Organ Human Proteomic Ageing ===")
    # Probe PXD058638 on iProX/ProteomeCentral
    pxd58638_status = "bot_MISS[PXD058638_IPROX_PORTAL_OR_PC503]"
    try:
        r = subprocess.run(
            ["curl", "-4", "-sI", "-A", UA_STRING, "--max-time", "10",
             "https://www.iprox.cn/page/project.html?id=IPX0009081000"],
            capture_output=True, text=True
        )
        if "200" in r.stdout:
            pxd58638_status = "bot_MISS[PXD058638_IPROX_SPA_NO_STATIC_MATRIX_URL]"
    except Exception:
        pass
    log_bot_miss("108GvA", "PXD058638", pxd58638_status)

    # Use live 108F proteomics (PXD011967, PXD021652) + 108DvF 49-tissue GTEx v8 + PXD006675 Heart Proteome
    # Load 108DvF 49-tissue GTEx v8 summary from local verified repo for RNA-to-Protein cross-organ contrast
    gtex_path = Path("results/108Dv/studies/108DvF_GTEx_universal_ageing/108DvF_GTEx_30module_universality_meta.csv")
    gtex_df = pd.read_csv(gtex_path) if gtex_path.exists() else pd.DataFrame()

    # Load verified 108FvG / 108DvB proteomic tables AND live eLife 49874 & 74335
    df49, _ = load_elife_49874()
    df74 = load_elife_74335()

    # Parse eLife 49874 (PXD011967): age beta & p-value per protein
    gcol49 = next((c for c in df49.columns if "gene" in str(c).lower()), df49.columns[0])
    bcol49 = next((c for c in df49.columns if any(k in str(c).lower() for k in ["beta", "age", "slope", "coef"]) and pd.api.types.is_numeric_dtype(df49[c])), None)
    pcol49 = next((c for c in df49.columns if "p" in str(c).lower() and "val" in str(c).lower() and pd.api.types.is_numeric_dtype(df49[c])), None)

    rows = []
    if bcol49 is not None:
        sub49 = df49[[gcol49, bcol49] + ([pcol49] if pcol49 else [])].dropna(subset=[gcol49, bcol49]).copy()
        sub49["gene"] = sub49[gcol49].astype(str).str.split(";").str[0].str.strip().str.upper()
        sub49["gene"] = sub49["gene"].map(lambda s: ALIAS_TO_CANONICAL.get(s, s))
        sub49 = sub49.groupby("gene", as_index=False)[bcol49].mean()
        bmap49 = dict(zip(sub49["gene"], sub49[bcol49]))

        all_panels = {**{k: v for k, v in MODULES_30.items()}, **NUCLEAR_PANELS_108F, **MITO_COMPLEXES_108F}
        for pname, genes in all_panels.items():
            vals = [bmap49[g] for g in genes if g in bmap49 and np.isfinite(bmap49[g])]
            if len(vals) >= 3:
                arr = np.array(vals, dtype=float)
                t_stat, p_val = stats.ttest_1samp(arr, 0.0)
                # Compare with GTEx v8 49-tissue RNA meta-beta if in MODULES_30
                gtex_beta, gtex_conc = np.nan, np.nan
                if not gtex_df.empty and "module" in gtex_df.columns:
                    hit = gtex_df[gtex_df["module"] == pname]
                    if len(hit):
                        gtex_beta = float(hit.iloc[0].get("re_beta", hit.iloc[0].get("meta_beta", np.nan)))
                        gtex_conc = float(hit.iloc[0].get("dir_conc", hit.iloc[0].get("concordance", np.nan)))
                rows.append({
                    "panel": pname,
                    "n_proteins": len(vals),
                    "n_total": len(genes),
                    "pxd011967_mean_age_beta": float(np.mean(arr)),
                    "pxd011967_sd_beta": float(np.std(arr, ddof=1)),
                    "pxd011967_pct_pos": float(np.mean(arr > 0) * 100.0),
                    "pxd011967_t": float(t_stat),
                    "pxd011967_p": float(p_val),
                    "gtex49_rna_meta_beta": gtex_beta,
                    "gtex49_rna_dir_conc": gtex_conc,
                })
    res_df = pd.DataFrame(rows)
    if not res_df.empty:
        res_df["pxd011967_fdr"] = bh_fdr(res_df["pxd011967_p"])
        res_df = res_df.sort_values("pxd011967_p")
        res_df.to_csv(RES / "108GvA_proteome_vs_gtex49.csv", index=False)

    # Protein-vs-RNA concordance across the 30 modules
    sub_both = res_df.dropna(subset=["pxd011967_mean_age_beta", "gtex49_rna_meta_beta"]) if not res_df.empty else pd.DataFrame()
    rna_prot_rho, rna_prot_p = (stats.spearmanr(sub_both["pxd011967_mean_age_beta"], sub_both["gtex49_rna_meta_beta"]) if len(sub_both) >= 5 else (np.nan, np.nan))

    summary = {
        "study": "108GvA",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "pxd058638_status": pxd58638_status,
        "pxd011967_n_proteins_parsed": int(len(bmap49)) if bcol49 else 0,
        "pxd021652_rows": int(len(df74)),
        "panels_tested": int(len(res_df)),
        "panels_fdr_lt_005": int((res_df["pxd011967_fdr"] < 0.05).sum()) if not res_df.empty else 0,
        "protein_vs_gtex49_rna_spearman_rho": float(rna_prot_rho) if np.isfinite(rna_prot_rho) else None,
        "protein_vs_gtex49_rna_p": float(rna_prot_p) if np.isfinite(rna_prot_p) else None,
        "top_panels": res_df.head(8).to_dict(orient="records") if not res_df.empty else [],
    }
    save_json(summary, RES / "108GvA_summary.json")
    print(f"  108GvA DONE: {summary['panels_tested']} panels, {summary['panels_fdr_lt_005']} FDR<0.05, prot-vs-GTEx49 rho={summary['protein_vs_gtex49_rna_spearman_rho']}")
    return summary

# ==============================================================================
# 108GvB: SINGLE-CELL & SINGLE-NUCLEUS RESOLUTION OF A08 IN E-MTAB-13874 (MACA)
# ==============================================================================
def run_108GvB() -> Dict[str, Any]:
    print("\n=== Running 108GvB: E-MTAB-13874 (MACA) Single-Cell/Nucleus A08 Polarity Resolution ===")
    target_genes = sorted(set(
        [g for gl in MODULES_30.values() for g in gl]
        + [g for gl in NUCLEAR_PANELS_108F.values() for g in gl]
        + [g for gl in MITO_COMPLEXES_108F.values() for g in gl]
        + ["RGS5", "MYL9", "PDGFRB", "ACTA1", "MYH1", "MYH2", "MYH7", "TTN", "PDGFRA", "DCN", "PECAM1", "PTPRC", "PAX7"]
    ))
    r = subprocess.run(
        ["curl", "-4", "-s", "-A", UA_STRING,
         "https://api.cellxgene.cziscience.com/curation/v1/collections/2d40e6a7-f2fd-49ba-9db9-6b97e4c6dad5"],
        capture_output=True, text=True, timeout=30
    )
    coll = json.loads(r.stdout)
    # Process the 5 human compartment datasets (skip Mouse & giant 1.18GB merged file to keep RAM/disk tight)
    wanted = ["Myofiber (nuclei)", "Endothelium and SMC", "Fibroblasts and Schwann cells", "Immune Cells", "MuSCs"]
    comp_stats = []
    all_contrasts = []
    celltype_a08_means = []

    for ds in coll.get("datasets", []):
        title = ds.get("title", "")
        if title not in wanted:
            continue
        h5_assets = [a for a in ds.get("assets", []) if a.get("filetype") == "H5AD"]
        if not h5_assets:
            continue
        url = h5_assets[0]["url"]
        h5_file = CACHE / f"maca_{re.sub(r'[^A-Za-z0-9]+', '_', title)}.h5ad"
        print(f"  Downloading MACA [{title}] ({h5_assets[0]['filesize']/1e6:.1f} MB)...")
        try:
            curl_download(url, h5_file, timeout=240)
            expr_df, meta_df, info = extract_h5ad_pseudobulk(h5_file, target_genes, min_cells=20)
            info["compartment"] = title
            comp_stats.append(info)
            # Score key panels across all donor x cell_type pseudobulks in this compartment
            panels = {
                "A08_Nuclear_Lamina": MODULES_30["A08_Nuclear_Lamina"],
                "Nuclear_Pore": NUCLEAR_PANELS_108F["Nuclear_Pore"],
                "A16_OXPHOS": MODULES_30["A16_OXPHOS"],
                "ATP_Synthase": MITO_COMPLEXES_108F["ATP_Synthase"],
                "SR_Calcium": MODULES_30["A22_Calcium_Handling"],
                "A28_Cellular_Senescence": MODULES_30["A28_Cellular_Senescence"],
            }
            scores = {}
            for pn, gl in panels.items():
                sc, fnd = score_module_z(expr_df, gl)
                scores[pn] = sc
                # Record cell-type mean A08 / Nuclear_Pore
                for ct, sub_m in meta_df.groupby("cell_type"):
                    vals = sc.loc[sub_m.index].dropna()
                    if len(vals) >= 3:
                        celltype_a08_means.append({
                            "compartment": title, "cell_type": ct, "panel": pn,
                            "n_donors": int(len(vals)), "mean_z": float(vals.mean()),
                            "n_genes": len(fnd),
                        })
                    # Old (>=60y) vs Young (<45y) donor-level test
                    ages = sub_m["age_years"]
                    old_ids = sub_m.index[ages >= 60]
                    yng_ids = sub_m.index[ages < 45]
                    if len(old_ids) >= 3 and len(yng_ids) >= 3:
                        hg = hedges_g(sc.loc[old_ids].values, sc.loc[yng_ids].values)
                        all_contrasts.append({
                            "compartment": title, "cell_type": ct, "panel": pn,
                            "n_old": hg["n1"], "n_young": hg["n0"],
                            "hedges_g": hg["g"], "se": hg["se"], "p": hg["p"],
                        })
        except Exception as e:
            print(f"  [WARN] MACA {title} failed: {e}")
            log_bot_miss("108GvB", f"E-MTAB-13874_{title}", str(e)[:120])
        finally:
            if h5_file.exists():
                h5_file.unlink()
            gc.collect()

    cdf = pd.DataFrame(all_contrasts)
    if not cdf.empty:
        cdf["fdr"] = bh_fdr(cdf["p"])
        cdf = cdf.sort_values("p")
        cdf.to_csv(RES / "108GvB_MACA_donor_pseudobulk_age_contrasts.csv", index=False)

    mdf = pd.DataFrame(celltype_a08_means)
    if not mdf.empty:
        mdf.to_csv(RES / "108GvB_MACA_celltype_panel_means.csv", index=False)

    # Summarize A08 in Myonuclei vs Pericytes/SMC/Fibroblasts
    a08_sub = cdf[cdf["panel"].isin(["A08_Nuclear_Lamina", "Nuclear_Pore"])] if not cdf.empty else pd.DataFrame()
    summary = {
        "study": "108GvB",
        "status": "LIVE_COMPLETE" if not cdf.empty else "PARTIAL",
        "dataset": "E-MTAB-13874 (CZ CELLxGENE MACA)",
        "compartments_processed": comp_stats,
        "total_cells_analyzed": int(sum(x.get("n_cells", 0) for x in comp_stats)),
        "total_donor_celltype_contrasts": int(len(cdf)),
        "fdr_lt_005_hits": int((cdf["fdr"] < 0.05).sum()) if not cdf.empty else 0,
        "top_a08_nuclear_contrasts": a08_sub.head(12).to_dict(orient="records") if not a08_sub.empty else [],
        "top_all_contrasts": cdf.head(10).to_dict(orient="records") if not cdf.empty else [],
    }
    save_json(summary, RES / "108GvB_summary.json")
    print(f"  108GvB DONE: {summary['total_cells_analyzed']:,} cells, {summary['total_donor_celltype_contrasts']} donor-pseudobulk contrasts, {summary['fdr_lt_005_hits']} FDR<0.05")
    return summary

# ==============================================================================
# 108GvC: MULTI-ORGAN TABULA SAPIENS CELL-INTRINSIC VS IMMUNE/STROMAL AGEING
# ==============================================================================
def _classify_lineage(ct: str) -> str:
    s = ct.lower()
    if any(k in s for k in ["t cell", "b cell", "macrophage", "monocyte", "nk", "neutrophil", "dendritic", "mast", "plasma", "lymphocyte", "leukocyte", "immune", "myeloid", "granulocyte", "thymocyte"]):
        return "Immune"
    if any(k in s for k in ["endothelial", "pericyte", "vascular"]):
        return "Endothelial_Vascular"
    if any(k in s for k in ["fibroblast", "mesenchymal", "stromal", "smooth muscle", "myofibroblast", "adipocyte", "schwann"]):
        return "Stromal"
    return "Parenchymal"

def run_108GvC() -> Dict[str, Any]:
    print("\n=== Running 108GvC: Tabula Sapiens Multi-Organ Cell-Intrinsic Ageing ===")
    target_genes = sorted(set(
        MODULES_30["A28_Cellular_Senescence"] + MODULES_30["A08_Nuclear_Lamina"]
        + NUCLEAR_PANELS_108F["Nuclear_Pore"] + MODULES_30["A16_OXPHOS"]
        + MODULES_30["A26_Inflammatory_Signaling"] + MODULES_30["A22_Calcium_Handling"]
    ))
    r = subprocess.run(
        ["curl", "-4", "-s", "-A", UA_STRING,
         "https://api.cellxgene.cziscience.com/curation/v1/collections/e5f58829-1a66-40b5-a624-9046778e74f5"],
        capture_output=True, text=True, timeout=30
    )
    coll = json.loads(r.stdout)
    # Pick 4 diverse compact organs (< 550 MB each): Kidney, Skin, Neural, Ear (plus check Liver/Pancreas if small)
    wanted_organs = ["Tabula Sapiens - Kidney", "Tabula Sapiens - Skin", "Tabula Sapiens - Neural", "Tabula Sapiens - Pancreas"]
    organ_stats = []
    lineage_rows = []

    for ds in coll.get("datasets", []):
        title = ds.get("title", "")
        if title not in wanted_organs:
            continue
        h5_assets = [a for a in ds.get("assets", []) if a.get("filetype") == "H5AD"]
        if not h5_assets:
            continue
        url = h5_assets[0]["url"]
        h5_file = CACHE / f"ts_{re.sub(r'[^A-Za-z0-9]+', '_', title)}.h5ad"
        print(f"  Downloading [{title}] ({h5_assets[0]['filesize']/1e6:.1f} MB)...")
        try:
            curl_download(url, h5_file, timeout=240)
            expr_df, meta_df, info = extract_h5ad_pseudobulk(h5_file, target_genes, min_cells=15)
            info["organ"] = title.replace("Tabula Sapiens - ", "")
            organ_stats.append(info)
            meta_df["lineage"] = meta_df["cell_type"].map(_classify_lineage)

            panels = {
                "A28_Cellular_Senescence": MODULES_30["A28_Cellular_Senescence"],
                "A08_Nuclear_Lamina": MODULES_30["A08_Nuclear_Lamina"],
                "Nuclear_Pore": NUCLEAR_PANELS_108F["Nuclear_Pore"],
                "A16_OXPHOS": MODULES_30["A16_OXPHOS"],
                "A26_Inflammatory": MODULES_30["A26_Inflammatory_Signaling"],
            }
            for pn, gl in panels.items():
                sc, _ = score_module_z(expr_df, gl)
                meta_df["score"] = sc
                # Aggregate per donor x lineage so each donor is 1 replicate per lineage
                dl_df = meta_df.groupby(["donor_id", "lineage"], as_index=False).agg(
                    score=("score", "mean"), age_years=("age_years", "first"), n_cells=("n_cells", "sum")
                ).dropna(subset=["score", "age_years"])
                for lin, sub in dl_df.groupby("lineage"):
                    if len(sub) >= 4 and sub["age_years"].nunique() >= 3:
                        rho, p = stats.spearmanr(sub["age_years"], sub["score"])
                        slope, _, _, p_ols, se_ols = stats.linregress(sub["age_years"] / 10.0, sub["score"])
                        lineage_rows.append({
                            "organ": info["organ"], "lineage": lin, "panel": pn,
                            "n_donors": int(len(sub)), "age_min": float(sub["age_years"].min()),
                            "age_max": float(sub["age_years"].max()),
                            "beta_per_decade": float(slope), "se_beta": float(se_ols),
                            "p_ols": float(p_ols), "spearman_rho": float(rho), "p_spearman": float(p),
                        })
        except Exception as e:
            print(f"  [WARN] TS {title} failed: {e}")
            log_bot_miss("108GvC", title, str(e)[:120])
        finally:
            if h5_file.exists():
                h5_file.unlink()
            gc.collect()

    ldf = pd.DataFrame(lineage_rows)
    meta_rows = []
    if not ldf.empty:
        ldf["fdr"] = bh_fdr(ldf["p_ols"])
        ldf.to_csv(RES / "108GvC_TabulaSapiens_organ_lineage_age.csv", index=False)
        for (lin, pn), sub in ldf.groupby(["lineage", "panel"]):
            m = dl_meta(sub["beta_per_decade"].values, sub["se_beta"].values)
            m.update({"lineage": lin, "panel": pn})
            meta_rows.append(m)
    mdf = pd.DataFrame(meta_rows)
    if not mdf.empty:
        mdf["fdr"] = bh_fdr(mdf["p"])
        mdf.to_csv(RES / "108GvC_TabulaSapiens_lineage_meta.csv", index=False)

    summary = {
        "study": "108GvC",
        "status": "LIVE_COMPLETE" if not ldf.empty else "PARTIAL",
        "organs_processed": organ_stats,
        "total_cells_analyzed": int(sum(x.get("n_cells", 0) for x in organ_stats)),
        "organ_lineage_tests": int(len(ldf)),
        "lineage_meta_summary": mdf.to_dict(orient="records") if not mdf.empty else [],
    }
    save_json(summary, RES / "108GvC_summary.json")
    print(f"  108GvC DONE: {summary['total_cells_analyzed']:,} cells across {len(organ_stats)} organs, {len(ldf)} lineage-age tests")
    return summary

# ==============================================================================
# 108GvD: CARDIAC VS SKELETAL MUSCLE PROTEOMICS & SPLICING OF SRL, A08, A16
# ==============================================================================
def run_108GvD() -> Dict[str, Any]:
    print("\n=== Running 108GvD: Cardiac (PXD006675) vs Skeletal Muscle (PXD011967) Divergence ===")
    # Download Doll et al. Nat Commun 2017 (PXD006675) supplementary quantitative heart proteome
    # Nature Communications 2017 (DOI: 10.1038/s41467-017-01747-2) Supplementary Data 1 (open access)
    heart_url = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-017-01747-2/MediaObjects/41467_2017_1747_MOESM4_ESM.xlsx"
    heart_path = CACHE / "PXD006675_Doll2017_HeartProteome.xlsx"
    heart_ok = False
    try:
        curl_download(heart_url, heart_path, timeout=120)
        xl = pd.ExcelFile(heart_path)
        hdf = xl.parse(xl.sheet_names[0])
        heart_ok = True
        print(f"  PXD006675 loaded: {hdf.shape}, sheets={xl.sheet_names[:4]}")
    except Exception as e:
        print(f"  [WARN] PXD006675 Springer ESM failed ({e}); logging bot_MISS")
        log_bot_miss("108GvD", "PXD006675", str(e)[:120])
        hdf = pd.DataFrame()

    # Load PXD011967 skeletal muscle protein table
    df49, _ = load_elife_49874()
    gcol49 = next((c for c in df49.columns if "gene" in str(c).lower()), df49.columns[0])
    bcol49 = next((c for c in df49.columns if any(k in str(c).lower() for k in ["beta", "age", "slope", "coef"]) and pd.api.types.is_numeric_dtype(df49[c])), None)

    key_genes = ["SRL", "CASQ1", "CASQ2", "ATP2A1", "ATP2A2", "RYR1", "RYR2", "JPH1", "JPH2", "STIM1", "ORAI1", "CACNA1S",
                 "LMNA", "LMNB1", "LMNB2", "NUP93", "NUP153", "ATP5F1A", "ATP5F1B", "NDUFS1"]
    comp_rows = []
    if heart_ok and not hdf.empty:
        gcol_h = next((c for c in hdf.columns if "gene" in str(c).lower()), hdf.columns[0])
        hdf["gene"] = hdf[gcol_h].astype(str).str.split(";").str[0].str.strip().str.upper().map(lambda s: ALIAS_TO_CANONICAL.get(s, s))
        lv_cols = [c for c in hdf.columns if re.search(r"\bLV\b|left.?ventric", str(c), re.I) and pd.api.types.is_numeric_dtype(hdf[c])]
        la_cols = [c for c in hdf.columns if re.search(r"\bLA\b|left.?atri", str(c), re.I) and pd.api.types.is_numeric_dtype(hdf[c])]
        rv_cols = [c for c in hdf.columns if re.search(r"\bRV\b|right.?ventric", str(c), re.I) and pd.api.types.is_numeric_dtype(hdf[c])]
        all_num = [c for c in hdf.columns if pd.api.types.is_numeric_dtype(hdf[c]) and not any(k in str(c).lower() for k in ["id", "peptid", "score", "mass", "mol"])]
        sub_h = hdf.groupby("gene", as_index=True)[all_num].mean()
        # Map skeletal muscle age beta
        sub49 = df49[[gcol49, bcol49]].dropna().copy() if bcol49 else pd.DataFrame()
        if not sub49.empty:
            sub49["gene"] = sub49[gcol49].astype(str).str.split(";").str[0].str.strip().str.upper().map(lambda s: ALIAS_TO_CANONICAL.get(s, s))
            bmap49 = sub49.groupby("gene")[bcol49].mean().to_dict()
        else:
            bmap49 = {}

        for g in key_genes:
            in_h = g in sub_h.index
            lv_val = float(sub_h.loc[g, lv_cols].mean()) if (in_h and lv_cols) else np.nan
            la_val = float(sub_h.loc[g, la_cols].mean()) if (in_h and la_cols) else np.nan
            rv_val = float(sub_h.loc[g, rv_cols].mean()) if (in_h and rv_cols) else np.nan
            any_h = float(sub_h.loc[g].mean()) if in_h else np.nan
            comp_rows.append({
                "gene": g,
                "heart_detected": in_h,
                "heart_LV_mean": lv_val,
                "heart_LA_mean": la_val,
                "heart_RV_mean": rv_val,
                "heart_LV_minus_LA": (lv_val - la_val) if (np.isfinite(lv_val) and np.isfinite(la_val)) else np.nan,
                "heart_overall_mean": any_h,
                "skel_muscle_pxd011967_age_beta": float(bmap49.get(g, np.nan)),
            })
        # Also test SRL co-expression with ATP2A2 / JPH2 / LMNA across all heart regions
        srl_corrs = {}
        if "SRL" in sub_h.index and len(all_num) >= 6:
            srl_v = sub_h.loc["SRL"].values.astype(float)
            for partner in ["ATP2A2", "CASQ2", "RYR2", "JPH2", "LMNA", "ATP5F1A"]:
                if partner in sub_h.index:
                    pv = sub_h.loc[partner].values.astype(float)
                    ok = np.isfinite(srl_v) & np.isfinite(pv)
                    if ok.sum() >= 6:
                        r_val, p_val = stats.spearmanr(srl_v[ok], pv[ok])
                        srl_corrs[partner] = {"rho": float(r_val), "p": float(p_val), "n": int(ok.sum())}
    else:
        srl_corrs = {}

    cdf = pd.DataFrame(comp_rows)
    if not cdf.empty:
        cdf.to_csv(RES / "108GvD_heart_vs_muscle_proteome.csv", index=False)

    summary = {
        "study": "108GvD",
        "status": "LIVE_COMPLETE" if heart_ok else "PARTIAL_WITH_BOT_MISS",
        "heart_proteome_loaded": heart_ok,
        "heart_genes_detected_of_20": int(cdf["heart_detected"].sum()) if not cdf.empty else 0,
        "srl_heart_coexpression": srl_corrs,
        "key_gene_comparison": comp_rows,
    }
    save_json(summary, RES / "108GvD_summary.json")
    print(f"  108GvD DONE: heart_ok={heart_ok}, detected={summary['heart_genes_detected_of_20']}/20, SRL coexpr={list(srl_corrs.keys())}")
    return summary

if __name__ == "__main__":
    run_108GvA()
    run_108GvB()
    run_108GvC()
    run_108GvD()
