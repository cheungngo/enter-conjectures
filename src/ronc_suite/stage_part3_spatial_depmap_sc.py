#!/usr/bin/env python3
"""
Phase 3 Live Open-Access Staging for Suite rOnc_R1:
1. Repair/enrich IMvigor210 (SupplementaryTableS2 + Figure4signatures + rdata S4 slots),
   GSE315782 SomaScan v4.1 ADAT (88 CIPN patients x universe/neuro proteins),
   GSE124600 tissue methylomes (66 CRC/normal), and streamed GSE259312 cfDNA EM-seq ageing.
2. 6 Live 10x Genomics Spatial Visium Solid-Tumor Sections (Breast, Lung, CRC, Ovarian, Prostate, GBM):
   spot-level module scores, 1-hop Visium spatial Moran's I, bivariate spatial cross-correlation,
   spatial zone assignment, and ADC antigen Gini/CV heterogeneity vs housekeeping controls.
3. Live Single-Cell Atlases (streamed with immediate cleanup):
   - GSE132465 Lee 2020 CRC scRNA-seq (63,689 cells -> Patient x Class x Cell_type pseudobulk)
   - GSE176078 Wu 2021 Breast Cancer scRNA-seq (~100,064 cells -> Donor x Subtype x Celltype pseudobulk + matched bulk)
4. Broad DepMap 24Q4 (Model.csv + streamed CRISPRGeneEffect.csv across >1,100 cell lines)
   & Wellcome Sanger GDSC2 Release 8.5 (242,036 drug dose-response curves).
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import math
import re
import subprocess
import tarfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from ronc_suite.core_io import (
    AUX_PANELS,
    COMPLEX_V_LEGACY_MAP,
    ENTER_ONC_MODULES,
    USER_AGENT,
    all_core_symbols,
    curl4_download,
    resolve_paths,
    write_clean_csv,
    write_strict_json,
)
from ronc_suite.stage_part2_cohorts import load_universe_and_ncbi_map, normalize_sym


def gini_coeff(x: np.ndarray) -> float:
    v = np.sort(np.maximum(x[np.isfinite(x)], 0.0))
    n = len(v)
    if n < 2 or np.sum(v) <= 1e-12:
        return 0.0
    idx = np.arange(1, n + 1, dtype=np.float64)
    return float((2.0 * np.sum(idx * v)) / (n * np.sum(v)) - (n + 1.0) / n)


def repair_adat_imvigor_cfdna(cache_dir: Path, universe: Set[str]) -> None:
    geo_dir = cache_dir / "geo_cohorts"
    geo_dir.mkdir(parents=True, exist_ok=True)

    # 1. IMvigor210 whole-genome DE table + signature map
    curl4_download(
        "https://raw.githubusercontent.com/SiYangming/IMvigor210CoreBiologies/master/inst/tables/SupplementaryTableS2.csv",
        geo_dir / "IMvigor210_SuppTableS2_DE.csv", timeout=45,
    )
    curl4_download(
        "https://raw.githubusercontent.com/SiYangming/IMvigor210CoreBiologies/master/inst/tables/Figure4signatures.csv",
        geo_dir / "IMvigor210_Figure4signatures.csv", timeout=45,
    )
    print("  [OK] IMvigor210 urothelial anti-PD-L1 DE & signature tables staged")

    # 2. GSE315782 SomaLogic v4.1 ADAT proper parser (88 paclitaxel CIPN breast cancer samples x 7,596 aptamers)
    p_adat = geo_dir / "_315782_fix.adat.gz"
    if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315782/suppl/GSE315782_CIPN_Proteomics_rawdata.adat.gz", p_adat, timeout=90):
        with gzip.open(p_adat, "rt", errors="replace") as fh:
            lines = fh.readlines()
        p_adat.unlink(missing_ok=True)
        tbl_i = next((i for i, ln in enumerate(lines) if ln.startswith("^TABLE_BEGIN")), -1)
        if tbl_i >= 0:
            # Find the row below ^TABLE_BEGIN where EntrezGeneSymbol appears, and the row where sample header starts (e.g. PlateId)
            sym_row_toks: List[str] = []
            hdr_row_i = -1
            for j in range(tbl_i + 1, min(tbl_i + 30, len(lines))):
                toks = [t.strip().strip('"') for t in lines[j].rstrip("\r\n").split("\t")]
                non_empty = [t for t in toks if t]
                if non_empty and non_empty[0] == "EntrezGeneSymbol":
                    sym_row_toks = toks
                if toks and toks[0] == "PlateId":
                    hdr_row_i = j
                    break
            if hdr_row_i > 0 and sym_row_toks:
                hdr_toks = [t.strip().strip('"') for t in lines[hdr_row_i].rstrip("\r\n").split("\t")]
                # Sample metadata columns are non-empty in hdr_toks; protein columns are where sym_row_toks has gene symbols
                meta_idx = [k for k, h in enumerate(hdr_toks) if h]
                prot_idx_to_sym: Dict[int, str] = {}
                extra_neuro = {"NEFL", "NEFM", "NEFH", "GFAP", "UCHL1", "SARM1", "NAMPT", "NMNAT1", "NMNAT2", "IL6", "CXCL8", "CRP", "GDF15", "BDNF", "NGF", "NTRK1", "STMN2", "MAPT"}
                for k, raw_s in enumerate(sym_row_toks):
                    if not raw_s or raw_s == "EntrezGeneSymbol":
                        continue
                    s0 = raw_s.split("|")[0].split(" ")[0].strip().upper()
                    ns = normalize_sym(s0, universe) or (s0 if s0 in extra_neuro else None)
                    if ns:
                        prot_idx_to_sym[k] = ns
                recs = []
                for d_ln in lines[hdr_row_i + 1:]:
                    if not d_ln.strip():
                        continue
                    dtoks = [t.strip().strip('"') for t in d_ln.rstrip("\r\n").split("\t")]
                    if len(dtoks) < 35:
                        continue
                    rec: Dict[str, Any] = {hdr_toks[k]: dtoks[k] for k in meta_idx if k < len(dtoks)}
                    for k, gsym in prot_idx_to_sym.items():
                        if k < len(dtoks) and dtoks[k]:
                            try:
                                val = math.log2(max(float(dtoks[k]), 1e-3))
                                if gsym not in rec or val > rec[gsym]:
                                    rec[gsym] = round(val, 5)
                            except Exception:
                                pass
                    recs.append(rec)
                df_cipn = pd.DataFrame(recs)
                df_cipn.to_csv(geo_dir / "GSE315782_cipn_proteomics.csv.gz", index=False, compression="gzip")
                print(f"  [OK] GSE315782 SomaScan v4.1 CIPN proteomics repaired: {df_cipn.shape[0]} samples x {df_cipn.shape[1]} cols (NEFL={'NEFL' in df_cipn.columns})")

    # 3. GSE124600 66-sample CRC vs Normal Colon tissue MCTA-seq methylomes
    if not (geo_dir / "GSE124600_tissue66_cgi.csv.gz").exists():
        p_t = geo_dir / "_124600_tiss.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124600/suppl/GSE124600_MePM_of_tissues_v1.txt.gz", p_t, timeout=90):
            cgi_sums: Dict[str, np.ndarray] = {}
            cgi_cnts: Dict[str, int] = {}
            samps: List[str] = []
            with gzip.open(p_t, "rt", errors="replace") as fh:
                samps = fh.readline().rstrip("\r\n").split()[7:]
                n_s = len(samps)
                for line in fh:
                    toks = line.rstrip("\r\n").split()
                    if len(toks) < 7 + n_s:
                        continue
                    cid = f"{toks[0]}_CGI{toks[3]}"
                    vals = np.array([float(x) for x in toks[7:7 + n_s]], dtype=np.float64)
                    if cid not in cgi_sums:
                        cgi_sums[cid] = vals
                        cgi_cnts[cid] = 1
                    else:
                        cgi_sums[cid] += vals
                        cgi_cnts[cid] += 1
            p_t.unlink(missing_ok=True)
            ckeys = list(cgi_sums.keys())
            mat = np.vstack([cgi_sums[k] / cgi_cnts[k] for k in ckeys])
            top_i = np.argsort(np.nanvar(mat, axis=1))[::-1][:1500]
            df_t66 = pd.DataFrame(mat[top_i], index=[ckeys[i] for i in top_i], columns=samps)
            df_t66.index.name = "cgi_id"
            df_t66.to_csv(geo_dir / "GSE124600_tissue66_cgi.csv.gz", compression="gzip")
            print(f"  [OK] GSE124600 66-tissue CRC/Normal MCTA-seq: {df_t66.shape}")

    # 4. Stream first 150,000 CpGs of GSE259312 plasma cfDNA EM-seq via curl | zcat without downloading full file
    if not (geo_dir / "GSE259312_emseq_ageing.csv").exists():
        cmd = "curl -4 -fsSL --max-time 60 -A '" + USER_AGENT + "' 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE259nnn/GSE259312/suppl/GSE259312_Bismark_Methylated_rate.tsv.gz' | gzip -dc | head -n 120001"
        proc = subprocess.Popen(["bash", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, errors="replace")
        if proc.stdout is not None:
            hdr_line = proc.stdout.readline()
            if hdr_line:
                samps_259 = hdr_line.rstrip("\r\n").split("\t")[2:]
                n_s = len(samps_259)
                sum_all = np.zeros(n_s, dtype=np.float64)
                sum_sq = np.zeros(n_s, dtype=np.float64)
                cnt_all = np.zeros(n_s, dtype=np.float64)
                sum_sub = np.zeros(n_s, dtype=np.float64)
                cnt_sub = np.zeros(n_s, dtype=np.float64)
                for line in proc.stdout:
                    toks = line.rstrip("\r\n").split("\t")
                    if len(toks) < 2 + n_s:
                        continue
                    pos = int(toks[1]) if toks[1].isdigit() else 10000000
                    vals = np.array([float(x) if x not in {"", "NA", "NaN"} else np.nan for x in toks[2:2 + n_s]], dtype=np.float64)
                    fin = np.isfinite(vals)
                    v0 = np.where(fin, vals, 0.0)
                    sum_all += v0
                    sum_sq += v0 * v0
                    cnt_all += fin
                    if pos < 3000000:
                        sum_sub += v0
                        cnt_sub += fin
                proc.wait()
                if np.max(cnt_all) > 100:
                    m_all = sum_all / np.maximum(cnt_all, 1.0)
                    sd_all = np.sqrt(np.maximum(sum_sq / np.maximum(cnt_all, 1.0) - m_all ** 2, 0.0))
                    m_sub = sum_sub / np.maximum(cnt_sub, 1.0)
                    df_259 = pd.DataFrame({
                        "sample_id": samps_259,
                        "age_group": ["Old" if s.lower().startswith("old") else "Young" for s in samps_259],
                        "mean_cpg_methylation": m_all,
                        "cpg_methylation_sd_entropy": sd_all,
                        "subtelomeric_3mb_methylation": m_sub,
                        "n_cpgs_streamed": cnt_all.astype(int),
                    })
                    write_clean_csv(geo_dir / "GSE259312_emseq_ageing.csv", df_259)
                    print(f"  [OK] GSE259312 plasma cfDNA EM-seq streamed: {len(df_259)} donors ({int(np.median(cnt_all))} CpGs)")


def stage_six_10x_visium_sections(cache_dir: Path, universe: Set[str]) -> None:
    sp_dir = cache_dir / "spatial_visium"
    sp_dir.mkdir(parents=True, exist_ok=True)

    sections = [
        (
            "Breast_Visium",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.3.0/Visium_Human_Breast_Cancer/Visium_Human_Breast_Cancer_filtered_feature_bc_matrix.h5",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.3.0/Visium_Human_Breast_Cancer/Visium_Human_Breast_Cancer_spatial.tar.gz",
        ),
        (
            "Lung_CytAssist",
            "https://cf.10xgenomics.com/samples/spatial-exp/2.0.0/CytAssist_FFPE_Human_Lung_Squamous_Cell_Carcinoma/CytAssist_FFPE_Human_Lung_Squamous_Cell_Carcinoma_filtered_feature_bc_matrix.h5",
            "https://cf.10xgenomics.com/samples/spatial-exp/2.0.0/CytAssist_FFPE_Human_Lung_Squamous_Cell_Carcinoma/CytAssist_FFPE_Human_Lung_Squamous_Cell_Carcinoma_spatial.tar.gz",
        ),
        (
            "CRC_Visium",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.2.0/Parent_Visium_Human_ColorectalCancer/Parent_Visium_Human_ColorectalCancer_filtered_feature_bc_matrix.h5",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.2.0/Parent_Visium_Human_ColorectalCancer/Parent_Visium_Human_ColorectalCancer_spatial.tar.gz",
        ),
        (
            "Ovarian_Visium",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.2.0/Parent_Visium_Human_OvarianCancer/Parent_Visium_Human_OvarianCancer_filtered_feature_bc_matrix.h5",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.2.0/Parent_Visium_Human_OvarianCancer/Parent_Visium_Human_OvarianCancer_spatial.tar.gz",
        ),
        (
            "Prostate_Visium",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.3.0/Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma/Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma_filtered_feature_bc_matrix.h5",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.3.0/Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma/Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma_spatial.tar.gz",
        ),
        (
            "GBM_Visium",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.2.0/Parent_Visium_Human_Glioblastoma/Parent_Visium_Human_Glioblastoma_filtered_feature_bc_matrix.h5",
            "https://cf.10xgenomics.com/samples/spatial-exp/1.2.0/Parent_Visium_Human_Glioblastoma/Parent_Visium_Human_Glioblastoma_spatial.tar.gz",
        ),
    ]

    het_rows: List[Dict[str, Any]] = []
    sec_summary_rows: List[Dict[str, Any]] = []

    for sec_name, h5_url, sp_url in sections:
        spot_csv = sp_dir / f"{sec_name}_spots.csv.gz"
        if spot_csv.exists():
            continue
        h5_p = sp_dir / f"_{sec_name}.h5"
        tar_p = sp_dir / f"_{sec_name}_sp.tar.gz"
        if not (curl4_download(h5_url, h5_p, timeout=120) and curl4_download(sp_url, tar_p, timeout=90)):
            h5_p.unlink(missing_ok=True)
            tar_p.unlink(missing_ok=True)
            continue

        # 1. Read 10x HDF5 CSC matrix (features x barcodes)
        with h5py.File(h5_p, "r") as hf:
            grp = hf["matrix"]
            data = grp["data"][:]
            indices = grp["indices"][:]
            indptr = grp["indptr"][:]
            shape = tuple(grp["shape"][:])
            barcodes = [b.decode("utf-8") for b in grp["barcodes"][:]]
            feat_names = [n.decode("utf-8").upper() for n in grp["features"]["name"][:]]
        h5_p.unlink(missing_ok=True)
        csc = sparse.csc_matrix((data, indices, indptr), shape=shape)
        csr = csc.tocsr()
        lib_totals = np.maximum(np.asarray(csc.sum(axis=0)).ravel().astype(np.float64), 1.0)
        scale = 1e4 / lib_totals

        # 2. Read tissue_positions from _spatial.tar.gz
        pos_df = pd.DataFrame()
        with tarfile.open(tar_p, "r:gz") as tf:
            pos_m = next((m for m in tf.getmembers() if "tissue_positions" in m.name and m.name.endswith(".csv")), None)
            if pos_m is not None:
                fobj = tf.extractfile(pos_m)
                if fobj is not None:
                    txt = fobj.read().decode("utf-8", errors="replace")
                    first_ln = txt.splitlines()[0]
                    if "barcode" in first_ln.lower():
                        pos_df = pd.read_csv(io.StringIO(txt))
                        pos_df.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"][:len(pos_df.columns)]
                    else:
                        pos_df = pd.read_csv(io.StringIO(txt), header=None, names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
        tar_p.unlink(missing_ok=True)

        bc_to_col = {bc: idx for idx, bc in enumerate(barcodes)}
        if not pos_df.empty:
            pos_df = pos_df[pos_df["barcode"].isin(bc_to_col)].copy()
            pos_df["col_idx"] = pos_df["barcode"].map(bc_to_col)
            pos_df = pos_df.sort_values("col_idx").reset_index(drop=True)
        else:
            pos_df = pd.DataFrame({"barcode": barcodes, "in_tissue": 1, "array_row": np.arange(len(barcodes)) // 64, "array_col": np.arange(len(barcodes)) % 64, "col_idx": np.arange(len(barcodes))})

        keep_cols = pos_df["col_idx"].values
        n_spots = len(keep_cols)
        scale_sub = scale[keep_cols]

        # Build gene -> log1p(CP10K) vector for universe genes
        gene_vecs: Dict[str, np.ndarray] = {}
        for f_i, raw_g in enumerate(feat_names):
            sym = normalize_sym(raw_g, universe)
            if sym:
                row_dense = np.asarray(csr.getrow(f_i).todense()).ravel()[keep_cols].astype(np.float64)
                vec = np.log1p(row_dense * scale_sub)
                if sym not in gene_vecs or np.sum(vec) > np.sum(gene_vecs[sym]):
                    gene_vecs[sym] = vec

        # Build 1-hop Visium hex-grid adjacency list: |dr|<=1 and |dc|<=2 and (|dr|+|dc|>0)
        ar = pos_df["array_row"].astype(int).values
        ac = pos_df["array_col"].astype(int).values
        coord_map = {(int(ar[i]), int(ac[i])): i for i in range(n_spots)}
        edges_u: List[int] = []
        edges_v: List[int] = []
        for i in range(n_spots):
            r_i, c_i = int(ar[i]), int(ac[i])
            for dr, dc in [(-1, -1), (-1, 1), (0, -2), (0, 2), (1, -1), (1, 1), (-1, 0), (1, 0), (0, -1), (0, 1)]:
                j = coord_map.get((r_i + dr, c_i + dc))
                if j is not None and j != i:
                    edges_u.append(i)
                    edges_v.append(j)
        eu = np.array(edges_u, dtype=np.int32)
        ev = np.array(edges_v, dtype=np.int32)

        def moran_1hop(x: np.ndarray, y: Optional[np.ndarray] = None) -> float:
            if len(eu) == 0:
                return 0.0
            zx = (x - np.mean(x)) / max(float(np.std(x)), 1e-8)
            zy = zx if y is None else (y - np.mean(y)) / max(float(np.std(y)), 1e-8)
            return float(np.mean(zx[eu] * zy[ev]))

        # Compute module scores per spot
        spot_out = pos_df[["barcode", "array_row", "array_col"]].copy()
        spot_out["total_umi"] = lib_totals[keep_cols]
        for mod_name, m_genes in {**ENTER_ONC_MODULES, **AUX_PANELS}.items():
            present = [g for g in m_genes if g in gene_vecs]
            if present:
                mat_m = np.vstack([gene_vecs[g] for g in present])
                # Spot-level mean log1p(CP10K)
                spot_out[mod_name] = np.round(np.mean(mat_m, axis=0), 5)
            else:
                spot_out[mod_name] = np.nan

        # Also save key single-gene spatial columns
        for sg in ["CD8A", "GZMB", "IL7R", "PDCD1", "B2M", "CCR5", "VDAC1", "ATP2A2", "ORAI1", "GLP1R", "EPCAM", "CA9", "VEGFA", "ERBB2", "TACSTD2", "MET", "CD274", "CD276", "SLC7A11", "ISG15", "ODC1", "EIF5A"]:
            spot_out[f"G_{sg}"] = np.round(gene_vecs[sg], 5) if sg in gene_vecs else np.nan

        # Assign spatial zones (4 strata for enter_spatial.layer_restricted_permutation_test!)
        ep_score = spot_out["EPITHELIAL_STROMAL_IMMUNE"].values if "G_EPCAM" not in spot_out or spot_out["G_EPCAM"].isna().all() else (
            spot_out["G_EPCAM"].fillna(0).values + (gene_vecs.get("KRT8", np.zeros(n_spots)) + gene_vecs.get("SOX2", np.zeros(n_spots)))
        )
        hyp_score = spot_out["HYPOXIA_GLYCOLYSIS"].fillna(0).values
        q_ep50 = float(np.nanmedian(ep_score))
        q_ep75 = float(np.nanpercentile(ep_score, 75))
        q_hyp75 = float(np.nanpercentile(hyp_score, 75))
        zones = []
        for i in range(n_spots):
            if hyp_score[i] >= q_hyp75 and ep_score[i] >= q_ep50:
                zones.append("Hypoxic_Core")
            elif ep_score[i] >= q_ep75:
                zones.append("Tumor_Core")
            elif ep_score[i] >= q_ep50:
                zones.append("Invasive_Margin")
            else:
                zones.append("Stromal_Immune_Rim")
        spot_out["spatial_zone"] = zones
        spot_out.to_csv(spot_csv, index=False, compression="gzip")

        # Quantify ADC target vs Housekeeping spatial heterogeneity (Gini, CV, 1-hop Moran's I)
        for cls_lbl, g_list in [("ADC_TARGET", ENTER_ONC_MODULES["ONC_M13_ADC_TARGETS"]), ("HOUSEKEEPING", AUX_PANELS["HOUSEKEEPING_CONTROLS"]), ("CAR_T_TARGET", AUX_PANELS["CAR_T_TARGETS"])]:
            for g in g_list:
                if g in gene_vecs:
                    v = gene_vecs[g]
                    mu = float(np.mean(v))
                    sd = float(np.std(v))
                    het_rows.append({
                        "section": sec_name,
                        "gene_class": cls_lbl,
                        "gene_symbol": g,
                        "n_spots": n_spots,
                        "pct_expressing_spots": round(float(np.mean(v > 0) * 100.0), 3),
                        "mean_log1p_cp10k": round(mu, 5),
                        "spatial_cv": round(sd / max(mu, 1e-4), 4),
                        "spatial_gini": round(gini_coeff(v), 4),
                        "moran_1hop": round(moran_1hop(v), 4),
                    })

        glp1r_pct = float(np.mean(gene_vecs["GLP1R"] > 0) * 100.0) if "GLP1R" in gene_vecs else 0.0
        sec_summary_rows.append({
            "section": sec_name,
            "n_spots": n_spots,
            "n_universe_genes_captured": len(gene_vecs),
            "n_1hop_edges": len(eu),
            "glp1r_pct_positive_spots": round(glp1r_pct, 4),
            "moran_1hop_oxphos_vs_hypoxia": round(moran_1hop(spot_out["ONC_M08_OXPHOS_CORE"].fillna(0).values, hyp_score), 4),
            "moran_1hop_cd8a_vs_epcam": round(moran_1hop(gene_vecs.get("CD8A", np.zeros(n_spots)), ep_score), 4),
            "moran_1hop_vdac1_vs_atp2a2": round(moran_1hop(gene_vecs.get("VDAC1", np.zeros(n_spots)), gene_vecs.get("ATP2A2", np.zeros(n_spots))), 4),
        })
        print(f"  [OK] 10x Visium {sec_name}: {n_spots} spots, {len(gene_vecs)} universe genes, {len(eu)} 1-hop edges")

    if het_rows:
        write_clean_csv(sp_dir / "visium_6section_antigen_heterogeneity.csv", pd.DataFrame(het_rows))
    if sec_summary_rows:
        write_clean_csv(sp_dir / "visium_6section_summary.csv", pd.DataFrame(sec_summary_rows))


def stage_scrna_crc_and_brca(cache_dir: Path, universe: Set[str]) -> None:
    sc_dir = cache_dir / "sc_atlases"
    sc_dir.mkdir(parents=True, exist_ok=True)

    # 1. GSE132465 Lee et al. 2020 CRC scRNA-seq (63,689 cells: 23 CRC + 10 Normal mucosa)
    if not (sc_dir / "GSE132465_crc_pseudobulk.csv.gz").exists():
        ann_p = sc_dir / "GSE132465_annot.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz", ann_p, timeout=60):
            ann = pd.read_csv(ann_p, sep="\t", low_memory=False)
            write_clean_csv(sc_dir / "GSE132465_cell_counts.csv", ann.groupby(["Patient", "Class", "Cell_type"]).size().reset_index(name="n_cells"))
            bc_to_grp_str = dict(zip(ann["Index"].astype(str), ann["Patient"].astype(str) + "|" + ann["Class"].astype(str) + "|" + ann["Cell_type"].astype(str)))

            # Stream 1.07 GB natural_log_TPM_matrix.txt.gz via curl -4 | gzip -dc without saving 1 GB to disk!
            u_tpm = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_natural_log_TPM_matrix.txt.gz"
            cmd = f"curl -4 -fsSL --retry 2 --max-time 300 -A '{USER_AGENT}' '{u_tpm}' | gzip -dc"
            proc = subprocess.Popen(["bash", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, errors="replace")
            if proc.stdout is not None:
                hdr_bcs = proc.stdout.readline().rstrip("\r\n").split("\t")[1:]
                grp_labels = [bc_to_grp_str.get(bc, "UNK") for bc in hdr_bcs]
                uniq_grps = sorted(g for g in set(grp_labels) if g != "UNK")
                g_to_i = {g: idx for idx, g in enumerate(uniq_grps)}
                col_g = np.array([g_to_i.get(g, len(uniq_grps)) for g in grp_labels], dtype=np.int32)
                n_g = len(uniq_grps)
                g_cnts = np.bincount(col_g, minlength=n_g + 1)[:n_g].astype(np.float64)

                pb_dict: Dict[str, np.ndarray] = {}
                for line in proc.stdout:
                    tab_i = line.find("\t")
                    if tab_i <= 0:
                        continue
                    sym = normalize_sym(line[:tab_i], universe)
                    if not sym:
                        continue
                    arr = np.fromstring(line[tab_i + 1:], dtype=np.float64, sep="\t")
                    if len(arr) != len(col_g):
                        continue
                    sums = np.bincount(col_g, weights=arr, minlength=n_g + 1)[:n_g]
                    pb_dict[sym] = sums / np.maximum(g_cnts, 1.0)
                proc.wait()
                if pb_dict:
                    df_pb = pd.DataFrame.from_dict(pb_dict, orient="index", columns=uniq_grps)
                    df_pb.index.name = "gene_symbol"
                    df_pb.to_csv(sc_dir / "GSE132465_crc_pseudobulk.csv.gz", compression="gzip")
                    print(f"  [OK] GSE132465 CRC scRNA-seq streamed: {len(hdr_bcs)} cells -> {df_pb.shape[0]} genes x {df_pb.shape[1]} donor-lineage groups")
            ann_p.unlink(missing_ok=True)

    # 2. GSE176078 Wu et al. 2021 Breast Cancer matched bulk + scRNA-seq (~100,064 cells)
    if not (sc_dir / "GSE176078_wu_bulk_expr.csv.gz").exists():
        p_wb = sc_dir / "_wu_bulk.txt.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176078/suppl/GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz", p_wb, timeout=60):
            df_wb = pd.read_csv(p_wb, sep="\t", index_col=0, low_memory=False)
            p_wb.unlink(missing_ok=True)
            num_wb = df_wb.apply(pd.to_numeric, errors="coerce").fillna(0.0)
            cpm_wb = np.log2(num_wb.div(np.maximum(num_wb.sum(axis=0), 1.0), axis=1) * 1e6 + 1.0)
            cpm_wb["gene_symbol"] = [normalize_sym(str(x), universe) for x in cpm_wb.index]
            cpm_wb = cpm_wb[cpm_wb["gene_symbol"].notna()].groupby("gene_symbol").mean(numeric_only=True)
            cpm_wb.to_csv(sc_dir / "GSE176078_wu_bulk_expr.csv.gz", compression="gzip")
            print(f"  [OK] GSE176078 Wu BRCA bulk RNA-seq: {cpm_wb.shape}")

    if not (sc_dir / "GSE176078_wu_scrna_pseudobulk.csv.gz").exists():
        tar_p = sc_dir / "_wu_scrna.tar.gz"
        if curl4_download("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176078/suppl/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz", tar_p, timeout=240):
            with tarfile.open(tar_p, "r:gz") as tf:
                names = tf.getnames()
                meta_m = next((n for n in names if "metadata" in n.lower() and n.endswith(".csv")), None)
                genes_m = next((n for n in names if "genes" in n.lower() and n.endswith(".tsv")), None)
                bc_m = next((n for n in names if "barcodes" in n.lower() and n.endswith(".tsv")), None)
                mtx_m = next((n for n in names if n.endswith(".mtx")), None)
                if meta_m and genes_m and bc_m and mtx_m:
                    meta_df = pd.read_csv(tf.extractfile(meta_m), index_col=0, low_memory=False)
                    genes_list = [ln.decode("utf-8").strip().split("\t")[0] for ln in tf.extractfile(genes_m)]
                    barcodes = [ln.decode("utf-8").strip() for ln in tf.extractfile(bc_m)]
                    write_clean_csv(
                        sc_dir / "GSE176078_wu_cell_counts.csv",
                        meta_df.groupby(["orig.ident", "subtype", "celltype_major"]).size().reset_index(name="n_cells"),
                    )
                    bc_grp = (meta_df["orig.ident"].astype(str) + "|" + meta_df["subtype"].astype(str) + "|" + meta_df["celltype_major"].astype(str)).to_dict()
                    grp_per_col = [bc_grp.get(bc, "UNK") for bc in barcodes]
                    uniq_g = sorted(g for g in set(grp_per_col) if g != "UNK")
                    g2i = {g: idx for idx, g in enumerate(uniq_g)}
                    col_to_g = np.array([g2i.get(g, -1) for g in grp_per_col], dtype=np.int32)
                    g_cell_n = np.bincount(col_to_g[col_to_g >= 0], minlength=len(uniq_g)).astype(np.float64)

                    row_to_sym: Dict[int, str] = {}
                    for r_idx, rg in enumerate(genes_list, 1):
                        ns = normalize_sym(rg, universe)
                        if ns:
                            row_to_sym[r_idx] = ns
                    kept_syms = sorted(set(row_to_sym.values()))
                    s2r = {s: idx for idx, s in enumerate(kept_syms)}

                    acc_mat = np.zeros((len(kept_syms), len(uniq_g)), dtype=np.float64)
                    col_totals = np.zeros(len(barcodes), dtype=np.float64)
                    # Single streaming pass over MTX: accumulate universe gene counts per group AND total UMIs per group!
                    grp_umi_totals = np.zeros(len(uniq_g), dtype=np.float64)
                    mtx_f = tf.extractfile(mtx_m)
                    if mtx_f is not None:
                        started = False
                        for raw_ln in mtx_f:
                            if raw_ln.startswith(b"%"):
                                continue
                            if not started:
                                started = True
                                continue
                            parts = raw_ln.split()
                            if len(parts) < 3:
                                continue
                            ri = int(parts[0])
                            ci = int(parts[1]) - 1
                            val = float(parts[2])
                            gi = col_to_g[ci]
                            if gi >= 0:
                                grp_umi_totals[gi] += val
                                sym = row_to_sym.get(ri)
                                if sym is not None:
                                    acc_mat[s2r[sym], gi] += val
                    # Convert pseudobulk counts to log2(CPM + 1)
                    pb_cpm = np.log2(acc_mat * 1e6 / np.maximum(grp_umi_totals[None, :], 1.0) + 1.0)
                    df_wu_pb = pd.DataFrame(pb_cpm, index=kept_syms, columns=uniq_g)
                    df_wu_pb.index.name = "gene_symbol"
                    df_wu_pb.to_csv(sc_dir / "GSE176078_wu_scrna_pseudobulk.csv.gz", compression="gzip")
                    print(f"  [OK] GSE176078 Wu BRCA scRNA-seq streamed: {len(barcodes)} cells -> {df_wu_pb.shape[0]} genes x {df_wu_pb.shape[1]} groups")
            tar_p.unlink(missing_ok=True)


def stage_depmap_and_gdsc2(cache_dir: Path, universe: Set[str]) -> None:
    fg_dir = cache_dir / "functional_genomics"
    fg_dir.mkdir(parents=True, exist_ok=True)

    # 1. DepMap 24Q4 Model.csv (already in downloads/ from Google Drive, fallback to Figshare)
    dl_model = Path.cwd() / "downloads" / "DepMap24Q4_Model.csv"
    model_dest = fg_dir / "DepMap24Q4_Model.csv"
    if dl_model.exists():
        model_dest.write_bytes(dl_model.read_bytes())
    else:
        curl4_download("https://ndownloader.figshare.com/files/51065297", model_dest, timeout=120)

    dl_ess = Path.cwd() / "downloads" / "DepMap24Q4_CRISPRInferredCommonEssentials.csv"
    if dl_ess.exists():
        (fg_dir / "DepMap24Q4_CommonEssentials.csv").write_bytes(dl_ess.read_bytes())

    # 2. Stream DepMap 24Q4 CRISPRGeneEffect.csv (Figshare 51064667) keeping ONLY universe gene columns!
    crispr_out = fg_dir / "DepMap24Q4_universe_crispr.csv.gz"
    if not crispr_out.exists():
        cmd = [
            "curl", "-4", "-fsSL", "--retry", "3", "--max-time", "240", "-A", USER_AGENT,
            "https://ndownloader.figshare.com/files/51064667",
        ]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, errors="replace")
        if proc.stdout is not None:
            rdr = csv.reader(proc.stdout)
            hdr = next(rdr)
            keep_i = [0]
            keep_names = ["ModelID"]
            seen_syms: Set[str] = set()
            for idx, col in enumerate(hdr[1:], 1):
                raw_s = col.split(" (")[0].strip().upper()
                ns = normalize_sym(raw_s, universe)
                if ns and ns not in seen_syms:
                    seen_syms.add(ns)
                    keep_i.append(idx)
                    keep_names.append(ns)
            rows_c = []
            for row in rdr:
                if len(row) < max(keep_i) + 1:
                    continue
                rows_c.append([row[0]] + [float(row[i]) if row[i] not in {"", "NA", "NaN"} else np.nan for i in keep_i[1:]])
            proc.wait()
            df_cr = pd.DataFrame(rows_c, columns=keep_names)
            df_cr.to_csv(crispr_out, index=False, compression="gzip")
            print(f"  [OK] DepMap 24Q4 CRISPR Chronos streamed: {df_cr.shape[0]} cell lines x {df_cr.shape[1]-1} universe genes")

    # 3. Stream DepMap 24Q4 OmicsSomaticMutations.csv (Figshare 51065381) keeping only key oncology driver mutations!
    mut_out = fg_dir / "DepMap24Q4_driver_mutations.csv.gz"
    if not mut_out.exists():
        driver_set = {"KRAS", "NRAS", "HRAS", "BRAF", "EGFR", "ERBB2", "PIK3CA", "PTEN", "TP53", "RB1", "BRCA1", "BRCA2", "BARD1", "POLE", "POLD1", "ESR1", "STK11", "KEAP1", "APC", "SMAD4", "CDKN2A", "ARID1A", "IDH1", "MYC"}
        cmd = [
            "curl", "-4", "-fsSL", "--retry", "3", "--max-time", "240", "-A", USER_AGENT,
            "https://ndownloader.figshare.com/files/51065381",
        ]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, errors="replace")
        if proc.stdout is not None:
            rdr = csv.reader(proc.stdout)
            hdr = next(rdr, [])
            c_map = {h: i for i, h in enumerate(hdr)}
            i_sym = c_map.get("HugoSymbol", -1)
            i_mid = c_map.get("ModelID", c_map.get("DepMap_ID", -1))
            i_pchange = c_map.get("ProteinChange", -1)
            i_impact = c_map.get("VariantInfo", c_map.get("MolecularConsequence", -1))
            i_lof = c_map.get("LikelyLoF", -1)
            i_hotspot = c_map.get("HessDriver", c_map.get("Hotspot", -1))
            mut_rows = []
            if i_sym >= 0 and i_mid >= 0:
                for row in rdr:
                    if len(row) <= max(i_sym, i_mid):
                        continue
                    sym = row[i_sym].strip().upper()
                    if sym in driver_set:
                        mut_rows.append({
                            "ModelID": row[i_mid],
                            "HugoSymbol": sym,
                            "ProteinChange": row[i_pchange] if 0 <= i_pchange < len(row) else "",
                            "Consequence": row[i_impact] if 0 <= i_impact < len(row) else "",
                            "LikelyLoF": row[i_lof] if 0 <= i_lof < len(row) else "",
                            "DriverFlag": row[i_hotspot] if 0 <= i_hotspot < len(row) else "",
                        })
            proc.wait()
            if mut_rows:
                df_mut = pd.DataFrame(mut_rows)
                df_mut.to_csv(mut_out, index=False, compression="gzip")
                print(f"  [OK] DepMap 24Q4 Somatic Driver Mutations streamed: {len(df_mut)} driver calls")

    # 4. Wellcome Sanger GDSC2 Release 8.5 (242,036 fitted dose-response curves)
    gdsc_out = fg_dir / "GDSC2_oncology_drugs.csv.gz"
    if not gdsc_out.exists():
        xlsx_p = fg_dir / "_gdsc2.xlsx"
        if curl4_download("https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx", xlsx_p, timeout=150):
            df_g = pd.read_excel(xlsx_p)
            xlsx_p.unlink(missing_ok=True)
            keep_g_cols = [c for c in ["COSMIC_ID", "SANGER_MODEL_ID", "CELL_LINE_NAME", "TCGA_DESC", "DRUG_ID", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME", "LN_IC50", "AUC", "Z_SCORE"] if c in df_g.columns]
            df_g = df_g[keep_g_cols]
            df_g.to_csv(gdsc_out, index=False, compression="gzip")
            print(f"  [OK] GDSC2 Release 8.5 dose-response curves: {len(df_g)} measurements across {df_g['DRUG_NAME'].nunique()} drugs")


def main() -> int:
    paths = resolve_paths()
    cache_dir = paths["cache_dir"]
    t0 = time.time()
    universe, _, _ = load_universe_and_ncbi_map(cache_dir / "apis")
    repair_adat_imvigor_cfdna(cache_dir, universe)
    stage_six_10x_visium_sections(cache_dir, universe)
    stage_scrna_crc_and_brca(cache_dir, universe)
    stage_depmap_and_gdsc2(cache_dir, universe)
    print(f"[PHASE 3 SPATIAL, SINGLE-CELL & DEPMAP/GDSC2 STAGING COMPLETE in {time.time() - t0:.1f}s]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
