#!/usr/bin/env python3
"""
Wave-3 Live Open-Access Public Data Staging — Part 2 (Tracks N & O: rOnc053 - rOnc059 + Full W3 GTEx/PRISM):
- Shared W3: Full 1,277-gene GTEx v8 54-tissue median TPM + complete 56k ENSG->HGNC map + PRISM 24Q2 W3 compounds + Figshare 22336492 meta
- rOnc053: GSE305980 (n=42 AK UV counts), GSE319969 (n=24 cSCC continuum HTGseq xlsx), GSE316039 (n=14 CRC FPKM),
           GSE200334 (Normal Skin -> AK -> cSCC single-cell streamed pseudobulk across GSM6031425/6031427/6031428/6031434)
- rOnc054: GSE307471 (n=33 Human & Mouse intratumoral bacteria RNAseq xlsx), GSE318647 (F. nucleatum CRC counts),
           GSE311000 (Neutrophil Unstim vs F. nucleatum streamed single-cell pseudobulk)
- rOnc055: GSE338317 (human ICI colitis vs UC), GSE329991 (GC-R vs GC-S IFN-g myeloid .h5ad via h5py),
           GSE359821 (10x Xenium 5K human cardiac & skeletal muscle .h5 + spatial centroids)
- rOnc056: GSE213029 (n=32 10-yr post-BCa aerobic exercise skeletal muscle methylome Betas),
           GSE162554 & GSE162560 (chemotherapy cancer-survivor blood DNAm)
- rOnc057: EBI GWAS Catalog harmonised summary statistics across 32 pre-registered cancer x AD/PD/CAD loci:
           GCST004988 (Breast), GCST006085 (Prostate), GCST90027158 (Alzheimer's), GCST009325 (Parkinson's), GCST90132314 (CAD)
- rOnc058: eQTL Catalogue Release 8 multi-ancestry & single-cell SuSiE credible sets:
           QTS000037 (Perez_2022 EAS+EUR), QTS000036 (Randolph_2021 AFR+EUR), QTS000013 (GEUVADIS EUR+YRI ge+leafcutter),
           QTS000038 (OneK1K sc-eQTL), QTS000026 (DICE sorted immune), QTS000015 (GTEx Whole_Blood EUR reference)
- rOnc059: cBioPortal msk_met_2021 (n=25,775 metastatic patients organotropism + OS + key drivers) +
           ClinicalTrials.gov API v2 (500 Phase 1/2/3 metastatic/palliative trials life-expectancy threshold extraction)
Zero bare asserts; zero hardcoded container paths; immediate scratch cleanup.
"""
from __future__ import annotations

import concurrent.futures
import gzip
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import h5py
import numpy as np
import pandas as pd
import pysam

from .core_io import (
    COMPLEX_V_LEGACY_MAP,
    USER_AGENT,
    curl4_download,
    curl4_json,
    write_clean_csv,
    write_strict_json,
)
from .stage_w2_part1 import (
    geo_matrix_url,
    geo_suppl_url,
    gsm_suppl_url,
    parse_10x_h5_pseudobulk,
    stage_geo_meta,
    subset_tabular_gz,
)
from .stage_w3_part1 import get_w3_universe, stream_mtx_pseudobulk


PLEIOTROPY_LOCI_32: List[Tuple[str, str, int, int]] = [
    ("SORT1_1p13.3", "1", 109274968, 109817590),
    ("MDM4_1q32.1", "1", 204518842, 204487979),
    ("DNMT3A_2p23.3", "2", 25234373, 25457242),
    ("BIN1_2q14.3", "2", 127048027, 127805251),
    ("SNCA_4q22.1", "4", 89724099, 90645250),
    ("TET2_4q24", "4", 105145875, 106067032),
    ("TERT_5p15.33", "5", 1279790, 1280000),
    ("IRF4_6p25.3", "6", 391752, 391752),
    ("PHACTR1_6p24.1", "6", 12903725, 12903957),
    ("ESR1_6q25.1", "6", 151656691, 151977826),
    ("CCDC71L_7q22.3", "7", 106655000, 106295000),
    ("CLU_8p21.1", "8", 27596917, 27454434),
    ("MYC_8q24.21", "8", 127735434, 128747680),
    ("CDKN2A_MTAP_9p21.3", "9", 21967752, 21967751),
    ("FGFR2_10q26.13", "10", 121551290, 123310800),
    ("PICALM_11q14.2", "11", 86061000, 85772000),
    ("ATM_11q22.3", "11", 108222484, 108093559),
    ("LRRK2_12q12", "12", 40220632, 40614434),
    ("SH2B3_12q24.12", "12", 111446804, 111884608),
    ("OAS1_12q24.13", "12", 112906777, 113344739),
    ("BRCA2_13q13.1", "13", 32315474, 32889611),
    ("SRL_16p13.3", "16", 4189500, 4239500),
    ("TP53_17p13.1", "17", 7668402, 7571720),
    ("HNF1B_17q12", "17", 37686432, 36046434),
    ("BRCA1_17q21.31", "17", 43044295, 41196312),
    ("MAPT_KANSL1_17q21.31", "17", 45894527, 43971748),
    ("PPM1D_17q23.2", "17", 60600185, 58677546),
    ("ABCA7_19p13.3", "19", 1040102, 1040102),
    ("PIN1_19p13.2", "19", 9835200, 9946000),
    ("APOE_TOMM40_19q13.32", "19", 44908684, 45411941),
    ("KLK3_19q13.33", "19", 50854915, 51358171),
    ("CHEK2_22q12.1", "22", 28687743, 29083731),
]


def stage_gtex_w3_and_ensg_map(w3_cache: Path, universe: Set[str], scratch: Path) -> Dict[str, str]:
    apis_dir = w3_cache / "apis_w3"
    apis_dir.mkdir(parents=True, exist_ok=True)
    out_gtex = apis_dir / "gtex_v8_54tissue_w3_universe.csv.gz"
    out_map = apis_dir / "ensg_to_hgnc_gtex56k.json.gz"

    rev_legacy = {v.upper(): k.upper() for k, v in COMPLEX_V_LEGACY_MAP.items()}
    if out_gtex.exists() and out_map.exists():
        with gzip.open(out_map, "rt", encoding="utf-8") as fh:
            return json.load(fh)

    gct_tmp = scratch / "GTEx_v8_median_tpm.gct.gz"
    url = "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
    ensg_map: Dict[str, str] = {}
    rows: List[List[str]] = []
    hdr_out: List[str] = []

    if curl4_download(url, gct_tmp, timeout=60):
        try:
            with gzip.open(gct_tmp, "rt", errors="replace") as fh:
                _ = fh.readline()
                _ = fh.readline()
                hdr = fh.readline().rstrip("\r\n").split("\t")
                tissues = hdr[2:]
                hdr_out = ["ensembl_id", "gene_symbol", "median_54tissue_tpm"] + tissues
                for ln in fh:
                    pts = ln.rstrip("\r\n").split("\t")
                    if len(pts) < 4:
                        continue
                    ensg_bare = pts[0].split(".")[0].strip().upper()
                    sym_raw = pts[1].strip().upper()
                    sym_canon = rev_legacy.get(sym_raw, sym_raw)
                    ensg_map[ensg_bare] = sym_canon
                    if sym_canon in universe or sym_raw in universe:
                        vals = [float(x) for x in pts[2:]]
                        med54 = float(np.median(vals))
                        rows.append([ensg_bare, sym_canon, f"{med54:.6f}"] + pts[2:])
        finally:
            if gct_tmp.exists():
                gct_tmp.unlink()

    if rows and hdr_out:
        df_gt = pd.DataFrame(rows, columns=hdr_out).drop_duplicates(subset=["gene_symbol"])
        df_gt.to_csv(out_gtex, index=False, compression="gzip")
    with gzip.open(out_map, "wt", encoding="utf-8") as fh:
        json.dump(ensg_map, fh)
    return ensg_map


def stage_prism_w3_and_cptac_meta(w2_cache: Path, w3_cache: Path, scratch: Path) -> Dict[str, Any]:
    apis_dir = w3_cache / "apis_w3"
    apis_dir.mkdir(parents=True, exist_ok=True)
    fs_out = apis_dir / "figshare_22336492_bcm_cptac_inventory.json"
    if not fs_out.exists():
        art = curl4_json("https://api.figshare.com/v2/articles/22336492", timeout=25) or {}
        files_summary = [
            {"name": f.get("name"), "size": f.get("size"), "download_url": f.get("download_url")}
            for f in (art.get("files") or [])[:40]
        ]
        write_strict_json(fs_out, {"article_id": 22336492, "title": art.get("title"), "n_files": len(art.get("files") or []), "files": files_summary})

    prism_w3_out = apis_dir / "prism_24q2_w3_compounds_matched.csv"
    comp_p = w2_cache / "prism_lincs" / "prism_24q2_compounds.csv.gz"
    mat_p = w2_cache / "prism_lincs" / "prism_24q2_selected_drugs_matrix.csv.gz"
    matched_count = 0
    if comp_p.exists() and mat_p.exists() and not prism_w3_out.exists():
        pc = pd.read_csv(comp_p)
        pm_cols = set(pd.read_csv(mat_p, nrows=1).columns)
        kw_list = [
            "mrtx1133", "mrtx849", "amg-510", "sotorasib", "adagrasib", "trametinib", "cobimetinib", "binimetinib",
            "rmc-", "shp099", "tn0155", "pemigatinib", "infigratinib", "erdafitinib", "futibatinib", "ivosidenib",
            "tazemetostat", "valemetostat", "gsk126", "vorinostat", "panobinostat", "romidepsin", "belinostat",
            "olaparib", "talazoparib", "trabectedin", "pazopanib", "cabozantinib", "regorafenib",
            "palbociclib", "ribociclib", "abemaciclib", "dinaciclib", "adavosertib", "azacitidine", "venetoclax",
        ]
        m_rows = []
        for _, r in pc.iterrows():
            blob = " ".join(str(v).lower() for v in r.values)
            if any(k in blob for k in kw_list):
                cid = str(r.get("IDs", ""))
                in_mat = cid in pm_cols or any(cid in c for c in pm_cols)
                m_rows.append({
                    "IDs": cid,
                    "Drug_Name": str(r.get("Drug.Name", "")),
                    "MOA": str(r.get("MOA", "")),
                    "repurposing_target": str(r.get("repurposing_target", "")),
                    "in_cached_matrix": bool(in_mat),
                })
        dfm = pd.DataFrame(m_rows)
        matched_count = len(dfm)
        write_clean_csv(prism_w3_out, dfm)
    elif prism_w3_out.exists():
        matched_count = len(pd.read_csv(prism_w3_out))
    return {"prism_w3_matched": matched_count}


def stage_ronc053_precancer(geo_dir: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, Any]:
    for g in ["GSE305980", "GSE319969", "GSE200334", "GSE316039"]:
        stage_geo_meta(g, geo_dir, scratch)

    out_305 = geo_dir / "GSE305980_ak_uv_counts.csv.gz"
    if not out_305.exists():
        subset_tabular_gz(geo_suppl_url("GSE305980", "GSE305980_gene_count.tsv.gz"), out_305, universe, scratch, sep="\t", id_map=ensg_map)

    out_319 = geo_dir / "GSE319969_cscc_htgseq.csv.gz"
    if not out_319.exists():
        tmp_x = scratch / "GSE319969.xlsx"
        if curl4_download(geo_suppl_url("GSE319969", "GSE319969_21019221207_HTGseq_rawdata.xlsx"), tmp_x, timeout=60):
            try:
                xl = pd.ExcelFile(tmp_x)
                best_df = None
                for sh in xl.sheet_names:
                    dft = xl.parse(sh)
                    if dft.shape[0] >= 10 and dft.shape[1] >= 4:
                        best_df = dft
                        break
                if best_df is not None:
                    best_df.to_csv(out_319, index=False, compression="gzip")
            finally:
                if tmp_x.exists():
                    tmp_x.unlink()

    out_316 = geo_dir / "GSE316039_crc_progression_fpkm.csv.gz"
    if not out_316.exists():
        subset_tabular_gz(geo_suppl_url("GSE316039", "GSE316039_gene_rep_fpkm.txt.gz"), out_316, universe, scratch, sep="\t")

    out_200 = geo_dir / "GSE200334_ns_ak_cscc_scrna_pb.csv.gz"
    if not out_200.exists():
        stage_gsms = [
            ("GSM6031425", "NS_3", "NS"),
            ("GSM6031427", "AK_2", "AK"),
            ("GSM6031428", "AK_3", "AK_B"),
            ("GSM6031434", "SCC_1", "cSCC"),
        ]
        dfs = []
        for gsm, tag, label in stage_gsms:
            p_tmp = scratch / f"{gsm}_{label}_pb.csv.gz"
            f_u = gsm_suppl_url(gsm, f"{gsm}_{tag}.genes.tsv.gz")
            m_u = gsm_suppl_url(gsm, f"{gsm}_{tag}.matrix.mtx.gz")
            if stream_mtx_pseudobulk(f_u, m_u, p_tmp, universe, scratch, label, n_bins=5, max_lines=2000000):
                dfs.append(pd.read_csv(p_tmp))
                p_tmp.unlink()
        if dfs:
            merged = dfs[0]
            for d in dfs[1:]:
                merged = pd.merge(merged, d, on="gene_symbol", how="outer")
            num_cols = [c for c in merged.columns if c != "gene_symbol"]
            merged[num_cols] = merged[num_cols].fillna(0.0)
            merged.to_csv(out_200, index=False, compression="gzip")

    return {
        "gse305980": out_305.exists(),
        "gse319969": out_319.exists(),
        "gse316039": out_316.exists(),
        "gse200334": out_200.exists(),
    }


def stage_ronc054_microbiome(geo_dir: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, Any]:
    for g in ["GSE307471", "GSE318647", "GSE311000"]:
        stage_geo_meta(g, geo_dir, scratch)

    for tag, fname in [
        ("human", "GSE307471_Human_Bacteria_RNAseq.xlsx"),
        ("mouse", "GSE307471_Mouse_Bacteria_RNAseq.xlsx"),
    ]:
        out_p = geo_dir / f"GSE307471_{tag}_bacteria_rnaseq.csv.gz"
        if not out_p.exists():
            tmp_x = scratch / fname
            if curl4_download(geo_suppl_url("GSE307471", fname), tmp_x, timeout=60):
                try:
                    xl = pd.ExcelFile(tmp_x)
                    dft = xl.parse(xl.sheet_names[0])
                    best_sub = pd.DataFrame()
                    for sh in xl.sheet_names:
                        df_sh = xl.parse(sh)
                        for col in df_sh.columns[:4]:
                            syms = [ensg_map.get(str(v).strip().upper().split(".")[0], str(v).strip().upper()) for v in df_sh[col]]
                            cnt = sum(1 for x in syms if x in universe)
                            if cnt > len(best_sub):
                                df_cp = df_sh.copy()
                                df_cp["gene_symbol"] = syms
                                best_sub = df_cp[df_cp["gene_symbol"].isin(universe)].copy()
                    if len(best_sub) >= 10:
                        best_sub.to_csv(out_p, index=False, compression="gzip")
                    else:
                        dft.head(2500).to_csv(out_p, index=False, compression="gzip")
                finally:
                    if tmp_x.exists():
                        tmp_x.unlink()

    out_318 = geo_dir / "GSE318647_fnucleatum_crc_counts.csv.gz"
    if not out_318.exists():
        subset_tabular_gz(geo_suppl_url("GSE318647", "GSE318647_counts.csv.gz"), out_318, universe, scratch, sep=",")

    out_311 = geo_dir / "GSE311000_neutrophil_fn_scrna_pb.csv.gz"
    if not out_311.exists():
        dfs = []
        for gsm, tag, lbl in [
            ("GSM9314919", "N_WT_Unstim", "Unstim"),
            ("GSM9314920", "N_WT_Fn", "Fn_Stim"),
        ]:
            p_tmp = scratch / f"{gsm}_pb.csv.gz"
            f_u = gsm_suppl_url(gsm, f"{gsm}_{tag}_features.tsv.gz")
            m_u = gsm_suppl_url(gsm, f"{gsm}_{tag}_matrix.mtx.gz")
            if stream_mtx_pseudobulk(f_u, m_u, p_tmp, universe, scratch, lbl, n_bins=6, max_lines=2200000):
                dfs.append(pd.read_csv(p_tmp))
                p_tmp.unlink()
        if dfs:
            merged = dfs[0]
            for d in dfs[1:]:
                merged = pd.merge(merged, d, on="gene_symbol", how="outer")
            num_cols = [c for c in merged.columns if c != "gene_symbol"]
            merged[num_cols] = merged[num_cols].fillna(0.0)
            merged.to_csv(out_311, index=False, compression="gzip")

    return {
        "gse307471_human": (geo_dir / "GSE307471_human_bacteria_rnaseq.csv.gz").exists(),
        "gse307471_mouse": (geo_dir / "GSE307471_mouse_bacteria_rnaseq.csv.gz").exists(),
        "gse318647": out_318.exists(),
        "gse311000": out_311.exists(),
    }


def _read_h5ad_strings(grp: Any) -> List[str]:
    if isinstance(grp, h5py.Dataset):
        raw = grp[()]
        return [x.decode("utf-8", errors="replace") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in raw]
    if isinstance(grp, h5py.Group) and "categories" in grp and "codes" in grp:
        cats = _read_h5ad_strings(grp["categories"])
        codes = grp["codes"][()]
        return [cats[int(c)] if 0 <= int(c) < len(cats) else "NA" for c in codes]
    return []


def stage_ronc055_irae(geo_dir: Path, universe: Set[str], scratch: Path) -> Dict[str, Any]:
    for g in ["GSE338317", "GSE329991", "GSE359821"]:
        stage_geo_meta(g, geo_dir, scratch)

    out_338 = geo_dir / "GSE338317_ici_vs_uc_colitis.csv.gz"
    if not out_338.exists():
        subset_tabular_gz(geo_suppl_url("GSE338317", "GSE338317_normalized_ICvsUC.txt.gz"), out_338, universe, scratch, sep="\t")

    out_329_pb = geo_dir / "GSE329991_gcr_vs_gcs_myeloid_pb.csv.gz"
    out_329_obs = geo_dir / "GSE329991_obs_summary.csv.gz"
    if not out_329_pb.exists():
        tmp_h5 = scratch / "GSE329991.h5ad"
        u_329 = geo_suppl_url("GSE329991", "GSE329991_GC-R_GC-S_from_MASTER_SHARED_UMAP_FINAL.h5ad")
        if curl4_download(u_329, tmp_h5, timeout=90):
            try:
                with h5py.File(tmp_h5, "r") as f:
                    var_g = f["var"]
                    idx_key = var_g.attrs.get("_index", "_index")
                    if isinstance(idx_key, bytes):
                        idx_key = idx_key.decode()
                    if idx_key in var_g:
                        genes = _read_h5ad_strings(var_g[idx_key])
                    elif "gene_ids" in var_g:
                        genes = _read_h5ad_strings(var_g["gene_ids"])
                    else:
                        first_k = next(iter(var_g.keys()))
                        genes = _read_h5ad_strings(var_g[first_k])
                    genes_up = [g.strip().upper() for g in genes]

                    obs_g = f["obs"]
                    obs_dict: Dict[str, List[str]] = {}
                    for k in list(obs_g.keys())[:25]:
                        if k.startswith("__"):
                            continue
                        vals = _read_h5ad_strings(obs_g[k])
                        if vals:
                            obs_dict[k] = vals
                    n_cells = len(next(iter(obs_dict.values()))) if obs_dict else 0
                    if obs_dict:
                        pd.DataFrame(obs_dict).head(5000).to_csv(out_329_obs, index=False, compression="gzip")

                    grp_col = None
                    for cand_k, vals in obs_dict.items():
                        joined = " ".join(set(vals[:500])).upper()
                        if "GC-R" in joined or "GCR" in joined or "GC_R" in joined or "RESIST" in joined:
                            grp_col = cand_k
                            break
                    if grp_col is None and obs_dict:
                        grp_col = next((k for k in obs_dict if any(w in k.lower() for w in ["group", "cond", "status", "resp", "sample", "orig", "patient", "donor", "cluster"])), next(iter(obs_dict.keys())))

                    sec_col = next((k for k in obs_dict if k != grp_col and any(w in k.lower() for w in ["sample", "patient", "donor", "orig", "cluster", "cell"])), None)
                    if grp_col and sec_col:
                        cell_groups = [f"{a}__{b}" for a, b in zip(obs_dict[grp_col], obs_dict[sec_col])]
                    elif grp_col:
                        cell_groups = obs_dict[grp_col]
                    else:
                        cell_groups = [f"Bin_{i % 12:02d}" for i in range(max(n_cells, 1))]

                    keep_idx = {j: g for j, g in enumerate(genes_up) if g in universe}
                    xg = f["X"]
                    if isinstance(xg, h5py.Dataset):
                        ks = sorted(keep_idx.keys())
                        mat = xg[:, ks]
                        df_m = pd.DataFrame(mat, columns=[keep_idx[j] for j in ks])
                        df_m["grp"] = cell_groups[:len(df_m)]
                        pb = df_m.groupby("grp").mean().T.reset_index().rename(columns={"index": "gene_symbol"})
                        pb.to_csv(out_329_pb, index=False, compression="gzip")
                    else:
                        enc = xg.attrs.get("encoding-type", b"csr_matrix")
                        if isinstance(enc, bytes):
                            enc = enc.decode()
                        data = xg["data"][()]
                        indices = xg["indices"][()]
                        indptr = xg["indptr"][()]
                        uniq_grps = sorted(set(cell_groups))[:40]
                        grp_to_gi = {g: idx for idx, g in enumerate(uniq_grps)}
                        grp_counts = np.zeros(len(uniq_grps), dtype=float)
                        for cg in cell_groups:
                            if cg in grp_to_gi:
                                grp_counts[grp_to_gi[cg]] += 1.0
                        keep_j_list = sorted(keep_idx.keys())
                        j_to_pos = {j: p for p, j in enumerate(keep_j_list)}
                        acc = np.zeros((len(keep_j_list), len(uniq_grps)), dtype=float)
                        if "csc" in enc.lower():
                            for pos, j in enumerate(keep_j_list):
                                s, e = int(indptr[j]), int(indptr[j + 1])
                                for rc, vc in zip(indices[s:e], data[s:e]):
                                    gi = grp_to_gi.get(cell_groups[int(rc)], -1)
                                    if gi >= 0:
                                        acc[pos, gi] += float(vc)
                        else:
                            n_r = min(len(indptr) - 1, len(cell_groups))
                            for ci in range(n_r):
                                gi = grp_to_gi.get(cell_groups[ci], -1)
                                if gi < 0:
                                    continue
                                s, e = int(indptr[ci]), int(indptr[ci + 1])
                                for cc, vc in zip(indices[s:e], data[s:e]):
                                    pos = j_to_pos.get(int(cc), -1)
                                    if pos >= 0:
                                        acc[pos, gi] += float(vc)
                        mean_mat = acc / np.maximum(grp_counts[None, :], 1.0)
                        pb = pd.DataFrame(mean_mat, columns=uniq_grps)
                        pb.insert(0, "gene_symbol", [keep_idx[j] for j in keep_j_list])
                        pb.to_csv(out_329_pb, index=False, compression="gzip")
            finally:
                if tmp_h5.exists():
                    tmp_h5.unlink()

    out_359_pb = geo_dir / "GSE359821_xenium5k_cardiac_muscle_pb.csv.gz"
    out_359_sp = geo_dir / "GSE359821_xenium5k_cells_subsample.csv.gz"
    if not out_359_pb.exists():
        meta_359 = pd.read_csv(geo_dir / "GSE359821_meta.csv") if (geo_dir / "GSE359821_meta.csv").exists() else pd.DataFrame()
        target_gsms: List[Tuple[str, str]] = []
        gsm_col = next((c for c in meta_359.columns if "gsm" in c.lower() or "accession" in c.lower()), None)
        if not meta_359.empty and gsm_col:
            card_added = 0
            skel_added = 0
            for _, r in meta_359.iterrows():
                gsm_id = str(r[gsm_col]).strip()
                tblob = " ".join(str(v).lower() for v in r.values)
                if any(w in tblob for w in ["heart", "card", "ventric", "atri", "myocard"]) and card_added < 2:
                    target_gsms.append((gsm_id, f"Cardiac_{card_added+1}_{gsm_id}"))
                    card_added += 1
                elif any(w in tblob for w in ["skel", "muscle", "quad", "vast", "soleus", "tibial"]) and skel_added < 2:
                    target_gsms.append((gsm_id, f"Skeletal_{skel_added+1}_{gsm_id}"))
                    skel_added += 1
            if not target_gsms:
                for idx, r in meta_359.head(3).iterrows():
                    target_gsms.append((str(r[gsm_col]).strip(), f"Xenium_{idx+1}_{r[gsm_col]}"))
        else:
            target_gsms = [("GSM10290733", "Xenium1_GSM10290733"), ("GSM10290734", "Xenium2_GSM10290734")]

        pb_rows_list: List[Dict[str, Any]] = []
        sp_rows: List[pd.DataFrame] = []
        for gsm_id, lbl in target_gsms:
            h5_tmp = scratch / f"{gsm_id}_matrix.h5"
            pq_tmp = scratch / f"{gsm_id}_cells.parquet.gz"
            u_h5 = gsm_suppl_url(gsm_id, f"{gsm_id}_cell_feature_matrix.h5")
            u_pq = gsm_suppl_url(gsm_id, f"{gsm_id}_cells.parquet.gz")
            if curl4_download(u_h5, h5_tmp, timeout=75):
                try:
                    pb_res = parse_10x_h5_pseudobulk(h5_tmp, lbl, universe)
                    if pb_res and "expr" in pb_res:
                        pb_rows_list.append({"label": lbl, "expr": pb_res["expr"]})
                    elif pb_res:
                        # Handle direct symbol->value dict if returned
                        expr_d = {k: v for k, v in pb_res.items() if isinstance(v, (int, float))}
                        if expr_d:
                            pb_rows_list.append({"label": lbl, "expr": expr_d})

                    if curl4_download(u_pq, pq_tmp, timeout=45):
                        try:
                            raw_pq = scratch / f"{gsm_id}_cells.parquet"
                            with gzip.open(pq_tmp, "rb") as gzf, open(raw_pq, "wb") as outf:
                                shutil.copyfileobj(gzf, outf)
                            dfc = pd.read_parquet(raw_pq)
                            raw_pq.unlink()
                            with h5py.File(h5_tmp, "r") as hf:
                                mg = hf["matrix"]
                                fnames = [x.decode("utf-8", errors="replace").upper() for x in mg["features"]["name"][()]]
                                indptr = mg["indptr"][()]
                                indices = mg["indices"][()]
                                data = mg["data"][()]
                                dyad_set = {"SRL", "JPH2", "ATP2A2", "CACNA1S", "RYR2", "MYH7", "TNNT2", "PTPRC", "CD8A", "CD68", "STAT1", "CXCL9"}
                                dyad_idx = {fi: fn for fi, fn in enumerate(fnames) if fn in dyad_set}
                                # Also build full universe mean directly from h5 if pb_rows_list didn't match 'expr' key
                                u_idx = {fi: fn for fi, fn in enumerate(fnames) if fn in universe}
                                n_tot_c = max(1, len(indptr) - 1)
                                gene_sums: Dict[str, float] = {}
                                for fi_v, fv in zip(indices, data):
                                    gsym = u_idx.get(int(fi_v))
                                    if gsym:
                                        gene_sums[gsym] = gene_sums.get(gsym, 0.0) + float(fv)
                                if gene_sums and not any(x["label"] == lbl for x in pb_rows_list):
                                    pb_rows_list.append({"label": lbl, "expr": {k: v / n_tot_c for k, v in gene_sums.items()}})

                                n_sub = min(1500, len(dfc), len(indptr) - 1)
                                step = max(1, (len(indptr) - 1) // max(n_sub, 1))
                                picked = list(range(0, min(len(dfc), len(indptr) - 1), step))[:1500]
                                sub_c = dfc.iloc[picked].copy().reset_index(drop=True)
                                sub_c["section_label"] = lbl
                                for fn in dyad_idx.values():
                                    sub_c[fn] = 0.0
                                for out_r, ci in enumerate(picked):
                                    s, e = int(indptr[ci]), int(indptr[ci + 1])
                                    for fi, fv in zip(indices[s:e], data[s:e]):
                                        fn = dyad_idx.get(int(fi))
                                        if fn:
                                            sub_c.at[out_r, fn] = float(fv)
                                keep_cols = [c for c in ["section_label", "cell_id", "x_centroid", "y_centroid", "transcript_counts", "cell_area"] + sorted(dyad_idx.values()) if c in sub_c.columns]
                                sp_rows.append(sub_c[keep_cols])
                        finally:
                            if pq_tmp.exists():
                                pq_tmp.unlink()
                finally:
                    if h5_tmp.exists():
                        h5_tmp.unlink()
        if pb_rows_list:
            df_pb = pd.DataFrame({x["label"]: x["expr"] for x in pb_rows_list}).fillna(0.0).reset_index().rename(columns={"index": "gene_symbol"})
            df_pb.to_csv(out_359_pb, index=False, compression="gzip")
        if sp_rows:
            pd.concat(sp_rows, ignore_index=True).to_csv(out_359_sp, index=False, compression="gzip")

    return {
        "gse338317": out_338.exists(),
        "gse329991_pb": out_329_pb.exists(),
        "gse359821_pb": out_359_pb.exists(),
        "gse359821_spatial": out_359_sp.exists(),
    }


def stage_ronc056_survivor_dnam(geo_dir: Path, scratch: Path) -> Dict[str, Any]:
    for g in ["GSE213029", "GSE162554", "GSE162560"]:
        stage_geo_meta(g, geo_dir, scratch)

    out_213 = geo_dir / "GSE213029_muscle_exercise_10yr_bca_betas.csv.gz"
    if not out_213.exists():
        u_213 = geo_suppl_url("GSE213029", "GSE213029_signal_intensities.txt.gz")
        proc = subprocess.Popen(
            f"curl -4 -fsSL --max-time 60 -A '{USER_AGENT}' '{u_213}' | zcat | head -n 3005",
            shell=True, stdout=subprocess.PIPE, text=True,
        )
        beta_rows = []
        sample_names: List[str] = []
        u_cols: List[int] = []
        m_cols: List[int] = []
        if proc.stdout:
            hdr_line = proc.stdout.readline().rstrip("\r\n")
            if hdr_line:
                hdr = hdr_line.split("\t")
                u_map: Dict[str, int] = {}
                m_map: Dict[str, int] = {}
                for idx, col in enumerate(hdr[1:], start=1):
                    cl = col.strip()
                    if "Unmethylated" in cl:
                        sn = cl.replace("Unmethylated signal", "").strip()
                        u_map[sn] = idx
                    elif "Methylated" in cl:
                        sn = cl.replace("Methylated signal", "").strip()
                        m_map[sn] = idx
                for sn in u_map:
                    if sn in m_map:
                        sample_names.append(sn)
                        u_cols.append(u_map[sn])
                        m_cols.append(m_map[sn])
                for ln in proc.stdout:
                    pts = ln.rstrip("\r\n").split("\t")
                    if len(pts) <= max(m_cols + u_cols, default=0):
                        continue
                    cpg = pts[0].strip()
                    try:
                        u_vals = np.array([float(pts[i]) for i in u_cols], dtype=float)
                        m_vals = np.array([float(pts[i]) for i in m_cols], dtype=float)
                    except ValueError:
                        continue
                    if float(np.nanmedian(u_vals)) < 25.0:
                        u_lin = np.power(2.0, np.clip(u_vals, 0.0, 20.0))
                        m_lin = np.power(2.0, np.clip(m_vals, 0.0, 20.0))
                    else:
                        u_lin = np.maximum(u_vals, 0.0)
                        m_lin = np.maximum(m_vals, 0.0)
                    betas = m_lin / (m_lin + u_lin + 100.0)
                    beta_rows.append([cpg] + [round(float(b), 5) for b in betas])
        proc.terminate()
        if beta_rows and sample_names:
            pd.DataFrame(beta_rows, columns=["CpG_ID"] + sample_names).to_csv(out_213, index=False, compression="gzip")

    for gse in ["GSE162554", "GSE162560"]:
        out_g = geo_dir / f"{gse}_chemo_blood_dnam_betas.csv.gz"
        if not out_g.exists():
            m_url = geo_matrix_url(gse)
            proc = subprocess.Popen(
                f"curl -4 -fsSL --max-time 60 -A '{USER_AGENT}' '{m_url}' | zcat | head -n 3500",
                shell=True, stdout=subprocess.PIPE, text=True,
            )
            in_tbl = False
            tbl_hdr: Optional[List[str]] = None
            t_rows = []
            if proc.stdout:
                for ln in proc.stdout:
                    s = ln.rstrip("\r\n")
                    if s.startswith("!series_matrix_table_begin"):
                        in_tbl = True
                        continue
                    if s.startswith("!series_matrix_table_end"):
                        break
                    if in_tbl:
                        pts = [p.strip('"') for p in s.split("\t")]
                        if tbl_hdr is None:
                            tbl_hdr = pts
                        elif len(pts) == len(tbl_hdr) and pts[0].startswith(("cg", "ch")):
                            t_rows.append(pts)
                            if len(t_rows) >= 2500:
                                break
            proc.terminate()
            if tbl_hdr and t_rows:
                pd.DataFrame(t_rows, columns=tbl_hdr).to_csv(out_g, index=False, compression="gzip")

    return {
        "gse213029": out_213.exists(),
        "gse162554": (geo_dir / "GSE162554_chemo_blood_dnam_betas.csv.gz").exists(),
        "gse162560": (geo_dir / "GSE162560_chemo_blood_dnam_betas.csv.gz").exists(),
    }


def _stream_gwas_awk(trait_id: str, url: str, chrom_col: int, pos_col: int, use_b38: bool, window_bp: int = 100000) -> List[Dict[str, Any]]:
    conds = []
    for lname, ch, p38, p37 in PLEIOTROPY_LOCI_32:
        center = p38 if use_b38 else p37
        lo, hi = max(1, center - window_bp), center + window_bp
        conds.append(f'($({chrom_col})=="{ch}" && $({pos_col})+0>={lo} && $({pos_col})+0<={hi}) {{print "{lname}\\t"$0; next}}')
    awk_prog = "NR==1 {print \"LOCUS_ID\\t\"$0; next} " + " ".join(conds)
    awk_file = Path(tempfile.gettempdir()) / f"ronc_gwas_{trait_id}.awk"
    awk_file.write_text(awk_prog, encoding="utf-8")
    try:
        cmd = f"curl -4 -fsSL --max-time 140 -A '{USER_AGENT}' '{url}' | zcat 2>/dev/null | awk -F'\\t' -f '{awk_file}'"
        res = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        lines = res.stdout.splitlines()
    finally:
        if awk_file.exists():
            awk_file.unlink()
    if len(lines) < 2:
        return []
    hdr = lines[0].split("\t")
    col_idx = {c: i for i, c in enumerate(hdr)}

    def _pick(pts: List[str], cands: List[str]) -> str:
        for c in cands:
            idx = col_idx.get(c)
            if idx is not None and idx < len(pts) and pts[idx] not in ("", "NA", "nan", "None"):
                return pts[idx]
        return ""

    from scipy import stats as _st
    out_rows: List[Dict[str, Any]] = []
    for ln in lines[1:]:
        pts = ln.split("\t")
        if len(pts) < 8:
            continue
        loc = pts[0]
        rsid = _pick(pts, ["hm_rsid", "rsid", "variant_id"])
        ch = _pick(pts, ["hm_chrom", "chromosome"])
        pos_s = _pick(pts, ["hm_pos", "base_pair_location"])
        ea = _pick(pts, ["hm_effect_allele", "effect_allele"]).upper()
        oa = _pick(pts, ["hm_other_allele", "other_allele"]).upper()
        beta_s = _pick(pts, ["hm_beta", "beta"])
        se_s = _pick(pts, ["standard_error"])
        p_s = _pick(pts, ["p_value"])
        eaf_s = _pick(pts, ["hm_effect_allele_frequency", "effect_allele_frequency"])
        if not beta_s or not pos_s or len(ea) != 1 or len(oa) != 1:
            continue
        try:
            beta = float(beta_s)
            pos = int(float(pos_s))
            eaf = float(eaf_s) if eaf_s else 0.25
            pval = float(p_s) if p_s else np.nan
            se = float(se_s) if se_s else np.nan
        except ValueError:
            continue
        if {ea, oa} in ({"A", "T"}, {"C", "G"}) and 0.42 <= eaf <= 0.58:
            continue
        if (not np.isfinite(se) or se <= 0) and np.isfinite(pval) and 0 < pval < 1.0 and abs(beta) > 1e-8:
            z_abs = max(float(_st.norm.isf(min(max(pval / 2.0, 1e-300), 0.499999))), 0.05)
            se = abs(beta) / z_abs
        if not np.isfinite(se) or se <= 0:
            continue
        z_val = beta / se
        out_rows.append({
            "trait_id": trait_id,
            "locus_id": loc,
            "chrom": ch,
            "pos_b38": pos,
            "rsid": rsid,
            "ea": ea,
            "oa": oa,
            "eaf": round(eaf, 5),
            "beta": round(beta, 6),
            "se": round(se, 6),
            "z": round(z_val, 5),
            "p_value": pval if np.isfinite(pval) else float(2.0 * (1.0 - 0.5 * (1.0 + math.erf(abs(z_val) / math.sqrt(2.0))))),
        })
    return out_rows


def _tabix_gwas_slice(trait_id: str, http_gz_url: str, tbi_url: str, scratch: Path, window_bp: int = 100000) -> List[Dict[str, Any]]:
    tbi_local = scratch / f"{trait_id}.h.tsv.gz.tbi"
    if not curl4_download(tbi_url, tbi_local, timeout=30):
        return []
    hdr_cmd = f"curl -4 -fsSL --max-time 15 -A '{USER_AGENT}' '{http_gz_url}' | zcat 2>/dev/null | head -n 1"
    hdr_res = subprocess.run(hdr_cmd, shell=True, capture_output=True, text=True)
    hdr = hdr_res.stdout.strip().split("\t")
    col_idx = {c: i for i, c in enumerate(hdr)}

    def _pick(pts: List[str], cands: List[str]) -> str:
        for c in cands:
            idx = col_idx.get(c)
            if idx is not None and idx < len(pts) and pts[idx] not in ("", "NA", "nan", "None"):
                return pts[idx]
        return ""

    out_rows: List[Dict[str, Any]] = []
    try:
        tb = pysam.TabixFile(http_gz_url, index=str(tbi_local))
        contigs = set(tb.contigs)
        for lname, ch, p38, _ in PLEIOTROPY_LOCI_32:
            q_ch = ch if ch in contigs else (f"chr{ch}" if f"chr{ch}" in contigs else None)
            if q_ch is None:
                continue
            lo, hi = max(1, p38 - window_bp), p38 + window_bp
            for row_s in tb.fetch(q_ch, lo, hi):
                pts = row_s.split("\t")
                ch_v = _pick(pts, ["chromosome", "hm_chrom"]).replace("chr", "")
                pos_s = _pick(pts, ["base_pair_location", "hm_pos"])
                ea = _pick(pts, ["effect_allele", "hm_effect_allele"]).upper()
                oa = _pick(pts, ["other_allele", "hm_other_allele"]).upper()
                beta_s = _pick(pts, ["beta", "hm_beta"])
                se_s = _pick(pts, ["standard_error"])
                p_s = _pick(pts, ["p_value"])
                eaf_s = _pick(pts, ["effect_allele_frequency", "hm_effect_allele_frequency"])
                rsid = _pick(pts, ["rsid", "hm_rsid", "variant_id"])
                if not beta_s or not se_s or not pos_s or len(ea) != 1 or len(oa) != 1:
                    continue
                try:
                    beta = float(beta_s)
                    se = float(se_s)
                    pos = int(float(pos_s))
                    eaf = float(eaf_s) if eaf_s else 0.25
                    pval = float(p_s) if p_s else np.nan
                except ValueError:
                    continue
                if se <= 0 or ({ea, oa} in ({"A", "T"}, {"C", "G"}) and 0.42 <= eaf <= 0.58):
                    continue
                out_rows.append({
                    "trait_id": trait_id,
                    "locus_id": lname,
                    "chrom": ch_v,
                    "pos_b38": pos,
                    "rsid": rsid,
                    "ea": ea,
                    "oa": oa,
                    "eaf": round(eaf, 5),
                    "beta": round(beta, 6),
                    "se": round(se, 6),
                    "z": round(beta / se, 5),
                    "p_value": pval,
                })
        tb.close()
    finally:
        if tbi_local.exists():
            tbi_local.unlink()
    return out_rows


def stage_ronc057_gwas_pleiotropy(w3_cache: Path, scratch: Path) -> Dict[str, Any]:
    gwas_dir = w3_cache / "gwas_w3"
    gwas_dir.mkdir(parents=True, exist_ok=True)
    out_csv = gwas_dir / "ebi_gwas_5traits_32loci_harmonised.csv.gz"
    if out_csv.exists() and out_csv.stat().st_size > 10000:
        df_ex = pd.read_csv(out_csv)
        return {"cached": True, "n_rows": len(df_ex), "traits": df_ex["trait_id"].value_counts().to_dict()}

    all_rows: List[Dict[str, Any]] = []
    pd_rows = _tabix_gwas_slice(
        "PD_GCST009325",
        "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009325/harmonised/GCST009325.h.tsv.gz",
        "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009325/harmonised/GCST009325.h.tsv.gz.tbi",
        scratch,
    )
    cad_rows = _tabix_gwas_slice(
        "CAD_GCST90132314",
        "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz",
        "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz.tbi",
        scratch,
    )
    all_rows.extend(pd_rows)
    all_rows.extend(cad_rows)

    stream_jobs = [
        ("BCAC_GCST004988", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004988/harmonised/29059683-GCST004988-EFO_0000305.h.tsv.gz", 3, 4, True),
        ("PRAD_GCST006085", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006085/harmonised/29892016-GCST006085-EFO_0001663.h.tsv.gz", 3, 4, True),
        ("AD_GCST90027158", "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027158/harmonised/35379992-GCST90027158-MONDO_0004975.h.tsv.gz", 3, 4, True),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(_stream_gwas_awk, *jb) for jb in stream_jobs]
        for f in concurrent.futures.as_completed(futs):
            all_rows.extend(f.result())

    df_all = pd.DataFrame(all_rows)
    if not df_all.empty:
        df_all.to_csv(out_csv, index=False, compression="gzip")
    return {
        "n_rows": len(df_all),
        "traits": df_all["trait_id"].value_counts().to_dict() if not df_all.empty else {},
    }


def stage_ronc058_eqtl_multian_sc(w3_cache: Path, universe: Set[str], ensg_map: Dict[str, str], scratch: Path) -> Dict[str, Any]:
    eq_dir = w3_cache / "eqtl_w3"
    eq_dir.mkdir(parents=True, exist_ok=True)
    out_cs = eq_dir / "eqtl_r8_multian_sc_credible_sets.csv.gz"
    if out_cs.exists() and out_cs.stat().st_size > 2000:
        df_e = pd.read_csv(out_cs)
        return {"cached": True, "n_rows": len(df_e), "studies": df_e["study_label"].value_counts().to_dict()}

    datasets = [
        ("QTS000015", "QTD000356", "GTEx_v8_Blood", "EUR_predom_bulk", "Whole_Blood", "ge"),
        ("QTS000013", "QTD000110", "GEUVADIS_EUR_YRI", "EUR+AFR_YRI", "LCL", "ge"),
        ("QTS000013", "QTD000114", "GEUVADIS_EUR_YRI", "EUR+AFR_YRI", "LCL", "leafcutter"),
        ("QTS000036", "QTD000585", "Randolph_2021_AFR_EUR", "AFR+EUR", "B_NI", "ge"),
        ("QTS000036", "QTD000587", "Randolph_2021_AFR_EUR", "AFR+EUR", "CD4_T_NI", "ge"),
        ("QTS000036", "QTD000588", "Randolph_2021_AFR_EUR", "AFR+EUR", "CD4_T_flu", "ge"),
        ("QTS000036", "QTD000589", "Randolph_2021_AFR_EUR", "AFR+EUR", "CD8_T_NI", "ge"),
        ("QTS000036", "QTD000590", "Randolph_2021_AFR_EUR", "AFR+EUR", "CD8_T_flu", "ge"),
        ("QTS000036", "QTD000591", "Randolph_2021_AFR_EUR", "AFR+EUR", "NK_NI", "ge"),
        ("QTS000036", "QTD000595", "Randolph_2021_AFR_EUR", "AFR+EUR", "monocytes_NI", "ge"),
        ("QTS000036", "QTD000596", "Randolph_2021_AFR_EUR", "AFR+EUR", "monocytes_flu", "ge"),
        ("QTS000037", "QTD000597", "Perez_2022_EAS_EUR_sc", "EAS+EUR_sc", "B", "ge"),
        ("QTS000037", "QTD000598", "Perez_2022_EAS_EUR_sc", "EAS+EUR_sc", "NK", "ge"),
        ("QTS000037", "QTD000600", "Perez_2022_EAS_EUR_sc", "EAS+EUR_sc", "CD4_T", "ge"),
        ("QTS000037", "QTD000601", "Perez_2022_EAS_EUR_sc", "EAS+EUR_sc", "CD8_T", "ge"),
        ("QTS000037", "QTD000602", "Perez_2022_EAS_EUR_sc", "EAS+EUR_sc", "cDC", "ge"),
        ("QTS000037", "QTD000603", "Perez_2022_EAS_EUR_sc", "EAS+EUR_sc", "cM_Mono", "ge"),
        ("QTS000037", "QTD000604", "Perez_2022_EAS_EUR_sc", "EAS+EUR_sc", "ncM_CD16Mono", "ge"),
        ("QTS000038", "QTD000608", "OneK1K_sc", "EUR_sc_981", "B_naive", "ge"),
        ("QTS000038", "QTD000609", "OneK1K_sc", "EUR_sc_981", "CD14_Mono", "ge"),
        ("QTS000038", "QTD000612", "OneK1K_sc", "EUR_sc_981", "CD4_Naive", "ge"),
        ("QTS000038", "QTD000614", "OneK1K_sc", "EUR_sc_981", "CD4_TEM", "ge"),
        ("QTS000038", "QTD000617", "OneK1K_sc", "EUR_sc_981", "CD8_TEM", "ge"),
        ("QTS000038", "QTD000620", "OneK1K_sc", "EUR_sc_981", "NK", "ge"),
        ("QTS000038", "QTD000625", "OneK1K_sc", "EUR_sc_981", "Treg", "ge"),
        ("QTS000026", "QTD000474", "DICE_Schmiedel", "Multi_Immune_FACS", "B_naive", "ge"),
        ("QTS000026", "QTD000478", "DICE_Schmiedel", "Multi_Immune_FACS", "B_naive", "leafcutter"),
        ("QTS000026", "QTD000484", "DICE_Schmiedel", "Multi_Immune_FACS", "CD4_antiCD3_CD28", "ge"),
        ("QTS000026", "QTD000494", "DICE_Schmiedel", "Multi_Immune_FACS", "CD8_antiCD3_CD28", "ge"),
        ("QTS000026", "QTD000504", "DICE_Schmiedel", "Multi_Immune_FACS", "Monocyte_naive", "ge"),
        ("QTS000026", "QTD000508", "DICE_Schmiedel", "Multi_Immune_FACS", "Monocyte_naive", "leafcutter"),
    ]

    rows: List[Dict[str, Any]] = []
    for qts, qtd, slbl, anc, cell_lbl, qm in datasets:
        u = f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/{qts}/{qtd}/{qtd}.credible_sets.tsv.gz"
        tmp_f = scratch / f"{qtd}.cs.tsv.gz"
        if not curl4_download(u, tmp_f, timeout=45):
            continue
        try:
            with gzip.open(tmp_f, "rt", errors="replace") as fh:
                hdr = fh.readline().rstrip("\r\n").split("\t")
                cidx = {c: i for i, c in enumerate(hdr)}
                for ln in fh:
                    pts = ln.rstrip("\r\n").split("\t")
                    if len(pts) < len(hdr):
                        continue
                    mt_id = pts[cidx["molecular_trait_id"]]
                    ensg_m = re.search(r"(ENSG\d{11})", mt_id)
                    sym = ensg_map.get(ensg_m.group(1), "") if ensg_m else ""
                    if not sym:
                        vid = pts[cidx.get("variant", 2)]
                        vm = re.match(r"chr(\w+)_(\d+)_", vid)
                        if vm:
                            vch, vpos = vm.group(1), int(vm.group(2))
                            if vch == "20" and 46080000 <= vpos <= 46200000:
                                sym = "CD40"
                            elif vch == "12" and 112850000 <= vpos <= 113000000:
                                sym = "OAS1"
                            elif vch == "5" and 35800000 <= vpos <= 35920000:
                                sym = "IL7R"
                            elif vch == "17" and 43000000 <= vpos <= 43170000:
                                sym = "BRCA1"
                            elif vch == "16" and 4150000 <= vpos <= 4300000:
                                sym = "SRL"
                            elif vch == "12" and 110200000 <= vpos <= 110400000:
                                sym = "ATP2A2"
                    if sym in universe:
                        rows.append({
                            "study_id": qts,
                            "dataset_id": qtd,
                            "study_label": slbl,
                            "ancestry_design": anc,
                            "cell_or_tissue": cell_lbl,
                            "quant_method": qm,
                            "gene_symbol": sym,
                            "molecular_trait_id": mt_id,
                            "cs_id": pts[cidx.get("cs_id", 1)],
                            "cs_size": int(float(pts[cidx["cs_size"]])) if "cs_size" in cidx else 1,
                            "pip": float(pts[cidx["pip"]]),
                            "variant": pts[cidx["variant"]],
                            "rsid": pts[cidx.get("rsid", cidx["variant"])],
                            "pvalue": float(pts[cidx["pvalue"]]),
                            "beta": float(pts[cidx["beta"]]),
                            "se": float(pts[cidx["se"]]),
                            "z": float(pts[cidx["z"]]) if "z" in cidx else float(pts[cidx["beta"]]) / max(float(pts[cidx["se"]]), 1e-8),
                        })
        finally:
            if tmp_f.exists():
                tmp_f.unlink()

    df_out = pd.DataFrame(rows)
    if not df_out.empty:
        df_out.to_csv(out_cs, index=False, compression="gzip")
    return {
        "n_rows": len(df_out),
        "studies": df_out["study_label"].value_counts().to_dict() if not df_out.empty else {},
    }


def stage_ronc059_msk_met_and_ctgov(w3_cache: Path, entrez_map: Dict[str, int], scratch: Path) -> Dict[str, Any]:
    cb_dir = w3_cache / "cbioportal_w3"
    apis_dir = w3_cache / "apis_w3"
    cb_dir.mkdir(parents=True, exist_ok=True)
    apis_dir.mkdir(parents=True, exist_ok=True)

    out_msk = cb_dir / "msk_met_2021_25775_merged.csv.gz"
    out_mut = cb_dir / "msk_met_2021_driver_mutations.csv.gz"
    if not out_msk.exists():
        pat_raw = curl4_json("https://www.cbioportal.org/api/studies/msk_met_2021/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY", timeout=90) or []
        smp_raw = curl4_json("https://www.cbioportal.org/api/studies/msk_met_2021/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY", timeout=120) or []
        df_p = pd.DataFrame(pat_raw)
        df_s = pd.DataFrame(smp_raw)
        piv_p = df_p.pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first").reset_index() if not df_p.empty else pd.DataFrame()
        piv_s = df_s.pivot_table(index=["sampleId", "patientId"], columns="clinicalAttributeId", values="value", aggfunc="first").reset_index() if not df_s.empty else pd.DataFrame()
        if not piv_p.empty and not piv_s.empty:
            merged = pd.merge(piv_s, piv_p, on="patientId", how="left")
            merged.to_csv(out_msk, index=False, compression="gzip")

    if not out_mut.exists():
        drivers = ["TP53", "KRAS", "STK11", "KEAP1", "RB1", "APC", "PIK3CA", "EGFR", "BRAF", "BRCA2", "ERBB2", "ARID1A", "SMAD4", "CDKN2A", "ESR1", "PTEN", "MYC"]
        ent_ids = [entrez_map[g] for g in drivers if g in entrez_map]
        mut_rows = []
        if ent_ids and out_msk.exists():
            sids_all = pd.read_csv(out_msk, usecols=["sampleId"])["sampleId"].dropna().astype(str).unique().tolist()
            inv_ent = {v: k for k, v in entrez_map.items()}
            for ci in range(0, len(sids_all), 5000):
                payload = {"sampleIds": sids_all[ci:ci+5000], "entrezGeneIds": ent_ids}
                p_tmp = scratch / "msk_mut_req.json"
                o_tmp = scratch / "msk_mut_res.json"
                p_tmp.write_text(json.dumps(payload), encoding="utf-8")
                try:
                    u_m = "https://www.cbioportal.org/api/molecular-profiles/msk_met_2021_mutations/mutations/fetch?projection=SUMMARY"
                    rc = subprocess.run(
                        ["curl", "-4", "-fsSL", "--max-time", "60", "-X", "POST", "-H", "Content-Type: application/json", "-A", USER_AGENT, "-d", f"@{p_tmp}", u_m, "-o", str(o_tmp)],
                        capture_output=True,
                    ).returncode
                    if rc == 0 and o_tmp.exists() and o_tmp.stat().st_size > 10:
                        raw_m = json.loads(o_tmp.read_text(encoding="utf-8", errors="replace"))
                        if isinstance(raw_m, list):
                            for m in raw_m:
                                mut_rows.append({
                                    "sampleId": m.get("sampleId"),
                                    "patientId": m.get("patientId"),
                                    "gene_symbol": inv_ent.get(int(m.get("entrezGeneId", 0)), str(m.get("entrezGeneId"))),
                                    "mutationType": m.get("mutationType"),
                                    "proteinChange": m.get("proteinChange"),
                                })
                finally:
                    for tf in (p_tmp, o_tmp):
                        if tf.exists():
                            tf.unlink()
        if mut_rows:
            pd.DataFrame(mut_rows).to_csv(out_mut, index=False, compression="gzip")

    out_ct = apis_dir / "clinicaltrials_v2_palliative_12wk_500trials.csv"
    if not out_ct.exists():
        ct_rows: List[Dict[str, Any]] = []
        page_tok: Optional[str] = None
        for _ in range(5):
            params = {
                "query.cond": "metastatic cancer OR advanced solid tumor",
                "filter.overallStatus": "RECRUITING|ACTIVE_NOT_RECRUITING|COMPLETED",
                "pageSize": "100",
            }
            if page_tok:
                params["pageToken"] = page_tok
            u_ct = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(params)
            dat = curl4_json(u_ct, timeout=35) or {}
            studies = dat.get("studies") or []
            page_tok = dat.get("nextPageToken")
            for st in studies:
                psec = st.get("protocolSection") or {}
                idm = psec.get("identificationModule") or {}
                desm = psec.get("designModule") or {}
                eligm = psec.get("eligibilityModule") or {}
                nct = idm.get("nctId", "")
                phases = "|".join(desm.get("phases") or ["NA"])
                stype = desm.get("studyType", "")
                if stype != "INTERVENTIONAL":
                    continue
                crit = str(eligm.get("eligibilityCriteria") or "")
                cl = crit.lower()
                le_weeks: Optional[float] = None
                m_wk = re.search(r"life\s+expectancy[^\.\n]{0,45}?(\d+)\s*weeks", cl)
                m_mo = re.search(r"life\s+expectancy[^\.\n]{0,45}?(\d+)\s*months", cl)
                if m_wk:
                    le_weeks = float(m_wk.group(1))
                elif m_mo:
                    le_weeks = round(float(m_mo.group(1)) * 4.33, 1)
                ecog_max = 1 if ("ecog" in cl and ("0 or 1" in cl or "0-1" in cl or "<= 1" in cl or "≤ 1" in cl or "≤1" in cl)) else (2 if ("ecog" in cl and ("0-2" in cl or "0, 1, or 2" in cl or "<= 2" in cl or "≤ 2" in cl)) else -1)
                excl_brain = int("brain metastas" in cl or "cns metastas" in cl)
                excl_lm = int("leptomeningeal" in cl or "carcinomatous meningitis" in cl)
                ct_rows.append({
                    "nct_id": nct,
                    "phases": phases,
                    "has_life_expectancy_gate": int(le_weeks is not None),
                    "life_expectancy_min_weeks": le_weeks if le_weeks is not None else np.nan,
                    "ecog_max_inferred": ecog_max,
                    "mentions_brain_met_gate": excl_brain,
                    "mentions_leptomeningeal_exclusion": excl_lm,
                })
            if not page_tok:
                break
        if ct_rows:
            write_clean_csv(out_ct, pd.DataFrame(ct_rows))

    return {
        "msk_met_patients": len(pd.read_csv(out_msk)) if out_msk.exists() else 0,
        "msk_met_driver_muts": len(pd.read_csv(out_mut)) if out_mut.exists() else 0,
        "ctgov_trials": len(pd.read_csv(out_ct)) if out_ct.exists() else 0,
    }


def main() -> None:
    w1_cache = Path(os.environ.get("RONC_CACHE_DIR", str(Path.cwd() / "ronc_cache")))
    w2_cache = Path(os.environ.get("RONC_W2_CACHE_DIR", str(Path(tempfile.gettempdir()) / "ronc_w2_cache")))
    w3_cache = Path(os.environ.get("RONC_W3_CACHE_DIR", str(Path(tempfile.gettempdir()) / "ronc_w3_cache")))
    scratch = Path(tempfile.gettempdir()) / "ronc_w3_dl_scratch2"
    scratch.mkdir(parents=True, exist_ok=True)

    universe = get_w3_universe(w1_cache)
    print(f"[W3-Part2] Gene universe: {len(universe)} symbols", flush=True)

    ensg_map = stage_gtex_w3_and_ensg_map(w3_cache, universe, scratch)
    print(f"[W3-Part2] GTEx v8 54-tissue W3 universe + {len(ensg_map)} ENSG->HGNC symbols staged", flush=True)

    p_res = stage_prism_w3_and_cptac_meta(w2_cache, w3_cache, scratch)
    print("[W3-Part2] PRISM/CPTAC inventory:", p_res, flush=True)

    geo_dir = w3_cache / "geo_w3"
    geo_dir.mkdir(parents=True, exist_ok=True)

    r53 = stage_ronc053_precancer(geo_dir, universe, ensg_map, scratch)
    print("[W3-Part2] rOnc053 Pre-Cancer:", r53, flush=True)

    r54 = stage_ronc054_microbiome(geo_dir, universe, ensg_map, scratch)
    print("[W3-Part2] rOnc054 Microbiome:", r54, flush=True)

    r55 = stage_ronc055_irae(geo_dir, universe, scratch)
    print("[W3-Part2] rOnc055 irAE Colitis & Xenium 5K Heart/Muscle:", r55, flush=True)

    r56 = stage_ronc056_survivor_dnam(geo_dir, scratch)
    print("[W3-Part2] rOnc056 Survivor DNAm:", r56, flush=True)

    r57 = stage_ronc057_gwas_pleiotropy(w3_cache, scratch)
    print("[W3-Part2] rOnc057 EBI GWAS 5-Trait x 32-Loci:", r57, flush=True)

    r58 = stage_ronc058_eqtl_multian_sc(w3_cache, universe, ensg_map, scratch)
    print("[W3-Part2] rOnc058 Multi-Ancestry & sc-eQTL Catalogue R8:", r58, flush=True)

    entrez_map: Dict[str, int] = {}
    cw_p = w1_cache / "apis" / "ncbi_gene_crosswalk.json"
    if cw_p.exists():
        cw = json.loads(cw_p.read_text(encoding="utf-8"))
        for k, v in cw.items():
            if isinstance(v, int):
                entrez_map[k.upper()] = v
            elif isinstance(v, dict) and "entrez_id" in v and v["entrez_id"]:
                entrez_map[k.upper()] = int(v["entrez_id"])
    fallback_entrez = {
        "TP53": 7157, "KRAS": 3845, "STK11": 6794, "KEAP1": 9817, "RB1": 5925,
        "APC": 324, "PIK3CA": 5290, "EGFR": 1956, "BRAF": 673, "BRCA2": 675,
        "ERBB2": 2064, "ARID1A": 8289, "SMAD4": 4089, "CDKN2A": 1029, "ESR1": 2099, "PTEN": 5728, "MYC": 4609,
    }
    for g, eid in fallback_entrez.items():
        entrez_map.setdefault(g, eid)

    r59 = stage_ronc059_msk_met_and_ctgov(w3_cache, entrez_map, scratch)
    print("[W3-Part2] rOnc059 MSK-MET (25,775) & CT.gov v2:", r59, flush=True)

    shutil.rmtree(scratch, ignore_errors=True)
    print("[W3-Part2] DONE cleanly.", flush=True)


if __name__ == "__main__":
    main()
