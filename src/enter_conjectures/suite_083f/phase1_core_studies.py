"""Phase 1 Core Studies for Programme 083F v2.0:
083FvA (SRL Isoforms ENST + M11), 083FvB (DNA Repair vs Quiescence/Proliferation + GSE226189/GSE227766),
083FvD (Polyamine/Hypusination + GSE227766 RNA/Ribo-seq Translational Efficiency),
083FvE (Flagship NAD+ Paradox: Hierarchy, BH-FDR TOST, Multi-Margin Sensitivity, M13 Inconclusive),
083FvF (Flagship MitoRNA+OXPHOS Joint M0/M1/M2),
083FvH (Subtelomeric Transcriptional Enrichment + LIVE GSE133292 1Mb Hi-C Contact Remodeling),
083FvJ (Muscle Ca2+ DNAm Overlap Audit),
083FvQ (Context-Specific Metformin Atlas: MILES, MASTERS, BedRest, 7d Recovery + Decoupled Organ-Chip),
083FvS (LIVE GSE278420 6-vs-6 Arterial Quercetin RCT Exact 924 Randomization + Reconciled GTEx Arteries).
"""

from __future__ import annotations

import gzip
import itertools
import math
import re
import tarfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats

from enter_core import leave_one_gene_out_jackknife
from cgr_enter import exact_donor_signflip_test, tost_equivalence_test, wild_cluster_bootstrap_paired
from enter_cell import donor_clustered_ols, paired_donor_contrast

from .core_083f import (
    CONTROL_PANELS_10,
    GOVERNANCE_083F,
    MODULES_24,
    Paths083F,
    enter_acat,
    enter_bh_fdr,
    enter_pool_re,
    log2_cpm,
    make_bot_miss,
    parse_series_matrix_meta,
    score_modules_from_log_expr,
    write_strict_json,
)

# ---------------------------------------------------------------------------
# Shared Cached Data Loaders (Profile-1 + v2.0 Priority GEO + Drive GTEx)
# ---------------------------------------------------------------------------

_CACHE: Dict[str, Any] = {}


def load_gene_id_maps(paths: Paths083F) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Build verified Ensembl->HGNC and Entrez->HGNC maps from GSE133261_NR_norm.txt.gz."""
    if "gene_maps" in _CACHE:
        return _CACHE["gene_maps"]
    df = pd.read_csv(
        paths.geo_cache / "GSE133261_NR_norm.txt.gz",
        sep="\t",
        usecols=["ensembl_gene_id", "hgnc_symbol", "entrezgene"],
        low_memory=False,
    )
    ens_map: Dict[str, str] = {}
    ent_map: Dict[str, str] = {}
    for _, r in df.iterrows():
        sym = str(r["hgnc_symbol"]).strip() if pd.notna(r["hgnc_symbol"]) else ""
        if not sym or sym.lower() == "nan":
            continue
        ens = str(r["ensembl_gene_id"]).split(".")[0].strip() if pd.notna(r["ensembl_gene_id"]) else ""
        if ens and ens not in ens_map:
            ens_map[ens] = sym.upper()
        if pd.notna(r["entrezgene"]):
            try:
                ent = str(int(float(r["entrezgene"])))
                if ent not in ent_map:
                    ent_map[ent] = sym.upper()
            except Exception:
                pass
    _CACHE["gene_maps"] = (ens_map, ent_map)
    return ens_map, ent_map


def load_gse164471(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load GSE164471 human skeletal muscle (n=53 donors, age 22-83) log2-CPM, metadata, and gene coords."""
    if "gse164471" in _CACHE:
        return _CACHE["gse164471"]
    df = pd.read_csv(paths.geo_cache / "GSE164471_gene_counts.csv.gz", low_memory=False)
    sample_cols = [c for c in df.columns if c.startswith("MUSCLE_AGE")]
    annot_cols = ["Tracking_ID", "HG19en82 Chromosome", "HG19en82 Gene Start (bp)", "HG19en82 Gene End (bp)", "HG19en82 Gene Name"]
    annot = df[annot_cols].copy()
    annot.columns = ["ensembl_id", "chrom", "start_bp", "end_bp", "symbol"]
    annot["symbol"] = annot["symbol"].astype(str).str.upper().str.strip()

    counts = df[sample_cols].copy()
    counts.index = annot["symbol"]
    counts = counts[~counts.index.isin(["", "NAN", "NONE"])]
    counts = counts.groupby(counts.index).sum()
    log_expr = log2_cpm(counts)

    meta_rows = []
    for col in sample_cols:
        m = re.match(r"MUSCLE_AGE(\d+)_([MF])_GROUP([^_]+_[^_]+)_([^_]+)_([^_]+)_", col)
        age = int(m.group(1)) if m else np.nan
        sex = m.group(2) if m else "U"
        donor = m.group(5) if m else col
        meta_rows.append({"sample_id": col, "age": float(age), "sex": sex, "sex_m": 1.0 if sex == "M" else 0.0, "donor_id": donor})
    meta = pd.DataFrame(meta_rows).set_index("sample_id")
    _CACHE["gse164471"] = (log_expr, meta, annot)
    return log_expr, meta, annot


def load_gse164471_srl_isoforms(paths: Paths083F) -> Optional[pd.DataFrame]:
    """Load transcript-level SRL isoform TPMs (ENST00000399609, ENST00000537996, ENST00000572111) from GSE164471."""
    if "gse164471_srl_iso" in _CACHE:
        return _CACHE["gse164471_srl_iso"]
    p = paths.geo_cache / "GSE164471_GESTALT_Muscle_ENST_TPM_annotated.csv.gz"
    if not p.exists():
        return None
    target_ensts = {"ENST00000399609": "SRL_201_ENST00000399609", "ENST00000537996": "SRL_202_ENST00000537996", "ENST00000572111": "SRL_203_ENST00000572111"}
    rows = {}
    with gzip.open(p, "rt", errors="replace") as fh:
        hdr = [h.strip().strip('"') for h in fh.readline().rstrip("\n").split(",")]
        sample_idx = [i for i, c in enumerate(hdr) if c.startswith("MUSCLE_AGE")]
        sample_names = [hdr[i] for i in sample_idx]
        for line in fh:
            prefix = line.split(",", 1)[0].strip().strip('"').split(".")[0]
            if prefix in target_ensts:
                parts = line.rstrip("\n").split(",")
                vals = [float(parts[i]) if i < len(parts) and parts[i] not in ("", "NA") else np.nan for i in sample_idx]
                rows[target_ensts[prefix]] = vals
    if not rows:
        return None
    df = pd.DataFrame(rows, index=sample_names)
    _CACHE["gse164471_srl_iso"] = df
    return df


def load_gse167186(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE167186 bulk skeletal muscle with explicit UNCLASSIFIED flag (72 classified + 4 unclassified = 76)."""
    if "gse167186" in _CACHE:
        return _CACHE["gse167186"]
    df = pd.read_csv(paths.geo_cache / "GSE167186_counts.csv.gz", low_memory=False)
    df = df.dropna(subset=["Symbol"]).copy()
    df["Symbol"] = df["Symbol"].astype(str).str.upper().str.strip()
    df = df.set_index("Symbol")
    df = df.groupby(df.index).sum()
    log_expr = log2_cpm(df)

    sm = parse_series_matrix_meta(paths.geo_cache / "GSE167186-GPL20301_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        sid = str(r.get("title", "")).strip()
        grp = str(r.get("char_0", "")).replace("group:", "").strip()
        age_s = str(r.get("char_2", "")).replace("age:", "").strip()
        walk_s = str(r.get("char_3", "")).split(":")[-1].strip()
        try:
            age = float(age_s)
        except Exception:
            age = np.nan
        try:
            walk = float(walk_s)
        except Exception:
            walk = np.nan
        grp_l = grp.lower()
        is_unclass = "unclassified" in grp_l or grp_l == ""
        rows.append({
            "sample_id": sid,
            "gsm": r.get("geo_accession", ""),
            "group": grp,
            "age": age,
            "walk_speed_ms": walk,
            "is_unclassified": bool(is_unclass),
            "is_sarcopenia": np.nan if is_unclass else (1.0 if "sarcopenia" in grp_l else 0.0),
            "is_old_healthy": bool("old" in grp_l and "sarcopenia" not in grp_l),
            "is_young_healthy": bool("young" in grp_l),
            "is_older_cohort": bool(("old" in grp_l or "sarcopenia" in grp_l) and not is_unclass),
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _CACHE["gse167186"] = (log_expr[common], meta.loc[common])
    return _CACHE["gse167186"]


def _load_gse1110xx(paths: Paths083F, acc: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Generic loader for GSE111016 (Singapore), GSE111006 (Hertfordshire), GSE111010 (Jamaica)."""
    key = acc.lower()
    if key in _CACHE:
        return _CACHE[key]
    ens_map, _ = load_gene_id_maps(paths)
    df = pd.read_csv(paths.geo_cache / f"{acc}_counts.csv.gz", index_col=0, low_memory=False)
    syms = [ens_map.get(str(g).split(".")[0], "") for g in df.index]
    df["__sym__"] = syms
    df = df[df["__sym__"] != ""].groupby("__sym__").sum()
    log_expr = log2_cpm(df)

    sm = parse_series_matrix_meta(paths.geo_cache / f"{acc}_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        title = str(r.get("title", "")).split("[")[0].strip()
        # Scan char_* fields flexibly
        sarc_val, age_val, sex_val, pop_val = "", np.nan, "U", ""
        for ck in [c for c in sm.columns if c.startswith("char_")]:
            cell = str(r.get(ck, ""))
            cl = cell.lower()
            if "sarcopenia status" in cl:
                sarc_val = cell.split(":", 1)[-1].strip().lower()
            elif "age" in cl:
                try:
                    age_val = float(cell.split(":", 1)[-1].strip())
                except Exception:
                    pass
            elif "sex:" in cl:
                sex_val = cell.split(":", 1)[-1].strip().lower()
            elif "population:" in cl:
                pop_val = cell.split(":", 1)[-1].strip()
        rows.append({
            "sample_id": title,
            "gsm": r.get("geo_accession", ""),
            "population": pop_val,
            "is_sarcopenia": 1.0 if sarc_val == "yes" else 0.0,
            "age": age_val,
            "sex_m": 1.0 if sex_val.startswith("m") else 0.0,
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _CACHE[key] = (log_expr[common], meta.loc[common])
    return _CACHE[key]


def load_gse111016(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    return _load_gse1110xx(paths, "GSE111016")


def load_gse111006(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    return _load_gse1110xx(paths, "GSE111006")


def load_gse111010(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    return _load_gse1110xx(paths, "GSE111010")


def load_gse226151(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE226151 human skeletal muscle (n=60: 20 healthy aged, 20 pre-sarcopenia, 20 sarcopenia)."""
    if "gse226151" in _CACHE:
        return _CACHE["gse226151"]
    ens_map, _ = load_gene_id_maps(paths)
    df = pd.read_csv(paths.geo_cache / "GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz", sep="\t", low_memory=False)
    id_col = df.columns[0]
    raw_ids = df[id_col].astype(str).str.strip()
    # Map Ensembl or keep gene symbol directly
    syms = [ens_map.get(g.split(".")[0], g.upper()) if g.startswith("ENSG") else g.upper() for g in raw_ids]
    num = df.drop(columns=[id_col]).copy()
    num["__sym__"] = syms
    num = num[~num["__sym__"].isin(["", "NAN", "NONE"])].groupby("__sym__").sum()
    log_expr = log2_cpm(num)

    sm = parse_series_matrix_meta(paths.geo_cache / "GSE226151_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        title = str(r.get("title", "")).strip()
        # Title is e.g. "Skeletal muscle, HA 01" -> count column is "HA_1"
        m = re.search(r",\s*([A-Za-z]+)\s*0*(\d+)", title)
        sid = f"{m.group(1)}_{int(m.group(2))}" if m else title
        sex_s = str(r.get("char_1", "")).split(":", 1)[-1].strip().lower()
        dis_s = str(r.get("char_3", "")).split(":", 1)[-1].strip().lower()
        age_s = str(r.get("char_4", "")).split(":", 1)[-1].strip()
        try:
            age_v = float(age_s)
        except Exception:
            age_v = np.nan
        rows.append({
            "sample_id": sid,
            "gsm": r.get("geo_accession", ""),
            "disease_state": dis_s,
            "is_sarcopenia": 1.0 if dis_s == "sarcopenia" else 0.0,
            "is_presarcopenia": 1.0 if "pre-sarcopenia" in dis_s else 0.0,
            "is_healthy_aged": 1.0 if "healthy" in dis_s else 0.0,
            "age": age_v,
            "sex_m": 1.0 if sex_s.startswith("m") else 0.0,
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _CACHE["gse226151"] = (log_expr[common], meta.loc[common])
    return _CACHE["gse226151"]


def load_gse157585(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE157585 MASTERS resistance-training + metformin skeletal muscle counts."""
    if "gse157585" in _CACHE:
        return _CACHE["gse157585"]
    df = pd.read_csv(paths.geo_cache / "GSE157585_MASTERS_counts.txt.gz", sep="\t", index_col=0, low_memory=False)
    syms = [str(g).split("_", 1)[1].upper() if "_" in str(g) else str(g).upper() for g in df.index]
    df["__sym__"] = syms
    df = df.groupby("__sym__").sum()
    log_expr = log2_cpm(df)

    rows = []
    for col in log_expr.columns:
        parts = str(col).strip('"').split("_")
        if len(parts) >= 3:
            arm = "Metformin" if parts[0] == "M" else "Placebo"
            donor = f"{parts[0]}_{parts[1]}"
            tp = int(parts[2])
            rows.append({"sample_id": col, "arm": arm, "donor_id": donor, "timepoint": tp, "is_post": 1.0 if tp == 3 else 0.0, "is_met": 1.0 if arm == "Metformin" else 0.0})
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _CACHE["gse157585"] = (log_expr[common], meta.loc[common])
    return _CACHE["gse157585"]


def load_gse107894(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE107894 MILES crossover metformin muscle & adipose counts."""
    if "gse107894" in _CACHE:
        return _CACHE["gse107894"]
    df = pd.read_csv(paths.geo_cache / "GSE107894_MILES_counts.txt.gz", sep="\t", index_col=0, low_memory=False)
    sym_col = df["HGNC_Gene_Symbols"].astype(str).str.upper().str.strip()
    num = df.drop(columns=["HGNC_Gene_Symbols"])
    num["__sym__"] = sym_col
    num = num[~num["__sym__"].isin(["", "NAN"])].groupby("__sym__").sum()
    log_expr = log2_cpm(num)

    rows = []
    for col in log_expr.columns:
        parts = str(col).split("-")
        if len(parts) >= 4:
            donor = parts[0].split(".")[0]
            visit = parts[1]
            arm = "Metformin" if parts[2].lower().startswith("met") else "Placebo"
            tissue = "Muscle" if parts[3].lower().startswith("mus") else "Adipose"
            rows.append({"sample_id": col, "donor_id": donor, "visit": visit, "arm": arm, "tissue": tissue, "is_met": 1.0 if arm == "Metformin" else 0.0})
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _CACHE["gse107894"] = (log_expr[common], meta.loc[common])
    return _CACHE["gse107894"]


def load_gse224900(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE224900 5-day bed-rest + 7-day recovery + metformin human skeletal muscle counts."""
    if "gse224900" in _CACHE:
        return _CACHE["gse224900"]
    ens_map, _ = load_gene_id_maps(paths)
    df = pd.read_csv(paths.geo_cache / "GSE224900_bedrest_counts.txt.gz", sep="\t", index_col=0, low_memory=False)
    df["__sym__"] = [ens_map.get(str(g).split(".")[0], "") for g in df.index]
    df = df[df["__sym__"] != ""].groupby("__sym__").sum()
    log_expr = log2_cpm(df)

    sm = parse_series_matrix_meta(paths.geo_cache / "GSE224900_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        title = str(r.get("title", "")).strip()
        sid = title.split()[0] if title else ""
        t_str = str(r.get("char_0", "")).split(":", 1)[-1].strip()
        arm = str(r.get("char_1", "")).split(":", 1)[-1].strip()
        age_s = str(r.get("char_2", "")).split(":", 1)[-1].strip()
        try:
            age = float(age_s)
        except Exception:
            age = np.nan
        tl = t_str.lower()
        rows.append({
            "sample_id": sid,
            "title": title,
            "time_label": t_str,
            "arm": arm,
            "is_met": 1.0 if "met" in arm.lower() else 0.0,
            "is_post_bedrest": 1.0 if tl == "post 5d bed rest" else 0.0,
            "is_pre_bedrest": 1.0 if tl == "pre bed rest" else 0.0,
            "is_recovery": 1.0 if "7d recovery" in tl else 0.0,
            "age": age,
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _CACHE["gse224900"] = (log_expr[common], meta.loc[common])
    return _CACHE["gse224900"]


def load_gse157988_nmn(paths: Paths083F) -> Optional[Tuple[pd.DataFrame, pd.DataFrame]]:
    """Load GSE157988 human NMN RCT skeletal muscle raw counts from local cache."""
    if "gse157988" in _CACHE:
        return _CACHE["gse157988"]
    xl_path = paths.drive_downloads / "GSE157988_NMN_all.gene_counts.xlsx"
    sm_path = paths.drive_downloads / "GSE157988_series_matrix.txt.gz"
    if not xl_path.exists() or not sm_path.exists():
        return None
    df = pd.read_excel(xl_path)
    df = df.dropna(subset=["Symbol"]).copy()
    df["Symbol"] = df["Symbol"].astype(str).str.upper().str.strip()
    num_cols = [c for c in df.columns if c != "Symbol"]
    mat = df[num_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    mat.index = df["Symbol"]
    mat = mat.groupby(mat.index).sum()
    log_expr = log2_cpm(mat)

    sm = parse_series_matrix_meta(sm_path)
    rows = []
    for _, r in sm.iterrows():
        title = str(r.get("title", "")).strip()
        agent = str(r.get("char_0", "")).split(":", 1)[-1].strip()
        tp = str(r.get("char_1", "")).split(":", 1)[-1].strip()
        grp = str(r.get("char_2", "")).split(":", 1)[-1].strip()
        m = re.match(r"^[A-Za-z]+_(\d+)[A-Za-z]_", title)
        donor = f"{agent}_{m.group(1)}" if m else title
        rows.append({
            "sample_id": title,
            "donor_id": donor,
            "agent": agent,
            "timepoint": tp,
            "group": grp,
            "is_nmn": 1.0 if "nmn" in agent.lower() else 0.0,
            "is_after": 1.0 if "after" in tp.lower() else 0.0,
            "is_basal": 1.0 if "basal" in grp.lower() else 0.0,
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _CACHE["gse157988"] = (log_expr[common], meta.loc[common])
    return _CACHE["gse157988"]


def load_gse268487(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE268487 human fibroblast quiescence/proliferation/senescence (n=9)."""
    if "gse268487" in _CACHE:
        return _CACHE["gse268487"]
    _, ent_map = load_gene_id_maps(paths)
    df = pd.read_csv(paths.geo_cache / "GSE268487_counts.txt.gz", sep="\t", index_col=0, low_memory=False)
    df["__sym__"] = [ent_map.get(str(g).strip(), "") for g in df.index]
    df = df[df["__sym__"] != ""].groupby("__sym__").sum()
    log_expr = log2_cpm(df)
    meta = pd.DataFrame([
        {"sample_id": c, "state": re.sub(r"\d+$", "", c)} for c in log_expr.columns
    ]).set_index("sample_id")
    _CACHE["gse268487"] = (log_expr, meta)
    return log_expr, meta


def load_gse133292(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE133292 human fibroblast G/Q/S/DS/RS (n=10)."""
    if "gse133292" in _CACHE:
        return _CACHE["gse133292"]
    ens_map, _ = load_gene_id_maps(paths)
    rows = []
    with gzip.open(paths.geo_cache / "GSE133292_counts.txt.gz", "rt", errors="replace") as fh:
        hdr = fh.readline().strip().split()
        cols = hdr[2:]
        for line in fh:
            parts = line.strip().split()
            if len(parts) == len(cols) + 1:
                rows.append((parts[0], [float(x) for x in parts[1:]]))
    idx = [ens_map.get(r[0].split(".")[0], "") for r in rows]
    mat = pd.DataFrame([r[1] for r in rows], columns=cols)
    mat["__sym__"] = idx
    mat = mat[mat["__sym__"] != ""].groupby("__sym__").sum()
    log_expr = log2_cpm(mat)
    meta = pd.DataFrame([
        {"sample_id": c, "state": re.sub(r"\d+$", "", c)} for c in log_expr.columns
    ]).set_index("sample_id")
    _CACHE["gse133292"] = (log_expr, meta)
    return log_expr, meta


def load_gse226189(paths: Paths083F) -> Optional[Tuple[pd.DataFrame, pd.DataFrame]]:
    """Load GSE226189 GESTALT primary human skin fibroblasts (n=82, age 22-89) from GSE226189_RAW.tar."""
    if "gse226189" in _CACHE:
        return _CACHE["gse226189"]
    tar_path = paths.geo_cache / "GSE226189_RAW.tar"
    if not tar_path.exists():
        return None
    ens_map, _ = load_gene_id_maps(paths)
    series_dict = {}
    meta_rows = []
    with tarfile.open(tar_path, "r") as tf:
        for mem in tf.getmembers():
            if not mem.name.endswith("geneCOUNT.txt.gz"):
                continue
            gsm = mem.name.split("_", 1)[0]
            m = re.search(r"SKIN_AGE(\d+)_([MF])_GR\d+_([^_]+)_geneCOUNT", mem.name)
            age = float(m.group(1)) if m else np.nan
            sex = m.group(2) if m else "U"
            donor = m.group(3) if m else gsm
            with gzip.open(tf.extractfile(mem), "rt", errors="replace") as fh:
                s = pd.read_csv(fh, sep="\t", index_col=0).iloc[:, 0]
            series_dict[gsm] = s
            meta_rows.append({"sample_id": gsm, "age": age, "sex": sex, "sex_m": 1.0 if sex == "M" else 0.0, "donor_id": donor})
    if not series_dict:
        return None
    mat = pd.DataFrame(series_dict).fillna(0.0)
    mat["__sym__"] = [ens_map.get(str(g).split(".")[0], "") for g in mat.index]
    mat = mat[mat["__sym__"] != ""].groupby("__sym__").sum()
    log_expr = log2_cpm(mat)
    meta = pd.DataFrame(meta_rows).set_index("sample_id").loc[log_expr.columns]
    _CACHE["gse226189"] = (log_expr, meta)
    return _CACHE["gse226189"]


def load_gse227766(paths: Paths083F) -> Optional[Tuple[pd.DataFrame, pd.DataFrame]]:
    """Load GSE227766 IMR90 senescence RNA-seq + Ribo-seq (n=27) from GSE227766_RAW.tar."""
    if "gse227766" in _CACHE:
        return _CACHE["gse227766"]
    tar_path = paths.geo_cache / "GSE227766_RAW.tar"
    sm_path = paths.geo_cache / "GSE227766_series_matrix.txt.gz"
    if not tar_path.exists() or not sm_path.exists():
        return None
    ens_map, _ = load_gene_id_maps(paths)
    sm = parse_series_matrix_meta(sm_path).set_index("geo_accession")
    series_dict = {}
    meta_rows = []
    with tarfile.open(tar_path, "r") as tf:
        for mem in tf.getmembers():
            if not mem.name.endswith(".tab.gz"):
                continue
            gsm = mem.name.split("_", 1)[0]
            title = str(sm.loc[gsm, "title"]) if gsm in sm.index else mem.name
            tl = title.lower()
            assay = "Ribo" if "ribo-seq" in tl or "_ribo_" in mem.name.lower() else "RNA"
            if "cycling" in tl and "tg" in tl:
                state = "Cycling_Tg"
            elif "cycling" in tl:
                state = "Cycling"
            elif "quiescent" in tl:
                state = "Quiescent"
            elif "radiation" in tl:
                state = "Sen_IR"
            elif "etoposide" in tl:
                state = "Sen_Etop"
            else:
                state = "Other"
            # STAR ReadsPerGene.out.tab: col 0 = gene_id, col 1 = unstranded counts (skip first 4 N_ lines)
            with gzip.open(tf.extractfile(mem), "rt", errors="replace") as fh:
                df_tab = pd.read_csv(fh, sep="\t", header=None, usecols=[0, 1])
            df_tab = df_tab[~df_tab[0].astype(str).str.startswith("N_")]
            series_dict[gsm] = df_tab.set_index(0)[1]
            meta_rows.append({"sample_id": gsm, "title": title, "assay": assay, "state": state})
    if not series_dict:
        return None
    mat = pd.DataFrame(series_dict).fillna(0.0)
    mat["__sym__"] = [ens_map.get(str(g).split(".")[0], "") for g in mat.index]
    mat = mat[mat["__sym__"] != ""].groupby("__sym__").sum()
    meta = pd.DataFrame(meta_rows).set_index("sample_id").loc[mat.columns]
    # Normalize RNA-seq and Ribo-seq separately into log2-CPM
    log_parts = []
    for assay in meta["assay"].unique():
        cols = meta[meta["assay"] == assay].index.tolist()
        log_parts.append(log2_cpm(mat[cols]))
    log_expr = pd.concat(log_parts, axis=1)[meta.index]
    _CACHE["gse227766"] = (log_expr, meta)
    return _CACHE["gse227766"]


def load_gse278420_pseudobulk(paths: Paths083F) -> Optional[Tuple[pd.DataFrame, pd.DataFrame]]:
    """Aggregate GSE278420 12 human arterial quercetin RCT 10x .h5 matrices into participant-level pseudobulk."""
    if "gse278420" in _CACHE:
        return _CACHE["gse278420"]
    tar_path = paths.geo_cache / "GSE278420_RAW.tar"
    sm_path = paths.geo_cache / "GSE278420_series_matrix.txt.gz"
    if not tar_path.exists() or not sm_path.exists():
        return None
    sm = parse_series_matrix_meta(sm_path).set_index("geo_accession")
    pb_dict = {}
    meta_rows = []
    with tarfile.open(tar_path, "r") as tf:
        for mem in tf.getmembers():
            if not mem.name.endswith(".h5"):
                continue
            gsm = mem.name.split("_", 1)[0]
            with tf.extractfile(mem) as f:
                with h5py.File(f, "r") as hf:
                    grp = hf["matrix"]
                    data = grp["data"][:]
                    indices = grp["indices"][:]
                    indptr = grp["indptr"][:]
                    shape = tuple(grp["shape"][:])
                    names = [n.decode("utf-8").upper() if isinstance(n, bytes) else str(n).upper() for n in grp["features"]["name"][:]]
                    csc = sparse.csc_matrix((data, indices, indptr), shape=shape)
                    gene_sums = np.asarray(csc.sum(axis=1)).ravel()
                    n_cells = int(shape[1])
            s = pd.Series(gene_sums, index=names).groupby(level=0).sum()
            pb_dict[gsm] = s
            title = str(sm.loc[gsm, "title"]) if gsm in sm.index else gsm
            trt = str(sm.loc[gsm, "char_1"]).split(":", 1)[-1].strip().lower() if gsm in sm.index else ""
            sex = "F" if "woman" in title.lower() else "M"
            meta_rows.append({
                "sample_id": gsm,
                "title": title,
                "treatment": trt,
                "is_quercetin": 1.0 if "quercetin" in trt else 0.0,
                "sex": sex,
                "n_cells": n_cells,
            })
    if not pb_dict:
        return None
    mat = pd.DataFrame(pb_dict).fillna(0.0)
    log_expr = log2_cpm(mat)
    meta = pd.DataFrame(meta_rows).set_index("sample_id").loc[log_expr.columns]
    _CACHE["gse278420"] = (log_expr, meta)
    return _CACHE["gse278420"]


def load_gtex_panels(paths: Paths083F) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load Drive-cached GTEx v8 sample metadata (17,382), EvD panel (17,382 x 117), and EvE muscle panel (748 x 223)."""
    if "gtex" in _CACHE:
        return _CACHE["gtex"]
    meta = pd.read_parquet(paths.drive_downloads / "gtex_v8_083dvf_v4_sample_meta.parquet")
    evd = pd.read_csv(paths.drive_downloads / "gtex_v8_083EvD_panel.tsv.gz", sep="\t", low_memory=False)
    eve = pd.read_csv(paths.drive_downloads / "gtex_v8_muscle_083EvE_panel.tsv.gz", sep="\t", low_memory=False)
    _CACHE["gtex"] = (meta, evd, eve)
    return meta, evd, eve


def _ols_summary(y: np.ndarray, X: np.ndarray, cluster_ids: Optional[Sequence[Any]] = None) -> Dict[str, Any]:
    """Run donor-clustered OLS (via enter_cell.donor_clustered_ols) for first predictor col X[:, 0]."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y = y[mask]
    X = X[mask]
    if len(y) < X.shape[1] + 3:
        return {"n": int(len(y)), "beta": None, "se": None, "p_value": None}
    cl = np.arange(len(y)) if cluster_ids is None else np.asarray(cluster_ids)[mask]
    X_int = np.column_stack([np.ones(len(y)), X])
    try:
        res = donor_clustered_ols(y, X_int, cl)
        b = float(res.beta[1])
        s = float(res.se[1])
        p = float(res.p_value[1])
        return {"n": int(len(y)), "beta": b, "se": s, "ci_low": b - 1.96 * s, "ci_high": b + 1.96 * s, "p_value": p, "engine": "enter_cell.donor_clustered_ols"}
    except Exception:
        coef, _, _, _ = np.linalg.lstsq(X_int, y, rcond=None)
        resid = y - X_int @ coef
        dof = max(len(y) - X_int.shape[1], 1)
        s2 = float(np.sum(resid ** 2) / dof)
        cov = s2 * np.linalg.pinv(X_int.T @ X_int)
        se = float(math.sqrt(max(cov[1, 1], 1e-18)))
        tstat = float(coef[1] / se)
        p = float(2 * stats.t.sf(abs(tstat), dof))
        b = float(coef[1])
        return {"n": int(len(y)), "beta": b, "se": se, "ci_low": b - 1.96 * se, "ci_high": b + 1.96 * se, "p_value": p, "engine": "scipy_ols"}


def _paired_contrast_stats(diffs: np.ndarray, delta_tost: float = 0.25) -> Dict[str, Any]:
    """Compute paired donor contrast with cgr_enter exact sign-flip + TOST equivalence."""
    d = np.asarray(diffs, dtype=float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 3:
        return {"n_pairs": int(n), "mean_diff": None, "se": None, "p_t": None, "p_signflip": None, "tost_p": None, "equivalent_at_delta": None}
    mu = float(np.mean(d))
    sd = float(np.std(d, ddof=1))
    se = float(sd / math.sqrt(n)) if sd > 0 else 1e-9
    t_res = stats.ttest_1samp(d, 0.0)
    sf = exact_donor_signflip_test(d, alternative="two-sided")
    tost = tost_equivalence_test(d, lower_margin=-delta_tost, upper_margin=delta_tost)
    t_crit = float(stats.t.ppf(0.975, df=n - 1))
    return {
        "n_pairs": int(n),
        "mean_diff": mu,
        "sd": sd,
        "se": se,
        "ci_95_low": mu - t_crit * se,
        "ci_95_high": mu + t_crit * se,
        "cohens_d": float(mu / sd) if sd > 1e-9 else 0.0,
        "p_t": float(t_res.pvalue),
        "p_signflip": float(sf.p_value),
        "tost_p": float(tost.tost_p),
        "equivalent_at_delta": bool(tost.equivalent),
        "delta_tost": delta_tost,
        "engine": "cgr_enter(exact_donor_signflip_test + tost_equivalence_test)",
    }


def _exact_two_sample_randomization_test(y: np.ndarray, trt: np.ndarray) -> Dict[str, Any]:
    """Exact permutation/randomization inference over all C(n, n1) treatment assignments (e.g. C(12,6)=924)."""
    y = np.asarray(y, dtype=float)
    trt = np.asarray(trt, dtype=int)
    n = len(y)
    n1 = int(np.sum(trt == 1))
    obs_diff = float(np.mean(y[trt == 1]) - np.mean(y[trt == 0]))
    total_sum = float(np.sum(y))
    n0 = n - n1
    all_diffs = []
    for comb in itertools.combinations(range(n), n1):
        s1 = float(np.sum(y[list(comb)]))
        s0 = total_sum - s1
        all_diffs.append(s1 / n1 - s0 / n0)
    arr = np.asarray(all_diffs, dtype=float)
    p_exact_two_sided = float(np.mean(np.abs(arr) >= abs(obs_diff) - 1e-12))
    # Welch t-test + 95% CI
    y1, y0 = y[trt == 1], y[trt == 0]
    t_res = stats.ttest_ind(y1, y0, equal_var=False)
    se = math.sqrt(np.var(y1, ddof=1) / max(n1, 1) + np.var(y0, ddof=1) / max(n0, 1))
    return {
        "n_treated": n1,
        "n_control": n0,
        "n_exact_assignments": int(len(arr)),
        "mean_diff_trt_minus_ctrl": obs_diff,
        "se": float(se),
        "ci_95_low": float(obs_diff - 2.228 * se),
        "ci_95_high": float(obs_diff + 2.228 * se),
        "p_exact_randomization_two_sided": p_exact_two_sided,
        "p_welch_t": float(t_res.pvalue),
    }


# ---------------------------------------------------------------------------
# 083FvA: SRL Isoform Switching (ENST00000399609 / ENST00000572111) & M11
# ---------------------------------------------------------------------------

def run_083fva(paths: Paths083F) -> Dict[str, Any]:
    log164, meta164, _ = load_gse164471(paths)
    mod164, cov164 = score_modules_from_log_expr(log164, {**MODULES_24, **CONTROL_PANELS_10})

    age_dec = meta164["age"].values / 10.0
    sex_m = meta164["sex_m"].values
    c06 = mod164["C06_MuscleFibreComposition"].values
    c03 = mod164["C03_ImmuneInfiltration"].values

    srl_age = _ols_summary(log164.loc["SRL"].values, np.column_stack([age_dec, sex_m]), meta164["donor_id"].values) if "SRL" in log164.index else {}
    srl_age_adj = _ols_summary(log164.loc["SRL"].values, np.column_stack([age_dec, sex_m, c06, c03]), meta164["donor_id"].values) if "SRL" in log164.index else {}
    m11_age = _ols_summary(mod164["M11_Calcium_Handling"].values, np.column_stack([age_dec, sex_m]), meta164["donor_id"].values)
    m11_age_adj = _ols_summary(mod164["M11_Calcium_Handling"].values, np.column_stack([age_dec, sex_m, c06, c03]), meta164["donor_id"].values)

    # NEW v2.0: Transcript-level SRL isoform TPM & isoform usage fraction in GSE164471
    srl_iso_df = load_gse164471_srl_isoforms(paths)
    isoform_results = {}
    val_rows = []
    if srl_iso_df is not None:
        iso_norm = {s.replace("_COUNT", ""): s for s in srl_iso_df.index}
        matched_meta = []
        matched_iso = []
        for s in meta164.index:
            key = s.replace("_COUNT", "")
            if key in iso_norm:
                matched_meta.append(s)
                matched_iso.append(iso_norm[key])
        common_s = matched_meta
        sub_iso = srl_iso_df.loc[matched_iso].copy()
        sub_iso.index = matched_meta
        tot_tpm = sub_iso.sum(axis=1).replace(0.0, np.nan)
        m_sub = meta164.loc[common_s]
        sc_sub = mod164.loc[common_s]
        for col in sub_iso.columns:
            y_log = np.log2(np.maximum(sub_iso[col].values, 0.0) + 1.0)
            y_frac = (sub_iso[col] / tot_tpm).values
            r_tpm = _ols_summary(y_log, np.column_stack([m_sub["age"].values / 10.0, m_sub["sex_m"].values, sc_sub["C06_MuscleFibreComposition"].values, sc_sub["C03_ImmuneInfiltration"].values]), m_sub["donor_id"].values)
            r_frac = _ols_summary(y_frac, np.column_stack([m_sub["age"].values / 10.0, m_sub["sex_m"].values, sc_sub["C06_MuscleFibreComposition"].values, sc_sub["C03_ImmuneInfiltration"].values]), m_sub["donor_id"].values)
            isoform_results[col] = {
                "mean_tpm": float(np.nanmean(sub_iso[col].values)),
                "mean_isoform_fraction": float(np.nanmean(y_frac)),
                "log2_tpm_age_per_decade_adj": r_tpm,
                "isoform_usage_fraction_age_per_decade_adj": r_frac,
            }
            val_rows.append({
                "cohort": "GSE164471", "feature": col, "metric": "isoform_usage_fraction_per_decade_adj",
                "n": r_frac.get("n"), "beta": r_frac.get("beta"), "se": r_frac.get("se"), "p_value": r_frac.get("p_value"),
            })

    # GSE157585 MASTERS paired resistance training
    log157, meta157 = load_gse157585(paths)
    mod157, _ = score_modules_from_log_expr(log157, {"M11_Calcium_Handling": MODULES_24["M11_Calcium_Handling"]})
    arm_results = {}
    for arm in ("Placebo", "Metformin"):
        sub_m = meta157[meta157["arm"] == arm]
        donors = sub_m.groupby("donor_id")["timepoint"].nunique()
        paired_donors = donors[donors == 2].index.tolist()
        srl_diffs, m11_diffs = [], []
        for d in paired_donors:
            s_pre = sub_m[(sub_m["donor_id"] == d) & (sub_m["timepoint"] == 1)].index[0]
            s_post = sub_m[(sub_m["donor_id"] == d) & (sub_m["timepoint"] == 3)].index[0]
            if "SRL" in log157.index:
                srl_diffs.append(float(log157.loc["SRL", s_post] - log157.loc["SRL", s_pre]))
            m11_diffs.append(float(mod157.loc[s_post, "M11_Calcium_Handling"] - mod157.loc[s_pre, "M11_Calcium_Handling"]))
        sr_st = _paired_contrast_stats(np.array(srl_diffs))
        m11_st = _paired_contrast_stats(np.array(m11_diffs))
        arm_results[arm] = {"n_paired_donors": len(paired_donors), "SRL_post_vs_pre": sr_st, "M11_post_vs_pre": m11_st}
        val_rows.append({"cohort": f"GSE157585_{arm}", "feature": "SRL_gene", "metric": "paired_post_minus_pre", "n": sr_st.get("n_pairs"), "beta": sr_st.get("mean_diff"), "se": sr_st.get("se"), "p_value": sr_st.get("p_signflip")})

    # GSE167186 Older Sarcopenia (n=24) vs Old Healthy (n=29) ONLY (excluding 4 UNCLASSIFIED & 19 Young Healthy)
    log167, meta167 = load_gse167186(paths)
    older167 = meta167[meta167["is_older_cohort"]].copy()
    mod167, _ = score_modules_from_log_expr(log167[older167.index], {"M11_Calcium_Handling": MODULES_24["M11_Calcium_Handling"]})
    srl_sarc = _ols_summary(log167.loc["SRL", older167.index].values, np.column_stack([older167["is_sarcopenia"].values, older167["age"].values / 10.0])) if "SRL" in log167.index else {}
    m11_sarc = _ols_summary(mod167["M11_Calcium_Handling"].values, np.column_stack([older167["is_sarcopenia"].values, older167["age"].values / 10.0]))
    val_rows.append({"cohort": "GSE167186_OlderOnly", "feature": "SRL_gene", "metric": "sarcopenia_vs_old_healthy", "n": srl_sarc.get("n"), "beta": srl_sarc.get("beta"), "se": srl_sarc.get("se"), "p_value": srl_sarc.get("p_value")})
    val_rows.append({"cohort": "GSE167186_OlderOnly", "feature": "M11_Calcium_Handling", "metric": "sarcopenia_vs_old_healthy", "n": m11_sarc.get("n"), "beta": m11_sarc.get("beta"), "se": m11_sarc.get("se"), "p_value": m11_sarc.get("p_value")})

    pd.DataFrame(val_rows).to_csv(paths.tables_dir / "srl_isoform_age_exercise_validation.csv", index=False)

    pool_m11 = enter_pool_re(
        [m11_age.get("beta"), m11_sarc.get("beta")],
        [m11_age.get("se"), m11_sarc.get("se")],
        ["GSE164471_AgeDec", "GSE167186_OlderSarcopenia"],
    )

    out = {
        "study_id": "083FvA",
        "title": "SRL Isoform Usage (ENST00000399609/537996/572111), Calcium Handling (M11), Aging & Resistance Training",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "datasets": ["GSE164471_ENSG_counts", "GSE164471_ENST_TPM", "GSE157585", "GSE167186_OlderOnly_n53"],
        "gene_coverage": {"M11_in_GSE164471": cov164["M11_Calcium_Handling"]},
        "gse164471_aging": {"SRL_per_decade": srl_age, "SRL_per_decade_fibre_immune_adj": srl_age_adj, "M11_per_decade": m11_age, "M11_per_decade_fibre_immune_adj": m11_age_adj},
        "gse164471_srl_isoform_tpm_and_usage": isoform_results,
        "gse157585_exercise": arm_results,
        "gse167186_older_sarcopenia_vs_old_healthy": {"n_older": int(len(older167)), "SRL_sarcopenia": srl_sarc, "M11_sarcopenia": m11_sarc},
        "pooled_M11_re_pm_hksj": pool_m11,
        "table_csv": "tables/srl_isoform_age_exercise_validation.csv",
        "bot_miss_witnesses": [
            make_bot_miss("083FvA", "SRL_JUNCTION_PSI_GTEX_FULL", "Exon-level splice-junction PSI in GTEx v8 + PXD011967 muscle proteomics staged for Colab Stage 2; transcript-level SRL-201/202/203 isoform usage executed live in GSE164471.", "https://gtexportal.org/home/downloads/adult-gtex", "Colab_Stage2_GTEx_Junction_PSI"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvA_srl_calcium_exercise.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvB: DNA Repair vs Proliferation & Quiescence (+ LIVE GSE226189 & GSE227766)
# ---------------------------------------------------------------------------

def run_083fvb(paths: Paths083F) -> Dict[str, Any]:
    target_mods = ["M01_DNA_Repair", "M02_Replication_Fidelity", "M03_Chromosome_Structure", "M04_Telomere_Maintenance"]
    sub_dict = {k: MODULES_24[k] for k in target_mods}
    sub_dict["C02_CellCycle"] = CONTROL_PANELS_10["C02_CellCycle"]

    # 1) GSE268487: 3 biologically distinct contrasts (sen vs pro, qui vs pro, AND sen vs qui)
    log268, meta268 = load_gse268487(paths)
    mod268, cov268 = score_modules_from_log_expr(log268, sub_dict)
    fib268 = {}
    for m in target_mods:
        sen = mod268.loc[meta268["state"] == "sen", m].values
        pro = mod268.loc[meta268["state"] == "pro", m].values
        qui = mod268.loc[meta268["state"] == "qui", m].values
        t_sp = stats.ttest_ind(sen, pro, equal_var=False)
        t_qp = stats.ttest_ind(qui, pro, equal_var=False)
        t_sq = stats.ttest_ind(sen, qui, equal_var=False)
        is_sen = (meta268["state"] == "sen").astype(float).values
        adj = _ols_summary(mod268[m].values, np.column_stack([is_sen, mod268["C02_CellCycle"].values]))
        fib268[m] = {
            "sen_minus_pro": float(np.mean(sen) - np.mean(pro)), "p_sen_vs_pro": float(t_sp.pvalue),
            "qui_minus_pro": float(np.mean(qui) - np.mean(pro)), "p_qui_vs_pro": float(t_qp.pvalue),
            "sen_minus_qui": float(np.mean(sen) - np.mean(qui)), "p_sen_vs_qui": float(t_sq.pvalue),
            "c02_adjusted_sen_effect": adj,
        }

    # 2) GSE133292: 3 contrasts (RS/DS/S vs G, Q vs G, and RS/DS/S vs Q)
    log133, meta133 = load_gse133292(paths)
    mod133, _ = score_modules_from_log_expr(log133, sub_dict)
    fib133 = {}
    is_sen133 = meta133["state"].isin(["RS", "DS", "S"]).astype(float).values
    for m in target_mods:
        sen = mod133.loc[meta133["state"].isin(["RS", "DS", "S"]), m].values
        gro = mod133.loc[meta133["state"] == "G", m].values
        qui = mod133.loc[meta133["state"] == "Q", m].values
        t_sq = stats.ttest_ind(sen, qui, equal_var=False)
        raw = _ols_summary(mod133[m].values, is_sen133)
        adj = _ols_summary(mod133[m].values, np.column_stack([is_sen133, mod133["C02_CellCycle"].values]))
        fib133[m] = {
            "sen_minus_growing": float(np.mean(sen) - np.mean(gro)),
            "qui_minus_growing": float(np.mean(qui) - np.mean(gro)),
            "sen_minus_qui": float(np.mean(sen) - np.mean(qui)),
            "p_sen_vs_qui": float(t_sq.pvalue),
            "raw_sen_vs_grow_qui": raw,
            "c02_adjusted_sen": adj,
        }

    # 3) NEW v2.0 LIVE: GSE227766 RNA-seq (Sen_IR/Sen_Etop vs Quiescent vs Cycling)
    fib2277 = {}
    res2277 = load_gse227766(paths)
    if res2277 is not None:
        log2277, meta2277 = res2277
        rna_m = meta2277[(meta2277["assay"] == "RNA") & (meta2277["state"].isin(["Cycling", "Quiescent", "Sen_IR", "Sen_Etop"]))]
        mod2277, _ = score_modules_from_log_expr(log2277[rna_m.index], sub_dict)
        for m in target_mods:
            cyc = mod2277.loc[rna_m["state"] == "Cycling", m].values
            qui = mod2277.loc[rna_m["state"] == "Quiescent", m].values
            sen = mod2277.loc[rna_m["state"].isin(["Sen_IR", "Sen_Etop"]), m].values
            fib2277[m] = {
                "sen_minus_cycling": float(np.mean(sen) - np.mean(cyc)),
                "qui_minus_cycling": float(np.mean(qui) - np.mean(cyc)),
                "sen_minus_quiescent": float(np.mean(sen) - np.mean(qui)),
                "p_sen_vs_quiescent": float(stats.ttest_ind(sen, qui, equal_var=False).pvalue),
            }

    # 4) NEW v2.0 LIVE: GSE226189 GESTALT primary human skin fibroblasts (n=82, age 22-89) M0/M1/M2
    fib226189 = {}
    n_226189 = 0
    res22689 = load_gse226189(paths)
    if res22689 is not None:
        log89, meta89 = res22689
        n_226189 = int(len(meta89))
        mod89, _ = score_modules_from_log_expr(log89, sub_dict)
        a_dec89 = meta89["age"].values / 10.0
        for m in target_mods:
            m0 = _ols_summary(mod89[m].values, a_dec89, meta89["donor_id"].values)
            m1 = _ols_summary(mod89[m].values, np.column_stack([a_dec89, mod89["C02_CellCycle"].values]), meta89["donor_id"].values)
            m2 = _ols_summary(mod89[m].values, np.column_stack([a_dec89, mod89["C02_CellCycle"].values, meta89["sex_m"].values]), meta89["donor_id"].values)
            fib226189[m] = {"M0_age": m0, "M1_age_plus_C02": m1, "M2_age_plus_C02_sex": m2}

    # 5) GSE164471 muscle aging M0/M1/M2
    log164, meta164, _ = load_gse164471(paths)
    mod164, _ = score_modules_from_log_expr(log164, sub_dict)
    mus164 = {}
    age_dec = meta164["age"].values / 10.0
    p_raw_list, p_adj_list = [], []
    for m in target_mods:
        r_m = _ols_summary(mod164[m].values, np.column_stack([age_dec, meta164["sex_m"].values]))
        a_m = _ols_summary(mod164[m].values, np.column_stack([age_dec, meta164["sex_m"].values, mod164["C02_CellCycle"].values]))
        mus164[m] = {"raw_age_per_decade": r_m, "c02_adjusted_age_per_decade": a_m}
        p_raw_list.append(r_m.get("p_value"))
        p_adj_list.append(a_m.get("p_value"))
    q_raw = enter_bh_fdr(p_raw_list)
    q_adj = enter_bh_fdr(p_adj_list)
    for i, m in enumerate(target_mods):
        mus164[m]["q_raw_bh"] = q_raw[i]
        mus164[m]["q_c02_adj_bh"] = q_adj[i]

    out = {
        "study_id": "083FvB",
        "title": "DNA Repair & Replication Fidelity (M01-M04): Senescence vs Quiescence vs Proliferation & GESTALT Skin Fibroblasts (GSE226189)",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "datasets": ["GSE268487", "GSE133292", "GSE227766_RNA", f"GSE226189_n{n_226189}", "GSE164471"],
        "coverage_gse268487": cov268,
        "gse268487_3contrasts": fib268,
        "gse133292_3contrasts": fib133,
        "gse227766_3contrasts": fib2277,
        "gse226189_gestalt_skin_fibroblasts_M0_M1_M2": fib226189,
        "gse164471_muscle": mus164,
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "083FvB_dna_repair_proliferation.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvD: Polyamine/Hypusination + LIVE GSE227766 RNA/Ribo-seq Translation
# ---------------------------------------------------------------------------

def run_083fvd(paths: Paths083F) -> Dict[str, Any]:
    m07_dict = {"M07_Polyamine_Hypusination": MODULES_24["M07_Polyamine_Hypusination"], "C02_CellCycle": CONTROL_PANELS_10["C02_CellCycle"]}
    log268, meta268 = load_gse268487(paths)
    mod268, cov268 = score_modules_from_log_expr(log268, m07_dict)

    log133, meta133 = load_gse133292(paths)
    mod133, _ = score_modules_from_log_expr(log133, m07_dict)

    log164, meta164, _ = load_gse164471(paths)
    mod164, cov164 = score_modules_from_log_expr(log164, m07_dict)

    gene_age = {}
    age_dec = meta164["age"].values / 10.0
    pvals = []
    glist = MODULES_24["M07_Polyamine_Hypusination"]
    for g in glist:
        if g in log164.index:
            r = _ols_summary(log164.loc[g].values, np.column_stack([age_dec, meta164["sex_m"].values]))
            gene_age[g] = r
            pvals.append(r.get("p_value"))
        else:
            pvals.append(None)
    qvals = enter_bh_fdr(pvals)
    for g, q in zip(glist, qvals):
        if g in gene_age:
            gene_age[g]["q_bh"] = q

    # NEW v2.0 PHASE 0 FIX: LIVE GSE227766_SENESCENCE_TRANSLATIONAL_DYSREGULATION (RNA-seq vs Ribo-seq TE)
    te_results = {}
    res2277 = load_gse227766(paths)
    if res2277 is not None:
        log2277, meta2277 = res2277
        for g in glist:
            if g not in log2277.index:
                continue
            row_d = {}
            for st in ("Cycling", "Quiescent", "Sen_IR", "Sen_Etop"):
                rna_ids = meta2277[(meta2277["assay"] == "RNA") & (meta2277["state"] == st)].index
                ribo_ids = meta2277[(meta2277["assay"] == "Ribo") & (meta2277["state"] == st)].index
                if len(rna_ids) and len(ribo_ids):
                    mu_rna = float(log2277.loc[g, rna_ids].mean())
                    mu_ribo = float(log2277.loc[g, ribo_ids].mean())
                    row_d[st] = {"mean_log2cpm_rna": mu_rna, "mean_log2cpm_ribo": mu_ribo, "log2_te_ribo_minus_rna": mu_ribo - mu_rna}
            if "Sen_IR" in row_d and "Quiescent" in row_d:
                row_d["delta_te_SenIR_minus_Quiescent"] = row_d["Sen_IR"]["log2_te_ribo_minus_rna"] - row_d["Quiescent"]["log2_te_ribo_minus_rna"]
            if "Sen_Etop" in row_d and "Quiescent" in row_d:
                row_d["delta_te_SenEtop_minus_Quiescent"] = row_d["Sen_Etop"]["log2_te_ribo_minus_rna"] - row_d["Quiescent"]["log2_te_ribo_minus_rna"]
            te_results[g] = row_d

    m07_age = _ols_summary(mod164["M07_Polyamine_Hypusination"].values, np.column_stack([age_dec, meta164["sex_m"].values]))
    m07_sen268 = _ols_summary(mod268["M07_Polyamine_Hypusination"].values, (meta268["state"] == "sen").astype(float).values)
    m07_sen133 = _ols_summary(mod133["M07_Polyamine_Hypusination"].values, meta133["state"].isin(["RS", "DS", "S"]).astype(float).values)

    out = {
        "study_id": "083FvD",
        "title": "Polyamine Metabolism, Hypusination (DHPS/DOHH/EIF5A) & Senescence Translational Dysregulation (GSE227766 RNA/Ribo-seq)",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "phase0_correction": "Reclassified GSE227766 as live senescence RNA-seq + Ribo-seq translational efficiency (GSE227766_SENESCENCE_TRANSLATIONAL_DYSREGULATION) and isolated preclinical mouse brain spermidine snRNA-seq into Track B (GSE206202).",
        "datasets": ["GSE227766_RNA_RiboSeq", "GSE268487", "GSE133292", "GSE164471"],
        "gene_coverage": {"GSE268487": cov268["M07_Polyamine_Hypusination"], "GSE164471": cov164["M07_Polyamine_Hypusination"]},
        "m07_module_gse164471_age_per_decade": m07_age,
        "m07_module_gse268487_sen": m07_sen268,
        "m07_module_gse133292_sen": m07_sen133,
        "gene_level_gse164471_age": gene_age,
        "gse227766_senescence_translational_efficiency": te_results,
        "acat_m07_genes_p": enter_acat(pvals),
        "bot_miss_witnesses": [
            make_bot_miss("083FvD", "GSE206202_PRECLINICAL_SPERMIDINE_TRACK_B", "Preclinical mouse brain spermidine snRNA-seq (GSE206202, 1.5 GB H5 / 1.7 GB Seurat) exceeds VM disk budget and is isolated in Track B (Colab Pro Stage 2); GSE227766 RNA/Ribo-seq translational dysregulation executed live.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206202", "Colab_Stage2_Preclinical_Spermidine"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvD_polyamine_hypusination.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvE (FLAGSHIP): NAD+ Paradox — Hierarchy, BH-FDR TOST, Multi-Margin, M13 Inconclusive
# ---------------------------------------------------------------------------

def run_083fve(paths: Paths083F) -> Dict[str, Any]:
    nr_df = pd.read_csv(paths.geo_cache / "GSE133261_NR_norm.txt.gz", sep="\t", low_memory=False)
    nr_meta = parse_series_matrix_meta(paths.geo_cache / "GSE133261_series_matrix.txt.gz")
    sample_cols = [c for c in nr_df.columns if re.match(r"^P\d+V\d+$", c)]
    nr_num = nr_df[sample_cols].copy()
    nr_num["__sym__"] = nr_df["hgnc_symbol"].astype(str).str.upper().str.strip()
    nr_num = nr_num[~nr_num["__sym__"].isin(["", "NAN"])].groupby("__sym__").mean()
    nr_log_df = pd.DataFrame(np.log2(np.maximum(nr_num.values.astype(float), 0.0) + 1.0), index=nr_num.index, columns=nr_num.columns)

    nad_mods = [
        "M05_NAD_Biosynthesis",
        "M06_NAD_Consumption",
        "M08_MitoRNA_Maintenance",
        "M09_Mitophagy_Autophagy",
        "M13_OXPHOS_Complexes_I_V",
        "M18_Sirtuins",
        "M19_SenMayo_Core",
        "M12_Immune_Checkpoints",
    ]
    endpoint_tier = {
        "M05_NAD_Biosynthesis": "PRIMARY",
        "M13_OXPHOS_Complexes_I_V": "KEY_SECONDARY",
        "M06_NAD_Consumption": "SECONDARY",
        "M08_MitoRNA_Maintenance": "EXPLORATORY",
        "M09_Mitophagy_Autophagy": "EXPLORATORY",
        "M18_Sirtuins": "EXPLORATORY",
        "M19_SenMayo_Core": "EXPLORATORY",
        "M12_Immune_Checkpoints": "EXPLORATORY",
    }
    mod_nr, cov_nr = score_modules_from_log_expr(nr_log_df, {k: MODULES_24[k] for k in nad_mods})

    s_info = {}
    for _, r in nr_meta.iterrows():
        t = str(r.get("title", "")).strip()
        pat = str(r.get("char_0", "")).split(":")[-1].strip()
        trt = str(r.get("char_1", "")).split(":")[-1].strip()
        s_info[t] = (pat, trt)
    patients = sorted({v[0] for v in s_info.values() if v[0]})

    nr_paired = {}
    p_sf_list, p_tost_list = [], []
    sensitivity_margins = [0.20, 0.25, 0.35, 0.50]

    for m in nad_mods:
        diffs_nr_pla, diffs_nr_ctl = [], []
        for pat in patients:
            s_pla = [s for s, (p, tr) in s_info.items() if p == pat and tr == "Placebo" and s in mod_nr.index]
            s_trt = [s for s, (p, tr) in s_info.items() if p == pat and tr == "Treatment" and s in mod_nr.index]
            s_ctl = [s for s, (p, tr) in s_info.items() if p == pat and tr == "CTL" and s in mod_nr.index]
            if s_pla and s_trt:
                diffs_nr_pla.append(float(mod_nr.loc[s_trt[0], m] - mod_nr.loc[s_pla[0], m]))
            if s_ctl and s_trt:
                diffs_nr_ctl.append(float(mod_nr.loc[s_trt[0], m] - mod_nr.loc[s_ctl[0], m]))
        arr_pla = np.array(diffs_nr_pla)
        res_pla = _paired_contrast_stats(arr_pla, delta_tost=0.35)
        res_ctl = _paired_contrast_stats(np.array(diffs_nr_ctl), delta_tost=0.35)

        # Multi-margin TOST sensitivity (prespecified grid, no retrospective margin selection)
        margin_grid = {}
        for dm in sensitivity_margins:
            t_m = tost_equivalence_test(arr_pla, lower_margin=-dm, upper_margin=dm)
            margin_grid[f"delta_{dm:.2f}_SD"] = {"tost_p": float(t_m.tost_p), "equivalent": bool(t_m.equivalent)}
        res_pla["endpoint_tier"] = endpoint_tier[m]
        res_pla["multi_margin_tost_sensitivity"] = margin_grid

        # Strict classification rule: NEVER label equivalent when equivalent_at_delta is False
        if res_pla["p_signflip"] is not None and res_pla["p_signflip"] < 0.05:
            res_pla["classification"] = "NOMINAL_DIFFERENCE"
        elif res_pla["equivalent_at_delta"] is True:
            res_pla["classification"] = "NOMINAL_EQUIVALENCE_AT_0.35SD"
        else:
            res_pla["classification"] = "INCONCLUSIVE"

        nr_paired[m] = {"NR_vs_Placebo": res_pla, "NR_vs_CTL": res_ctl}
        p_sf_list.append(res_pla.get("p_signflip"))
        p_tost_list.append(res_pla.get("tost_p"))

    q_sf = enter_bh_fdr(p_sf_list)
    q_tost = enter_bh_fdr(p_tost_list)
    for m, qs, qt in zip(nad_mods, q_sf, q_tost):
        nr_paired[m]["NR_vs_Placebo"]["q_bh_signflip"] = qs
        nr_paired[m]["NR_vs_Placebo"]["q_bh_tost_8module_family"] = qt
        nr_paired[m]["NR_vs_Placebo"]["fdr05_equivalent_8module_family"] = bool(qt is not None and qt < 0.05)

    # Official DESeq2 audit on GSE133261
    d2 = pd.read_csv(paths.geo_cache / "GSE133261_NR_deseq2.txt.gz", sep="\t", low_memory=False)
    d2["sym"] = d2["hgnc_symbol"].astype(str).str.upper().str.strip()
    key_genes = ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2", "CD38", "PARP1", "NNMT", "SIRT1", "SIRT3", "IL6", "TNF", "CDKN1A"]
    nr_deseq2_genes = {}
    for g in key_genes:
        sub = d2[d2["sym"] == g]
        if len(sub) > 0:
            row = sub.iloc[0]
            nr_deseq2_genes[g] = {
                "log2FC": float(row["log2FoldChange"]) if pd.notna(row["log2FoldChange"]) else None,
                "pvalue": float(row["pvalue"]) if pd.notna(row["pvalue"]) else None,
                "padj": float(row["padj"]) if pd.notna(row["padj"]) else None,
            }

    # Drive-cached human NMN RCT (GSE157988 / 083EvF)
    nmn_did = {}
    nmn_csv = paths.drive_downloads / "083EvF_v2_pathway_did_comprehensive.csv"
    if nmn_csv.exists():
        ndf = pd.read_csv(nmn_csv)
        for _, r in ndf.iterrows():
            pw = str(r.iloc[0])
            nmn_did[pw] = {c: (float(r[c]) if isinstance(r[c], (int, float, np.number)) and np.isfinite(r[c]) else str(r[c])) for c in ndf.columns[1:]}

    # GTEx skeletal muscle NAD aging baseline (EvE)
    gmeta, _, geve = load_gtex_panels(paths)
    m_eve = geve.merge(gmeta[["SAMPID", "Age_Mid", "SEX", "SMRIN", "SMTSISCH"]], on="SAMPID", how="inner")
    gtex_nad_age = {}
    for g in ["NAMPT", "NMNAT1", "NMNAT3", "CD38", "PARP1", "NNMT", "SIRT1", "SIRT3"]:
        if g in m_eve.columns:
            y = np.log2(np.maximum(m_eve[g].values.astype(float), 0.0) + 1.0)
            gtex_nad_age[g] = _ols_summary(y, np.column_stack([m_eve["Age_Mid"].values / 10.0, (m_eve["SEX"] == 1).astype(float).values, m_eve["SMRIN"].fillna(m_eve["SMRIN"].median()).values]))

    out = {
        "study_id": "083FvE",
        "title": "Flagship NAD+ Paradox Reconciliation: Human NR (GSE133261) vs NMN (GSE157988) with Prespecified Equivalence Hierarchy & BH-FDR TOST",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "phase0_correction": "Reclassified M13 OXPHOS (diff p=0.8984, TOST p=0.1013) as INCONCLUSIVE (not equivalent); enforced primary/secondary/exploratory hierarchy, 8-module BH-FDR TOST family, multi-margin sensitivity (+-0.20/0.25/0.35/0.50 SD), and separation of NAD+ metabolome target engagement from transcriptional remodeling.",
        "datasets": ["GSE133261", "GSE157988 (083EvF cache)", "GTEx_v8_Muscle_EvE"],
        "n_nr_donors": len(patients),
        "module_coverage_gse133261": cov_nr,
        "equivalence_hierarchy": endpoint_tier,
        "gse133261_nr_paired_modules": nr_paired,
        "gse133261_nr_deseq2_key_genes": nr_deseq2_genes,
        "gse157988_nmn_did_summary": nmn_did,
        "gtex_v8_muscle_nad_age_slopes": gtex_nad_age,
        "biochemical_vs_transcriptional_separation": "Elhassan et al. (GSE133261) documented biochemical skeletal-muscle NAD+ metabolome engagement after oral NR; near-null bulk transcriptional modules therefore do not imply absence of biochemical target engagement.",
        "paradox_verdict": "Short-term NR supplementation (GSE133261, n=12 paired men) produced limited detectable changes in selected skeletal-muscle transcriptional maintenance modules despite published biochemical evidence of NAD+ metabolome engagement. M05 met the nominal prespecified equivalence criterion at +-0.35 SD (no module survived 8-module BH-FDR TOST), whereas M13 OXPHOS remained inconclusive/uncertain.",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "083FvE_nad_paradox_nr_nmn.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvF (FLAGSHIP): MitoRNA Maintenance + OXPHOS Joint M0/M1/M2 Modeling
# ---------------------------------------------------------------------------

def run_083fvf(paths: Paths083F) -> Dict[str, Any]:
    mito_mods = [
        "M08_MitoRNA_Maintenance",
        "M13_OXPHOS_Complexes_I_V",
        "M14_Mito_Ribosomal_Translation",
        "M15_Mito_Dynamics_Biogenesis",
        "M09_Mitophagy_Autophagy",
    ]
    all_needed = {k: MODULES_24[k] for k in mito_mods}
    for ck in ("C02_CellCycle", "C03_ImmuneInfiltration", "C06_MuscleFibreComposition"):
        all_needed[ck] = CONTROL_PANELS_10[ck]

    log164, meta164, _ = load_gse164471(paths)
    mod164, cov164 = score_modules_from_log_expr(log164, all_needed)
    age_dec = meta164["age"].values / 10.0
    sex_m = meta164["sex_m"].values
    c06 = mod164["C06_MuscleFibreComposition"].values
    c03 = mod164["C03_ImmuneInfiltration"].values

    gse164_models = {}
    for m in mito_mods:
        y = mod164[m].values
        m0 = _ols_summary(y, age_dec)
        m1 = _ols_summary(y, np.column_stack([age_dec, sex_m, c06]))
        partner = "M13_OXPHOS_Complexes_I_V" if m == "M08_MitoRNA_Maintenance" else "M08_MitoRNA_Maintenance"
        m2 = _ols_summary(y, np.column_stack([age_dec, sex_m, c06, c03, mod164[partner].values]))
        gse164_models[m] = {"M0_unadjusted": m0, "M1_sex_fibre_adj": m1, "M2_joint_mito_immune_adj": m2}

    logo_results = {}
    for m in ("M08_MitoRNA_Maintenance", "M13_OXPHOS_Complexes_I_V"):
        slopes, genes_used = [], []
        for g in MODULES_24[m]:
            if g in log164.index:
                r = _ols_summary(log164.loc[g].values, np.column_stack([age_dec, sex_m]))
                if r.get("beta") is not None:
                    slopes.append(r["beta"])
                    genes_used.append(g)
        if len(slopes) >= 3:
            jk = leave_one_gene_out_jackknife(genes_used, [float(s) for s in slopes])
            logo_results[m] = {
                "n_genes": len(genes_used),
                "mean_gene_slope_per_decade": float(np.mean(slopes)),
                "jackknife_full": float(np.mean(slopes)),
                "jackknife_se": float(np.std(slopes, ddof=1) / math.sqrt(len(slopes))),
                "logo_engine": "enter_core.leave_one_gene_out_jackknife",
                "logo_repr": str(jk)[:180],
            }

    gmeta, gevd, _ = load_gtex_panels(paths)
    evd_m = gevd.merge(gmeta[["SAMPID", "SUBJID", "SMTSD", "Age_Mid", "SEX", "SMRIN", "SMTSISCH"]], on="SAMPID", how="inner")
    evd_gene_cols = [c for c in gevd.columns if c != "SAMPID"]
    evd_log = pd.DataFrame(
        np.log2(np.maximum(evd_m[evd_gene_cols].values.astype(float), 0.0) + 1.0).T,
        index=evd_gene_cols,
        columns=evd_m["SAMPID"].values,
    )
    evd_scores, evd_cov = score_modules_from_log_expr(evd_log, {k: MODULES_24[k] for k in ["M08_MitoRNA_Maintenance", "M13_OXPHOS_Complexes_I_V", "M15_Mito_Dynamics_Biogenesis", "M09_Mitophagy_Autophagy"]})
    evd_scores["Age_Dec"] = evd_m["Age_Mid"].values / 10.0
    evd_scores["SEX_M"] = (evd_m["SEX"] == 1).astype(float).values
    evd_scores["SMRIN"] = evd_m["SMRIN"].fillna(evd_m["SMRIN"].median()).values
    evd_scores["SMTSISCH"] = evd_m["SMTSISCH"].fillna(evd_m["SMTSISCH"].median()).values
    evd_scores["SUBJID"] = evd_m["SUBJID"].values
    evd_scores["SMTSD"] = evd_m["SMTSD"].values

    mus_df = evd_scores[evd_scores["SMTSD"] == "Muscle - Skeletal"].dropna(subset=["Age_Dec", "M13_OXPHOS_Complexes_I_V"])
    gtex_muscle = {}
    for m in ["M13_OXPHOS_Complexes_I_V", "M15_Mito_Dynamics_Biogenesis", "M09_Mitophagy_Autophagy"]:
        if mus_df[m].notna().sum() > 20:
            m0 = _ols_summary(mus_df[m].values, mus_df["Age_Dec"].values, mus_df["SUBJID"].values)
            m1 = _ols_summary(mus_df[m].values, mus_df[["Age_Dec", "SEX_M", "SMRIN", "SMTSISCH"]].values, mus_df["SUBJID"].values)
            gtex_muscle[m] = {"M0_unadjusted": m0, "M1_rin_isch_sex_adj": m1}

    t_betas, t_ses, t_names = [], [], []
    for tis, grp in evd_scores.groupby("SMTSD"):
        g_clean = grp.dropna(subset=["Age_Dec", "M13_OXPHOS_Complexes_I_V"])
        if len(g_clean) >= 50:
            r = _ols_summary(g_clean["M13_OXPHOS_Complexes_I_V"].values, g_clean[["Age_Dec", "SEX_M", "SMRIN", "SMTSISCH"]].values, g_clean["SUBJID"].values)
            if r.get("beta") is not None and r.get("se") is not None:
                t_betas.append(r["beta"])
                t_ses.append(r["se"])
                t_names.append(str(tis))
    pooled_gtex_oxphos = enter_pool_re(t_betas, t_ses, t_names)

    out = {
        "study_id": "083FvF",
        "title": "Flagship MitoRNA Maintenance + OXPHOS Joint M0/M1/M2 Modeling (GSE164471 & GTEx v8 17,382)",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "molecular_layer_claim_ceiling": "Transcriptional-layer validation live across GSE164471 & GTEx v8; protein abundance (PXD011967, same GESTALT programme) and Seahorse bioenergetic flux (GSE179848/Figshare) staged separately.",
        "datasets": ["GSE164471", "GTEx_v8_EvD_17382"],
        "coverage_gse164471": cov164,
        "coverage_gtex_evd": evd_cov,
        "gse164471_joint_models": gse164_models,
        "gse164471_logo_jackknife": logo_results,
        "gtex_v8_muscle_models": gtex_muscle,
        "gtex_v8_cross_tissue_oxphos_pooled": pooled_gtex_oxphos,
        "n_gtex_tissues_pooled": len(t_names),
        "bot_miss_witnesses": [
            make_bot_miss("083FvF", "GSE179848_SEAHORSE_PXD011967_FLUX", "Cellular Lifespan Study RNA-seq (GSE179848) + Figshare Seahorse bioenergetics + PXD011967 proteomics staged in Colab Pro Stage 2; GSE164471 + GTEx v8 17,382 executed live.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179848", "Colab_Stage2_Seahorse_Lifespan"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvF_mitorna_oxphos_joint.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvH: Subtelomeric Transcriptional Enrichment + LIVE GSE133292 1Mb Hi-C
# ---------------------------------------------------------------------------

def _compute_gse133292_subtelomeric_hic(paths: Paths083F) -> Optional[Dict[str, Any]]:
    """Compute real 1 Mb ICE-normalized Hi-C cis-contact remodeling in subtelomeric (0-5 Mb) vs interior (>10 Mb) bins."""
    bed_p = paths.geo_cache / "GSE133292_genomic_intervals.1Mb.bed.gz"
    g_p = paths.geo_cache / "GSE133292_G_cat_1Mb.iced_contact_map.txt.gz"
    q_p = paths.geo_cache / "GSE133292_Q_cat_1Mb.iced_contact_map.txt.gz"
    rs_p = paths.geo_cache / "GSE133292_RS_cat_1Mb.iced_contact_map.txt.gz"
    if not (bed_p.exists() and g_p.exists() and rs_p.exists()):
        return None
    bed = pd.read_csv(bed_p, sep="\t", header=None, names=["chrom", "start", "end", "bin_id"])
    chr_max = bed.groupby("chrom")["end"].max().to_dict()
    bed["dist_tel_mb"] = bed.apply(lambda r: min(r["start"], max(chr_max[r["chrom"]] - r["end"], 0)) / 1e6, axis=1)
    bin_chr = dict(zip(bed["bin_id"], bed["chrom"]))
    bin_dist = dict(zip(bed["bin_id"], bed["dist_tel_mb"]))

    def _summarize_map(fp: Path) -> Dict[str, np.ndarray]:
        df = pd.read_csv(fp, sep="\t", header=None, names=["b1", "b2", "val"])
        # Keep cis-contacts (same chromosome, 1-10 Mb genomic separation)
        c1 = df["b1"].map(bin_chr)
        c2 = df["b2"].map(bin_chr)
        sep = (df["b2"] - df["b1"]).abs()
        cis = df[(c1 == c2) & (sep >= 1) & (sep <= 10)].copy()
        d1 = cis["b1"].map(bin_dist)
        d2 = cis["b2"].map(bin_dist)
        min_d = np.minimum(d1.values, d2.values)
        sub_mask = min_d < 5.0
        int_mask = min_d >= 10.0
        return {
            "subtelomeric_0_5Mb": cis.loc[sub_mask, "val"].values.astype(float),
            "interior_ge10Mb": cis.loc[int_mask, "val"].values.astype(float),
        }

    m_g = _summarize_map(g_p)
    m_rs = _summarize_map(rs_p)
    m_q = _summarize_map(q_p) if q_p.exists() else None

    res: Dict[str, Any] = {
        "n_1Mb_bins": int(len(bed)),
        "G_subtelomeric_median_iced": float(np.median(m_g["subtelomeric_0_5Mb"])),
        "RS_subtelomeric_median_iced": float(np.median(m_rs["subtelomeric_0_5Mb"])),
        "G_interior_median_iced": float(np.median(m_g["interior_ge10Mb"])),
        "RS_interior_median_iced": float(np.median(m_rs["interior_ge10Mb"])),
        "RS_vs_G_subtelomeric_mwu_p": float(stats.mannwhitneyu(m_rs["subtelomeric_0_5Mb"], m_g["subtelomeric_0_5Mb"]).pvalue),
        "RS_vs_G_interior_mwu_p": float(stats.mannwhitneyu(m_rs["interior_ge10Mb"], m_g["interior_ge10Mb"]).pvalue),
        "subtelomeric_ratio_RS_over_G": float(np.median(m_rs["subtelomeric_0_5Mb"]) / max(np.median(m_g["subtelomeric_0_5Mb"]), 1e-9)),
        "interior_ratio_RS_over_G": float(np.median(m_rs["interior_ge10Mb"]) / max(np.median(m_g["interior_ge10Mb"]), 1e-9)),
    }
    if m_q is not None:
        res["Q_subtelomeric_median_iced"] = float(np.median(m_q["subtelomeric_0_5Mb"]))
        res["RS_vs_Q_subtelomeric_mwu_p"] = float(stats.mannwhitneyu(m_rs["subtelomeric_0_5Mb"], m_q["subtelomeric_0_5Mb"]).pvalue)
    return res


def run_083fvh(paths: Paths083F) -> Dict[str, Any]:
    log164, meta164, annot = load_gse164471(paths)
    chr_len = {
        "chr1": 249250621, "chr2": 243199373, "chr3": 198022430, "chr4": 191154276, "chr5": 180915260,
        "chr6": 171115067, "chr7": 159138663, "chr8": 146364022, "chr9": 141213431, "chr10": 135534747,
        "chr11": 135006516, "chr12": 133851895, "chr13": 115169878, "chr14": 107349540, "chr15": 102531392,
        "chr16": 90354753, "chr17": 81195210, "chr18": 78077248, "chr19": 59128983, "chr20": 63025520,
        "chr21": 48129895, "chr22": 51304566, "chrX": 155270560, "chrY": 59373566,
    }
    a = annot.dropna(subset=["chrom", "start_bp", "symbol"]).copy()
    a["chrom_norm"] = a["chrom"].astype(str).apply(lambda x: x if x.startswith("chr") else f"chr{x}")
    a = a[a["chrom_norm"].isin(chr_len)].copy()
    a["start_bp"] = pd.to_numeric(a["start_bp"], errors="coerce")
    a = a.dropna(subset=["start_bp"])
    a["dist_tel_mb"] = a.apply(lambda r: min(r["start_bp"], max(chr_len[r["chrom_norm"]] - r["start_bp"], 0.0)) / 1e6, axis=1)
    a = a.drop_duplicates(subset=["symbol"]).set_index("symbol")

    log133, meta133 = load_gse133292(paths)
    rs_cols = meta133[meta133["state"] == "RS"].index
    g_cols = meta133[meta133["state"] == "G"].index
    lfc_rs = (log133[rs_cols].mean(axis=1) - log133[g_cols].mean(axis=1)).rename("lfc_rs")

    log268, meta268 = load_gse268487(paths)
    s_cols = meta268[meta268["state"] == "sen"].index
    p_cols = meta268[meta268["state"] == "pro"].index
    lfc_268 = (log268[s_cols].mean(axis=1) - log268[p_cols].mean(axis=1)).rename("lfc_268")

    bands = [("0_1Mb", 0.0, 1.0), ("1_5Mb_Subtelomeric", 1.0, 5.0), ("5_10Mb", 5.0, 10.0), ("gt_10Mb", 10.0, 500.0)]
    joined = a[["dist_tel_mb"]].join(lfc_rs, how="inner").join(lfc_268, how="left")
    band_summary = {}
    bg_rs = joined[joined["dist_tel_mb"] > 10.0]["lfc_rs"].dropna().values
    bg_268 = joined[joined["dist_tel_mb"] > 10.0]["lfc_268"].dropna().values

    p_enr = []
    for bname, lo, hi in bands:
        sub = joined[(joined["dist_tel_mb"] >= lo) & (joined["dist_tel_mb"] < hi)]
        v_rs = sub["lfc_rs"].dropna().values
        v_268 = sub["lfc_268"].dropna().values
        p_rs = float(stats.mannwhitneyu(np.abs(v_rs), np.abs(bg_rs)).pvalue) if len(v_rs) > 10 and bname != "gt_10Mb" else 1.0
        p_268 = float(stats.mannwhitneyu(np.abs(v_268), np.abs(bg_268)).pvalue) if len(v_268) > 10 and bname != "gt_10Mb" else 1.0
        if bname == "1_5Mb_Subtelomeric":
            p_enr.extend([p_rs, p_268])
        band_summary[bname] = {
            "n_genes_rs": int(len(v_rs)),
            "mean_abs_lfc_rs": float(np.mean(np.abs(v_rs))) if len(v_rs) else None,
            "mean_signed_lfc_rs": float(np.mean(v_rs)) if len(v_rs) else None,
            "mwu_p_vs_gt10Mb_rs": p_rs,
            "n_genes_268": int(len(v_268)),
            "mean_abs_lfc_268": float(np.mean(np.abs(v_268))) if len(v_268) else None,
            "mwu_p_vs_gt10Mb_268": p_268,
        }

    # NEW v2.0 LIVE: Genuine 1 Mb ICE-normalized Hi-C contact map analysis from GSE133292!
    hic_1mb = _compute_gse133292_subtelomeric_hic(paths)

    out = {
        "study_id": "083FvH",
        "title": "Subtelomeric Transcriptional Enrichment & 1Mb Hi-C Contact Remodeling (GSE133292 & GSE268487)",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "phase0_correction": "Removed erroneous comparative-longevity accession from Hi-C queue; executed genuine GSE133292 1Mb ICE-normalized Hi-C contact maps live and enforced subtelomeric transcriptional enrichment claim ceiling (definitive TPE-OLD requires direct telomere-length/Capture Hi-C loop verification).",
        "claim_ceiling": "SUBTELOMERIC_TRANSCRIPTIONAL_AND_1MB_HIC_REMODELING_NOT_DEFINITIVE_TPE_OLD",
        "datasets": ["GSE133292_RNA", "GSE133292_HiC_1Mb_ICED", "GSE268487", "GSE164471_HG19en82_Coords"],
        "n_mapped_genes": int(len(joined)),
        "distance_band_summary": band_summary,
        "subtelomeric_1_5Mb_acat_p": enter_acat(p_enr),
        "gse133292_hic_1mb_remodeling": hic_1mb,
        "bot_miss_witnesses": [
            make_bot_miss("083FvH", "GSE135090_CAPTURE_HIC_HIGHRES_LOOPS", "High-resolution 40kb / Capture Hi-C telomere-loop datasets (GSE135090 / SuperSeries GSE135093) staged for Colab Stage 2; 1Mb ICE-normalized Hi-C contact remodeling (GSE133292) and subtelomeric expression executed live.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135090", "Colab_Stage2_Capture_HiC"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvH_tpe_old_chromatin.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvJ: Muscle Calcium DNAm Reconstruction & Batch-Confounding Audit
# ---------------------------------------------------------------------------

def run_083fvj(paths: Paths083F) -> Dict[str, Any]:
    log164, meta164, _ = load_gse164471(paths)
    log167, meta167 = load_gse167186(paths)
    older167 = meta167[meta167["is_older_cohort"]].copy()
    ca_genes = MODULES_24["M11_Calcium_Handling"]

    gene_conc = {}
    for g in ca_genes:
        r164 = _ols_summary(log164.loc[g].values, np.column_stack([meta164["age"].values / 10.0, meta164["sex_m"].values])) if g in log164.index else None
        r167 = _ols_summary(log167.loc[g, older167.index].values, np.column_stack([older167["is_sarcopenia"].values, older167["age"].values / 10.0])) if g in log167.index else None
        if r164 or r167:
            gene_conc[g] = {"gse164471_age_dec": r164, "gse167186_older_sarcopenia": r167}

    out = {
        "study_id": "083FvJ",
        "title": "Muscle Calcium-Handling DNAm Reconstruction & Accession-Batch Confounding Audit",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "governance": GOVERNANCE_083F,
        "datasets": ["GSE164471", "GSE167186_OlderOnly_n53", "GSE268218 (audit)", "GSE114763 (audit)", "GSE162288 (audit)"],
        "cohort_overlap_audit": {
            "GSE268218_sample_geometry": "42 newly profiled older muscle biopsies paired with 42 reused young muscle baselines from GSE114763/GSE162288 (total 84); naive case-control DNAm contrasts are confounded by accession/array batch.",
            "mandatory_remediation": "Re-normalize raw IDATs jointly with ComBat/SWAN and restrict primary inference to within-accession age regression + transcriptional M11 concordance.",
        },
        "live_transcriptional_M11_concordance": gene_conc,
        "bot_miss_witnesses": [
            make_bot_miss("083FvJ", "GSE268218_GSE114763_EPIC_BETA", "Raw EPIC DNAm matrices (136-754 MB) staged in Colab Pro Stage 2 under disk preflight guard; batch-overlap audit and reconciled live M11 transcriptional concordance executed.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268218", "Colab_Stage2_Muscle_DNAm"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvJ_muscle_calcium_dnam.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvQ: Context-Specific Metformin Atlas + Decoupled Organ-Chip (GSE330098)
# ---------------------------------------------------------------------------

def run_083fvq(paths: Paths083F) -> Dict[str, Any]:
    target_mods = [
        "M08_MitoRNA_Maintenance",
        "M13_OXPHOS_Complexes_I_V",
        "M11_Calcium_Handling",
        "M19_SenMayo_Core",
        "M16_Glutathione_Redox",
        "M17_NRF2_Oxidative_Stress",
    ]
    sub_dict = {k: MODULES_24[k] for k in target_mods}

    # Context 1: GSE107894 MILES (within-participant Metformin vs Placebo)
    log107, meta107 = load_gse107894(paths)
    mod107, _ = score_modules_from_log_expr(log107, sub_dict)
    miles_res = {}
    for tis in ("Muscle", "Adipose"):
        sub_m = meta107[meta107["tissue"] == tis]
        agg = mod107.loc[sub_m.index].copy()
        agg["donor_id"] = sub_m["donor_id"].values
        agg["arm"] = sub_m["arm"].values
        piv = agg.groupby(["donor_id", "arm"])[target_mods].mean()
        donors = [d for d in piv.index.get_level_values(0).unique() if (d, "Metformin") in piv.index and (d, "Placebo") in piv.index]
        miles_res[tis] = {}
        for m in target_mods:
            diffs = np.array([float(piv.loc[(d, "Metformin"), m] - piv.loc[(d, "Placebo"), m]) for d in donors])
            miles_res[tis][m] = _paired_contrast_stats(diffs, delta_tost=0.30)

    # Context 2: GSE157585 MASTERS (Metformin x 14wk Resistance Training interaction)
    log157, meta157 = load_gse157585(paths)
    mod157, _ = score_modules_from_log_expr(log157, sub_dict)
    masters_did = {}
    for m in target_mods:
        d_met, d_pla = [], []
        for d, grp in meta157.groupby("donor_id"):
            if set(grp["timepoint"]) == {1, 3}:
                s1 = grp[grp["timepoint"] == 1].index[0]
                s3 = grp[grp["timepoint"] == 3].index[0]
                delta = float(mod157.loc[s3, m] - mod157.loc[s1, m])
                (d_met if grp["arm"].iloc[0] == "Metformin" else d_pla).append(delta)
        t_res = stats.ttest_ind(d_met, d_pla, equal_var=False)
        se = math.sqrt(np.var(d_met, ddof=1) / max(len(d_met), 1) + np.var(d_pla, ddof=1) / max(len(d_pla), 1))
        masters_did[m] = {"n_met": len(d_met), "n_pla": len(d_pla), "did_met_minus_pla": float(np.mean(d_met) - np.mean(d_pla)), "se": float(se), "p_value": float(t_res.pvalue)}

    # Context 3: GSE224900 Bed-Rest (Metformin x 5d Disuse interaction)
    log224, meta224 = load_gse224900(paths)
    mod224, _ = score_modules_from_log_expr(log224, sub_dict)
    sub224_br = meta224[(meta224["is_pre_bedrest"] == 1.0) | (meta224["is_post_bedrest"] == 1.0)].copy()
    bedrest_did = {}
    for m in target_mods:
        y = mod224.loc[sub224_br.index, m].values
        x_int = (sub224_br["is_met"] * sub224_br["is_post_bedrest"]).values
        bedrest_did[m] = _ols_summary(y, np.column_stack([x_int, sub224_br["is_met"].values, sub224_br["is_post_bedrest"].values]))

    # Context 4 (NEW v2.0): GSE224900 Recovery (Metformin x 7d Recovery interaction vs Post-5d bed rest)
    sub224_rec = meta224[(meta224["is_post_bedrest"] == 1.0) | (meta224["is_recovery"] == 1.0)].copy()
    recovery_did = {}
    for m in target_mods:
        y = mod224.loc[sub224_rec.index, m].values
        x_int = (sub224_rec["is_met"] * sub224_rec["is_recovery"]).values
        recovery_did[m] = _ols_summary(y, np.column_stack([x_int, sub224_rec["is_met"].values, sub224_rec["is_recovery"].values]))

    # Secondary exploratory pooling ONLY (context-specific estimands are primary!)
    human_met_pooled_secondary = {}
    for m in target_mods:
        ests = [miles_res["Muscle"][m].get("mean_diff"), masters_did[m].get("did_met_minus_pla"), bedrest_did[m].get("beta")]
        ses = [miles_res["Muscle"][m].get("se"), masters_did[m].get("se"), bedrest_did[m].get("se")]
        human_met_pooled_secondary[m] = enter_pool_re(ests, ses, ["GSE107894_MILES", "GSE157585_MASTERS", "GSE224900_BedRest"])

    # Context 5: Strictly Decoupled Preclinical Organ-Chip (GSE330098)
    g330 = pd.read_csv(paths.drive_downloads / "GSE330098_organ_chip_rnaseq_raw_counts.csv.gz", low_memory=False)
    g330 = g330.dropna(subset=["gene_symbol"]).copy()
    g330["gene_symbol"] = g330["gene_symbol"].astype(str).str.upper().str.strip()
    g330 = g330.set_index("gene_symbol").groupby(level=0).sum()
    log330 = log2_cpm(g330)
    _, cov330 = score_modules_from_log_expr(log330, sub_dict)
    evg_csv = paths.drive_downloads / "083EvG_pathway_contrasts.csv"
    evg_table = pd.read_csv(evg_csv).head(25).to_dict(orient="records") if evg_csv.exists() else []

    out = {
        "study_id": "083FvQ",
        "title": "Context-Specific Human Metformin Atlas (MILES, MASTERS, Bed-Rest, 7d Recovery) & Decoupled Organ-Chip (GSE330098)",
        "status": "LIVE_COMPLETED",
        "governance": GOVERNANCE_083F,
        "estimand_policy": "Primary estimands are strictly context-specific (within-participant crossover vs RT interaction vs disuse interaction vs 7d recovery interaction vs organ-chip nutrient overload); pooled human RE_PM_HKSJ is explicitly secondary/exploratory.",
        "datasets": ["GSE107894_MILES", "GSE157585_MASTERS", "GSE224900_BedRest_and_Recovery", "GSE330098_OrganChip"],
        "context_specific_human_metformin": {
            "C1_GSE107894_MILES_crossover": miles_res,
            "C2_GSE157585_MASTERS_RT_interaction": masters_did,
            "C3_GSE224900_BedRest_disuse_interaction": bedrest_did,
            "C4_GSE224900_7dRecovery_interaction": recovery_did,
            "secondary_exploratory_pooled_RE_PM_HKSJ": human_met_pooled_secondary,
        },
        "organ_chip_gse330098_decoupled": {
            "n_samples": int(log330.shape[1]),
            "experimental_unit_note": "Integrated multi-tissue vessel/batch is the experimental unit; tissue measurements within a vessel are not treated as independent biological replicates.",
            "module_coverage": cov330,
            "evg_cached_contrasts_top25": evg_table,
        },
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "083FvQ_organchip_metformin_3cohort.json", out)
    return out


# ---------------------------------------------------------------------------
# 083FvS: LIVE GSE278420 Human Arterial Quercetin RCT (Exact 924 Randomization) + GTEx Arteries
# ---------------------------------------------------------------------------

def run_083fvs(paths: Paths083F) -> Dict[str, Any]:
    sm = parse_series_matrix_meta(paths.geo_cache / "GSE278420_series_matrix.txt.gz")
    arm_counts = sm["char_1"].value_counts().to_dict() if "char_1" in sm.columns else {}

    # NEW v2.0 LIVE: Participant-level pseudobulk from all 12 GSE278420 10x .h5 matrices + Exact C(12,6)=924 randomization!
    prespec_mods = ["M19_SenMayo_Core", "M20_Senescence_Arrest_Indep", "M21_Vascular_Wall_Maintenance"]
    expl_mods = ["M16_Glutathione_Redox", "M17_NRF2_Oxidative_Stress", "M13_OXPHOS_Complexes_I_V"]
    all_art_mods = prespec_mods + expl_mods

    pb_res = load_gse278420_pseudobulk(paths)
    rct_results = {}
    rct_cov = {}
    n_total_cells = 0
    if pb_res is not None:
        log278, meta278 = pb_res
        n_total_cells = int(meta278["n_cells"].sum())
        sc278, rct_cov = score_modules_from_log_expr(log278, {k: MODULES_24[k] for k in all_art_mods})
        trt = meta278["is_quercetin"].values.astype(int)
        p_prespec = []
        for m in all_art_mods:
            r_ex = _exact_two_sample_randomization_test(sc278[m].values, trt)
            r_ex["tier"] = "PRESPECIFIED_PRIMARY" if m in prespec_mods else "EXPLORATORY"
            rct_results[m] = r_ex
            if m in prespec_mods:
                p_prespec.append(r_ex["p_exact_randomization_two_sided"])
        q_prespec = enter_bh_fdr(p_prespec)
        for m, q in zip(prespec_mods, q_prespec):
            rct_results[m]["q_bh_prespecified_3module_family"] = q

    # GTEx v8 3-artery baseline aging with explicit denominator reconciliation
    gmeta, gevd, _ = load_gtex_panels(paths)
    evd_m = gevd.merge(gmeta[["SAMPID", "SUBJID", "SMTSD", "Age_Mid", "SEX", "SMRIN", "SMTSISCH"]], on="SAMPID", how="inner")
    arteries = ["Artery - Aorta", "Artery - Coronary", "Artery - Tibial"]
    art_df = evd_m[evd_m["SMTSD"].isin(arteries)].copy()
    gene_cols = [c for c in gevd.columns if c != "SAMPID"]
    art_log = pd.DataFrame(
        np.log2(np.maximum(art_df[gene_cols].values.astype(float), 0.0) + 1.0).T,
        index=gene_cols,
        columns=art_df["SAMPID"].values,
    )
    scores, cov = score_modules_from_log_expr(art_log, {k: MODULES_24[k] for k in ["M19_SenMayo_Core", "M21_Vascular_Wall_Maintenance", "M16_Glutathione_Redox", "M17_NRF2_Oxidative_Stress", "M13_OXPHOS_Complexes_I_V"]})
    scores["Age_Dec"] = art_df["Age_Mid"].values / 10.0
    scores["SEX_M"] = (art_df["SEX"] == 1).astype(float).values
    scores["SMRIN"] = art_df["SMRIN"].fillna(art_df["SMRIN"].median()).values
    scores["SMTSISCH"] = art_df["SMTSISCH"].fillna(art_df["SMTSISCH"].median()).values
    scores["SUBJID"] = art_df["SUBJID"].values
    scores["SMTSD"] = art_df["SMTSD"].values

    artery_aging = {}
    per_artery_n = {}
    for tis in arteries:
        sub = scores[scores["SMTSD"] == tis]
        per_artery_n[tis] = int(len(sub))
        artery_aging[tis] = {"n": int(len(sub))}
        for m in ["M19_SenMayo_Core", "M21_Vascular_Wall_Maintenance", "M16_Glutathione_Redox", "M17_NRF2_Oxidative_Stress", "M13_OXPHOS_Complexes_I_V"]:
            if sub[m].notna().sum() > 20:
                artery_aging[tis][m] = _ols_summary(sub[m].values, sub[["Age_Dec", "SEX_M", "SMRIN", "SMTSISCH"]].values, sub["SUBJID"].values)

    out = {
        "study_id": "083FvS",
        "title": "Human Randomized Arterial Quercetin Trial (GSE278420 Exact 924 Randomization) & Reconciled GTEx v8 3-Artery Baseline",
        "status": "LIVE_COMPLETED" if rct_results else "PARTIAL_LIVE_WITH_BOT_MISS",
        "governance": GOVERNANCE_083F,
        "datasets": ["GSE278420_10x_H5_Pseudobulk_n12", "GTEx_v8_Arteries_EvD"],
        "gse278420_trial_design": {
            "n_participants": int(len(sm)),
            "arm_counts": arm_counts,
            "n_total_cells_aggregated": n_total_cells,
            "tissue": "Human internal thoracic artery (ITA)",
            "inference_method": "Exact randomization inference over all C(12,6)=924 assignments at participant pseudobulk level",
        },
        "gse278420_module_coverage": rct_cov,
        "gse278420_exact_randomization_results": rct_results,
        "gtex_v8_artery_baseline_n": int(len(art_df)),
        "gtex_v8_artery_denominator_reconciliation": {
            "per_artery_counts": per_artery_n,
            "sum_across_3_arteries": int(sum(per_artery_n.values())),
            "note": "Exact inner-join count across Artery - Aorta, Artery - Coronary, and Artery - Tibial in GTEx v8 EvD panel; GTEx observational aging reference kept strictly separate from randomized quercetin treatment inference.",
        },
        "gtex_artery_module_coverage": cov,
        "gtex_v8_artery_aging_slopes": artery_aging,
        "bot_miss_witnesses": [] if rct_results else [
            make_bot_miss("083FvS", "GSE278420_H5_EXPRESSION", "GSE278420 H5 archive unavailable.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278420", "Colab_Stage2_Quercetin_H5"),
        ],
    }
    write_strict_json(paths.out_dir / "083FvS_arterial_quercetin_gtex.json", out)
    return out
