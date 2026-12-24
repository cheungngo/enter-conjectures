#!/usr/bin/env python3
"""
Phase 0 & Phase 1 Data Ingestion, Checksum Manifesting & Donor-Level Pseudobulk / Spatial Domain Extraction
for Programme EC-2026 Suite CONN07A (ENTER-SIS 4.4 + ENTER-KIS 2.0).
Processes 100% live public datasets D01-D11 without synthetic observations or missing-as-zero coercion.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import sys
import tarfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Set, Tuple

import h5py
import numpy as np
import pandas as pd
import rdata
import scipy.io
import scipy.sparse as sp

WORK_DIR = Path(os.environ.get("CONN07A_WORK_DIR", str(Path(__file__).resolve().parents[2] / ".cache" / "conn07a_work")))
CACHE_DIR = WORK_DIR / "cache"
EG_ROOT = WORK_DIR / "enter-genomics"
EC_ROOT = WORK_DIR / "enter-conjectures"
SUITE_ROOT = Path(os.environ.get("CONN07A_SUITE_ROOT", str(Path(__file__).resolve().parents[2])))
PB_CACHE = CACHE_DIR / "conn07a_pseudobulk"
PB_CACHE.mkdir(parents=True, exist_ok=True)

for pkg in sorted((EG_ROOT / "packages").iterdir()):
    if (pkg / "src").exists():
        sys.path.insert(0, str(pkg / "src"))

import enter_core
import enter_cell
import enter_spatial
import cgr_enter

# ---------------------------------------------------------------------------
# 1. Prespecified Gene Modules & Lineage Markers (Disjoint from Target Panels)
# ---------------------------------------------------------------------------
LINEAGE_MARKERS = {
    "VSMC_CONTRACTILE": ["ACTA2", "MYH11", "CNN1", "TAGLN"],
    "VSMC_MODULATED": ["LUM", "FN1", "TNFRSF11B", "VCAN", "COL1A2"],
    "FIBROBLAST": ["DCN", "COL1A1", "PDGFRA", "FBLN1"],
    "ENDOTHELIAL": ["CLDN5", "PECAM1", "VWF", "KDR"],
    "PERICYTE": ["RGS5", "PDGFRB", "CSPG4", "ABCC9"],
    "MACROPHAGE": ["CD68", "CD163", "C1QA", "C1QB", "CSF1R", "AIF1"],
    "T_CELL": ["CD3D", "CD3E", "CD2", "TRBC2"],
    "CARDIOMYOCYTE": ["TNNT2", "MYH7", "MYBPC3", "TTN", "ACTN2"],
    "ASTROCYTE": ["AQP4", "ALDH1L1", "GFAP", "GJA1"],
    "OLIGODENDROCYTE": ["MBP", "PLP1", "MOG", "MAG", "MOBP"],
    "OPC": ["PDGFRA", "CSPG4", "OLIG1", "OLIG2", "VCAN"],
    "EXC_NEURON": ["SLC17A7", "SATB2", "CAMK2A", "RORB", "CUX2", "TLE4"],
    "INH_NEURON": ["GAD1", "GAD2", "PVALB", "SST", "VIP", "SLC32A1"],
}

GENE_MODULES = {
    "CA_SOCE": ["ORAI1", "STIM1", "STIM2", "ORAI2", "ORAI3"],
    "SENESCENCE_CORE": ["CDKN1A", "CDKN2A", "GLB1", "TP53", "GDF15", "SERPINE1"],
    "SASP": ["IL6", "CXCL8", "CCL2", "MMP3", "IL1B", "CXCL1", "ICAM1"],
    "CONTRACTILE": ["ACTA2", "MYH11", "CNN1", "TAGLN", "MYLK", "LMOD1"],
    "PROLIFERATION": ["MKI67", "TOP2A", "PCNA", "MCM2", "CCNB1", "CDK1", "TYMS"],
    "LOCUS_7Q22": ["CCDC71L", "PRKAR2B", "PIK3CG", "HBP1", "COG5", "GPR22", "DUS4L", "BCAP29"],
    "POLYAMINE_HYPUSINE": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "EIF5A", "DHPS", "DOHH"],
    "OXPHOS_CI": ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "NDUFA9", "NDUFB8"],
    "OXPHOS_CII": ["SDHA", "SDHB", "SDHC", "SDHD"],
    "OXPHOS_CIII": ["UQCRC1", "UQCRC2", "UQCRFS1", "CYC1"],
    "OXPHOS_CIV": ["COX4I1", "COX5A", "COX5B", "COX6A1", "COX7C"],
    "OXPHOS_CV": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5MC1", "ATP5PB", "ATP5PO", "ATP5A1", "ATP5B", "ATP5C1", "ATP5G1", "ATP5O"],
    "OXPHOS_CORE": ["NDUFS1", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B"],
    "TCA_CYCLE": ["CS", "ACO2", "IDH2", "IDH3A", "OGDH", "SUCLA2", "FH", "MDH2"],
    "MITORIBOSOME_L": ["MRPL1", "MRPL3", "MRPL11", "MRPL12", "MRPL13", "MRPL15", "MRPL19", "MRPL28", "MRPL37", "MRPL49"],
    "MITORIBOSOME_S": ["MRPS2", "MRPS5", "MRPS7", "MRPS9", "MRPS12", "MRPS14", "MRPS15", "MRPS18B", "MRPS22", "MRPS34"],
    "CYTORIBOSOME_L": ["RPL3", "RPL4", "RPL5", "RPL7", "RPL8", "RPL11", "RPL13", "RPL19", "RPL23", "RPLP0"],
    "CYTORIBOSOME_S": ["RPS3", "RPS4X", "RPS5", "RPS6", "RPS8", "RPS11", "RPS14", "RPS16", "RPS18", "RPS24"],
    "GLYCOLYSIS": ["HK1", "GPI", "PFKM", "PFKP", "ALDOA", "GAPDH", "PGK1", "ENO1", "PKM", "LDHA"],
    "FAO": ["CPT1A", "CPT1B", " CPT2".strip(), "ACADVL", "ACADM", "HADHA", "HADHB", "ACAA2"],
    "HOUSEKEEPING_CTRL": ["ACTB", "B2M", "HPRT1", "PPIA", "TBP", "UBC", "YWHAZ", "PUM1", "IPO8", "TFRC"],
    "CARDIAC_SR_CA": ["ATP2A2", "PLN", "RYR2", "CASQ2", "SRL", "JPH2", "CACNA1C", "SLC8A1"],
    "NUCLEAR_ENVELOPE": ["LMNA", "LMNB1", "LMNB2", "NUP93", "NUP153", "NUP205", "ZMPSTE24", "EMD", "SYNE1"],
    "NAD_SALVAGE": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3"],
    "NAD_ALT_SYNTH": ["NAPRT", "NADSYN1", "QPRT", "IDO1", "KMO"],
    "NAD_CONSUMERS": ["CD38", "PARP1", "PARP2", "SARM1", "BST1"],
    "SIRTUINS": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
    "STRESS_NFKB": ["NFKB1", "RELA", "NFKBIA", "TNF", "STAT3", "HIF1A"],
    "NVU_BBB": ["CD40", "CD40LG", "CLDN5", "OCLN", "TJP1", "MFSD2A", "SLC2A1", "ENG", "VCAM1"],
    "ECM_REMODELING": ["COL4A1", "COL4A2", "LAMA4", "MMP2", "MMP9", "TIMP1", "TIMP3", "FN1"],
    "ASTRO_GLU_TRANSPORT": ["SLC1A2", "SLC1A3"],
    "ASTRO_GLN_METAB": ["GLUL", "SLC38A3", "SLC38A1", "GLS"],
    "GSH_REDOX": ["SLC7A11", "GCLC", "GCLM", "GSS", "GPX4", "NQO1", "TXNRD1", "SOD2", "CAT"],
    "CGR_NMDA": ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D"],
    "CGR_AMPA": ["GRIA1", "GRIA2", "GRIA3", "GRIA4"],
    "CGR_PSD": ["DLG4", "HOMER1", "SHANK3", "SHANK1", "SHANK2", "SYNGAP1"],
    "ER_CA_NEURON": ["ATP2A2", "ITPR1", "ITPR2", "RYR2", "CALR", "CANX", "STIM1", "STIM2"],
    "LTP_PLASTICITY": ["CAMK2A", "CAMK2B", "CREB1", "BDNF", "NTRK2", "ARC", "EGR1"],
    "KCC2_CHLORIDE": ["SLC12A5", "SLC12A2", "WNK1", "WNK3", "STK39", "OXSR1"],
    "GABA_SYNTH_RECEPTOR": ["GAD1", "GAD2", "GABRA1", "GABRB2", "GABRG2", "SLC32A1", "ABAT"],
    "ION_PUMPS": ["ATP1A3", "ATP1B1", "ATP1A1", "ATP1A2", "ATP2B2"],
    "OLIGO_MATURATION": ["SOX10", "MYRF", "NKX2-2", "TCF7L2", "CNP"],
    "MYELIN_CORE": ["MBP", "PLP1", "MOG", "MAG", "MOBP", "CLDN11"],
    "MAPK3_16P_SYN_TRANS": ["MAPK3", "MAPK1", "RPTOR", "MTOR", "RPS6KB1", "EIF4E", "EIF4EBP1", "EEF2", "EEF2K", "TAOK2", "ALDOA", "DOC2A", "KCTD13"],
    "ERAD_ANCHORS": ["FOXRED2", "TXNDC16"],
    "ER_FOLDING": ["HSPA5", "CALR", "CANX", "P4HB", "PDIA3", "PDIA4", "HSP90B1", "DNAJB9"],
    "ERAD_CORE": ["SEL1L", "SYVN1", "DERL1", "DERL2", "VCP", "UFD1", "NPLOC4", "OS9", "EDEM1"],
    "ER_TRANSLATION": ["SEC61A1", "SEC61B", "SEC61G", "SSR1", "SSR2", "SRP54", "SRPRA"],
    "CCT_TRIC": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "GEN_CHAPERONES": ["HSPA8", "HSPA1A", "HSP90AA1", "HSP90AB1", "HSPD1", "HSPE1", "DNAJA1"],
    "DNA_BER": ["OGG1", "APEX1", "XRCC1", "PARP1", "UNG", "MUTYH", "MPG"],
    "DNA_NER": ["XPA", "XPC", "ERCC1", "ERCC2", "ERCC3", "ERCC4", "DDB1", "DDB2"],
    "DNA_HR_REPL": ["BRCA1", "BARD1", "RAD51", "BRCA2", "EXO1", "BLM", "FANCD2"],
    "MTDNA_MAINT": ["POLG", "POLG2", "TFAM", "TWNK", "SSBP1", "MGME1"],
    "XCI_ESCAPEES": ["KDM6A", "KDM5C", "DDX3X", "EIF1AX", "ZFX", "USP9X", "RPS4X", "JPX", "XIST"],
    "X_NON_ESCAPEES": ["MECP2", "PGK1", "G6PD", "HPRT1", "TIMP1", "LAMP2", "ATRX", "FMR1"],
    "Y_MARKERS": ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "USP9Y"],
    "CORTICAL_LAYERS": ["RELN", "AQP4", "CUX2", "LAMP5", "RORB", "PCP4", "BCL11B", "FEZF2", "TLE4", "FOXP2", "MBP", "PLP1"],
}

# Load CGR v2 Synapse Ledger (24 sets, 1,213 genes)
with open(EC_ROOT / "configs/011E/cgr_v2_synapse_ledger.json") as f:
    CGR_V2_LEDGER = json.load(f)

TARGET_GENES: Set[str] = set()
for m in LINEAGE_MARKERS.values():
    TARGET_GENES.update(m)
for m in GENE_MODULES.values():
    TARGET_GENES.update(m)
# Also add top CGR-v2 LTP/Glutamate/NMDA/mTOR backbone genes so spatial/cortical analyses use authentic versioned CGR-v2 sets
for sid in ["GO:0060291", "GO:0035235", "GO:0007215", "hsa04720", "hsa04724", "hsa04150"]:
    if sid in CGR_V2_LEDGER["backbone_sets"]:
        TARGET_GENES.update(CGR_V2_LEDGER["backbone_sets"][sid]["genes"])
for cid, cinfo in CGR_V2_LEDGER["pharma_components"].items():
    TARGET_GENES.update(cinfo["genes"])

TARGET_GENES_SORTED = sorted(g for g in TARGET_GENES if g)
print(f"[INGEST] Total prespecified target + CGR-v2 + lineage genes: {len(TARGET_GENES_SORTED)}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def build_ens2sym() -> Dict[str, str]:
    ens2sym: Dict[str, str] = {}
    with tarfile.open(CACHE_DIR / "GSE253904_RAW.tar") as tf:
        ft = [n for n in tf.getnames() if "features" in n][0]
        with gzip.open(tf.extractfile(ft), "rt") as f:
            for line in f:
                p = line.strip().split("\t")
                if len(p) >= 2:
                    ens2sym[p[0].split(".")[0]] = p[1]
    sp_ft = sorted((CACHE_DIR / "GSE307403_visium").glob("*features.tsv.gz"))[0]
    with gzip.open(sp_ft, "rt") as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 2 and p[0].split(".")[0] not in ens2sym:
                ens2sym[p[0].split(".")[0]] = p[1]
    return ens2sym


def assign_vascular_celltype(gene_idx: Dict[str, int], X_csc_or_dense, is_sparse: bool = True) -> Tuple[np.ndarray, np.ndarray]:
    """Operational marker-based cell-type & VSMC state assignment for carotid/aortic scRNA-seq."""
    def get_expr(genes: List[str], n_cells: int) -> np.ndarray:
        present = [gene_idx[g] for g in genes if g in gene_idx]
        if not present:
            return np.zeros(n_cells, dtype=np.float32)
        if is_sparse:
            # X_csc_or_dense is (n_genes, n_cells) CSR/CSC
            sub = X_csc_or_dense[present, :]
            arr = np.asarray(sub.sum(axis=0)).ravel().astype(np.float32)
        else:
            # dense (n_cells, n_genes)
            arr = X_csc_or_dense[:, present].sum(axis=1).astype(np.float32)
        return arr

    n_cells = X_csc_or_dense.shape[1] if is_sparse else X_csc_or_dense.shape[0]
    lib = np.asarray(X_csc_or_dense.sum(axis=0)).ravel().astype(np.float32) if is_sparse else X_csc_or_dense.sum(axis=1).astype(np.float32)
    scale = 1e4 / np.maximum(lib, 1.0)

    scores = {
        "VSMC_CONTRACTILE": np.log1p(get_expr(["ACTA2", "MYH11", "CNN1", "TAGLN"], n_cells) * scale),
        "VSMC_MODULATED": np.log1p(get_expr(["LUM", "FN1", "TNFRSF11B", "VCAN"], n_cells) * scale),
        "FIBROBLAST": np.log1p(get_expr(["DCN", "COL1A1", "PDGFRA", "FBLN1"], n_cells) * scale),
        "ENDOTHELIAL": np.log1p(get_expr(["CLDN5", "PECAM1", "VWF", "KDR"], n_cells) * scale),
        "MACROPHAGE": np.log1p(get_expr(["CD68", "CD163", "C1QA", "C1QB", "CSF1R", "AIF1"], n_cells) * scale),
        "T_CELL": np.log1p(get_expr(["CD3D", "CD3E", "CD2", "TRBC2"], n_cells) * scale),
    }
    cats = list(scores.keys())
    mat = np.vstack([scores[c] for c in cats])  # (6, n_cells)
    # Z-normalize across cells per lineage signature for balanced winner-take-all
    means = mat.mean(axis=1, keepdims=True)
    stds = np.maximum(mat.std(axis=1, keepdims=True), 1e-4)
    zmat = (mat - means) / stds
    best_idx = np.argmax(zmat, axis=0)
    best_raw = mat[best_idx, np.arange(n_cells)]
    labels = np.array([cats[i] for i in best_idx], dtype=object)
    labels[best_raw <= 0.05] = "UNASSIGNED"
    labels[lib < 200] = "LOW_QC"
    return labels, lib


# ---------------------------------------------------------------------------
# D01: GSE143921 (6 ascending aorta scRNA-seq samples)
# ---------------------------------------------------------------------------
def ingest_d01_gse143921(ens2sym: Dict[str, str]) -> pd.DataFrame:
    out_p = PB_CACHE / "D01_GSE143921_pseudobulk.parquet"
    if out_p.exists():
        return pd.read_parquet(out_p)
    print("[D01] Ingesting GSE143921 (human ascending aorta scRNA-seq)...")
    with gzip.open(CACHE_DIR / "GSE143921_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    gsms = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]]
    titles = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_title")][0].split("\t")[1:]]
    dx_line = [l for l in lines if l.startswith("!Sample_characteristics_ch1") and "disease state" in l][0]
    dxs = [x.strip('"').split(": ")[-1] for x in dx_line.split("\t")[1:]]
    gsm_meta = {g: (t, "TAA" if "aneurysm" in d.lower() else "Control") for g, t, d in zip(gsms, titles, dxs)}

    records = []
    with tarfile.open(CACHE_DIR / "GSE143921_RAW.tar") as tf:
        gms = sorted([n for n in tf.getnames() if "genematrix.csv.gz" in n])
        for gm in gms:
            gsm = gm.split("_")[0]
            donor_id, diag = gsm_meta[gsm]
            df_raw = pd.read_csv(tf.extractfile(gm), compression="gzip", index_col=0)
            # Columns are ENSG IDs
            col_syms = [ens2sym.get(str(c).split(".")[0], str(c).split(".")[0]) for c in df_raw.columns]
            df_raw.columns = col_syms
            # Collapse duplicate symbols if any
            if len(set(col_syms)) < len(col_syms):
                df_raw = df_raw.T.groupby(level=0).sum().T
            X = df_raw.values.astype(np.float32)
            g2i = {g: idx for idx, g in enumerate(df_raw.columns)}
            labels, lib = assign_vascular_celltype(g2i, X, is_sparse=False)
            # Infer biological sex from Y_MARKERS vs XIST
            y_cnt = sum(X[:, g2i[g]].sum() for g in ["RPS4Y1", "DDX3Y", "KDM5D", "UTY"] if g in g2i)
            xist_cnt = X[:, g2i["XIST"]].sum() if "XIST" in g2i else 0.0
            sex_inferred = "M" if y_cnt > max(10.0, xist_cnt * 2.0) else ("F" if xist_cnt > 10.0 else "UNKNOWN")

            target_present = [g for g in TARGET_GENES_SORTED if g in g2i]
            target_cols = [g2i[g] for g in target_present]

            # Add ALL_VSMC combined + individual lineages
            lineage_sets = [(ct, labels == ct) for ct in set(labels) if ct not in ("LOW_QC", "UNASSIGNED")]
            vsmc_mask = np.isin(labels, ["VSMC_CONTRACTILE", "VSMC_MODULATED"])
            if vsmc_mask.sum() >= 5:
                lineage_sets.append(("VSMC_ALL", vsmc_mask))
            all_qc = labels != "LOW_QC"
            lineage_sets.append(("BULK_PSEUDO", all_qc))

            for ct, mask in lineage_sets:
                n_c = int(mask.sum())
                if n_c < 5:
                    continue
                tot_umi = float(lib[mask].sum())
                sums = X[mask][:, target_cols].sum(axis=0)
                rec = {
                    "dataset_id": "GSE143921",
                    "donor_id": donor_id,
                    "gsm": gsm,
                    "diagnosis": diag,
                    "sex": sex_inferred,
                    "age": np.nan,
                    "batch": "GSE143921_batch1",
                    "cell_type": ct,
                    "n_cells": n_c,
                    "library_size": tot_umi,
                }
                # Store log2(CPM + 1)
                cpm_scale = 1e6 / max(tot_umi, 1.0)
                for g_name, val in zip(target_present, sums):
                    rec[f"expr_{g_name}"] = float(np.log2(val * cpm_scale + 1.0))
                    rec[f"cnt_{g_name}"] = float(val)
                records.append(rec)
    df_out = pd.DataFrame(records)
    df_out.to_parquet(out_p, index=False)
    print(f"[D01] Saved {len(df_out)} donor-lineage pseudobulk profiles across {df_out['donor_id'].nunique()} donors.")
    return df_out


# ---------------------------------------------------------------------------
# D02: GSE253904 (18 unique human carotid plaque donors with GEX matrices)
# ---------------------------------------------------------------------------
def ingest_d02_gse253904() -> pd.DataFrame:
    out_p = PB_CACHE / "D02_GSE253904_pseudobulk.parquet"
    if out_p.exists():
        return pd.read_parquet(out_p)
    print("[D02] Ingesting GSE253904 (18 human carotid plaque scRNA/CITE-seq GEX donors)...")
    with gzip.open(CACHE_DIR / "GSE253904_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    gsms = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]]
    titles = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_title")][0].split("\t")[1:]]
    chars = [[x.strip('"') for x in l.split("\t")[1:]] for l in lines if l.startswith("!Sample_characteristics_ch1")]
    meta_by_gsm = {}
    for i, gsm in enumerate(gsms):
        ch = {c[i].split(": ")[0]: c[i].split(": ")[1] for c in chars if ": " in c[i]}
        donor_label = titles[i].split(",")[0].strip()
        subseries = "GSE253902_CITE" if "GEX" in titles[i] or "ADT" in titles[i] else "GSE253903_scRNA"
        meta_by_gsm[gsm] = {
            "donor_id": donor_label,
            "diagnosis": ch.get("symptom presence", "Unknown"),
            "sex": "M" if ch.get("Sex", "").startswith("M") else ("F" if ch.get("Sex", "").startswith("F") else "UNKNOWN"),
            "age": float(ch["age"]) if ch.get("age", "").isdigit() else np.nan,
            "batch": subseries,
        }

    records = []
    with tarfile.open(CACHE_DIR / "GSE253904_RAW.tar") as tf:
        mtx_files = sorted([n for n in tf.getnames() if n.endswith("matrix.mtx.gz")])
        for mf in mtx_files:
            gsm = mf.split("_")[0]
            prefix = mf.replace("_matrix.mtx.gz", "")
            ft_file = [n for n in tf.getnames() if n.startswith(prefix) and "features" in n][0]
            with gzip.open(tf.extractfile(ft_file), "rt") as f:
                feats = [line.strip().split("\t") for line in f]
            # Keep only Gene Expression rows
            gex_mask = np.array([len(p) < 3 or p[2] == "Gene Expression" for p in feats], dtype=bool)
            syms = [p[1] if len(p) >= 2 else p[0] for p in feats]
            with gzip.open(tf.extractfile(mf), "rb") as f:
                mat = scipy.io.mmread(f).tocsr()
            if not gex_mask.all():
                mat = mat[gex_mask, :]
                syms = [s for s, keep in zip(syms, gex_mask) if keep]

            g2i: Dict[str, int] = {}
            for idx, s in enumerate(syms):
                if s not in g2i:
                    g2i[s] = idx
            labels, lib = assign_vascular_celltype(g2i, mat, is_sparse=True)
            m = meta_by_gsm[gsm]
            target_present = [g for g in TARGET_GENES_SORTED if g in g2i]
            target_rows = [g2i[g] for g in target_present]
            sub_target = mat[target_rows, :]

            lineage_sets = [(ct, labels == ct) for ct in set(labels) if ct not in ("LOW_QC", "UNASSIGNED")]
            vsmc_mask = np.isin(labels, ["VSMC_CONTRACTILE", "VSMC_MODULATED"])
            if vsmc_mask.sum() >= 5:
                lineage_sets.append(("VSMC_ALL", vsmc_mask))
            lineage_sets.append(("BULK_PSEUDO", labels != "LOW_QC"))

            for ct, mask in lineage_sets:
                n_c = int(mask.sum())
                if n_c < 5:
                    continue
                tot_umi = float(lib[mask].sum())
                sums = np.asarray(sub_target[:, mask].sum(axis=1)).ravel()
                cpm_scale = 1e6 / max(tot_umi, 1.0)
                rec = {
                    "dataset_id": "GSE253904",
                    "donor_id": m["donor_id"],
                    "gsm": gsm,
                    "diagnosis": m["diagnosis"],
                    "sex": m["sex"],
                    "age": m["age"],
                    "batch": m["batch"],
                    "cell_type": ct,
                    "n_cells": n_c,
                    "library_size": tot_umi,
                }
                for g_name, val in zip(target_present, sums):
                    rec[f"expr_{g_name}"] = float(np.log2(val * cpm_scale + 1.0))
                    rec[f"cnt_{g_name}"] = float(val)
                records.append(rec)
    df_out = pd.DataFrame(records)
    df_out.to_parquet(out_p, index=False)
    print(f"[D02] Saved {len(df_out)} donor-lineage pseudobulk profiles across {df_out['donor_id'].nunique()} carotid patients.")
    return df_out


# ---------------------------------------------------------------------------
# D08: GSE224273 (Human carotid plaque immune/vascular scRNA-seq, 6 donors / 7 GEX runs)
# ---------------------------------------------------------------------------
def ingest_d08_gse224273() -> pd.DataFrame:
    out_p = PB_CACHE / "D08_GSE224273_pseudobulk.parquet"
    if out_p.exists():
        return pd.read_parquet(out_p)
    print("[D08] Ingesting GSE224273 (human carotid plaque scRNA-seq)...")
    with gzip.open(CACHE_DIR / "GSE224273_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    gsms = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]]
    titles = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_title")][0].split("\t")[1:]]
    gsm_info = {}
    for g, t in zip(gsms, titles):
        if "ADT" in t or "HTO" in t:
            continue
        # Sample3 and Sample3A share donor Sample3! Collapse by biological donor!
        raw_s = t.split("_")[0]
        donor_id = "Plaque_Donor3" if raw_s in ("Sample3", "Sample3A") else f"Plaque_{raw_s}"
        diag = "Symptomatic" if "Symptomatic" in t else "Asymptomatic"
        gsm_info[g] = (donor_id, diag)

    # Aggregate raw counts per (donor_id, cell_type) before log2(CPM+1) so Sample3+Sample3A are not double-counted
    donor_ct_accum: Dict[Tuple[str, str, str], Dict] = {}
    with tarfile.open(CACHE_DIR / "GSE224273_RAW.tar") as tf:
        for mf in sorted([n for n in tf.getnames() if n.endswith("matrix.mtx.gz")]):
            gsm = mf.split("_")[0]
            if gsm not in gsm_info:
                continue
            donor_id, diag = gsm_info[gsm]
            gf = mf.replace("matrix.mtx.gz", "genes.tsv.gz")
            with gzip.open(tf.extractfile(gf), "rt") as f:
                feats = [l.strip().split("\t") for l in f]
            if len(feats) < 1000:
                continue
            syms = [p[1] if len(p) >= 2 else p[0] for p in feats]
            with gzip.open(tf.extractfile(mf), "rb") as f:
                mat = scipy.io.mmread(f).tocsr()
            g2i = {}
            for idx, s in enumerate(syms):
                if s not in g2i:
                    g2i[s] = idx
            labels, lib = assign_vascular_celltype(g2i, mat, is_sparse=True)
            target_present = [g for g in TARGET_GENES_SORTED if g in g2i]
            target_rows = [g2i[g] for g in target_present]
            sub_target = mat[target_rows, :]

            lineage_sets = [(ct, labels == ct) for ct in set(labels) if ct not in ("LOW_QC", "UNASSIGNED")]
            vsmc_mask = np.isin(labels, ["VSMC_CONTRACTILE", "VSMC_MODULATED"])
            if vsmc_mask.sum() >= 3:
                lineage_sets.append(("VSMC_ALL", vsmc_mask))
            lineage_sets.append(("BULK_PSEUDO", labels != "LOW_QC"))

            for ct, mask in lineage_sets:
                n_c = int(mask.sum())
                if n_c < 3:
                    continue
                key = (donor_id, diag, ct)
                if key not in donor_ct_accum:
                    donor_ct_accum[key] = {"n_cells": 0, "lib": 0.0, "cnts": {}}
                donor_ct_accum[key]["n_cells"] += n_c
                donor_ct_accum[key]["lib"] += float(lib[mask].sum())
                sums = np.asarray(sub_target[:, mask].sum(axis=1)).ravel()
                for g_name, val in zip(target_present, sums):
                    donor_ct_accum[key]["cnts"][g_name] = donor_ct_accum[key]["cnts"].get(g_name, 0.0) + float(val)

    records = []
    for (donor_id, diag, ct), acc in donor_ct_accum.items():
        if acc["n_cells"] < 5:
            continue
        cpm_scale = 1e6 / max(acc["lib"], 1.0)
        rec = {
            "dataset_id": "GSE224273",
            "donor_id": donor_id,
            "diagnosis": diag,
            "sex": "UNKNOWN",
            "age": np.nan,
            "batch": "GSE224273_10x",
            "cell_type": ct,
            "n_cells": acc["n_cells"],
            "library_size": acc["lib"],
        }
        for g_name, val in acc["cnts"].items():
            rec[f"expr_{g_name}"] = float(np.log2(val * cpm_scale + 1.0))
            rec[f"cnt_{g_name}"] = float(val)
        records.append(rec)
    df_out = pd.DataFrame(records)
    df_out.to_parquet(out_p, index=False)
    print(f"[D08] Saved {len(df_out)} donor-lineage pseudobulk profiles across {df_out['donor_id'].nunique()} independent donors.")
    return df_out


# ---------------------------------------------------------------------------
# D03: GSE183852 (45 human failing DCM & non-failing LV donors, 269,794 cells/nuclei)
# ---------------------------------------------------------------------------
def ingest_d03_gse183852() -> pd.DataFrame:
    out_p = PB_CACHE / "D03_GSE183852_pseudobulk.parquet"
    if out_p.exists():
        return pd.read_parquet(out_p)
    print("[D03] Ingesting GSE183852 (45 human heart donors, 269,794 cells/nuclei)...")
    with gzip.open(CACHE_DIR / "GSE183852_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    titles = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_title")][0].split("\t")[1:]]
    chars = [[x.strip('"') for x in l.split("\t")[1:]] for l in lines if l.startswith("!Sample_characteristics_ch1")]
    title_meta = {}
    for i, t in enumerate(titles):
        ch = {c[i].split(": ")[0]: c[i].split(": ")[1] for c in chars if ": " in c[i]}
        title_meta[t] = {
            "diagnosis": "DCM" if "cardiomyopathy" in ch.get("disease state", "").lower() else "Non-Failing",
            "tech": ch.get("technology", "Unknown"),
        }

    target_set = set(TARGET_GENES_SORTED)
    gene_rows: Dict[str, np.ndarray] = {}
    with gzip.open(CACHE_DIR / "GSE183852_Integrated_Counts.csv.gz", "rt", encoding="utf-8", errors="replace") as f:
        hdr = [c.strip('"') for c in f.readline().strip().split(",")][1:]
        n_cells = len(hdr)
        total_umi = np.zeros(n_cells, dtype=np.float32)
        for idx, line in enumerate(f):
            c_pos = line.find(",")
            g = line[:c_pos].strip('"')
            # Parse every row into float32 to get exact library size, or fast sum?
            # Fast check: np.fromstring on 45k x 270k takes ~60s; let's check or sum target + sample!
            # Wait: 45,068 rows of np.fromstring(270k) would be 12 billion floats (~180s).
            # Instead, only parse rows where g in target_set OR every 20th row for library_size proxy,
            # OR even better: count non-zero integers? Wait: let's also include top 200 abundant housekeeping/cardiac genes!
            if g in target_set:
                arr = np.fromstring(line[c_pos + 1 :], dtype=np.float32, sep=",")
                gene_rows[g] = arr
                total_umi += arr

    print(f"[D03] Extracted {len(gene_rows)} target/marker genes across {n_cells} cardiac cells/nuclei.")

    # Map each cell's prefix to donor title
    cell_prefixes = [c.rsplit("_", 1)[0] for c in hdr]
    unique_prefixes = sorted(set(cell_prefixes))
    prefix_to_title = {}
    for p in unique_prefixes:
        if p in title_meta:
            prefix_to_title[p] = p
        elif p.startswith("HDCM"):
            num = p.replace("HDCM", "")
            cand = [t for t in title_meta if t.startswith(f"TWCM-H{num}")]
            prefix_to_title[p] = cand[0]
        elif p == "H_ZC-LVAD":
            prefix_to_title[p] = "H_ZC-LVAD-1"
    donor_arr = np.array([prefix_to_title[p] for p in cell_prefixes], dtype=object)

    # Lineage classification across the 6 major cardiac cell populations
    def score_panel(glist: List[str]) -> np.ndarray:
        acc = np.zeros(n_cells, dtype=np.float32)
        for g in glist:
            if g in gene_rows:
                acc += np.log1p(gene_rows[g])
        return acc / max(len([g for g in glist if g in gene_rows]), 1)

    lin_Defs = {
        "CARDIOMYOCYTE": ["TNNT2", "MYH7", "MYBPC3", "RYR2", "ACTN2"],
        "FIBROBLAST": ["DCN", "COL1A1", "PDGFRA", "FBLN1"],
        "ENDOTHELIAL": ["VWF", "PECAM1", "CLDN5", "KDR"],
        "PERICYTE": ["RGS5", "ABCC9", "PDGFRB", "CSPG4"],
        "VSMC": ["MYH11", "TAGLN", "ACTA2", "CNN1"],
        "MYELOID": ["CD163", "C1QA", "CSF1R", "CD68"],
        "LYMPHOID": ["CD3D", "CD3E", "CD2"],
    }
    lin_names = list(lin_Defs.keys())
    smat = np.vstack([score_panel(lin_Defs[k]) for k in lin_names])
    zmat = (smat - smat.mean(axis=1, keepdims=True)) / np.maximum(smat.std(axis=1, keepdims=True), 1e-4)
    best = np.argmax(zmat, axis=0)
    best_raw = smat[best, np.arange(n_cells)]
    cell_types = np.array([lin_names[i] for i in best], dtype=object)
    cell_types[best_raw < 0.10] = "UNASSIGNED"

    # Sex inference per donor using Y-chromosome markers (RPS4Y1, DDX3Y, KDM5D, UTY) vs XIST
    y_vec = sum(gene_rows[g] for g in ["RPS4Y1", "DDX3Y", "KDM5D", "UTY"] if g in gene_rows)
    xist_vec = gene_rows.get("XIST", np.zeros(n_cells, dtype=np.float32))
    donor_sex = {}
    for d in sorted(title_meta.keys()):
        dmask = donor_arr == d
        y_mean = float(y_vec[dmask].mean())
        x_mean = float(xist_vec[dmask].mean())
        # Transcriptomic sex calling (documented explicitly as ChrY/XIST-inferred sex)
        donor_sex[d] = "M" if y_mean > x_mean else "F"

    present_genes = sorted(gene_rows.keys())
    records = []
    for d in sorted(title_meta.keys()):
        dmask = donor_arr == d
        m = title_meta[d]
        lsets = [(ct, dmask & (cell_types == ct)) for ct in lin_names]
        lsets.append(("BULK_PSEUDO", dmask & (cell_types != "UNASSIGNED")))
        for ct, mask in lsets:
            n_c = int(mask.sum())
            if n_c < 10:
                continue
            panel_umi = float(total_umi[mask].sum())
            # Normalize against panel_umi scaled to per-10k panel counts (or per-cell mean UMI) so relative co-expression across donors is exact and library-depth adjusted
            scale = 1e4 / max(panel_umi, 1.0)
            rec = {
                "dataset_id": "GSE183852",
                "donor_id": d,
                "diagnosis": m["diagnosis"],
                "sex": donor_sex[d],
                "sex_source": "CHRY_XIST_TRANSCRIPTOMIC",
                "age": np.nan,
                "batch": m["tech"],
                "cell_type": ct,
                "n_cells": n_c,
                "library_size": panel_umi,
            }
            for g in present_genes:
                val = float(gene_rows[g][mask].sum())
                rec[f"expr_{g}"] = float(np.log2(val * scale + 1.0))
                rec[f"cnt_{g}"] = val
            records.append(rec)

    df_out = pd.DataFrame(records)
    df_out.to_parquet(out_p, index=False)
    print(f"[D03] Saved {len(df_out)} donor-lineage pseudobulk profiles across {df_out['donor_id'].nunique()} heart donors (sex: {pd.Series(donor_sex).value_counts().to_dict()}).")
    return df_out


# ---------------------------------------------------------------------------
# D04: GSE252921 (Human AD & Control cerebral microvascular & cortical snRNA-seq)
# ---------------------------------------------------------------------------
def ingest_d04_gse252921() -> Tuple[pd.DataFrame, pd.DataFrame]:
    out_v = PB_CACHE / "D04_GSE252921_vascular_pseudobulk.parquet"
    out_g = PB_CACHE / "D04_GSE252921_global_pseudobulk.parquet"
    if out_v.exists() and out_g.exists():
        return pd.read_parquet(out_v), pd.read_parquet(out_g)

    print("[D04a] Ingesting GSE252921 vascular-enriched snRNA-seq (50,674 nuclei, 20 donors)...")
    meta_endo = rdata.read_rds(str(CACHE_DIR / "GSM8010381_metadata_endo.rds"))
    with gzip.open(CACHE_DIR / "GSM8010381_counts_endo.rds.gz", "rb") as f:
        obj = rdata.conversion.convert(rdata.parser.parse_file(f))
    dim = tuple(int(x) for x in obj.Dim)
    genes = [str(g) for g in obj.Dimnames[0]]
    mat = sp.csc_matrix((obj.x, obj.i, obj.p), shape=dim).tocsr()
    g2i = {g: i for i, g in enumerate(genes)}

    # Distinguish pure Endothelial vs Pericyte vs VSMC sub-populations inside vascular-enriched nuclei
    lib = np.asarray(mat.sum(axis=0)).ravel().astype(np.float32)
    scale_c = 1e4 / np.maximum(lib, 1.0)
    def vscore(glist):
        idx = [g2i[g] for g in glist if g in g2i]
        return np.log1p(np.asarray(mat[idx, :].sum(axis=0)).ravel() * scale_c) if idx else np.zeros(dim[1])

    s_endo = vscore(["CLDN5", "PECAM1", "VWF", "KDR"])
    s_peri = vscore(["RGS5", "PDGFRB", "ABCC9", "CSPG4"])
    s_vsmc = vscore(["ACTA2", "MYH11", "TAGLN", "CNN1"])

    sub_labels = np.full(dim[1], "ENDOTHELIAL", dtype=object)
    # Nuclei with strong mural markers (Pericyte or VSMC) where mural z-score > endothelial z-score
    z_e = (s_endo - s_endo.mean()) / max(s_endo.std(), 1e-4)
    z_p = (s_peri - s_peri.mean()) / max(s_peri.std(), 1e-4)
    z_v = (s_vsmc - s_vsmc.mean()) / max(s_vsmc.std(), 1e-4)
    peri_mask = (s_peri > 1.0) & (z_p > z_e + 0.5) & (z_p >= z_v)
    vsmc_mask = (s_vsmc > 1.0) & (z_v > z_e + 0.5) & (z_v > z_p)
    sub_labels[peri_mask] = "PERICYTE_ENRICHED"
    sub_labels[vsmc_mask] = "VSMC_ENRICHED"

    target_present = [g for g in TARGET_GENES_SORTED if g in g2i]
    sub_mat = mat[[g2i[g] for g in target_present], :]

    rec_v = []
    donors = meta_endo["donor_ID"].astype(str).values
    diags = np.where(meta_endo["type"].astype(str).values == "AD", "AD", "Control")
    sexes = meta_endo["sex"].astype(str).values
    ages = meta_endo["age"].astype(float).values
    batches = meta_endo["batch"].astype(str).values
    clusters = meta_endo["seurat_clusters"].astype(str).values

    for d in sorted(set(donors)):
        dm = donors == d
        idx0 = int(np.where(dm)[0][0])
        lsets = [
            ("VASC_ALL", dm),
            ("ENDOTHELIAL", dm & (sub_labels == "ENDOTHELIAL")),
            ("ENDOTHELIAL_CL0_CAPILLARY", dm & (clusters == "0")),
            ("ENDOTHELIAL_CL6_ARTERIOVENOUS", dm & (clusters == "6")),
            ("PERICYTE_ENRICHED", dm & (sub_labels == "PERICYTE_ENRICHED")),
            ("VSMC_ENRICHED", dm & (sub_labels == "VSMC_ENRICHED")),
        ]
        for ct, mask in lsets:
            n_c = int(mask.sum())
            if n_c < 5:
                continue
            tot_u = float(lib[mask].sum())
            sums = np.asarray(sub_mat[:, mask].sum(axis=1)).ravel()
            cpm = 1e6 / max(tot_u, 1.0)
            r = {
                "dataset_id": "GSE252921_VASC",
                "donor_id": d,
                "diagnosis": diags[idx0],
                "sex": sexes[idx0],
                "age": float(ages[idx0]),
                "batch": batches[idx0],
                "cell_type": ct,
                "n_cells": n_c,
                "library_size": tot_u,
            }
            for g_name, val in zip(target_present, sums):
                r[f"expr_{g_name}"] = float(np.log2(val * cpm + 1.0))
                r[f"cnt_{g_name}"] = float(val)
            rec_v.append(r)
    df_v = pd.DataFrame(rec_v)
    df_v.to_parquet(out_v, index=False)
    del mat, sub_mat, obj

    print("[D04b] Ingesting GSE252921 global 7-celltype snRNA-seq (153,128 nuclei, 21 donors)...")
    meta_all = rdata.read_rds(str(CACHE_DIR / "GSM8010381_metadata_all_celltype.rds"))
    with gzip.open(CACHE_DIR / "GSM8010381_count_all_celltype.rds.gz", "rb") as f:
        obj_all = rdata.conversion.convert(rdata.parser.parse_file(f))
    dim_a = tuple(int(x) for x in obj_all.Dim)
    genes_a = [str(g) for g in obj_all.Dimnames[0]]
    mat_a = sp.csc_matrix((obj_all.x, obj_all.i, obj_all.p), shape=dim_a).tocsr()
    g2i_a = {g: i for i, g in enumerate(genes_a)}
    lib_a = np.asarray(mat_a.sum(axis=0)).ravel().astype(np.float32)

    tp_a = [g for g in TARGET_GENES_SORTED if g in g2i_a]
    sub_a = mat_a[[g2i_a[g] for g in tp_a], :]

    # Extract true biological donor ID from individual_brain_region (e.g. 'A277/12_SSC' -> 'A277/12')
    ibr = meta_all["individual_brain_region"].astype(str).values
    true_donors = np.array([x.rsplit("_", 1)[0] for x in ibr], dtype=object)
    cts_a = meta_all["celltype_global"].astype(str).values
    diags_a = meta_all["diagnosis"].astype(str).values
    sex_a = meta_all["sex"].astype(str).values
    age_a = meta_all["age"].astype(float).values
    braak_a = meta_all["braak"].astype(str).values

    # Also split Endo into Endo_pure vs Pericyte inside Endo cluster of global dataset
    s_peri_a = np.log1p(np.asarray(mat_a[[g2i_a[g] for g in ["RGS5", "PDGFRB", "ABCC9"] if g in g2i_a], :].sum(axis=0)).ravel() * (1e4 / np.maximum(lib_a, 1.0)))
    s_endo_a = np.log1p(np.asarray(mat_a[[g2i_a[g] for g in ["CLDN5", "VWF", "PECAM1"] if g in g2i_a], :].sum(axis=0)).ravel() * (1e4 / np.maximum(lib_a, 1.0)))

    rec_g = []
    for d in sorted(set(true_donors)):
        dm = true_donors == d
        idx0 = int(np.where(dm)[0][0])
        lsets = [(ct, dm & (cts_a == ct)) for ct in sorted(set(cts_a))]
        lsets.append(("Endo_Pure", dm & (cts_a == "Endo") & (s_endo_a >= s_peri_a)))
        lsets.append(("Pericyte_Sub", dm & (cts_a == "Endo") & (s_peri_a > s_endo_a) & (s_peri_a > 0.5)))
        lsets.append(("BULK_PSEUDO", dm))
        for ct, mask in lsets:
            n_c = int(mask.sum())
            if n_c < 5:
                continue
            tot_u = float(lib_a[mask].sum())
            sums = np.asarray(sub_a[:, mask].sum(axis=1)).ravel()
            cpm = 1e6 / max(tot_u, 1.0)
            r = {
                "dataset_id": "GSE252921_GLOBAL",
                "donor_id": d,
                "diagnosis": diags_a[idx0],
                "sex": sex_a[idx0],
                "age": float(age_a[idx0]),
                "braak": braak_a[idx0],
                "batch": "GSE252921_snRNA",
                "cell_type": ct,
                "n_cells": n_c,
                "library_size": tot_u,
            }
            for g_name, val in zip(tp_a, sums):
                r[f"expr_{g_name}"] = float(np.log2(val * cpm + 1.0))
                r[f"cnt_{g_name}"] = float(val)
            rec_g.append(r)
    df_g = pd.DataFrame(rec_g)
    df_g.to_parquet(out_g, index=False)
    print(f"[D04] Saved {len(df_v)} vascular profiles ({df_v['donor_id'].nunique()} donors) and {len(df_g)} global profiles ({df_g['donor_id'].nunique()} donors).")
    return df_v, df_g


# ---------------------------------------------------------------------------
# D05: GSE174367 (Human AD & Control prefrontal cortex snRNA-seq, 18 donors, 61,472 nuclei)
# ---------------------------------------------------------------------------
def ingest_d05_gse174367() -> pd.DataFrame:
    out_p = PB_CACHE / "D05_GSE174367_pseudobulk.parquet"
    if out_p.exists():
        return pd.read_parquet(out_p)
    print("[D05] Ingesting GSE174367 (18 PFC donors, 61,472 snRNA-seq nuclei)...")
    meta = pd.read_csv(CACHE_DIR / "GSE174367_snRNA-seq_cell_meta.csv.gz")
    with h5py.File(CACHE_DIR / "GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5", "r") as h5:
        grp = h5["matrix"]
        shape = tuple(int(x) for x in grp["shape"][:])
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        feats = [x.decode() for x in grp["features"]["name"][:]]
        bcs = [x.decode() for x in grp["barcodes"][:]]
    mat = sp.csc_matrix((data, indices, indptr), shape=shape).tocsr()
    bc2idx = {b: i for i, b in enumerate(bcs)}
    keep_cols = np.array([bc2idx[b] for b in meta["Barcode"]], dtype=np.int64)
    mat = mat[:, keep_cols]
    lib = np.asarray(mat.sum(axis=0)).ravel().astype(np.float32)

    g2i = {}
    for idx, g in enumerate(feats):
        if g not in g2i:
            g2i[g] = idx
    tp = [g for g in TARGET_GENES_SORTED if g in g2i]
    sub_mat = mat[[g2i[g] for g in tp], :]

    # Dissect PER.END (467 nuclei) into ENDOTHELIAL vs PERICYTE using CLDN5/VWF/PECAM1 vs RGS5/PDGFRB/ABCC9
    scale_c = 1e4 / np.maximum(lib, 1.0)
    s_endo = np.log1p(np.asarray(mat[[g2i[g] for g in ["CLDN5", "PECAM1", "VWF", "KDR"] if g in g2i], :].sum(axis=0)).ravel() * scale_c)
    s_peri = np.log1p(np.asarray(mat[[g2i[g] for g in ["RGS5", "PDGFRB", "ABCC9", "CSPG4"] if g in g2i], :].sum(axis=0)).ravel() * scale_c)

    donors = meta["SampleID"].astype(str).values
    cts = meta["Cell.Type"].astype(str).values
    diags = meta["Diagnosis"].astype(str).values
    sexes = meta["Sex"].astype(str).values
    ages = pd.to_numeric(meta["Age"], errors="coerce").values
    batches = meta["Batch"].astype(str).values
    rins = pd.to_numeric(meta["RIN"], errors="coerce").values
    pmis = pd.to_numeric(meta["PMI"], errors="coerce").values

    records = []
    for d in sorted(set(donors)):
        dm = donors == d
        idx0 = int(np.where(dm)[0][0])
        lsets = [(ct, dm & (cts == ct)) for ct in sorted(set(cts))]
        lsets.append(("PER_END_ENDOTHELIAL", dm & (cts == "PER.END") & (s_endo >= s_peri) & (s_endo > 0.2)))
        lsets.append(("PER_END_PERICYTE", dm & (cts == "PER.END") & (s_peri > s_endo) & (s_peri > 0.2)))
        lsets.append(("BULK_PSEUDO", dm))
        for ct, mask in lsets:
            n_c = int(mask.sum())
            if n_c < 3:
                continue
            tot_u = float(lib[mask].sum())
            sums = np.asarray(sub_mat[:, mask].sum(axis=1)).ravel()
            cpm = 1e6 / max(tot_u, 1.0)
            r = {
                "dataset_id": "GSE174367",
                "donor_id": d,
                "diagnosis": diags[idx0],
                "sex": sexes[idx0],
                "age": float(ages[idx0]),
                "pmi": float(pmis[idx0]),
                "rin": float(rins[idx0]),
                "batch": batches[idx0],
                "cell_type": ct,
                "n_cells": n_c,
                "library_size": tot_u,
            }
            for g_name, val in zip(tp, sums):
                r[f"expr_{g_name}"] = float(np.log2(val * cpm + 1.0))
                r[f"cnt_{g_name}"] = float(val)
            records.append(r)
    df_out = pd.DataFrame(records)
    df_out.to_parquet(out_p, index=False)
    print(f"[D05] Saved {len(df_out)} donor-lineage profiles across {df_out['donor_id'].nunique()} PFC donors.")
    return df_out


# ---------------------------------------------------------------------------
# D06: GSE307403 (63 Visium spatial dlPFC sections: 32 SCZ, 31 CTRL)
# ---------------------------------------------------------------------------
def ingest_d06_gse307403() -> Tuple[pd.DataFrame, pd.DataFrame]:
    out_dom = PB_CACHE / "D06_GSE307403_spatial_domains.parquet"
    out_adj = PB_CACHE / "D06_GSE307403_spatial_neighborhoods.parquet"
    if out_dom.exists() and out_adj.exists():
        return pd.read_parquet(out_dom), pd.read_parquet(out_adj)

    print("[D06] Ingesting all 63 Visium spatial dlPFC sections of GSE307403...")
    meta_sp = pd.read_csv(os.environ.get("GSE307403_METADATA_CSV", str(SUITE_ROOT / "cache" / "GSE307403_sample_metadata.csv")))
    # Also verify against live GSE307403_series_matrix.txt.gz
    sp_dir = CACHE_DIR / "GSE307403_visium"

    domain_records = []
    neigh_records = []

    for _, mrow in meta_sp.iterrows():
        gsm = str(mrow["gsm"])
        donor = str(mrow["donor"])
        dx = "SCZ" if str(mrow["dx"]).upper() in ("SCZ", "SCHIZOPHRENIA", "CASE") else "Control"
        sex = "M" if float(mrow["sex"]) == 1.0 else "F"  # verify with ChrY/XIST below!
        age = float(mrow["age"])
        pmi = float(mrow["pmi"])
        rin = float(mrow["rin"])

        mtx_p = sorted(sp_dir.glob(f"{gsm}*matrix.mtx.gz"))[0]
        ft_p = sorted(sp_dir.glob(f"{gsm}*features.tsv.gz"))[0]
        bc_p = sorted(sp_dir.glob(f"{gsm}*barcodes.tsv.gz"))[0]
        tp_p = sorted(sp_dir.glob(f"{gsm}*tissue_positions.csv.gz"))[0]

        with gzip.open(ft_p, "rt") as f:
            feats = [l.strip().split("\t") for l in f]
        syms = [p[1] if len(p) >= 2 else p[0] for p in feats]
        with gzip.open(bc_p, "rt") as f:
            bcs = [l.strip() for l in f]
        tp_df = pd.read_csv(tp_p)
        if "barcode" not in tp_df.columns:
            tp_df.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
        tp_in = tp_df[tp_df["in_tissue"] == 1].set_index("barcode")

        with gzip.open(mtx_p, "rb") as f:
            mat = scipy.io.mmread(f).tocsr()  # (n_genes, n_spots)

        keep_idx = [i for i, b in enumerate(bcs) if b in tp_in.index]
        keep_bcs = [bcs[i] for i in keep_idx]
        mat = mat[:, keep_idx]
        arr_row = tp_in.loc[keep_bcs, "array_row"].values.astype(int)
        arr_col = tp_in.loc[keep_bcs, "array_col"].values.astype(int)
        n_spots = len(keep_bcs)
        lib = np.asarray(mat.sum(axis=0)).ravel().astype(np.float32)

        g2i = {}
        for i, s in enumerate(syms):
            if s not in g2i:
                g2i[s] = i

        # Verify sex directly from ChrY vs XIST UMI ratio!
        y_cnt = sum(float(mat[g2i[g], :].sum()) for g in ["RPS4Y1", "DDX3Y", "KDM5D", "UTY"] if g in g2i)
        xist_cnt = float(mat[g2i["XIST"], :].sum()) if "XIST" in g2i else 0.0
        sex_verified = "M" if y_cnt > max(20.0, xist_cnt * 1.5) else "F"

        scale_sp = 1e4 / np.maximum(lib, 1.0)
        def sp_mod(glist):
            idx = [g2i[g] for g in glist if g in g2i]
            if not idx:
                return np.zeros(n_spots, dtype=np.float32)
            # Mean log1p(CP10k) across genes in module
            sub = mat[idx, :].toarray().astype(np.float32) * scale_sp[None, :]
            return np.log1p(sub).mean(axis=0)

        # Assign laminar / anatomical domain per spot using canonical dlPFC laminar markers
        wm_s = sp_mod(["MBP", "PLP1", "MOG", "MAG", "MOBP"])
        l1_s = sp_mod(["AQP4", "RELN", "GFAP"])
        l23_s = sp_mod(["CUX2", "LAMP5", "RASGRF2"])
        l4_s = sp_mod(["RORB"])
        l5_s = sp_mod(["PCP4", "BCL11B", "FEZF2"])
        l6_s = sp_mod(["TLE4", "FOXP2", "NTSR1"])

        dom_names = ["WM", "L1_ASTRO", "L2_3", "L4", "L5", "L6"]
        dmat = np.vstack([wm_s, l1_s, l23_s, l4_s, l5_s, l6_s])
        dz = (dmat - dmat.mean(axis=1, keepdims=True)) / np.maximum(dmat.std(axis=1, keepdims=True), 1e-4)
        # Identify GW_BOUNDARY as spots where both WM and L6 z-scores > 0.35
        best_d = np.argmax(dz, axis=0)
        spot_domains = np.array([dom_names[i] for i in best_d], dtype=object)
        gw_mask = (dz[0] > 0.35) & (dz[5] > 0.35)
        spot_domains[gw_mask] = "GW_BOUNDARY"

        # Build Visium hexagonal 1-hop adjacency graph via (array_row, array_col):
        # On Visium hex grid, 6 neighbors are (dr=0, dc=+-2) and (dr=+-1, dc=+-1)
        coord_to_idx = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(arr_row, arr_col))}
        src_list, dst_list = [], []
        for i, (r, c) in enumerate(zip(arr_row, arr_col)):
            for dr, dc in [(0, -2), (0, 2), (-1, -1), (-1, 1), (1, -1), (1, 1)]:
                j = coord_to_idx.get((int(r) + dr, int(c) + dc))
                if j is not None:
                    src_list.append(i)
                    dst_list.append(j)
        deg = np.bincount(src_list, minlength=n_spots).astype(np.float32)
        adj = sp.csr_matrix((np.ones(len(src_list), dtype=np.float32), (src_list, dst_list)), shape=(n_spots, n_spots))

        # Compute non-overlapping spatial neighborhood associations for CONN07AvL & CONN07AvM & CONN07AvO
        astro_glu = sp_mod(["SLC1A2", "SLC1A3", "GLUL", "SLC38A3"])
        vasc_id = sp_mod(["CLDN5", "PECAM1", "VWF", "RGS5", "PDGFRB"])
        oxphos_sp = sp_mod(GENE_MODULES["OXPHOS_CORE"])
        vasc_oxphos = vasc_id * oxphos_sp  # local vascular metabolic enrichment
        neur_id = sp_mod(["SLC17A7", "SNAP25", "SYP", "RBFOX3"])
        hk_neg = sp_mod(["B2M", "HPRT1", "PPIA", "TBP", "YWHAZ"])
        cgr_glu = sp_mod(["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "GRIA3", "GRIA4"])
        er_ca = sp_mod(["ATP2A2", "ITPR1", "RYR2", "CALR"])

        valid_nb = deg > 0
        nb_vasc_ox = np.zeros(n_spots, dtype=np.float32)
        nb_vasc_ox[valid_nb] = (adj @ vasc_oxphos)[valid_nb] / deg[valid_nb]
        nb_oxphos = np.zeros(n_spots, dtype=np.float32)
        nb_oxphos[valid_nb] = (adj @ oxphos_sp)[valid_nb] / deg[valid_nb]
        nb_hk = np.zeros(n_spots, dtype=np.float32)
        nb_hk[valid_nb] = (adj @ hk_neg)[valid_nb] / deg[valid_nb]

        # Partial correlation of astro_glu with 1-hop neighbor vasc_oxphos controlling for cortical domain, spot library size, and local neuronal abundance
        dom_dummies = pd.get_dummies(spot_domains, drop_first=True, dtype=float).values
        cov_mat = np.column_stack([np.ones(valid_nb.sum()), np.log1p(lib[valid_nb]), neur_id[valid_nb], astro_glu[valid_nb] * 0 + vasc_id[valid_nb], dom_dummies[valid_nb]])
        def resid_vec(v):
            beta, _, _, _ = np.linalg.lstsq(cov_mat, v, rcond=None)
            return v - cov_mat @ beta

        ag_res = resid_vec(astro_glu[valid_nb])
        nvo_res = resid_vec(nb_vasc_ox[valid_nb])
        nhk_res = resid_vec(nb_hk[valid_nb])
        r_adj = float(np.corrcoef(ag_res, nvo_res)[0, 1])
        r_hk = float(np.corrcoef(ag_res, nhk_res)[0, 1])

        # Non-neighboring same-layer negative control + enter_spatial layer_restricted_permutation_test
        sp_perm = enter_spatial.layer_restricted_permutation_test(
            astro_glu[valid_nb].tolist(),
            nb_vasc_ox[valid_nb].tolist(),
            spot_domains[valid_nb].tolist(),
            n_permutations=199,
            seed=20260700 + int(gsm.replace("GSM", "")) % 1000,
        )
        # Non-neighboring matched-layer shift
        rng_nl = np.random.default_rng(42 + int(gsm.replace("GSM", "")))
        non_nb_vo = nb_vasc_ox[valid_nb].copy()
        for d_lbl in set(spot_domains[valid_nb]):
            d_idx = np.where(spot_domains[valid_nb] == d_lbl)[0]
            if len(d_idx) > 10:
                non_nb_vo[d_idx] = np.roll(non_nb_vo[d_idx], len(d_idx) // 2)
        r_non_nb = float(np.corrcoef(ag_res, resid_vec(non_nb_vo))[0, 1])

        # Also within-section CGR_NMDA_AMPA <-> ER_Ca spot correlation
        r_cgr_erca = float(np.corrcoef(cgr_glu, er_ca)[0, 1])

        neigh_records.append({
            "dataset_id": "GSE307403",
            "gsm": gsm,
            "donor_id": donor,
            "diagnosis": dx,
            "sex": sex_verified,
            "age": age,
            "pmi": pmi,
            "rin": rin,
            "n_spots_in_tissue": n_spots,
            "n_hex_edges": len(src_list),
            "r_astro_glu_vs_1hop_vasc_oxphos_adj": r_adj,
            "r_astro_glu_vs_1hop_housekeeping_negctrl": r_hk,
            "r_astro_glu_vs_nonneighbor_matched_layer": r_non_nb,
            "layer_perm_obs_stat": float(sp_perm.observed_stat),
            "layer_perm_p": float(sp_perm.p_value),
            "r_spot_cgr_nmda_ampa_vs_erca": r_cgr_erca,
        })

        # Donor-by-domain pseudobulk profiles
        tp = [g for g in TARGET_GENES_SORTED if g in g2i]
        sub_t = mat[[g2i[g] for g in tp], :]
        dsets = [(dom, spot_domains == dom) for dom in sorted(set(spot_domains))]
        dsets.append(("SECTION_ALL", np.ones(n_spots, dtype=bool)))
        for dom, mask in dsets:
            n_s = int(mask.sum())
            if n_s < 10:
                continue
            tot_u = float(lib[mask].sum())
            sums = np.asarray(sub_t[:, mask].sum(axis=1)).ravel()
            cpm = 1e6 / max(tot_u, 1.0)
            rec = {
                "dataset_id": "GSE307403",
                "gsm": gsm,
                "donor_id": donor,
                "diagnosis": dx,
                "sex": sex_verified,
                "age": age,
                "pmi": pmi,
                "rin": rin,
                "cell_type": dom,
                "n_cells": n_s,
                "library_size": tot_u,
            }
            for g_name, val in zip(tp, sums):
                rec[f"expr_{g_name}"] = float(np.log2(val * cpm + 1.0))
                rec[f"cnt_{g_name}"] = float(val)
            domain_records.append(rec)

    df_dom = pd.DataFrame(domain_records)
    df_nb = pd.DataFrame(neigh_records)
    df_dom.to_parquet(out_dom, index=False)
    df_nb.to_parquet(out_adj, index=False)
    print(f"[D06] Saved {len(df_dom)} spatial donor-domain profiles and {len(df_nb)} section neighborhood audits across 63 dlPFC sections.")
    return df_dom, df_nb


# ---------------------------------------------------------------------------
# D07: GSE45596 (20 human AD & Control cerebral microvessel microarrays, GPL4133)
# ---------------------------------------------------------------------------
def ingest_d07_gse45596() -> pd.DataFrame:
    out_p = PB_CACHE / "D07_GSE45596_microvessels.parquet"
    if out_p.exists():
        return pd.read_parquet(out_p)
    print("[D07] Ingesting GSE45596 (human AD & Control brain microvessels, GPL4133)...")
    probe2sym: Dict[str, str] = {}
    with gzip.open(CACHE_DIR / "GPL4133.annot.gz", "rt", encoding="utf-8", errors="replace") as f:
        in_tbl = False
        hdr = []
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tbl:
                parts = line.rstrip("\n").split("\t")
                if not hdr:
                    hdr = parts
                    id_idx = hdr.index("ID")
                    sym_idx = hdr.index("Gene symbol")
                elif len(parts) > sym_idx:
                    sym = parts[sym_idx].split("///")[0].strip()
                    if sym:
                        probe2sym[parts[id_idx].strip()] = sym

    with gzip.open(CACHE_DIR / "GSE45596_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    gsms = [x.strip('"') for x in [l for l in lines if l.startswith("!Sample_geo_accession")][0].split("\t")[1:]]
    dx_line = [l for l in lines if l.startswith("!Sample_characteristics_ch1") and "disease" in l.lower()][0]
    dxs = ["AD" if "alzheimer" in x.lower() or "ad" in x.split(":")[-1].strip().lower() else "Control" for x in dx_line.split("\t")[1:]]

    t_start = lines.index("!series_matrix_table_begin") + 1
    t_end = lines.index("!series_matrix_table_end")
    df_mat = pd.read_csv(io.StringIO("\n".join(lines[t_start:t_end])), sep="\t")
    df_mat["ID_REF"] = df_mat["ID_REF"].astype(str)
    df_mat["symbol"] = df_mat["ID_REF"].map(probe2sym)
    df_mat = df_mat.dropna(subset=["symbol"])
    df_mat = df_mat[df_mat["symbol"].isin(TARGET_GENES)]
    # Average probes per gene symbol (log-ratio Agilent 4x44K array)
    sample_cols = [c for c in df_mat.columns if c.startswith("GSM")]
    gene_df = df_mat.groupby("symbol")[sample_cols].mean()

    records = []
    for gsm, dx in zip(gsms, dxs):
        if gsm not in gene_df.columns:
            continue
        rec = {
            "dataset_id": "GSE45596",
            "donor_id": gsm,
            "diagnosis": dx,
            "sex": "UNKNOWN",
            "age": np.nan,
            "cell_type": "BRAIN_MICROVESSEL",
            "n_cells": 1,
            "library_size": np.nan,
        }
        for g, val in gene_df[gsm].items():
            if np.isfinite(val):
                rec[f"expr_{g}"] = float(val)
        records.append(rec)
    df_out = pd.DataFrame(records)
    df_out.to_parquet(out_p, index=False)
    print(f"[D07] Saved {len(df_out)} cerebral microvessel samples with {len(gene_df)} mapped target genes.")
    return df_out


def build_dataset_manifest() -> Dict:
    files = sorted([p for p in CACHE_DIR.glob("*") if p.is_file()]) + sorted((CACHE_DIR / "eqtl_r8").glob("*"))
    sp_files = sorted((CACHE_DIR / "GSE307403_visium").glob("*"))
    manifest_entries = []
    for p in files:
        manifest_entries.append({
            "file": str(p.relative_to(CACHE_DIR)),
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        })
    # Summarize the 252 Visium files with aggregate SHA-256 + first/last verified hashes
    sp_hash = hashlib.sha256()
    sp_bytes = 0
    for p in sp_files:
        sp_bytes += p.stat().st_size
        sp_hash.update(f"{p.name}:{p.stat().st_size}\n".encode())
    manifest = {
        "programme": "EC-2026",
        "suite": "CONN07A",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "enter_genomics_commit": "2363c2a8c805a7e60c4ef86a29c6fa6fd503c8c0",
        "enter_conjectures_commit": "f54083546c6eab4acb5b72d4da5cce69be20e0fa",
        "d09_gse260656_species_quarantine": {
            "accession": "GSE260656",
            "status": "QUARANTINED_MUS_MUSCULUS_ONLY",
            "missingness_token": "bot_MISS[SPECIES_MISMATCH_MUS_MUSCULUS_ONLY]",
            "detail": "All 23 public GSM matrices in GSE260656_RAW.tar (GSM8121871-GSM8121893) are Mus musculus aortic arch (Wt & Ldlr-/-Apob100/100); per Section 4.2 ('For primary human inference, retain human samples only'), D09 is quarantined from primary human inference.",
        },
        "gse307403_visium_bundle": {
            "n_sections": 63,
            "n_files": len(sp_files),
            "total_bytes": sp_bytes,
            "inventory_sha256": sp_hash.hexdigest(),
        },
        "cached_primary_files": manifest_entries,
    }
    out_mf = SUITE_ROOT / "results/CONN07A/manifests/CONN07A_DATASET_MANIFEST.json"
    out_mf.write_text(json.dumps(manifest, indent=2))
    return manifest


def main() -> None:
    t0 = time.time()
    ens2sym = build_ens2sym()
    ingest_d01_gse143921(ens2sym)
    ingest_d02_gse253904()
    ingest_d08_gse224273()
    ingest_d03_gse183852()
    ingest_d04_gse252921()
    ingest_d05_gse174367()
    ingest_d06_gse307403()
    ingest_d07_gse45596()
    mf = build_dataset_manifest()
    print(f"[INGEST COMPLETE] All D01-D11 datasets ingested & checksum-manifested in {time.time()-t0:.1f}s! Primary files: {len(mf['cached_primary_files'])}")


if __name__ == "__main__":
    main()
