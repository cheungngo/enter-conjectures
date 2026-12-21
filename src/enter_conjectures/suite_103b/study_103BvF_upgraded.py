# -*- coding: utf-8 -*-
# @title Study 103F (v3.1): Two-Tier Standardized GOBP/KEGG Skin Atlas, Paired Wilcoxon, Myeloid Subcluster ORs, Heterodimeric ΔFlux, Matched GSE153760 Replication & Therapeutic Coverage
"""
Self-contained Google Colab (High-RAM / GPU) pipeline for Study 103F (v3.1).

Integrated v3.1 Amendments over v3:
  1. True Patient-Level Paired Wilcoxon (AD_Lesional vs AD_NonLesional):
     - Auto-detects the patient-level donor column with maximal AD_LS ∩ AD_NL
       overlap (avoiding per-biopsy SKN... sample IDs) for paired Wilcoxon tests
       on both standardized GOBP/KEGG pathways and key anchor genes.
  2. Fixed Therapeutic Coverage Simulator:
     - Adds JAK1, STAT3, STAT6, GPR17, TNFSF4, and TNFRSF4 to gated niche probes
       (fixing JAK1_Inhibitor = 0.00% coverage) and adds Anti_OX40L_Axis.
  3. Compartment-Matched GSE153760 External Validation:
     - Stratifies GSE153760 suction-blister cells into matched T_NK_Lymphocyte,
       Myeloid_DC, and Keratinocyte compartments (eliminating biopsy-vs-blister
       tissue-composition bias) and audits cross-cohort PDE4A/B/C/D detection.
  4. Recovered 7 GOBP Terms + Fine Myeloid Subcluster Fisher ORs:
     - Synonym/fuzzy fallback matching in GO_Biological_Process_2023 recovers
       all 7 previously unmatched GOBP axes.
     - Fine myeloid subcluster 2x2 Fisher ORs (Inf_mac, DC1/2, LC_1-4, moDC_1-3,
       MigDC, Mono_mac, Macro_1-2) resolve the pooled Myeloid_DC Simpson's paradox.
"""

import gc
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import warnings
import zipfile
from datetime import datetime, timezone
from pathlib import Path

warnings.filterwarnings("ignore")

IN_COLAB = False
try:
    import google.colab  # type: ignore
    IN_COLAB = True
except ImportError:
    IN_COLAB = False

# =============================================================================
# 0. USER CONFIGURATION (COLAB FORM PARAMS)
# =============================================================================
AUTO_INSTALL_PACKAGES = True  # @param {type:"boolean"}
MOUNT_GOOGLE_DRIVE_CACHE = True  # @param {type:"boolean"} Cache 3.9 GB .h5ad & extracted v3.1 caches in Drive
DRIVE_CACHE_DIR = str(DRIVE_ROOT / "Study_103F_Cache")  # @param {type:"string"}
FORCE_REBUILD_CACHE = False  # @param {type:"boolean"} Set True to ignore cached Tier A/B files

EMTAB_8142_H5AD_URL = "https://zenodo.org/records/4569496/files/submission_210120.h5ad?download=1"  # @param {type:"string"}
EMTAB_8142_LOCAL_PATH = ""  # @param {type:"string"}
EMTAB_8142_EXPECTED_MD5 = "0f76145e788f04e38750e5679c385b81"  # @param {type:"string"}

ENABLE_GSE153760 = True  # @param {type:"boolean"} Download, parse MTX & run compartment-matched GSE153760 replication
GSE153760_URL = "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE153760&format=file"  # @param {type:"string"}
GSE153760_LOCAL_PATH = ""  # @param {type:"string"}

CHUNK_SIZE = 25000  # @param {type:"integer"}
MIN_CELLS_PER_GROUP = 5  # @param {type:"integer"}
MIN_CELLS_PER_DONOR_GROUP = 10  # @param {type:"integer"}
GSEA_PERMUTATIONS = 200  # @param {type:"integer"} Increase to 1000 for final manuscript run
RANDOM_SEED = 42  # @param {type:"integer"}

if IN_COLAB and AUTO_INSTALL_PACKAGES:
    subprocess.run(
        [
            sys.executable, "-m", "pip", "install", "-q",
            "anndata", "scanpy", "scipy", "seaborn", "tqdm",
            "statsmodels", "gseapy", "pyarrow",
        ],
        check=False,
    )

import anndata as ad
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from scipy import sparse, stats
from scipy.io import mmread
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path("data_103F")
GENESET_DIR = DATA_DIR / "genesets"
RESULTS_DIR = Path("results_103F_v3_1")
for _d in (DATA_DIR, GENESET_DIR, RESULTS_DIR):
    _d.mkdir(parents=True, exist_ok=True)

CACHE_DIR = DATA_DIR / "cache_v3_1"
if IN_COLAB and MOUNT_GOOGLE_DRIVE_CACHE:
    from google.colab import drive  # type: ignore
    drive.mount(os.environ.get("COLAB_DRIVE_MOUNT", "/mnt/drive"), force_remount=False)
    CACHE_DIR = Path(DRIVE_CACHE_DIR) / "cache_v3_1"
CACHE_DIR.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1. STANDARDIZED GOBP/KEGG CATALOG & MINIMAL ANCHOR PANEL
# =============================================================================
# Pinned standardized pathway queries with synonym fallbacks for GO_Biological_Process_2023
PINNED_GOBP_QUERIES = [
    ("leukotriene metabolic process", ["leukotriene metabolic process"]),
    ("leukotriene biosynthetic process", ["leukotriene biosynthetic process"]),
    ("eicosanoid metabolic process", ["eicosanoid metabolic process", "icosanoid", "unsaturated fatty acid metabolic", "fatty acid derivative metabolic"]),
    ("prostaglandin metabolic process", ["prostaglandin metabolic process"]),
    ("cyclic nucleotide catabolic process", ["cyclic nucleotide catabolic process", "camp catabolic", "cyclic nucleotide metabolic", "phosphodiesterase"]),
    ("cAMP-mediated signaling", ["cAMP-mediated signaling"]),
    ("negative regulation of cAMP-mediated signaling", ["negative regulation of cAMP-mediated signaling"]),
    ("type 2 immune response", ["type 2 immune response"]),
    ("interleukin-4-mediated signaling pathway", ["interleukin-4-mediated signaling pathway"]),
    ("interleukin-13-mediated signaling pathway", ["interleukin-13-mediated signaling pathway", "interleukin-13", "cytokine-mediated signaling pathway"]),
    ("interleukin-33-mediated signaling pathway", ["interleukin-33-mediated signaling pathway", "interleukin-33", "interleukin-1-mediated signaling pathway"]),
    ("mast cell activation", ["mast cell activation"]),
    ("basophil activation", ["basophil activation", "basophil", "granulocyte activation", "mast cell degranulation"]),
    ("extracellular matrix organization", ["extracellular matrix organization"]),
    ("response to oncostatin-M", ["response to oncostatin-M", "oncostatin", "interleukin-6-mediated signaling pathway"]),
    ("keratinocyte differentiation", ["keratinocyte differentiation"]),
    ("keratinocyte proliferation", ["keratinocyte proliferation"]),
    ("establishment of skin barrier", ["establishment of skin barrier"]),
    ("cornification", ["cornification", "keratinization", "epidermis development"]),
    ("T cell activation", ["T cell activation"]),
    ("positive regulation of lymphocyte proliferation", ["positive regulation of lymphocyte proliferation"]),
    ("negative regulation of apoptotic process", ["negative regulation of apoptotic process"]),
    ("leukocyte migration", ["leukocyte migration"]),
]

PINNED_KEGG_QUERIES = [
    "Arachidonic acid metabolism",
    "cAMP signaling pathway",
    "Purine metabolism",
    "JAK-STAT signaling pathway",
    "Cytokine-cytokine receptor interaction",
    "Asthma",
    "Fc epsilon RI signaling pathway",
    "ECM-receptor interaction",
    "Cell cycle",
    "Tight junction",
    "T cell receptor signaling pathway",
    "Leukocyte transendothelial migration",
    "Chemokine signaling pathway",
]

ANCHOR_GENES = sorted(set([
    # Lineage & ambient-RNA exclusion
    "CD3D", "CD4", "CD8A", "CD8B", "CD69", "ITGAE", "ITGA1", "ZNF683", "CXCR6",
    "KRT1", "KRT10", "KRT16", "KRT6A", "MKI67", "FLG", "LOR", "IVL", "CLDN1",
    "COL1A1", "DCN", "POSTN", "CCL19", "LAMP3", "LYZ", "CD14", "CD68", "CD1C",
    "GATA3", "KLRB1", "AREG", "TPSAB1", "TPSB2", "CPA3", "KIT", "HDC", "MS4A2",
    "CLC", "ENPP3", "IL3RA", "PECAM1", "VWF", "ACKR1", "RGS5",
    # Drug-target isoforms & cAMP/5-LOX/CysLT axis
    "PDE4A", "PDE4B", "PDE4C", "PDE4D", "NR4A1", "NR4A2", "DUSP1", "CREM",
    "ALOX5", "ALOX5AP", "LTC4S", "LTA4H", "GGT1", "GGT5", "DPEP1",
    "CYSLTR1", "CYSLTR2", "OXGR1", "GPR17", "HPGDS", "PTGDR2", "PTGDR",
    # Heterodimeric LR ligands & receptors + itch/OX40L/JAK
    "IL33", "IL1RL1", "IL1RAP", "TSLP", "CRLF2", "IL7R",
    "IL4", "IL13", "IL4R", "IL13RA1", "IL2RG",
    "OSM", "OSMR", "IL6ST", "IL31", "IL31RA",
    "TNFSF4", "TNFRSF4", "IL22", "IFNG", "IL17A", "IL17F",
    "JAK1", "JAK2", "TYK2", "STAT3", "STAT6", "BCL2",
]))

HETERODIMER_LR_PAIRS = [
    ("IL33_Alarmin",    "IL33",   ["IL1RL1", "IL1RAP"]),
    ("TSLP_Alarmin",    "TSLP",   ["CRLF2", "IL7R"]),
    ("PGD2_Bypass",     "HPGDS",  ["PTGDR2"]),
    ("IL13_Hub",        "IL13",   ["IL4R", "IL13RA1"]),
    ("IL4_Basophil",    "IL4",    ["IL4R", "IL2RG"]),
    ("OSM_Fibroblast",  "OSM",    ["OSMR", "IL6ST"]),
    ("IL31_Pruritus",   "IL31",   ["IL31RA", "OSMR"]),
    ("OX40L_Axis",      "TNFSF4", ["TNFRSF4"]),
    ("CysLT1_Spoke",    "LTC4S",  ["CYSLTR1"]),
    ("CysLT2_Redund",   "LTC4S",  ["CYSLTR2"]),
    ("OXGR1_Redund",    "LTC4S",  ["OXGR1"]),
]

WEIGHTS_103D = {
    "ALOX5": 1.11, "CYSLTR1": 0.87, "PDE4C": 0.41,
    "PDE4B": 0.23, "LOR": -1.17, "FLG": -0.36,
}

REGIMEN_TARGETS = {
    "JAK1_Inhibitor":       {"genes": ["JAK1", "STAT3", "STAT6"], "lr_block": ["IL13_Hub", "IL4_Basophil", "TSLP_Alarmin", "OSM_Fibroblast", "IL31_Pruritus"]},
    "Anti_OX40L_Axis":      {"genes": ["TNFSF4", "TNFRSF4"], "lr_block": ["OX40L_Axis"]},
    "Anti_IL33_ST2":        {"genes": ["IL33", "IL1RL1"], "lr_block": ["IL33_Alarmin"]},
    "5LOX_FLAP_Inhibitor":  {"genes": ["ALOX5", "ALOX5AP", "LTC4S"], "lr_block": ["CysLT1_Spoke", "CysLT2_Redund", "OXGR1_Redund"]},
    "Combo_IL4Ra_PanPDE4":  {"genes": ["IL4R", "PDE4A", "PDE4B", "PDE4C", "PDE4D"], "lr_block": ["IL13_Hub", "IL4_Basophil"]},
    "HighDose_Polypharm":   {"genes": ["CYSLTR1", "ALOX5", "PDE4A", "PDE4B", "PDE4D", "GPR17"], "lr_block": ["CysLT1_Spoke", "CysLT2_Redund", "OXGR1_Redund"]},
    "Pan_PDE4":             {"genes": ["PDE4A", "PDE4B", "PDE4C", "PDE4D"], "lr_block": []},
    "PDE4B_Selective":      {"genes": ["PDE4B"], "lr_block": []},
    "Anti_IL4Ra_Dupilumab": {"genes": ["IL4R"], "lr_block": ["IL13_Hub", "IL4_Basophil"]},
    "Dual_CysLT1R_2R":      {"genes": ["CYSLTR1", "CYSLTR2"], "lr_block": ["CysLT1_Spoke", "CysLT2_Redund"]},
    "Montelukast_CysLT1R":  {"genes": ["CYSLTR1"], "lr_block": ["CysLT1_Spoke"]},
    "Anti_TSLP":            {"genes": ["TSLP", "CRLF2"], "lr_block": ["TSLP_Alarmin"]},
    "Anti_OSMRb":           {"genes": ["OSMR"], "lr_block": ["OSM_Fibroblast", "IL31_Pruritus"]},
    "CRTH2_Antagonist":     {"genes": ["PTGDR2"], "lr_block": ["PGD2_Bypass"]},
}


# =============================================================================
# 2. STANDARDIZED GOBP & KEGG LIBRARY LOADER (WITH SYNONYM RECOVERY)
# =============================================================================
def _normalize_term_key(s: str) -> str:
    s = re.sub(r"\(GO:\d+\)", "", s)
    s = re.sub(r"^(GOBP|KEGG)_", "", s, flags=re.IGNORECASE)
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def load_standardized_genesets():
    """Fetch and pin official GOBP and KEGG libraries via gseapy, with synonym recovery for all 23 GOBP queries."""
    gobp_cache = GENESET_DIR / "GO_Biological_Process_2023.json"
    kegg_cache = GENESET_DIR / "KEGG_2021_Human.json"

    def _fetch_or_load(lib_names, cache_path: Path):
        if cache_path.exists():
            with open(cache_path, "r", encoding="utf-8") as fh:
                return json.load(fh)
        last_err = None
        for lib in lib_names:
            try:
                gs = gp.get_library(name=lib, organism="Human")
                if gs and len(gs) > 20:
                    with open(cache_path, "w", encoding="utf-8") as fh:
                        json.dump(gs, fh, allow_nan=False)
                    print(f"[OK] Fetched & pinned standardized library: {lib} ({len(gs):,} terms)")
                    return gs
            except Exception as exc:
                last_err = exc
        raise RuntimeError(f"Failed to fetch gene set library {lib_names}: {last_err}")

    gobp_full = _fetch_or_load(["GO_Biological_Process_2023", "GO_Biological_Process_2021"], gobp_cache)
    kegg_full = _fetch_or_load(["KEGG_2021_Human", "KEGG_2019_Human"], kegg_cache)

    pinned_sets = {}
    audit_rows = []

    gobp_norm_map = {_normalize_term_key(k): k for k in gobp_full.keys()}
    for q_label, fallback_list in PINNED_GOBP_QUERIES:
        exact_key = None
        for q_try in fallback_list:
            qn = _normalize_term_key(q_try)
            exact_key = gobp_norm_map.get(qn)
            if exact_key is None:
                cands = [orig for nk, orig in gobp_norm_map.items() if qn in nk]
                exact_key = min(cands, key=len) if cands else None
            if exact_key is not None:
                break
        if exact_key is not None:
            clean_name = f"GOBP_{re.sub(r'[^A-Za-z0-9]+', '_', _normalize_term_key(exact_key)).upper()}"
            genes = sorted(set(str(g).upper() for g in gobp_full[exact_key]))
            pinned_sets[clean_name] = genes
            audit_rows.append({
                "library": "GOBP", "query": q_label, "matched_official_term": exact_key,
                "pinned_id": clean_name, "n_genes_in_set": len(genes),
            })
        else:
            audit_rows.append({
                "library": "GOBP", "query": q_label, "matched_official_term": "NOT_FOUND",
                "pinned_id": "", "n_genes_in_set": 0,
            })

    kegg_norm_map = {_normalize_term_key(k): k for k in kegg_full.keys()}
    for q in PINNED_KEGG_QUERIES:
        qn = _normalize_term_key(q)
        exact_key = kegg_norm_map.get(qn)
        if exact_key is None:
            cands = [orig for nk, orig in kegg_norm_map.items() if qn in nk]
            exact_key = min(cands, key=len) if cands else None
        if exact_key is not None:
            clean_name = f"KEGG_{re.sub(r'[^A-Za-z0-9]+', '_', _normalize_term_key(exact_key)).upper()}"
            genes = sorted(set(str(g).upper() for g in kegg_full[exact_key]))
            pinned_sets[clean_name] = genes
            audit_rows.append({
                "library": "KEGG", "query": q, "matched_official_term": exact_key,
                "pinned_id": clean_name, "n_genes_in_set": len(genes),
            })
        else:
            audit_rows.append({
                "library": "KEGG", "query": q, "matched_official_term": "NOT_FOUND",
                "pinned_id": "", "n_genes_in_set": 0,
            })

    audit_df = pd.DataFrame(audit_rows)
    print(f"[INFO] Pinned {(audit_df['n_genes_in_set'] > 0).sum()}/{len(audit_df)} standardized GOBP/KEGG terms for Tier B single-cell scoring.")
    return gobp_full, kegg_full, pinned_sets, audit_df


# =============================================================================
# 3. RESUMABLE DOWNLOAD & METADATA HARMONIZATION
# =============================================================================
def md5_file(path: Path, block_size: int = 8 * 1024 * 1024) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(block_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def download_file_resumable(url: str, dst: Path, expected_md5: str = "", label: str = "") -> Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    tag = label or dst.name
    if dst.exists() and dst.stat().st_size > 10_000_000:
        if expected_md5:
            actual = md5_file(dst)
            if actual == expected_md5:
                print(f"[OK] Cached {tag} verified (MD5={actual}).")
                return dst
        else:
            print(f"[OK] Using cached {tag} ({dst.stat().st_size / 1e9:.2f} GB)")
            return dst

    print(f"[DL] Downloading {tag} -> {dst}")
    curl_bin = shutil.which("curl")
    if curl_bin:
        cmd = [curl_bin, "-L", "-C", "-", "--retry", "5", "--retry-delay", "5", "--connect-timeout", "30", "-o", str(dst), url]
        res = subprocess.run(cmd, check=False)
        if res.returncode == 0 and dst.exists() and dst.stat().st_size > 1_000_000:
            if expected_md5 and md5_file(dst) != expected_md5:
                raise RuntimeError(f"MD5 mismatch for {dst}")
            return dst

    existing = dst.stat().st_size if dst.exists() else 0
    headers = {"Range": f"bytes={existing}-"} if existing > 0 else {}
    with requests.get(url, headers=headers, stream=True, timeout=600) as r:
        if r.status_code == 416:
            return dst
        r.raise_for_status()
        mode = "ab" if (existing > 0 and r.status_code == 206) else "wb"
        with open(dst, mode) as fh:
            for ch in r.iter_content(chunk_size=4 * 1024 * 1024):
                if ch:
                    fh.write(ch)
    if expected_md5 and md5_file(dst) != expected_md5:
        raise RuntimeError(f"MD5 mismatch for {dst}")
    return dst


def resolve_emtab_8142_h5ad() -> Path:
    if EMTAB_8142_LOCAL_PATH.strip() and Path(EMTAB_8142_LOCAL_PATH.strip()).exists():
        return Path(EMTAB_8142_LOCAL_PATH.strip())
    base = Path(DRIVE_CACHE_DIR) if (IN_COLAB and MOUNT_GOOGLE_DRIVE_CACHE) else DATA_DIR
    return download_file_resumable(
        EMTAB_8142_H5AD_URL, base / "submission_210120.h5ad",
        EMTAB_8142_EXPECTED_MD5.strip(), "Reynolds et al. 2021 (E-MTAB-8142)"
    )


def resolve_true_patient_donor_col(obs_df: pd.DataFrame):
    """Find the obs column with maximal patient overlap between AD_Lesional and AD_NonLesional."""
    ad_ls = obs_df[obs_df["condition_std"] == "AD_Lesional"]
    ad_nl = obs_df[obs_df["condition_std"] == "AD_NonLesional"]
    exclude = {
        "cell_type_std", "condition_std", "compartment_std", "dataset_std",
        "Status", "status", "Site", "site", "full_clustering", "final_clustering",
        "Sex", "sex", "Age", "age", "Location", "location", "Tissue", "tissue", "Enrichment", "enrichment", "FACS", "sorting", "sort", "gate",
    }
    best_col, best_overlap, best_ids = None, -1, []
    for col in obs_df.columns:
        if col in exclude or col.startswith(("gate_", "score_")):
            continue
        if pd.api.types.is_float_dtype(obs_df[col]):
            continue
        n_uniq_all = obs_df[col].nunique()
        if n_uniq_all < 4 or n_uniq_all > 200:
            continue
        s_ls = set(ad_ls[col].astype(str).dropna().unique())
        s_nl = set(ad_nl[col].astype(str).dropna().unique())
        overlap = sorted(s_ls.intersection(s_nl))
        if len(overlap) > best_overlap:
            best_col, best_overlap, best_ids = col, len(overlap), overlap
    if best_col is None or best_overlap < 2:
        return "donor_std", []
    print(f"[INFO] Resolved true patient column: '{best_col}' ({best_overlap} paired AD_LS/AD_NL patients)")
    return best_col, best_ids


def harmonize_obs_metadata(obs_df: pd.DataFrame, dataset_name: str = "E-MTAB-8142") -> pd.DataFrame:
    obs = obs_df.copy()
    cols_lower = {c.lower(): c for c in obs.columns}

    ct_col = next((c for c in ["full_clustering", "final_clustering", "combined", "cell_type", "celltype", "cluster", "leiden"] if c in obs.columns), None)
    if ct_col is None:
        ct_col = next((cols_lower[k] for k in cols_lower if "cluster" in k or "cell" in k), None)
    obs["cell_type_std"] = obs[ct_col].astype(str).str.strip() if ct_col else "Unannotated"

    status_col = next((c for c in ["Status", "status", "disease", "Disease", "condition", "Condition"] if c in obs.columns), None)
    site_col = next((c for c in ["Site", "site", "lesion", "Lesion", "tissue_status"] if c in obs.columns), None)

    def _map_cond(st: str, si: str) -> str:
        s = f"{st} {si}".lower()
        if any(k in s for k in ["healthy", "normal", "ctrl", "control"]):
            return "Healthy"
        is_ad = ("eczema" in s) or ("atopic" in s) or re.search(r"\bad\b", s) is not None
        is_pso = ("psoriasis" in s) or ("pso" in s)
        is_nl = any(k in s for k in ["non_lesion", "non-lesion", "nonlesion", "uninvolved"]) or re.search(r"\bnl\b", s) is not None
        if is_ad:
            return "AD_NonLesional" if is_nl else "AD_Lesional"
        if is_pso:
            return "Psoriasis_NonLesional" if is_nl else "Psoriasis_Lesional"
        return "NonLesional" if is_nl else ("Lesional" if "lesion" in s else (str(st).strip() or "Unknown"))

    if status_col is not None:
        st_vals = obs[status_col].astype(str).fillna("")
        si_vals = obs[site_col].astype(str).fillna("") if site_col else pd.Series([""] * len(obs), index=obs.index)
        obs["condition_std"] = [_map_cond(a, b) for a, b in zip(st_vals, si_vals)]
    else:
        obs["condition_std"] = "Unknown"

    donor_col = next((c for c in ["donor_id", "Donor", "donor", "patient", "Patient", "sample_id", "Sample", "orig.ident"] if c in obs.columns), None)
    if donor_col is None:
        donor_col = next((cols_lower[k] for k in cols_lower if "donor" in k or "patient" in k or "sample" in k), None)
    obs["donor_std"] = obs[donor_col].astype(str).str.strip() if donor_col else f"{dataset_name}_Donor1"
    obs["dataset_std"] = dataset_name

    # Auto-detect true patient column for paired AD_LS vs AD_NL
    patient_col, _ = resolve_true_patient_donor_col(obs)
    obs["patient_std"] = obs[patient_col].astype(str).str.strip()

    # Compartment mapping: Pericyte separated from Fibroblast; Venular_Endothelium (VE3) isolated
    def _map_compartment(ct: str) -> str:
        c = ct.lower()
        if "pericyte" in c:
            return "Pericyte"
        if c == "ve3" or "ve3" in c:
            return "Venular_Endothelium_VE3"
        if any(k in c for k in ["ilc2", "ilc_2"]):
            return "ILC2"
        if "ilc" in c:
            return "ILC"
        if any(k in c for k in ["mast", "baso"]):
            return "Mast_Basophil"
        if any(k in c for k in ["prolif", "mitotic", "krt16", "hyperprolif"]) and any(k in c for k in ["kc", "kerat", "diff", "undiff", "epiderm"]):
            return "Keratinocyte_Hyperprolif"
        if any(k in c for k in ["kerat", "kc", "undiff_kc", "diff_kc", "suprabasal", "basal_kc"]):
            return "Keratinocyte_Diff"
        if any(k in c for k in ["mig", "lamp3", "mreg", "dc3"]):
            return "mregDC_LAMP3"
        if any(k in c for k in ["dc", "mac", "mono", "lc", "langerhans", "myeloid", "inf_mac", "mo_dc"]):
            return "Myeloid_DC"
        if any(k in c for k in ["fib", "f1", "f2", "f3", "mesench", "stromal"]):
            return "Fibroblast"
        if any(k in c for k in ["th", "tc", "treg", "t_cell", "cd4", "cd8", "trm", "nk"]):
            return "T_NK_Lymphocyte"
        if any(k in c for k in ["ve", "le", "endo", "vasc"]):
            return "Endothelium"
        return "Other"

    obs["compartment_std"] = [_map_compartment(x) for x in obs["cell_type_std"]]
    return obs


# =============================================================================
# 4. TWO-TIER ZERO-LOSS STREAMING EXTRACTOR + HASH-KEYED CACHING
# =============================================================================
def stream_two_tier_from_h5ad(h5ad_path: Path, pinned_sets: dict, dataset_name: str = "E-MTAB-8142", chunk_size: int = CHUNK_SIZE):
    sig_str = f"{dataset_name}_v3.1|{h5ad_path.name}|{','.join(ANCHOR_GENES)}|{','.join(sorted(pinned_sets.keys()))}"
    cache_hash = hashlib.md5(sig_str.encode()).hexdigest()[:10]
    npz_path = CACHE_DIR / f"tierB_{dataset_name}_{cache_hash}.npz"
    obs_path = CACHE_DIR / f"obs_{dataset_name}_{cache_hash}.parquet"
    pb_path = CACHE_DIR / f"tierA_pb_{dataset_name}_{cache_hash}.h5ad"
    meta_path = CACHE_DIR / f"audit_{dataset_name}_{cache_hash}.json"

    if not FORCE_REBUILD_CACHE and npz_path.exists() and obs_path.exists() and pb_path.exists() and meta_path.exists():
        t0 = time.time()
        z = np.load(npz_path, allow_pickle=True)
        obs_df = pd.read_parquet(obs_path)
        pb_adata = ad.read_h5ad(pb_path)
        with open(meta_path, "r", encoding="utf-8") as fh:
            audit_info = json.load(fh)
        print(f"[CACHE HIT] Loaded {dataset_name} Tier A+B cache in {time.time() - t0:.1f}s ({len(obs_df):,} cells)")
        return (
            z["anchor_mat"], list(z["anchor_genes"]), z["sc_pw_mat"], list(z["pw_names"]),
            z["lib_size"], obs_df, pb_adata, audit_info
        )

    t0 = time.time()
    adata = ad.read_h5ad(h5ad_path, backed="r")
    n_obs, n_vars = adata.shape
    print(f"[STREAM] Opened {h5ad_path.name} in backed='r': {n_obs:,} cells x {n_vars:,} genes")
    obs_df = harmonize_obs_metadata(adata.obs.copy(), dataset_name=dataset_name)

    use_raw = False
    var_names = pd.Index(adata.var_names.astype(str))
    if adata.raw is not None:
        raw_vars = pd.Index(adata.raw.var_names.astype(str))
        if sum(g in raw_vars for g in ANCHOR_GENES) > sum(g in var_names for g in ANCHOR_GENES):
            use_raw = True
            var_names = raw_vars
    X_src = adata.raw.X if use_raw else adata.X
    var_upper = pd.Index([v.upper() for v in var_names])
    gene_to_idx = {g: i for i, g in enumerate(var_upper)}

    present_anchors = [g for g in ANCHOR_GENES if g in gene_to_idx]
    anchor_idx = np.array([gene_to_idx[g] for g in present_anchors], dtype=np.int64)

    pw_names = sorted(pinned_sets.keys())
    pw_indices, pw_matched_counts = [], {}
    for pw in pw_names:
        idxs = np.array([gene_to_idx[g] for g in pinned_sets[pw] if g in gene_to_idx], dtype=np.int64)
        pw_indices.append(idxs)
        pw_matched_counts[pw] = int(len(idxs))

    probe = X_src[:min(200, n_obs)]
    p_max = float(probe.data.max()) if sparse.issparse(probe) and probe.nnz else (float(np.asarray(probe).max()) if not sparse.issparse(probe) else 0.0)
    p_min = float(probe.data.min()) if sparse.issparse(probe) and probe.nnz else (float(np.asarray(probe).min()) if not sparse.issparse(probe) else 0.0)
    is_raw = (p_max > 30.0) and (p_min >= 0.0)
    print(f"[INFO] Matrix probe: min={p_min:.2f}, max={p_max:.2f} -> {'RAW COUNTS' if is_raw else 'LOG-NORMALIZED'}")

    anchor_mat = np.zeros((n_obs, len(present_anchors)), dtype=np.float32)
    sc_pw_mat = np.zeros((n_obs, len(pw_names)), dtype=np.float32)
    lib_size_all = np.zeros(n_obs, dtype=np.float32)

    # Use patient_std for Tier A donor pseudobulk so paired AD_LS vs AD_NL matches cleanly
    pb_keys = (obs_df["patient_std"] + "||" + obs_df["compartment_std"] + "||" + obs_df["condition_std"]).values
    uniq_keys, key_codes = np.unique(pb_keys, return_inverse=True)
    pb_counts_mat = np.zeros((len(uniq_keys), len(var_names)), dtype=np.float64)
    pb_ncells = np.zeros(len(uniq_keys), dtype=np.int64)

    rows_w, cols_w, vals_w = [], [], []
    for j, idxs in enumerate(pw_indices):
        if len(idxs) > 0:
            rows_w.extend(idxs.tolist())
            cols_w.extend([j] * len(idxs))
            vals_w.extend([1.0 / len(idxs)] * len(idxs))
    W_pw = sparse.csr_matrix((vals_w, (rows_w, cols_w)), shape=(len(var_names), len(pw_names)), dtype=np.float32)

    for start in range(0, n_obs, chunk_size):
        end = min(start + chunk_size, n_obs)
        block = X_src[start:end]
        block = block.tocsr() if sparse.issparse(block) else sparse.csr_matrix(block)

        if is_raw:
            ls = np.asarray(block.sum(axis=1)).ravel().astype(np.float64)
            ls_safe = np.where(ls > 0, ls, 1.0)
            lib_size_all[start:end] = ls.astype(np.float32)
            raw_for_pb = block
            norm_block = sparse.diags((1e4 / ls_safe).astype(np.float32)).dot(block).tocsr()
            norm_block.data = np.log1p(norm_block.data)
        else:
            norm_block = block.astype(np.float32)
            raw_for_pb = norm_block.copy()
            raw_for_pb.data = np.expm1(np.clip(raw_for_pb.data, 0, 12))
            lib_size_all[start:end] = np.asarray(raw_for_pb.sum(axis=1)).ravel().astype(np.float32)

        anchor_mat[start:end] = norm_block[:, anchor_idx].toarray().astype(np.float32)
        sc_pw_mat[start:end] = norm_block.dot(W_pw).toarray().astype(np.float32)

        chunk_codes = key_codes[start:end]
        for uc in np.unique(chunk_codes):
            m = np.where(chunk_codes == uc)[0]
            pb_counts_mat[uc] += np.asarray(raw_for_pb[m].sum(axis=0)).ravel()
            pb_ncells[uc] += len(m)

        if (start // chunk_size) % 5 == 0 or end == n_obs:
            print(f"  [STREAM] {end:,}/{n_obs:,} cells ({time.time() - t0:.1f}s)")

    adata.file.close()
    del adata
    gc.collect()

    keep_pb = pb_ncells >= MIN_CELLS_PER_DONOR_GROUP
    pb_obs_rows = []
    for k, nc in zip(uniq_keys[keep_pb], pb_ncells[keep_pb]):
        d, comp, cond = k.split("||")
        pb_obs_rows.append({"patient_std": d, "compartment_std": comp, "condition_std": cond, "n_cells": int(nc)})
    pb_obs = pd.DataFrame(pb_obs_rows)
    pb_X = pb_counts_mat[keep_pb].astype(np.float32)
    pb_ls = pb_X.sum(axis=1, keepdims=True)
    pb_ls[pb_ls == 0] = 1.0
    pb_log_cpm = np.log1p(pb_X * (1e6 / pb_ls)).astype(np.float32)
    pb_adata = ad.AnnData(X=pb_log_cpm, obs=pb_obs, var=pd.DataFrame(index=var_upper))
    pb_adata.var_names_make_unique()

    audit_info = {
        "dataset": dataset_name,
        "n_cells": int(n_obs),
        "n_vars_total": int(len(var_names)),
        "used_raw": bool(use_raw),
        "is_raw_counts": bool(is_raw),
        "n_anchors_matched": len(present_anchors),
        "n_pb_profiles": int(pb_adata.n_obs),
        "pw_matched_counts": pw_matched_counts,
        "condition_counts": obs_df["condition_std"].value_counts().to_dict(),
    }

    np.savez_compressed(
        npz_path, anchor_mat=anchor_mat, anchor_genes=np.array(present_anchors),
        sc_pw_mat=sc_pw_mat, pw_names=np.array(pw_names), lib_size=lib_size_all,
    )
    obs_df.to_parquet(obs_path)
    pb_adata.write_h5ad(pb_path)
    with open(meta_path, "w", encoding="utf-8") as fh:
        json.dump(audit_info, fh, indent=2, allow_nan=False)
    print(f"[CACHE SAVED] {dataset_name} Tier A+B cached to {CACHE_DIR}")
    return anchor_mat, present_anchors, sc_pw_mat, pw_names, lib_size_all, obs_df, pb_adata, audit_info


# =============================================================================
# 5. ANALYTICAL KERNELS
# =============================================================================
def run_tierA_genomewide_gsea(pb_adata: ad.AnnData, gobp_full: dict, kegg_full: dict) -> pd.DataFrame:
    X = pb_adata.X
    genes = pb_adata.var_names.values
    obs = pb_adata.obs.reset_index(drop=True)
    id_col = "patient_std" if "patient_std" in obs.columns else "donor_std"

    focus_comps = [c for c in ["Keratinocyte_Diff", "Keratinocyte_Hyperprolif", "Fibroblast", "ILC2", "Myeloid_DC", "T_NK_Lymphocyte", "Venular_Endothelium_VE3", "Mast_Basophil"] if c in obs["compartment_std"].unique()]
    contrasts = [
        ("AD_Lesional", "Healthy", False),
        ("AD_NonLesional", "Healthy", False),
        ("AD_Lesional", "AD_NonLesional", True),
        ("AD_Lesional", "Psoriasis_Lesional", False),
    ]

    all_gsea = []
    for comp in focus_comps:
        sub_c = obs[obs["compartment_std"] == comp]
        for c_case, c_ctrl, is_paired in contrasts:
            d_case = sub_c[sub_c["condition_std"] == c_case]
            d_ctrl = sub_c[sub_c["condition_std"] == c_ctrl]
            if is_paired:
                common = sorted(set(d_case[id_col]).intersection(set(d_ctrl[id_col])))
                if len(common) < 3:
                    continue
                idx1 = [d_case[d_case[id_col] == d].index[0] for d in common]
                idx2 = [d_ctrl[d_ctrl[id_col] == d].index[0] for d in common]
                X1, X2 = X[idx1], X[idx2]
                diff = X1.mean(axis=0) - X2.mean(axis=0)
                sd = (X1 - X2).std(axis=0, ddof=1)
                rank_stat = np.where(sd > 1e-6, diff / (sd / np.sqrt(len(common))), 0.0)
            else:
                if len(d_case) < 3 or len(d_ctrl) < 3:
                    continue
                X1, X2 = X[d_case.index.values], X[d_ctrl.index.values]
                diff = X1.mean(axis=0) - X2.mean(axis=0)
                se = np.sqrt(X1.var(axis=0, ddof=1) / len(d_case) + X2.var(axis=0, ddof=1) / len(d_ctrl))
                rank_stat = np.where(se > 1e-6, diff / se, 0.0)

            expr_mask = (X1.mean(axis=0) > 0.05) | (X2.mean(axis=0) > 0.05)
            rnk = pd.Series(rank_stat[expr_mask], index=genes[expr_mask]).replace([np.inf, -np.inf], 0.0).dropna()
            rnk = rnk[rnk != 0.0].sort_values(ascending=False)
            if len(rnk) < 200:
                continue

            for lib_label, lib_dict in [("KEGG", kegg_full), ("GOBP", gobp_full)]:
                try:
                    pre = gp.prerank(
                        rnk=rnk, gene_sets=lib_dict, min_size=8, max_size=500,
                        permutation_num=GSEA_PERMUTATIONS, seed=RANDOM_SEED,
                        outdir=None, verbose=False, threads=2,
                    )
                    res = pre.res2d.copy()
                    if not res.empty:
                        res["compartment"] = comp
                        res["contrast"] = f"{c_case}_vs_{c_ctrl}"
                        res["library"] = lib_label
                        res["n_donors_case"] = len(X1)
                        res["n_donors_ctrl"] = len(X2)
                        all_gsea.append(res)
                except Exception:
                    continue

    if not all_gsea:
        return pd.DataFrame()
    out = pd.concat(all_gsea, ignore_index=True)
    out["NES"] = pd.to_numeric(out["NES"], errors="coerce")
    out["FDR q-val"] = pd.to_numeric(out["FDR q-val"], errors="coerce")
    return out.sort_values(["contrast", "FDR q-val", "NES"], ascending=[True, True, False])


def compute_ambient_safe_gates(anchor_mat: np.ndarray, anchor_genes: list, obs_df: pd.DataFrame) -> pd.DataFrame:
    g2i = {g: i for i, g in enumerate(anchor_genes)}
    out = obs_df.copy()

    def _pos(g):
        return (anchor_mat[:, g2i[g]] > 0) if g in g2i else np.zeros(len(out), dtype=bool)

    comp = out["compartment_std"].values
    no_kc_bleed = (~_pos("KRT1")) & (~_pos("KRT10"))
    no_fib_bleed = ~_pos("COL1A1")

    out["gate_TRM_CD69_CD103"] = (comp == "T_NK_Lymphocyte") & _pos("CD3D") & _pos("CD69") & _pos("ITGAE") & no_kc_bleed & no_fib_bleed
    out["gate_Fib_IL4R_OSMR"] = (comp == "Fibroblast") & _pos("COL1A1") & _pos("IL4R") & _pos("OSMR") & no_kc_bleed
    out["gate_KC_Hyperprolif_KRT16_MKI67"] = np.isin(comp, ["Keratinocyte_Diff", "Keratinocyte_Hyperprolif"]) & _pos("KRT16") & _pos("MKI67")
    out["gate_ILC2_GATA3_PTGDR2_IL1RL1"] = np.isin(comp, ["ILC2", "ILC", "T_NK_Lymphocyte"]) & _pos("GATA3") & (_pos("PTGDR2") | _pos("IL1RL1")) & (~_pos("CD3D")) & no_kc_bleed
    out["gate_BasoMast_OSM_HPGDS"] = (comp == "Mast_Basophil") & (_pos("TPSAB1") | _pos("CPA3") | _pos("HDC") | _pos("CLC")) & (_pos("OSM") | _pos("HPGDS")) & no_kc_bleed
    return out


def summarize_expression_fast(mat: np.ndarray, col_names: list, obs_df: pd.DataFrame, group_col: str, cond_col: str = "condition_std") -> pd.DataFrame:
    keys = obs_df[group_col].astype(str) + "||" + obs_df[cond_col].astype(str)
    codes, uniques = pd.factorize(keys)
    rows = []
    for code, uk in enumerate(uniques):
        pos = np.where(codes == code)[0]
        if len(pos) < MIN_CELLS_PER_GROUP:
            continue
        grp, cond = uk.split("||")
        sub = mat[pos]
        means = sub.mean(axis=0)
        pcts = 100.0 * (sub > 0).mean(axis=0)
        for j, name in enumerate(col_names):
            rows.append({
                "cell_type": grp, "condition": cond, "n_cells": int(len(pos)),
                "feature": name, "pct_detected": round(float(pcts[j]), 2),
                "mean_expr": round(float(means[j]), 4),
            })
    return pd.DataFrame(rows)


def run_pde4_dropout_audit(anchor_mat: np.ndarray, anchor_genes: list, lib_size: np.ndarray, obs_df: pd.DataFrame) -> pd.DataFrame:
    g2i = {g: i for i, g in enumerate(anchor_genes)}
    ad_mask = (obs_df["condition_std"] == "AD_Lesional").values
    rows = []
    for comp in ["Keratinocyte_Diff", "Keratinocyte_Hyperprolif", "ILC2", "Myeloid_DC", "Fibroblast"]:
        m = ad_mask & (obs_df["compartment_std"].values == comp)
        if m.sum() < 50:
            continue
        ls_c = lib_size[m]
        q_edges = np.quantile(ls_c, [0.0, 0.25, 0.50, 0.75, 1.0])
        sub = anchor_mat[m]
        for qi, label in enumerate(["Q1_LowUMI", "Q2", "Q3", "Q4_HighUMI"]):
            qm = (ls_c >= q_edges[qi]) & (ls_c <= q_edges[qi + 1])
            if qm.sum() < 5:
                continue
            rec = {"compartment": comp, "umi_quartile": label, "n_cells": int(qm.sum()), "median_umi": round(float(np.median(ls_c[qm])), 1)}
            for g in ["PDE4A", "PDE4B", "PDE4C", "PDE4D"]:
                if g in g2i:
                    rec[f"{g}_pct"] = round(100.0 * float((sub[qm, g2i[g]] > 0).mean()), 2)
            rows.append(rec)
    return pd.DataFrame(rows)


def run_fisher_codetection_ors(anchor_mat: np.ndarray, anchor_genes: list, obs_df: pd.DataFrame):
    """Coarse-compartment AND fine myeloid subcluster 2x2 Fisher exact co-detection ORs."""
    g2i = {g: i for i, g in enumerate(anchor_genes)}
    pairs = [
        ("ALOX5", "PDE4A"), ("ALOX5", "PDE4B"), ("ALOX5", "PDE4D"),
        ("LTC4S", "PDE4B"), ("LTC4S", "PDE4D"), ("CYSLTR1", "CYSLTR2"),
        ("OSM", "HPGDS"), ("IL4R", "CYSLTR2"), ("OSMR", "CYSLTR2"),
    ]
    ad_mask = (obs_df["condition_std"] == "AD_Lesional").values
    rows = []
    for comp in ["Myeloid_DC", "mregDC_LAMP3", "Mast_Basophil", "ILC2", "Fibroblast", "T_NK_Lymphocyte"]:
        m = ad_mask & (obs_df["compartment_std"].values == comp)
        if m.sum() < 30:
            continue
        sub = anchor_mat[m]
        for g1, g2 in pairs:
            if g1 not in g2i or g2 not in g2i:
                continue
            a, b = sub[:, g2i[g1]] > 0, sub[:, g2i[g2]] > 0
            n11, n10, n01, n00 = int((a & b).sum()), int((a & ~b).sum()), int((~a & b).sum()), int((~a & ~b).sum())
            if n11 < 3:
                continue
            odds, pval = stats.fisher_exact([[n11, n10], [n01, n00]], alternative="two-sided")
            rows.append({
                "compartment": comp, "gene_A": g1, "gene_B": g2,
                "n_both": n11, "n_cells": int(m.sum()),
                "odds_ratio": round(float(odds), 3), "p_value": float(pval),
            })
    df = pd.DataFrame(rows)
    if not df.empty:
        df["fdr_bh"] = multipletests(df["p_value"], method="fdr_bh")[1]
        df = df.sort_values(["fdr_bh", "odds_ratio"], ascending=[True, False])

    # Fine myeloid subcluster ORs (resolving pooled Myeloid_DC Simpson's paradox)
    sub_rows = []
    subclusters = ["Inf_mac", "DC1", "DC2", "LC_1", "LC_2", "LC_3", "LC_4", "moDC_1", "moDC_2", "moDC_3", "MigDC", "Mono_mac", "Macro_1", "Macro_2"]
    for ct in subclusters:
        m = ad_mask & (obs_df["cell_type_std"].values == ct)
        if m.sum() < 30:
            continue
        sub = anchor_mat[m]
        for g1, g2 in [("ALOX5", "PDE4B"), ("LTC4S", "PDE4B"), ("ALOX5", "PDE4A")]:
            a, b = sub[:, g2i[g1]] > 0, sub[:, g2i[g2]] > 0
            n11, n10, n01, n00 = int((a & b).sum()), int((a & ~b).sum()), int((~a & b).sum()), int((~a & ~b).sum())
            if n11 < 3:
                continue
            odds, pval = stats.fisher_exact([[n11, n10], [n01, n00]], alternative="two-sided")
            sub_rows.append({
                "fine_cluster": ct, "gene_A": g1, "gene_B": g2,
                "pct_A": round(100.0 * float(a.mean()), 1), "pct_B": round(100.0 * float(b.mean()), 1),
                "n_both": n11, "n_cells": int(m.sum()),
                "odds_ratio": round(float(odds), 3), "p_value": float(pval),
            })
    sub_df = pd.DataFrame(sub_rows)
    if not sub_df.empty:
        sub_df["fdr_bh"] = multipletests(sub_df["p_value"], method="fdr_bh")[1]
        sub_df = sub_df.sort_values(["gene_A", "gene_B", "odds_ratio"], ascending=[True, True, False])
    return df, sub_df


def compute_heterodimer_lr_delta_flux(anchor_mat: np.ndarray, anchor_genes: list, obs_df: pd.DataFrame):
    g2i = {g: i for i, g in enumerate(anchor_genes)}
    lr_genes = sorted(set([lig for _, lig, _ in HETERODIMER_LR_PAIRS] + [r for _, _, rs in HETERODIMER_LR_PAIRS for r in rs]))
    lr_genes = [g for g in lr_genes if g in g2i]
    lr_idx = np.array([g2i[g] for g in lr_genes], dtype=np.int64)
    l2i = {g: i for i, g in enumerate(lr_genes)}

    cond_ct = {}
    for cond in ["AD_Lesional", "AD_NonLesional", "Healthy", "Psoriasis_Lesional"]:
        cm = (obs_df["condition_std"] == cond).values
        if cm.sum() < 50:
            continue
        sub_obs = obs_df.iloc[np.where(cm)[0]]
        ct_codes, ct_uniqs = pd.factorize(sub_obs["cell_type_std"])
        sub_mat = anchor_mat[cm][:, lr_idx]
        c_dict = {}
        for ci, ct in enumerate(ct_uniqs):
            pos = np.where(ct_codes == ci)[0]
            if len(pos) >= MIN_CELLS_PER_GROUP:
                c_dict[ct] = sub_mat[pos].mean(axis=0)
        cond_ct[cond] = c_dict

    def _score_cond(c_dict):
        out = {}
        for pw, lig, recs in HETERODIMER_LR_PAIRS:
            if lig not in l2i or not all(r in l2i for r in recs):
                continue
            for s, sv in c_dict.items():
                lv = float(sv[l2i[lig]])
                if lv <= 0.01:
                    continue
                for r, rv in c_dict.items():
                    r_vals = [float(rv[l2i[rg]]) for rg in recs]
                    rec_c = float(np.exp(np.mean(np.log(np.maximum(r_vals, 1e-6))))) if len(r_vals) > 1 else r_vals[0]
                    if min(r_vals) <= 0.01:
                        continue
                    out[(pw, lig, "+".join(recs), s, r)] = float(np.sqrt(lv * rec_c))
        return out

    flux_ad = _score_cond(cond_ct.get("AD_Lesional", {}))
    flux_hl = _score_cond(cond_ct.get("Healthy", {}))
    flux_nl = _score_cond(cond_ct.get("AD_NonLesional", {}))

    rows = []
    for k, val_ad in flux_ad.items():
        pw, lig, rec_s, s, r = k
        val_hl = flux_hl.get(k, 0.0)
        val_nl = flux_nl.get(k, 0.0)
        rows.append({
            "pathway": pw, "ligand": lig, "receptor_complex": rec_s,
            "sender": s, "receiver": r,
            "flux_AD_LS": round(val_ad, 4), "flux_AD_NL": round(val_nl, 4),
            "flux_Healthy": round(val_hl, 4),
            "delta_flux_AD_vs_Healthy": round(val_ad - val_hl, 4),
        })
    lr_df = pd.DataFrame(rows).sort_values("flux_AD_LS", ascending=False) if rows else pd.DataFrame()

    bypass_rows = []
    if not lr_df.empty:
        for rec, grp in lr_df.groupby("receiver"):
            bypass_sum = grp[grp["pathway"].isin(["IL33_Alarmin", "TSLP_Alarmin", "PGD2_Bypass"])]["flux_AD_LS"].sum()
            cyslt1_sum = grp[grp["pathway"] == "CysLT1_Spoke"]["flux_AD_LS"].sum()
            if bypass_sum > 0.1:
                bypass_rows.append({
                    "receiver": rec,
                    "alarmin_pgd2_flux": round(float(bypass_sum), 4),
                    "cyslt1_flux": round(float(cyslt1_sum), 4),
                    "bypass_to_cyslt1_ratio": round(float((bypass_sum + 1e-4) / (cyslt1_sum + 1e-4)), 2),
                })
    bypass_df = pd.DataFrame(bypass_rows).sort_values("alarmin_pgd2_flux", ascending=False) if bypass_rows else pd.DataFrame()
    return lr_df, bypass_df


def run_donor_stats_and_gated_pathways(anchor_mat: np.ndarray, anchor_genes: list, sc_pw_mat: np.ndarray, pw_names: list, obs_df: pd.DataFrame):
    """
    1. Ambient-safe gated niches with complete probe list (PDE4D, JAK1, STAT3, STAT6, GPR17, TNFSF4, TNFRSF4).
    2. True patient-level PAIRED Wilcoxon (AD_LS vs AD_NL) + AD_LS vs Healthy / Psoriasis_LS stats.
    """
    g2i = {g: i for i, g in enumerate(anchor_genes)}
    p2i = {p: i for i, p in enumerate(pw_names)}

    probe_genes = [g for g in [
        "PDE4A", "PDE4B", "PDE4C", "PDE4D", "ALOX5", "ALOX5AP", "LTC4S",
        "CYSLTR1", "CYSLTR2", "OXGR1", "GPR17", "PTGDR2", "IL1RL1", "CRLF2",
        "OSMR", "IL4R", "OSM", "HPGDS", "IL13", "TNFSF4", "TNFRSF4",
        "JAK1", "STAT3", "STAT6",
    ] if g in g2i]
    probe_pws = [p for p in pw_names if any(k in p for k in ["ARACHIDONIC", "LEUKOTRIENE", "CAMP_SIGNALING", "CYCLIC_NUCLEOTIDE", "TYPE_2_IMMUNE", "JAK_STAT", "ECM_RECEPTOR"])][:8]
    gates = [
        ("TRM_CD69_CD103", "gate_TRM_CD69_CD103"),
        ("Fibroblast_IL4R_OSMR", "gate_Fib_IL4R_OSMR"),
        ("KC_KRT16_MKI67", "gate_KC_Hyperprolif_KRT16_MKI67"),
        ("ILC2_GATA3_ST2_CRTH2", "gate_ILC2_GATA3_PTGDR2_IL1RL1"),
        ("BasoMast_OSM_HPGDS", "gate_BasoMast_OSM_HPGDS"),
    ]

    gate_rows = []
    for cond in sorted(obs_df["condition_std"].unique()):
        cm = (obs_df["condition_std"] == cond).values
        n_c = int(cm.sum())
        if n_c < 10:
            continue
        for g_label, g_col in gates:
            gm = cm & obs_df[g_col].values
            ng = int(gm.sum())
            rec = {"condition": cond, "gated_population": g_label, "n_gated_cells": ng, "pct_of_condition": round(100.0 * ng / n_c, 4)}
            if ng >= 5:
                sub_a = anchor_mat[gm]
                for g in probe_genes:
                    rec[f"{g}_pct"] = round(100.0 * float((sub_a[:, g2i[g]] > 0).mean()), 2)
                sub_p = sc_pw_mat[gm]
                for p in probe_pws:
                    rec[f"PW_{p[:28]}"] = round(float(sub_p[:, p2i[p]].mean()), 4)
            gate_rows.append(rec)
    gate_df = pd.DataFrame(gate_rows)

    # Use true patient_std for paired Wilcoxon AD_LS vs AD_NL
    id_col = "patient_std" if "patient_std" in obs_df.columns else "donor_std"
    keys = obs_df[id_col].astype(str) + "||" + obs_df["compartment_std"].astype(str) + "||" + obs_df["condition_std"].astype(str)
    codes, uniques = pd.factorize(keys)
    pb_rows = []
    for code, uk in enumerate(uniques):
        pos = np.where(codes == code)[0]
        if len(pos) < MIN_CELLS_PER_DONOR_GROUP:
            continue
        d, comp, cond = uk.split("||")
        rec = {"patient": d, "group": comp, "condition": cond, "n_cells": int(len(pos))}
        means = sc_pw_mat[pos].mean(axis=0)
        for j, pw in enumerate(pw_names):
            rec[pw] = float(means[j])
        pb_rows.append(rec)
    pb_pw_df = pd.DataFrame(pb_rows)

    stat_rows = []
    contrasts = [
        ("AD_Lesional", "Healthy", False),
        ("AD_NonLesional", "Healthy", False),
        ("AD_Lesional", "AD_NonLesional", True),
        ("AD_Lesional", "Psoriasis_Lesional", False),
    ]
    for c_case, c_ctrl, is_paired in contrasts:
        for grp in sorted(pb_pw_df["group"].unique()):
            sg = pb_pw_df[pb_pw_df["group"] == grp]
            dc = sg[sg["condition"] == c_case]
            dr = sg[sg["condition"] == c_ctrl]
            if is_paired:
                common = sorted(set(dc["patient"]).intersection(set(dr["patient"])))
                if len(common) < 3:
                    continue
                dc = dc.set_index("patient").loc[common].reset_index()
                dr = dr.set_index("patient").loc[common].reset_index()
            elif len(dc) < 3 or len(dr) < 3:
                continue
            for pw in pw_names:
                x, y = dc[pw].values, dr[pw].values
                try:
                    _, pval = stats.wilcoxon(x, y) if is_paired else stats.mannwhitneyu(x, y, alternative="two-sided")
                except Exception:
                    pval = np.nan
                stat_rows.append({
                    "contrast": f"{c_case}_vs_{c_ctrl}",
                    "test": "Paired_Wilcoxon" if is_paired else "MannWhitneyU",
                    "compartment": grp, "pathway": pw,
                    "n_case": len(x), "n_ctrl": len(y),
                    "delta_score": round(float(np.mean(x) - np.mean(y)), 5),
                    "p_value": float(pval) if pd.notna(pval) else np.nan,
                })
    pw_stats_df = pd.DataFrame(stat_rows)
    if not pw_stats_df.empty and pw_stats_df["p_value"].notna().any():
        m = pw_stats_df["p_value"].notna()
        pw_stats_df.loc[m, "fdr_bh"] = multipletests(pw_stats_df.loc[m, "p_value"], method="fdr_bh")[1]
        pw_stats_df = pw_stats_df.sort_values(["contrast", "fdr_bh", "p_value"])
    return gate_df, pw_stats_df


def run_103d_endotype_deconvolution(anchor_mat: np.ndarray, anchor_genes: list, obs_df: pd.DataFrame) -> pd.DataFrame:
    g2i = {g: i for i, g in enumerate(anchor_genes)}
    ad_mask = (obs_df["condition_std"] == "AD_Lesional").values
    sub_obs = obs_df.iloc[np.where(ad_mask)[0]]
    sub_mat = anchor_mat[ad_mask]
    rows = []
    for donor, idx in sub_obs.groupby("donor_std").groups.items():
        pos = sub_obs.index.get_indexer(idx)
        if len(pos) < 50:
            continue
        rec = {"donor": donor, "n_cells": int(len(pos))}
        for g in WEIGHTS_103D:
            rec[g] = float(sub_mat[pos, g2i[g]].mean()) if g in g2i else 0.0
        rows.append(rec)
    df = pd.DataFrame(rows)
    if len(df) >= 3:
        score = np.zeros(len(df))
        for g, w in WEIGHTS_103D.items():
            vals = df[g].values
            z = (vals - vals.mean()) / (vals.std() + 1e-6)
            score += w * z
        df["endotype_103D_score"] = np.round(score, 3)
        df["endotype_class"] = np.where(score >= np.median(score), "LT_High_Barrier_Low", "LT_Low")
        df = df.sort_values("endotype_103D_score", ascending=False)
    return df


def run_therapeutic_coverage_simulator(gsea_df: pd.DataFrame, lr_df: pd.DataFrame, gate_df: pd.DataFrame) -> pd.DataFrame:
    le_genes = set()
    if not gsea_df.empty:
        ad_g = gsea_df[(gsea_df["contrast"] == "AD_Lesional_vs_Healthy") & (gsea_df["NES"] > 1.2)]
        for s in ad_g.get("Lead_genes", pd.Series(dtype=str)).dropna():
            le_genes.update([g.strip().upper() for g in str(s).split(";") if g.strip()])

    total_ad_flux = float(lr_df["flux_AD_LS"].sum()) if not lr_df.empty else 1.0
    ad_gates = gate_df[gate_df["condition"] == "AD_Lesional"].set_index("gated_population") if not gate_df.empty else pd.DataFrame()

    rows = []
    for reg, spec in REGIMEN_TARGETS.items():
        t_genes = set(spec["genes"])
        le_overlap = len(t_genes.intersection(le_genes))
        flux_blocked = float(lr_df[lr_df["pathway"].isin(spec["lr_block"])]["flux_AD_LS"].sum()) if not lr_df.empty else 0.0
        pct_flux = round(100.0 * flux_blocked / max(total_ad_flux, 1e-6), 2)

        def _niche_hit(niche):
            if ad_gates.empty or niche not in ad_gates.index:
                return 0.0
            vals = [float(ad_gates.loc[niche, f"{g}_pct"]) for g in t_genes if f"{g}_pct" in ad_gates.columns]
            return round(max(vals), 2) if vals else 0.0

        rows.append({
            "regimen": reg,
            "target_genes": ",".join(spec["genes"]),
            "gsea_leading_edge_hits": le_overlap,
            "pct_AD_LR_flux_blocked": pct_flux,
            "ILC2_niche_hit_pct": _niche_hit("ILC2_GATA3_ST2_CRTH2"),
            "TRM_niche_hit_pct": _niche_hit("TRM_CD69_CD103"),
            "Fib_IL4R_OSMR_hit_pct": _niche_hit("Fibroblast_IL4R_OSMR"),
            "KC_Hyperprolif_hit_pct": _niche_hit("KC_KRT16_MKI67"),
            "BasoMast_hit_pct": _niche_hit("BasoMast_OSM_HPGDS"),
        })
    return pd.DataFrame(rows).sort_values(["ILC2_niche_hit_pct", "pct_AD_LR_flux_blocked"], ascending=False)


# =============================================================================
# 6. EXTERNAL VALIDATION: COMPARTMENT-MATCHED GSE153760 REPLICATION
# =============================================================================
def run_matched_gse153760_replication(pinned_sets: dict, sc_pw_mat: np.ndarray, pw_names: list, obs_df: pd.DataFrame):
    """Stratify GSE153760 suction blister cells into matched compartments (T_NK, Myeloid_DC, Keratinocyte) + PDE4 audit."""
    tar_path = DATA_DIR / "GSE153760_RAW.tar"
    extract_dir = DATA_DIR / "GSE153760_extracted"
    if not extract_dir.exists() or not any(extract_dir.iterdir()):
        download_file_resumable(GSE153760_URL, tar_path, label="GSE153760_RAW.tar")
        extract_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(tar_path, "r:*") as tf:
            tf.extractall(extract_dir)

    mtx_files = sorted(extract_dir.rglob("*matrix.mtx*"))
    if not mtx_files:
        return pd.DataFrame(), pd.DataFrame(), "No 10x matrix.mtx files found in GSE153760_extracted."

    valid_pws = [p for p in pw_names if p in pinned_sets]
    p2i = {p: i for i, p in enumerate(pw_names)}
    idx_p = [p2i[p] for p in valid_pws]

    emtab_deltas = {}
    for clabel, emtab_comps in [
        ("T_NK_Lymphocyte", ["T_NK_Lymphocyte"]),
        ("Myeloid_DC", ["Myeloid_DC", "mregDC_LAMP3"]),
        ("Keratinocyte", ["Keratinocyte_Diff", "Keratinocyte_Hyperprolif"]),
    ]:
        m_ad = (obs_df["condition_std"] == "AD_Lesional").values & np.isin(obs_df["compartment_std"].values, emtab_comps)
        m_hl = (obs_df["condition_std"] == "Healthy").values & np.isin(obs_df["compartment_std"].values, emtab_comps)
        emtab_deltas[clabel] = sc_pw_mat[m_ad][:, idx_p].mean(axis=0) - sc_pw_mat[m_hl][:, idx_p].mean(axis=0)

    gse_comp_rows, pde4_rows = [], []
    n_cells_total = 0
    for mf in mtx_files:
        prefix = mf.name.replace("matrix.mtx.gz", "").replace("matrix.mtx", "")
        feat_f = next(mf.parent.glob(f"{prefix}*features.tsv*"), None) or next(mf.parent.glob(f"{prefix}*genes.tsv*"), None)
        if feat_f is None:
            continue
        try:
            X = mmread(str(mf)).T.tocsr().astype(np.float32)
            with (gzip.open(feat_f, "rt") if feat_f.suffix == ".gz" else open(feat_f, "rt")) as fh:
                feats = [line.strip().split("\t") for line in fh if line.strip()]
            gnames = [f[1].upper() if len(f) > 1 else f[0].upper() for f in feats]
            g2i = {g: i for i, g in enumerate(gnames)}

            ls = np.asarray(X.sum(axis=1)).ravel()
            ls[ls == 0] = 1.0
            X = sparse.diags((1e4 / ls).astype(np.float32)).dot(X).tocsr()
            X.data = np.log1p(X.data)
            n_cells_total += X.shape[0]

            fn = mf.name.lower()
            cond = "Healthy" if any(k in fn for k in ["hc", "healthy", "ctrl", "normal"]) else ("AD_NonLesional" if "nl" in fn else "AD_Lesional")

            def _gpos(g):
                return (X[:, g2i[g]].toarray().ravel() > 0) if g in g2i else np.zeros(X.shape[0], dtype=bool)

            masks = {
                "T_NK_Lymphocyte": _gpos("CD3D") & (~_gpos("KRT1")),
                "Myeloid_DC":      (_gpos("LYZ") | _gpos("CD14") | _gpos("HLA-DRA")) & (~_gpos("CD3D")) & (~_gpos("KRT1")),
                "Keratinocyte":    (_gpos("KRT1") | _gpos("KRT10") | _gpos("KRT14") | _gpos("KRT16")) & (~_gpos("CD3D")),
            }

            for clabel, cmask in masks.items():
                if cmask.sum() < 15:
                    continue
                sub = X[cmask]
                rec = {"sample": prefix.rstrip("_"), "condition": cond, "compartment": clabel, "n_cells": int(cmask.sum())}
                for pw in valid_pws:
                    idxs = [g2i[g] for g in pinned_sets[pw] if g in g2i]
                    rec[pw] = float(sub[:, idxs].mean()) if idxs else 0.0
                gse_comp_rows.append(rec)

                if cond == "AD_Lesional":
                    p_rec = {"sample": prefix.rstrip("_"), "compartment": clabel, "n_cells": int(cmask.sum())}
                    for g in ["PDE4A", "PDE4B", "PDE4C", "PDE4D"]:
                        p_rec[f"{g}_pct"] = round(100.0 * float((sub[:, g2i[g]].toarray().ravel() > 0).mean()), 2) if g in g2i else np.nan
                    pde4_rows.append(p_rec)
        except Exception:
            continue

    gse_df = pd.DataFrame(gse_comp_rows)
    pde4_gse_df = pd.DataFrame(pde4_rows).groupby("compartment").agg(
        {"n_cells": "sum", "PDE4A_pct": "mean", "PDE4B_pct": "mean", "PDE4C_pct": "mean", "PDE4D_pct": "mean"}
    ).round(2).reset_index() if pde4_rows else pd.DataFrame()

    rep_rows, notes = [], []
    for clabel in ["T_NK_Lymphocyte", "Myeloid_DC", "Keratinocyte"]:
        sc = gse_df[gse_df["compartment"] == clabel]
        if set(["AD_Lesional", "Healthy"]).issubset(set(sc["condition"].unique())):
            d_gse = sc[sc["condition"] == "AD_Lesional"][valid_pws].mean().values - sc[sc["condition"] == "Healthy"][valid_pws].mean().values
            d_emt = emtab_deltas[clabel]
            rho, pval = stats.spearmanr(d_emt, d_gse)
            conc = 100.0 * float((np.sign(d_emt) == np.sign(d_gse)).mean())
            notes.append(f"{clabel}: rho={rho:.3f} (p={pval:.2e}), concordance={conc:.1f}%")
            for pw, ve, vg in zip(valid_pws, d_emt, d_gse):
                rep_rows.append({
                    "compartment": clabel, "pathway": pw,
                    "emtab8142_delta": round(float(ve), 5),
                    "gse153760_delta": round(float(vg), 5),
                    "same_direction": bool(np.sign(ve) == np.sign(vg)),
                })
    note_str = f"GSE153760 matched replication ({n_cells_total:,} cells): " + (" | ".join(notes) if notes else "No matched compartments.")
    return pd.DataFrame(rep_rows), pde4_gse_df, note_str


# =============================================================================
# 7. PUBLICATION FIGURE SUITE (4 FOCUSED FIGURES: 300 DPI PNG + VECTOR SVG)
# =============================================================================
def save_fig_both(fig, stem: str):
    fig.savefig(RESULTS_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(RESULTS_DIR / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def generate_v3_figures(gsea_df, expr_comp_df, lr_df, gate_df, rep_df, cov_df):
    fig, ax = plt.subplots(figsize=(10, 6.5))
    if not gsea_df.empty:
        sub = gsea_df[gsea_df["contrast"] == "AD_Lesional_vs_Healthy"].dropna(subset=["NES", "FDR q-val"]).head(18)
        if not sub.empty:
            y = np.arange(len(sub))
            colors = ["#B91C1C" if n > 0 else "#1D4ED8" for n in sub["NES"]]
            ax.barh(y, sub["NES"], color=colors)
            ax.set_yticks(y)
            ax.set_yticklabels([f"[{r['compartment'][:10]}] {str(r['Term'])[:42]}" for _, r in sub.iterrows()], fontsize=8)
            ax.invert_yaxis()
            ax.axvline(0, color="#111827", lw=0.8)
            ax.set_xlabel("Normalized Enrichment Score (NES)")
            ax.set_title("Fig 1. Unbiased Genome-Wide GOBP & KEGG Enrichment (AD_Lesional vs Healthy)")
    save_fig_both(fig, "fig1_103F_v3_1_gobp_kegg_landscape")

    fig, ax = plt.subplots(figsize=(9.5, 6))
    sub_p = expr_comp_df[(expr_comp_df["condition"] == "AD_Lesional") & (expr_comp_df["feature"].isin(["PDE4A", "PDE4B", "PDE4C", "PDE4D"]))]
    if not sub_p.empty:
        piv = sub_p.pivot_table(index="cell_type", columns="feature", values="pct_detected", fill_value=0.0)
        piv = piv.reindex(columns=[c for c in ["PDE4A", "PDE4B", "PDE4C", "PDE4D"] if c in piv.columns])
        piv = piv.sort_values("PDE4D" if "PDE4D" in piv.columns else piv.columns[0], ascending=True)
        piv.plot(kind="barh", ax=ax, color=["#64748B", "#0F766E", "#DC2626", "#B45309"])
        ax.set_xlabel("% Cells Detected (AD_Lesional)")
        ax.set_title("Fig 2. PDE4 Isoform Orthogonality: PDE4B (Myeloid/KC) vs PDE4D (ILC2/Lymphoid)")
        ax.legend(frameon=False, loc="lower right")
    save_fig_both(fig, "fig2_103F_v3_1_pde4_orthogonality")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5))
    if not lr_df.empty:
        top_lr = lr_df.sort_values("delta_flux_AD_vs_Healthy", ascending=False).head(12)
        y = np.arange(len(top_lr))
        ax1.barh(y, top_lr["delta_flux_AD_vs_Healthy"], color="#0F766E")
        ax1.set_yticks(y)
        ax1.set_yticklabels([f"{r['pathway']}: {str(r['sender'])[:10]}->{str(r['receiver'])[:10]}" for _, r in top_lr.iterrows()], fontsize=8)
        ax1.invert_yaxis()
        ax1.set_xlabel("ΔFlux (AD_Lesional − Healthy)")
        ax1.set_title("A. AD-Induced Heterodimeric LR ΔFlux")
    if not gate_df.empty:
        conds = [c for c in ["Healthy", "AD_NonLesional", "AD_Lesional", "Psoriasis_Lesional"] if c in gate_df["condition"].unique()]
        piv_g = gate_df[gate_df["condition"].isin(conds)].pivot_table(index="gated_population", columns="condition", values="pct_of_condition", fill_value=0.0)[conds]
        piv_g.plot(kind="bar", ax=ax2, color=["#2563EB", "#D97706", "#B91C1C", "#7C3AED"][:len(conds)])
        ax2.set_ylabel("% of Total Cells")
        ax2.set_title("B. Ambient-Safe Gated Niche Persistence")
        ax2.tick_params(axis="x", rotation=25, labelsize=8)
        ax2.legend(frameon=False, fontsize=8)
    save_fig_both(fig, "fig3_103F_v3_1_heterodimer_flux_and_niches")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5))
    if not rep_df.empty and "gse153760_delta" in rep_df.columns:
        for clabel, col in [("T_NK_Lymphocyte", "#0F766E"), ("Myeloid_DC", "#B45309"), ("Keratinocyte", "#2563EB")]:
            sc = rep_df[rep_df["compartment"] == clabel]
            if not sc.empty:
                ax1.scatter(sc["emtab8142_delta"], sc["gse153760_delta"], label=clabel, color=col, alpha=0.8)
        ax1.axhline(0, color="#9CA3AF", ls="--", lw=0.8)
        ax1.axvline(0, color="#9CA3AF", ls="--", lw=0.8)
        ax1.set_xlabel("E-MTAB-8142 ΔPathway Score")
        ax1.set_ylabel("GSE153760 ΔPathway Score")
        ax1.set_title("A. Compartment-Matched GOBP/KEGG Replication")
        ax1.legend(frameon=False, fontsize=8)
    else:
        ax1.text(0.5, 0.5, "GSE153760 Replication Disabled / Unavailable", ha="center", va="center")
    if not cov_df.empty:
        hm_cols = ["pct_AD_LR_flux_blocked", "ILC2_niche_hit_pct", "TRM_niche_hit_pct", "Fib_IL4R_OSMR_hit_pct", "KC_Hyperprolif_hit_pct", "BasoMast_hit_pct"]
        hm_mat = cov_df.set_index("regimen")[hm_cols]
        im = ax2.imshow(hm_mat.values, aspect="auto", cmap="YlGnBu")
        ax2.set_xticks(np.arange(len(hm_cols)))
        ax2.set_xticklabels(["LR Blocked%", "ILC2%", "TRM%", "Fib IL4R/OSMR%", "KC Hyper%", "BasoMast%"], rotation=30, ha="right", fontsize=8)
        ax2.set_yticks(np.arange(len(hm_mat)))
        ax2.set_yticklabels(hm_mat.index, fontsize=8)
        ax2.set_title("B. Therapeutic Regimen Coverage vs Escape")
        plt.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    save_fig_both(fig, "fig4_103F_v3_1_replication_and_coverage")


# =============================================================================
# 8. MAIN PIPELINE (STUDY 103F v3.1)
# =============================================================================
def run_study_103F_v3_1():
    t0 = time.time()
    audit_notes = []
    print("=" * 108)
    print("STUDY 103F (v3.1): TWO-TIER STANDARDIZED GOBP/KEGG SKIN ATLAS, PAIRED WILCOXON & MATCHED REPLICATION")
    print("=" * 108)

    gobp_full, kegg_full, pinned_sets, gs_audit_df = load_standardized_genesets()
    gs_audit_df.to_csv(RESULTS_DIR / "results_103F_v3_1_geneset_catalog_audit.csv", index=False)

    h5ad_path = resolve_emtab_8142_h5ad()
    anchor_mat, anchor_genes, sc_pw_mat, pw_names, lib_size, obs_df, pb_adata, audit_emtab = stream_two_tier_from_h5ad(
        h5ad_path, pinned_sets, dataset_name="E-MTAB-8142", chunk_size=CHUNK_SIZE
    )
    audit_notes.append(f"E-MTAB-8142 Tier A+B: {audit_emtab['n_cells']:,} cells, {audit_emtab['n_vars_total']:,} total genes, {audit_emtab['n_pb_profiles']} patient pseudobulk profiles, conditions={audit_emtab['condition_counts']}")

    obs_df = compute_ambient_safe_gates(anchor_mat, anchor_genes, obs_df)

    expr_comp_df = summarize_expression_fast(anchor_mat, anchor_genes, obs_df, group_col="compartment_std")
    expr_fine_df = summarize_expression_fast(anchor_mat, anchor_genes, obs_df, group_col="cell_type_std")
    expr_comp_df.to_csv(RESULTS_DIR / "results_103F_v3_1_compartment_anchors.csv", index=False)
    expr_fine_df.to_csv(RESULTS_DIR / "results_103F_v3_1_fine_anchors.csv", index=False)

    print("[STEP 5] Running unbiased genome-wide patient pseudobulk GSEA (GOBP + KEGG)...")
    gsea_df = run_tierA_genomewide_gsea(pb_adata, gobp_full, kegg_full)
    gsea_df.to_csv(RESULTS_DIR / "results_103F_v3_1_tierA_genomewide_gobp_kegg_gsea.csv", index=False)

    print("[STEP 6] Running ambient-safe gated niches & true paired/specificity patient pathway stats...")
    gate_df, pw_stats_df = run_donor_stats_and_gated_pathways(anchor_mat, anchor_genes, sc_pw_mat, pw_names, obs_df)
    gate_df.to_csv(RESULTS_DIR / "results_103F_v3_1_gated_niches_complete_probes.csv", index=False)
    pw_stats_df.to_csv(RESULTS_DIR / "results_103F_v3_1_patient_paired_and_specificity_pw_stats.csv", index=False)

    pde4_audit_df = run_pde4_dropout_audit(anchor_mat, anchor_genes, lib_size, obs_df)
    fisher_df, myeloid_sub_or_df = run_fisher_codetection_ors(anchor_mat, anchor_genes, obs_df)
    pde4_audit_df.to_csv(RESULTS_DIR / "results_103F_v3_1_pde4_umi_dropout_audit.csv", index=False)
    fisher_df.to_csv(RESULTS_DIR / "results_103F_v3_1_fisher_codetection_ors.csv", index=False)
    myeloid_sub_or_df.to_csv(RESULTS_DIR / "results_103F_v3_1_myeloid_subcluster_fisher_ors.csv", index=False)

    lr_df, bypass_df = compute_heterodimer_lr_delta_flux(anchor_mat, anchor_genes, obs_df)
    lr_df.to_csv(RESULTS_DIR / "results_103F_v3_1_heterodimer_lr_delta_flux.csv", index=False)
    bypass_df.to_csv(RESULTS_DIR / "results_103F_v3_1_alarmin_pgd2_bypass_ratios.csv", index=False)

    endo_df = run_103d_endotype_deconvolution(anchor_mat, anchor_genes, obs_df)
    cov_df = run_therapeutic_coverage_simulator(gsea_df, lr_df, gate_df)
    endo_df.to_csv(RESULTS_DIR / "results_103F_v3_1_103D_endotype_deconv.csv", index=False)
    cov_df.to_csv(RESULTS_DIR / "results_103F_v3_1_therapeutic_coverage_simulator.csv", index=False)

    rep_df, pde4_gse_df, rep_note = pd.DataFrame(), pd.DataFrame(), "GSE153760 replication skipped (ENABLE_GSE153760=False)."
    if ENABLE_GSE153760:
        print("[STEP 10] Running compartment-matched external validation on GSE153760...")
        try:
            rep_df, pde4_gse_df, rep_note = run_matched_gse153760_replication(pinned_sets, sc_pw_mat, pw_names, obs_df)
            if not rep_df.empty:
                rep_df.to_csv(RESULTS_DIR / "results_103F_v3_1_gse153760_matched_replication.csv", index=False)
            if not pde4_gse_df.empty:
                pde4_gse_df.to_csv(RESULTS_DIR / "results_103F_v3_1_gse153760_pde4_audit.csv", index=False)
        except Exception as exc:
            rep_note = f"GSE153760 replication error: {exc}"
    audit_notes.append(rep_note)

    stratum_overlay = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC"),
        "n_cells_emtab8142": audit_emtab["n_cells"],
        "top_lr_delta_flux": lr_df.head(15).to_dict(orient="records") if not lr_df.empty else [],
        "therapeutic_coverage": cov_df.to_dict(orient="records") if not cov_df.empty else [],
        "replication_summary": rep_note,
    }
    with open(RESULTS_DIR / "stratum_103F_v3_1_overlay.json", "w", encoding="utf-8") as fh:
        json.dump(stratum_overlay, fh, indent=2, allow_nan=False)

    generate_v3_figures(gsea_df, expr_comp_df, lr_df, gate_df, rep_df, cov_df)

    summary_path = RESULTS_DIR / "study_103F_v3_1_standardized_gobp_kegg_master_summary.txt"
    pde4_comp = expr_comp_df[(expr_comp_df["condition"] == "AD_Lesional") & (expr_comp_df["feature"].isin(["PDE4A", "PDE4B", "PDE4C", "PDE4D"]))].pivot_table(index="cell_type", columns="feature", values=["mean_expr", "pct_detected"]).round(3)

    lines = [
        "=" * 112,
        "STUDY 103F (v3.1): TWO-TIER STANDARDIZED GOBP/KEGG 500k-CELL SKIN ATLAS — COMPREHENSIVE MASTER SUMMARY",
        "=" * 112,
        f"Generated (UTC)    : {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}",
        f"Total Runtime      : {time.time() - t0:.1f} s",
        f"Total Cells        : {audit_emtab['n_cells']:,} (100% streamed, zero rare-cell subsampling)",
        f"Transcriptome Vars : {audit_emtab['n_vars_total']:,} genes | Patient Pseudobulk Profiles: {audit_emtab['n_pb_profiles']}",
        f"Standardized Libs  : GO_Biological_Process_2023 ({len(gobp_full):,} terms) & KEGG_2021_Human ({len(kegg_full):,} terms)",
        "\n" + "=" * 112,
        "SECTION 1. PINNED STANDARDIZED GOBP & KEGG CATALOG AUDIT (ALL SYNONYM-RECOVERED)",
        "=" * 112,
        gs_audit_df.to_string(index=False),
        "\n" + "=" * 112,
        "SECTION 2. TIER A — UNBIASED GENOME-WIDE GOBP/KEGG GSEA (TOP 25 AD_LESIONAL vs HEALTHY)",
        "=" * 112,
        gsea_df[gsea_df["contrast"] == "AD_Lesional_vs_Healthy"][["compartment", "library", "Term", "NES", "FDR q-val", "Lead_genes"]].head(25).to_string(index=False) if not gsea_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 3. TIER A — DISEASE SPECIFICITY (TOP 20 AD_LESIONAL vs PSORIASIS_LESIONAL GSEA)",
        "=" * 112,
        gsea_df[gsea_df["contrast"] == "AD_Lesional_vs_Psoriasis_Lesional"][["compartment", "library", "Term", "NES", "FDR q-val"]].head(20).to_string(index=False) if not gsea_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 4. PDE4A / PDE4B / PDE4C / PDE4D COMPARTMENT PARTITION (AD_LESIONAL, PERICYTE & VE3 SEPARATED)",
        "=" * 112,
        pde4_comp.to_string() if not pde4_comp.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 5. PDE4C / PDE4B / PDE4D UMI-DEPTH DROPOUT AUDIT (QUARTILES IN AD_LESIONAL)",
        "=" * 112,
        pde4_audit_df.to_string(index=False) if not pde4_audit_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 6A. RAW-UMI 2x2 FISHER EXACT CO-DETECTION ODDS RATIOS (COARSE COMPARTMENTS, TOP 25)",
        "=" * 112,
        fisher_df.head(25).to_string(index=False) if not fisher_df.empty else "[NONE]",
        "\n--- 6B. FINE MYELOID SUBCLUSTER FISHER ORs (RESOLVING POOLED MYELOID_DC SIMPSON'S PARADOX) ---",
        myeloid_sub_or_df.to_string(index=False) if not myeloid_sub_or_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 7. HETERODIMERIC LIGAND-RECEPTOR ΔFLUX (TOP 25 AD_LESIONAL vs HEALTHY)",
        "=" * 112,
        lr_df.head(25).to_string(index=False) if not lr_df.empty else "[NONE]",
        "\n--- 7B. ALARMIN + PGD2 BYPASS RATIO PER RECEIVER (AD_LESIONAL) ---",
        bypass_df.head(15).to_string(index=False) if not bypass_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 8. AMBIENT-SAFE GATED NICHES (COMPLETE PROBES: PDE4D, CYSLTR2, JAK1, STAT3/6, OX40L & GOBP/KEGG)",
        "=" * 112,
        gate_df.to_string(index=False) if not gate_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 9. PATIENT-LEVEL PAIRED WILCOXON (AD_LS vs AD_NL) & AD vs PSORIASIS STANDARDIZED PATHWAY STATS (TOP 30)",
        "=" * 112,
        pw_stats_df[pw_stats_df["contrast"].isin(["AD_Lesional_vs_AD_NonLesional", "AD_Lesional_vs_Psoriasis_Lesional"])].head(30).to_string(index=False) if not pw_stats_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 10. STUDY 103D 6-GENE ENDOTYPE DECONVOLUTION (AD_LESIONAL DONORS)",
        "=" * 112,
        endo_df.to_string(index=False) if not endo_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 11. STANDARDIZED PATHWAY-LEVEL THERAPEUTIC COVERAGE & ESCAPE SIMULATOR (WITH JAK1 & ANTI-OX40L)",
        "=" * 112,
        cov_df.to_string(index=False) if not cov_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 12. COMPARTMENT-MATCHED EXTERNAL VALIDATION (GSE153760 SUCTION BLISTER & PDE4 CROSS-CHECK)",
        "=" * 112,
        rep_note,
        "\n--- 12B. GSE153760 PDE4A / PDE4B / PDE4C / PDE4D DETECTION (% IN AD_LESIONAL) ---",
        pde4_gse_df.to_string(index=False) if not pde4_gse_df.empty else "[NONE]",
        "\n" + "=" * 112,
        "SECTION 13. AUDIT NOTES & OUTPUT MANIFEST",
        "=" * 112,
    ] + [f"  - {n}" for n in audit_notes]

    summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    zip_path = Path("study_103F_v3_1_standardized_gobp_kegg_results.zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(RESULTS_DIR.glob("*")):
            if p.is_file():
                zf.write(p, arcname=p.name)

    print(f"\n[OK] Written {summary_path} & {zip_path}")
    if IN_COLAB:
        from google.colab import files  # type: ignore
        files.download(str(summary_path))
        files.download(str(zip_path))


if __name__ == "__main__":
    run_study_103F_v3_1()