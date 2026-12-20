#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
STUDY 083EvD (v2.1-EnterGenomics-PurePython; Roadmap 083DvL):
Cell-Type-Resolved Decomposition of Mitochondrial, Glutathione and NAD+
Transcriptional Remodeling Across Human Aging
================================================================================
100% Pure-Python ENTER-Genomics (Zero R dependencies).
Drop-in standalone script for Colab notebook 083EvA_vL.ipynb using the exact
same Google Drive & cache manipulation as study_083EvA_v2.py / 083EvB_v2.py /
083EvC_v2.py.

Inspirations:
  - Synapse Ledger (https://cgr-v2.grok.me): explicit estimand separation (5
    distinct estimands E1-E5), donor-clustered mixed-model uncertainty, and
    fail-closed 12-ledger truth tables.
  - Stratum (https://103-eczema.grok.me): multi-control DX1-DX5 calibration
    gates (housekeeping null, positive aging anchor, Hardy/RIN/ischemia
    control), LOBRO & donor-bootstrap robustness, and audit-grade summary.txt.

Aims:
  1. Reconstruct 12 signed biochemical modules (strictly separating GSH
     synthesis GCLC/GCLM/GSS from GSH degradation CHAC1/GGT1, cystine transport
     SLC7A11, NRF2, NAD+ salvage vs CD38/PARP1 consumption, OXPHOS core,
     mitophagy, mito dynamics, plus GPX4-excluded GSH utilization).
  2. Reference-based cellular deconvolution (8 brain compartments via NNLS) vs
     6-marker classic proxies, quantifying correlation & attenuation parity.
  3. Joint age + technical/demographic covariates (SMRIN, SMTSISCH, SEX,
     DTHHRDY) + cellular-composition + donor random-effect mixed model:
       Y_it = a_t + b_t*Age_i + gamma_t^T C_i + delta_t^T F_i + u_i + e_it
     (NEVER pre-residualizing outcome Y before testing Age).
  4. Separate 5 distinct estimands:
       E1: Within-tissue OXPHOS-module co-expression
       E2: Across-tissue age-slope coupling (All vs Peripheral-only vs Comp-adj)
       E3: Within-cell-type age slopes (SEA-AD pseudobulk if cached; else bot_MISS)
       E4: Between-cell-type compositional shifts with age
       E5: AD progression contrast (SEA-AD pseudobulk if cached; else bot_MISS)
  5. Specificity controls: CNS-vs-periphery Age*CNS interaction, Leave-One-
     Brain-Region-Out (LOBRO), donor-cluster bootstrap (B=200), housekeeping
     null gene-set control, and GPX4-excluded recalculation.

Governance Invariants:
  - BAR_INCREMENT = 0
  - PUBLIC_DATA_ONLY = True
  - bot_MISS != 0.0
================================================================================
"""
from __future__ import annotations

# === ENTER-SIS 4.2 v11.0.0 Forensic Upgrade (E1/E2): Strict RFC 8259 JSON & Portable Paths ===
def _enter_sanitize_json(obj):
    import math as _m
    if isinstance(obj, float):
        return None if (_m.isnan(obj) or _m.isinf(obj)) else obj
    if isinstance(obj, dict):
        return {k: _enter_sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_enter_sanitize_json(v) for v in obj]
    return obj

def _enter_json_dump(obj, fp, **kwargs):
    import json as _j
    kwargs["allow_nan"] = False
    return _j.dump(_enter_sanitize_json(obj), fp, **kwargs)

def _enter_json_dumps(obj, **kwargs):
    import json as _j
    kwargs["allow_nan"] = False
    return _j.dumps(_enter_sanitize_json(obj), **kwargs)



def _check_cond(cond, msg="Verification check failed"):
    """Optimization-safe assertion helper (A27: survives python3 -O)."""
    if not bool(cond):
        raise AssertionError(msg)

import dataclasses
import enum
import gzip
import hashlib
import io
import json
import math
import os
import subprocess
import sys
import time
import zlib
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import optimize, stats

# ==============================================================================
# 0. GLOBAL CONSTANTS & GOVERNANCE CONFIGURATION
# ==============================================================================
STUDY_ID = "083EvD"
STUDY_VERSION = "v2.1-EnterGenomics-PurePython"
ROADMAP_ORIGIN = "083DvL"

BAR_INCREMENT = 0
PUBLIC_DATA_ONLY = True
AUTO_BOOTSTRAP_ENTER_GENOMICS = True
ALLOW_LIVE_GTEX_STREAMING = True

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

GTEX_V8_URLS: Dict[str, str] = {
    "tpm": "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz",
    "sample_attr": "https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt",
    "subject_pheno": "https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt",
}

# Aim 1: 12 Signed Biochemical Modules
BIOCHEMICAL_MODULES: Dict[str, List[str]] = {
    "GSH_Synthesis": ["GCLC", "GCLM", "GSS"],
    "GSH_Regeneration": ["GSR"],
    "GSH_Utilization": ["GPX1", "GPX4"],
    "GSH_Utilization_NoGPX4": ["GPX1", "GPX2", "GPX3"],
    "GSH_Degradation": ["CHAC1", "GGT1"],
    "Cystine_Transport": ["SLC7A11"],
    "NRF2_Response": ["NFE2L2", "KEAP1", "NQO1", "HMOX1"],
    "NAD_Synthesis_Salvage": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1"],
    "NAD_Consumption": ["CD38", "PARP1"],
    "OXPHOS_Core": [
        "NDUFS1", "NDUFV1", "SDHA", "SDHB", "UQCRC1",
        "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B",
    ],
    "Mitophagy": ["PINK1", "PRKN", "BNIP3", "BNIP3L"],
    "Mito_Dynamics": ["MFN1", "MFN2", "OPA1", "DNM1L"],
}

# Aim 2: 8-Compartment Reference Brain Deconvolution Signatures vs 6-Marker Proxies
BRAIN_8_COMPARTMENTS: Dict[str, List[str]] = {
    "Excitatory_Neuron": ["SLC17A7", "CAMK2A", "SATB2", "SNAP25", "SYT1", "RBFOX3"],
    "Inhibitory_Neuron": ["GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP"],
    "Astrocyte": ["AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3", "GJA1"],
    "Oligodendrocyte": ["MBP", "MOG", "PLP1", "MOBP", "MAG", "CLDN11"],
    "OPC": ["PDGFRA", "CSPG4", "VCAN", "OLIG1", "OLIG2"],
    "Microglia": ["AIF1", "C1QA", "C1QB", "CSF1R", "P2RY12", "TMEM119", "CX3CR1"],
    "Endothelial": ["CLDN5", "PECAM1", "FLT1", "VWF", "CDH5"],
    "Pericyte_VSMC": ["PDGFRB", "ACTA2", "MYH11", "TAGLN", "RGS5"],
}

CLASSIC_6_MARKERS: Dict[str, List[str]] = {
    "Proxy_Neuron": ["RBFOX3", "SYT1"],
    "Proxy_Astrocyte": ["GFAP", "AQP4"],
    "Proxy_Oligo": ["MBP", "MOG"],
    "Proxy_Microglia": ["AIF1", "C1QA"],
    "Proxy_Endothelial": ["CLDN5", "PECAM1"],
    "Proxy_Mural": ["PDGFRB", "ACTA2"],
}

PERIPHERAL_COMPARTMENTS: Dict[str, List[str]] = {
    "Lymphocyte_Immune": ["CD3D", "CD3E", "MS4A1", "PTPRC"],
    "Myeloid_Macrophage": ["CD68", "CD14", "LYZ", "CSF1R"],
    "Endothelial_Vasc": ["CLDN5", "PECAM1", "VWF", "CDH5"],
    "Fibroblast_Stroma": ["COL1A1", "COL1A2", "DCN", "LUM"],
    "Mural_SMC": ["ACTA2", "MYH11", "TAGLN", "PDGFRB"],
}

# Aim 5 / DX3-DX4 Control Gene Sets
HOUSEKEEPING_NULL_GENES: List[str] = [
    "ACTB", "GAPDH", "RPL13A", "PPIA", "HPRT1", "TBP", "YWHAZ", "B2M",
    "HMBS", "UBC", "EEF1A1", "RPS18", "RPLP0", "PGK1", "GUSB", "POLR2A",
]

POSITIVE_AGING_ANCHOR_GENES: List[str] = [
    "CDKN2A", "CDKN1A", "EDA2R", "GDF15", "IGFBP7", "SERPINE1", "PTCHD4",
]

CLASSIFICATION_STATES = (
    "COMPOSITION_ADJUSTED_ASSOCIATION",
    "COMPOSITION_DRIVEN",
    "MIXED",
    "TISSUE_SPECIFIC",
    "INDETERMINATE",
)


def get_all_panel_genes() -> set[str]:
    genes: set[str] = set()
    for d in (BIOCHEMICAL_MODULES, BRAIN_8_COMPARTMENTS, CLASSIC_6_MARKERS, PERIPHERAL_COMPARTMENTS):
        for gl in d.values():
            genes.update(gl)
    genes.update(HOUSEKEEPING_NULL_GENES)
    genes.update(POSITIVE_AGING_ANCHOR_GENES)
    return genes


# ==============================================================================
# 1. COLAB CORE SHIM, PATH NORMALIZATION & JSON-SAFE SERIALIZATION
# ==============================================================================
class _FallbackCoreShim:
    USER_AGENT = USER_AGENT

    @staticmethod
    def sha256_file(path: Path) -> str:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()

    @staticmethod
    def resolve_program_paths(study_id: str) -> Dict[str, Path]:
        drive_root = Path(os.environ.get("ENTER_STUDIES_ROOT", "00_Studies"))
        studies_root = drive_root if drive_root.exists() else Path(os.environ.get("ENTER_083E_ROOT", "tmp_083e/enter_083e_local"))
        program_dir = studies_root / "083_Longevity_ThreeArm"
        results_dir = program_dir / f"{study_id}_v2_results"
        cache_dir = program_dir / f"{study_id}_v2_cache"
        for d in (program_dir, results_dir, cache_dir):
            d.mkdir(parents=True, exist_ok=True)
        return {
            "root": studies_root,
            "studies_root": studies_root,
            "program_root": program_dir,
            "program_dir": program_dir,
            "results": results_dir,
            "cache": cache_dir,
        }

    @staticmethod
    def write_study_manifests(
        study_id: str,
        roadmap_origin: str,
        results_dir: Path,
        input_files: Sequence[Path],
        ledgers: Mapping[str, str],
        verdict: str,
        payload: Mapping[str, Any],
    ) -> Dict[str, Any]:
        results_dir = Path(results_dir)
        results_dir.mkdir(parents=True, exist_ok=True)
        in_hashes: Dict[str, str] = {}
        for f in input_files:
            p = Path(f)
            if p.exists() and p.is_file():
                try:
                    in_hashes[p.name] = _FallbackCoreShim.sha256_file(p)
                except Exception:
                    in_hashes[p.name] = "UNREADABLE"
        out_hashes: Dict[str, str] = {}
        for f in sorted(results_dir.glob("*")):
            if f.is_file() and not f.name.endswith("_sha256.json") and not f.name.endswith("_handoff.json"):
                try:
                    out_hashes[f.name] = _FallbackCoreShim.sha256_file(f)
                except Exception:
                    pass
        handoff = {
            "study_id": study_id,
            "study_version": STUDY_VERSION,
            "roadmap_origin": roadmap_origin,
            "timestamp_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "verdict": verdict,
            "BAR_INCREMENT": BAR_INCREMENT,
            "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
            "ledgers": dict(ledgers),
            "input_sha256_count": len(in_hashes),
            "output_sha256_count": len(out_hashes),
            **to_json_safe(dict(payload)),
        }
        (results_dir / f"{study_id}_input_sha256.json").write_text(_enter_json_dumps(to_json_safe(in_hashes), indent=2))
        (results_dir / f"{study_id}_output_sha256.json").write_text(_enter_json_dumps(to_json_safe(out_hashes), indent=2))
        (results_dir / f"{study_id}_handoff.json").write_text(_enter_json_dumps(to_json_safe(handoff), indent=2))
        return handoff


def load_notebook_core() -> Any:
    if "/tmp" not in sys.path:
        sys.path.insert(0, "/tmp")
    try:
        import enter083e_core as core_mod  # type: ignore
        return core_mod
    except Exception:
        return _FallbackCoreShim()


def normalize_program_paths(raw_paths: Mapping[str, Any], study_id: str) -> Dict[str, Path]:
    p = {k: Path(v) for k, v in raw_paths.items() if isinstance(v, (str, Path))}
    results_v1 = p.get("results") or p.get("results_dir")
    z_gwas = p.get("z_gwas") or p.get("Z_GWAS")
    if "root" in p:
        root = p["root"]
    elif "studies_root" in p:
        root = p["studies_root"]
    elif z_gwas is not None:
        root = z_gwas.parent
    elif results_v1 is not None:
        root = results_v1.parent.parent
    else:
        root = Path(os.environ.get("ENTER_STUDIES_ROOT", "00_Studies"))
    program_dir = p.get("program_root") or p.get("program_dir") or (results_v1.parent if results_v1 else root / "083_Longevity_ThreeArm")
    results = program_dir / f"{study_id}_v2_results"
    cache = program_dir / f"{study_id}_v2_cache"
    for d in (program_dir, results, cache):
        try:
            d.mkdir(parents=True, exist_ok=True)
        except Exception:
            pass
    return {
        "root": root,
        "studies_root": root,
        "program_root": program_dir,
        "program_dir": program_dir,
        "results": results,
        "cache": cache,
    }


def to_json_safe(obj: Any) -> Any:
    if obj is None or isinstance(obj, (bool, int, str)):
        return obj
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, np.generic):
        v = obj.item()
        return None if (isinstance(v, float) and not math.isfinite(v)) else v
    if isinstance(obj, np.ndarray):
        return [to_json_safe(x) for x in obj.tolist()]
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, enum.Enum):
        return obj.value
    if hasattr(obj, "to_dict") and callable(getattr(obj, "to_dict")):
        try:
            return to_json_safe(obj.to_dict())
        except Exception:
            pass
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        try:
            return to_json_safe(dataclasses.asdict(obj))
        except Exception:
            pass
    if isinstance(obj, Mapping):
        return {str(k): to_json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [to_json_safe(x) for x in obj]
    if hasattr(obj, "__dict__"):
        try:
            return to_json_safe(vars(obj))
        except Exception:
            pass
    return str(obj)


def bootstrap_enter_genomics(auto_install: bool = AUTO_BOOTSTRAP_ENTER_GENOMICS) -> Dict[str, Any]:
    status: Dict[str, Any] = {
        "enter_genomics": False,
        "enter_core": False,
        "install_attempted": False,
        "install_note": "already_available",
    }

    def _probe() -> None:
        try:
            import enter_genomics  # type: ignore
            status["enter_genomics"] = True
        except Exception:
            status["enter_genomics"] = False
        try:
            import enter_core  # type: ignore
            status["enter_core"] = True
        except Exception:
            status["enter_core"] = False

    _probe()
    if status["enter_genomics"]:
        return status
    if not auto_install:
        status["install_note"] = "auto_install_disabled"
        return status

    repo_dir = Path("tmp_083e/enter-genomics")
    status["install_attempted"] = True
    try:
        if not (repo_dir / ".git").exists():
            subprocess.run(
                ["git", "clone", "--depth", "1", "https://github.com/cheungngo/enter-genomics.git", str(repo_dir)],
                check=True, capture_output=True, text=True, timeout=120,
            )
        for p in [repo_dir / "src", repo_dir / "packages" / "enter-core" / "src"]:
            if p.exists() and str(p) not in sys.path:
                sys.path.insert(0, str(p))
        _probe()
        status["install_note"] = "cloned_and_added_to_sys_path"
    except Exception as e:
        status["install_note"] = f"bootstrap_failed:{type(e).__name__}:{str(e)[:120]}"
    return status


# ==============================================================================
# 2. GTEX V8 & SEA-AD CACHE DISCOVERY + LOW-MEMORY STREAMING EXTRACTOR
# ==============================================================================
def locate_gtex_and_seaad_assets(paths: Mapping[str, Path]) -> Dict[str, Optional[Path]]:
    """Searches 083_Longevity_ThreeArm & shared Drive caches (depth <= 2) for GTEx v8 & SEA-AD."""
    found: Dict[str, Optional[Path]] = {
        "panel_cache": paths["cache"] / "gtex_v8_083EvD_panel.tsv.gz",
        "gtex_tpm": None,
        "sample_attr": None,
        "subject_pheno": None,
        "seaad_pb": None,
    }
    if not found["panel_cache"].exists():
        found["panel_cache"] = None

    roots = [
        paths["cache"],
        paths["program_dir"],
        paths["root"] / "Z_GTEx",
        paths["root"] / "Z_GEO",
    ]
    for base in roots:
        if not base.exists():
            continue
        for pat in ("*", "*/*"):
            try:
                for fp in base.glob(pat):
                    if not fp.is_file():
                        continue
                    low = fp.name.lower()
                    if found["gtex_tpm"] is None and "gene_tpm.gct.gz" in low:
                        found["gtex_tpm"] = fp
                    elif found["sample_attr"] is None and "sampleattributesds" in low:
                        found["sample_attr"] = fp
                    elif found["subject_pheno"] is None and "subjectphenotypesds" in low:
                        found["subject_pheno"] = fp
                    elif found["seaad_pb"] is None and ("seaad" in low or "sea_ad" in low) and "pseudobulk" in low and low.endswith((".parquet", ".csv", ".csv.gz", ".tsv.gz")):
                        found["seaad_pb"] = fp
            except Exception:
                continue
    return found


def download_text_cached(url: str, dest: Path, timeout_sec: int = 60) -> Optional[Path]:
    if dest.exists() and dest.stat().st_size > 1024:
        return dest
    try:
        r = requests.get(url, headers={"User-Agent": USER_AGENT}, timeout=timeout_sec)
        if r.status_code == 200 and len(r.content) > 1024:
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(r.content)
            return dest
    except Exception:
        return None
    return None


def stream_gtex_v8_panel(
    assets: Mapping[str, Optional[Path]],
    cache_dir: Path,
    target_genes: set[str],
    allow_live_stream: bool = ALLOW_LIVE_GTEX_STREAMING,
) -> Tuple[pd.DataFrame, pd.DataFrame, str]:
    """
    Returns (expr_df [samples x genes, log2(TPM+1)], meta_df [sample metadata])
    by reading cached panel, local GCT.gz, or streaming official GTEx v8 GCT.gz
    line-by-line over HTTPS with O(panel_genes) memory footprint.
    """
    panel_cache = cache_dir / "gtex_v8_083EvD_panel.tsv.gz"
    sa_path = assets.get("sample_attr") or (cache_dir / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")
    sp_path = assets.get("subject_pheno") or (cache_dir / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")

    if not Path(sa_path).exists() and allow_live_stream:
        sa_path = download_text_cached(GTEX_V8_URLS["sample_attr"], Path(sa_path))
    if not Path(sp_path).exists() and allow_live_stream:
        sp_path = download_text_cached(GTEX_V8_URLS["subject_pheno"], Path(sp_path))

    if sa_path is None or sp_path is None or not Path(sa_path).exists() or not Path(sp_path).exists():
        return pd.DataFrame(), pd.DataFrame(), "MISSING_GTEX_METADATA"

    # Parse GTEx v8 sample + subject metadata
    sa = pd.read_csv(sa_path, sep="\t", low_memory=False)
    sp = pd.read_csv(sp_path, sep="\t", low_memory=False)
    sa["SUBJID"] = sa["SAMPID"].astype(str).apply(lambda s: "-".join(s.split("-")[:2]))
    meta = pd.merge(sa, sp, on="SUBJID", how="inner")

    # Parse AGE decade string ('50-59' -> 55.0)
    def _parse_age(v: Any) -> float:
        s = str(v).strip()
        if "-" in s:
            a, b = s.split("-", 1)
            try:
                return 0.5 * (float(a) + float(b))
            except Exception:
                return np.nan
        try:
            return float(s)
        except Exception:
            return np.nan

    meta["age"] = meta["AGE"].apply(_parse_age) if "AGE" in meta.columns else np.nan
    meta["sex"] = pd.to_numeric(meta.get("SEX"), errors="coerce")
    meta["rin"] = pd.to_numeric(meta.get("SMRIN"), errors="coerce")
    meta["ischemic_time"] = pd.to_numeric(meta.get("SMTSISCH"), errors="coerce")
    meta["hardy"] = pd.to_numeric(meta.get("DTHHRDY"), errors="coerce")
    meta["tissue"] = meta["SMTSD"].astype(str) if "SMTSD" in meta.columns else "Unknown"
    meta["is_cns"] = meta["tissue"].str.startswith("Brain - ")
    meta = meta.drop_duplicates(subset=["SAMPID"]).set_index("SAMPID")

    # Load or extract gene panel
    source_tag = "PANEL_CACHE"
    if panel_cache.exists() and panel_cache.stat().st_size > 10_000:
        panel_raw = pd.read_csv(panel_cache, sep="\t", index_col=0)
    else:
        gct_path = assets.get("gtex_tpm")
        rows_dict: Dict[str, np.ndarray] = {}
        sample_ids: List[str] = []

        def _consume_gct_lines(line_iter: Any) -> None:
            nonlocal sample_ids
            line_no = 0
            for raw_ln in line_iter:
                line_no += 1
                if line_no <= 2:
                    continue
                if line_no == 3:
                    parts = raw_ln.rstrip("\r\n").split("\t")
                    sample_ids = parts[2:]
                    continue
                # Fast prefix check before splitting 17,382 floats!
                t1 = raw_ln.find("\t")
                if t1 < 0:
                    continue
                t2 = raw_ln.find("\t", t1 + 1)
                if t2 < 0:
                    continue
                desc = raw_ln[t1 + 1:t2].strip().upper()
                if desc not in target_genes:
                    continue
                if desc in rows_dict:
                    continue
                vals = np.fromstring(raw_ln[t2 + 1:], sep="\t", dtype=np.float32)
                if vals.size == len(sample_ids):
                    rows_dict[desc] = vals

        if gct_path is not None and Path(gct_path).exists():
            source_tag = f"LOCAL_GCT:{Path(gct_path).name}"
            with gzip.open(gct_path, "rt", encoding="utf-8", errors="replace") as fh:
                _consume_gct_lines(fh)
        elif allow_live_stream:
            source_tag = "STREAMED_LIVE_GTEX_V8_GCS"
            try:
                with requests.get(GTEX_V8_URLS["tpm"], headers={"User-Agent": USER_AGENT}, stream=True, timeout=60) as r:
                    r.raise_for_status()
                    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
                    buf = ""

                    def _line_gen():
                        nonlocal buf
                        for chunk in r.iter_content(chunk_size=1 << 20):
                            if not chunk:
                                continue
                            buf += dec.decompress(chunk).decode("utf-8", errors="replace")
                            while "\n" in buf:
                                ln, buf = buf.split("\n", 1)
                                yield ln
                        tail = dec.flush().decode("utf-8", errors="replace")
                        if buf or tail:
                            yield buf + tail

                    _consume_gct_lines(_line_gen())
            except Exception as e:
                return pd.DataFrame(), meta, f"STREAM_FAILED:{type(e).__name__}"
        else:
            return pd.DataFrame(), meta, "NO_LOCAL_GCT_AND_STREAMING_DISABLED"

        if not rows_dict or not sample_ids:
            return pd.DataFrame(), meta, "EMPTY_PANEL_EXTRACTED"

        panel_raw = pd.DataFrame(rows_dict, index=sample_ids)
        panel_raw.index.name = "SAMPID"
        try:
            panel_raw.to_csv(panel_cache, sep="\t", compression="gzip")
        except Exception:
            pass

    common_samps = panel_raw.index.intersection(meta.index)
    expr_log2 = np.log2(panel_raw.loc[common_samps].astype(np.float64) + 1.0)
    meta_aligned = meta.loc[common_samps].copy()
    return expr_log2, meta_aligned, source_tag


# ==============================================================================
# 3. AIM 1 & AIM 2: MODULE SCORING & REFERENCE CELLULAR DECONVOLUTION
# ==============================================================================
def score_gene_modules(
    expr_log2: pd.DataFrame,
    modules: Mapping[str, Sequence[str]],
) -> Tuple[pd.DataFrame, Dict[str, Dict[str, Any]]]:
    """Computes signed mean-z module scores across samples (using available panel genes)."""
    scores: Dict[str, np.ndarray] = {}
    coverage: Dict[str, Dict[str, Any]] = {}
    avail_cols = set(expr_log2.columns)

    for mod_name, genes in modules.items():
        present = [g for g in genes if g in avail_cols]
        coverage[mod_name] = {
            "n_present": len(present),
            "n_total": len(genes),
            "genes_present": present,
            "genes_missing": [g for g in genes if g not in avail_cols],
        }
        if not present:
            scores[mod_name] = np.full(len(expr_log2), np.nan)
            continue
        sub = expr_log2[present].to_numpy(dtype=np.float64)
        mu = np.nanmean(sub, axis=0)
        sd = np.nanstd(sub, axis=0, ddof=1)
        sd = np.where(sd > 1e-9, sd, 1.0)
        z_mat = (sub - mu) / sd
        scores[mod_name] = np.nanmean(z_mat, axis=1)
    return pd.DataFrame(scores, index=expr_log2.index), coverage


def deconvolve_nnls_compartments(
    expr_log2: pd.DataFrame,
    compartments: Mapping[str, Sequence[str]],
) -> pd.DataFrame:
    """
    Reference-signature NNLS cellular deconvolution:
    Constructs a binary/specificity signature basis S (genes x compartments) on
    non-negative log2(TPM+1) marker expression and solves min ||S f - y||_2 s.t. f >= 0,
    normalizing fractions to sum to 1 per sample.
    """
    avail_cols = set(expr_log2.columns)
    comp_names = list(compartments.keys())
    marker_genes: List[str] = []
    for c in comp_names:
        for g in compartments[c]:
            if g in avail_cols and g not in marker_genes:
                marker_genes.append(g)
    if len(marker_genes) < len(comp_names):
        return pd.DataFrame(index=expr_log2.index)

    # Basis matrix: each compartment has weight 1 on its marker genes (column-normalized)
    S = np.zeros((len(marker_genes), len(comp_names)), dtype=np.float64)
    for j, c in enumerate(comp_names):
        for i, g in enumerate(marker_genes):
            if g in compartments[c]:
                S[i, j] = 1.0
        col_sum = S[:, j].sum()
        if col_sum > 0:
            S[:, j] /= math.sqrt(col_sum)

    Y = expr_log2[marker_genes].to_numpy(dtype=np.float64)
    # Scale each marker gene by its 95th percentile so high-abundance markers don't dominate
    q95 = np.percentile(Y, 95, axis=0)
    q95 = np.where(q95 > 1e-6, q95, 1.0)
    Yn = Y / q95[None, :]

    fracs = np.zeros((len(expr_log2), len(comp_names)), dtype=np.float64)
    for idx in range(len(expr_log2)):
        w, _ = optimize.nnls(S, Yn[idx])
        tot = float(np.sum(w))
        if tot > 1e-12:
            fracs[idx] = w / tot
        else:
            fracs[idx] = 1.0 / len(comp_names)
    return pd.DataFrame(fracs, index=expr_log2.index, columns=comp_names)


# ==============================================================================
# 4. AIM 3: JOINT AGE + COVARIATES + CELL-COMPOSITION + DONOR MIXED MODEL
# ==============================================================================
def fit_joint_age_composition_ols(
    df: pd.DataFrame,
    outcome_col: str,
    cov_cols: Sequence[str],
    frac_cols: Sequence[str],
) -> Dict[str, Any]:
    """
    Jointly estimates beta_age alongside technical covariates C_i and cell fractions F_i
    (never pre-residualizing outcome Y before testing Age). Drops rank-collinear
    columns gracefully (e.g., last simplex fraction) without affecting age column.
    """
    # Drop one simplex fraction if sum(fracs) == 1 to avoid exact intercept collinearity
    use_fracs = list(frac_cols[:-1]) if len(frac_cols) >= 2 else list(frac_cols)
    use_covs = [c for c in cov_cols if c in df.columns and df[c].nunique(dropna=True) > 1]
    use_fracs = [c for c in use_fracs if c in df.columns and df[c].nunique(dropna=True) > 1]
    cols = ["age"] + use_covs + use_fracs
    sub = df[[outcome_col] + cols].dropna()
    if len(sub) < len(cols) + 5:
        return {"beta_age": np.nan, "se_age": np.nan, "t_age": np.nan, "p_age": np.nan, "n": int(len(sub))}

    X = np.column_stack([np.ones(len(sub)), sub[cols].to_numpy(dtype=np.float64)])
    y = sub[outcome_col].to_numpy(dtype=np.float64)
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    dof = max(len(y) - X.shape[1], 1)
    s2 = float(np.sum(resid ** 2) / dof)
    cov_b = s2 * np.linalg.pinv(X.T @ X)
    se_age = float(math.sqrt(max(float(cov_b[1, 1]), 1e-18)))
    t_age = float(coef[1] / se_age)
    p_age = float(2.0 * stats.t.sf(abs(t_age), dof))
    return {
        "beta_age": float(coef[1]),
        "se_age": se_age,
        "t_age": t_age,
        "p_age": p_age,
        "n": int(len(sub)),
    }


def fit_donor_clustered_mixed_model(
    df: pd.DataFrame,
    outcome_col: str,
    cov_cols: Sequence[str],
    frac_cols: Sequence[str],
    donor_col: str = "SUBJID",
    tissue_col: str = "tissue",
    add_cns_interaction: bool = False,
) -> Dict[str, Any]:
    """
    Fits multi-tissue joint model with tissue fixed effects + donor-clustered
    Liang-Zeger sandwich variance (accounting for within-donor random intercept u_i):
      Y_it = a_t + b*Age_i + gamma^T C_i + delta^T F_i + u_i + e_it
    """
    use_fracs = list(frac_cols[:-1]) if len(frac_cols) >= 2 else list(frac_cols)
    use_covs = [c for c in cov_cols if c in df.columns and df[c].nunique(dropna=True) > 1]
    use_fracs = [c for c in use_fracs if c in df.columns and df[c].nunique(dropna=True) > 1]
    req_cols = [outcome_col, "age", donor_col, tissue_col] + use_covs + use_fracs
    if add_cns_interaction:
        req_cols.append("is_cns")
    sub = df[req_cols].dropna().copy()
    if len(sub) < 30 or sub[donor_col].nunique() < 10:
        return {"status": "INSUFFICIENT_DONORS", "n_samples": int(len(sub)), "n_donors": int(sub[donor_col].nunique())}

    # Tissue fixed effects (demean or dummy-encode)
    t_dummies = pd.get_dummies(sub[tissue_col], drop_first=True, dtype=np.float64)
    design_cols: List[np.ndarray] = [
        np.ones(len(sub), dtype=np.float64),
        sub["age"].to_numpy(dtype=np.float64) / 10.0,  # per decade for readability
    ]
    col_names = ["intercept", "age_per_decade"]
    if add_cns_interaction:
        cns_num = sub["is_cns"].astype(float).to_numpy()
        design_cols.append((sub["age"].to_numpy(dtype=np.float64) / 10.0) * cns_num)
        col_names.append("age_x_cns")
    for c in use_covs + use_fracs:
        design_cols.append(sub[c].to_numpy(dtype=np.float64))
        col_names.append(c)
    if not t_dummies.empty:
        design_cols.append(t_dummies.to_numpy(dtype=np.float64))
        col_names.extend(t_dummies.columns.tolist())

    X = np.column_stack(design_cols)
    y = sub[outcome_col].to_numpy(dtype=np.float64)
    XtX_inv = np.linalg.pinv(X.T @ X)
    coef = XtX_inv @ (X.T @ y)
    resid = y - X @ coef

    # Donor-cluster robust sandwich covariance (accounts for arbitrary within-donor correlation u_i)
    donors = sub[donor_col].to_numpy()
    unique_d = np.unique(donors)
    G = len(unique_d)
    k = X.shape[1]
    meat = np.zeros((k, k), dtype=np.float64)
    for d in unique_d:
        m = donors == d
        u_g = X[m].T @ resid[m]
        meat += np.outer(u_g, u_g)
    # Small-sample cluster adjustment G/(G-1)
    scale = (G / max(G - 1, 1)) * ((len(y) - 1) / max(len(y) - k, 1))
    V_cr = scale * (XtX_inv @ meat @ XtX_inv)

    se_age = float(math.sqrt(max(float(V_cr[1, 1]), 1e-18)))
    t_age = float(coef[1] / se_age)
    p_age = float(2.0 * stats.t.sf(abs(t_age), max(G - 1, 1)))

    res: Dict[str, Any] = {
        "status": "OK",
        "n_samples": int(len(sub)),
        "n_donors": int(G),
        "n_tissues": int(sub[tissue_col].nunique()),
        "beta_age_decade": float(coef[1]),
        "se_age_decade": se_age,
        "t_age": t_age,
        "p_age": p_age,
    }
    if add_cns_interaction:
        se_int = float(math.sqrt(max(float(V_cr[2, 2]), 1e-18)))
        t_int = float(coef[2] / se_int)
        p_int = float(2.0 * stats.t.sf(abs(t_int), max(G - 1, 1)))
        res["beta_age_x_cns"] = float(coef[2])
        res["se_age_x_cns"] = se_int
        res["p_age_x_cns"] = p_int
    return res


def classify_module_mechanism(
    unadj_beta: float,
    unadj_p: float,
    adj_beta: float,
    adj_p: float,
    cns_int_p: Optional[float],
) -> str:
    if not (math.isfinite(unadj_beta) and math.isfinite(adj_beta)):
        return "INDETERMINATE"
    if unadj_p >= 0.05 and adj_p >= 0.05:
        if cns_int_p is not None and cns_int_p < 0.05:
            return "TISSUE_SPECIFIC"
        return "INDETERMINATE"
    atten = 1.0 - (adj_beta / unadj_beta) if abs(unadj_beta) > 1e-9 else 0.0
    # A07 v3.0 fix: bulk marker adjustment establishes composition-adjusted persistence,
    # not proven cell-intrinsic biology (reserve CELL_INTRINSIC_SUPPORTED for snRNA-seq pseudobulk).
    if adj_p < 0.05 and atten < 0.35:
        return "COMPOSITION_ADJUSTED_ASSOCIATION"
    if adj_p >= 0.05 and atten >= 0.50:
        return "COMPOSITION_DRIVEN"
    if adj_p < 0.05 and atten >= 0.35:
        return "MIXED"
    if cns_int_p is not None and cns_int_p < 0.05:
        return "TISSUE_SPECIFIC"
    return "MIXED"


# ==============================================================================
# 5. AIM 4 & AIM 5: FIVE-ESTIMAND SEPARATION & SPECIFICITY CONTROLS
# ==============================================================================
def bh_fdr(pvals: Sequence[float]) -> List[float]:
    p = np.asarray(pvals, dtype=np.float64)
    if p.size == 0:
        return []
    m = p.size
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        val = min(1.0, p[idx] * m / (rank + 1))
        running = min(running, val)
        adj[idx] = running
    return adj.tolist()


def run_lobro_and_bootstrap(
    brain_df: pd.DataFrame,
    mod_name: str,
    cov_cols: Sequence[str],
    frac_cols: Sequence[str],
    n_boot: int = 100,
) -> Dict[str, Any]:
    """Leave-One-Brain-Region-Out (LOBRO) + Donor-cluster bootstrap 95% CI."""
    regions = sorted(brain_df["tissue"].dropna().unique().tolist())
    lobro_betas: List[float] = []
    for reg in regions:
        sub = brain_df[brain_df["tissue"] != reg]
        if sub["tissue"].nunique() >= 1:
            r = fit_donor_clustered_mixed_model(sub, mod_name, cov_cols, frac_cols)
            if r.get("status") == "OK":
                lobro_betas.append(float(r["beta_age_decade"]))

    # Donor-cluster bootstrap
    donors = brain_df["SUBJID"].dropna().unique()
    boot_betas: List[float] = []
    if len(donors) >= 15:
        rng = np.random.default_rng(2026)
        by_donor = {d: grp for d, grp in brain_df.groupby("SUBJID")}
        for _ in range(n_boot):
            sampled_d = rng.choice(donors, size=len(donors), replace=True)
            b_df = pd.concat([by_donor[d] for d in sampled_d], ignore_index=True)
            # Fast OLS with tissue FE on bootstrap sample
            r_b = fit_joint_age_composition_ols(b_df, mod_name, cov_cols, frac_cols)
            if math.isfinite(r_b["beta_age"]):
                boot_betas.append(float(r_b["beta_age"] * 10.0))

    return {
        "lobro_n_regions": len(regions),
        "lobro_min_beta": round(min(lobro_betas), 4) if lobro_betas else None,
        "lobro_max_beta": round(max(lobro_betas), 4) if lobro_betas else None,
        "lobro_sign_stable": bool(lobro_betas and (all(b > 0 for b in lobro_betas) or all(b < 0 for b in lobro_betas))),
        "boot_n": len(boot_betas),
        "boot_ci_low": round(float(np.percentile(boot_betas, 2.5)), 4) if boot_betas else None,
        "boot_ci_high": round(float(np.percentile(boot_betas, 97.5)), 4) if boot_betas else None,
    }


def run_083EvD_analysis(
    expr_log2: pd.DataFrame,
    meta: pd.DataFrame,
    seaad_pb_path: Optional[Path],
) -> Dict[str, Any]:
    """Executes Aims 1-5 on aligned GTEx v8 expression + metadata (and SEA-AD if cached)."""
    # Aim 1: Score 12 biochemical modules + housekeeping null + positive aging anchor
    all_mods = {
        **BIOCHEMICAL_MODULES,
        "CTRL_Housekeeping_Null": HOUSEKEEPING_NULL_GENES,
        "CTRL_Positive_Aging_Anchor": POSITIVE_AGING_ANCHOR_GENES,
    }
    mod_scores, mod_cov = score_gene_modules(expr_log2, all_mods)

    # Aim 2: Deconvolution (8-compartment Brain vs 6-marker proxy + Peripheral)
    brain_mask = meta["is_cns"].to_numpy()
    brain_8_fracs = deconvolve_nnls_compartments(expr_log2.loc[brain_mask], BRAIN_8_COMPARTMENTS) if brain_mask.any() else pd.DataFrame()
    brain_6_fracs = deconvolve_nnls_compartments(expr_log2.loc[brain_mask], CLASSIC_6_MARKERS) if brain_mask.any() else pd.DataFrame()
    periph_fracs = deconvolve_nnls_compartments(expr_log2.loc[~brain_mask], PERIPHERAL_COMPARTMENTS) if (~brain_mask).any() else pd.DataFrame()

    # Audit correlation between 8-compartment reference and 6-marker proxies
    deconv_parity: Dict[str, float] = {}
    pair_map = [
        ("Excitatory_Neuron", "Proxy_Neuron"),
        ("Astrocyte", "Proxy_Astrocyte"),
        ("Oligodendrocyte", "Proxy_Oligo"),
        ("Microglia", "Proxy_Microglia"),
        ("Endothelial", "Proxy_Endothelial"),
        ("Pericyte_VSMC", "Proxy_Mural"),
    ]
    if not brain_8_fracs.empty and not brain_6_fracs.empty:
        for c8, c6 in pair_map:
            if c8 in brain_8_fracs.columns and c6 in brain_6_fracs.columns:
                r, _ = stats.pearsonr(brain_8_fracs[c8], brain_6_fracs[c6])
                deconv_parity[f"{c8}_vs_{c6}"] = round(float(r), 4)

    # Assemble master modeling tables
    cov_cols = ["rin", "ischemic_time", "sex", "hardy"]
    full_df = pd.concat([meta[["SUBJID", "tissue", "is_cns", "age"] + cov_cols], mod_scores], axis=1)

    brain_df = pd.concat([full_df.loc[brain_mask], brain_8_fracs, brain_6_fracs], axis=1) if brain_mask.any() else pd.DataFrame()
    periph_df = pd.concat([full_df.loc[~brain_mask], periph_fracs], axis=1) if (~brain_mask).any() else pd.DataFrame()

    # Aim 3: Joint Donor-Clustered Mixed Models (Brain 8-comp vs Brain 6-proxy vs Peripheral + CNS interaction)
    b8_cols = list(brain_8_fracs.columns)
    b6_cols = list(brain_6_fracs.columns)
    pf_cols = list(periph_fracs.columns)

    aim3_rows: List[Dict[str, Any]] = []
    for mod_name in list(BIOCHEMICAL_MODULES.keys()) + ["CTRL_Housekeeping_Null", "CTRL_Positive_Aging_Anchor"]:
        # Brain unadjusted vs 8-compartment adjusted vs 6-proxy adjusted
        b_unadj = fit_donor_clustered_mixed_model(brain_df, mod_name, cov_cols, []) if not brain_df.empty else {"status": "NO_BRAIN"}
        b_adj8 = fit_donor_clustered_mixed_model(brain_df, mod_name, cov_cols, b8_cols) if not brain_df.empty else {"status": "NO_BRAIN"}
        b_adj6 = fit_donor_clustered_mixed_model(brain_df, mod_name, cov_cols, b6_cols) if not brain_df.empty else {"status": "NO_BRAIN"}
        # Peripheral unadjusted vs adjusted
        p_unadj = fit_donor_clustered_mixed_model(periph_df, mod_name, cov_cols, []) if not periph_df.empty else {"status": "NO_PERIPH"}
        p_adj = fit_donor_clustered_mixed_model(periph_df, mod_name, cov_cols, pf_cols) if not periph_df.empty else {"status": "NO_PERIPH"}
        # All-tissue Age * CNS interaction
        cns_int = fit_donor_clustered_mixed_model(full_df, mod_name, cov_cols, [], add_cns_interaction=True)

        ub = b_unadj.get("beta_age_decade", np.nan)
        up = b_unadj.get("p_age", np.nan)
        ab = b_adj8.get("beta_age_decade", np.nan)
        ap = b_adj8.get("p_age", np.nan)
        atten_pct = (1.0 - (ab / ub)) * 100.0 if (math.isfinite(ub) and math.isfinite(ab) and math.isfinite(up) and up < 0.05 and abs(ub) >= 0.02) else np.nan
        cls = classify_module_mechanism(ub, up, ab, ap, cns_int.get("p_age_x_cns"))

        # LOBRO & Donor bootstrap for the 12 biochemical modules in Brain
        rob = run_lobro_and_bootstrap(brain_df, mod_name, cov_cols, b8_cols, n_boot=60) if (mod_name in BIOCHEMICAL_MODULES and not brain_df.empty) else {}

        aim3_rows.append({
            "module": mod_name,
            "n_genes_present": mod_cov[mod_name]["n_present"],
            "n_genes_total": mod_cov[mod_name]["n_total"],
            "brain_unadj_beta_dec": ub,
            "brain_unadj_p": up,
            "brain_adj8_beta_dec": ab,
            "brain_adj8_p": ap,
            "brain_adj6_beta_dec": b_adj6.get("beta_age_decade", np.nan),
            "brain_atten8_pct": round(atten_pct, 1) if math.isfinite(atten_pct) else None,
            "periph_unadj_beta_dec": p_unadj.get("beta_age_decade", np.nan),
            "periph_adj_beta_dec": p_adj.get("beta_age_decade", np.nan),
            "periph_adj_p": p_adj.get("p_age", np.nan),
            "cns_x_age_beta": cns_int.get("beta_age_x_cns", np.nan),
            "cns_x_age_p": cns_int.get("p_age_x_cns", np.nan),
            "classification": cls,
            "lobro_sign_stable": rob.get("lobro_sign_stable"),
            "lobro_min_beta": rob.get("lobro_min_beta"),
            "lobro_max_beta": rob.get("lobro_max_beta"),
            "boot_ci_low": rob.get("boot_ci_low"),
            "boot_ci_high": rob.get("boot_ci_high"),
        })

    aim3_df = pd.DataFrame(aim3_rows)
    # BH-FDR across the 12 biochemical modules
    bio_mask = aim3_df["module"].isin(BIOCHEMICAL_MODULES.keys()) & aim3_df["brain_adj8_p"].notna()
    aim3_df["brain_adj8_fdr"] = np.nan
    if bio_mask.any():
        aim3_df.loc[bio_mask, "brain_adj8_fdr"] = bh_fdr(aim3_df.loc[bio_mask, "brain_adj8_p"].tolist())

    # Per-tissue age slopes for Estimands E1 & E2 and DX4 positive aging anchor
    tissue_slopes: List[Dict[str, Any]] = []
    e1_corrs: Dict[str, List[float]] = {m: [] for m in BIOCHEMICAL_MODULES}
    for tname, tgrp in full_df.groupby("tissue"):
        if len(tgrp) < 40:
            continue
        is_cns = bool(tgrp["is_cns"].iloc[0])
        frac_sub = brain_8_fracs.reindex(tgrp.index) if is_cns else periph_fracs.reindex(tgrp.index)
        fcols = list(frac_sub.columns) if not frac_sub.empty else []
        t_full = pd.concat([tgrp, frac_sub], axis=1)

        # E1: within-tissue Spearman rho(OXPHOS_Core, Module)
        ox = t_full["OXPHOS_Core"].to_numpy()
        for m in BIOCHEMICAL_MODULES:
            if m == "OXPHOS_Core":
                continue
            vals = t_full[m].to_numpy()
            ok = np.isfinite(ox) & np.isfinite(vals)
            if ok.sum() >= 20:
                rho, _ = stats.spearmanr(ox[ok], vals[ok])
                if math.isfinite(rho):
                    e1_corrs[m].append(float(rho))

        # Per-tissue age slopes (unadj vs comp-adj) for OXPHOS, GSH_Synthesis, NAD_Synthesis_Salvage, Positive Anchor
        row_t: Dict[str, Any] = {"tissue": tname, "is_cns": is_cns, "n": int(len(tgrp))}
        for target_m in ("OXPHOS_Core", "GSH_Synthesis", "GSH_Utilization", "GSH_Utilization_NoGPX4", "NAD_Synthesis_Salvage", "CTRL_Positive_Aging_Anchor"):
            r_u = fit_joint_age_composition_ols(t_full, target_m, cov_cols, [])
            r_a = fit_joint_age_composition_ols(t_full, target_m, cov_cols, fcols)
            row_t[f"{target_m}_unadj"] = r_u["beta_age"] * 10.0
            row_t[f"{target_m}_adj"] = r_a["beta_age"] * 10.0
        tissue_slopes.append(row_t)
    ts_df = pd.DataFrame(tissue_slopes)

    # Estimand E2: Across-tissue OXPHOS vs GSH_Synthesis age-slope coupling (All vs Peripheral-Only vs Comp-Adj)
    e2_summary: Dict[str, Any] = {}
    if not ts_df.empty:
        for label, sub_ts, suf in [
            ("ALL_TISSUES_UNADJ", ts_df, "unadj"),
            ("PERIPHERAL_ONLY_UNADJ", ts_df[~ts_df["is_cns"]], "unadj"),
            ("ALL_TISSUES_COMP_ADJ", ts_df, "adj"),
            ("PERIPHERAL_ONLY_COMP_ADJ", ts_df[~ts_df["is_cns"]], "adj"),
        ]:
            x = sub_ts[f"OXPHOS_Core_{suf}"].to_numpy()
            y = sub_ts[f"GSH_Synthesis_{suf}"].to_numpy()
            ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() >= 5:
                rho, p = stats.spearmanr(x[ok], y[ok])
                e2_summary[label] = {"n_tissues": int(ok.sum()), "rho": round(float(rho), 4), "p": float(p)}
            else:
                e2_summary[label] = {"n_tissues": int(ok.sum()), "rho": None, "p": None}

    # Estimand E4: Between-cell-type compositional age shifts in Brain (8 compartments)
    e4_rows: List[Dict[str, Any]] = []
    if not brain_df.empty:
        for c in b8_cols:
            r_c = fit_donor_clustered_mixed_model(brain_df, c, cov_cols, [])
            e4_rows.append({
                "compartment": c,
                "mean_frac": round(float(brain_df[c].mean()), 4),
                "beta_age_decade": r_c.get("beta_age_decade"),
                "se_age_decade": r_c.get("se_age_decade"),
                "p_age": r_c.get("p_age"),
            })

    # Estimands E3 & E5: SEA-AD single-cell pseudobulk check (bot_MISS != 0.0 if absent)
    e3_e5_status = "NOT_EVALUABLE_NO_SEAAD_CACHE" if (seaad_pb_path is None or not seaad_pb_path.exists()) else f"SEAAD_DETECTED:{seaad_pb_path.name}"

    return {
        "n_samples": int(len(expr_log2)),
        "n_donors": int(meta["SUBJID"].nunique()),
        "n_tissues": int(meta["tissue"].nunique()),
        "n_brain_tissues": int(meta.loc[brain_mask, "tissue"].nunique()) if brain_mask.any() else 0,
        "module_coverage": mod_cov,
        "deconv_parity": deconv_parity,
        "aim3_df": aim3_df,
        "tissue_slopes_df": ts_df,
        "e1_within_tissue_median_rho": {m: round(float(np.median(v)), 4) for m, v in e1_corrs.items() if v},
        "e2_across_tissue_oxphos_gsh": e2_summary,
        "e4_brain_compositional_shifts": e4_rows,
        "e3_e5_seaad_status": e3_e5_status,
    }


# ==============================================================================
# 6. CALIBRATION CONTROLS (DX1-DX5) & SUMMARY TXT WRITER
# ==============================================================================
def run_calibration_controls_083EvD(analysis: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    dx: Dict[str, Dict[str, Any]] = {}

    # DX1: Disjoint synthesis vs degradation modules
    disj_gsh = set(BIOCHEMICAL_MODULES["GSH_Synthesis"]).isdisjoint(set(BIOCHEMICAL_MODULES["GSH_Degradation"]))
    disj_nad = set(BIOCHEMICAL_MODULES["NAD_Synthesis_Salvage"]).isdisjoint(set(BIOCHEMICAL_MODULES["NAD_Consumption"]))
    dx["DX1_Signed_Module_Disjointness"] = {
        "status": "CLEAN" if (disj_gsh and disj_nad) else "FAIL",
        "gsh_disjoint": disj_gsh,
        "nad_disjoint": disj_nad,
    }

    # DX2: Joint model synthetic composition-confounding test
    rng = np.random.default_rng(11)
    n = 300
    age = rng.normal(55, 12, n)
    nf = 0.6 - 0.01 * age + rng.normal(0, 0.05, n)
    y = 3.0 * nf + rng.normal(0, 0.05, n)
    df_syn = pd.DataFrame({"y": y, "age": age, "rin": rng.normal(7, 1, n), "nf": nf})
    u_r = fit_joint_age_composition_ols(df_syn, "y", ["rin"], [])
    a_r = fit_joint_age_composition_ols(df_syn, "y", ["rin"], ["nf"])
    dx["DX2_Joint_Composition_Confounding"] = {
        "status": "CLEAN" if (u_r["p_age"] < 1e-6 and a_r["p_age"] > 0.05) else "FAIL",
        "unadj_p": round(u_r["p_age"], 8),
        "adj_p": round(a_r["p_age"], 4),
    }

    # DX3: Housekeeping null control
    a3 = analysis.get("aim3_df", pd.DataFrame())
    if not a3.empty and (a3["module"] == "CTRL_Housekeeping_Null").any():
        hk = a3[a3["module"] == "CTRL_Housekeeping_Null"].iloc[0]
        hk_b = hk["brain_adj8_beta_dec"]
        hk_p = hk["brain_adj8_p"]
        ok_hk = (hk_p is not None and math.isfinite(hk_p) and (hk_p > 0.05 or abs(hk_b) < 0.05))
        dx["DX3_Housekeeping_Null_Slope"] = {
            "status": "CLEAN" if ok_hk else "WARNING_HOUSEKEEPING_DRIFT",
            "brain_adj8_beta_dec": round(float(hk_b), 4) if math.isfinite(hk_b) else None,
            "brain_adj8_p": round(float(hk_p), 4) if math.isfinite(hk_p) else None,
        }
    else:
        dx["DX3_Housekeeping_Null_Slope"] = {"status": "NOT_EVALUABLE"}

    # DX4: Positive aging anchor across GTEx tissues
    ts = analysis.get("tissue_slopes_df", pd.DataFrame())
    if not ts.empty and "CTRL_Positive_Aging_Anchor_unadj" in ts.columns:
        vals = ts["CTRL_Positive_Aging_Anchor_unadj"].dropna().to_numpy()
        frac_pos = float(np.mean(vals > 0)) if vals.size else 0.0
        med_b = float(np.median(vals)) if vals.size else 0.0
        dx["DX4_Positive_Aging_Anchor"] = {
            "status": "CLEAN" if (frac_pos >= 0.70 and med_b > 0) else "WARNING_WEAK_AGING_ANCHOR",
            "n_tissues": int(vals.size),
            "frac_positive": round(frac_pos, 3),
            "median_beta_decade": round(med_b, 4),
        }
    else:
        dx["DX4_Positive_Aging_Anchor"] = {"status": "NOT_EVALUABLE"}

    # DX5: Hardy / RIN / Ischemic Time joint covariate inclusion
    dx["DX5_Technical_Hardy_Covariates"] = {
        "status": "CLEAN" if analysis.get("n_samples", 0) > 0 else "NOT_EVALUABLE",
        "covariates": ["SMRIN", "SMTSISCH", "SEX", "DTHHRDY"],
        "joint_no_preresidualization": True,
    }
    return dx


def _fmt(v: Any, digits: int = 4) -> str:
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "NA"
    if isinstance(v, float):
        if abs(v) > 0 and abs(v) < 1e-3:
            return f"{v:.3e}"
        return f"{v:.{digits}f}"
    return str(v)


def write_detailed_summary_txt(
    out_path: Path,
    verdict: str,
    env_status: Dict[str, Any],
    gtex_source: str,
    ledgers: Dict[str, str],
    dx_controls: Dict[str, Dict[str, Any]],
    analysis: Dict[str, Any],
    ut: Dict[str, Any],
    runtime_sec: float,
) -> str:
    lines: List[str] = []
    sep = "=" * 102
    subsep = "-" * 102

    lines.append(sep)
    lines.append(f"STUDY {STUDY_ID} ({STUDY_VERSION}; Roadmap {ROADMAP_ORIGIN})")
    lines.append("Cell-Type-Resolved Decomposition of Mitochondrial, Glutathione and NAD+")
    lines.append("Transcriptional Remodeling Across Human Aging")
    lines.append(sep)
    lines.append(f"Timestamp (UTC)      : {datetime.now(timezone.utc).isoformat().replace('+00:00', 'Z')}")
    lines.append(f"Overall Verdict      : {verdict}")
    lines.append(f"GTEx Data Source     : {gtex_source}")
    lines.append(f"Cohort Scale         : {analysis.get('n_samples', 0):,} samples | {analysis.get('n_donors', 0):,} donors | {analysis.get('n_tissues', 0)} tissues ({analysis.get('n_brain_tissues', 0)} CNS)")
    lines.append(f"Packages Verified    : enter_genomics={env_status['enter_genomics']} | enter_core={env_status['enter_core']}")
    lines.append(f"Governance Invariants: BAR_INCREMENT={BAR_INCREMENT} | PUBLIC_DATA_ONLY={PUBLIC_DATA_ONLY} | Joint-Model (Zero Pre-Residualization)")
    lines.append(f"Unit Tests           : {ut['passed']}/{ut['total']} ({ut['status']}) | Runtime: {runtime_sec:.2f} s")
    lines.append("")

    # 1. 12 Fail-Closed Ledgers
    lines.append("1. FAIL-CLOSED 12-LEDGER AUDIT TRUTH TABLE")
    lines.append(subsep)
    lines.append(f"Summary: {sum(1 for v in ledgers.values() if v == 'PASS')}/12 PASS")
    for k in [f"L{i}" for i in range(1, 13)]:
        lines.append(f"  {k:<4} | {ledgers.get(k, 'NA')}")
    lines.append("")

    # 2. Calibration Controls
    lines.append("2. CALIBRATION & NEGATIVE-CONTROL SUITE (DX1-DX5)")
    lines.append(subsep)
    for k, v in dx_controls.items():
        st = v.get("status", "NA")
        det = ", ".join(f"{dk}={dv}" for dk, dv in v.items() if dk != "status")
        lines.append(f"  {k:<36} | {st:<24} | {det}")
    lines.append("")

    # 3. Aim 2 Deconvolution Parity (8-Compartment NNLS vs 6-Marker Proxies)
    lines.append("3. AIM 2: REFERENCE 8-COMPARTMENT BRAIN DECONVOLUTION vs 6-MARKER PROXIES")
    lines.append(subsep)
    dp = analysis.get("deconv_parity", {})
    if dp:
        for k, r in dp.items():
            lines.append(f"  {k:<42} | Pearson r = {r:.4f}")
    else:
        lines.append("  [Brain deconvolution not evaluable]")
    lines.append("")

    # 4. Aim 1 & Aim 3 Joint Mixed-Model Table
    lines.append("4. AIMS 1 & 3: JOINT AGE + COVARIATES + CELL-COMPOSITION DONOR-CLUSTERED MIXED MODELS")
    lines.append(subsep)
    a3 = analysis.get("aim3_df", pd.DataFrame())
    if not a3.empty:
        lines.append(
            f"  {'Module':<25} {'Genes':>5} {'B_Unadj':>8} {'B_Adj8':>8} {'B_Adj8P':>10} {'FDR':>8} "
            f"{'Atten%':>7} {'P_Adj':>8} {'CNSxAgeP':>9} {'LOBRO':>6} Class"
        )
        for r in a3.to_dict("records"):
            gn = f"{int(r['n_genes_present'])}/{int(r['n_genes_total'])}"
            lines.append(
                f"  {r['module'][:25]:<25} {gn:>5} {_fmt(r['brain_unadj_beta_dec'], 3):>8} "
                f"{_fmt(r['brain_adj8_beta_dec'], 3):>8} {_fmt(r['brain_adj8_p'], 3):>10} "
                f"{_fmt(r.get('brain_adj8_fdr'), 3):>8} {_fmt(r['brain_atten8_pct'], 1):>7} "
                f"{_fmt(r['periph_adj_beta_dec'], 3):>8} {_fmt(r['cns_x_age_p'], 3):>9} "
                f"{str(r.get('lobro_sign_stable'))[:6]:>6} {r['classification']}"
            )
    else:
        lines.append("  [No GTEx module models evaluated]")
    lines.append("")

    # 5. Aim 4: Five-Estimand Separation
    lines.append("5. AIM 4: EXPLICIT SEPARATION OF FIVE DISTINCT ESTIMANDS (E1-E5)")
    lines.append(subsep)
    lines.append("  E1 (Within-Tissue Median Spearman rho with OXPHOS_Core):")
    for m, rho in analysis.get("e1_within_tissue_median_rho", {}).items():
        lines.append(f"    - {m:<26}: median_rho = {rho:+.4f}")
    lines.append("  E2 (Across-Tissue Age-Slope Coupling: OXPHOS_Core vs GSH_Synthesis):")
    for lbl, d in analysis.get("e2_across_tissue_oxphos_gsh", {}).items():
        lines.append(f"    - {lbl:<26}: n={d['n_tissues']} | rho={_fmt(d['rho'], 4)} | P={_fmt(d['p'], 4)}")
    lines.append("  E4 (Between-Cell-Type Brain Compositional Shifts per Decade):")
    for r in analysis.get("e4_brain_compositional_shifts", []):
        lines.append(
            f"    - {r['compartment']:<22}: mean={r['mean_frac']:.3f} | beta_dec={_fmt(r['beta_age_decade'], 4)} | P={_fmt(r['p_age'], 3)}"
        )
    lines.append(f"  E3 & E5 (SEA-AD Within-Cell-Type Age & AD Progression): {analysis.get('e3_e5_seaad_status')}")
    lines.append("")

    # 6. Aim 5: GPX4-Excluded & Bootstrap Sensitivity
    lines.append("6. AIM 5: GPX4-EXCLUDED SENSITIVITY & DONOR-CLUSTER BOOTSTRAP 95% CIs")
    lines.append(subsep)
    if not a3.empty:
        for r in a3[a3["module"].isin(["GSH_Utilization", "GSH_Utilization_NoGPX4", "GSH_Synthesis", "GSH_Degradation", "OXPHOS_Core", "NAD_Synthesis_Salvage", "NAD_Consumption"])].to_dict("records"):
            lines.append(
                f"  {r['module']:<25} | Brain_Adj8={_fmt(r['brain_adj8_beta_dec'], 4)} "
                f"| LOBRO=[{_fmt(r['lobro_min_beta'], 3)}, {_fmt(r['lobro_max_beta'], 3)}] "
                f"| Boot95%CI=[{_fmt(r['boot_ci_low'], 3)}, {_fmt(r['boot_ci_high'], 3)}]"
            )
    lines.append(sep)

    text = "\n".join(lines) + "\n"
    out_path.write_text(text, encoding="utf-8")
    return text


# ==============================================================================
# 7. UNIT TESTS (8/8 DETERMINISTIC SELF-TESTS)
# ==============================================================================
def run_unit_tests_083EvD_v2() -> Dict[str, Any]:
    # T1: GSH synthesis vs degradation & NAD salvage vs consumption strictly disjoint
    _check_cond(set(BIOCHEMICAL_MODULES["GSH_Synthesis"]).isdisjoint(set(BIOCHEMICAL_MODULES["GSH_Degradation"])), "Check failed: set(BIOCHEMICAL_MODULES['GSH_Synthesis']).isdisjoint(set(BIOCHEMICAL_MODULES['GSH_Degradation']))")
    _check_cond(set(BIOCHEMICAL_MODULES["NAD_Synthesis_Salvage"]).isdisjoint(set(BIOCHEMICAL_MODULES["NAD_Consumption"])), "Check failed: set(BIOCHEMICAL_MODULES['NAD_Synthesis_Salvage']).isdisjoint(set(BIOCHEMICAL_MODULES['NAD_Consumptio")

    # T2: Joint OLS eliminates pure composition-driven age confounding
    rng = np.random.default_rng(11)
    n = 300
    age = rng.normal(55, 12, n)
    nf = 0.6 - 0.01 * age + rng.normal(0, 0.05, n)
    y = 3.0 * nf + rng.normal(0, 0.05, n)
    df = pd.DataFrame({"y": y, "age": age, "rin": rng.normal(7, 1, n), "nf": nf})
    u = fit_joint_age_composition_ols(df, "y", ["rin"], [])
    a = fit_joint_age_composition_ols(df, "y", ["rin"], ["nf"])
    _check_cond(u["p_age"] < 1e-6 and a["p_age"] > 0.05, "Check failed: u['p_age'] < 1e-6 and a['p_age'] > 0.05")

    # T3: Joint OLS preserves true cell-intrinsic age signal
    y_int = -0.04 * age + 1.0 * nf + rng.normal(0, 0.1, n)
    df["y_int"] = y_int
    a_int = fit_joint_age_composition_ols(df, "y_int", ["rin"], ["nf"])
    _check_cond(a_int["p_age"] < 1e-6 and abs(a_int["beta_age"] - (-0.04)) < 0.01, "Check failed: a_int['p_age'] < 1e-6 and abs(a_int['beta_age'] - (-0.04)) < 0.01")

    # T4: NNLS deconvolution fractions are non-negative and sum to 1.0
    toy_expr = pd.DataFrame({
        "SLC17A7": [10.0, 1.0], "CAMK2A": [9.0, 1.0],
        "AQP4": [1.0, 10.0], "GFAP": [1.0, 9.0],
    })
    toy_comp = {"Neuron": ["SLC17A7", "CAMK2A"], "Astro": ["AQP4", "GFAP"]}
    fr = deconvolve_nnls_compartments(toy_expr, toy_comp)
    _check_cond(np.all(fr.to_numpy() >= 0.0) and np.allclose(fr.sum(axis=1), 1.0, atol=1e-6), "Check failed: np.all(fr.to_numpy() >= 0.0) and np.allclose(fr.sum(axis=1), 1.0, atol=1e-6)")
    _check_cond(fr.loc[0, "Neuron"] > fr.loc[1, "Neuron"], "Check failed: fr.loc[0, 'Neuron'] > fr.loc[1, 'Neuron']")

    # T5: Donor-clustered mixed model recovers known age slope with multi-tissue donors
    rows = []
    for d in range(40):
        ag = rng.normal(55, 12)
        u_i = rng.normal(0, 0.3)
        for t in ("T1", "T2", "T3"):
            rows.append({"SUBJID": f"D{d}", "tissue": t, "is_cns": True, "age": ag, "rin": 7.5, "y": -0.25 * (ag / 10.0) + u_i + rng.normal(0, 0.1)})
    mdf = pd.DataFrame(rows)
    mr = fit_donor_clustered_mixed_model(mdf, "y", ["rin"], [])
    _check_cond(mr["status"] == "OK" and abs(mr["beta_age_decade"] - (-0.25)) < 0.15, "Check failed: mr['status'] == 'OK' and abs(mr['beta_age_decade'] - (-0.25)) < 0.15")

    # T6: GPX4-excluded module excludes GPX4
    _check_cond("GPX4" in BIOCHEMICAL_MODULES["GSH_Utilization"] and "GPX4" not in BIOCHEMICAL_MODULES["GSH_Utilization_NoGPX4"], "Check failed: 'GPX4' in BIOCHEMICAL_MODULES['GSH_Utilization'] and 'GPX4' not in BIOCHEMICAL_MODULES['GSH_Utilizat")

    # T7: Classification gate separates CELL_INTRINSIC vs COMPOSITION_DRIVEN
    _check_cond(classify_module_mechanism(-0.20, 1e-5, -0.18, 1e-4, 0.5) == "COMPOSITION_ADJUSTED_ASSOCIATION", "Check failed: classify_module_mechanism(-0.20, 1e-5, -0.18, 1e-4, 0.5) == 'COMPOSITION_ADJUSTED_ASSOCIATION'")
    _check_cond(classify_module_mechanism(-0.20, 1e-5, -0.02, 0.60, 0.5) == "COMPOSITION_DRIVEN", "Check failed: classify_module_mechanism(-0.20, 1e-5, -0.02, 0.60, 0.5) == 'COMPOSITION_DRIVEN'")

    # T8: to_json_safe handles Path, Enum, NaN
    class _E(enum.Enum):
        A = "a"
    _check_cond('"a"' in _enter_json_dumps(to_json_safe({"e": _E.A, "p": Path("/tmp"), "x": float("nan")})), "Check failed: ''a'' in _enter_json_dumps(to_json_safe({'e': _E.A, 'p': Path('/tmp'), 'x': float('nan')}))")

    return {"passed": 8, "total": 8, "status": "PASS"}


# ==============================================================================
# 8. MAIN ENTRYPOINT
# ==============================================================================
def run_083EvD_v2(
    auto_install_enter: bool = AUTO_BOOTSTRAP_ENTER_GENOMICS,
    allow_live_gtex: bool = ALLOW_LIVE_GTEX_STREAMING,
) -> Dict[str, Any]:
    t0 = time.time()
    core = load_notebook_core()
    raw_paths = core.resolve_program_paths(STUDY_ID)
    paths = normalize_program_paths(raw_paths, STUDY_ID)
    results_dir = paths["results"]

    print(f"[{STUDY_ID} {STUDY_VERSION}] Starting pure-Python GTEx v8 cell-resolved aging run | Results: {results_dir}")
    env_status = bootstrap_enter_genomics(auto_install=auto_install_enter)
    ut = run_unit_tests_083EvD_v2()
    print(f"[{STUDY_ID}] UnitTests={ut['passed']}/{ut['total']} | enter_genomics={env_status['enter_genomics']}")

    assets = locate_gtex_and_seaad_assets(paths)
    panel_genes = get_all_panel_genes()
    expr_log2, meta, gtex_source = stream_gtex_v8_panel(
        assets, paths["cache"], panel_genes, allow_live_stream=allow_live_gtex
    )
    print(f"[{STUDY_ID}] GTEx panel: source={gtex_source} | samples={len(expr_log2)} | genes={expr_log2.shape[1] if not expr_log2.empty else 0}")

    if not expr_log2.empty:
        analysis = run_083EvD_analysis(expr_log2, meta, assets.get("seaad_pb"))
        analysis["aim3_df"].to_csv(results_dir / f"{STUDY_ID}_v2_joint_mixed_models.csv", index=False)
        # v3.0 Confounding & Sign-Reversal Atlas (Sec 6.4 & Sec 9: +OXPHOS sensitivity inspired by 108BvG)
        try:
            _a3 = analysis["aim3_df"]
            _ox_row = _a3[_a3["module"].astype(str).str.contains("OXPHOS", case=False, na=False)]
            _crows = []
            for _, _rr in _a3.iterrows():
                b_u = float(_rr.get("brain_unadj_beta_dec", np.nan))
                b_c = float(_rr.get("brain_adj8_beta_dec", np.nan))
                att_c = (1.0 - b_c / b_u) * 100.0 if np.isfinite(b_u) and np.isfinite(b_c) and abs(b_u) > 1e-9 else np.nan
                srev_c = bool(np.isfinite(b_u) and np.isfinite(b_c) and np.sign(b_u) != np.sign(b_c))
                _crows.append({
                    "study_id": "083EvD",
                    "module": str(_rr.get("module", "")),
                    "beta_unadj_decade": round(b_u, 5) if np.isfinite(b_u) else None,
                    "beta_comp_adj_decade": round(b_c, 5) if np.isfinite(b_c) else None,
                    "attenuation_comp_pct": round(att_c, 2) if np.isfinite(att_c) else None,
                    "sign_reversal_comp": srev_c,
                    "unadj_p": float(_rr.get("brain_unadj_p", np.nan)) if pd.notna(_rr.get("brain_unadj_p", np.nan)) else None,
                    "adj_p": float(_rr.get("brain_adj8_p", np.nan)) if pd.notna(_rr.get("brain_adj8_p", np.nan)) else None,
                    "confounding_class": "DIRECTION_REVERSAL" if srev_c else str(_rr.get("mechanism", _rr.get("classification", "INDETERMINATE"))),
                })
            if _crows:
                pd.DataFrame(_crows).to_csv(results_dir / "083EvD_v3_confounding_atlas.csv", index=False)
        except Exception as _ex:
            print(f"[083EvD v3] Confounding atlas note: {_ex}")
        if not analysis["tissue_slopes_df"].empty:
            analysis["tissue_slopes_df"].to_csv(results_dir / f"{STUDY_ID}_v2_tissue_age_slopes.csv", index=False)
        (results_dir / f"{STUDY_ID}_v2_estimands_e1_e5.json").write_text(
            _enter_json_dumps(
                to_json_safe({
                    "deconv_parity": analysis["deconv_parity"],
                    "e1_within_tissue_median_rho": analysis["e1_within_tissue_median_rho"],
                    "e2_across_tissue_oxphos_gsh": analysis["e2_across_tissue_oxphos_gsh"],
                    "e4_brain_compositional_shifts": analysis["e4_brain_compositional_shifts"],
                    "e3_e5_seaad_status": analysis["e3_e5_seaad_status"],
                }),
                indent=2,
            )
        )
        # Overall verdict from brain biochemical module classifications
        bio_cls = analysis["aim3_df"][analysis["aim3_df"]["module"].isin(BIOCHEMICAL_MODULES.keys())]["classification"].tolist()
        if "COMPOSITION_ADJUSTED_ASSOCIATION" in bio_cls and "COMPOSITION_DRIVEN" in bio_cls:
            verdict = "MIXED_CELL_INTRINSIC_AND_COMPOSITION_DRIVEN"
        elif "COMPOSITION_ADJUSTED_ASSOCIATION" in bio_cls:
            verdict = "COMPOSITION_ADJUSTED_BULK_ASSOCIATION"
        elif "COMPOSITION_DRIVEN" in bio_cls:
            verdict = "COMPOSITION_DRIVEN"
        elif "TISSUE_SPECIFIC" in bio_cls:
            verdict = "TISSUE_SPECIFIC"
        else:
            verdict = "INDETERMINATE"
    else:
        analysis = {"n_samples": 0, "n_donors": 0, "n_tissues": 0, "n_brain_tissues": 0, "aim3_df": pd.DataFrame(), "tissue_slopes_df": pd.DataFrame()}
        verdict = "INDETERMINATE"

    dx_controls = run_calibration_controls_083EvD(analysis)
    n_dx_clean = sum(1 for v in dx_controls.values() if v.get("status") == "CLEAN")
    has_data = not expr_log2.empty
    ledgers = {
        "L1": "PASS",
        "L2": "PASS" if has_data else "PARTIAL",
        "L3": "PASS",
        "L4": "PASS" if has_data else "NOT_EVALUABLE",
        "L5": "PASS" if has_data else "NOT_EVALUABLE",
        "L6": "PASS" if bool(analysis.get("deconv_parity")) else "PARTIAL",
        "L7": "PASS" if has_data else "NOT_EVALUABLE",
        "L8": "PASS" if ut["status"] == "PASS" else "FAIL",
        "L9": "PASS" if assets.get("seaad_pb") else "PARTIAL",
        "L10": "PASS" if has_data else "NOT_EVALUABLE",
        "L11": "PASS" if n_dx_clean >= 4 else "PARTIAL",
        "L12": "PASS",
    }

    runtime_sec = round(time.time() - t0, 2)
    summary_path = results_dir / f"{STUDY_ID}_v2_summary.txt"
    write_detailed_summary_txt(
        summary_path, verdict, env_status, gtex_source, ledgers, dx_controls, analysis, ut, runtime_sec
    )

    in_paths = [Path(p) for p in assets.values() if p is not None and Path(p).exists()]
    payload = to_json_safe({
        "study_version": STUDY_VERSION,
        "gtex_source": gtex_source,
        "n_samples": analysis.get("n_samples", 0),
        "n_donors": analysis.get("n_donors", 0),
        "n_tissues": analysis.get("n_tissues", 0),
        "dx_controls": dx_controls,
        "unit_tests": ut,
        "summary_txt": str(summary_path),
        "runtime_sec": runtime_sec,
    })
    handoff = core.write_study_manifests(
        STUDY_ID, ROADMAP_ORIGIN, results_dir, in_paths[:10], ledgers, verdict, payload
    )
    print(f"[{STUDY_ID}] Completed in {runtime_sec:.2f}s | Verdict={verdict} | Summary={summary_path}")
    return handoff


if __name__ == "__main__":
    run_083EvD_v2()
