#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Shared ENTER-SIS 4.4 governance, path resolution, Stage-3 / 35-gene panel
registries, strict RFC-8259 JSON serialization, and Two-Axis Automated Grader
for Study 074D v5.0 (074DvB–074DvF: The Schizophrenia–Atherosclerosis Paradox).
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

import enter_core
import enter_coloc
import enter_cell

# ==============================================================================
# ENTER-SIS 4.4 GOVERNANCE CONSTANTS
# ==============================================================================
ENTER_SIS_VERSION = "4.4"
STUDY_SERIES = "074D"
STUDY_VERSION = "v5.0"
BAR_INCREMENT = int(getattr(enter_core, "BAR_INCREMENT", 0))
STRICT_RFC8259_JSON = True
MISSING_AS_ZERO = False
RANDOM_SEED_MASTER = 20261221


def bot_miss(reason: str = "UNOBSERVED") -> str:
    """Typed ENTER-SIS 4.4 missingness sentinel (never coerce missing to 0)."""
    clean = str(reason).strip().upper().replace(" ", "_")
    return f"bot_MISS[{clean}]"


def resolve_roots() -> Dict[str, Path]:
    """
    Portable root resolution supporting:
      1. Explicit env var STUDIES_074D_ROOT
      2. Optional Colab Drive mount via COLAB_DRIVE_MOUNT / EC2026_074D_DRIVE_DIR
      3. Optional local work root via EC2026_074D_WORK_DIR
      4. Repo-relative results/074D fallback
    """
    env_root = os.environ.get("STUDIES_074D_ROOT")
    drive_dir = os.environ.get("EC2026_074D_DRIVE_DIR")
    work_dir = os.environ.get("EC2026_074D_WORK_DIR")
    repo_fallback = Path(__file__).resolve().parents[3] / "results" / "074D"
    if env_root and Path(env_root).exists():
        root = Path(env_root)
        studies_074 = root / "074_SCZ_Atherosclerosis" if (root / "074_SCZ_Atherosclerosis").exists() else root
        other_studies = root / "00_Studies" if (root / "00_Studies").exists() else root
    elif drive_dir and Path(drive_dir).exists():
        other_studies = Path(drive_dir)
        studies_074 = other_studies / "074_SCZ_Atherosclerosis" if (other_studies / "074_SCZ_Atherosclerosis").exists() else other_studies
    elif work_dir and Path(work_dir).exists():
        wroot = Path(work_dir)
        studies_074 = wroot / "074_SCZ_Atherosclerosis" if (wroot / "074_SCZ_Atherosclerosis").exists() else wroot
        other_studies = wroot / "00_Studies" if (wroot / "00_Studies").exists() else wroot
    else:
        studies_074 = repo_fallback if repo_fallback.exists() else Path("./074_SCZ_Atherosclerosis")
        other_studies = Path(".")

    return {
        "STUDIES_074": studies_074,
        "OTHER_STUDIES": other_studies,
        "REF_1000G_DIR": other_studies / "082_Depression_symptoms" / "082AvB_data" / "ref_1000g_eur",
        "BRIDGE_082AVC": other_studies / "082_Depression_symptoms" / "082AvC_data" / "output_v4" / "082AvC_v4_GSE213982_pseudobulk_DE.csv",
        "BRIDGE_082AVF": other_studies / "082_Depression_symptoms" / "082AvF_data" / "output_v5" / "082AvF_v5_5cohort_gene_meta_and_tissue_mod.csv",
        "BRIDGE_106AVA": other_studies / "106_SCZ_Epigenetics" / "106AvA_v7_output" / "106AvA_v7_genomewide_gene_trajectories.csv",
        "BRIDGE_106AVB": other_studies / "106_SCZ_Epigenetics" / "106AvB_v3_output" / "106AvB_v3_genomewide_gene_vmps.csv",
        "BRIDGE_106AVE": other_studies / "106_SCZ_Epigenetics" / "106AvE_v3_output" / "106AvE_v3_meta_pseudobulk_DE.csv",
    }


def package_versions() -> Dict[str, str]:
    return {
        "enter_core": str(getattr(enter_core, "__version__", "unknown")),
        "enter_coloc": str(getattr(enter_coloc, "__version__", "unknown")),
        "enter_cell": str(getattr(enter_cell, "__version__", "unknown")),
    }


# ==============================================================================
# STRICT RFC-8259 JSON SERIALIZATION & SHA-256 PROVENANCE
# ==============================================================================
def sanitize_for_json(obj: Any) -> Any:
    """Recursively convert numpy/pandas objects and non-finite floats to RFC-8259 JSON."""
    if obj is None or isinstance(obj, (bool, str, int)):
        return obj
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): sanitize_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_for_json(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [sanitize_for_json(v) for v in obj.tolist()]
    if isinstance(obj, pd.DataFrame):
        return sanitize_for_json(obj.to_dict(orient="records"))
    if isinstance(obj, pd.Series):
        return sanitize_for_json(obj.to_dict())
    return str(obj)


def write_strict_json(path: Path, payload: Mapping[str, Any]) -> None:
    """Write RFC-8259 compliant JSON (allow_nan=False, UTF-8, deterministic keys)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_for_json(dict(payload))
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# ==============================================================================
# CANONICAL 21 STAGE-3 LOCI & 35-GENE MULTI-OMICS PANEL
# ==============================================================================
STAGE3_LOCI_GRCH37: Dict[str, Tuple[str, int, int, str]] = {
    "C4A":      ("6",  31949834, 31970458, "Shared_Complement"),
    "HLA-DMA":  ("6",  32916390, 32936871, "Shared_MHC_II"),
    "HLA-DRB5": ("6",  32485130, 32498064, "Shared_MHC_II"),
    "ERBB2":    ("17", 37844167, 37886679, "Shared_Other"),
    "PPFIA3":   ("19", 49622517, 49657985, "Shared_Vesicular_Triad"),
    "CBX6":     ("22", 39256668, 39269213, "Shared_PRC1_Senescence"),
    "CBX4":     ("17", 77807117, 77814035, "Shared_PRC1_Senescence"),
    "NFKB1":    ("4",  103422486, 103538459, "Shared_Inflammatory"),
    "NRGN":     ("11", 124609828, 124617014, "Shared_Synaptic"),
    "PPP3CC":   ("8",  22297859, 22398018, "Shared_LTP"),
    "AGER":     ("6",  32148745, 32152099, "Opposing_MHC_RAGE"),
    "HELLS":    ("10", 96305412, 96373236, "Opposing_Heterochromatin"),
    "DAXX":     ("6",  33286333, 33290793, "Opposing_Telomere"),
    "SLC1A1":   ("9",  4490444,  4587469,  "Opposing_Redox_Glu"),
    "TERF2":    ("16", 69389525, 69420319, "Opposing_Telomere"),
    "SPARCL1":  ("4",  88394487, 88452181, "Opposing_Astro_ECM"),
    "PTK2B":    ("8",  27168999, 27316908, "Opposing_Synaptic_Hub"),
    "MAG":      ("19", 35783024, 35804733, "Opposing_Oligo"),
    "CALR":     ("19", 13049414, 13055325, "Opposing_CHIP"),
    "CDKN2A":   ("9",  21967751, 21995300, "ATH_9p21_Anchor"),
    "CDKN2B":   ("9",  22002902, 22009362, "ATH_9p21_Anchor"),
}

STAGE3_21_GENES: List[str] = list(STAGE3_LOCI_GRCH37.keys())

SHARED_POLARITY_GENES = {
    g for g, (_, _, _, grp) in STAGE3_LOCI_GRCH37.items() if grp.startswith("Shared_")
}
OPPOSING_POLARITY_GENES = {
    g for g, (_, _, _, grp) in STAGE3_LOCI_GRCH37.items() if grp.startswith("Opposing_")
}

PANEL_35_GROUPS: Dict[str, List[str]] = {
    "074D_Antagonistic_Hubs": ["SPARCL1", "PTK2B", "CALR", "AGER", "HELLS", "DAXX", "SLC1A1", "TERF2", "MAG"],
    "074D_Shared_Vasc_MHC":   ["C4A", "HLA-DMA", "HLA-DRB5", "ERBB2", "PPFIA3", "CBX6", "CBX4", "NFKB1", "NRGN", "PPP3CC"],
    "074D_9p21_Senescence":   ["CDKN2A", "CDKN2B", "CDKN1A", "TP53", "LMNB1", "HMGB1"],
    "CHIP_Drivers":           ["DNMT3A", "TET2", "ASXL1", "JAK2", "PPM1D", "SF3B1"],
    "Myeloid_Redox_Control":  ["SLC7A11", "TREM2", "SPP1", "CD14"],
}

GENE_TO_PANEL: Dict[str, str] = {
    g: grp for grp, genes in PANEL_35_GROUPS.items() for g in genes
}
PANEL_35_GENES: List[str] = list(GENE_TO_PANEL.keys())


# ==============================================================================
# ENTER-SIS 4.4 TWO-AXIS AUTOMATED GRADER (S1-S4 x A+-M)
# ==============================================================================
def grade_two_axis_enter_sis(
    *,
    arm_id: str,
    live_empirical: bool,
    primary_supported: bool,
    replicated_or_sensitivity_passed: bool,
    strict_json_verified: bool,
    bar_increment_zero: bool,
    ceiling_disclosed: bool,
    mechanistic_ceiling: str,
    key_statistic: str,
) -> Dict[str, Any]:
    """
    ENTER-SIS 4.4 Two-Axis Automated Grader:
      Axis 1 (Substance S1-S4):
        S1 = Replicated/multi-layer robust positive or sharp falsification
        S2 = Single-layer positive with sensitivity/QC support
        S3 = Suggestive / attenuated / mixed signal
        S4 = Null / unidentifiable
      Axis 2 (Rigor A+, A, A-, B, M):
        A+ = Live empirical + sensitivity/replication + strict RFC-8259 JSON +
             BAR_INCREMENT=0 + explicit mechanistic ceiling
        A  = Live empirical + strict JSON + ceiling (minor sensitivity gap)
        B  = Partial cache or unverified sensitivity
        M  = Missing / non-empirical
    """
    if not live_empirical:
        subst, rigor = "S4", "M"
    elif primary_supported and replicated_or_sensitivity_passed:
        subst = "S1"
        rigor = "A+" if (strict_json_verified and bar_increment_zero and ceiling_disclosed) else "A"
    elif primary_supported:
        subst = "S2"
        rigor = "A" if (strict_json_verified and ceiling_disclosed) else "B"
    else:
        subst = "S3" if replicated_or_sensitivity_passed else "S4"
        rigor = "A" if (strict_json_verified and bar_increment_zero and ceiling_disclosed) else "B"

    return {
        "arm_id": arm_id,
        "substance_grade": subst,
        "rigor_grade": rigor,
        "composite_grade": f"{subst} / {rigor}",
        "bar_increment": BAR_INCREMENT,
        "strict_rfc8259_json": strict_json_verified,
        "missing_as_zero": MISSING_AS_ZERO,
        "mechanistic_ceiling": mechanistic_ceiling,
        "key_statistic": key_statistic,
    }


def unwrap_float(val: Any) -> float:
    """Safely unwrap an enter-genomics Lifted[float] or scalar to float (or nan)."""
    if val is None:
        return float("nan")
    if hasattr(val, "is_missing") and val.is_missing:
        return float("nan")
    if hasattr(val, "_value"):
        v = val._value
        return float("nan") if v is None else float(v)
    try:
        return float(val)
    except Exception:
        return float("nan")


def unwrap_bool(val: Any, default: bool = False) -> bool:
    if val is None:
        return default
    if hasattr(val, "is_missing") and val.is_missing:
        return default
    if hasattr(val, "_value"):
        return bool(val._value) if val._value is not None else default
    return bool(val)


def bh_adjust(pvalues: Sequence[float]) -> List[float]:
    """Exact log-space Benjamini-Hochberg FDR via enter_core.adjust_pvalues."""
    if not pvalues:
        return []
    pvs = [
        enter_core.PValue(math.log(min(max(float(p) if (p is not None and math.isfinite(float(p))) else 1.0, 1e-300), 1.0)))
        for p in pvalues
    ]
    adj = enter_core.adjust_pvalues(pvs, method=enter_core.AdjustMethod.BH).value
    return [float(math.exp(pv.logp)) for pv in adj.adjusted]


def hksj_pool_effects(
    estimates: Sequence[float],
    ses: Sequence[float],
    study_ids: Sequence[str],
    n_samples: Sequence[int],
    *,
    gene: str = "PANEL",
    trait: str = "074D",
    effect_scale: str = "hedges_g",
) -> Dict[str, float]:
    """Exact Paule-Mandel + HKSJ random-effects pooling via enter_core.pool_effects."""
    cone = enter_core.DomainCone(
        compartment=list(enter_core.Compartment)[0],
        stage=list(enter_core.Stage)[0],
        polarity=list(enter_core.Polarity)[0],
        layer=list(enter_core.MolecularLayer)[0],
    )
    te = [
        enter_core.TypedEffect(
            variant_id=f"{gene}_{i}",
            gene=gene,
            trait=trait,
            ancestry="EUR",
            genome_build="GRCh37",
            effect_scale=effect_scale,
            effect_allele="A",
            other_allele="G",
            beta=float(b),
            se=max(float(s), 1e-9),
            cone=cone,
            n_samples=max(int(n), 30),
            study_id=str(sid),
        )
        for i, (b, s, sid, n) in enumerate(zip(estimates, ses, study_ids, n_samples))
        if math.isfinite(float(b)) and math.isfinite(float(s)) and float(s) > 0
    ]
    if len(te) < 2:
        return {"beta": float("nan"), "se": float("nan"), "p_value": float("nan"), "i2": float("nan"), "q_stat": float("nan"), "ci_lo": float("nan"), "ci_hi": float("nan")}
    po = enter_core.pool_effects(te, model=enter_core.PoolModel.RE_PM_HKSJ).value
    return {
        "beta": float(po.beta),
        "se": float(po.se),
        "p_value": float(math.exp(po.pvalue.logp)),
        "i2": float(po.heterogeneity.i2),
        "q_stat": float(po.heterogeneity.q_stat),
        "ci_lo": float(po.ci_95[0]),
        "ci_hi": float(po.ci_95[1]),
    }
