"""Shared core infrastructure for Programme EC-2026 Suite 108J-R2 (ENTER-SIS 4.4).

Integrates live algorithms from cheungngo/enter-genomics (enter_core, cgr_enter,
enter_coloc, enter_mr, enter_cell, enter_spatial, enter_fmap, enter_prs, enter_twas)
and enforces strict RFC-8259 JSON, typed bot_MISS != 0.0 accounting, and zero synthetic data.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import tempfile
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

# Wire cheungngo/enter-genomics packages portably
_EG_CANDIDATES = [
    Path(os.environ["ENTER_GENOMICS_DIR"]) if "ENTER_GENOMICS_DIR" in os.environ else None,
    Path(tempfile.gettempdir()) / "suite_108j_work" / "enter-genomics",
    Path(__file__).resolve().parents[4] / "enter-genomics",
]
for _cand in _EG_CANDIDATES:
    if _cand is not None and _cand.exists():
        for _p in sorted((_cand / "packages").glob("*/src")):
            if str(_p) not in sys.path:
                sys.path.insert(0, str(_p))
        for _p in sorted((_cand / "packages").glob("*")):
            if (_p / "cgr_enter").exists() and str(_p) not in sys.path:
                sys.path.insert(0, str(_p))
        if (_cand / "src").exists() and str(_cand / "src") not in sys.path:
            sys.path.insert(0, str(_cand / "src"))
        break

import enter_core
import cgr_enter
import enter_coloc
import enter_mr
import enter_cell
import enter_spatial
import enter_fmap
import enter_prs
import enter_twas

from enter_core import (
    AdjustMethod,
    Lifted,
    MissingReason,
    PoolModel,
    acat,
    adjust_pvalues,
    compute_pairwise_coloc_lifted,
    leave_one_gene_out_jackknife,
    pool_effects,
    simes,
)
from cgr_enter import (
    exact_donor_signflip_test,
    tost_equivalence_test,
    wild_cluster_bootstrap_paired,
)
from enter_mr.classical import (
    anderson_rubin_test,
    fieller_confidence_set,
    ivw_estimate,
    wald_ratio,
)
from enter_cell import (
    compute_gene_universe_certificate,
    donor_clustered_ols,
    paired_donor_contrast,
)
from enter_spatial import minimum_empirical_p

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

SUITE_ID = "108J"
SUITE_REVISION = "108J-R2"
PROGRAMME = "EC-2026"
RANDOM_SEED = 10810
BH_FDR_ALPHA = 0.05

STUDY_IDS: List[str] = (
    ["108Jv0"]
    + [f"108Jv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    + [f"108JvA{chr(c)}" for c in range(ord("A"), ord("F") + 1)]
)

GOVERNANCE_CONTRACT: Dict[str, Any] = {
    "PROGRAMME": PROGRAMME,
    "SUITE_ID": SUITE_ID,
    "SUITE_REVISION": SUITE_REVISION,
    "ENTER_SIS": "4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "PRIVATE_DRIVE_REQUIRED": False,
    "AUTHENTICATION_REQUIRED": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "MISSING_AS_P_ONE": False,
    "BAR_INCREMENT": 0,
    "ADR_005_QUARANTINED": True,
    "DONOR_LEVEL_INFERENCE": True,
    "COHORT_OVERLAP_AUDIT": True,
    "CELL_COMPOSITION_AUDIT": True,
    "SPECIES_QUARANTINE": True,
    "TISSUE_QUARANTINE": True,
    "PHENOTYPE_QUARANTINE": True,
    "ASSAY_QUARANTINE": True,
    "STRICT_RFC8259_JSON": True,
    "REQUIRE_SHA256": True,
    "REQUIRE_DUAL_MODE_PYTEST": True,
    "RANDOM_SEED": RANDOM_SEED,
    "BH_FDR_ALPHA": BH_FDR_ALPHA,
    "enter_genomics_versions": {
        "enter_core": getattr(enter_core, "__version__", "unknown"),
        "cgr_enter": getattr(cgr_enter, "__version__", "unknown"),
        "enter_coloc": getattr(enter_coloc, "__version__", "unknown"),
        "enter_mr": getattr(enter_mr, "__version__", "unknown"),
        "enter_cell": getattr(enter_cell, "__version__", "unknown"),
        "enter_spatial": getattr(enter_spatial, "__version__", "unknown"),
        "enter_fmap": getattr(enter_fmap, "__version__", "unknown"),
        "enter_prs": getattr(enter_prs, "__version__", "unknown"),
        "enter_twas": getattr(enter_twas, "__version__", "unknown"),
    },
}

# Frozen 24 Cardiovascular Backbone Modules (Section 6.2 of Suite 108J-R2)
CV_MODULES: Dict[str, List[str]] = {
    "CV01_SR_Luminal_Calcium": ["SRL", "CASQ2", "HRC", "CALU"],
    "CV02_SERCA_Calcium_Recycling": ["ATP2A2", "PLN", "SLN", "S100A1"],
    "CV03_Calcium_Release": ["RYR2", "TRDN", "JPH2", "FKBP1B"],
    "CV04_Membrane_Calcium_Exchange": ["CACNA1C", "SLC8A1", "ATP2B1", "ATP2B4"],
    "CV05_ER_Mito_Communication": ["SIGMAR1", "ITPR2", "VDAC1", "HSPA9", "MFN2"],
    "CV06_Sarcomeric_Organization": ["MYH6", "MYH7", "MYBPC3", "TNNT2", "TNNI3"],
    "CV07_Cytoskeletal_Integrity": ["TTN", "DES", "FLNC", "BAG3", "LMNA"],
    "CV08_Electrical_Conduction": ["SCN5A", "KCNQ1", "KCNH2", "GJA1", "GJA5"],
    "CV09_NAD_Metabolism": ["NAMPT", "NMNAT1", "NMNAT3", "NADSYN1"],
    "CV10_Mitochondrial_Sirtuins": ["SIRT3", "SIRT4", "SIRT5"],
    "CV11_Respiratory_Chain": [
        "NDUFS1", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "UQCRC2",
        "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5PO", "ATP5A1", "ATP5B", "ATP5O",
    ],
    "CV12_Mito_Substrate_Transfer": ["SLC25A3", "SLC25A4", "MPC1", "MPC2"],
    "CV13_Fatty_Acid_Oxidation": ["CPT1B", "CPT2", "ACADVL", "HADHA", "PPARA"],
    "CV14_Creatine_Energetics": ["CKM", "CKMT2", "SLC6A8", "AK1"],
    "CV15_Glutathione_Redox": ["GCLC", "GCLM", "GSR", "GPX4", "SOD2"],
    "CV16_ER_Stress_Quality": ["HSPA5", "XBP1", "ATF6", "DDIT3"],
    "CV17_Heat_Shock_Proteostasis": ["HSPA1A", "HSPA1B", "HSPA8", "HSPB1", "BAG3"],
    "CV18_Myocardial_Fibrosis": ["COL1A1", "COL3A1", "POSTN", "DCN", "LUM"],
    "CV19_Endothelial_Maintenance": ["PECAM1", "VWF", "KDR", "NOS3", "CLDN5"],
    "CV20_Vascular_Smooth_Muscle": ["ACTA2", "TAGLN", "MYH11", "CNN1"],
    "CV21_CardioRenal_Metabolic": ["FOXRED2", "TXNDC16", "UMOD", "SLC22A6", "SLC22A8"],
    "CV22_Erythroid_Heme": ["ALAS2", "AHSP", "FECH", "HBA1", "HBB"],
    "CV23_Resident_Cardiac_Immune": ["LST1", "C1QA", "CD68", "AIF1", "TYROBP"],
    "CV24_Cardiac_Remodeling": ["NPPA", "NPPB", "GDF15", "MYH7", "ANKRD1"],
}

# Frozen 48 Priority CardioLedger Targets (Section 10.1)
TARGETS_48: List[Tuple[str, str]] = [
    ("SRL", "SR_calcium"), ("ATP2A2", "SR_calcium"), ("PLN", "SR_calcium"), ("RYR2", "SR_calcium"),
    ("CASQ2", "SR_calcium"), ("HRC", "SR_calcium"), ("JPH2", "SR_calcium"), ("S100A1", "SR_calcium"),
    ("MYH6", "Sarcomere_cytoskeleton"), ("MYH7", "Sarcomere_cytoskeleton"), ("MYBPC3", "Sarcomere_cytoskeleton"),
    ("TNNT2", "Sarcomere_cytoskeleton"), ("TNNI3", "Sarcomere_cytoskeleton"), ("TTN", "Sarcomere_cytoskeleton"),
    ("DES", "Sarcomere_cytoskeleton"), ("BAG3", "Sarcomere_cytoskeleton"),
    ("SCN5A", "Electrical"), ("KCNH2", "Electrical"), ("KCNQ1", "Electrical"), ("CACNA1C", "Electrical"), ("GJA1", "Electrical"),
    ("SIGMAR1", "ER_mitochondrial"), ("ITPR2", "ER_mitochondrial"), ("VDAC1", "ER_mitochondrial"), ("MFN2", "ER_mitochondrial"),
    ("NAMPT", "NAD_energetics"), ("SIRT3", "NAD_energetics"), ("SIRT5", "NAD_energetics"),
    ("SLC25A3", "NAD_energetics"), ("CKMT2", "NAD_energetics"), ("CPT1B", "NAD_energetics"),
    ("FOXRED2", "Cardio_renal"), ("TXNDC16", "Cardio_renal"), ("UMOD", "Cardio_renal"), ("SLC22A6", "Cardio_renal"),
    ("HSPA1A", "Hematologic_proteostasis"), ("HSPA1B", "Hematologic_proteostasis"), ("HSPA8", "Hematologic_proteostasis"),
    ("AHSP", "Hematologic_proteostasis"), ("ALAS2", "Hematologic_proteostasis"),
    ("NOS3", "Vascular"), ("PECAM1", "Vascular"), ("VWF", "Vascular"), ("CD40", "Vascular"),
    ("PDCD1", "Cardio_immune"), ("CD68", "Cardio_immune"), ("C1QA", "Cardio_immune"), ("LST1", "Cardio_immune"),
]

DOMINANT_DRIVERS_18: List[str] = [
    "SRL", "ATP2A2", "PLN", "RYR2", "CASQ2", "MYH6", "MYH7", "MYBPC3", "TTN",
    "TNNT2", "TNNI3", "NPPA", "NPPB", "GDF15", "COL1A1", "POSTN", "HBB", "HBA1",
]

ALLOWED_VERDICTS = {
    "SUPPORTED",
    "PARTIALLY_SUPPORTED",
    "CONTEXT_DEPENDENT",
    "CONTRADICTED",
    "EQUIVALENT_WITHIN_MARGIN",
    "INCONCLUSIVE",
    "NOT_IDENTIFIABLE",
    "MISSING_DATA",
}


def get_paths() -> Dict[str, Path]:
    cache = Path(os.environ.get("SUITE_108J_CACHE", str(Path(tempfile.gettempdir()) / "suite_108j_cache")))
    repo = Path(os.environ.get("SUITE_108J_REPO", str(Path(__file__).resolve().parents[3])))
    res = repo / "results" / "108J"
    figs = res / "figures"
    tabs = res / "tables"
    for d in [res, figs, tabs, repo / "docs", repo / "tests", repo / "notebooks", repo / "configs" / "108J", repo / "studies"]:
        d.mkdir(parents=True, exist_ok=True)
    return {"cache": cache, "repo": repo, "res": res, "figs": figs, "tabs": tabs}


def sanitize_rfc8259(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_rfc8259(payload)
    txt = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(txt + "\n", encoding="utf-8")


def write_study_result(res_dir: Path, study_id: str, payload: Dict[str, Any]) -> Path:
    sdir = res_dir / study_id
    sdir.mkdir(parents=True, exist_ok=True)
    full = {
        "study_id": study_id,
        "suite": SUITE_ID,
        "revision": SUITE_REVISION,
        "enter_sis": "4.4",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        **payload,
    }
    p = sdir / f"{study_id}_summary.json"
    write_strict_json(p, full)
    return p


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class BotMissLedger:
    def __init__(self) -> None:
        self.entries: List[Dict[str, Any]] = []

    def add(self, study_id: str, code: str, reason: str, dataset: str = "") -> Dict[str, Any]:
        rec = {
            "study_id": study_id,
            "code": f"bot_MISS[{code}]" if not code.startswith("bot_MISS[") else code,
            "status": "bot_MISS",
            "zero_imputed": False,
            "p_one_imputed": False,
            "bar_increment": 0,
            "dataset": dataset,
            "reason": reason,
        }
        self.entries.append(rec)
        return rec


def hedges_g(x1: np.ndarray, x0: np.ndarray) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    x1 = np.asarray(x1, dtype=float)
    x0 = np.asarray(x0, dtype=float)
    x1 = x1[np.isfinite(x1)]
    x0 = x0[np.isfinite(x0)]
    n1, n0 = len(x1), len(x0)
    if n1 < 2 or n0 < 2:
        return None, None, None
    s1, s0 = np.var(x1, ddof=1), np.var(x0, ddof=1)
    sp = math.sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / max(n1 + n0 - 2, 1))
    if sp <= 1e-12:
        return 0.0, 0.0, 1.0
    d = (float(np.mean(x1)) - float(np.mean(x0))) / sp
    df = n1 + n0 - 2
    J = 1.0 - 3.0 / max(4 * df - 1, 1)
    g = d * J
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    _, p = stats.ttest_ind(x1, x0, equal_var=False)
    return float(g), float(se), float(p)


def parse_geo_series_matrix(gz_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse a GEO series_matrix.txt.gz into (sample_metadata_df, expr_df)."""
    sample_lines: Dict[str, List[str]] = {}
    char_rows: List[List[str]] = []
    expr_lines: List[str] = []
    in_tbl = False
    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_tbl = False
                continue
            if in_tbl:
                expr_lines.append(line)
            elif line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                key = parts[0].strip()
                vals = [v.strip().strip('"') for v in parts[1:]]
                if key == "!Sample_characteristics_ch1":
                    char_rows.append(vals)
                else:
                    sample_lines[key] = vals
    gsms = sample_lines.get("!Sample_geo_accession", [])
    meta = pd.DataFrame({"gsm": gsms})
    if "!Sample_title" in sample_lines and len(sample_lines["!Sample_title"]) == len(gsms):
        meta["title"] = sample_lines["!Sample_title"]
    if "!Sample_source_name_ch1" in sample_lines and len(sample_lines["!Sample_source_name_ch1"]) == len(gsms):
        meta["source"] = sample_lines["!Sample_source_name_ch1"]
    for idx, crow in enumerate(char_rows):
        if len(crow) == len(gsms):
            meta[f"char_{idx}"] = crow
    expr = pd.DataFrame()
    if len(expr_lines) > 1:
        from io import StringIO
        expr = pd.read_csv(StringIO("".join(expr_lines)), sep="\t", low_memory=False)
        if "ID_REF" in expr.columns:
            expr["ID_REF"] = expr["ID_REF"].astype(str).str.strip().str.strip('"')
            expr = expr.set_index("ID_REF")
    return meta, expr


def map_probes_to_genes(expr: pd.DataFrame, probe_map: Mapping[str, str]) -> pd.DataFrame:
    """Collapse probe-level expression matrix to HGNC gene symbol (max-variance probe)."""
    syms = pd.Series([probe_map.get(str(p), "") for p in expr.index], index=expr.index)
    valid = syms != ""
    sub = expr.loc[valid].copy()
    sub["_sym"] = syms.loc[valid].values
    num_cols = [c for c in sub.columns if c != "_sym"]
    for c in num_cols:
        sub[c] = pd.to_numeric(sub[c], errors="coerce")
    sub["_var"] = sub[num_cols].var(axis=1, skipna=True)
    sub = sub.sort_values("_var", ascending=False).drop_duplicates(subset="_sym", keep="first")
    sub = sub.set_index("_sym")[num_cols]
    return sub


def score_modules_z(gene_expr: pd.DataFrame, modules: Mapping[str, Sequence[str]]) -> pd.DataFrame:
    """Compute per-sample z-scored module averages (rows=modules, cols=samples)."""
    z = gene_expr.sub(gene_expr.mean(axis=1), axis=0).div(gene_expr.std(axis=1).replace(0, np.nan), axis=0)
    out = {}
    for mod, genes in modules.items():
        present = [g for g in genes if g in z.index]
        if len(present) >= 2:
            out[mod] = z.loc[present].mean(axis=0)
    return pd.DataFrame(out).T


def bh_adjust_floats(pvals: Sequence[float]) -> List[float]:
    """Run enter_core.adjust_pvalues (BH) on float p-values and return float q-values."""
    p_objs = [enter_core.PValue(logp=math.log(min(max(float(p), 1e-300), 1.0))) for p in pvals]
    res = adjust_pvalues(p_objs, method=AdjustMethod.BH)
    return [min(1.0, math.exp(x.logp)) for x in res.value.adjusted]


def pool_hedges_reml(module_name: str, items: Sequence[Tuple[str, float, float, int]]) -> Dict[str, Any]:
    """Run enter_core.pool_effects (RE_REML_HKSJ) on (study_id, g, se, n) tuples."""
    dc = enter_core.DomainCone(
        compartment=list(enter_core.Compartment)[0],
        stage=list(enter_core.Stage)[0],
        polarity=list(enter_core.Polarity)[0],
        layer=list(enter_core.MolecularLayer)[0],
    )
    te = [
        enter_core.TypedEffect(
            variant_id=module_name,
            gene=module_name,
            trait="Cardiovascular_Remodeling",
            ancestry="MIXED",
            genome_build="GRCh38",
            effect_scale="hedges_g",
            effect_allele="CASE",
            other_allele="CTRL",
            beta=float(g),
            se=float(se),
            cone=dc,
            n_samples=int(n),
            study_id=str(sid),
        )
        for sid, g, se, n in items
    ]
    pr = pool_effects(te, model=PoolModel.RE_REML_HKSJ, min_study_n=10)
    v = pr.value
    return {
        "estimate": float(v.beta),
        "se": float(v.se),
        "p_value": min(1.0, math.exp(v.pvalue.logp)),
        "i2": float(v.heterogeneity.i2),
    }
