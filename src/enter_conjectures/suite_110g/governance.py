"""Governance, frozen registries, strict RFC-8259 JSON, and cryptographic provenance for Suite 110G-R1."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
import os
import tempfile
import re
from pathlib import Path
from typing import Any

SUITE_ID = "110G"
REVISION = "110G-R1"
ENTER_SIS = "4.4"
BAR_INCREMENT = 0
MASTER_SEED = 1102026

GOVERNANCE: dict[str, Any] = {
    "suite_id": SUITE_ID,
    "revision": REVISION,
    "enter_sis": ENTER_SIS,
    "planned_studies": 13,
    "empirical_studies": 10,
    "preflight_studies": 1,
    "synthesis_studies": 2,
    "public_data_only": True,
    "controlled_access_allowed": False,
    "registration_required_data_allowed": False,
    "private_data_allowed": False,
    "synthetic_biological_observations": False,
    "missing_as_zero": False,
    "proxy_as_direct_measurement": False,
    "strict_rfc8259_json": True,
    "allow_nan": False,
    "bar_increment": BAR_INCREMENT,
    "repository_commit_pinned": True,
    "download_manifest_required": True,
    "sha256_required": True,
    "donor_level_inference_required": True,
    "cohort_overlap_audit_required": True,
    "anatomical_quarantine_required": True,
    "platform_quarantine_required": True,
    "n_als_modules": 20,
    "n_mechanistic_axes": 12,
    "n_priority_targets": 50,
    "n_hypotheses": 24,
    "n_evidence_dimensions": 20,
    "n_atlas_cells": 1000,
    "preassigned_finding_grades": False,
    "clinical_recommendations_allowed": False,
}

# Frozen 35 original 110E ALS targets
TARGETS_35_110E: list[str] = [
    "SARM1", "NMNAT2", "NEFL", "NEFM", "SIRT5",
    "SIRT3", "NAMPT", "SLC25A3", "SIGMAR1", "ITPR3",
    "VDAC1", "SLC1A2", "SLC1A3", "GLUL", "GRIN1",
    "SLC12A5", "C9orf72", "SOD1", "FUS", "TARDBP",
    "STMN2", "UNC13A", "KALRN", "TBK1", "OPTN",
    "SQSTM1", "VCP", "CD40", "TREM2", "CX3CR1",
    "C4A", "RAPGEF3", "MAPK3", "MTHFR", "ASAP1",
]

# Frozen 15 nonduplicated CGR-inspired mechanistic extension targets
TARGETS_15_CGR_EXT: list[dict[str, str]] = [
    {"gene": "SLC38A3", "hypothesis": "Astrocytic glutamine export"},
    {"gene": "SLC38A1", "hypothesis": "Neuronal glutamine uptake"},
    {"gene": "GLS", "hypothesis": "Glutamine-to-glutamate conversion"},
    {"gene": "SLC17A6", "hypothesis": "Vesicular glutamate transport"},
    {"gene": "SLC7A11", "hypothesis": "Cystine-glutamate exchange and redox balance"},
    {"gene": "GRIA2", "hypothesis": "AMPA receptor calcium permeability"},
    {"gene": "ADARB1", "hypothesis": "Glutamate receptor RNA editing"},
    {"gene": "GRIN2B", "hypothesis": "NMDA receptor subunit balance"},
    {"gene": "BDNF", "hypothesis": "Neurotrophic maintenance"},
    {"gene": "NTRK2", "hypothesis": "TrkB signaling"},
    {"gene": "RPTOR", "hypothesis": "mTORC1-associated translation"},
    {"gene": "CAMK2A", "hypothesis": "Calcium-dependent synaptic signaling"},
    {"gene": "NRXN2", "hypothesis": "Synaptic adhesion and transcript diversity"},
    {"gene": "SYT7", "hypothesis": "Presynaptic vesicle function"},
    {"gene": "NMNAT3", "hypothesis": "NAD-related compartmental biology"},
]

TARGETS_50: list[str] = TARGETS_35_110E + [t["gene"] for t in TARGETS_15_CGR_EXT]

# 12 cross-cutting mechanistic axes (G01-G12)
MECHANISTIC_AXES_12: dict[str, dict[str, Any]] = {
    "G01": {"name": "Glutamate clearance", "genes": ["SLC1A2", "SLC1A3", "GLUL", "SLC7A11", "AQP4", "GFAP", "ALDH1L1"]},
    "G02": {"name": "Glutamine recycling", "genes": ["SLC38A3", "SLC38A1", "GLS", "GLUL", "SLC17A6", "SLC17A7"]},
    "G03": {"name": "AMPA/NMDA and excitability", "genes": ["GRIA2", "ADARB1", "GRIN1", "GRIN2A", "GRIN2B", "CAMK2A", "SYT7", "NRXN2"]},
    "G04": {"name": "Chloride homeostasis", "genes": ["SLC12A5", "SLC12A2", "WNK1", "OXSR1", "STK39", "GABRA1", "GLRA1"]},
    "G05": {"name": "TDP-43-dependent RNA processing", "genes": ["TARDBP", "STMN2", "UNC13A", "KALRN", "NRXN2", "SYT7", "FUS", "POLDIP3"]},
    "G06": {"name": "NAD and axonal maintenance", "genes": ["SARM1", "NMNAT2", "NMNAT3", "NAMPT", "SIRT3", "SIRT5", "NEFL", "NEFM"]},
    "G07": {"name": "Mitochondrial oxidative phosphorylation", "genes": ["SLC25A3", "NDUFS1", "NDUFV1", "SDHA", "SDHB", "UQCRC2", "COX4I1", "ATP5F1A", "ATP5F1B"]},
    "G08": {"name": "ER-mitochondrial calcium homeostasis", "genes": ["SIGMAR1", "ITPR3", "VDAC1", "HSPA9", "MCU", "MICU1", "MFN2", "VCP"]},
    "G09": {"name": "Microglia, complement and CD40", "genes": ["CD40", "TREM2", "CX3CR1", "C4A", "C1QA", "C1QB", "C1QC", "TYROBP", "AIF1"]},
    "G10": {"name": "Oligodendrocyte and white-matter maintenance", "genes": ["MBP", "PLP1", "MOG", "MOBP", "OLIG2", "SOX10", "PDGFRA", "CSPG4", "SLC16A1"]},
    "G11": {"name": "Neurotrophin, ERK and translation", "genes": ["BDNF", "NTRK2", "MAPK3", "MAPK1", "RPTOR", "MTOR", "RAPGEF3", "RPS6KB1"]},
    "G12": {"name": "Neuromuscular denervation and peripheral metabolism", "genes": ["CHRNA1", "CHRNG", "MUSK", "NCAM1", "MYOG", "MTHFR", "ASAP1", "SOD1", "C9orf72"]},
}

# 20 preserved ALS modules (ALS01-ALS20)
ALS_MODULES_20: dict[str, dict[str, Any]] = {
    "ALS01": {"name": "SARM1-NMNAT2 Wallerian axonal maintenance", "genes": ["SARM1", "NMNAT2", "NEFL", "NEFM", "STMN2"]},
    "ALS02": {"name": "NAD salvage and sirtuin bioenergetics", "genes": ["NAMPT", "SIRT3", "SIRT5", "NMNAT2", "NMNAT3"]},
    "ALS03": {"name": "Mitochondrial phosphate & ATP synthesis", "genes": ["SLC25A3", "ATP5F1A", "ATP5F1B", "VDAC1", "COX4I1"]},
    "ALS04": {"name": "MAM ER-mitochondrial Ca2+ coupling", "genes": ["SIGMAR1", "ITPR3", "VDAC1", "HSPA9", "MFN2"]},
    "ALS05": {"name": "Astrocytic glutamate transport & cycling", "genes": ["SLC1A2", "SLC1A3", "GLUL", "SLC38A3"]},
    "ALS06": {"name": "Excitatory NMDA/AMPA synaptic integrity", "genes": ["GRIN1", "GRIN2B", "GRIA2", "ADARB1", "CAMK2A"]},
    "ALS07": {"name": "Motor-neuron chloride homeostasis (KCC2)", "genes": ["SLC12A5", "SLC12A2", "GABRA1", "GLRA1"]},
    "ALS08": {"name": "C9orf72-SOD1-FUS-TARDBP core genetics", "genes": ["C9orf72", "SOD1", "FUS", "TARDBP"]},
    "ALS09": {"name": "TDP-43 cryptic exon & synaptic splicing", "genes": ["STMN2", "UNC13A", "KALRN", "NRXN2", "SYT7"]},
    "ALS10": {"name": "Selective autophagy & proteostasis", "genes": ["TBK1", "OPTN", "SQSTM1", "VCP"]},
    "ALS11": {"name": "Microglial activation & CD40 axis", "genes": ["CD40", "TREM2", "CX3CR1", "TYROBP"]},
    "ALS12": {"name": "Classical complement synaptic pruning", "genes": ["C4A", "C1QA", "C1QB", "C1QC"]},
    "ALS13": {"name": "cAMP-EPAC & ERK stress signaling", "genes": ["RAPGEF3", "MAPK3", "MAPK1", "BDNF", "NTRK2"]},
    "ALS14": {"name": "One-carbon & peripheral methylation hub", "genes": ["MTHFR", "ASAP1", "MTR", "MAT2A"]},
    "ALS15": {"name": "Oligodendrocyte myelin & lactate shuttle", "genes": ["MBP", "PLP1", "MOG", "SLC16A1", "OLIG2"]},
    "ALS16": {"name": "OPC maturation & redox resilience", "genes": ["PDGFRA", "CSPG4", "SLC7A11", "NFE2L2", "GPX4"]},
    "ALS17": {"name": "Respiratory complex I-IV core", "genes": ["NDUFS1", "NDUFV1", "SDHA", "UQCRC2", "COX5A"]},
    "ALS18": {"name": "Presynaptic vesicle release & cycling", "genes": ["UNC13A", "SYT7", "SLC17A6", "SNAP25", "SYP"]},
    "ALS19": {"name": "mTORC1 translational homeostasis", "genes": ["RPTOR", "MTOR", "EIF4EBP1", "RPS6KB1"]},
    "ALS20": {"name": "Neuromuscular junction denervation", "genes": ["CHRNA1", "CHRNG", "MUSK", "NCAM1", "MYOG"]},
}

# 24 prespecified hypotheses (H01-H24)
HYPOTHESES_24: list[dict[str, str]] = [
    {"id": "H01", "study": "110GvA", "statement": "Astrocytic glutamate-clearance expression and accessibility are concordantly altered"},
    {"id": "H02", "study": "110GvA", "statement": "Chloride-homeostasis alterations are enriched in vulnerable neuronal populations"},
    {"id": "H03", "study": "110GvA", "statement": "NAD-associated regulatory changes are cell-type dependent"},
    {"id": "H04", "study": "110GvB", "statement": "Glutamate-clearance neighborhoods show one-hop coupling beyond composition"},
    {"id": "H05", "study": "110GvB", "statement": "Complement-associated spatial coupling reproduces across eligible cohorts"},
    {"id": "H06", "study": "110GvB", "statement": "OPC and vascular neighborhoods exhibit disease-associated spatial relationships"},
    {"id": "H07", "study": "110GvC", "statement": "C9 expansion-associated signatures differ from knockout-associated signatures"},
    {"id": "H08", "study": "110GvC", "statement": "C9-associated regulatory effects differ by neuronal and glial lineage"},
    {"id": "H09", "study": "110GvC", "statement": "C9-ALS and C9-FTD show distinguishable regulatory signatures"},
    {"id": "H10", "study": "110GvD", "statement": "TDP-43 loss is associated with reproducible aberrant RNA-processing events"},
    {"id": "H11", "study": "110GvD", "statement": "Full-length isoforms corroborate selected abnormal junctions"},
    {"id": "H12", "study": "110GvD", "statement": "Synaptic target enrichment survives transcript-complexity matching"},
    {"id": "H13", "study": "110GvE", "statement": "Splicing QTLs provide evidence beyond expression QTLs"},
    {"id": "H14", "study": "110GvE", "statement": "Selected ALS loci share molecular regulatory signals with ALS association"},
    {"id": "H15", "study": "110GvE", "statement": "CNS and peripheral regulatory polarity are non-interchangeable"},
    {"id": "H16", "study": "110GvF", "statement": "Selected methylation signals persist after leukocyte adjustment"},
    {"id": "H17", "study": "110GvF", "statement": "ALS-associated methylation variability is separable from mean shifts"},
    {"id": "H18", "study": "110GvF", "statement": "Blood methylation age residuals differ by disease status after adjustment"},
    {"id": "H19", "study": "110GvG", "statement": "Peripheral myeloid associations survive cell-composition adjustment"},
    {"id": "H20", "study": "110GvG", "statement": "Peripheral-central immune convergence exceeds matched nulls"},
    {"id": "H21", "study": "110GvH", "statement": "Perturbational reversal differs across ALS molecular axes"},
    {"id": "H22", "study": "110GvH", "statement": "Apparent aggregate reversal can coexist with worsening individual axes"},
    {"id": "H23", "study": "110GvI", "statement": "Bioenergetic disease associations exhibit reproducible sex or tissue heterogeneity"},
    {"id": "H24", "study": "110GvJ", "statement": "Selected adverse-event reporting signals persist under verified primary-suspect analysis"},
]

VALID_VERDICTS: set[str] = {
    "SUPPORTED_REPLICATED",
    "SUPPORTED_SINGLE_COHORT",
    "PARTIALLY_SUPPORTED",
    "CONTEXT_DEPENDENT",
    "CONTRADICTED",
    "INCONCLUSIVE",
    "UNDERPOWERED",
    "NOT_IDENTIFIABLE",
}

EVIDENCE_DIMENSIONS_20: list[dict[str, str]] = [
    {"id": "D01", "name": "ALS germline association"},
    {"id": "D02", "name": "Molecular fine-mapping"},
    {"id": "D03", "name": "eQTL colocalization"},
    {"id": "D04", "name": "sQTL/exon/isoform colocalization"},
    {"id": "D05", "name": "Genetic-instrument support"},
    {"id": "D06", "name": "Motor-neuron expression"},
    {"id": "D07", "name": "Astrocyte expression"},
    {"id": "D08", "name": "Microglial expression"},
    {"id": "D09", "name": "Oligodendrocyte/OPC expression"},
    {"id": "D10", "name": "Chromatin accessibility"},
    {"id": "D11", "name": "H3K27ac regulatory evidence"},
    {"id": "D12", "name": "Spatial neighborhood evidence"},
    {"id": "D13", "name": "C9-associated molecular effects"},
    {"id": "D14", "name": "TDP-43 and cryptic splicing"},
    {"id": "D15", "name": "Blood methylation"},
    {"id": "D16", "name": "Peripheral immune evidence"},
    {"id": "D17", "name": "Bioenergetic and sex heterogeneity"},
    {"id": "D18", "name": "Perturbational evidence"},
    {"id": "D19", "name": "Pharmacovigilance and clinical evidence"},
    {"id": "D20", "name": "Independent replication and robustness"},
]

COHORT_OVERLAP_FAMILIES: list[dict[str, Any]] = [
    {"family": "NYGC_ALS", "accessions": ["GSE137810", "GSE153960", "GSE116622", "GSE308462", "GSE315972"], "rule": "SuperSeries/SubSeries overlap; never treat as independent donors without donor-ID deduplication"},
    {"family": "LUMBAR_MULTIOME_SPATIAL", "accessions": ["GSE330130", "GSE330224"], "rule": "Shared lumbar spinal cord tissue cohort; cross-modality corroboration, not independent donor replication"},
    {"family": "C9_CORTICAL_MULTIOMICS", "accessions": ["GSE219281", "GSE219280"], "rule": "GSE219280 is snRNA SubSeries of SuperSeries GSE219281"},
    {"family": "ALS_SPATIAL_IMMUNE", "accessions": ["GSE288365", "GSE268995"], "rule": "Companion spatial/immune studies; check donor overlap"},
    {"family": "BLOOD_EXPRESSION_PLATFORMS", "accessions": ["GSE112676", "GSE112680"], "rule": "Distinct Illumina array batches from shared ALS blood study; cross-modal corroboration only for GSE239901"},
    {"family": "ALS_GWAS", "accessions": ["GCST90027163", "GCST90027164"], "rule": "van Rheenen et al. 2021 cross-ancestry / European ALS GWAS overlap"},
    {"family": "GTEX_MULTITISSUE", "accessions": ["QTS000015", "QTD000201", "QTD000171", "QTD000176", "QTD000166", "QTD000281", "QTD000286", "QTD000356"], "rule": "Shared GTEx v10 donors across CNS and peripheral tissues"},
]

ALL_13_STUDIES: list[str] = [
    "110Gv0", "110GvA", "110GvB", "110GvC", "110GvD", "110GvE",
    "110GvF", "110GvG", "110GvH", "110GvI", "110GvJ", "110GvK", "110GvL",
]


class InvariantViolation(RuntimeError):
    """Raised on ENTER-SIS 4.4 runtime invariant failure (active even under python -O)."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise InvariantViolation(message)


def is_bot_miss(value: Any) -> bool:
    return isinstance(value, str) and bool(re.fullmatch(r"bot_MISS\[[A-Z0-9_]+\]", value))


def get_base_dir() -> Path:
    env_dir = os.environ.get("SUITE_110G_BASE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parents[3]


def get_results_dir() -> Path:
    d = get_base_dir() / "results" / "110G"
    d.mkdir(parents=True, exist_ok=True)
    return d


def get_data_dir() -> Path:
    env_dir = os.environ.get("SUITE_110G_DATA_DIR")
    d = Path(env_dir) if env_dir else Path(tempfile.gettempdir()) / "ec_110g_data"
    d.mkdir(parents=True, exist_ok=True)
    return d


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha512_file(path: Path) -> str:
    h = hashlib.sha512()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _sanitize_rfc8259(obj: Any) -> Any:
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {str(k): _sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_rfc8259(v) for v in obj]
    if hasattr(obj, "item") and callable(obj.item):
        return _sanitize_rfc8259(obj.item())
    return obj


def write_strict_json(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = _sanitize_rfc8259(payload)
    text = json.dumps(clean, indent=2, ensure_ascii=False, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def read_strict_json(path: Path) -> Any:
    def _reject(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 JSON constant forbidden: {val}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def make_study_envelope(
    study_id: str,
    title: str,
    track: str,
    status: str,
    summary: dict[str, Any],
    hypotheses: list[dict[str, Any]],
    bot_misses: list[dict[str, str]],
    datasets_used: list[dict[str, Any]],
    artifacts: list[str],
) -> dict[str, Any]:
    require(study_id in ALL_13_STUDIES, f"Invalid study_id: {study_id}")
    for bm in bot_misses:
        require(is_bot_miss(bm.get("sentinel")), f"Invalid bot_MISS sentinel in {study_id}: {bm}")
    for h in hypotheses:
        require(h.get("verdict") in VALID_VERDICTS, f"Invalid verdict in {study_id}: {h}")
    return {
        "study_id": study_id,
        "title": title,
        "track": track,
        "status": status,
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "bar_increment": BAR_INCREMENT,
        "governance": GOVERNANCE,
        "summary": summary,
        "hypotheses": hypotheses,
        "bot_misses": bot_misses,
        "datasets_used": datasets_used,
        "artifacts": artifacts,
    }
