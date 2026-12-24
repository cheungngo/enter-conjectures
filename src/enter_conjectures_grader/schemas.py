"""Strict data schemas, enums, and RFC 8259 JSON utilities for Programme EC-2026 v16.0.0 grading.

Governance contract: ENTER-SIS 4.3 (backward-compatible with ENTER-SIS 4.2)
- PUBLIC_DATA_ONLY = True
- CONTROLLED_ACCESS_DATA = False
- SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
- DONOR_LEVEL_INFERENCE = True
- BAR_INCREMENT = 0
- bot_MISS != 0.0 (unassayed modalities are typed as M, never coerced to null D or 0.0)
- TWO_AXIS_DECOUPLING = True (study rigor strictly decoupled from finding truth value)
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import Enum
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional


GOVERNANCE_CONTRACT: Dict[str, Any] = {
    "standard": "ENTER-SIS 4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "DONOR_LEVEL_INFERENCE": True,
    "BAR_INCREMENT": 0,
    "BOT_MISS_NOT_ZERO": True,
    "TWO_AXIS_DECOUPLING": True,
    "TARGET_EC2026_RELEASE": "v19.0.0",
}

NEW_SUITES_V11_TO_V19 = frozenset({"083E", "083F", "083G", "083H", "109A", "109B", "109C", "109D", "ENTERGENO3", "110A", "110C", "110B", "110D", "111A", "111B", "111C", "111D", "106A", "105A", "105B", "106B", "086S", "103B", "103E", "082A", "074D", "104A", "084C", "087G", "094I", "107A", "104B", "011C", "091J", "104C", "091L", "091K", "104D", "102B", "102C", "107B", "102D", "084D", "102E", "110E", "108J", "110G", "110H", "112A", "110F", "112B", "112C", "011D", "112D", "011E", "113A", "084E", "109E", "113B", "113C", "REV001", "CONN01", "CONN02", "REV001B", "CONN03", "REV002A", "CONN04", "CONN05", "REV002B", "CONN06", "REV001C", "CONN01B"})
NEW_SUITES_V11_TO_V18 = NEW_SUITES_V11_TO_V19
NEW_SUITES_V11_TO_V17 = NEW_SUITES_V11_TO_V18
NEW_SUITES_V11_TO_V16 = NEW_SUITES_V11_TO_V17


class ExecutionStatus(str, Enum):
    """Study-level data execution completeness (orthogonal to biological outcome)."""

    LIVE_COMPLETE = "LIVE_COMPLETE"
    PARTIAL_BOT_MISS = "PARTIAL_BOT_MISS"
    STAGED_COLAB = "STAGED_COLAB"


class AuditStatus(str, Enum):
    """Study-level methodological / epistemic audit verdict."""

    CERTIFIED = "CERTIFIED"
    GUARDED = "GUARDED"
    CONFOUNDED = "CONFOUNDED"
    CAPPED = "CAPPED"
    UNAUDITED = "UNAUDITED"


class RigorTier(str, Enum):
    """Study-level methodological rigor tier (independent of conjecture truth value)."""

    S1_GOLD = "S1_GOLD"
    S2_HIGH = "S2_HIGH"
    S3_STANDARD = "S3_STANDARD"
    S4_EXPLORATORY = "S4_EXPLORATORY"
    S5_STAGED_ONLY = "S5_STAGED_ONLY"


class FindingTier(str, Enum):
    """Finding/target/conjecture base evidence tier (strict 9-level enum, no ad-hoc +/-)."""

    A_PLUS_PLUS = "A++"
    A_PLUS = "A+"
    A = "A"
    B = "B"
    C = "C"
    D = "D"
    X = "X"
    U = "U"
    M = "M"


class CausalGeneticFlag(str, Enum):
    """Structured orthogonal modifier for germline causal genetics (MR + colocalization)."""

    COLOC_H4_CONFIRMED = "COLOC_H4_CONFIRMED"
    MR_FDR_ONLY = "MR_FDR_ONLY"
    LD_BYSTANDER_H3 = "LD_BYSTANDER_H3"
    NULL = "NULL"
    M = "M"


class ConfounderFlag(str, Enum):
    """Structured orthogonal modifier for known confounder / composition / provenance audits."""

    PASS = "PASS"
    COMPOSITION_CONFOUNDED = "COMPOSITION_CONFOUNDED"
    DTHHRDY_ATTENUATED = "DTHHRDY_ATTENUATED"
    PROLIFERATION_CONFOUNDED = "PROLIFERATION_CONFOUNDED"
    PROVENANCE_CONFOUNDED = "PROVENANCE_CONFOUNDED"
    M = "M"


class InterventionFlag(str, Enum):
    """Structured orthogonal modifier for human interventional / pharmacovigilance evidence."""

    REVERSED = "REVERSED"
    NULL_TOST = "NULL_TOST"
    ANTAGONIZED = "ANTAGONIZED"
    BACKFIRE_GUARDED = "BACKFIRE_GUARDED"
    M = "M"


@dataclass
class StudyEvidenceInput:
    """Normalized raw evidence extracted from a single study in cheungngo/enter-conjectures."""

    study_id: str
    suite: str
    title: str
    source_file: str
    raw_status: str = ""
    raw_verdict: str = ""
    legacy_study_grade: Optional[str] = None
    outcome_class: Optional[str] = None
    has_live_data: bool = True
    has_bot_miss: bool = False
    bot_miss_count: int = 0
    is_colab_staged_only: bool = False
    donor_level_inference: bool = True
    confounder_controlled: bool = False
    has_negative_control_or_tost: bool = False
    has_multiple_testing_control: bool = True
    has_sha256_manifest: bool = True
    n_cohorts_or_datasets: int = 1
    is_multi_omic: bool = False
    is_cross_species_or_ancestry: bool = False
    is_intervention_rct: bool = False
    is_causal_genetics: bool = False
    is_synthesis_or_atlas: bool = False
    audit_flags: List[str] = field(default_factory=list)
    finding_headline: str = ""
    finding_direction_summary: str = ""
    # Quantitative signals (optional; None when unassayed)
    min_p_value: Optional[float] = None
    min_fdr: Optional[float] = None
    max_coloc_pp_h4: Optional[float] = None
    max_coloc_pp_h3: Optional[float] = None
    heterogeneity_i2: Optional[float] = None
    tost_equivalent_null: bool = False
    explicit_refuted_or_null: bool = False
    explicit_contradiction_or_reversal: bool = False
    explicit_underpowered_or_unresolved: bool = False
    explicit_missing_modality_only: bool = False
    replicated_independently: bool = False
    high_heterogeneity_flag: bool = False
    mechanistic_ceiling: str = "Observational public-cohort inference"
    accessions: List[str] = field(default_factory=list)


@dataclass
class ConjectureInput:
    """Normalized raw conjecture/hypothesis record from multi-hypothesis ledgers (083H, 109B)."""

    conjecture_id: str
    suite: str
    linked_studies: str
    statement: str
    raw_status: str
    evidence_summary: str
    source_file: str


@dataclass
class StudyGradeRecord:
    """Axis 1 output: Study-level execution completeness, audit status, and rigor grade."""

    study_id: str
    suite: str
    cohort_wave: str
    title: str
    execution_status: str
    audit_status: str
    rigor_tier: str
    rigor_score: float
    rigor_breakdown: Dict[str, float]
    bot_miss_count: int
    audit_flags: List[str]
    legacy_study_grade: Optional[str]
    raw_status_original: str
    conflation_fixed: bool
    source_file: str

    def to_flat_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["audit_flags"] = ";".join(self.audit_flags)
        d["rigor_breakdown"] = json.dumps(self.rigor_breakdown, sort_keys=True)
        return d


@dataclass
class FindingGradeRecord:
    """Axis 2 output: Finding-level evidence tier, orthogonal flags, and 3-axis peer-review scores."""

    finding_id: str
    study_id: str
    suite: str
    cohort_wave: str
    claim_summary: str
    finding_tier: str
    finding_tier_label: str
    causal_genetic_flag: str
    confounder_flag: str
    intervention_flag: str
    novelty_score: float
    impact_score: float
    robustness_score: float
    composite_priority_score: float
    penalties_applied: List[str]
    mechanistic_ceiling: str
    legacy_grade: Optional[str]
    legacy_outcome_class: Optional[str]
    grade_delta: str
    rationale: str
    source_file: str

    def to_flat_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["penalties_applied"] = ";".join(self.penalties_applied)
        return d


@dataclass
class ConjectureFindingRecord:
    """Unified graded record for explicit sub-study conjectures/hypotheses (083H H01-H17, 109B H01-H20)."""

    conjecture_id: str
    suite: str
    linked_studies: str
    statement: str
    raw_status: str
    finding_tier: str
    finding_tier_label: str
    confounder_flag: str
    novelty_score: float
    impact_score: float
    robustness_score: float
    composite_priority_score: float
    evidence_summary: str
    rationale: str
    source_file: str


@dataclass
class TargetAtlasRecord:
    """Unified Atlas v9.0 target/module record resolving all 29 Atlas 8.0 entities with zero NaNs."""

    target: str
    axis: str
    di_dp_class: str
    finding_tier_v9: str
    causal_genetic_flag: str
    confounder_flag: str
    intervention_flag: str
    best_cis_mr_p: Optional[float]
    best_cis_mr_fdr: Optional[float]
    best_cis_mr_outcome: Optional[str]
    mr_fdr_sig_corrected: bool
    max_coloc_pp_h4: Optional[float]
    max_coloc_pp_h3: Optional[float]
    immune_mr_min_fdr: Optional[float]
    novelty_score: float
    impact_score: float
    robustness_score: float
    composite_priority_score_v9: float
    penalties_applied: List[str]
    legacy_grade_108f: Optional[str]
    legacy_grade_108g: Optional[str]
    grade_delta_v6_to_v9: str
    mechanistic_ceiling: str
    adjudication_rationale: str

    def to_flat_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["penalties_applied"] = ";".join(self.penalties_applied)
        return d


@dataclass
class LegacyDriftRecord:
    """Audit record documenting grade-schema drift or bugs detected across EC-2026 releases."""

    issue_id: str
    category: str
    affected_entity: str
    source_artifact: str
    reported_value: str
    verified_value: str
    severity: str
    resolution_in_grader: str


def sanitize_for_strict_json(obj: Any) -> Any:
    """Recursively replace NaN/Inf floats with None for strict RFC 8259 JSON compliance."""
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return round(obj, 6)
    if isinstance(obj, Enum):
        return obj.value
    if isinstance(obj, dict):
        return {str(k): sanitize_for_strict_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_for_strict_json(v) for v in obj]
    return obj


def write_strict_json(path: Path, payload: Any) -> None:
    """Write RFC 8259 strict JSON (allow_nan=False) with deterministic key ordering."""
    clean = sanitize_for_strict_json(payload)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(clean, indent=2, sort_keys=False, allow_nan=False, ensure_ascii=False)
    path.write_text(text + "\n", encoding="utf-8")


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()
