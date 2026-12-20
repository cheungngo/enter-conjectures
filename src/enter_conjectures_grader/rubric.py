"""Deterministic two-axis grading engine for Programme EC-2026 v16.0.0 studies, findings, and conjectures.

Axis 1 — Study Rigor & Execution Grade (StudyGradeRecord)
    Evaluates HOW WELL a study was executed (live data completeness, donor-level
    inference, confounder adjustment, multiple-testing control, negative controls/TOST,
    and cryptographic provenance), STRICTLY INDEPENDENT of whether the biological
    hypothesis was supported or falsified.

Axis 2 — Finding Evidence Tier & 3-Axis Calibration (FindingGradeRecord & ConjectureFindingRecord)
    Evaluates WHAT THE EVIDENCE SUPPORTS for the biological claim, using a strict
    9-tier enum (A++, A+, A, B, C, D, X, U, M), three orthogonal structured flags
    (causal_genetic_flag, confounder_flag, intervention_flag), and a 0–100
    peer-review calibration rubric (Novelty, Potential Impactfulness, Robustness)
    with explicit LD-bystander, provenance, and confounder penalties.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from .schemas import (
    NEW_SUITES_V11_TO_V16,
    AuditStatus,
    CausalGeneticFlag,
    ConfounderFlag,
    ConjectureFindingRecord,
    ConjectureInput,
    ExecutionStatus,
    FindingGradeRecord,
    FindingTier,
    InterventionFlag,
    RigorTier,
    StudyEvidenceInput,
    StudyGradeRecord,
)


TIER_LABELS: Dict[FindingTier, str] = {
    FindingTier.A_PLUS_PLUS: "Causal-Genetic + Multi-Modal Replicated",
    FindingTier.A_PLUS: "Multi-Omic / Interventional Replicated",
    FindingTier.A: "Independently Replicated (Confounder-Controlled)",
    FindingTier.B: "Context-Specific or Heterogeneous Replication",
    FindingTier.C: "Preliminary / Nominal / Exploratory",
    FindingTier.D: "Refuted / TOST-Null / Negative Control",
    FindingTier.X: "Replicated Directional Contradiction",
    FindingTier.U: "Assayed but Underpowered / Unresolved",
    FindingTier.M: "Unassayed Modality (bot_MISS)",
}

TIER_BASE_ROBUSTNESS: Dict[FindingTier, float] = {
    FindingTier.A_PLUS_PLUS: 95.0,
    FindingTier.A_PLUS: 88.0,
    FindingTier.A: 78.0,
    FindingTier.B: 64.0,
    FindingTier.C: 46.0,
    FindingTier.D: 82.0,  # A cleanly refuted / TOST-null finding can still be highly robust
    FindingTier.X: 68.0,  # Replicated directional contradiction is empirically solid
    FindingTier.U: 35.0,
    FindingTier.M: 20.0,
}

TIER_RANK: Dict[str, int] = {
    "A++": 9,
    "A+": 8,
    "A": 7,
    "B": 6,
    "C": 5,
    "X": 4,
    "U": 3,
    "D": 2,
    "M": 1,
}


def classify_execution_status(ev: StudyEvidenceInput) -> ExecutionStatus:
    """Map heterogeneous per-suite status strings into the strict 3-value ExecutionStatus enum."""
    raw = (ev.raw_status or "").upper()
    if ev.is_colab_staged_only or (
        ("COLAB" in raw or "DISCOVERED_AWAITING" in raw or "NOT_EVALUABLE" in raw)
        and "PARTIAL" not in raw
        and not ev.has_live_data
    ):
        return ExecutionStatus.STAGED_COLAB
    if (
        ev.has_bot_miss
        or ev.bot_miss_count > 0
        or "PARTIAL" in raw
        or "BOT_MISS" in raw
        or "STAGE2" in raw
        or "BOUNDARY" in raw
        or "RETRIEVAL_FAILED" in raw
    ):
        return ExecutionStatus.PARTIAL_BOT_MISS
    return ExecutionStatus.LIVE_COMPLETE


def classify_audit_status(ev: StudyEvidenceInput) -> AuditStatus:
    """Map audit flags, outcome classes, and raw statuses into the strict AuditStatus enum."""
    flags_upper = {f.upper() for f in ev.audit_flags}
    raw = (ev.raw_status or "").upper()
    oc = (ev.outcome_class or "").upper()
    combined = flags_upper | {raw, oc}

    if any(
        k in s
        for s in combined
        for k in (
            "COMPOSITION_CONFOUNDED",
            "DTHHRDY_ATTENUATED",
            "PROLIFERATION_CONFOUNDED",
            "PROVENANCE_CONFOUNDED",
            "CONFOUNDED",
        )
    ):
        return AuditStatus.CONFOUNDED
    if any(
        k in s
        for s in combined
        for k in (
            "OVERCLAIM_CAPPED",
            "MULTI_MODAL_CONCORDANT_CAPPED",
            "PARTIAL_EVIDENCE_CAPPED",
            "NOT_ESTIMABLE",
            "NON_IDENTIFIABLE",
            "NOT_IDENTIFIABLE",
        )
    ):
        return AuditStatus.CAPPED
    if any(
        k in s
        for s in combined
        for k in (
            "DUAL_BACKFIRE_GUARDED",
            "SIGN_REVERSAL_DETECTED",
            "CONTRADICTION_DETECTED",
            "TENSION_PRESERVED",
            "TENSION_RECORDED",
            "LD_BYSTANDER",
        )
    ):
        return AuditStatus.GUARDED
    if ev.has_live_data:
        return AuditStatus.CERTIFIED
    return AuditStatus.UNAUDITED


def grade_study(ev: StudyEvidenceInput) -> StudyGradeRecord:
    """Compute Axis 1 StudyGradeRecord strictly independent of hypothesis truth value."""
    exec_status = classify_execution_status(ev)
    audit_status = classify_audit_status(ev)

    pts_exec = {
        ExecutionStatus.LIVE_COMPLETE: 25.0,
        ExecutionStatus.PARTIAL_BOT_MISS: 18.0,
        ExecutionStatus.STAGED_COLAB: 8.0,
    }[exec_status]
    pts_donor = 20.0 if ev.donor_level_inference else 5.0
    pts_conf = 15.0 if ev.confounder_controlled else 6.0

    pts_breadth = 6.0
    if ev.n_cohorts_or_datasets >= 2:
        pts_breadth += 5.0
    if ev.is_multi_omic or ev.is_cross_species_or_ancestry or ev.is_intervention_rct:
        pts_breadth += 4.0

    pts_fdr = 10.0 if ev.has_multiple_testing_control else 3.0
    pts_neg = 10.0 if ev.has_negative_control_or_tost else 3.0
    pts_hash = 5.0 if ev.has_sha256_manifest else 0.0

    breakdown = {
        "live_execution": pts_exec,
        "donor_level_inference": pts_donor,
        "confounder_control": pts_conf,
        "cohort_and_modal_breadth": pts_breadth,
        "multiple_testing_control": pts_fdr,
        "negative_control_or_tost": pts_neg,
        "sha256_provenance": pts_hash,
    }
    rigor_score = round(sum(breakdown.values()), 2)

    if exec_status == ExecutionStatus.STAGED_COLAB:
        rigor_tier = RigorTier.S5_STAGED_ONLY
    elif rigor_score >= 88.0:
        rigor_tier = RigorTier.S1_GOLD
    elif rigor_score >= 76.0:
        rigor_tier = RigorTier.S2_HIGH
    elif rigor_score >= 62.0:
        rigor_tier = RigorTier.S3_STANDARD
    else:
        rigor_tier = RigorTier.S4_EXPLORATORY

    conflation_fixed = bool(
        ev.legacy_study_grade in ("D", "C", "U")
        and rigor_tier in (RigorTier.S1_GOLD, RigorTier.S2_HIGH)
        and (ev.explicit_refuted_or_null or ev.tost_equivalent_null or ev.explicit_underpowered_or_unresolved)
    )

    wave = "NEW_V11_TO_V16" if ev.suite in NEW_SUITES_V11_TO_V16 else "CORE_V1_TO_V10"

    return StudyGradeRecord(
        study_id=ev.study_id,
        suite=ev.suite,
        cohort_wave=wave,
        title=ev.title,
        execution_status=exec_status.value,
        audit_status=audit_status.value,
        rigor_tier=rigor_tier.value,
        rigor_score=rigor_score,
        rigor_breakdown=breakdown,
        bot_miss_count=ev.bot_miss_count,
        audit_flags=sorted(set(ev.audit_flags)),
        legacy_study_grade=ev.legacy_study_grade,
        raw_status_original=ev.raw_status,
        conflation_fixed=conflation_fixed,
        source_file=ev.source_file,
    )


def infer_causal_genetic_flag(ev: StudyEvidenceInput) -> CausalGeneticFlag:
    """Determine orthogonal causal genetic modifier from MR FDR and Wakefield colocalization."""
    mr_sig = ev.min_fdr is not None and ev.min_fdr < 0.05
    h4_ok = ev.max_coloc_pp_h4 is not None and ev.max_coloc_pp_h4 >= 0.80
    h3_trap = ev.max_coloc_pp_h3 is not None and ev.max_coloc_pp_h3 >= 0.50

    if h3_trap and (mr_sig or (ev.min_p_value is not None and ev.min_p_value < 0.005)):
        return CausalGeneticFlag.LD_BYSTANDER_H3
    if mr_sig and h4_ok:
        return CausalGeneticFlag.COLOC_H4_CONFIRMED
    if mr_sig:
        return CausalGeneticFlag.MR_FDR_ONLY
    if ev.is_causal_genetics or ev.min_fdr is not None or ev.max_coloc_pp_h4 is not None:
        return CausalGeneticFlag.NULL
    return CausalGeneticFlag.M


def infer_confounder_flag(ev: StudyEvidenceInput) -> ConfounderFlag:
    """Determine orthogonal confounder modifier including provenance confounding (MC38)."""
    text = " ".join(
        [ev.raw_status, ev.raw_verdict, ev.outcome_class or "", ev.finding_headline, " ".join(ev.audit_flags)]
    ).upper()
    if "PROVENANCE_CONFOUNDED" in text or ("MC38" in text and "CONFOUNDED" in text):
        return ConfounderFlag.PROVENANCE_CONFOUNDED
    if "DTHHRDY" in text and ("ATTENUAT" in text or "QUANTIFIED" in text or "CONFOUND" in text):
        return ConfounderFlag.DTHHRDY_ATTENUATED
    if (
        "COMPOSITION_CONFOUNDED" in text
        or "COMPOSITION_OR_NULL" in text
        or "INFILTRAT" in text
        or (ev.outcome_class and ev.outcome_class.upper() == "CONFOUNDED")
    ):
        return ConfounderFlag.COMPOSITION_CONFOUNDED
    if "PROLIFERATION_CONFOUNDED" in text or "CELL_CYCLE_CONFOUNDED" in text:
        return ConfounderFlag.PROLIFERATION_CONFOUNDED
    if ev.confounder_controlled:
        return ConfounderFlag.PASS
    return ConfounderFlag.M


def infer_intervention_flag(ev: StudyEvidenceInput) -> InterventionFlag:
    """Determine orthogonal human intervention / pharmacovigilance modifier."""
    text = " ".join([ev.raw_status, ev.raw_verdict, ev.finding_headline, " ".join(ev.audit_flags)]).upper()
    if "DUAL_BACKFIRE" in text or "BACKFIRE_GUARDED" in text:
        return InterventionFlag.BACKFIRE_GUARDED
    if "ANTAGONI" in text or ("ATTENUAT" in text and "METFORMIN" in text):
        return InterventionFlag.ANTAGONIZED
    if ev.tost_equivalent_null or "EQUIVALENT_TO_NULL" in text or "TOST_EQUIVALENT_NULL" in text:
        return InterventionFlag.NULL_TOST
    if ev.is_intervention_rct and ("REVERS" in text or "SIGNIFICANT_SHIFT" in text or "CONVERG" in text):
        return InterventionFlag.REVERSED
    return InterventionFlag.M


def _normalize_legacy_grade(raw: Optional[str]) -> Optional[str]:
    if not raw:
        return None
    s = str(raw).strip()
    if s in ("", "nan", "None", "NaN"):
        return None
    for prefix in ("A++", "A+", "A", "B+", "B-", "B", "C+", "C-", "C", "D", "X", "U", "M"):
        if (
            s == prefix
            or s.startswith(prefix + " ")
            or s.startswith(prefix + "_")
            or s.startswith("Grade_" + prefix)
            or s.startswith("Grade " + prefix)
        ):
            if prefix in ("B+", "B-"):
                return "B"
            if prefix in ("C+", "C-"):
                return "C"
            return prefix
    return None


def compute_grade_delta(legacy_grade: Optional[str], new_tier: FindingTier, conflation_fixed: bool = False) -> str:
    if conflation_fixed:
        return "CONFLATION_FIXED"
    norm = _normalize_legacy_grade(legacy_grade)
    if norm is None:
        return "NEWLY_GRADED"
    old_r = TIER_RANK.get(norm, 0)
    new_r = TIER_RANK.get(new_tier.value, 0)
    if new_r > old_r:
        return "UPGRADED"
    if new_r < old_r:
        return "DOWNGRADED"
    return "UNCHANGED"


def score_three_axis(
    tier: FindingTier,
    rigor_score: float,
    causal_flag: CausalGeneticFlag,
    confounder_flag: ConfounderFlag,
    intervention_flag: InterventionFlag,
    ev: StudyEvidenceInput,
) -> Tuple[float, float, float, float, List[str]]:
    """Compute peer-review calibrated 0–100 scores across Novelty, Impact, and Robustness."""
    penalties: List[str] = []
    penalty_pts = 0.0

    # 1. Novelty (0–100)
    novelty = 62.0
    if ev.is_multi_omic:
        novelty += 12.0
    if ev.is_causal_genetics:
        novelty += 10.0
    if ev.is_cross_species_or_ancestry:
        novelty += 8.0
    if ev.is_intervention_rct:
        novelty += 8.0
    if tier in (FindingTier.D, FindingTier.X):
        novelty += 6.0
    if ev.is_synthesis_or_atlas:
        novelty -= 8.0
    novelty = max(20.0, min(96.0, round(novelty, 1)))

    # 2. Potential Impactfulness (0–100)
    impact_base = {
        FindingTier.A_PLUS_PLUS: 94.0,
        FindingTier.A_PLUS: 86.0,
        FindingTier.A: 78.0,
        FindingTier.B: 66.0,
        FindingTier.C: 52.0,
        FindingTier.D: 70.0,
        FindingTier.X: 74.0,
        FindingTier.U: 44.0,
        FindingTier.M: 35.0,
    }[tier]
    if ev.is_intervention_rct or intervention_flag in (
        InterventionFlag.REVERSED,
        InterventionFlag.BACKFIRE_GUARDED,
        InterventionFlag.ANTAGONIZED,
    ):
        impact_base += 6.0
    if causal_flag == CausalGeneticFlag.COLOC_H4_CONFIRMED:
        impact_base += 5.0
    impact = max(20.0, min(98.0, round(impact_base, 1)))

    # 3. Robustness (0–100)
    robustness = 0.55 * TIER_BASE_ROBUSTNESS[tier] + 0.45 * rigor_score
    if ev.replicated_independently:
        robustness += 4.0
    if ev.has_negative_control_or_tost:
        robustness += 3.0

    # Explicit forensic penalties
    if causal_flag == CausalGeneticFlag.LD_BYSTANDER_H3:
        penalties.append("LD_BYSTANDER_H3(-12.0)")
        penalty_pts += 12.0
        robustness -= 10.0
    if confounder_flag in (
        ConfounderFlag.COMPOSITION_CONFOUNDED,
        ConfounderFlag.PROLIFERATION_CONFOUNDED,
        ConfounderFlag.PROVENANCE_CONFOUNDED,
    ):
        penalties.append(f"{confounder_flag.value}(-10.0)")
        penalty_pts += 10.0
        robustness -= 12.0
    elif confounder_flag == ConfounderFlag.DTHHRDY_ATTENUATED:
        penalties.append("DTHHRDY_ATTENUATED(-6.0)")
        penalty_pts += 6.0
        robustness -= 6.0
    if intervention_flag == InterventionFlag.BACKFIRE_GUARDED:
        penalties.append("DUAL_BACKFIRE_GUARDED(-8.0)")
        penalty_pts += 8.0
    if ev.high_heterogeneity_flag or (ev.heterogeneity_i2 is not None and ev.heterogeneity_i2 >= 50.0):
        penalties.append("HIGH_HETEROGENEITY_I2(-5.0)")
        penalty_pts += 5.0
        robustness -= 5.0

    robustness = max(10.0, min(98.0, round(robustness, 1)))
    composite = round(max(0.0, min(100.0, 0.25 * novelty + 0.35 * impact + 0.40 * robustness - 0.5 * penalty_pts)), 1)
    return novelty, impact, robustness, composite, penalties


def grade_finding(ev: StudyEvidenceInput, study_grade: StudyGradeRecord) -> FindingGradeRecord:
    """Compute Axis 2 FindingGradeRecord deterministically from extracted study evidence."""
    causal_flag = infer_causal_genetic_flag(ev)
    confounder_flag = infer_confounder_flag(ev)
    intervention_flag = infer_intervention_flag(ev)
    oc = (ev.outcome_class or "").upper()

    # Deterministic base tier decision tree (strict anti-inflation order)
    if (
        ev.explicit_missing_modality_only
        or oc in ("BOT_MISS", "NOT_MEASURED")
        or study_grade.execution_status == ExecutionStatus.STAGED_COLAB.value
    ):
        tier = FindingTier.M
        rationale = "Primary modality unassayed, retrieval-blocked, or Colab-staged only (bot_MISS != 0.0)."
    elif ev.explicit_contradiction_or_reversal:
        tier = FindingTier.X
        rationale = "Replicated directional contradiction or sign reversal across cohorts/modalities."
    elif ev.explicit_refuted_or_null or ev.tost_equivalent_null:
        tier = FindingTier.D
        rationale = "Conjecture refuted, TOST-equivalent to null, or confirmed negative control."
    elif (
        ev.explicit_underpowered_or_unresolved
        or oc in ("UNDERPOWERED", "INCONCLUSIVE", "NON_IDENTIFIABLE", "NOT_IDENTIFIABLE")
    ):
        tier = FindingTier.U
        rationale = "Assayed but underpowered, non-identifiable, or wide CI; unresolved."
    elif oc in ("EXPLORATORY_ONLY", "DIRECTIONAL_ONLY"):
        tier = FindingTier.C
        rationale = f"Explicitly classified as {oc}; preliminary directional or exploratory evidence only."
    elif oc in ("CONTEXT_DEPENDENT", "CONFOUNDED", "PROVENANCE_CONFOUNDED"):
        tier = FindingTier.B
        rationale = f"Context-dependent or confounder-bounded finding ({oc}); capped at Tier B."
    elif (
        causal_flag == CausalGeneticFlag.COLOC_H4_CONFIRMED
        and ev.replicated_independently
        and confounder_flag == ConfounderFlag.PASS
    ):
        tier = FindingTier.A_PLUS_PLUS
        rationale = "Multi-modal replication anchored by cis-MR FDR < 0.05 and Wakefield PP.H4 >= 0.80 without LD-bystander trap."
    elif (
        (ev.is_multi_omic or ev.is_intervention_rct)
        and ev.replicated_independently
        and confounder_flag == ConfounderFlag.PASS
        and not ev.high_heterogeneity_flag
    ):
        tier = FindingTier.A_PLUS
        rationale = "Cross-modal (protein/metabolite/interventional) convergence with independent cohort replication."
    elif (
        (ev.replicated_independently or oc in ("REPLICATED", "REPLICATED_DIRECTIONAL_ASSOCIATION", "SUPPORTED"))
        and confounder_flag == ConfounderFlag.PASS
        and not ev.high_heterogeneity_flag
    ):
        tier = FindingTier.A
        rationale = "Independently replicated signal after donor-level and confounder control."
    elif (
        ev.replicated_independently
        or (ev.min_fdr is not None and ev.min_fdr < 0.05)
        or ev.n_cohorts_or_datasets >= 2
    ):
        tier = FindingTier.B
        rationale = "Context-specific, single-axis, or heterogeneous replication (I2 >= 50% or confounder-attenuated)."
    else:
        tier = FindingTier.C
        rationale = "Preliminary, nominal, or single-cohort exploratory signal."

    # Anti-inflation guard: composition/provenance/proliferation-confounded signals cannot exceed Grade B
    if confounder_flag in (
        ConfounderFlag.COMPOSITION_CONFOUNDED,
        ConfounderFlag.PROLIFERATION_CONFOUNDED,
        ConfounderFlag.PROVENANCE_CONFOUNDED,
    ) and tier in (FindingTier.A_PLUS_PLUS, FindingTier.A_PLUS, FindingTier.A):
        tier = FindingTier.B
        rationale += f" Capped at B due to {confounder_flag.value}."

    # Anti-inflation guard: LD_BYSTANDER_H3 cannot achieve A++
    if causal_flag == CausalGeneticFlag.LD_BYSTANDER_H3 and tier == FindingTier.A_PLUS_PLUS:
        tier = FindingTier.A
        rationale += " Capped below A++ due to Wakefield PP.H3 >= 0.50 LD-bystander trap."

    novelty, impact, robustness, composite, penalties = score_three_axis(
        tier=tier,
        rigor_score=study_grade.rigor_score,
        causal_flag=causal_flag,
        confounder_flag=confounder_flag,
        intervention_flag=intervention_flag,
        ev=ev,
    )

    delta = compute_grade_delta(
        legacy_grade=ev.legacy_study_grade,
        new_tier=tier,
        conflation_fixed=study_grade.conflation_fixed,
    )

    claim = ev.finding_headline or ev.raw_verdict or ev.title
    return FindingGradeRecord(
        finding_id=f"F-{ev.study_id}",
        study_id=ev.study_id,
        suite=ev.suite,
        cohort_wave=study_grade.cohort_wave,
        claim_summary=claim[:300],
        finding_tier=tier.value,
        finding_tier_label=TIER_LABELS[tier],
        causal_genetic_flag=causal_flag.value,
        confounder_flag=confounder_flag.value,
        intervention_flag=intervention_flag.value,
        novelty_score=novelty,
        impact_score=impact,
        robustness_score=robustness,
        composite_priority_score=composite,
        penalties_applied=penalties,
        mechanistic_ceiling=ev.mechanistic_ceiling,
        legacy_grade=ev.legacy_study_grade,
        legacy_outcome_class=ev.outcome_class,
        grade_delta=delta,
        rationale=rationale,
        source_file=ev.source_file,
    )


def grade_conjecture_hypothesis(c: ConjectureInput) -> ConjectureFindingRecord:
    """Deterministically grade explicit sub-study conjectures (083H H01-H17) & hypotheses (109B H01-H20)."""
    st = c.raw_status.upper()
    txt = (c.statement + " " + c.evidence_summary + " " + st).upper()

    if "PROVENANCE" in txt:
        conf_flag = ConfounderFlag.PROVENANCE_CONFOUNDED
    elif "CONFOUND" in txt or "INFILTRAT" in txt or "COMPOSITION" in txt:
        conf_flag = ConfounderFlag.COMPOSITION_CONFOUNDED
    elif "DTHHRDY" in txt:
        conf_flag = ConfounderFlag.DTHHRDY_ATTENUATED
    else:
        conf_flag = ConfounderFlag.PASS

    if any(k in st for k in ("NOT_MEASURED", "BOT_MISS", "UNASSAYED", "STAGED")):
        tier = FindingTier.M
        rationale = f"Unassayed modality ({c.raw_status}); typed M (bot_MISS != 0.0)."
    elif any(k in st for k in ("FALSIF", "REFUTED", "NULL", "REJECTED")):
        tier = FindingTier.D
        rationale = f"Empirically falsified or null ({c.raw_status})."
    elif any(k in st for k in ("CONTRADICT", "DISCORD", "REVERSAL")):
        tier = FindingTier.X
        rationale = f"Directional contradiction across cohorts/modalities ({c.raw_status})."
    elif any(k in st for k in ("NOT_IDENTIFIABLE", "UNRESOLVED", "INCONCLUSIVE", "UNDERPOWERED")):
        tier = FindingTier.U
        rationale = f"Non-identifiable or unresolved under current public data ({c.raw_status})."
    elif any(k in st for k in ("REPLICATED", "CONFIRMED")):
        tier = FindingTier.A
        rationale = f"Independently replicated across live public cohorts ({c.raw_status})."
    elif any(k in st for k in ("PARTIALLY", "CONTEXT", "CONFOUNDED")):
        tier = FindingTier.B
        rationale = f"Partially supported or context/confounder-bounded ({c.raw_status})."
    elif "SUPPORTED" in st or "EVALUATED_LIVE" in st:
        tier = FindingTier.A if conf_flag == ConfounderFlag.PASS else FindingTier.B
        rationale = f"Supported by live empirical analysis ({c.raw_status})."
    elif "DIRECTIONAL" in st or "EXPLORATORY" in st or "NOMINAL" in st:
        tier = FindingTier.C
        rationale = f"Directional or exploratory support only ({c.raw_status})."
    else:
        tier = FindingTier.C
        rationale = f"Default conservative exploratory tier for status '{c.raw_status}'."

    novelty = 79.0 if c.suite == "109D" else (78.0 if c.suite == "109C" else (76.0 if c.suite == "109B" else 74.0))
    impact = {
        FindingTier.A: 82.0,
        FindingTier.B: 68.0,
        FindingTier.C: 54.0,
        FindingTier.D: 72.0,
        FindingTier.X: 74.0,
        FindingTier.U: 46.0,
        FindingTier.M: 36.0,
    }.get(tier, 60.0)
    robustness = TIER_BASE_ROBUSTNESS[tier]
    if conf_flag in (ConfounderFlag.PROVENANCE_CONFOUNDED, ConfounderFlag.COMPOSITION_CONFOUNDED):
        robustness = max(20.0, robustness - 10.0)
    composite = round(0.25 * novelty + 0.35 * impact + 0.40 * robustness, 1)

    return ConjectureFindingRecord(
        conjecture_id=c.conjecture_id,
        suite=c.suite,
        linked_studies=c.linked_studies,
        statement=c.statement,
        raw_status=c.raw_status,
        finding_tier=tier.value,
        finding_tier_label=TIER_LABELS[tier],
        confounder_flag=conf_flag.value,
        novelty_score=novelty,
        impact_score=impact,
        robustness_score=robustness,
        composite_priority_score=composite,
        evidence_summary=c.evidence_summary[:320],
        rationale=rationale,
        source_file=c.source_file,
    )
