"""Decoupled Evidence Score (E) and Research Priority Score (P) engine (KIS-02, KIS-21)."""

from __future__ import annotations

from typing import Any


def compute_evidence_score(
    R: float | None,
    S: float | None,
    I: float | None,
    C: float | None,
    T: float | None,
) -> float | None:
    """E = 0.25R + 0.25S + 0.20I + 0.15C + 0.15T; missing components are NEVER imputed as 0."""
    vals = [R, S, I, C, T]
    if any(v is None for v in vals):
        return None
    e = 0.25 * R + 0.25 * S + 0.20 * I + 0.15 * C + 0.15 * T  # type: ignore[operator]
    return round(max(0.0, min(100.0, e)), 2)


def compute_priority_score(
    N: float | None,
    V: float | None,
    F: float | None,
    G: float | None,
    B: float | None,
) -> float | None:
    """P = 0.30N + 0.25V + 0.20F + 0.15G + 0.10B; strictly decoupled from E."""
    vals = [N, V, F, G, B]
    if any(v is None for v in vals):
        return None
    p = 0.30 * N + 0.25 * V + 0.20 * F + 0.15 * G + 0.10 * B  # type: ignore[operator]
    return round(max(0.0, min(100.0, p)), 2)


def classify_connection_tier(
    evidence_score: float | None,
    n_independent_suites: int,
    flags: list[str],
    has_refutation: bool = False,
    all_refuted: bool = False,
) -> str:
    fset = set(flags)
    if "MISSING_PRIMARY_ARTIFACT" in fset or evidence_score is None:
        return "KM_MISSING"
    if all_refuted:
        return "KD_REFUTED"
    if "LD_CONFOUNDED" in fset or "COMPOSITION_CONFOUNDED" in fset or "PROLIFERATION_CONFOUNDED" in fset:
        return "KX_CONFOUNDED"
    if "CONTRADICTORY_EVIDENCE" in fset and has_refutation and n_independent_suites < 2:
        return "KU_UNRESOLVED"
    if evidence_score >= 82.0 and n_independent_suites >= 3 and "SHARED_DATASET" not in fset and not has_refutation:
        return "K1_ESTABLISHED"
    if evidence_score >= 72.0 and n_independent_suites >= 2:
        return "K2_REPLICATED"
    if evidence_score >= 62.0:
        return "K3_CONVERGENT"
    if evidence_score >= 50.0:
        return "K4_SUGGESTIVE"
    if evidence_score >= 35.0:
        return "K5_HYPOTHETICAL"
    return "K6_SPECULATIVE"
