"""Strict RFC-8259 JSON, evidence-ceiling enforcement, and rollup table builders."""
from __future__ import annotations
from .stats_core import sanitize_json, write_strict_json

ALLOWED_OUTCOME_LABELS = frozenset({
    "REPLICATED_WITHIN_LINEAGE",
    "REPLICATED_CROSS_PLATFORM",
    "REPLICATED_SPATIALLY",
    "SUPPORTED_REGULATORY_SHARING",
    "CONTEXT_SPECIFIC",
    "CELL_COMPOSITION_ATTENUATED",
    "PROLIFERATION_ATTENUATED",
    "DRIVER_DEPENDENT",
    "PRIOR_SENSITIVE",
    "DIRECTION_REVERSED",
    "EQUIVALENT_TO_NULL",
    "UNDERPOWERED",
    "NOT_MEASURED",
    "NOT_TESTABLE",
    "INSUFFICIENT_DONOR_METADATA",
})

FORBIDDEN_CAUSAL_PHRASES = (
    "proves causal mediation",
    "establishes clinical safety",
    "proves metabolic flux",
    "demonstrates kinase phosphorylation",
)
