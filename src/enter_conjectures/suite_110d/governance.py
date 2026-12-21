"""ENTER-SIS 4.4 Governance, Strict RFC 8259 JSON, SHA-256 & bot_MISS contracts.

Integrates directly with cheungngo/enter-genomics contracts.missingness and evidence.axes.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

# Ensure enter-genomics is importable
import tempfile
_EG_SRC = os.environ.get("ENTER_GENOMICS_SRC", str(Path(tempfile.gettempdir()) / "enter-genomics" / "src"))
if os.path.isdir(_EG_SRC) and _EG_SRC not in sys.path:
    sys.path.insert(0, _EG_SRC)

from enter_genomics.contracts.missingness import (  # noqa: E402
    MissingDataPolicy,
    MissingReason,
    MissingWitness,
)
from enter_genomics.evidence.axes import EvidenceAxes  # noqa: E402

RANDOM_SEED = 2026110
GOVERNANCE_SPEC = "ENTER-SIS-4.4"
REVISION = "110D-R2"
PROGRAMME = "EC-2026"
SUITE = "110D"

GOVERNANCE_CONTRACT = {
    "programme": PROGRAMME,
    "suite": SUITE,
    "revision": REVISION,
    "governance_spec": GOVERNANCE_SPEC,
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "PRIVATE_GOOGLE_DRIVE_REQUIRED": False,
    "LOGIN_REQUIRED_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "DONOR_LEVEL_INFERENCE": True,
    "PSEUDOREPLICATION_ALLOWED": False,
    "BH_FDR_THRESHOLD": 0.05,
    "CONFIDENCE_INTERVAL": 0.95,
    "BAR_INCREMENT": 0,
    "RANDOM_SEED": RANDOM_SEED,
    "STRICT_RFC8259_JSON": True,
    "ALLOW_NAN": False,
}


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def unwrap_lifted(obj: Any) -> Any:
    """Unwrap enter_genomics.contracts.missingness.Lifted values cleanly (returns None if witness-only)."""
    if hasattr(obj, "witness") and (hasattr(obj, "_value") or hasattr(obj, "value")):
        if getattr(obj, "witness", None) is not None:
            return None
        return getattr(obj, "_value", getattr(obj, "value", None))
    return obj


def sanitize_json(obj: Any) -> Any:
    """Recursively convert numpy types and replace NaN/Inf with None for strict RFC 8259 JSON."""
    obj = unwrap_lifted(obj)
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, int):
        return int(obj)
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return float(obj)
    if hasattr(obj, "item") and callable(obj.item):
        return sanitize_json(obj.item())
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    return str(obj)


def write_strict_json(path: str | Path, payload: Any) -> str:
    """Write strict RFC 8259 JSON (allow_nan=False) and return its SHA-256 digest."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    p.write_text(text + "\n", encoding="utf-8")
    # Verify round-trip strict parse
    json.loads(text)
    return sha256_file(p)


def make_bot_miss(
    study_id: str,
    sentinel: str,
    feature: str,
    detail: str,
    reason: MissingReason = MissingReason.SOURCE_UNAVAILABLE,
    stage: str = "analysis",
) -> dict[str, Any]:
    """Create a typed bot_MISS witness backed by enter_genomics.contracts.missingness.MissingWitness."""
    w = MissingWitness(
        reason=reason,
        source_engine="suite_110d",
        operation_id=f"{study_id}:{feature}",
        stage=stage,
        detail=detail,
    )
    return {
        "study_id": study_id,
        "feature": feature,
        "estimate": None,
        "p_value": None,
        "q_value": None,
        "status": "bot_MISS",
        "sentinel": sentinel,
        "imputed_as_zero": False,
        "evidence_eligible": False,
        "missing_policy": MissingDataPolicy.STRICT.value,
        "missing_reason": w.reason.value,
        "detail": detail,
        "recorded_at_utc": utc_now_iso(),
    }


def make_evidence_axes(
    entity_id: str,
    **kwargs: str,
) -> dict[str, Any]:
    """Build an enter_genomics EvidenceAxes record with bar_increment=0 enforced."""
    ea = EvidenceAxes(entity_id=entity_id, bar_increment=0, **kwargs)
    return {
        "entity_id": ea.entity_id,
        "a1_data_availability": ea.a1_data_availability,
        "a2_measurement_validity": ea.a2_measurement_validity,
        "a3_genetic_association": ea.a3_genetic_association,
        "a4_genetic_architecture": ea.a4_genetic_architecture,
        "a5_gene_pathway_association": ea.a5_gene_pathway_association,
        "a6_molecular_association": ea.a6_molecular_association,
        "a7_fine_mapping": ea.a7_fine_mapping,
        "a8_colocalization": ea.a8_colocalization,
        "a9_causal_identification": ea.a9_causal_identification,
        "a10_biological_context": ea.a10_biological_context,
        "a11_independent_replication": ea.a11_independent_replication,
        "a12_clinical_evidence": ea.a12_clinical_evidence,
        "bar_increment": ea.bar_increment,
    }


def compute_adjudication_score(D: float, R: float, Q: float, C: float, S: float) -> float:
    """E = 25 * (0.30*D + 0.25*R + 0.15*Q + 0.15*C + 0.15*S), each in [0, 4] -> [0, 100]."""
    for name, val in [("D", D), ("R", R), ("Q", Q), ("C", C), ("S", S)]:
        if not (0.0 <= val <= 4.0):
            raise ValueError(f"Dimension {name}={val} outside [0, 4]")
    return round(25.0 * (0.30 * D + 0.25 * R + 0.15 * Q + 0.15 * C + 0.15 * S), 2)
