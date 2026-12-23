"""Suite 110H (110H-R1) provenance, strict RFC-8259 JSON, SHA-256, and Two-Axis Decoupled Study Envelopes."""
from __future__ import annotations

import hashlib
import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .config import (
    BAR_INCREMENT,
    GOVERNANCE,
    MISSING_EVIDENCE_TAXONOMY,
    PROGRAMME,
    SUITE_ID,
    SUITE_REVISION,
    SUITE_VERSION,
    VALID_ADJUDICATION_STATES,
    VALID_EVIDENCE_TIERS,
)


class InvariantViolation(RuntimeError):
    """Always active even under python -O."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise InvariantViolation(message)


def bot_miss(reason: str) -> str:
    clean = reason.strip().upper().replace(" ", "_")
    return f"bot_MISS[{clean}]"


def sanitize_rfc8259(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    if hasattr(obj, "item") and callable(getattr(obj, "item")):
        obj = obj.item()
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise ValueError(f"Non-finite float {obj!r} prohibited under strict RFC-8259")
        return obj
    if isinstance(obj, (str, int, bool)) or obj is None:
        return obj
    return str(obj)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_strict_json(path: Path, payload: Any) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_rfc8259(payload)
    text = json.dumps(clean, indent=2, sort_keys=False, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")
    return sha256_file(path)


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def collect_environment_witness() -> dict[str, Any]:
    pkgs = {}
    for mod in [
        "enter_genomics", "enter_core", "enter_coloc", "enter_cell",
        "numpy", "scipy", "pandas", "statsmodels", "sklearn", "networkx", "matplotlib", "openpyxl",
    ]:
        try:
            m = __import__(mod)
            pkgs[mod] = getattr(m, "__version__", "installed")
        except Exception:
            pkgs[mod] = bot_miss("PACKAGE_NOT_INSTALLED")
    return {
        "programme": PROGRAMME,
        "suite": SUITE_ID,
        "revision": SUITE_REVISION,
        "version": SUITE_VERSION,
        "governance": GOVERNANCE,
        "bar_increment": BAR_INCREMENT,
        "timestamp_utc": utc_now_iso(),
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": pkgs,
    }


def make_110h_envelope(
    study_id: str,
    title: str,
    track: str,
    *,
    axis_a_score: int,
    axis_b_evidence_tier: str,
    scientific_verdict: str,
    execution_status: str,
    inference_unit: str,
    mechanistic_ceiling: str,
    summary: dict[str, Any],
    datasets_used: list[str] | None = None,
    outputs: list[str] | None = None,
    bot_miss_entries: list[dict[str, str]] | None = None,
    enter_genomics_methods: list[str] | None = None,
) -> dict[str, Any]:
    """Uniform ENTER-SIS 4.4 Two-Axis Decoupled Study Envelope for Suite 110H."""
    require(BAR_INCREMENT == 0, "BAR_INCREMENT must equal 0")
    require(0 <= axis_a_score <= 100, f"Axis A score out of range: {axis_a_score}")
    require(axis_b_evidence_tier in VALID_EVIDENCE_TIERS, f"Invalid Axis B tier: {axis_b_evidence_tier}")
    require(scientific_verdict in VALID_ADJUDICATION_STATES, f"Invalid verdict: {scientific_verdict}")
    for bm in (bot_miss_entries or []):
        mtype = bm.get("missing_type", "")
        require(mtype in MISSING_EVIDENCE_TAXONOMY, f"Invalid missing_evidence type: {mtype}")

    return {
        "study_id": study_id,
        "title": title,
        "track": track,
        "suite": SUITE_ID,
        "revision": SUITE_REVISION,
        "version": SUITE_VERSION,
        "governance": GOVERNANCE,
        "bar_increment": BAR_INCREMENT,
        "executed_utc": utc_now_iso(),
        "two_axis_grade": {
            "axis_a_execution_rigor_0_100": int(axis_a_score),
            "axis_b_scientific_evidence_tier": axis_b_evidence_tier,
            "scientific_verdict": scientific_verdict,
            "decoupled_label": f"A={axis_a_score}/100 | {axis_b_evidence_tier} / {scientific_verdict}",
        },
        "execution_status": execution_status,
        "inference_unit": inference_unit,
        "mechanistic_ceiling": mechanistic_ceiling,
        "datasets_used": datasets_used or [],
        "enter_genomics_methods": enter_genomics_methods or [],
        "outputs": outputs or [],
        "bot_miss_entries": bot_miss_entries or [],
        "summary": summary,
    }
