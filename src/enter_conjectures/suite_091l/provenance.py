"""Suite 091L v1.0 provenance, strict RFC-8259 JSON, SHA-256, and 5-dimension status envelopes."""
from __future__ import annotations

import hashlib
import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .config import BAR_INCREMENT, GOVERNANCE, PROGRAMME, SUITE_ID, SUITE_VERSION


class InvariantViolation(RuntimeError):
    """Active even under python -O."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise InvariantViolation(message)


def bot_miss(reason: str) -> str:
    clean = reason.strip().upper().replace(" ", "_")
    return f"bot_MISS[{clean}]"


def is_bot_miss(val: Any) -> bool:
    return isinstance(val, str) and val.startswith("bot_MISS[") and val.endswith("]")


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
        "enter_twas", "enter_magma", "enter_ldsc",
        "numpy", "scipy", "pandas", "statsmodels", "sklearn", "networkx", "matplotlib",
    ]:
        try:
            m = __import__(mod)
            pkgs[mod] = getattr(m, "__version__", "installed")
        except Exception:
            pkgs[mod] = bot_miss("PACKAGE_NOT_INSTALLED")
    return {
        "programme": PROGRAMME,
        "suite": SUITE_ID,
        "version": SUITE_VERSION,
        "governance": GOVERNANCE,
        "bar_increment": BAR_INCREMENT,
        "timestamp_utc": utc_now_iso(),
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": pkgs,
    }


def make_091l_envelope(
    study_id: str,
    title: str,
    pillar: str,
    *,
    execution_status: str,
    data_availability_status: str,
    statistical_test_status: str,
    hypothesis_classification: dict[str, str],
    replication_status: str,
    summary: dict[str, Any],
    inputs: list[dict[str, Any]] | None = None,
    outputs: list[str] | None = None,
    bot_miss_entries: list[dict[str, str]] | None = None,
    enter_genomics_methods: list[str] | None = None,
    mechanistic_ceiling: str = "",
) -> dict[str, Any]:
    """Uniform 5-dimension ENTER-SIS 4.4 study envelope for Suite 091L."""
    require(BAR_INCREMENT == 0, "BAR_INCREMENT must equal 0")
    return {
        "study_id": study_id,
        "title": title,
        "pillar": pillar,
        "suite": SUITE_ID,
        "version": SUITE_VERSION,
        "governance": GOVERNANCE,
        "bar_increment": BAR_INCREMENT,
        "executed_utc": utc_now_iso(),
        "status_dimensions": {
            "EXECUTION_STATUS": execution_status,
            "DATA_AVAILABILITY_STATUS": data_availability_status,
            "STATISTICAL_TEST_STATUS": statistical_test_status,
            "HYPOTHESIS_CLASSIFICATION": hypothesis_classification,
            "REPLICATION_STATUS": replication_status,
        },
        "enter_genomics_methods": enter_genomics_methods or [],
        "mechanistic_ceiling": mechanistic_ceiling,
        "inputs": inputs or [],
        "outputs": outputs or [],
        "bot_miss_entries": bot_miss_entries or [],
        "summary": summary,
    }
