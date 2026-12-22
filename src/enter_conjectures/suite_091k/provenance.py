"""Provenance, strict RFC-8259 JSON serialization, SHA-256/SHA-512 hashing, and runtime invariants."""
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
    """Raised when an ENTER-SIS 4.4 runtime invariant fails (active under python -O)."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise InvariantViolation(message)


def bot_miss(reason: str) -> str:
    clean = reason.strip().upper().replace(" ", "_")
    return f"bot_MISS[{clean}]"


def is_bot_miss(value: Any) -> bool:
    return isinstance(value, str) and value.startswith("bot_MISS[") and value.endswith("]")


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
            raise ValueError(f"Non-finite float {obj!r} prohibited under strict RFC-8259 (allow_nan=False)")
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


def sha512_file(path: Path) -> str:
    h = hashlib.sha512()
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
        "enter_twas", "enter_magma", "enter_ldsc", "enter_mr",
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


def make_study_envelope(
    study_id: str,
    title: str,
    status: str,
    summary: dict[str, Any],
    claims: list[dict[str, Any]],
    bot_misses: list[dict[str, str]],
    provenance: dict[str, Any],
    outputs: list[str] | None = None,
) -> dict[str, Any]:
    require(BAR_INCREMENT == 0, "BAR_INCREMENT must equal 0")
    return {
        "programme": PROGRAMME,
        "suite": SUITE_ID,
        "version": SUITE_VERSION,
        "governance": GOVERNANCE,
        "bar_increment": BAR_INCREMENT,
        "study_id": study_id,
        "title": title,
        "status": status,
        "timestamp_utc": utc_now_iso(),
        "summary": summary,
        "claims": claims,
        "bot_misses": bot_misses,
        "provenance": provenance,
        "outputs": outputs or [],
    }
