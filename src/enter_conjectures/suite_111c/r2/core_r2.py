"""Portable core helpers, strict RFC-8259 JSON, and enter-genomics / CGR-v2 bindings for 111C-R2."""
from __future__ import annotations
import json, math, os
from pathlib import Path

SUITE_ID = "111C-R2"
GOVERNANCE = {
    "standard": "ENTER-SIS 4.4 + ENTER-KIS 1.1",
    "PUBLIC_DATA_ONLY": True,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "STRICT_RFC8259_JSON": True,
    "BAR_INCREMENT": 0,
    "primary_inference_unit": "donor",
}

def get_results_dir() -> Path:
    env_dir = os.environ.get("111C_R2_RESULTS_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parents[2] / "results" / "111C_R2"

def sanitize_rfc8259(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
        return None
    return obj

def dump_strict_json(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(sanitize_rfc8259(payload), indent=2, allow_nan=False) + "\n", encoding="utf-8")
