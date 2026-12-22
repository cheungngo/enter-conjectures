"""Suite 011C v2.0 — Strict RFC-8259 JSON, SHA-256 Provenance, HTTP Fetch & Witness Engine."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import requests

from .config import GOVERNANCE_FLAGS, GOVERNANCE_SPEC, SUITE_ID, SUITE_VERSION, UA_STRING, WITNESS_SCHEMA


def sanitize_json(obj: Any) -> Any:
    """Recursively replace NaN/Inf with None so json.dumps(allow_nan=False) always succeeds."""
    if obj is None or isinstance(obj, (bool, str, int)):
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, np.ndarray):
        return [sanitize_json(x) for x in obj.tolist()]
    return str(obj)


def write_strict_json(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    text = json.dumps(clean, indent=2, sort_keys=False, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            b = f.read(chunk_size)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def make_witness(
    study_id: str,
    title: str,
    status: str,
    metrics: dict[str, Any],
    datasets_used: list[str],
    enter_genomics_algos: list[str],
    bot_misses: list[dict[str, Any]] | None = None,
    outputs: list[str] | None = None,
) -> dict[str, Any]:
    return {
        "schema": WITNESS_SCHEMA,
        "suite": SUITE_ID,
        "version": SUITE_VERSION,
        "governance": GOVERNANCE_SPEC,
        "study_id": study_id,
        "title": title,
        "status": status,
        "executed_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "python_version": sys.version.split()[0],
        "governance_flags": GOVERNANCE_FLAGS,
        "datasets_used": datasets_used,
        "enter_genomics_algorithms": enter_genomics_algos,
        "metrics": sanitize_json(metrics),
        "bot_misses": bot_misses or [],
        "outputs": outputs or [],
    }


def fetch_url(
    url: str,
    dest: Path,
    timeout: int = 120,
    use_curl_ipv4: bool = False,
    force: bool = False,
) -> dict[str, Any]:
    """Download a public URL with HTTP validation, HTML-error detection, and SHA-256."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return {
            "url": url,
            "resolved_url": url,
            "local_path": str(dest),
            "status": "CACHED_OK",
            "http_code": 200,
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "timestamp_utc": ts,
            "bot_miss": None,
        }
    if use_curl_ipv4:
        cmd = [
            "curl", "-4", "-fSL", "--retry", "3", "--retry-delay", "2",
            "-A", UA_STRING, "--max-time", str(timeout), "-o", str(dest), url,
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0 or not dest.exists() or dest.stat().st_size == 0:
            if dest.exists():
                dest.unlink(missing_ok=True)
            return {
                "url": url, "resolved_url": url, "local_path": str(dest),
                "status": "FAILED", "http_code": None, "bytes": 0, "sha256": None,
                "timestamp_utc": ts,
                "bot_miss": f"bot_MISS[HTTP_ERROR:{res.returncode}]",
            }
        # Check HTML error masquerading as binary
        head = dest.read_bytes()[:256].lstrip()
        if (dest.suffix in {".gz", ".zip", ".xls", ".xlsx", ".tsv", ".txt"}) and head.startswith((b"<!DOCTYPE", b"<html", b"<HTML")):
            dest.unlink(missing_ok=True)
            return {
                "url": url, "resolved_url": url, "local_path": str(dest),
                "status": "FAILED", "http_code": 200, "bytes": 0, "sha256": None,
                "timestamp_utc": ts, "bot_miss": "bot_MISS[HTML_ERROR_DOCUMENT]",
            }
        return {
            "url": url, "resolved_url": url, "local_path": str(dest),
            "status": "DOWNLOADED_OK", "http_code": 200,
            "bytes": dest.stat().st_size, "sha256": sha256_file(dest),
            "timestamp_utc": ts, "bot_miss": None,
        }

    try:
        r = requests.get(url, headers={"User-Agent": UA_STRING}, stream=True, timeout=timeout, allow_redirects=True)
        code = r.status_code
        resolved = r.url
        ctype = r.headers.get("Content-Type", "")
        if code != 200:
            return {
                "url": url, "resolved_url": resolved, "local_path": str(dest),
                "status": "FAILED", "http_code": code, "content_type": ctype,
                "bytes": 0, "sha256": None, "timestamp_utc": ts,
                "bot_miss": f"bot_MISS[HTTP_ERROR:{code}]",
            }
        with dest.open("wb") as f:
            for chunk in r.iter_content(chunk_size=1 << 18):
                if chunk:
                    f.write(chunk)
        head = dest.read_bytes()[:256].lstrip()
        if (dest.suffix in {".gz", ".zip", ".xls", ".xlsx"}) and head.startswith((b"<!DOCTYPE", b"<html", b"<HTML")):
            dest.unlink(missing_ok=True)
            return {
                "url": url, "resolved_url": resolved, "local_path": str(dest),
                "status": "FAILED", "http_code": code, "content_type": ctype,
                "bytes": 0, "sha256": None, "timestamp_utc": ts,
                "bot_miss": "bot_MISS[HTML_ERROR_DOCUMENT]",
            }
        return {
            "url": url, "resolved_url": resolved, "local_path": str(dest),
            "status": "DOWNLOADED_OK", "http_code": code, "content_type": ctype,
            "bytes": dest.stat().st_size, "sha256": sha256_file(dest),
            "timestamp_utc": ts, "bot_miss": None,
        }
    except requests.Timeout:
        return {
            "url": url, "resolved_url": url, "local_path": str(dest),
            "status": "FAILED", "http_code": None, "bytes": 0, "sha256": None,
            "timestamp_utc": ts, "bot_miss": "bot_MISS[TIMEOUT]",
        }
    except Exception as exc:
        return {
            "url": url, "resolved_url": url, "local_path": str(dest),
            "status": "FAILED", "http_code": None, "bytes": 0, "sha256": None,
            "timestamp_utc": ts, "bot_miss": f"bot_MISS[HTTP_ERROR:{type(exc).__name__}]",
        }
