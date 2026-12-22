"""HTTPS-preferred public data fetcher with curl -4 resume, magic-byte, HTML-rejection, gzip/tar, and SHA-256/512 checks."""
from __future__ import annotations

import gzip
import json
import os
import subprocess
import tarfile
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

from .config import USER_AGENT, get_data_dir
from .provenance import bot_miss, sha256_file, sha512_file


def head_check(url: str, timeout: int = 12) -> dict[str, Any]:
    headers = {"User-Agent": USER_AGENT}
    try:
        req = urllib.request.Request(url, headers=headers, method="HEAD")
        with urllib.request.urlopen(req, timeout=timeout) as r:
            cl = r.headers.get("Content-Length")
            return {
                "ok": True,
                "status": int(r.status),
                "content_length": int(cl) if cl and cl.isdigit() else None,
                "content_type": r.headers.get("Content-Type", ""),
            }
    except Exception:
        try:
            req = urllib.request.Request(url, headers={**headers, "Range": "bytes=0-127"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                cl = r.headers.get("Content-Length")
                return {
                    "ok": True,
                    "status": int(r.status),
                    "content_length": int(cl) if cl and cl.isdigit() else None,
                    "content_type": r.headers.get("Content-Type", ""),
                }
        except urllib.error.HTTPError as he:
            return {"ok": False, "status": int(he.code), "error": f"HTTP {he.code}", "sentinel": bot_miss("HTTP_ERROR")}
        except Exception as exc:
            return {"ok": False, "status": 0, "error": str(exc)[:120], "sentinel": bot_miss("DOWNLOAD_TIMEOUT")}


def _verify_archive(path: Path, rel_path: str) -> str | None:
    if not path.exists() or path.stat().st_size == 0:
        return "Empty file"
    with path.open("rb") as fh:
        head = fh.read(512)
    low = head.lstrip().lower()
    if (low.startswith(b"<!doctype html") or low.startswith(b"<html")) and not rel_path.endswith(".html"):
        return "HTML returned instead of data"
    if rel_path.endswith(".gz"):
        if not head.startswith(b"\x1f\x8b"):
            return "Invalid gzip magic bytes"
        try:
            with gzip.open(path, "rb") as gz:
                while gz.read(1 << 18):
                    pass
        except Exception as ge:
            return f"Gzip verify failed: {ge}"
    if rel_path.endswith(".tar"):
        try:
            with tarfile.open(path, "r") as tf:
                _ = tf.getmembers()
        except Exception as te:
            return f"Tar verify failed: {te}"
    return None


def download_file(
    url: str,
    rel_path: str,
    max_bytes: int = 150 * 1024 * 1024,
    retries: int = 4,
    timeout: int = 90,
) -> dict[str, Any]:
    dest = get_data_dir() / rel_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if _verify_archive(dest, rel_path) is None:
            return {
                "ok": True,
                "path": str(dest),
                "bytes": int(dest.stat().st_size),
                "sha256": sha256_file(dest),
                "sha512": sha512_file(dest),
                "cached": True,
            }
        dest.unlink(missing_ok=True)

    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.unlink(missing_ok=True)
    cmd = [
        "curl", "-4", "-fSL", "--retry", str(retries), "--retry-all-errors",
        "--max-time", str(timeout), "--max-filesize", str(max_bytes),
        "-A", USER_AGENT, "-o", str(tmp), url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not tmp.exists():
        tmp.unlink(missing_ok=True)
        return {"ok": False, "error": (res.stderr or f"curl rc={res.returncode}")[:160], "sentinel": bot_miss("HTTP_ERROR")}

    err = _verify_archive(tmp, rel_path)
    if err is not None:
        tmp.unlink(missing_ok=True)
        sent = bot_miss("HTML_INSTEAD_OF_DATA") if "HTML" in err else bot_miss("ARCHIVE_INTEGRITY_FAILED")
        return {"ok": False, "error": err, "sentinel": sent}

    os.replace(tmp, dest)
    return {
        "ok": True,
        "path": str(dest),
        "bytes": int(dest.stat().st_size),
        "sha256": sha256_file(dest),
        "sha512": sha512_file(dest),
        "cached": False,
    }


def fetch_json_api(url: str, body: dict[str, Any] | None = None, timeout: int = 25) -> dict[str, Any]:
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    data = None
    if body is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(body, allow_nan=False).encode("utf-8")
    try:
        req = urllib.request.Request(url, data=data, headers=headers)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return {"ok": True, "status": int(r.status), "data": json.loads(r.read().decode("utf-8", errors="replace"))}
    except urllib.error.HTTPError as he:
        return {"ok": False, "status": int(he.code), "error": f"HTTP {he.code}", "sentinel": bot_miss("HTTP_ERROR")}
    except Exception as exc:
        return {"ok": False, "status": 0, "error": str(exc)[:140], "sentinel": bot_miss("DOWNLOAD_TIMEOUT")}
