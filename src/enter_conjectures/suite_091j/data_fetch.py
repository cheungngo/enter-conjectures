"""Live public data fetcher with curl -4, HTML error rejection, and SHA-256 verification."""
from __future__ import annotations

import json
import re
import subprocess
import time
from pathlib import Path
from typing import Any

from .config import USER_AGENT, get_cache_dir
from .provenance import bot_miss, sha256_file


def _is_html_error(path: Path) -> bool:
    try:
        head = path.read_bytes()[:512].lower()
    except Exception:
        return True
    if path.suffix.lower() in {".html", ".htm"}:
        return False
    return (
        head.startswith(b"<!doctype html")
        or head.startswith(b"<html")
        or b"<title>404" in head
        or b"<title>503" in head
        or b"access denied" in head[:256]
    )


def fetch_url(
    url: str,
    dest_name: str,
    *,
    timeout: int = 60,
    max_mb: int = 120,
    retries: int = 2,
    force: bool = False,
) -> dict[str, Any]:
    """Download a public URL via curl -4 with required User-Agent, rejecting HTML error pages."""
    cache_dir = get_cache_dir()
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / dest_name
    dest.parent.mkdir(parents=True, exist_ok=True)

    if dest.exists() and dest.stat().st_size > 0 and not force:
        if not _is_html_error(dest):
            return {
                "ok": True,
                "url": url,
                "path": str(dest),
                "size_bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
                "cached": True,
            }

    max_bytes = max_mb * 1024 * 1024
    last_err = "UNKNOWN"
    for attempt in range(retries + 1):
        tmp = dest.with_suffix(dest.suffix + ".part")
        cmd = [
            "curl", "-4", "-fsSL",
            "--max-time", str(timeout),
            "--max-filesize", str(max_bytes),
            "-A", USER_AGENT,
            "-o", str(tmp),
            url,
        ]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 10)
            if proc.returncode == 0 and tmp.exists() and tmp.stat().st_size > 0:
                if _is_html_error(tmp):
                    tmp.unlink(missing_ok=True)
                    return {
                        "ok": False,
                        "url": url,
                        "sentinel": bot_miss("HTML_ERROR_DOCUMENT"),
                        "detail": "HTML error document returned instead of data file",
                    }
                tmp.replace(dest)
                return {
                    "ok": True,
                    "url": url,
                    "path": str(dest),
                    "size_bytes": dest.stat().st_size,
                    "sha256": sha256_file(dest),
                    "cached": False,
                }
            last_err = (proc.stderr or f"curl exit {proc.returncode}").strip()[:200]
            tmp.unlink(missing_ok=True)
        except subprocess.TimeoutExpired:
            last_err = "DOWNLOAD_TIMEOUT"
            tmp.unlink(missing_ok=True)
        except Exception as exc:
            last_err = str(exc)[:200]
            tmp.unlink(missing_ok=True)
        if attempt < retries:
            time.sleep(1.0 + attempt)

    sentinel = bot_miss("DOWNLOAD_TIMEOUT") if "TIMEOUT" in last_err.upper() else bot_miss("HTTP_ERROR")
    return {"ok": False, "url": url, "sentinel": sentinel, "detail": last_err}


def fetch_json(url: str, *, timeout: int = 30, retries: int = 2) -> dict[str, Any]:
    """Fetch JSON directly from a public REST API via curl -4."""
    last_err = "UNKNOWN"
    for attempt in range(retries + 1):
        cmd = [
            "curl", "-4", "-fsSL",
            "--max-time", str(timeout),
            "-A", USER_AGENT,
            url,
        ]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 10)
            if proc.returncode == 0 and proc.stdout.strip():
                data = json.loads(proc.stdout)
                return {"ok": True, "url": url, "data": data}
            last_err = (proc.stderr or f"curl exit {proc.returncode}").strip()[:200]
        except Exception as exc:
            last_err = str(exc)[:200]
        if attempt < retries:
            time.sleep(0.8 + attempt)
    return {"ok": False, "url": url, "sentinel": bot_miss("HTTP_ERROR"), "detail": last_err}


def head_probe(url: str, *, timeout: int = 15) -> dict[str, Any]:
    """Lightweight HTTP HEAD/range check without downloading multi-GB archives."""
    cmd = [
        "curl", "-4", "-sSLI",
        "--max-time", str(timeout),
        "-A", USER_AGENT,
        url,
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 5)
        lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
        status_codes = [ln for ln in lines if ln.upper().startswith("HTTP/")]
        final_status = status_codes[-1] if status_codes else ""
        cl = None
        for ln in lines:
            if ln.lower().startswith("content-length:"):
                try:
                    cl = int(ln.split(":", 1)[1].strip())
                except ValueError:
                    pass
        ok = any(code in final_status for code in (" 200", " 206", " 301", " 302"))
        return {
            "ok": ok,
            "url": url,
            "http_status": final_status or "NO_RESPONSE",
            "content_length": cl,
        }
    except Exception as exc:
        return {"ok": False, "url": url, "http_status": f"ERROR:{str(exc)[:80]}", "content_length": None}


def list_geo_suppl(gse: str, *, timeout: int = 20) -> dict[str, Any]:
    """List files in a GEO series supplementary FTP directory over HTTPS."""
    prefix = gse[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/"
    cmd = ["curl", "-4", "-fsSL", "--max-time", str(timeout), "-A", USER_AGENT, url]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 5)
        if proc.returncode != 0:
            return {"ok": False, "url": url, "files": [], "sentinel": bot_miss("HTTP_ERROR")}
        hrefs = re.findall(r'href="([^"]+)"', proc.stdout)
        files = [
            h for h in hrefs
            if not h.startswith("/") and not h.startswith("?") and h not in ("../", "Parent Directory")
        ]
        return {"ok": True, "url": url, "files": files}
    except Exception as exc:
        return {"ok": False, "url": url, "files": [], "sentinel": bot_miss("HTTP_ERROR"), "detail": str(exc)[:120]}
