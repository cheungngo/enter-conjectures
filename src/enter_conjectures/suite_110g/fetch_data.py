"""Hardened public-data downloader and integrity verifier for Suite 110G-R1."""
from __future__ import annotations

import gzip
import json
import subprocess
import tarfile
import urllib.request
import zipfile
from pathlib import Path
from typing import Any

from .governance import get_data_dir, sha256_file

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def _verify_archive(path: Path) -> tuple[bool, str]:
    name = path.name.lower()
    if path.stat().st_size == 0:
        return False, "empty_file"
    with path.open("rb") as fh:
        head = fh.read(512)
    if head.lstrip().startswith((b"<!DOCTYPE html", b"<html", b"<HTML")):
        return False, "html_error_page"
    if name.endswith(".tar.gz") or name.endswith(".tgz"):
        try:
            with tarfile.open(path, "r:gz") as tf:
                _ = tf.getmembers()
            return True, "tar_gz_ok"
        except Exception as exc:
            return False, f"tar_gz_corrupt:{exc}"
    if name.endswith(".gz"):
        try:
            with gzip.open(path, "rb") as gz:
                while gz.read(1 << 20):
                    pass
            return True, "gzip_ok"
        except Exception as exc:
            return False, f"gzip_corrupt:{exc}"
    if name.endswith(".tar"):
        try:
            with tarfile.open(path, "r:") as tf:
                _ = tf.getmembers()
            return True, "tar_ok"
        except Exception as exc:
            return False, f"tar_corrupt:{exc}"
    if name.endswith(".zip"):
        try:
            with zipfile.ZipFile(path, "r") as zf:
                bad = zf.testzip()
                if bad is not None:
                    return False, f"zip_corrupt:{bad}"
            return True, "zip_ok"
        except Exception as exc:
            return False, f"zip_corrupt:{exc}"
    return True, "plain_ok"


def download_file(url: str, rel_path: str, timeout: int = 120) -> dict[str, Any]:
    dst = get_data_dir() / rel_path
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 0:
        ok, msg = _verify_archive(dst)
        if ok:
            return {
                "ok": True,
                "url": url,
                "path": dst,
                "bytes": dst.stat().st_size,
                "sha256": sha256_file(dst),
                "state": "FORMAT_VALIDATED",
                "note": f"cached:{msg}",
            }
        dst.unlink(missing_ok=True)

    tmp = dst.with_suffix(dst.suffix + ".part")
    tmp.unlink(missing_ok=True)
    cmd = [
        "curl", "-4", "-fSL", "--retry", "3", "--retry-delay", "2",
        "--max-time", str(timeout), "-A", USER_AGENT, "-o", str(tmp), url,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not tmp.exists():
        tmp.unlink(missing_ok=True)
        return {
            "ok": False,
            "url": url,
            "path": dst,
            "bytes": 0,
            "sha256": None,
            "state": "DISCOVERED",
            "note": f"curl_failed:{proc.returncode}:{proc.stderr[-180:].strip()}",
        }
    ok, msg = _verify_archive(tmp)
    if not ok:
        tmp.unlink(missing_ok=True)
        return {
            "ok": False,
            "url": url,
            "path": dst,
            "bytes": 0,
            "sha256": None,
            "state": "DOWNLOAD_COMPLETED",
            "note": f"verify_failed:{msg}",
        }
    tmp.replace(dst)
    return {
        "ok": True,
        "url": url,
        "path": dst,
        "bytes": dst.stat().st_size,
        "sha256": sha256_file(dst),
        "state": "FORMAT_VALIDATED",
        "note": msg,
    }


def head_check(url: str, timeout: int = 25) -> dict[str, Any]:
    cmd = ["curl", "-4", "-sIL", "--max-time", str(timeout), "-A", USER_AGENT, url]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    ok = proc.returncode == 0 and any(code in proc.stdout for code in (" 200 ", " 302 ", " 226 ", "Content-Length:"))
    cl = None
    for line in proc.stdout.splitlines():
        if line.lower().startswith("content-length:"):
            try:
                cl = int(line.split(":", 1)[1].strip())
            except ValueError:
                pass
    return {
        "ok": ok,
        "url": url,
        "content_length": cl,
        "state": "PUBLIC_DIRECTORY_CONFIRMED" if ok else "DISCOVERED",
    }


def fetch_json_api(url: str, payload: dict[str, Any] | None = None, timeout: int = 45) -> tuple[bool, Any]:
    try:
        headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
        data = None
        if payload is not None:
            data = json.dumps(payload).encode("utf-8")
            headers["Content-Type"] = "application/json"
        req = urllib.request.Request(url, data=data, headers=headers)
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return True, json.loads(resp.read().decode("utf-8"))
    except Exception as exc:
        return False, str(exc)
