"""Rate-limited public data downloader with SHA-256 input manifest and HTML-masquerade checks."""

from __future__ import annotations

import gzip
import json
import os
import shutil
import re
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

from enter_conjectures.suite_110d.governance import sha256_file, utc_now_iso

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

WORK_DIR = Path(
    os.environ.get(
        "EC2026_110D_WORK_DIR",
        str(Path(__file__).resolve().parents[3] / "results" / "110D"),
    )
)
CACHE_DIR = Path(os.environ.get("EC2026_110D_CACHE_DIR", str(WORK_DIR.parent.parent / "data_cache")))
DRIVE_CACHE_DIR = Path(os.environ["EC2026_110D_DRIVE_CACHE_DIR"]) if os.environ.get("EC2026_110D_DRIVE_CACHE_DIR") else None
RESULTS_DIR = Path(os.environ.get("EC2026_110D_RESULTS_DIR", str(WORK_DIR)))
def ensure_dirs() -> None:
    """Create cache and results directories lazily on first I/O."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

_INPUT_MANIFEST: dict[str, dict[str, Any]] = {}


def _load_manifest_if_exists() -> None:
    mpath = RESULTS_DIR / "manifests" / "SHA256_INPUT_MANIFEST_110D.json"
    if mpath.exists() and not _INPUT_MANIFEST:
        try:
            data = json.loads(mpath.read_text(encoding="utf-8"))
            if isinstance(data, dict) and "files" in data:
                for rec in data["files"]:
                    _INPUT_MANIFEST[rec["filename"]] = rec
        except Exception:
            pass


def record_input_file(
    filename: str,
    local_path: Path,
    url: str,
    accession: str = "",
    status: str = "PUBLIC_READY",
) -> dict[str, Any]:
    ensure_dirs()
    _load_manifest_if_exists()
    rec = {
        "filename": filename,
        "accession": accession,
        "url": url,
        "size_bytes": local_path.stat().st_size if local_path.exists() else 0,
        "sha256": sha256_file(local_path) if local_path.exists() else None,
        "download_date_utc": utc_now_iso(),
        "status": status,
    }
    _INPUT_MANIFEST[filename] = rec
    return rec


def get_input_manifest_records() -> list[dict[str, Any]]:
    _load_manifest_if_exists()
    return sorted(_INPUT_MANIFEST.values(), key=lambda r: r["filename"])


def http_get_bytes(
    url: str,
    timeout: int = 45,
    retries: int = 3,
    accept: str | None = None,
) -> tuple[int, bytes, dict[str, str]]:
    cmd = [
        "curl", "-4", "-sSL", "--retry", str(retries), "--retry-delay", "1",
        "--max-time", str(timeout),
        "-A", USER_AGENT,
        "-w", "\n__HTTP_CODE__:%{http_code}",
    ]
    if accept:
        cmd.extend(["-H", f"Accept: {accept}"])
    cmd.append(url)
    res = subprocess.run(cmd, capture_output=True)
    raw = res.stdout
    marker = b"\n__HTTP_CODE__:"
    if marker in raw:
        body, code_b = raw.rsplit(marker, 1)
        try:
            code = int(code_b.strip())
        except ValueError:
            code = 0
        return code, body, {}
    return 0, b"", {}


def http_get_json(url: str, timeout: int = 45, retries: int = 3) -> tuple[int, Any]:
    status, data, _ = http_get_bytes(url, timeout=timeout, retries=retries, accept="application/json")
    if status != 200:
        return status, None
    return status, json.loads(data.decode("utf-8", errors="replace"))


def download_file(
    url: str,
    dest_name: str,
    accession: str = "",
    timeout: int = 180,
    retries: int = 3,
    max_bytes: int | None = None,
) -> tuple[Path | None, dict[str, Any]]:
    """Download public file to CACHE_DIR via curl with HTML-masquerade check and SHA-256 recording."""
    dest = CACHE_DIR / dest_name
    ensure_dirs()
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists() and DRIVE_CACHE_DIR is not None:
        mirror = DRIVE_CACHE_DIR / dest_name
        if mirror.exists() and mirror.stat().st_size > 0:
            shutil.copy2(mirror, dest)
    if dest.exists() and dest.stat().st_size > 0:
        rec = record_input_file(dest_name, dest, url, accession=accession, status="PUBLIC_READY")
        return dest, rec

    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "-fsSL", "--retry", str(retries), "--retry-delay", "2",
        "--max-time", str(timeout),
        "-A", USER_AGENT,
        "-o", str(tmp),
        url,
    ]
    if max_bytes is not None:
        cmd.extend(["--max-filesize", str(max_bytes)])
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not tmp.exists() or tmp.stat().st_size == 0:
        tmp.unlink(missing_ok=True)
        return None, {
            "filename": dest_name,
            "accession": accession,
            "url": url,
            "status": f"DOWNLOAD_FAILED_RC_{res.returncode}",
        }
    with open(tmp, "rb") as chk:
        head = chk.read(256)
    if dest_name.endswith((".gz", ".zip", ".tar", ".xlsx")) and (
        head.lstrip().startswith(b"<!DOCTYPE html") or head.lstrip().startswith(b"<html")
    ):
        tmp.unlink(missing_ok=True)
        return None, {
            "filename": dest_name,
            "accession": accession,
            "url": url,
            "status": "HTML_MASQUERADE_REJECTED",
        }
    tmp.replace(dest)
    if DRIVE_CACHE_DIR is not None:
        try:
            mirror = DRIVE_CACHE_DIR / dest_name
            mirror.parent.mkdir(parents=True, exist_ok=True)
            if not mirror.exists():
                shutil.copy2(dest, mirror)
        except Exception:
            pass
    rec = record_input_file(dest_name, dest, url, accession=accession, status="PUBLIC_READY")
    return dest, rec


def list_ftp_directory(url: str, timeout: int = 30) -> tuple[int, list[dict[str, Any]]]:
    """Parse an NCBI/EBI HTTPS directory index into filenames and approximate sizes."""
    status, data, _ = http_get_bytes(url, timeout=timeout, retries=3)
    if status != 200:
        return status, []
    html = data.decode("utf-8", errors="replace")
    entries: list[dict[str, Any]] = []
    # Match lines like: <a href="file.gz">file.gz</a>   2021-01-01 00:00   12M
    for line in html.splitlines():
        m = re.search(r'href="([^"]+)"[^>]*>([^<]+)</a>\s*(.*)', line)
        if not m:
            continue
        href = m.group(1)
        if href.startswith("?") or href.startswith("/") or href == "../":
            continue
        tail = re.sub(r"<[^>]+>", "", m.group(3)).strip()
        parts = tail.split()
        size_str = parts[-1] if parts else ""
        entries.append({"name": href, "size_hint": size_str, "url": urllib.parse.urljoin(url, href)})
    return status, entries


def parse_geo_series_matrix_header(gz_path: Path) -> dict[str, Any]:
    """Parse sample metadata lines (!Sample_...) from a GEO series_matrix.txt.gz without loading huge tables."""
    samples: list[str] = []
    titles: list[str] = []
    sources: list[str] = []
    platforms: list[str] = []
    characteristics: list[list[str]] = []
    series_title = ""
    series_type = ""
    table_begin = False
    n_rows = 0

    try:
        with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("!Series_title"):
                    series_title = line.split("\t", 1)[1].strip().strip('"')
                elif line.startswith("!Series_type"):
                    series_type = line.split("\t", 1)[1].strip().strip('"')
                elif line.startswith("!Sample_geo_accession"):
                    samples = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_source_name_ch1"):
                    sources = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_platform_id"):
                    platforms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    characteristics.append(
                        [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                    )
                elif line.startswith("!series_matrix_table_begin"):
                    table_begin = True
                elif line.startswith("!series_matrix_table_end"):
                    break
                elif table_begin:
                    n_rows += 1

    except EOFError:
        pass

    records: list[dict[str, Any]] = []
    for i, gsm in enumerate(samples):
        rec: dict[str, Any] = {
            "gsm": gsm,
            "title": titles[i] if i < len(titles) else "",
            "source": sources[i] if i < len(sources) else "",
            "platform": platforms[i] if i < len(platforms) else "",
            "characteristics": {},
        }
        for row in characteristics:
            if i < len(row) and row[i]:
                if ":" in row[i]:
                    k, v = row[i].split(":", 1)
                    k = k.strip().lower()
                    if k in rec["characteristics"]:
                        rec["characteristics"][k] = f"{rec['characteristics'][k]}; {v.strip()}"
                    else:
                        rec["characteristics"][k] = v.strip()
                else:
                    rec["characteristics"][f"field_{len(rec['characteristics'])}"] = row[i]
        records.append(rec)

    return {
        "series_title": series_title,
        "series_type": series_type,
        "n_samples": len(samples),
        "n_matrix_rows": max(0, n_rows - 1),
        "platforms": sorted(set(platforms)),
        "samples": records,
    }
