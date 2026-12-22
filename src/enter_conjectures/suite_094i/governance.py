"""ENTER-SIS 4.4 governance, strict RFC 8259 JSON, SHA-256 manifests, and Google Drive path resolution."""
from __future__ import annotations

import hashlib
import json
import math
import os
import pathlib
import urllib.request
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

GOVERNANCE_INVARIANTS = {
    "specification": "ENTER-SIS-4.4",
    "PUBLIC_DATA_ONLY": True,
    "ANONYMOUS_DOWNLOAD_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "PRIVATE_INPUTS": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
}

BOT_MISS_CODES = {
    "HTTP_RESOURCE_UNAVAILABLE",
    "HTML_ERROR_DOCUMENT",
    "PUBLIC_FILE_NOT_IDENTIFIED",
    "REGISTRATION_REQUIRED",
    "CONTROLLED_ACCESS_REQUIRED",
    "PHENOTYPE_NOT_PUBLIC",
    "DONOR_IDENTIFIER_UNAVAILABLE",
    "PAIRED_TIMEPOINT_UNRESOLVED",
    "COHORT_OVERLAP_UNRESOLVED",
    "ASSAY_PLATFORM_INCOMPATIBLE",
    "INSUFFICIENT_CELL_REFERENCE_COVERAGE",
    "GENOME_BUILD_UNRESOLVED",
    "INSUFFICIENT_REGIONAL_QTL_COVERAGE",
    "ANCESTRY_SPECIFIC_GWAS_UNAVAILABLE",
    "LD_REFERENCE_MISMATCH",
    "INSUFFICIENT_INDEPENDENT_DONORS",
    "DESIGN_MATRIX_RANK_DEFICIENT",
    "CLINICAL_OUTCOME_UNAVAILABLE",
    "EXTERNAL_VALIDATION_UNAVAILABLE",
    "PRIMARY_SUSPECT_ROLE_UNAVAILABLE",
    "STAGE2_HEAVY_ARCHIVE_DEFERRED",
    "ZERO_DENOMINATOR",
}


def bot_miss(code: str) -> str:
    if code not in BOT_MISS_CODES:
        raise ValueError(f"Unregistered bot_MISS sentinel code: {code}")
    return f"bot_MISS[{code}]"


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sanitize_rfc8259(obj: Any) -> Any:
    """Convert NaN/Inf and numpy scalars into strict RFC 8259 JSON-compliant types (never zero-imputing NaN)."""
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    if hasattr(obj, "item") and callable(obj.item):
        obj = obj.item()
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return obj
    return obj


def write_strict_json(path: str | pathlib.Path, payload: Any) -> pathlib.Path:
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_rfc8259(payload)
    text = json.dumps(clean, indent=2, sort_keys=False, allow_nan=False)
    p.write_text(text + "\n", encoding="utf-8")
    return p


def sha256_file(path: str | pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 16), b""):
            h.update(blk)
    return h.hexdigest()


def build_sha256_manifest(root_dir: str | pathlib.Path, manifest_path: str | pathlib.Path) -> Dict[str, Any]:
    root = pathlib.Path(root_dir).resolve()
    mpath = pathlib.Path(manifest_path).resolve()
    entries: List[Dict[str, Any]] = []
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.resolve() != mpath:
            rel = p.relative_to(root).as_posix()
            entries.append({
                "path": rel,
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            })
    payload = {
        "programme": "094I",
        "specification": "ENTER-SIS-4.4",
        "generated_utc": utc_now_iso(),
        "file_count": len(entries),
        "files": entries,
    }
    write_strict_json(mpath, payload)
    return payload


def load_gmt(path: str | pathlib.Path) -> Dict[str, List[str]]:
    modules: Dict[str, List[str]] = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 3:
                modules[parts[0]] = [g.strip().upper() for g in parts[2:] if g.strip()]
    return modules


def resolve_094i_paths(
    cache_dir: Optional[str] = None,
    out_dir: Optional[str] = None,
    drive_root: Optional[str] = None,
) -> Tuple[pathlib.Path, pathlib.Path, Dict[str, Any]]:
    """Resolve local or Google Drive cache/output paths cleanly for both Colab and VM runs."""
    drive_mount = os.environ.get("COLAB_DRIVE_MOUNT", "")
    in_colab = "COLAB_RELEASE_TAG" in os.environ or (bool(drive_mount) and os.path.exists(drive_mount))
    drive_mounted = False
    if drive_root and os.path.exists(drive_root):
        drive_mounted = True
    elif in_colab and os.environ.get("EC2026_094I_DRIVE_DIR"):
        drive_root = os.environ.get("EC2026_094I_DRIVE_DIR", str(pathlib.Path.cwd() / "results" / "094I"))
        drive_mounted = True

    if cache_dir:
        cdir = pathlib.Path(cache_dir)
    elif drive_mounted and drive_root:
        cdir = pathlib.Path(drive_root) / "cache_public"
    else:
        cdir = pathlib.Path(os.environ.get("EC2026_094I_CACHE_DIR", str(pathlib.Path.cwd() / "results" / "094I" / "cache")))

    if out_dir:
        odir = pathlib.Path(out_dir)
    elif drive_mounted and drive_root:
        odir = pathlib.Path(drive_root) / "results_v2"
    else:
        odir = pathlib.Path("results")

    cdir.mkdir(parents=True, exist_ok=True)
    odir.mkdir(parents=True, exist_ok=True)
    meta = {
        "in_colab": in_colab,
        "drive_mounted": drive_mounted,
        "drive_root": str(drive_root) if drive_root else None,
        "cache_dir": str(cdir.resolve()),
        "out_dir": str(odir.resolve()),
    }
    return cdir, odir, meta


def http_get_json(url: str, timeout: int = 20, post_data: Optional[Dict[str, Any]] = None) -> Any:
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    data = None
    if post_data is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(post_data, allow_nan=False).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", errors="replace"))


def http_head_check(url: str, timeout: int = 10) -> Dict[str, Any]:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return {
                "http_status": int(resp.status),
                "content_length": int(cl) if cl and cl.isdigit() else None,
                "content_type": resp.headers.get("Content-Type", ""),
                "ok": 200 <= int(resp.status) < 400,
                "error": None,
            }
    except Exception as e:
        return {
            "http_status": None,
            "content_length": None,
            "content_type": "",
            "ok": False,
            "error": str(e)[:120],
        }


def download_cached(url: str, dest: pathlib.Path, timeout: int = 60) -> pathlib.Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as f:
        while True:
            chunk = r.read(1 << 16)
            if not chunk:
                break
            f.write(chunk)
    tmp.replace(dest)
    return dest
