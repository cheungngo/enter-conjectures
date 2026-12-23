"""Dual-schema ENTER-SHA256-MANIFEST/2.0 generator and verifier."""

from __future__ import annotations

import datetime as dt
import hashlib
from pathlib import Path
from typing import Any

from .io import dump_json_strict, load_json_strict


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_sha256_manifest(base_dir: Path, files: list[Path], out_path: Path) -> dict[str, Any]:
    base = Path(base_dir).resolve()
    entries: list[dict[str, Any]] = []
    by_path: dict[str, str] = {}
    for fp in sorted(set(Path(f).resolve() for f in files)):
        if not fp.is_file():
            continue
        rel = fp.relative_to(base).as_posix()
        digest = sha256_file(fp)
        entries.append({"path": rel, "sha256": digest, "bytes": fp.stat().st_size})
        by_path[rel] = digest
    manifest = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "file_count": len(entries),
        "files": entries,
        "checksums": by_path,
    }
    dump_json_strict(out_path, manifest)
    return manifest


def verify_sha256_manifest(base_dir: Path, manifest_path: Path) -> dict[str, Any]:
    base = Path(base_dir).resolve()
    m = load_json_strict(manifest_path)
    checked = 0
    mismatches: list[dict[str, str]] = []
    missing: list[str] = []
    for entry in m.get("files", []):
        rel = entry["path"]
        fp = base / rel
        if not fp.is_file():
            missing.append(rel)
            continue
        actual = sha256_file(fp)
        if actual != entry["sha256"]:
            mismatches.append({"path": rel, "expected": entry["sha256"], "actual": actual})
        checked += 1
    return {
        "verified": len(missing) == 0 and len(mismatches) == 0,
        "checked": checked,
        "missing": missing,
        "mismatches": mismatches,
    }
