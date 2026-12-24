"""Dataset and cryptographic SHA-256 manifest helpers (ENTER-SHA256-MANIFEST/2.0)."""
from __future__ import annotations
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List
from .stats_core import RES_ROOT, SUITE_ROOT, write_strict_json

def load_dataset_manifest() -> Dict[str, Any]:
    return json.loads((RES_ROOT / "manifests/CONN07A_DATASET_MANIFEST.json").read_text(encoding="utf-8"))

def compute_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def build_suite_sha256_manifest(root: Path = SUITE_ROOT) -> Dict[str, Any]:
    entries: List[Dict[str, Any]] = []
    out_manifest = RES_DIR_REL = Path("results/CONN07A/SHA256_MANIFEST_CONN07A.json")
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        if "__pycache__" in rel.parts or ".pytest_cache" in rel.parts or rel == out_manifest:
            continue
        digest = compute_sha256(p)
        size = p.stat().st_size
        entries.append({
            "path": str(rel),
            "relpath": str(rel),
            "sha256": digest,
            "bytes": size,
            "size_bytes": size,
        })
    payload = {
        "schema": "ENTER-SHA256-MANIFEST/2.0",
        "programme": "EC-2026",
        "suite": "CONN07A",
        "revision": "CONN07A-R1",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "bar_increment": 0,
        "file_count": len(entries),
        "files": entries,
        "artifacts": entries,
    }
    write_strict_json(root / out_manifest, payload)
    return payload
