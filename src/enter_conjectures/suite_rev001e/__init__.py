"""Hardened verification wrapper for Programme REV001E-R1 (25 live computational studies across 7 tracks)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict

SUITE_ID = "REV001E"
SUITE_REVISION = "REV001E-R1"
SUITE_VERSION = "1.0.0"
EXPECTED_STUDIES = [
    "REV001Ev0", "REV001EvA", "REV001EvB", "REV001EvC",
    "REV001EvD", "REV001EvE", "REV001EvF", "REV001EvG",
    "REV001EvH", "REV001EvI", "REV001EvJ",
    "REV001EvK", "REV001EvL", "REV001EvM", "REV001EvN",
    "REV001EvO", "REV001EvP", "REV001EvQ",
    "REV001EvR", "REV001EvS", "REV001EvT", "REV001EvU",
    "REV001EvV", "REV001EvW", "REV001EvX",
]


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def verify_artifacts(repo_root: Path | None = None) -> Dict[str, Any]:
    root = Path(repo_root) if repo_root else Path(__file__).resolve().parents[3]
    res_dir = root / "results" / "REV001E"
    manifest_path = res_dir / "SHA256_MANIFEST_REV001E.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing manifest: {manifest_path}")

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"), parse_constant=_reject_constant)
    if manifest.get("schema") != "ENTER-SHA256-MANIFEST/2.0":
        raise ValueError(f"Unexpected manifest schema: {manifest.get('schema')}")

    sha_map = manifest["sha256_by_path"]
    for rel, expected in sha_map.items():
        fp = res_dir / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed artifact: {fp}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"SHA-256 mismatch for {rel}: expected {expected}, got {actual}")

    for sid in EXPECTED_STUDIES:
        sp = res_dir / "studies" / f"{sid}_results.json"
        if not sp.is_file():
            raise FileNotFoundError(f"Missing study JSON: {sp}")
        data = json.loads(sp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        if data.get("study_id") != sid:
            raise ValueError(f"study_id mismatch in {sp}: {data.get('study_id')} != {sid}")

    return {
        "suite_id": SUITE_ID,
        "revision": SUITE_REVISION,
        "version": SUITE_VERSION,
        "n_studies": len(EXPECTED_STUDIES),
        "n_manifest_entries": len(sha_map),
        "schema": manifest["schema"],
        "status": "VERIFIED",
    }
