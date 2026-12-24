"""Programme EC-2026 Wave-3 Capstone Suite CONN06C-R1 (Unified 161-Study Master Release v1.0.0)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

__version__ = "1.0.0"
__suite__ = "CONN06C"

EXPECTED_STUDIES = (
    "CONN06Cv0",
    "CONN06CvA",
    "CONN06CvB",
    "CONN06CvC",
    "CONN06CvD",
    "CONN06CvE",
    "CONN06CvF",
    "CONN06CvG",
    "CONN06CvH",
)


def verify_artifacts(repo_root: Path | None = None) -> dict[str, Any]:
    """Verify all 9 strict RFC-8259 study JSONs and dual-schema SHA-256 manifest entries."""
    root = Path(repo_root).resolve() if repo_root else Path(__file__).resolve().parents[3]
    res_dir = root / "results" / "CONN06C"

    def _reject(val: str) -> None:
        raise ValueError(f"Non-RFC8259 constant: {val}")

    for sid in EXPECTED_STUDIES:
        sp = res_dir / "studies" / f"{sid}.json"
        if not sp.is_file():
            raise FileNotFoundError(f"Missing study JSON: {sp}")
        d = json.loads(sp.read_text(encoding="utf-8"), parse_constant=_reject)
        if d.get("study_id") != sid:
            raise RuntimeError(f"study_id mismatch in {sp}: {d.get('study_id')}")

    m1 = json.loads((res_dir / "SHA256_MANIFEST_CONN06C.json").read_text(encoding="utf-8"), parse_constant=_reject)
    m2 = json.loads((res_dir / "sha256_manifest.json").read_text(encoding="utf-8"), parse_constant=_reject)
    if m1 != m2:
        raise RuntimeError("SHA256_MANIFEST_CONN06C.json and sha256_manifest.json differ")
    by_path = m1.get("sha256_by_path", {})
    for rel, expected in by_path.items():
        fp = res_dir / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed artifact: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA-256 mismatch for {rel}")

    return {
        "suite": __suite__,
        "version": __version__,
        "studies_verified": len(EXPECTED_STUDIES),
        "manifest_files_verified": len(by_path),
        "schema": m1.get("schema"),
    }
