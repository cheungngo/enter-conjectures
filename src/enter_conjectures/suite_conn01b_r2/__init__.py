"""Programme EC-2026 Suite CONN01B-R2 (Tri-Axis Polyamine-OXPHOS-ORAI1 v2.0.0)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

__version__ = "2.0.0"
__suite__ = "CONN01B_R2"
__parent_suite__ = "CONN01B"

EXPECTED_STUDIES = (
    "CONN01Bv0",
    "CONN01BvA",
    "CONN01BvB",
    "CONN01BvC",
    "CONN01BvD",
    "CONN01BvE",
    "CONN01BvF",
    "CONN01BvG",
    "CONN01BvH",
    "CONN01BvI",
    "CONN01BvJ",
    "CONN01BvK",
    "CONN01BvH_R2",
)


def verify_artifacts(repo_root: Path | None = None) -> dict[str, Any]:
    """Verify all 13 strict RFC-8259 study JSONs and 74 SHA-256 manifest entries."""
    root = Path(repo_root).resolve() if repo_root else Path(__file__).resolve().parents[3]
    res_dir = root / "results" / "CONN01B_R2"

    def _reject(val: str) -> None:
        raise ValueError(f"Non-RFC8259 constant: {val}")

    for sid in EXPECTED_STUDIES:
        sp = res_dir / "studies" / f"{sid}.json"
        if not sp.is_file():
            raise FileNotFoundError(f"Missing study JSON: {sp}")
        d = json.loads(sp.read_text(encoding="utf-8"), parse_constant=_reject)
        if d.get("study_id") != sid:
            raise RuntimeError(f"study_id mismatch in {sp}: {d.get('study_id')}")

    m1 = json.loads((res_dir / "SHA256_MANIFEST_CONN01B_R2.json").read_text(encoding="utf-8"), parse_constant=_reject)
    m2 = json.loads((res_dir / "sha256_manifest.json").read_text(encoding="utf-8"), parse_constant=_reject)
    if m1 != m2:
        raise RuntimeError("SHA256_MANIFEST_CONN01B_R2.json and sha256_manifest.json differ")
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
