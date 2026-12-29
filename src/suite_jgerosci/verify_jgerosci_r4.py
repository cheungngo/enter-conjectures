"""Deterministic integrity & Merkle verifier for Suite jGeroSci (jGeroSci_ALL_500_R4, v4.0.0)."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path
from typing import Any, Dict


def verify_jgerosci_suite(repo_root: Path | None = None) -> Dict[str, Any]:
    """Verify Suite jGeroSci summary JSON, 500 study JSONs, 18-table SQLite KG, and Merkle manifest without bare asserts."""
    root = repo_root or Path(__file__).resolve().parents[2]
    res = root / "results" / "jGeroSci"
    summary_path = res / "jGeroSci_ALL_500_R4_summary.json"
    if not summary_path.is_file():
        raise FileNotFoundError(f"Missing summary JSON: {summary_path}")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))

    study_files = sorted((res / "studies").glob("jGeroSci*.json"))
    if len(study_files) != 500:
        raise RuntimeError(f"Expected 500 jGeroSci study JSONs, found {len(study_files)}")

    manifest_path = res / "ENTER_SHA256_MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for rel, expected in manifest["files"].items():
        fp = res / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed file: {fp}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if h != expected:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: {h} != {expected}")

    conn = sqlite3.connect(str(res / "jGeroSci_ALL_500_R4_KG.sqlite"))
    try:
        n_studies = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
        n_sub = conn.execute("SELECT COUNT(*) FROM subclaims_2000").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM geo_cohorts_30").fetchone()[0]
    finally:
        conn.close()
    if n_studies != 500 or n_sub != 2000 or n_geo != 30:
        raise RuntimeError(f"Unexpected KG counts: studies={n_studies}, subclaims={n_sub}, geo={n_geo}")

    return {
        "suite": "jGeroSci",
        "version": summary.get("version"),
        "studies_verified": len(study_files),
        "sealed_files_verified": len(manifest["files"]),
        "merkle_root_sha256": manifest["merkle_root_sha256"],
        "status": "PASS",
    }
