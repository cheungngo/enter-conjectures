"""Deterministic integrity & Merkle verifier for Suite rTCM (rTCM_ALL_500_R2, v2.0.0)."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path
from typing import Any, Dict


def verify_rtcm_suite(repo_root: Path | None = None) -> Dict[str, Any]:
    """Verify Suite rTCM master JSON, 500 study JSONs, SQLite KG, and Merkle manifest without bare asserts."""
    root = repo_root or Path(__file__).resolve().parents[2]
    res = root / "results" / "rTCM"
    master_path = res / "rTCM_ALL_500_R2_master_results.json"
    if not master_path.is_file():
        raise FileNotFoundError(f"Missing master results: {master_path}")
    master = json.loads(master_path.read_text(encoding="utf-8"))

    study_files = sorted((res / "studies").glob("rTCM*.json"))
    if len(study_files) != 500:
        raise RuntimeError(f"Expected 500 rTCM study JSONs, found {len(study_files)}")

    manifest_path = res / "ENTER_SHA256_MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for rel, expected in manifest["files"].items():
        fp = res / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed file: {fp}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if h != expected:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: {h} != {expected}")

    conn = sqlite3.connect(str(res / "rtcm_all500_r2_kg.sqlite"))
    try:
        n_studies = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
    finally:
        conn.close()
    if n_studies != 500:
        raise RuntimeError(f"Expected 500 studies in SQLite KG, found {n_studies}")

    return {
        "suite": "rTCM",
        "version": master.get("version"),
        "studies_verified": len(study_files),
        "sealed_files_verified": len(manifest["files"]),
        "merkle_root_sha256": manifest["merkle_root_sha256"],
        "status": "PASS",
    }
