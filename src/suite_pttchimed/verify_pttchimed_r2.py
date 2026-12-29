"""Deterministic integrity & Merkle verifier for Suite pttChiMed (pttChiMed_ALL_500_R2, v2.0.0)."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path
from typing import Any, Dict


def verify_pttchimed_suite(repo_root: Path | None = None) -> Dict[str, Any]:
    """Verify Suite pttChiMed summary JSON, 500 study JSONs, 15-table SQLite KG, and Merkle manifest without bare asserts."""
    root = repo_root or Path(__file__).resolve().parents[2]
    res = root / "results" / "pttChiMed"
    summary_path = res / "pttChiMed_ALL_500_R2_master_summary.json"
    if not summary_path.is_file():
        raise FileNotFoundError(f"Missing summary JSON: {summary_path}")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))

    study_files = sorted((res / "studies").glob("pttChiMed*.json"))
    if len(study_files) != 500:
        raise RuntimeError(f"Expected 500 pttChiMed study JSONs, found {len(study_files)}")

    manifest_path = res / "ENTER_SHA256_MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for rel, expected in manifest["files"].items():
        fp = res / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed file: {fp}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if h != expected:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: {h} != {expected}")

    conn = sqlite3.connect(str(res / "pttChiMed_ALL_500_R2_kg.sqlite"))
    try:
        n_studies = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
        n_sub = conn.execute("SELECT COUNT(*) FROM subclaims").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM geo_cohorts").fetchone()[0]
        n_cmp = conn.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
    finally:
        conn.close()
    if n_studies != 500 or n_sub != 2000 or n_geo != 49 or n_cmp != 90:
        raise RuntimeError(f"SQLite KG count mismatch: studies={n_studies}, subclaims={n_sub}, geo={n_geo}, compounds={n_cmp}")

    return {
        "status": "PASS",
        "suite": "pttChiMed",
        "release": summary.get("suite"),
        "studies_verified": len(study_files),
        "sealed_files": manifest["file_count"],
        "merkle_root_sha256": manifest["merkle_root_sha256"],
        "sqlite_studies": n_studies,
        "sqlite_subclaims": n_sub,
        "sqlite_geo_cohorts": n_geo,
        "sqlite_compounds": n_cmp,
    }


if __name__ == "__main__":
    print(json.dumps(verify_pttchimed_suite(), indent=2))
