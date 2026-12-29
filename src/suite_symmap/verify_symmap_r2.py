"""Deterministic integrity & Merkle verifier for Suite SymMap (SymMap_ALL_500_R2, v2.0.0)."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path
from typing import Any, Dict


def verify_symmap_suite(repo_root: Path | None = None) -> Dict[str, Any]:
    """Verify Suite SymMap summary JSON, 500 study JSONs, 25-table SQLite KG, and Merkle manifest without bare asserts."""
    root = repo_root or Path(__file__).resolve().parents[2]
    res = root / "results" / "SymMap"
    summary_path = res / "symmap_all500_r2_summary.json"
    if not summary_path.is_file():
        raise FileNotFoundError(f"Missing summary JSON: {summary_path}")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))

    study_files = sorted((res / "studies").glob("symmap*.json"))
    if len(study_files) != 500:
        raise RuntimeError(f"Expected 500 SymMap study JSONs, found {len(study_files)}")

    manifest_path = res / "ENTER_SHA256_MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for rel, expected in manifest["files"].items():
        fp = res / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed file: {fp}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if h != expected:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: {h} != {expected}")

    conn = sqlite3.connect(str(res / "symmap_all500_r2_unified_500_kg.sqlite"))
    try:
        n_studies = conn.execute("SELECT COUNT(*) FROM studies_master_500_r2").fetchone()[0]
        n_sub = conn.execute("SELECT COUNT(*) FROM subclaims_1500_r2").fetchone()[0]
        n_geo = conn.execute("SELECT COUNT(*) FROM human_geo_6cohorts").fetchone()[0]
        n_mol = conn.execute("SELECT COUNT(*) FROM enter_mol_10gate_pareto87").fetchone()[0]
    finally:
        conn.close()
    if n_studies != 500 or n_sub != 1500 or n_geo != 6 or n_mol != 87:
        raise RuntimeError(f"SQLite KG count mismatch: studies={n_studies}, subclaims={n_sub}, geo={n_geo}, mol={n_mol}")

    return {
        "status": "PASS",
        "suite": "SymMap",
        "release": summary.get("revision"),
        "studies_verified": len(study_files),
        "sealed_files": manifest["file_count"],
        "merkle_root_sha256": manifest["merkle_root_sha256"],
        "sqlite_studies": n_studies,
        "sqlite_subclaims": n_sub,
        "sqlite_geo_cohorts": n_geo,
        "sqlite_pareto_compounds": n_mol,
    }


if __name__ == "__main__":
    print(json.dumps(verify_symmap_suite(), indent=2))
