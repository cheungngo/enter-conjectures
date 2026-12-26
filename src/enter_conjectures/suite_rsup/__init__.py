"""Hardened verification wrapper for Programme EC-2026 Suite rSup (rSup_ALL_R2, v2.0.0, 48 unified studies: rSup001-rSup048)."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path
from typing import Any, Dict

SUITE_ID = "rSup"
SUITE_REVISION = "rSup_ALL_R2"
SUITE_VERSION = "2.0.0"
EXPECTED_STUDIES = [f"rSup{i:03d}" for i in range(1, 49)]


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def verify_artifacts(repo_root: Path | None = None) -> Dict[str, Any]:
    root = Path(repo_root) if repo_root else Path(__file__).resolve().parents[3]
    res_dir = root / "results" / "rSup"
    manifest_path = res_dir / "SHA256_MANIFEST_rSup.json"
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

    ledger = json.loads(
        (res_dir / "rsup_all_r2_master_ledger.json").read_text(encoding="utf-8"),
        parse_constant=_reject_constant,
    )
    study_ids = [s.get("study_id") for s in ledger.get("studies", [])]
    if study_ids != EXPECTED_STUDIES:
        raise ValueError(f"Expected 48 studies rSup001-rSup048, got {len(study_ids)}")

    db_path = res_dir / "enter_rsup_48studies_r2_kg.sqlite"
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    n_st = int(cur.execute("SELECT COUNT(*) FROM studies").fetchone()[0])
    n_nd = int(cur.execute("SELECT COUNT(*) FROM nodes").fetchone()[0])
    n_ed = int(cur.execute("SELECT COUNT(*) FROM edges").fetchone()[0])
    conn.close()
    if n_st != 48:
        raise ValueError(f"Expected 48 studies in SQLite KG, got {n_st}")

    return {
        "suite_id": SUITE_ID,
        "revision": SUITE_REVISION,
        "version": SUITE_VERSION,
        "n_studies": len(EXPECTED_STUDIES),
        "n_s1_gold": int(ledger["governance"]["s1_gold_studies_count"]),
        "n_manifest_entries": len(sha_map),
        "kg_nodes": n_nd,
        "kg_edges": n_ed,
        "schema": manifest["schema"],
        "status": "VERIFIED",
    }
