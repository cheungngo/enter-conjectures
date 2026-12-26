"""Hardened verification wrapper for Programme EC-2026 Suite rBH (rBH-ALL-R3, v3.0.0, 61 unified studies: rBH000-rBH060)."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path
from typing import Any, Dict

SUITE_ID = "rBH"
SUITE_REVISION = "rBH-ALL-R3"
SUITE_VERSION = "3.0.0"
EXPECTED_STUDIES = [f"rBH{i:03d}" for i in range(0, 61)]


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def verify_artifacts(repo_root: Path | None = None) -> Dict[str, Any]:
    root = Path(repo_root) if repo_root else Path(__file__).resolve().parents[3]
    res_dir = root / "results" / "rBH"
    manifest_path = res_dir / "SHA256_MANIFEST_rBH.json"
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

    atlas = json.loads(
        (res_dir / "rBH000_rBH060_R3_Unified_61Study_Atlas.json").read_text(encoding="utf-8"),
        parse_constant=_reject_constant,
    )
    study_ids = sorted(atlas.get("studies", {}).keys())
    if study_ids != EXPECTED_STUDIES:
        raise ValueError(f"Expected 61 studies rBH000-rBH060, got {len(study_ids)}")

    db_path = res_dir / "rbh_unified_61study_r3_kg.sqlite"
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    n_st = int(cur.execute("SELECT COUNT(*) FROM studies_61_r3").fetchone()[0])
    n_cl = int(cur.execute("SELECT COUNT(*) FROM claim_calibration_122").fetchone()[0])
    n_br = int(cur.execute("SELECT COUNT(*) FROM link19_prospective_18bridges").fetchone()[0])
    n_tn = int(cur.execute("SELECT COUNT(*) FROM enter_conjectures_160_tensions").fetchone()[0])
    n_hy = int(cur.execute("SELECT COUNT(*) FROM enter_conjectures_53_hypotheses").fetchone()[0])
    conn.close()
    if n_st != 61:
        raise ValueError(f"Expected 61 studies in SQLite KG, got {n_st}")

    return {
        "suite_id": SUITE_ID,
        "revision": SUITE_REVISION,
        "version": SUITE_VERSION,
        "n_studies": len(EXPECTED_STUDIES),
        "n_s1_gold": int(atlas.get("s1_gold_studies", 0)),
        "n_tier_a_plus": int(atlas.get("tier_a_plus_studies", 0)),
        "n_manifest_entries": len(sha_map),
        "n_claims": n_cl,
        "n_bridges": n_br,
        "n_tensions": n_tn,
        "n_hypotheses": n_hy,
        "schema": manifest["schema"],
        "status": "VERIFIED",
    }
