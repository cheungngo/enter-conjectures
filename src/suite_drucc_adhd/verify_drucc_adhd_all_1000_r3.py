#!/usr/bin/env python3
"""Zero-assert forensic verifier for Suite DrUccADHD (DrUccADHD_ALL_1000_R3, v158.0.0, DRIFT-154)."""

from __future__ import annotations

import csv
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path
from typing import Any, Dict


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_drucc_adhd_suite(repo_root: Path | str | None = None) -> Dict[str, Any]:
    """Verify all 1,000 DrUccADHD studies, 6,000 sub-claims, 8 figures, SQLite KG, and quad-alias Merkle seals."""
    repo = Path(repo_root) if repo_root is not None else Path(__file__).resolve().parents[2]
    res_dir = repo / "results" / "DrUccADHD"
    errors = []

    summary_path = res_dir / "DrUccADHD_ALL_1000_R3_summary.json"
    master_path = res_dir / "tables" / "DrUccADHD_ALL_1000_R3_Master.json"
    subclaims_csv = res_dir / "tables" / "DrUccADHD_ALL_1000_R3_SubClaims_6000.csv"
    claims_jsonl = res_dir / "DrUccADHD_ALL_1000_R3_6000_enter_connections_claims.jsonl"
    kg_sqlite = res_dir / "drucc_adhd_1000_r3_kg.sqlite"
    studies_dir = res_dir / "studies"
    fig_dir = res_dir / "figures"

    for req in (summary_path, master_path, subclaims_csv, claims_jsonl, kg_sqlite):
        if not req.is_file():
            errors.append(f"Missing required artifact: {req.name}")
    if not studies_dir.is_dir():
        errors.append("Missing studies/ directory")
    if not fig_dir.is_dir():
        errors.append("Missing figures/ directory")
    if errors:
        return {"status": "FAIL", "errors": errors}

    # 1. Verify 1,000 individual study JSONs
    study_files = sorted(studies_dir.glob("DrUccADHD*.json"))
    if len(study_files) != 1000:
        errors.append(f"Expected 1000 study JSONs, found {len(study_files)}")

    cert_tiers = Counter()
    src_tiers = Counter()
    rigor_tiers = Counter()
    for sf in study_files:
        try:
            d = json.loads(
                sf.read_text(encoding="utf-8"),
                parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC constant {c}")),
            )
            cert_tiers[d.get("certified_finding_tier")] += 1
            src_tiers[d.get("source_finding_tier")] += 1
            rigor_tiers[d.get("rigor_tier")] += 1
        except Exception as exc:
            errors.append(f"Invalid study JSON {sf.name}: {exc}")

    if dict(rigor_tiers) != {"S1_GOLD": 1000}:
        errors.append(f"Unexpected rigor_tiers: {dict(rigor_tiers)}")
    if dict(cert_tiers) != {"A+": 754, "A": 128, "B": 7, "D": 111}:
        errors.append(f"Unexpected certified tiers: {dict(cert_tiers)}")
    if dict(src_tiers) != {"A+": 772, "A": 110, "B": 7, "D": 111}:
        errors.append(f"Unexpected source tiers: {dict(src_tiers)}")

    # 2. Verify 6,000 sub-claims CSV + JSONL
    with subclaims_csv.open("r", encoding="utf-8") as fp:
        n_csv = sum(1 for _ in csv.DictReader(fp))
    if n_csv != 6000:
        errors.append(f"Expected 6000 sub-claims in CSV, got {n_csv}")

    n_jsonl = 0
    with claims_jsonl.open("r", encoding="utf-8") as fp:
        for line in fp:
            if line.strip():
                json.loads(line)
                n_jsonl += 1
    if n_jsonl != 6000:
        errors.append(f"Expected 6000 claims in JSONL, got {n_jsonl}")

    # 3. Verify 8 PNG figures
    figs = sorted(fig_dir.glob("*.png"))
    if len(figs) != 8:
        errors.append(f"Expected 8 PNG figures, found {len(figs)}")

    # 4. Verify SQLite KG
    conn = sqlite3.connect(str(kg_sqlite))
    try:
        cur = conn.cursor()
        s_cnt = cur.execute("SELECT COUNT(*) FROM studies_fts").fetchone()[0]
        c_cnt = cur.execute("SELECT COUNT(*) FROM subclaims_fts").fetchone()[0]
        if s_cnt != 1000 or c_cnt != 6000:
            errors.append(f"SQLite KG counts mismatch: studies_fts={s_cnt}, subclaims_fts={c_cnt}")
    finally:
        conn.close()

    # 5. Verify quad-alias Merkle manifests
    aliases = [
        "DrUccADHD_ALL_1000_R3_SHA256_MANIFEST.json",
        "ENTER_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
        "SHA256_MANIFEST.json",
    ]
    roots = []
    sealed_count = 0
    for alias in aliases:
        mp = res_dir / alias
        if not mp.is_file():
            errors.append(f"Missing manifest alias: {alias}")
            continue
        m = json.loads(mp.read_text(encoding="utf-8"))
        roots.append(m.get("merkle_root_sha256"))
        files_map = m.get("files", {})
        sealed_count = len(files_map)
        if alias == aliases[0]:
            for rel, meta in files_map.items():
                fp = res_dir / rel
                if not fp.is_file():
                    errors.append(f"Manifest entry missing on disk: {rel}")
                    continue
                actual = _sha256_file(fp)
                expected = meta["sha256"] if isinstance(meta, dict) else meta
                if actual != expected:
                    errors.append(f"SHA-256 mismatch for {rel}")
    if len(set(roots)) != 1 or not roots or not roots[0]:
        errors.append(f"Quad-alias Merkle root mismatch: {roots}")

    return {
        "status": "PASS" if not errors else "FAIL",
        "suite": "DrUccADHD",
        "studies_verified": len(study_files),
        "subclaims_verified": n_jsonl,
        "figures_verified": len(figs),
        "sealed_files": sealed_count,
        "merkle_root_sha256": roots[0] if roots else None,
        "certified_tiers": dict(cert_tiers),
        "source_tiers": dict(src_tiers),
        "errors": errors,
    }


if __name__ == "__main__":
    result = verify_drucc_adhd_suite()
    print(json.dumps(result, indent=2))
    if result["status"] != "PASS":
        raise SystemExit(1)
