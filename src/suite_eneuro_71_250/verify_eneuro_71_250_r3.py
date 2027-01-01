#!/usr/bin/env python3
"""Zero-assert forensic verifier for Suite ENeuro 71-250 R3 (ENeuro_ALL_71_250_R3, v159.0.0, DRIFT-155)."""

from __future__ import annotations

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


def verify_eneuro_71_250_suite(repo_root: Path | str | None = None) -> Dict[str, Any]:
    """Verify all 180 ENeuro R3 studies (71-250), 720 claims, 12 figures, SQLite/GraphML KG, and quad-alias Merkle seals."""
    repo = Path(repo_root) if repo_root is not None else Path(__file__).resolve().parents[2]
    res_dir = repo / "results" / "ENeuro_71_250"
    errors = []

    summary_path = res_dir / "ENeuro_ALL_71_250_R3_suite_summary.json"
    claims_jsonl = res_dir / "ENeuro_71_250_R3_720_enter_connections_claims.jsonl"
    kg_sqlite = res_dir / "kg" / "eneuro_all_71_250_r3_kg.sqlite"
    kg_graphml = res_dir / "kg" / "eneuro_all_71_250_r3_kg.graphml"
    trace_cert = res_dir / "audit" / "trace3_offline_certificate_r3.json"
    studies_dir = res_dir / "studies"
    fig_dir = res_dir / "figures"

    for req in (summary_path, claims_jsonl, kg_sqlite, kg_graphml, trace_cert):
        if not req.is_file():
            errors.append(f"Missing required artifact: {req.name}")
    if not studies_dir.is_dir():
        errors.append("Missing studies/ directory")
    if not fig_dir.is_dir():
        errors.append("Missing figures/ directory")
    if errors:
        return {"status": "FAIL", "errors": errors}

    # 1. Verify 180 study JSONs (ENeuro71..ENeuro250)
    study_files = sorted(studies_dir.glob("ENeuro*.json"))
    if len(study_files) != 180:
        errors.append(f"Expected 180 study JSONs, found {len(study_files)}")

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
            rigor_tiers[d.get("rigor_grade")] += 1
        except Exception as exc:
            errors.append(f"Invalid study JSON {sf.name}: {exc}")

    if dict(rigor_tiers) != {"S1_GOLD": 180}:
        errors.append(f"Unexpected rigor_tiers: {dict(rigor_tiers)}")
    if dict(cert_tiers) != {"A+": 166, "A": 10, "B": 1, "D": 3}:
        errors.append(f"Unexpected certified tiers: {dict(cert_tiers)}")
    if dict(src_tiers) != {"A+": 176, "B": 1, "D": 3}:
        errors.append(f"Unexpected source tiers: {dict(src_tiers)}")

    # 2. Verify 720 JSONL claims
    n_claims = 0
    with claims_jsonl.open("r", encoding="utf-8") as fp:
        for line in fp:
            if line.strip():
                json.loads(line)
                n_claims += 1
    if n_claims != 720:
        errors.append(f"Expected 720 claims in JSONL, got {n_claims}")

    # 3. Verify 12 figures
    figs = sorted(fig_dir.glob("*.png"))
    if len(figs) != 12:
        errors.append(f"Expected 12 PNG figures, found {len(figs)}")

    # 4. Verify SQLite KG readable
    conn = sqlite3.connect(str(kg_sqlite))
    try:
        tables = [r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
        if not tables:
            errors.append("SQLite KG has no tables")
    finally:
        conn.close()

    # 5. Verify quad-alias Merkle manifests
    aliases = [
        "ENeuro_ALL_71_250_R3_SHA256_MANIFEST.json",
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
        "suite": "ENeuro",
        "range": "ENeuro71-ENeuro250",
        "studies_verified": len(study_files),
        "claims_verified": n_claims,
        "figures_verified": len(figs),
        "sealed_files": sealed_count,
        "merkle_root_sha256": roots[0] if roots else None,
        "certified_tiers": dict(cert_tiers),
        "source_tiers": dict(src_tiers),
        "errors": errors,
    }


if __name__ == "__main__":
    res = verify_eneuro_71_250_suite()
    print(json.dumps(res, indent=2))
    if res["status"] != "PASS":
        raise SystemExit(1)
