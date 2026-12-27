"""Hardened verification wrapper for Programme EC-2026 Suite EMOL06 (EMOL06_R1, v1.0.0, 27 live PROTAC/glue, RNA-targeting, natural-product/HDI, AMR/Gram-negative, metalloenzyme/Hansen-Ames & MitoCarta-3.0 studies: EMOL06v0-EMOL06vZ)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict

SUITE_ID = "EMOL06"
SUITE_REVISION = "EMOL06_R1"
SUITE_VERSION = "1.0.0"
EXPECTED_STUDIES = ["EMOL06v0"] + [f"EMOL06v{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def verify_artifacts(repo_root: Path | None = None) -> Dict[str, Any]:
    root = Path(repo_root) if repo_root else Path(__file__).resolve().parents[3]
    if not (root / "results" / "EMOL06").is_dir():
        root = Path(__file__).resolve().parents[2]
    res_dir = root / "results" / "EMOL06"
    manifest_path = res_dir / "SHA256_MANIFEST_EMOL06_R1.json"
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

    for sid in EXPECTED_STUDIES:
        sp = res_dir / "studies" / f"{sid}.json"
        if not sp.is_file():
            raise FileNotFoundError(f"Missing study JSON: {sp}")
        data = json.loads(sp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        if data.get("study_id") != sid:
            raise ValueError(f"Study ID mismatch in {sp}: {data.get('study_id')}")

    claims_path = res_dir / "EMOL06_enter_connections_claims.jsonl"
    claims = [json.loads(l, parse_constant=_reject_constant) for l in claims_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    if len(claims) != 27:
        raise ValueError(f"Expected 27 EMOL06 claims, found {len(claims)}")

    return {
        "suite": SUITE_ID,
        "revision": SUITE_REVISION,
        "n_studies": len(EXPECTED_STUDIES),
        "n_claims": len(claims),
        "n_sealed_files": len(sha_map),
        "merkle_root": manifest["merkle_root"],
    }
