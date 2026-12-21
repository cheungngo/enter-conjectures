#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 103B (v5.0.0, ENTER-SIS 4.4)."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Dict, List

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "103B"
CFG_PATH = REPO_ROOT / "configs" / "103B" / "103B_suite_registry_v5.json"
MANIFEST_PATH = RES_DIR / "SHA256_MANIFEST_103B.json"
STUDY_IDS = ["103BvA", "103BvD", "103BvE", "103BvF", "103BvG", "103BvH", "103BvI"]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_verify() -> int:
    errors: List[str] = []
    if not CFG_PATH.is_file():
        errors.append(f"Missing registry config: {CFG_PATH}")
    if not MANIFEST_PATH.is_file():
        errors.append(f"Missing SHA-256 manifest: {MANIFEST_PATH}")
        print(json.dumps({"status": "FAIL", "errors": errors}, indent=2))
        return 1

    manifest: Dict[str, Any] = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    files_map: Dict[str, str] = manifest.get("files", {})
    sha_map: Dict[str, str] = manifest.get("sha256", {})
    entries: List[Dict[str, Any]] = manifest.get("entries", [])

    if files_map != sha_map:
        errors.append("Manifest files and sha256 maps diverge.")
    if len(entries) != len(files_map) or len(entries) < 9:
        errors.append(f"Unexpected manifest entry count: {len(entries)}")

    verified = 0
    for rel, expected in files_map.items():
        fp = RES_DIR / rel
        if not fp.is_file():
            errors.append(f"Missing artifact: {rel}")
            continue
        actual = _sha256(fp)
        if actual != expected:
            errors.append(f"SHA-256 mismatch for {rel}: expected {expected}, got {actual}")
        else:
            verified += 1

    for sid in STUDY_IDS:
        sp = RES_DIR / sid / f"{sid}_summary.json"
        if not sp.is_file():
            errors.append(f"Missing study summary: {sp}")

    ledger = RES_DIR / "103B_BOT_MISS_LEDGER.csv"
    if not ledger.is_file():
        errors.append("Missing 103B_BOT_MISS_LEDGER.csv")
    else:
        with ledger.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        if len(rows) != 10:
            errors.append(f"Expected 10 bot_MISS rows, found {len(rows)}")

    payload = {
        "suite": "103B",
        "version": "5.0.0",
        "status": "PASS" if not errors else "FAIL",
        "n_studies": len(STUDY_IDS),
        "verified_files": verified,
        "errors": errors,
    }
    print(json.dumps(payload, indent=2, allow_nan=False))
    return 0 if not errors else 1


def cmd_summary() -> int:
    master = json.loads((RES_DIR / "103B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    studies = []
    for sid in STUDY_IDS:
        s = json.loads((RES_DIR / sid / f"{sid}_summary.json").read_text(encoding="utf-8"))
        studies.append(
            {
                "study_id": s["study_id"],
                "legacy_name": s["legacy_name"],
                "status": s["status"],
                "n_bot_miss": len(s.get("bot_miss_codes", [])),
                "outputs_present": len(s.get("outputs_present", [])),
            }
        )
    out = {
        "suite": "103B",
        "version": master.get("governance", {}).get("VERSION", "5.0.0"),
        "governance_spec": master.get("governance", {}).get("GOVERNANCE_SPEC", "ENTER-SIS-4.4"),
        "n_studies": len(studies),
        "n_bot_miss_rows": master.get("n_bot_miss_rows", 10),
        "studies": studies,
    }
    print(json.dumps(out, indent=2, allow_nan=False))
    return 0


def cmd_preflight() -> int:
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
    print(
        json.dumps(
            {
                "suite": "103B",
                "mode": "PREFLIGHT_COLAB_READY",
                "n_registered_studies": cfg.get("n_studies", 0),
                "study_ids": [s["study_id"] for s in cfg.get("studies", [])],
            },
            indent=2,
            allow_nan=False,
        )
    )
    return 0


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 103B CLI")
    parser.add_argument("command", nargs="?", default="verify", choices=["verify", "summary", "preflight"])
    args = parser.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_preflight()


if __name__ == "__main__":
    raise SystemExit(main())
