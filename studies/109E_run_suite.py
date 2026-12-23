#!/usr/bin/env python3
"""Portable verification & summary CLI for Programme EC-2026 Suite 109E (v1.0.0, 24 live studies)."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "109E"


def _strict_json(path: Path):
    def _reject(c: str):
        raise ValueError(f"Non-RFC8259 constant {c} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def verify() -> dict:
    manifest_p = RES_DIR / "SHA256_MANIFEST_109E.json"
    m = _strict_json(manifest_p)
    files_map = m.get("files", {})
    if m.get("schema") != "ENTER-SHA256-MANIFEST/2.0":
        raise RuntimeError(f"Expected ENTER-SHA256-MANIFEST/2.0, got {m.get('schema')}")
    checked = 0
    for rel, expected in files_map.items():
        fp = RES_DIR / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing manifest artifact: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA-256 mismatch for {rel}")
        checked += 1

    # Strict RFC-8259 JSON check on all JSON files in results/109E
    json_checked = 0
    for jf in sorted(RES_DIR.rglob("*.json")):
        _strict_json(jf)
        json_checked += 1

    studies = sorted((RES_DIR / "study_results").glob("109Ev*.json"))
    if len(studies) != 24:
        raise RuntimeError(f"Expected 24 study JSONs, found {len(studies)}")

    with (RES_DIR / "ledgers" / "109E_CONJECTURES_H01_H24.csv").open(encoding="utf-8") as fh:
        conjs = list(csv.DictReader(fh))
    with (RES_DIR / "ledgers" / "109E_20LEDGER_AUDIT.csv").open(encoding="utf-8") as fh:
        ledgers = list(csv.DictReader(fh))
    figs = sorted((RES_DIR / "figures").glob("Fig*.png"))

    return {
        "suite": "109E",
        "version": "1.0.0",
        "manifest_verified": checked,
        "json_strict_checked": json_checked,
        "studies": len(studies),
        "conjectures": len(conjs),
        "ledgers": len(ledgers),
        "figures": len(figs),
        "status": "PASS",
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Verify and summarize Suite 109E (v1.0.0).")
    ap.add_argument("--verify", action="store_true", help="Verify SHA-256 manifest and strict RFC-8259 JSONs")
    ap.add_argument("--summary", action="store_true", help="Print structured Suite 109E summary")
    args = ap.parse_args(argv)
    if not args.verify and not args.summary:
        args.verify = True
        args.summary = True
    res = verify()
    if args.summary:
        print(json.dumps(res, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
