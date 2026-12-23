#!/usr/bin/env python3
"""Portable verification & summary CLI for Programme EC-2026 Suite 113B-R1 (v2.0.0, 13 modules)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "113B"


def _strict_json(path: Path):
    def _reject(c: str):
        raise ValueError(f"Non-RFC8259 constant {c} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def verify() -> dict:
    m = _strict_json(RES_DIR / "SHA256_MANIFEST_113B.json")
    if m.get("schema") != "ENTER-SHA256-MANIFEST/2.0":
        raise RuntimeError(f"Expected ENTER-SHA256-MANIFEST/2.0, got {m.get('schema')}")
    files_map = m.get("files", {})
    checked = 0
    for rel, expected in files_map.items():
        fp = RES_DIR / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing manifest artifact: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA-256 mismatch for {rel}")
        checked += 1

    json_checked = 0
    for jf in sorted(RES_DIR.rglob("*.json")):
        _strict_json(jf)
        json_checked += 1

    fl = _strict_json(RES_DIR / "113B_FALSIFICATION_LEDGER.json")
    figs = sorted((RES_DIR / "figures").glob("fig*.png"))
    return {
        "suite": "113B-R1",
        "version": "2.0.0",
        "manifest_verified": checked,
        "json_strict_checked": json_checked,
        "studies": 13,
        "audits": fl.get("n_audits"),
        "hypotheses": fl.get("n_hypotheses"),
        "figures": len(figs),
        "status": "PASS",
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Verify and summarize Suite 113B-R1 (v2.0.0).")
    ap.add_argument("--verify", action="store_true", help="Verify SHA-256 manifest and strict RFC-8259 JSONs")
    ap.add_argument("--summary", action="store_true", help="Print structured Suite 113B-R1 summary")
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
