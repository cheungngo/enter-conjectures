#!/usr/bin/env python3
"""Repository CLI for Programme EC-2026 Suite 084E v1.0.0 (40 Live Breast Cancer/Ageing/Neuropsych Studies: 084EvA-084EvAN)."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "084E"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest() -> int:
    mf = json.loads((RESULTS / "SHA256_MANIFEST_084E.json").read_text(encoding="utf-8"))
    entries = mf.get("entries", [])
    ok = 0
    for item in entries:
        rel = item["path"]
        fp = RESULTS / rel
        if not fp.is_file() or _sha256(fp) != item["sha256"]:
            print(f"FAIL: {rel}", file=sys.stderr)
            return 1
        ok += 1
    print(f"Suite 084E v1.0.0 SHA-256 verification PASS: {ok}/{len(entries)} files verified")
    return 0


def print_summary() -> int:
    with (RESULTS / "tables" / "084E_HYPOTHESIS_LEDGER_H01_H30.csv").open(encoding="utf-8") as fh:
        hyps = list(csv.DictReader(fh))
    buckets = Counter(r["verdict_bucket"] for r in hyps)
    figs = sorted((RESULTS / "figures").glob("Fig*.png"))
    an = json.loads((RESULTS / "studies" / "084EvAN.json").read_text(encoding="utf-8"))
    print(json.dumps({
        "suite": "084E",
        "version": "1.0.0",
        "n_studies": len(list((RESULTS / "studies").glob("084Ev*.json"))),
        "n_tracks": 9,
        "n_hypotheses": len(hyps),
        "verdict_buckets": dict(sorted(buckets.items())),
        "n_figures": len(figs),
        "audit_status": an["results"].get("audit_status"),
        "rfc8259_nan_violations": an["results"].get("rfc8259_nan_violations"),
    }, indent=2, allow_nan=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify or summarize Programme EC-2026 Suite 084E v1.0.0")
    ap.add_argument("--verify", action="store_true", help="Verify all 93 SHA-256 manifest entries")
    ap.add_argument("--summary", action="store_true", help="Print JSON summary of 40 studies and 30 hypotheses")
    args = ap.parse_args()
    if not args.verify and not args.summary:
        rc = verify_manifest()
        return rc if rc != 0 else print_summary()
    if args.verify:
        rc = verify_manifest()
        if rc != 0:
            return rc
    if args.summary:
        return print_summary()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
