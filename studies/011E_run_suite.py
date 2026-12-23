#!/usr/bin/env python3
"""Repository CLI for Programme EC-2026 Suite 011E v2.0.0 (011E-R2, 60 Live ASD BERM-R + CGR-v2 Studies: 011Ev0 + 011EvA-011EvBG)."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "011E"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest() -> int:
    mf = json.loads((RESULTS / "011E_SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    entries = mf.get("entries", [])
    ok = 0
    for item in entries:
        rel = item["path"]
        fp = RESULTS / rel
        if not fp.is_file() or _sha256(fp) != item["sha256"]:
            print(f"FAIL: {rel}", file=sys.stderr)
            return 1
        ok += 1
    print(f"Suite 011E v2.0.0 (011E-R2) SHA-256 verification PASS: {ok}/{len(entries)} files verified")
    return 0


def print_summary() -> int:
    with (RESULTS / "011EvAY" / "011EvAY_124_hypotheses_H001_H124.csv").open(encoding="utf-8") as fh:
        hyps = list(csv.DictReader(fh))
    with (RESULTS / "011EvAY" / "011EvAY_76_forensic_audits_W01_W76.csv").open(encoding="utf-8") as fh:
        audits = list(csv.DictReader(fh))
    verdicts = Counter(r["verdict"] for r in hyps)
    figs = sorted((RESULTS / "figures").glob("Fig*.png"))
    print(json.dumps({
        "suite": "011E",
        "version": "2.0.0",
        "revision": "011E-R2",
        "n_studies": 60,
        "n_tracks": 12,
        "n_modules": 72,
        "n_figures": len(figs),
        "n_hypotheses": len(hyps),
        "verdict_distribution": dict(sorted(verdicts.items())),
        "forensic_audits_passed": sum(1 for a in audits if a["status"].startswith("PASS")),
        "forensic_audits_total": len(audits),
    }, indent=2, allow_nan=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify or summarize Programme EC-2026 Suite 011E v2.0.0 (011E-R2)")
    ap.add_argument("--verify", action="store_true", help="Verify all 161 SHA-256 manifest entries")
    ap.add_argument("--summary", action="store_true", help="Print JSON summary of 60 studies, 124 hypotheses, and 76 audits")
    args = ap.parse_args()
    if not args.verify and not args.summary:
        rc = verify_manifest()
        if rc != 0:
            return rc
        return print_summary()
    if args.verify:
        rc = verify_manifest()
        if rc != 0:
            return rc
    if args.summary:
        return print_summary()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
