#!/usr/bin/env python3
"""Repository CLI for Programme EC-2026 Suite 011D v1.0.0 (33 Live ASD BERM Studies: 011Dv0 + 011DvA-011DvAF)."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "011D"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest() -> int:
    mf = json.loads((RESULTS / "011D_SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    entries = mf.get("entries", [])
    ok = 0
    for item in entries:
        rel = item["path"]
        fp = RESULTS / rel
        if not fp.is_file() or _sha256(fp) != item["sha256"]:
            print(f"FAIL: {rel}", file=sys.stderr)
            return 1
        ok += 1
    print(f"Suite 011D v1.0.0 SHA-256 verification PASS: {ok}/{len(entries)} files verified")
    return 0


def print_summary() -> int:
    with (RESULTS / "011DvAF" / "011DvAF_64_hypothesis_adjudication.csv").open(encoding="utf-8") as fh:
        hyps = list(csv.DictReader(fh))
    with (RESULTS / "011DvAE" / "011DvAE_40_forensic_audits.csv").open(encoding="utf-8") as fh:
        audits = list(csv.DictReader(fh))
    verdicts = Counter(r["verdict"] for r in hyps)
    print(json.dumps({
        "suite": "011D",
        "version": "1.0.0",
        "n_studies": 33,
        "n_modules": 48,
        "n_hypotheses": len(hyps),
        "verdict_distribution": dict(sorted(verdicts.items())),
        "forensic_audits_passed": sum(1 for a in audits if a["status"] == "PASS"),
        "forensic_audits_total": len(audits),
    }, indent=2, allow_nan=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify or summarize Programme EC-2026 Suite 011D v1.0.0")
    ap.add_argument("mode", nargs="?", choices=["verify", "summary"], default="summary")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--summary", action="store_true")
    args = ap.parse_args()
    if args.verify or args.mode == "verify":
        return verify_manifest()
    return print_summary()


if __name__ == "__main__":
    raise SystemExit(main())
