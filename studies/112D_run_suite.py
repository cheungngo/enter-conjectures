#!/usr/bin/env python3
"""Repository CLI for Programme EC-2026 Suite 112D-R2 v2.0.0 (33 Direct-Exposure NNS Genomics Studies: 112Dv0 + 112DvA-112DvAF)."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "112D"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest() -> int:
    mf = json.loads((RESULTS / "SHA256_MANIFEST_112D_R2.json").read_text(encoding="utf-8"))
    entries = mf.get("entries", [])
    ok = 0
    for item in entries:
        rel = item["path"]
        fp = RESULTS / rel
        if not fp.is_file() or _sha256(fp) != item["sha256"]:
            print(f"FAIL: {rel}", file=sys.stderr)
            return 1
        ok += 1
    print(f"Suite 112D-R2 v2.0.0 SHA-256 verification PASS: {ok}/{len(entries)} files verified")
    return 0


def print_summary() -> int:
    with (RESULTS / "grader" / "HYPOTHESIS_VERDICTS_112D.tsv").open(encoding="utf-8") as fh:
        hyps = list(csv.DictReader(fh, delimiter="\t"))
    gov = json.loads((RESULTS / "manifests" / "112Dv0_governance_summary.json").read_text(encoding="utf-8"))
    led = json.loads((RESULTS / "ledger" / "112DvAE_ledger_v4_1_summary.json").read_text(encoding="utf-8"))
    verdicts = Counter(r["verdict"] for r in hyps)
    print(json.dumps({
        "suite": "112D",
        "revision": "112D-R2",
        "version": "2.0.0",
        "n_studies": 33,
        "n_hypotheses": len(hyps),
        "verdict_distribution": dict(sorted(verdicts.items())),
        "upstream_audited": gov["upstream_crosswalk"]["total_audited"],
        "anchors_verified_grch38": gov["n_anchors_verified_grch38"],
        "ledger_v4_1_measured": led.get("measured_slots"),
        "ledger_v4_1_total": led.get("total_slots"),
    }, indent=2, allow_nan=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify or summarize Programme EC-2026 Suite 112D-R2 v2.0.0")
    ap.add_argument("mode", nargs="?", choices=["verify", "summary"], default="summary")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--summary", action="store_true")
    args = ap.parse_args()
    if args.verify or args.mode == "verify":
        return verify_manifest()
    return print_summary()


if __name__ == "__main__":
    raise SystemExit(main())
