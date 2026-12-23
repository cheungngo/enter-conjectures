#!/usr/bin/env python3
"""Repository CLI for Programme EC-2026 Suite 113A (113A-R1, 53 Live PD Multi-Omics Studies: 113Av0 + 113AvA-113AvAZ)."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "113A"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest() -> int:
    mf = json.loads((RESULTS / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    entries = mf.get("entries", [])
    ok = 0
    for item in entries:
        rel = item["path"]
        fp = RESULTS / rel
        if not fp.is_file() or _sha256(fp) != item["sha256"]:
            print(f"FAIL: {rel}", file=sys.stderr)
            return 1
        ok += 1
    print(f"Suite 113A-R1 SHA-256 verification PASS: {ok}/{len(entries)} files verified")
    return 0


def print_summary() -> int:
    ay = json.loads((RESULTS / "113AvAY" / "113AvAY_results.json").read_text(encoding="utf-8"))
    ax = json.loads((RESULTS / "113AvAX" / "113AvAX_results.json").read_text(encoding="utf-8"))
    az = json.loads((RESULTS / "113AvAZ" / "113AvAZ_results.json").read_text(encoding="utf-8"))
    av = json.loads((RESULTS / "113AvAV" / "113AvAV_results.json").read_text(encoding="utf-8"))
    print(json.dumps({
        "suite": "113A",
        "revision": "113A-R1",
        "n_studies": 53,
        "n_modules": 48,
        "n_targets": az.get("n_targets", 60),
        "total_typed_cells": az.get("total_typed_cells", 2400),
        "n_paradoxes": ax.get("n_paradoxes", 16),
        "n_hypotheses": ay.get("n_hypotheses", 80),
        "disposition_counts": ay.get("disposition_counts", {}),
        "n_figures": az.get("n_figures_generated", 6),
        "faers_total_reports": av.get("openfda_faers_true_ps", {}).get("n_total_reports"),
        "ctgov_pd_trials": av.get("clinicaltrials_v2_pd", {}).get("total_count"),
    }, indent=2, allow_nan=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify or summarize Programme EC-2026 Suite 113A-R1")
    ap.add_argument("--verify", action="store_true", help="Verify all SHA-256 manifest entries")
    ap.add_argument("--summary", action="store_true", help="Print JSON summary of 53 studies, 80 hypotheses, and 16 paradoxes")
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
