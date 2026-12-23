#!/usr/bin/env python3
"""Repository CLI for Programme EC-2026 Suite 112C-R1 (33 Live Studies: 112Cv0 + 112CvA-112CvAF)."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "112C"


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest() -> int:
    mf = json.loads((RESULTS / "SHA256_MANIFEST_112C.json").read_text(encoding="utf-8"))
    entries = mf.get("entries", mf.get("files", []))
    ok = 0
    for item in entries:
        rel = item["path"]
        fp = RESULTS / rel
        if not fp.is_file() or _sha256(fp) != item["sha256"]:
            print(f"FAIL: {rel}", file=sys.stderr)
            return 1
        ok += 1
    print(f"Suite 112C-R1 SHA-256 verification PASS: {ok}/{len(entries)} files verified")
    return 0


def print_summary() -> int:
    gov = json.loads((RESULTS / "manifests" / "112Cv0_governance_summary.json").read_text(encoding="utf-8"))
    led = json.loads((RESULTS / "ledger" / "112CvAE_ledger_v3_summary.json").read_text(encoding="utf-8"))
    with (RESULTS / "ledger" / "HYPOTHESIS_VERDICTS_112C.tsv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    verdicts = Counter(r["verdict"] for r in rows)
    print(json.dumps({
        "suite": "112C-R1",
        "n_studies": 33,
        "n_hypotheses": len(rows),
        "verdict_distribution": dict(sorted(verdicts.items())),
        "total_ledger_slots": led.get("total_slots"),
        "measured_slots": led.get("coverage_counts", {}).get("MEASURED"),
        "crosswalk_audited": gov["crosswalk"]["total_audited"],
        "n_predecessor_discrepancies": gov["n_predecessor_discrepancies"],
    }, indent=2, allow_nan=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify, summarize, or run Programme EC-2026 Suite 112C-R1")
    ap.add_argument("mode", nargs="?", choices=["verify", "summary", "run"], default="summary")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--summary", action="store_true")
    args = ap.parse_args()
    if args.verify or args.mode == "verify":
        return verify_manifest()
    if args.summary or args.mode == "summary":
        return print_summary()
    from enter_conjectures.suite_112c import (
        step1_112cv0_governance,
        step2_tracks1_2_exposure_neuro,
        step3_tracks3_4_islets_gut,
        step4_tracks5_6_genetics_resilience,
        step5_tracks7_8_pharma_ledger_figs,
    )
    for mod in (
        step1_112cv0_governance,
        step2_tracks1_2_exposure_neuro,
        step3_tracks3_4_islets_gut,
        step4_tracks5_6_genetics_resilience,
        step5_tracks7_8_pharma_ledger_figs,
    ):
        if hasattr(mod, "main"):
            mod.main()
    return verify_manifest()


if __name__ == "__main__":
    raise SystemExit(main())
