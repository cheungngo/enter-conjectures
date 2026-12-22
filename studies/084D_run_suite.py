#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 084D-R2 (40 Live Studies: 084Dv0 + 084DvA-084DvAM, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

RESULTS_DIR = REPO_ROOT / "results" / "084D"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_084D.json"
LEDGER_PATH = RESULTS_DIR / "084D_EVIDENCE_LEDGER.csv"
ATLAS_PATH = RESULTS_DIR / "084D_EVIDENCE_ATLAS.json"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _reject_const(val: str) -> None:
    raise ValueError(f"Non-RFC8259 constant: {val}")


def cmd_verify() -> int:
    if not MANIFEST_PATH.is_file():
        print(f"FAIL: missing manifest {MANIFEST_PATH}", file=sys.stderr)
        return 1
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    entries = manifest.get("entries", [])
    if not entries:
        print("FAIL: manifest has no entries", file=sys.stderr)
        return 1
    mismatches = 0
    for ent in entries:
        target = RESULTS_DIR / ent["path"]
        if not target.is_file():
            print(f"MISSING: {ent['path']}", file=sys.stderr)
            mismatches += 1
            continue
        if _sha256(target) != ent["sha256"]:
            print(f"MISMATCH: {ent['path']}", file=sys.stderr)
            mismatches += 1
        if target.suffix == ".json":
            try:
                json.loads(target.read_text(encoding="utf-8"), parse_constant=_reject_const)
            except Exception as exc:
                print(f"STRICT JSON FAIL ({ent['path']}): {exc}", file=sys.stderr)
                mismatches += 1
    with LEDGER_PATH.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 40:
        print(f"FAIL: expected 40 studies in ledger, got {len(rows)}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 084D verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(f"Suite 084D verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, 40/40 studies & strict RFC-8259 JSONs PASS.")
    return 0


def cmd_summary() -> int:
    with LEDGER_PATH.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    strict_n = sum(1 for r in rows if r["status"] == "COMPLETED")
    miss_n = sum(1 for r in rows if r["status"] == "COMPLETED_WITH_TYPED_MISSINGNESS")
    print("Suite 084D-R2 v2.0 (40 Studies: Breast Cancer, Ageing, Cellular Maintenance & Neuropsychiatric Oncology Atlas, ENTER-SIS 4.4)")
    print("-" * 110)
    for r in rows:
        print(f"  {r['study_id']:8s} | {r['track']:10s} | exec={r['grade_execution']:2s} | bio={r['grade_biological'][:36]:36s} | {r['title'][:45]}")
    print(f"  Completed: {len(rows)}/40 ({strict_n} strict live + {miss_n} typed bot_MISS) | Figures: {len(figs)}")
    return 0


def cmd_run() -> int:
    from enter_conjectures.suite_084d import (
        run_084d_part0_preflight,
        run_084d_part1_genetics,
        run_084d_part3_bulk,
        run_084d_part4_proteo_depmap,
        run_084d_part5_ageing,
        run_084d_part6_clinical,
        run_084d_part7_8_pharm_safety,
        run_084d_part9_atlas_figures,
    )
    run_084d_part0_preflight.run_084dv0()
    run_084d_part1_genetics.run_track1()
    run_084d_part3_bulk.run_track3()
    run_084d_part4_proteo_depmap.run_track4()
    run_084d_part5_ageing.main()
    run_084d_part6_clinical.run_track6()
    run_084d_part7_8_pharm_safety.main()
    run_084d_part9_atlas_figures.main()
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 084D-R2 CLI")
    parser.add_argument("command", nargs="?", default="verify", choices=["verify", "summary", "run"])
    args = parser.parse_args()
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
