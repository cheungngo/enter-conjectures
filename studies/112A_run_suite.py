#!/usr/bin/env python3
"""Master CLI runner, verifier & summary tool for Programme EC-2026 — Suite 112A-R2 (33 studies: 112Av0 + 112AvA-112AvAF)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "112A"
sys.path.insert(0, str(ROOT / "src"))


def verify_manifest() -> int:
    mf = json.loads((RESULTS / "SHA256_MANIFEST_112A.json").read_text(encoding="utf-8"))
    ok = failed = 0
    for rec in mf["files"]:
        fp = RESULTS / rec["path"]
        if fp.is_file() and hashlib.sha256(fp.read_bytes()).hexdigest() == rec["sha256"]:
            ok += 1
        else:
            failed += 1
            print(f"FAILED: {rec['path']}")
    print(f"[Suite 112A-R2] Manifest verify: {ok} OK, {failed} FAILED (schema={mf.get('schema')})")
    return 0 if failed == 0 else 1


def print_summary() -> int:
    ae = json.loads((RESULTS / "ledger" / "112AvAE_nnsledger_summary.json").read_text(encoding="utf-8"))
    print(json.dumps({
        "suite": "112A-R2",
        "n_studies": len(ae["study_grades"]),
        "n_hypotheses": len(ae["hypotheses_24"]),
        "total_ledger_cells": ae["total_ledger_cells"],
        "rigor_grade_counts": ae["rigor_grade_counts"],
        "verdict_counts": ae["verdict_counts"],
    }, indent=2, allow_nan=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify, summarize, or run Programme EC-2026 Suite 112A-R2")
    ap.add_argument("mode", nargs="?", choices=["verify", "summary", "run"], default="summary")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--summary", action="store_true")
    args = ap.parse_args()
    if args.verify or args.mode == "verify":
        return verify_manifest()
    if args.summary or args.mode == "summary":
        return print_summary()
    from enter_conjectures.suite_112a import (
        run_track0_and_track3,
        run_track1_genetics,
        run_track2_and_track5,
        run_track4_and_track6,
        run_track7_and_figures,
    )
    for mod in (run_track0_and_track3, run_track1_genetics, run_track2_and_track5, run_track4_and_track6, run_track7_and_figures):
        if hasattr(mod, "main"):
            mod.main()
    return verify_manifest()


if __name__ == "__main__":
    raise SystemExit(main())
