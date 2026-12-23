#!/usr/bin/env python3
"""Suite 110H (110H-R1) — Master Runner for all 36 Live Studies (110HvA–110HvAJ)."""
from __future__ import annotations

import argparse
import inspect
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_110h.config import ALL_36_STUDY_IDS
from enter_conjectures.suite_110h.track1_governance import run_110hva, run_110hvb, run_110hvc
from enter_conjectures.suite_110h.track2_functional_mito import (
    run_110hvd, run_110hve, run_110hvf, run_110hvg, run_110hvh,
)
from enter_conjectures.suite_110h.track3_tdp43_rna import (
    run_110hvi, run_110hvj, run_110hvk, run_110hvl, run_110hvm,
)
from enter_conjectures.suite_110h.track4_spatial_glia import (
    run_110hvn, run_110hvo, run_110hvp, run_110hvq, run_110hvr,
)
from enter_conjectures.suite_110h.track5_genetics import (
    run_110hvs, run_110hvt, run_110hvu, run_110hvv, run_110hvw,
)
from enter_conjectures.suite_110h.track6_peripheral_proteomics import (
    run_110hvx, run_110hvy, run_110hvz, run_110hvaa, run_110hvab,
)
from enter_conjectures.suite_110h.track7_translation import (
    run_110HvAC, run_110HvAD, run_110HvAE, run_110HvAF,
)
from enter_conjectures.suite_110h.track8_synthesis import (
    run_110HvAG, run_110HvAH, run_110HvAI, run_110HvAJ,
)

RUNNER_MAP = {
    "110HvA": run_110hva, "110HvB": run_110hvb, "110HvC": run_110hvc,
    "110HvD": run_110hvd, "110HvE": run_110hve, "110HvF": run_110hvf,
    "110HvG": run_110hvg, "110HvH": run_110hvh, "110HvI": run_110hvi,
    "110HvJ": run_110hvj, "110HvK": run_110hvk, "110HvL": run_110hvl,
    "110HvM": run_110hvm, "110HvN": run_110hvn, "110HvO": run_110hvo,
    "110HvP": run_110hvp, "110HvQ": run_110hvq, "110HvR": run_110hvr,
    "110HvS": run_110hvs, "110HvT": run_110hvt, "110HvU": run_110hvu,
    "110HvV": run_110hvv, "110HvW": run_110hvw, "110HvX": run_110hvx,
    "110HvY": run_110hvy, "110HvZ": run_110hvz, "110HvAA": run_110hvaa,
    "110HvAB": run_110hvab, "110HvAC": run_110HvAC, "110HvAD": run_110HvAD,
    "110HvAE": run_110HvAE, "110HvAF": run_110HvAF, "110HvAG": run_110HvAG,
    "110HvAH": run_110HvAH, "110HvAI": run_110HvAI, "110HvAJ": run_110HvAJ,
}




def _verify_manifests(results_root: Path) -> int:
    import hashlib, json
    m256 = json.loads((results_root / "SHA256_MANIFEST_110H.json").read_text(encoding="utf-8"))
    ok = failed = 0
    for rel, meta in m256["files"].items():
        fp = results_root / rel
        if fp.is_file() and hashlib.sha256(fp.read_bytes()).hexdigest() == meta["sha256"]:
            ok += 1
        else:
            failed += 1
            print(f"FAILED: {rel}")
    print(f"[Suite 110H-R1] Manifest verify: {ok} OK, {failed} FAILED (schema={m256.get('schema')})")
    return 0 if failed == 0 else 1


def _print_summary(results_root: Path) -> int:
    import json
    ms = json.loads((results_root / "110H_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    print(json.dumps({
        "suite": ms["suite_revision"],
        "n_studies": ms["n_studies_completed"],
        "mean_axis_a": ms["mean_axis_a_score"],
        "verdict_distribution": ms["verdict_distribution"],
        "evidence_tier_distribution": ms["evidence_tier_distribution"],
        "atlas_cells": ms["atlas_summary"].get("total_cells", 1400),
    }, indent=2, allow_nan=False))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Run Suite 110H (110HvA–110HvAJ)")
    ap.add_argument("--results-dir", default=str(ROOT / "results" / "110H"))
    ap.add_argument("--from-study", default=None, help="Resume starting at this study_id")
    ap.add_argument("mode", nargs="?", choices=["run", "verify", "summary"], default=None)
    ap.add_argument("--verify", action="store_true", help="Verify dual-schema SHA-256 manifest")
    ap.add_argument("--summary", action="store_true", help="Print sealed Suite 110H-R1 summary JSON")
    ap.add_argument("--only", nargs="*", default=None, help="Run only specific study_ids")
    args = ap.parse_args()

    results_root = Path(args.results_dir)
    if args.verify or args.mode == 'verify':
        return _verify_manifests(results_root)
    if args.summary or args.mode == 'summary':
        return _print_summary(results_root)
    results_root.mkdir(parents=True, exist_ok=True)

    if args.only:
        queue = [s for s in ALL_36_STUDY_IDS if s in set(args.only)]
    elif args.from_study:
        idx = ALL_36_STUDY_IDS.index(args.from_study)
        queue = list(ALL_36_STUDY_IDS[idx:])
    else:
        queue = list(ALL_36_STUDY_IDS)

    t0_all = time.time()
    for sid in queue:
        fn = RUNNER_MAP[sid]
        t0 = time.time()
        print(f"=== Running {sid} ===", flush=True)
        sig = inspect.signature(fn)
        res = fn(results_root) if len(sig.parameters) >= 1 else fn()
        dt = time.time() - t0
        a_score = res.get("two_axis_grade", {}).get("axis_a_execution_rigor_0_100", "?")
        b_tier = res.get("two_axis_grade", {}).get("axis_b_scientific_evidence_tier", "?")
        verdict = res.get("two_axis_grade", {}).get("scientific_verdict", "?")
        print(f"[OK] {sid} ({dt:.1f}s) | Axis A={a_score}/100 | {b_tier} / {verdict}", flush=True)

    print(f"\nCompleted {len(queue)} studies in {time.time() - t0_all:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
