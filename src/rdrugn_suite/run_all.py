#!/usr/bin/env python3
"""
Master Runner for Programme EC-2026 Suite rDrugN (rDrugN000 - rDrugN020, 21 Studies).
Executes Wave 1 (rDrugN000-rDrugN010), Wave 2 (rDrugN011-rDrugN020),
8 publication-grade 300-DPI PNG+SVG figures, schema-validated JSONL/GraphML exports,
and cryptographic ENTER_SHA256_MANIFEST.json.
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path
from typing import Dict, List

from .core_io import CohortStore, resolve_paths, wire_enter_genomics
from .figures_and_manifest import build_master_summary_and_sha256_manifest, generate_all_figures
from .studies_w1 import (
    run_rdrugn000,
    run_rdrugn001,
    run_rdrugn002,
    run_rdrugn003,
    run_rdrugn004,
    run_rdrugn005,
    run_rdrugn006,
    run_rdrugn007,
    run_rdrugn008,
    run_rdrugn009,
    run_rdrugn010,
)
from .studies_w2 import (
    run_rdrugn011,
    run_rdrugn012,
    run_rdrugn013,
    run_rdrugn014,
    run_rdrugn015,
    run_rdrugn016,
    run_rdrugn017,
    run_rdrugn018,
    run_rdrugn019,
    run_rdrugn020,
)


def execute_suite(cache_dir: Path | None = None, out_dir: Path | None = None, eg_root: Path | None = None) -> Dict[str, object]:
    paths = resolve_paths()
    c_dir = cache_dir or paths["cache_dir"]
    o_dir = out_dir or paths["out_dir"]
    o_dir.mkdir(parents=True, exist_ok=True)

    eg = wire_enter_genomics(eg_root or paths["eg_root"])
    store = CohortStore(c_dir)

    runners_0_to_19 = [
        run_rdrugn000, run_rdrugn001, run_rdrugn002, run_rdrugn003, run_rdrugn004,
        run_rdrugn005, run_rdrugn006, run_rdrugn007, run_rdrugn008, run_rdrugn009,
        run_rdrugn010, run_rdrugn011, run_rdrugn012, run_rdrugn013, run_rdrugn014,
        run_rdrugn015, run_rdrugn016, run_rdrugn017, run_rdrugn018, run_rdrugn019,
    ]
    completed: List[Dict[str, object]] = []
    for fn in runners_0_to_19:
        t_s = time.time()
        res = fn(store, eg, o_dir)
        completed.append(res)
        print(f"  [PASS] {res['study_id']} ({time.time() - t_s:.1f}s): {res['verdict'][:115]}...")

    t_20 = time.time()
    res20 = run_rdrugn020(store, eg, o_dir, completed)
    completed.append(res20)
    print(f"  [PASS] {res20['study_id']} ({time.time() - t_20:.1f}s): {res20['verdict'][:115]}...")

    figs = generate_all_figures(o_dir)
    print(f"  [PASS] Generated {len(figs)} PNG/SVG figure files.")
    manifest = build_master_summary_and_sha256_manifest(completed, figs, eg, o_dir)
    print(f"  [PASS] Sealed ENTER_SHA256_MANIFEST.json ({manifest['n_files']} files, tree={manifest['tree_digest_sha256'][:16]}...).")
    return {"studies": completed, "figures": figs, "manifest": manifest}


def main() -> int:
    ap = argparse.ArgumentParser(description="Execute 21-study Programme EC-2026 Suite rDrugN (rDrugN000-rDrugN020)")
    ap.add_argument("--cache-dir", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--eg-root", type=Path, default=None)
    args = ap.parse_args()
    t0 = time.time()
    execute_suite(cache_dir=args.cache_dir, out_dir=args.out_dir, eg_root=args.eg_root)
    print(f"[SUITE rDrugN_R1 21/21 STUDIES COMPLETE in {time.time() - t0:.1f}s]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
