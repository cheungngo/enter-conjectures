#!/usr/bin/env python3
"""
Master Runner for Programme EC-2026 Suite rOnc_R1 (rOnc000 - rOnc020, 21 Studies).
Executes Wave 1 (rOnc000-rOnc010), Wave 2 (rOnc011-rOnc020),
8 publication-grade 300-DPI PNG+SVG figures, schema-validated ENTER-KIS 2.0 JSONL/GraphML/SQLite exports,
and cryptographic ENTER_SHA256_MANIFEST.json.
Zero hardcoded container paths and zero bare assert statements.
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path
from typing import Any, Dict, List

from .core_io import CohortStore, resolve_paths, wire_enter_genomics
from .figures_and_manifest import build_master_summary_and_sha256_manifest, generate_all_figures
from .studies_w1 import (
    run_ronc000,
    run_ronc001,
    run_ronc002,
    run_ronc003,
    run_ronc004,
    run_ronc005,
    run_ronc006,
    run_ronc007,
    run_ronc008,
    run_ronc009,
    run_ronc010,
)
from .studies_w2 import (
    run_ronc011,
    run_ronc012,
    run_ronc013,
    run_ronc014,
    run_ronc015,
    run_ronc016,
    run_ronc017,
    run_ronc018,
    run_ronc019,
    run_ronc020,
)


def execute_suite(
    cache_dir: Path | None = None,
    out_dir: Path | None = None,
    eg_root: Path | None = None,
) -> Dict[str, Any]:
    paths = resolve_paths()
    c_dir = cache_dir or paths["cache_dir"]
    o_dir = out_dir or paths["out_dir"]
    o_dir.mkdir(parents=True, exist_ok=True)

    eg = wire_enter_genomics(eg_root or paths["eg_root"])
    store = CohortStore(c_dir)

    runners_0_to_19 = [
        run_ronc000, run_ronc001, run_ronc002, run_ronc003, run_ronc004,
        run_ronc005, run_ronc006, run_ronc007, run_ronc008, run_ronc009,
        run_ronc010, run_ronc011, run_ronc012, run_ronc013, run_ronc014,
        run_ronc015, run_ronc016, run_ronc017, run_ronc018, run_ronc019,
    ]
    completed: List[Dict[str, Any]] = []
    for fn in runners_0_to_19:
        t_s = time.time()
        res = fn(store, eg, o_dir)
        completed.append(res)
        print(f"  [PASS] {res['study_id']} ({time.time() - t_s:.1f}s) [{res['finding_tier']}]: {res['verdict'][:120]}...")

    t_20 = time.time()
    res20 = run_ronc020(store, eg, o_dir, completed)
    completed.append(res20)
    print(f"  [PASS] {res20['study_id']} ({time.time() - t_20:.1f}s) [{res20['finding_tier']}]: {res20['verdict'][:120]}...")

    figs = generate_all_figures(o_dir)
    print(f"  [PASS] Generated {len(figs)} PNG/SVG figure files.")
    manifest = build_master_summary_and_sha256_manifest(completed, figs, eg, o_dir)
    print(f"  [PASS] Sealed ENTER_SHA256_MANIFEST.json ({manifest['n_files']} files, tree={manifest['tree_digest_sha256'][:16]}...).")
    return {"studies": completed, "figures": figs, "manifest": manifest}


def main() -> int:
    ap = argparse.ArgumentParser(description="Execute 21-study Programme EC-2026 Suite rOnc_R1 (rOnc000-rOnc020)")
    ap.add_argument("--cache-dir", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--eg-root", type=Path, default=None)
    args = ap.parse_args()
    t0 = time.time()
    execute_suite(cache_dir=args.cache_dir, out_dir=args.out_dir, eg_root=args.eg_root)
    print(f"[SUITE rOnc_R1 21/21 STUDIES COMPLETE in {time.time() - t0:.1f}s]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
