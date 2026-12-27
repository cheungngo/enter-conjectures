#!/usr/bin/env python3
"""
End-to-End Orchestrator for Wave 3 Programme EC-2026 Suite rOnc_W3_R1 (rOnc041 - rOnc060),
unifying all 61 studies (rOnc000 - rOnc060) across all 15 oncology tracks (Tracks A-O).
Zero hardcoded container paths and zero bare assert statements.
"""
from __future__ import annotations

import os
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List

from .core_io import resolve_paths, wire_enter_genomics
from .figures_and_manifest_w3 import build_w3_master_summary_and_sha256_manifest, generate_all_w3_figures
from .studies_w5 import (
    Wave3Store,
    run_ronc041,
    run_ronc042,
    run_ronc043,
    run_ronc044,
    run_ronc045,
    run_ronc046,
    run_ronc047,
    run_ronc048,
    run_ronc049,
    run_ronc050,
)
from .studies_w6 import (
    run_ronc051,
    run_ronc052,
    run_ronc053,
    run_ronc054,
    run_ronc055,
    run_ronc056,
    run_ronc057,
    run_ronc058,
    run_ronc059,
    run_ronc060,
)


def execute_wave3_suite() -> Dict[str, Any]:
    t0 = time.time()
    paths = resolve_paths()
    tmp_root = Path(tempfile.gettempdir())
    w2_cache = Path(os.environ.get("RONC_W2_CACHE_DIR", str(tmp_root / "ronc_w2_cache")))
    w3_cache = Path(os.environ.get("RONC_W3_CACHE_DIR", str(tmp_root / "ronc_w3_cache")))
    w3_out = Path(os.environ.get("RONC_W3_OUT_DIR", str(Path.cwd() / "rOnc_W3_Results")))
    w1_out = Path(os.environ.get("RONC_W1_OUT_DIR", str(Path.cwd() / "rOnc_R1_Results")))
    w2_out = Path(os.environ.get("RONC_W2_OUT_DIR", str(Path.cwd() / "rOnc_W2_Results")))

    for sub in ("studies", "tables", "figures"):
        (w3_out / sub).mkdir(parents=True, exist_ok=True)

    eg = wire_enter_genomics(paths["eg_root"])
    store = Wave3Store(w3_cache_dir=w3_cache, w2_cache_dir=w2_cache, base_cache_dir=paths["cache_dir"])

    runners = [
        ("rOnc041", run_ronc041),
        ("rOnc042", run_ronc042),
        ("rOnc043", run_ronc043),
        ("rOnc044", run_ronc044),
        ("rOnc045", run_ronc045),
        ("rOnc046", run_ronc046),
        ("rOnc047", run_ronc047),
        ("rOnc048", run_ronc048),
        ("rOnc049", run_ronc049),
        ("rOnc050", run_ronc050),
        ("rOnc051", run_ronc051),
        ("rOnc052", run_ronc052),
        ("rOnc053", run_ronc053),
        ("rOnc054", run_ronc054),
        ("rOnc055", run_ronc055),
        ("rOnc056", run_ronc056),
        ("rOnc057", run_ronc057),
        ("rOnc058", run_ronc058),
        ("rOnc059", run_ronc059),
    ]

    completed_w3: List[Dict[str, Any]] = []
    for sid, fn in runners:
        ts = time.time()
        res = fn(store, eg, w3_out)
        completed_w3.append(res)
        print(f"[{sid}] {res['rigor_tier']} | {res['finding_tier']} ({time.time() - ts:.2f}s) -> {res['verdict'][:118]}...", flush=True)

    ts60 = time.time()
    res60 = run_ronc060(
        store=store,
        eg=eg,
        w3_prior_studies=completed_w3,
        ec_root=paths["ec_root"],
        w1_results_dir=w1_out,
        w2_results_dir=w2_out,
        out_dir=w3_out,
    )
    completed_w3.append(res60)
    print(f"[rOnc060] {res60['rigor_tier']} | {res60['finding_tier']} ({time.time() - ts60:.2f}s) -> {res60['verdict'][:118]}...", flush=True)

    figs = generate_all_w3_figures(w3_out)
    manifest = build_w3_master_summary_and_sha256_manifest(completed_w3, figs, eg, w3_out)
    print(
        f"[SUITE rOnc_W3_R1 COMPLETE] 20/20 Wave-3 studies ({res60['unified_total_studies_n']}/61 unified), "
        f"{len(figs)} figure files, {manifest['n_files']} hashed files, tree_sha256={manifest['tree_digest_sha256']} "
        f"in {time.time() - t0:.2f}s",
        flush=True,
    )
    return {"studies": completed_w3, "figures": figs, "manifest": manifest}


if __name__ == "__main__":
    execute_wave3_suite()
