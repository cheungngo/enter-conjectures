#!/usr/bin/env python3
"""
End-to-End Orchestrator for Wave 2 Programme EC-2026 Suite rOnc_W2_R1 (rOnc021 - rOnc040),
unifying all 41 studies (rOnc000 - rOnc040).
Zero hardcoded container paths and zero bare assert statements.
"""
from __future__ import annotations

import os
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List

from .core_io import resolve_paths, wire_enter_genomics
from .figures_and_manifest_w2 import build_w2_master_summary_and_sha256_manifest, generate_all_w2_figures
from .studies_w3 import (
    Wave2Store,
    run_ronc021,
    run_ronc022,
    run_ronc023,
    run_ronc024,
    run_ronc025,
    run_ronc026,
    run_ronc027,
    run_ronc028,
    run_ronc029,
    run_ronc030,
)
from .studies_w4 import (
    run_ronc031,
    run_ronc032,
    run_ronc033,
    run_ronc034,
    run_ronc035,
    run_ronc036,
    run_ronc037,
    run_ronc038,
    run_ronc039,
    run_ronc040,
)


def execute_wave2_suite() -> Dict[str, Any]:
    t0 = time.time()
    paths = resolve_paths()
    tmp_root = Path(tempfile.gettempdir())
    w2_cache = Path(os.environ.get("RONC_W2_CACHE_DIR", str(tmp_root / "ronc_w2_cache")))
    w2_out = Path(os.environ.get("RONC_W2_OUT_DIR", str(Path.cwd() / "rOnc_W2_Results")))
    w1_out_env = os.environ.get("RONC_W1_OUT_DIR", "")
    w1_out = Path(w1_out_env) if w1_out_env else (paths["out_dir"] if paths["out_dir"].exists() else None)

    for sub in ("studies", "tables", "figures"):
        (w2_out / sub).mkdir(parents=True, exist_ok=True)

    eg = wire_enter_genomics(paths["eg_root"])
    store = Wave2Store(w2_cache_dir=w2_cache, base_cache_dir=paths["cache_dir"])

    runners = [
        ("rOnc021", run_ronc021),
        ("rOnc022", run_ronc022),
        ("rOnc023", run_ronc023),
        ("rOnc024", run_ronc024),
        ("rOnc025", run_ronc025),
        ("rOnc026", run_ronc026),
        ("rOnc027", run_ronc027),
        ("rOnc028", run_ronc028),
        ("rOnc029", run_ronc029),
        ("rOnc030", run_ronc030),
        ("rOnc031", run_ronc031),
        ("rOnc032", run_ronc032),
        ("rOnc033", run_ronc033),
        ("rOnc034", run_ronc034),
        ("rOnc035", run_ronc035),
        ("rOnc036", run_ronc036),
        ("rOnc037", run_ronc037),
        ("rOnc038", run_ronc038),
        ("rOnc039", run_ronc039),
    ]

    completed_w2: List[Dict[str, Any]] = []
    for sid, fn in runners:
        ts = time.time()
        res = fn(store, eg, w2_out)
        completed_w2.append(res)
        print(f"[{sid}] {res['rigor_tier']} | {res['finding_tier']} ({time.time() - ts:.2f}s) -> {res['verdict'][:115]}...")

    ts40 = time.time()
    res40 = run_ronc040(completed_w2, store, eg, paths["ec_root"], w1_out, w2_out)
    completed_w2.append(res40)
    print(f"[rOnc040] {res40['rigor_tier']} | {res40['finding_tier']} ({time.time() - ts40:.2f}s) -> {res40['verdict'][:115]}...")

    figs = generate_all_w2_figures(w2_out)
    manifest = build_w2_master_summary_and_sha256_manifest(completed_w2, figs, eg, w2_out)
    print(
        f"[SUITE rOnc_W2_R1 COMPLETE] 20/20 Wave-2 studies ({res40['unified_total_studies_n']}/41 unified), "
        f"{len(figs)} figure files, {manifest['n_files']} hashed files, tree_sha256={manifest['tree_digest_sha256']} "
        f"in {time.time() - t0:.2f}s"
    )
    return {"studies": completed_w2, "figures": figs, "manifest": manifest}


if __name__ == "__main__":
    execute_wave2_suite()
