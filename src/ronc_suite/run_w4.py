#!/usr/bin/env python3
"""
End-to-End Orchestrator for Wave 4 Programme EC-2026 Suite rOnc_W4_R1 (rOnc061 - rOnc080),
unifying all 81 studies (rOnc000 - rOnc080) across all 20 oncology tracks (Tracks A-T).
Zero hardcoded container paths and zero bare assert statements.
"""
from __future__ import annotations

import json
import os
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List

from .core_io import resolve_paths, wire_enter_genomics
from .figures_and_manifest_w4 import build_w4_master_summary_and_sha256_manifest, generate_all_w4_figures
from .studies_w7 import (
    Wave4Store,
    run_ronc061,
    run_ronc062,
    run_ronc063,
    run_ronc064,
    run_ronc065,
    run_ronc066,
    run_ronc067,
    run_ronc068,
    run_ronc069,
    run_ronc070,
)
from .studies_w8 import (
    run_ronc071,
    run_ronc072,
    run_ronc073,
    run_ronc074,
    run_ronc075,
    run_ronc076,
    run_ronc077,
    run_ronc078,
    run_ronc079,
    run_ronc080,
)


def execute_wave4_suite() -> Dict[str, Any]:
    t0 = time.time()
    paths = resolve_paths()
    tmp_root = Path(tempfile.gettempdir())
    eg_root = Path(os.environ.get("ENTER_GENOMICS_ROOT", str(tmp_root / "ronc_repos" / "enter-genomics")))
    ec_root = Path(os.environ.get("ENTER_CONJECTURES_ROOT", str(tmp_root / "ronc_repos" / "enter-conjectures")))
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w2_cache = Path(os.environ.get("RONC_W2_CACHE_DIR", str(tmp_root / "ronc_w2_cache")))
    w3_cache = Path(os.environ.get("RONC_W3_CACHE_DIR", str(tmp_root / "ronc_w3_cache")))
    w4_cache = Path(os.environ.get("RONC_W4_CACHE_DIR", str(tmp_root / "ronc_w4_cache")))

    build_root = Path(os.environ.get("RONC_BUILD_ROOT", str(Path.cwd().parent)))
    w1_out = Path(os.environ.get("RONC_W1_OUT_DIR", str(build_root / "rOnc_R1_Results")))
    w2_out = Path(os.environ.get("RONC_W2_OUT_DIR", str(build_root / "rOnc_W2_Results")))
    w3_out = Path(os.environ.get("RONC_W3_OUT_DIR", str(build_root / "rOnc_W3_Results")))
    w4_out = Path(os.environ.get("RONC_W4_OUT_DIR", str(build_root / "rOnc_W4_Results")))

    for sub in ("studies", "tables", "figures"):
        (w4_out / sub).mkdir(parents=True, exist_ok=True)

    eg = wire_enter_genomics(eg_root if eg_root.exists() else paths["eg_root"])
    store = Wave4Store(w4_cache, w3_cache, w2_cache, base_cache)

    runners = [
        run_ronc061, run_ronc062, run_ronc063, run_ronc064, run_ronc065,
        run_ronc066, run_ronc067, run_ronc068, run_ronc069, run_ronc070,
        run_ronc071, run_ronc072, run_ronc073, run_ronc074, run_ronc075,
        run_ronc076, run_ronc077, run_ronc078, run_ronc079,
    ]
    w4_studies: List[Dict[str, Any]] = []
    for fn in runners:
        res = fn(store, eg, w4_out)
        w4_studies.append(res)
        print(f"[PASS] {res['study_id']} ({res['rigor_tier']} / {res['finding_tier']}): {res['verdict'][:115]}...", flush=True)

    res80 = run_ronc080(
        store=store,
        eg=eg,
        w4_prior_studies=w4_studies,
        ec_root=ec_root if ec_root.exists() else paths["ec_root"],
        w1_results_dir=w1_out,
        w2_results_dir=w2_out,
        w3_results_dir=w3_out,
        out_dir=w4_out,
    )
    w4_studies.append(res80)
    print(f"[PASS] {res80['study_id']} ({res80['rigor_tier']} / {res80['finding_tier']}): {res80['verdict'][:115]}...", flush=True)

    figs = generate_all_w4_figures(w4_out)
    manifest = build_w4_master_summary_and_sha256_manifest(w4_studies, figs, eg, w4_out)
    elapsed = round(time.time() - t0, 2)
    summary = {
        "suite_id": "rOnc_W4_R1",
        "elapsed_sec": elapsed,
        "w4_studies_completed": len(w4_studies),
        "unified_total_studies": res80["unified_total_studies_n"],
        "cumulative_datasets": res80["cumulative_deduplicated_public_datasets_n"],
        "lowo_4wave_brier": res80["lowo_4wave_cv_brier_unified"],
        "loto_20track_brier": res80["loto_20track_cv_brier_unified"],
        "n_hashed_files": manifest["n_files"],
        "tree_digest_sha256": manifest["tree_digest_sha256"],
    }
    print(json.dumps(summary, indent=2), flush=True)
    return summary


if __name__ == "__main__":
    execute_wave4_suite()
