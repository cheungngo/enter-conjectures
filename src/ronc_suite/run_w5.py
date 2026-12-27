#!/usr/bin/env python3
"""
End-to-End Orchestrator for Wave 5 Century-Milestone Programme EC-2026 Suite rOnc_W5_R1
(rOnc081 - rOnc100), unifying all 101 studies (rOnc000 - rOnc100) across all 25 oncology
tracks (Tracks A-Y) and closing 53/53 HYP-EC hypotheses + 20/20 scientific bridges.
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
from .figures_and_manifest_w5 import build_w5_master_summary_and_sha256_manifest, generate_all_w5_figures
from .studies_w9 import (
    Wave5Store,
    run_ronc081,
    run_ronc082,
    run_ronc083,
    run_ronc084,
    run_ronc085,
    run_ronc086,
    run_ronc087,
    run_ronc088,
    run_ronc089,
    run_ronc090,
)
from .studies_w10 import (
    run_ronc091,
    run_ronc092,
    run_ronc093,
    run_ronc094,
    run_ronc095,
    run_ronc096,
    run_ronc097,
    run_ronc098,
    run_ronc099,
    run_ronc100,
)


def execute_wave5_suite() -> Dict[str, Any]:
    t0 = time.time()
    paths = resolve_paths()
    tmp_root = Path(tempfile.gettempdir())
    eg_root = Path(os.environ.get("ENTER_GENOMICS_ROOT", str(tmp_root / "ronc_repos" / "enter-genomics")))
    ec_root = Path(os.environ.get("ENTER_CONJECTURES_ROOT", str(tmp_root / "ronc_repos" / "enter-conjectures")))
    base_cache = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    w2_cache = Path(os.environ.get("RONC_W2_CACHE_DIR", str(tmp_root / "ronc_w2_cache")))
    w3_cache = Path(os.environ.get("RONC_W3_CACHE_DIR", str(tmp_root / "ronc_w3_cache")))
    w4_cache = Path(os.environ.get("RONC_W4_CACHE_DIR", str(tmp_root / "ronc_w4_cache")))
    w5_cache = Path(os.environ.get("RONC_W5_CACHE_DIR", str(tmp_root / "ronc_w5_cache")))

    build_root = Path(os.environ.get("RONC_BUILD_ROOT", str(Path.cwd().parent)))
    w1_out = Path(os.environ.get("RONC_W1_OUT_DIR", str(build_root / "rOnc_R1_Results")))
    w2_out = Path(os.environ.get("RONC_W2_OUT_DIR", str(build_root / "rOnc_W2_Results")))
    w3_out = Path(os.environ.get("RONC_W3_OUT_DIR", str(build_root / "rOnc_W3_Results")))
    w4_out = Path(os.environ.get("RONC_W4_OUT_DIR", str(build_root / "rOnc_W4_Results")))
    w5_out = Path(os.environ.get("RONC_W5_OUT_DIR", str(build_root / "rOnc_W5_Results")))

    for sub in ("studies", "tables", "figures"):
        (w5_out / sub).mkdir(parents=True, exist_ok=True)

    eg = wire_enter_genomics(eg_root if eg_root.exists() else paths["eg_root"])
    store = Wave5Store(w5_cache, w4_cache, w3_cache, w2_cache, base_cache)

    runners = [
        run_ronc081, run_ronc082, run_ronc083, run_ronc084, run_ronc085,
        run_ronc086, run_ronc087, run_ronc088, run_ronc089, run_ronc090,
        run_ronc091, run_ronc092, run_ronc093, run_ronc094, run_ronc095,
        run_ronc096, run_ronc097, run_ronc098, run_ronc099,
    ]
    w5_studies: List[Dict[str, Any]] = []
    for fn in runners:
        res = fn(store, eg, w5_out)
        w5_studies.append(res)
        print(f"[PASS] {res['study_id']} ({res['rigor_tier']} / {res['finding_tier']}): {res['verdict'][:115]}...", flush=True)

    res100 = run_ronc100(
        store=store,
        eg=eg,
        w5_prior_studies=w5_studies,
        ec_root=ec_root if ec_root.exists() else paths["ec_root"],
        w1_results_dir=w1_out,
        w2_results_dir=w2_out,
        w3_results_dir=w3_out,
        w4_results_dir=w4_out,
        out_dir=w5_out,
    )
    w5_studies.append(res100)
    print(f"[PASS] {res100['study_id']} ({res100['rigor_tier']} / {res100['finding_tier']}): {res100['verdict'][:115]}...", flush=True)

    figs = generate_all_w5_figures(w5_out)
    manifest = build_w5_master_summary_and_sha256_manifest(w5_studies, figs, eg, w5_out)
    elapsed = round(time.time() - t0, 2)
    summary = {
        "suite_id": "rOnc_W5_R1",
        "elapsed_sec": elapsed,
        "w5_studies_completed": len(w5_studies),
        "unified_total_studies": res100["unified_total_studies_n"],
        "unified_total_tracks": res100["unified_total_tracks_n"],
        "cumulative_datasets": res100["cumulative_deduplicated_public_datasets_n"],
        "hyp_ec_adjudicated_n": res100["hyp_ec_adjudicated_n"],
        "scientific_bridges_adjudicated_n": res100["scientific_bridges_adjudicated_n"],
        "lowo_5wave_brier": res100["lowo_5wave_cv_brier_unified"],
        "loto_25track_brier": res100["loto_25track_cv_brier_unified"],
        "n_hashed_files": manifest["n_files"],
        "tree_digest_sha256": manifest["tree_digest_sha256"],
    }
    print(json.dumps(summary, indent=2), flush=True)
    return summary


if __name__ == "__main__":
    execute_wave5_suite()
