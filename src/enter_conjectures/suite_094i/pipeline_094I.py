"""Master 13-Study Pipeline Orchestrator for Programme 094I under ENTER-SIS 4.4."""
from __future__ import annotations

import pathlib
import time
from typing import Any, Dict, Optional

from .figures import generate_all_figures
from .governance import (
    GOVERNANCE_INVARIANTS,
    build_sha256_manifest,
    resolve_094i_paths,
    utc_now_iso,
    write_strict_json,
)
from .phase1_foundation import run_094Iv0, run_094IvA, run_094IvB, run_094IvC
from .phase2_genetics import run_094IvD, run_094IvE, run_094IvF, run_094IvG
from .phase3_systems import run_094IvH, run_094IvI, run_094IvJ, run_094IvK, run_094IvL


def run_programme_094i(
    repo_root: pathlib.Path,
    cache_dir: Optional[pathlib.Path] = None,
    out_dir: Optional[pathlib.Path] = None,
    enable_stage2: bool = False,
    mount_drive: bool = False,
) -> Dict[str, Any]:
    """Execute all 13 studies (094Iv0 + 094IvA-094IvL), figures, witness, and SHA-256 manifest."""
    c_dir, o_dir, paths = resolve_094i_paths(
        cache_dir=str(cache_dir) if cache_dir else None,
        out_dir=str(out_dir) if out_dir else None,
    )
    cfg_dir = repo_root / "configs"
    o_dir.mkdir(parents=True, exist_ok=True)
    studies_dir = o_dir / "studies"
    studies_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = o_dir / "figures"

    t0 = time.time()
    all_results: Dict[str, Any] = {}
    timings: Dict[str, float] = {}

    def _run_step(sid: str, fn, *args, **kwargs):
        ts = time.time()
        print(f"[094I] Running {sid} ...", flush=True)
        res = fn(*args, **kwargs)
        elapsed = round(time.time() - ts, 2)
        timings[sid] = elapsed
        all_results[sid] = res
        write_strict_json(studies_dir / f"{sid}_results.json", res)
        gr = res.get("grade", {})
        print(
            f"[094I] Done {sid} in {elapsed}s -> {gr.get('execution_grade', '?')} / {gr.get('evidence_grade', '?')}",
            flush=True,
        )
        return res

    # Phase 1: Foundation & Transcriptomics
    _run_step("094Iv0", run_094Iv0, c_dir, cfg_dir, enable_stage2=enable_stage2)
    _run_step("094IvA", run_094IvA, c_dir, cfg_dir, enable_stage2=enable_stage2)
    _run_step("094IvB", run_094IvB, c_dir, cfg_dir, enable_stage2=enable_stage2)
    _run_step("094IvC", run_094IvC, c_dir, cfg_dir)

    # Phase 2: Causal Genetics, Neurocardiac, Neurodegeneration & Ancestry
    _run_step("094IvD", run_094IvD, c_dir, cfg_dir, enable_stage2=enable_stage2)
    _run_step("094IvE", run_094IvE, c_dir, cfg_dir, enable_stage2=enable_stage2)
    _run_step("094IvF", run_094IvF, c_dir, cfg_dir, enable_stage2=enable_stage2)
    _run_step("094IvG", run_094IvG, c_dir, cfg_dir, enable_stage2=enable_stage2)

    # Phase 3: Bioenergetics, Longitudinal Reversal, Cell-Type Attenuation, Pharmacovigilance & Governance
    _run_step("094IvH", run_094IvH, c_dir, cfg_dir)
    _run_step("094IvI", run_094IvI, c_dir, cfg_dir)
    _run_step("094IvJ", run_094IvJ, c_dir, cfg_dir, enable_stage2=enable_stage2)
    _run_step("094IvK", run_094IvK, c_dir, cfg_dir)
    _run_step("094IvL", run_094IvL, c_dir, cfg_dir, o_dir, all_results)

    # Figures
    print("[094I] Generating 300-DPI figures ...", flush=True)
    figs = generate_all_figures(all_results, fig_dir)

    total_sec = round(time.time() - t0, 2)
    witness = {
        "programme": "094I",
        "version": "2.0.0",
        "completed_utc": utc_now_iso(),
        "total_runtime_seconds": total_sec,
        "governance": GOVERNANCE_INVARIANTS,
        "enable_stage2_heavy_archives": enable_stage2,
        "paths_used": {k: str(v) for k, v in paths.items()},
        "study_timings_seconds": timings,
        "figures_generated": figs,
        "study_grades": {
            sid: {
                "execution_grade": res.get("grade", {}).get("execution_grade"),
                "evidence_grade": res.get("grade", {}).get("evidence_grade"),
            }
            for sid, res in all_results.items()
        },
    }
    write_strict_json(o_dir / "094I_EXECUTION_WITNESS.json", witness)
    write_strict_json(o_dir / "094I_ALL_STUDIES_COMBINED.json", all_results)

    # SHA-256 manifest over all outputs
    build_sha256_manifest(o_dir, o_dir / "SHA256_MANIFEST_094I.json")
    print(f"[094I] Programme 094I complete in {total_sec}s. Figures: {len(figs)}", flush=True)
    return {"witness": witness, "results": all_results}
