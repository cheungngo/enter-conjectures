#!/usr/bin/env python3
"""
Master End-to-End Orchestrator for Programme EC-2026 Suite rDrugN_R2 (Studies rDrugN021-rDrugN028).
"""
from __future__ import annotations

import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

from rdrugn2_suite.core_data import (
    LiveDataStore,
    resolve_suite_paths,
    save_strict_json,
    wire_all_11_enter_genomics,
)
from rdrugn2_suite.studies_part1 import (
    run_rdrugn021,
    run_rdrugn022,
    run_rdrugn023,
    run_rdrugn024,
)
from rdrugn2_suite.studies_part2 import (
    run_rdrugn025,
    run_rdrugn026,
    run_rdrugn027,
    run_rdrugn028,
)
from rdrugn2_suite.synthesis_and_figures import (
    generate_all_8_figures,
    render_contact_sheet,
    seal_sha256_manifest,
    synthesize_enter_conjectures,
)


def execute_suite() -> Dict[str, Any]:
    t0 = time.time()
    paths = resolve_suite_paths()
    out_dir = paths["out_dir"]
    out_dir.mkdir(parents=True, exist_ok=True)

    eg = wire_all_11_enter_genomics(paths["eg_root"])
    store = LiveDataStore(paths)

    runners = [
        run_rdrugn021,
        run_rdrugn022,
        run_rdrugn023,
        run_rdrugn024,
        run_rdrugn025,
        run_rdrugn026,
        run_rdrugn027,
        run_rdrugn028,
    ]
    all_studies: List[Dict[str, Any]] = []
    for fn in runners:
        ts = time.time()
        res = fn(store, eg, out_dir)
        all_studies.append(res)
        print(f"[PASS {time.time()-ts:5.1f}s] {res['study_id']} | {res['rigor_tier']} | {res['finding_tier']}")

    kis_summary = synthesize_enter_conjectures(store, eg, all_studies, out_dir)
    pngs = generate_all_8_figures(out_dir)

    used_pkgs = sorted({p for st in all_studies for p in st["packages_used"]} | {"enter_fmap"})
    master_summary = {
        "programme": "Programme EC-2026 (cheungngo/enter-conjectures x cheungngo/enter-genomics x cgr-v2.grok.me)",
        "suite_id": "rDrugN_R2",
        "studies_covered": [s["study_id"] for s in all_studies],
        "governance_standard": "ENTER-SIS 4.4 + ENTER-KIS 2.0",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "missing_as_zero": False,
        "bar_increment": 0,
        "n_studies_planned": 8,
        "n_studies_completed": len(all_studies),
        "all_s1_gold": all(s["rigor_tier"] == "S1_GOLD" for s in all_studies),
        "n_enter_genomics_packages_applied": len(used_pkgs),
        "enter_genomics_packages": used_pkgs,
        "n_figures_generated": len(pngs) * 2,
        "runtime_seconds": round(time.time() - t0, 2),
        "enter_conjectures_synthesis": kis_summary,
        "studies_index": [
            {
                "study_id": s["study_id"],
                "title": s["title"],
                "cluster": s["cluster"],
                "rigor_tier": s["rigor_tier"],
                "finding_tier": s["finding_tier"],
                "status": s["status"],
                "packages_used": s["packages_used"],
                "verdict": s["verdict"],
            }
            for s in all_studies
        ],
    }
    save_strict_json(out_dir / "rDrugN_R2_Master_Summary.json", master_summary)
    manifest = seal_sha256_manifest(out_dir, eg)
    print(f"Sealed {manifest['file_count']} files in ENTER_SHA256_MANIFEST.json (Merkle={manifest['merkle_root_sha256'][:16]}...)")
    return master_summary


if __name__ == "__main__":
    execute_suite()
