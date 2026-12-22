#!/usr/bin/env python3
"""Master runner for Study 102C vNext (102CvD v5.0, 102CvE v7.0, 102CvG v6.0) under ENTER-SIS 4.4."""
from __future__ import annotations

import datetime
import json
import os
import pathlib
import tempfile
import sys
import time

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_102c.arm_d import run_102cvd
from enter_conjectures.suite_102c.arm_e import run_102cve
from enter_conjectures.suite_102c.arm_g import run_102cvg
from enter_conjectures.suite_102c.figures import plot_102cvd, plot_102cve, plot_102cvg
from enter_conjectures.suite_102c.governance import GOVERNANCE, sha256_file, write_strict_json


def main() -> None:
    t0 = time.time()
    cache_102c = pathlib.Path(os.environ.get("SUITE_102C_CACHE_DIR", str(pathlib.Path(tempfile.gettempdir()) / "102C_work" / "cache")))
    cache_102b = pathlib.Path(os.environ.get("SUITE_102B_CACHE_DIR", str(pathlib.Path(tempfile.gettempdir()) / "102B_work" / "cache")))
    res_dir = ROOT / "results"
    fig_dir = res_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    print("[1/3] Running 102CvD v5.0 (GSE53987 + GSE80655 Insight-Circuit Replication)...", flush=True)
    res_d = run_102cvd(cache_102c, cache_102b)
    # Save full CAMERA tables as CSVs and compact JSON without duplicating giant raw rows
    pd.DataFrame(res_d["all_gse53987_rows"]).to_csv(res_dir / "102CvD_GSE53987_camera_all.csv", index=False)
    pd.DataFrame(res_d["all_gse80655_rows"]).to_csv(res_dir / "102CvD_GSE80655_camera_all.csv", index=False)
    plot_102cvd(res_d, fig_dir / "fig1_102CvD_insight_circuit_replication.png")
    res_d_json = {k: v for k, v in res_d.items() if k not in ("all_gse53987_rows", "all_gse80655_rows")}
    write_strict_json(res_dir / "102CvD_v5_summary.json", res_d_json)
    print(f"      102CvD done in {time.time()-t0:.1f}s", flush=True)

    t1 = time.time()
    print("[2/3] Running 102CvE v7.0 (LINCS L1000 Antipsychotic Dysphoria vs CGR Rescue)...", flush=True)
    res_e = run_102cve(cache_102c, cache_102b)
    pd.DataFrame(res_e["drug_audit_table"]).to_csv(res_dir / "102CvE_drug_audit.csv", index=False)
    pd.DataFrame(res_e["cgr_module_matrix"]).to_csv(res_dir / "102CvE_cgr_modules.csv", index=False)
    pd.DataFrame(res_e["triple_stack_rescue"]).to_csv(res_dir / "102CvE_triple_stack_rescue.csv", index=False)
    plot_102cve(res_e, fig_dir / "fig2_102CvE_lincs_dysphoria_rescue.png")
    write_strict_json(res_dir / "102CvE_v7_summary.json", res_e)
    print(f"      102CvE done in {time.time()-t1:.1f}s", flush=True)

    t2 = time.time()
    print("[3/3] Running 102CvG v6.0 (GSE152026 + GSE152027 FEP Methylation Meta-Analysis)...", flush=True)
    res_g = run_102cvg(cache_102c)
    pd.DataFrame(res_g["top_meta_cpgs"]).to_csv(res_dir / "102CvG_top_meta_cpgs.csv", index=False)
    pd.DataFrame(res_g["spatial_dmrs"]).to_csv(res_dir / "102CvG_spatial_dmrs.csv", index=False)
    pd.DataFrame(res_g["cgr_module_enrichment"]).to_csv(res_dir / "102CvG_cgr_modules.csv", index=False)
    plot_102cvg(res_g, fig_dir / "fig3_102CvG_fep_methylation_confounder_audit.png")
    write_strict_json(res_dir / "102CvG_v6_summary.json", res_g)
    print(f"      102CvG done in {time.time()-t2:.1f}s", flush=True)

    # Master combined JSON + SHA-256 manifest
    master = {
        "study": "Study 102C vNext",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "governance": GOVERNANCE,
        "elapsed_seconds": round(time.time() - t0, 2),
        "arms": {
            "102CvD_v5": res_d_json,
            "102CvE_v7": res_e,
            "102CvG_v6": res_g,
        },
    }
    write_strict_json(res_dir / "102C_vNext_master.json", master)

    manifest = {
        "study": "Study 102C vNext",
        "governance": GOVERNANCE,
        "files": {},
    }
    for p in sorted(res_dir.rglob("*")):
        if p.is_file() and p.name != "SHA256_MANIFEST.json":
            rel = str(p.relative_to(res_dir))
            manifest["files"][rel] = {
                "size_bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
    write_strict_json(res_dir / "SHA256_MANIFEST.json", manifest)
    print(f"ALL 102C vNext ARMS COMPLETE in {time.time()-t0:.1f}s -> {res_dir}", flush=True)


if __name__ == "__main__":
    main()
