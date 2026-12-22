#!/usr/bin/env python3
"""Master runner for Study 102D vNext (102DvC v7.0, 102DvD v7.0) under ENTER-SIS 4.4."""
from __future__ import annotations

import datetime
import os
import pathlib
import tempfile
import sys
import time

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_102d.arm_c import run_102dvc
from enter_conjectures.suite_102d.arm_d import run_102dvd
from enter_conjectures.suite_102d.figures import plot_102dvc, plot_102dvd
from enter_conjectures.suite_102d.governance import GOVERNANCE, sha256_file, write_strict_json


def main() -> None:
    t0 = time.time()
    cache_102d = pathlib.Path(os.environ.get("SUITE_102D_CACHE_DIR", str(pathlib.Path(tempfile.gettempdir()) / "102D_work" / "cache")))
    cache_102c = pathlib.Path(os.environ.get("SUITE_102C_CACHE_DIR", str(pathlib.Path(tempfile.gettempdir()) / "102C_work" / "cache")))
    cache_102b = pathlib.Path(os.environ.get("SUITE_102B_CACHE_DIR", str(pathlib.Path(tempfile.gettempdir()) / "102B_work" / "cache")))
    res_dir = ROOT / "results"
    fig_dir = res_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    print("[1/2] Running 102DvC v7.0 (LINCS L1000 + CRISPR-KO + Live CNS RNA-seq)...", flush=True)
    res_c = run_102dvc(cache_102d, cache_102c, cache_102b)
    pd.DataFrame(res_c["track1a_compound_audit"]).to_csv(res_dir / "102DvC_track1a_compounds.csv", index=False)
    pd.DataFrame(res_c["track1a_crispr_ko_audit"]).to_csv(res_dir / "102DvC_track1a_crispr_ko.csv", index=False)
    pd.DataFrame(res_c["track1b_cns_rnaseq"]["GSE299277_CDP_Choline_iPSC_Neurons"]["module_results"]).to_csv(res_dir / "102DvC_GSE299277_cdp_modules.csv", index=False)
    pd.DataFrame(res_c["track1b_cns_rnaseq"]["GSE225718_NR_NAD_Brain_Organoids"]["module_results"]).to_csv(res_dir / "102DvC_GSE225718_nr_modules.csv", index=False)
    plot_102dvc(res_c, fig_dir / "fig1_102DvC_lincs_crispr_cns_rnaseq.png")
    write_strict_json(res_dir / "102DvC_v7_summary.json", res_c)
    print(f"      102DvC done in {time.time()-t0:.1f}s", flush=True)

    t1 = time.time()
    print("[2/2] Running 102DvD v7.0 (Postmortem 6-Region Blind-SV & Mito-PC Coupling)...", flush=True)
    res_d = run_102dvd(cache_102c, cache_102b)
    pd.DataFrame(res_d["camera_all_rows"]).to_csv(res_dir / "102DvD_camera_all_regions.csv", index=False)
    pd.DataFrame(res_d["stouffer_all_scopes"]).to_csv(res_dir / "102DvD_stouffer_meta.csv", index=False)
    pd.DataFrame([{k: v for k, v in r.items() if k != "region_details"} for r in res_d["mito_pc_coupling_meta"]]).to_csv(res_dir / "102DvD_mito_pc_coupling.csv", index=False)
    plot_102dvd(res_d, fig_dir / "fig2_102DvD_postmortem_mito_pc_coupling.png")
    res_d_json = {k: v for k, v in res_d.items() if k != "camera_all_rows"}
    write_strict_json(res_dir / "102DvD_v7_summary.json", res_d_json)
    print(f"      102DvD done in {time.time()-t1:.1f}s", flush=True)

    master = {
        "study": "Study 102D vNext",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "governance": GOVERNANCE,
        "elapsed_seconds": round(time.time() - t0, 2),
        "arms": {"102DvC_v7": res_c, "102DvD_v7": res_d_json},
    }
    write_strict_json(res_dir / "102D_vNext_master.json", master)

    manifest = {"study": "Study 102D vNext", "governance": GOVERNANCE, "files": {}}
    for p in sorted(res_dir.rglob("*")):
        if p.is_file() and p.name != "SHA256_MANIFEST.json":
            rel = str(p.relative_to(res_dir))
            manifest["files"][rel] = {"size_bytes": p.stat().st_size, "sha256": sha256_file(p)}
    write_strict_json(res_dir / "SHA256_MANIFEST.json", manifest)
    print(f"ALL 102D vNext ARMS COMPLETE in {time.time()-t0:.1f}s -> {res_dir}", flush=True)


if __name__ == "__main__":
    main()
