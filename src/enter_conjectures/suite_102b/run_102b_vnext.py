#!/usr/bin/env python3
"""Master Orchestrator for Study 102B vNext (ENTER-SIS 4.4)."""
from __future__ import annotations

import json
import os
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_102b.arm_c import run_102bvC_v6
from enter_conjectures.suite_102b.arms_b_bp2 import run_102bvB_and_Bp2
from enter_conjectures.suite_102b.arms_d_e import run_102bvD_v8, run_102bvE_v8
from enter_conjectures.suite_102b.figures import generate_all_figures
from enter_conjectures.suite_102b.governance import (
    GOVERNANCE_FLAGS,
    build_sha256_manifest,
    dump_strict_json,
    load_gpl_map,
    parse_geo_series_matrix,
)


def main() -> None:
    t0 = time.time()
    cache_dir = Path(os.environ.get("SUITE_102B_CACHE_DIR", str(Path(tempfile.gettempdir()) / "102B_work" / "cache")))
    out_dir = ROOT / "results"
    fig_dir = out_dir / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    cgr_modules = json.loads((cache_dir / "cgr_modules_102B.json").read_text())
    dump_strict_json(cgr_modules, out_dir / "cgr_modules_102B.json")

    print("[1/6] Running 102BvB v3.0 & 102BvBp2 v2.0 (Live GTEx v10 SuSiE Credible Sets + Open Targets v4)...")
    res_b = run_102bvB_and_Bp2(cache_dir, cgr_modules, out_dir)
    sB, sBp2 = res_b["102BvB"], res_b["102BvBp2"]

    print("[2/6] Running 102BvC v6.0 (Live ChEMBL + Open Targets + STRING v12 + ENTER M2/M7/M8)...")
    sC = run_102bvC_v6(cache_dir, cgr_modules, out_dir)

    print("[3/6] Loading GPL570, GPL96 & GSE53987 (n=205) for 102BvD & 102BvE...")
    gpl570_map = load_gpl_map(cache_dir / "GPL570.annot.gz")
    gpl96_map = load_gpl_map(cache_dir / "GPL96.annot.gz")
    g53987, m53987 = parse_geo_series_matrix(cache_dir / "GSE53987_matrix.txt.gz", gpl570_map, target_genes=None)

    def _val(s: str) -> str:
        return s.split(":", 1)[1].strip() if ":" in s else s.strip()

    def _reg(t: str) -> str:
        tl = t.lower()
        if "pre-frontal" in tl or "ba46" in tl:
            return "BA46_PFC"
        if "hippocampus" in tl:
            return "Hippocampus"
        return "Assoc_Striatum"

    def _dx(d: str) -> str:
        dl = d.lower()
        if "control" in dl:
            return "CTRL"
        if "major depressive" in dl:
            return "MDD"
        if "bipolar" in dl:
            return "BD"
        if "schizophrenia" in dl:
            return "SCZ"
        return d

    m53987["region"] = m53987["c6"].map(_val).map(_reg)
    m53987["dx_code"] = m53987["c7"].map(_val).map(_dx)

    print("[4/6] Running 102BvD v8.0 (Live Gandal 2018 + PsychENCODE DER-13 + GSE53987 CAMERA-VIF)...")
    sD = run_102bvD_v8(cache_dir, cgr_modules, g53987, m53987, out_dir)

    print("[5/6] Running 102BvE v8.0 (Live LINCS L1000 Consensus Sigs vs Gandal + GSE53987 + GSE12649)...")
    sE = run_102bvE_v8(cache_dir, cgr_modules, g53987, m53987, gpl96_map, out_dir)

    print("[6/6] Generating 5 publication-quality 300-DPI PNG figures...")
    figs = generate_all_figures(out_dir, fig_dir)

    master = {
        "study": "102B_vNext",
        "governance": GOVERNANCE_FLAGS,
        "runtime_seconds": round(time.time() - t0, 2),
        "figures": figs,
        "arms": {
            "102BvB": {"version": sB["version"], "status": sB["status"]},
            "102BvBp2": {"version": sBp2["version"], "status": sBp2["status"]},
            "102BvC": {"version": sC["version"], "status": sC["status"]},
            "102BvD": {"version": sD["version"], "status": sD["status"]},
            "102BvE": {"version": sE["version"], "status": sE["status"]},
        },
    }
    dump_strict_json(master, out_dir / "102B_vNext_master_manifest.json")

    sha_manifest = build_sha256_manifest(ROOT, exclude_names={"SHA256_MANIFEST.json"})
    dump_strict_json(sha_manifest, out_dir / "SHA256_MANIFEST.json")
    print(f"DONE in {master['runtime_seconds']}s — {sha_manifest['file_count']} files hashed.")


if __name__ == "__main__":
    main()
