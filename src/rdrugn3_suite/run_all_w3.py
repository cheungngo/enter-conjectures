#!/usr/bin/env python3
"""
End-to-End Orchestrator for Programme EC-2026 Wave-3 Suite rDrugN_W3 (Studies rDrugN029-rDrugN040).
Executes all 12 studies on 100% live open-access public data across all 11 cheungngo/enter-genomics
packages, renders 12 dual-format 300-DPI figures + stitched contact sheet, audits AST silent
coercions, and seals ENTER-SHA256-MANIFEST/2.0.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1]
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from rdrugn3_suite.core_w3 import (
    Wave3DataStore,
    resolve_w3_paths,
    save_strict_json,
    wire_all_11_enter_genomics,
)
from rdrugn3_suite.track1_029_031 import run_rdrugn029, run_rdrugn030, run_rdrugn031
from rdrugn3_suite.track2_032_034 import run_rdrugn032, run_rdrugn033, run_rdrugn034
from rdrugn3_suite.track3_035_037 import run_rdrugn035, run_rdrugn036, run_rdrugn037
from rdrugn3_suite.track4_038_040 import run_rdrugn038, run_rdrugn039, run_rdrugn040
from rdrugn3_suite.figures_and_manifest_w3 import (
    audit_ast_silent_coercions,
    generate_all_12_w3_figures,
    render_w3_contact_sheet,
    seal_w3_sha256_manifest,
)


def main() -> None:
    t0 = time.time()
    paths = resolve_w3_paths()
    out_dir = paths["out_dir"]
    for sub in ["studies", "tables", "figures"]:
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    eg = wire_all_11_enter_genomics(paths["eg_root"])
    print(f"[INIT] Wired all {len(eg)}/11 cheungngo/enter-genomics packages (BAR_INCREMENT == 0 verified).")
    store = Wave3DataStore(paths)

    runners = [
        ("rDrugN029", run_rdrugn029),
        ("rDrugN030", run_rdrugn030),
        ("rDrugN031", run_rdrugn031),
        ("rDrugN032", run_rdrugn032),
        ("rDrugN033", run_rdrugn033),
        ("rDrugN034", run_rdrugn034),
        ("rDrugN035", run_rdrugn035),
        ("rDrugN036", run_rdrugn036),
        ("rDrugN037", run_rdrugn037),
        ("rDrugN038", run_rdrugn038),
        ("rDrugN039", run_rdrugn039),
    ]

    completed_11 = []
    for sid, fn in runners:
        ts = time.time()
        res = fn(store, eg, out_dir)
        completed_11.append(res)
        print(f"  [{sid}] {res['rigor_tier']} x {res['finding_tier']} ({time.time()-ts:.1f}s) -> {res['verdict'][:135]}...")

    ts40 = time.time()
    res40 = run_rdrugn040(store, eg, completed_11, out_dir)
    all_12 = completed_11 + [res40]
    print(f"  [rDrugN040] {res40['rigor_tier']} x {res40['finding_tier']} ({time.time()-ts40:.1f}s) -> {res40['verdict'][:135]}...")

    pngs = generate_all_12_w3_figures(out_dir)
    contact_dest = Path(os.environ.get("RDRUGN_W3_CONTACT_DIR", str(out_dir / "intermediate"))) / "rDrugN_W3_contact_sheet.png"
    render_w3_contact_sheet(pngs, contact_dest)
    print(f"[FIGS] Rendered {len(pngs)} dual-format 300-DPI figures (24 PNG+SVG files) & contact sheet: {contact_dest.resolve()}")

    ast_findings = audit_ast_silent_coercions(out_dir / "src", eg)
    print(f"[AST] enter_twas.scan_file_for_silent_coercions findings: {len(ast_findings)}")
    if ast_findings:
        for f in ast_findings:
            print("   AST VIOLATION:", f)
        raise RuntimeError(f"Silent coercion AST scan failed with {len(ast_findings)} findings")

    suite_summary = {
        "suite_id": "rDrugN_W3",
        "studies_range": "rDrugN029-rDrugN040",
        "n_studies": len(all_12),
        "all_s1_gold": all(s["rigor_tier"] == "S1_GOLD" for s in all_12),
        "all_tier_a_plus": all(s["finding_tier"] == "Tier A+" for s in all_12),
        "packages_verified": sorted(eg.keys()),
        "ast_silent_coercion_violations": len(ast_findings),
        "preregistered_30_hypothesis_summary": res40["preregistered_30_hypothesis_audit"],
        "three_wave_lowo_cv_summary": res40["three_wave_lowo_cv_calibration"],
        "studies": [{k: s[k] for k in ["study_id", "title", "rigor_tier", "finding_tier", "status", "packages_used", "verdict"]} for s in all_12],
    }
    save_strict_json(out_dir / "rDrugN_W3_Master_Suite_Summary.json", suite_summary)

    manifest = seal_w3_sha256_manifest(out_dir, eg)
    print(f"[SEALED] ENTER-SHA256-MANIFEST/2.0: {manifest['file_count']} files, Merkle root = {manifest['merkle_root_sha256']} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
