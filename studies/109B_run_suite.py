#!/usr/bin/env python3
"""CLI summary, integrity verifier & live runner for Programme EC-2026 Suite 109B (v16.0.0, 12 studies)."""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_109B = REPO_ROOT / "results" / "109B"

EXPECTED_STUDY_FILES: List[Tuple[str, str]] = [
    ("109BvA", "109BvA_MC38_Subline_Identity.json"),
    ("109BvB", "109BvB_BRCA1_HRD_Replication_Stress.json"),
    ("109BvC", "109BvC_POLE_MMR_Hypermutator.json"),
    ("109BvD", "109BvD_Checkpoint_Toxicity_irAE.json"),
    ("109BvE", "109BvE_HIV_Host_Immune_Exhaustion.json"),
    ("109BvF", "109BvF_MHC_ClassI_Antigen_Presentation.json"),
    ("109BvG", "109BvG_RNA_Processing_ISG_ADAR1_Senescence.json"),
    ("109BvH", "109BvH_HIV_Epigenetic_Aging_Confounding.json"),
    ("109BvI", "109BvI_LINC01278_LINE1_SexStratified.json"),
    ("109BvJ", "109BvJ_Comparative_Genome_Orthology.json"),
    ("109BvK", "109BvK_Natural_System_Evidence_Grading.json"),
    ("109BvL", "109BvL_Master_Synthesis_Audit.json"),
]


def cmd_summary_or_verify(verify: bool = False) -> None:
    manifest = json.loads((RES_109B / "SHA256_MANIFEST_109B.json").read_text(encoding="utf-8"))
    master = json.loads((RES_109B / "109B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    n_figs = len(list((RES_109B / "figures").glob("fig*.png")))
    lsum = master.get("ledger_summary", {})
    print(
        f"Suite 109B v16.0.0 | 12 studies (109BvA-109BvL) | "
        f"{manifest['n_files']} SHA-256 verified files | {n_figs} 300-DPI figures | "
        f"ENTER-SIS 4.2 ({lsum.get('passed', 0)}/{lsum.get('total_ledgers', 18)} ledgers PASS)"
    )
    if verify:
        for sid, fname in EXPECTED_STUDY_FILES:
            fp = RES_109B / fname
            if not fp.exists():
                raise SystemExit(f"Missing study JSON for {sid}: {fname}")
            json.dumps(json.loads(fp.read_text(encoding="utf-8")), allow_nan=False)
        for rel, meta in manifest.get("files", {}).items():
            fp = RES_109B / rel
            expected_sha = meta["sha256"] if isinstance(meta, dict) else meta
            expected_bytes = meta.get("bytes") if isinstance(meta, dict) else None
            if not fp.exists():
                raise SystemExit(f"Missing file in manifest: {rel}")
            raw = fp.read_bytes()
            if expected_bytes is not None and len(raw) != expected_bytes:
                raise SystemExit(f"Byte size mismatch for {rel}")
            if hashlib.sha256(raw).hexdigest() != expected_sha:
                raise SystemExit(f"SHA-256 verification failed for {rel}")
        print(f"All {manifest['n_files']} Suite 109B files verified cleanly.")


def cmd_run() -> None:
    src_dir = str(REPO_ROOT / "src")
    if src_dir not in sys.path:
        sys.path.insert(0, src_dir)
    from enter_conjectures.suite_109b.core_109b import (
        GOVERNANCE_109B,
        Paths109B,
        build_sha256_manifest,
        write_strict_json,
    )
    from enter_conjectures.suite_109b.axis1_oncology import run_109bva, run_109bvb, run_109bvc
    from enter_conjectures.suite_109b.axis2_immunogenomics import run_109bvd, run_109bve, run_109bvf
    from enter_conjectures.suite_109b.axis3_rna_epigenomics import run_109bvg, run_109bvh
    from enter_conjectures.suite_109b.axis4_evolution_atlas import (
        run_109bvi, run_109bvj, run_109bvk, run_109bvl,
    )

    registry: List[Tuple[str, str, Callable[[Paths109B], Dict[str, Any]]]] = [
        ("109BvA", "109BvA_MC38_Subline_Identity.json", run_109bva),
        ("109BvB", "109BvB_BRCA1_HRD_Replication_Stress.json", run_109bvb),
        ("109BvC", "109BvC_POLE_MMR_Hypermutator.json", run_109bvc),
        ("109BvD", "109BvD_Checkpoint_Toxicity_irAE.json", run_109bvd),
        ("109BvE", "109BvE_HIV_Host_Immune_Exhaustion.json", run_109bve),
        ("109BvF", "109BvF_MHC_ClassI_Antigen_Presentation.json", run_109bvf),
        ("109BvG", "109BvG_RNA_Processing_ISG_ADAR1_Senescence.json", run_109bvg),
        ("109BvH", "109BvH_HIV_Epigenetic_Aging_Confounding.json", run_109bvh),
        ("109BvI", "109BvI_LINC01278_LINE1_SexStratified.json", run_109bvi),
        ("109BvJ", "109BvJ_Comparative_Genome_Orthology.json", run_109bvj),
        ("109BvK", "109BvK_Natural_System_Evidence_Grading.json", run_109bvk),
    ]

    t0_all = time.time()
    paths = Paths109B.discover(REPO_ROOT, create_dirs=True)
    study_results: Dict[str, Dict[str, Any]] = {}
    timings: Dict[str, float] = {}
    for sid, fname, fn in registry:
        t0 = time.time()
        res = fn(paths)
        dt = round(time.time() - t0, 3)
        timings[sid] = dt
        res.setdefault("study_id", sid)
        res["runtime_sec"] = dt
        study_results[sid] = res
        write_strict_json(paths.results / fname, res)
        print(f"[OK] {sid:6s} | {dt:6.2f}s | status={res.get('status', 'OK')}")

    t0 = time.time()
    res_l = run_109bvl(paths, study_results)
    dt_l = round(time.time() - t0, 3)
    timings["109BvL"] = dt_l
    res_l.setdefault("study_id", "109BvL")
    res_l["runtime_sec"] = dt_l
    study_results["109BvL"] = res_l
    write_strict_json(paths.results / "109BvL_Master_Synthesis_Audit.json", res_l)

    ledgers = res_l.get("ledgers_L01_L18", [])
    n_pass = sum(1 for x in ledgers if x.get("status") == "PASS")
    master_summary = {
        "governance": GOVERNANCE_109B,
        "suite_version": "2.0.0",
        "total_studies": len(study_results),
        "total_runtime_sec": round(time.time() - t0_all, 3),
        "timings_sec": timings,
        "ledger_summary": {
            "total_ledgers": len(ledgers),
            "passed": n_pass,
            "failed": len(ledgers) - n_pass,
            "all_pass": (len(ledgers) == 18 and n_pass == 18),
            "ledgers": [x.get("ledger") for x in ledgers],
        },
        "figures": list(res_l.get("figures_300dpi", [])),
        "studies": {
            sid: {
                "status": sres.get("status", "OK"),
                "title": sres.get("title", ""),
                "outcome_class": sres.get("outcome_class", ""),
                "evidence_grade": sres.get("evidence_grade", ""),
                "primary_verdict": sres.get("primary_verdict")
                or sres.get("verdict")
                or f"{sres.get('outcome_class', '')} (Grade {sres.get('evidence_grade', '')})",
                "runtime_sec": timings.get(sid),
            }
            for sid, sres in study_results.items()
        },
    }
    write_strict_json(paths.results / "109B_MASTER_SUMMARY.json", master_summary)
    build_sha256_manifest(paths.results, "SHA256_MANIFEST_109B.json")
    print(f"[DONE] Suite 109B completed: {len(study_results)}/12 studies in {master_summary['total_runtime_sec']:.2f}s.")


def main() -> None:
    cmd = sys.argv[1] if len(sys.argv) > 1 else "summary"
    if cmd == "summary":
        cmd_summary_or_verify(verify=False)
    elif cmd == "verify":
        cmd_summary_or_verify(verify=True)
    elif cmd == "run":
        cmd_run()
    else:
        raise SystemExit(f"Unknown subcommand {cmd!r}; expected one of: summary, verify, run")


if __name__ == "__main__":
    main()
