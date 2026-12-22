#!/usr/bin/env python3
"""Master Orchestrator for Study 107A vNext (ENTER-SIS 4.4)."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import os
ROOT = Path(__file__).resolve().parents[3]

from .arms_a_b_c import run_107avA_v8, run_107avB_v11, run_107avC_v7
from .arms_d_e_f import run_107avD_v6, run_107avE_v5, run_107avF_v5
from .figures import generate_all_figures
from .governance import (
    GOVERNANCE_FLAGS,
    build_sha256_manifest,
    dump_strict_json,
    load_gpl570_map,
)


def main() -> None:
    t0 = time.time()
    out_dir = Path(os.environ.get("EC2026_107A_OUT_DIR", str(ROOT / "results" / "107A")))
    cache_dir = Path(os.environ.get("EC2026_107A_CACHE_DIR", str(out_dir / "cache")))
    onto_path = Path(os.environ.get("EC2026_107A_ONTO_PATH", str(out_dir / "module_genes_107A.json")))
    fig_dir = out_dir / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    with onto_path.open() as fh:
        module_genes = json.load(fh)
    # Persist ontology inside results for self-contained reproducibility
    dump_strict_json(module_genes, out_dir / "module_genes_107A.json")

    print("[1/7] Loading GPL570 probe-to-gene annotation...")
    probe_to_gene = load_gpl570_map(cache_dir / "GPL570.annot.gz")
    print(f"      Mapped {len(probe_to_gene):,} GPL570 probes.")

    print("[2/7] Running 107AvA v8.0 (Live GTEx v10 cis-eQTL & sQTL)...")
    sA = run_107avA_v8(cache_dir, module_genes, out_dir)

    print("[3/7] Running 107AvB v11.0 (Live GSE53987 Multi-Region & Sex-Stratified TBR)...")
    sB = run_107avB_v11(cache_dir, probe_to_gene, module_genes, out_dir)

    print("[4/7] Running 107AvC v7.0 (Live GSE4888/GSE6364 Luteal & GSE10946/GSE34526 PCOS)...")
    sC = run_107avC_v7(cache_dir, probe_to_gene, module_genes, out_dir)

    print("[5/7] Running 107AvD v6.0 (Live STRING v12 ZSR-RWR & Pareto Pruning)...")
    sD = run_107avD_v6(cache_dir, module_genes, out_dir)

    print("[6/7] Running 107AvE v5.0 (Live Roadmap 15-State ChromHMM Fetal vs Adult)...")
    sE = run_107avE_v5(cache_dir, module_genes, out_dir)

    print("[7/7] Running 107AvF v5.0 (Live OpenFDA FAERS F15-49, ChEMBL, CT.gov & Ledger)...")
    sF = run_107avF_v5(
        cache_dir,
        {"107AvA": sA, "107AvB": sB, "107AvC": sC, "107AvD": sD, "107AvE": sE},
        out_dir,
    )

    print("[Figures] Generating 6 publication-quality 300-DPI PNG figures...")
    figs = generate_all_figures(out_dir, fig_dir)

    master = {
        "study": "107A_vNext",
        "governance": GOVERNANCE_FLAGS,
        "runtime_seconds": round(time.time() - t0, 2),
        "figures": figs,
        "arms": {
            "107AvA": {"version": sA["version"], "status": sA["status"]},
            "107AvB": {"version": sB["version"], "status": sB["status"]},
            "107AvC": {"version": sC["version"], "status": sC["status"]},
            "107AvD": {"version": sD["version"], "status": sD["status"]},
            "107AvE": {"version": sE["version"], "status": sE["status"]},
            "107AvF": {"version": sF["version"], "status": sF["status"]},
        },
        "master_convergence_ledger": sF["master_convergence_ledger"],
    }
    dump_strict_json(master, out_dir / "107A_vNext_master_manifest.json")

    sha_manifest = build_sha256_manifest(ROOT, exclude_names={"SHA256_MANIFEST.json"})
    dump_strict_json(sha_manifest, out_dir / "SHA256_MANIFEST.json")
    print(f"DONE in {master['runtime_seconds']}s — {sha_manifest['file_count']} files hashed.")


if __name__ == "__main__":
    main()
