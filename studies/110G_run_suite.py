#!/usr/bin/env python3
"""Master CLI runner, verifier & summary tool for Programme EC-2026 — Suite 110G-R1 (13 studies: 110Gv0 + 110GvA-110GvL)."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_110g.figures import generate_all_figures
from enter_conjectures.suite_110g.governance import get_results_dir, read_strict_json, sha256_file, sha512_file
from enter_conjectures.suite_110g.study_v0 import run_110gv0
from enter_conjectures.suite_110g.study_va import run_110gva
from enter_conjectures.suite_110g.study_vb import run_110gvb
from enter_conjectures.suite_110g.study_vc import run_110gvc
from enter_conjectures.suite_110g.study_vd import run_110gvd
from enter_conjectures.suite_110g.study_ve import run_110gve
from enter_conjectures.suite_110g.study_vf import run_110gvf
from enter_conjectures.suite_110g.study_vg import run_110gvg
from enter_conjectures.suite_110g.study_vh import run_110gvh
from enter_conjectures.suite_110g.study_vi import run_110gvi
from enter_conjectures.suite_110g.study_vj import run_110gvj
from enter_conjectures.suite_110g.study_vk import run_110gvk
from enter_conjectures.suite_110g.study_vl import run_110gvl

RUNNERS = {
    "110Gv0": run_110gv0,
    "110GvA": run_110gva,
    "110GvB": run_110gvb,
    "110GvC": run_110gvc,
    "110GvD": run_110gvd,
    "110GvE": run_110gve,
    "110GvF": run_110gvf,
    "110GvG": run_110gvg,
    "110GvH": run_110gvh,
    "110GvI": run_110gvi,
    "110GvJ": run_110gvj,
    "110GvK": run_110gvk,
    "110GvL": run_110gvl,
}


def verify_manifests() -> int:
    res = get_results_dir()
    m256 = read_strict_json(res / "SHA256_MANIFEST_110G.json")
    m512 = read_strict_json(res / "SHA512_MANIFEST_110G.json")
    ok = 0
    failed = 0
    for rel, meta in m256["files"].items():
        fp = res / rel
        if fp.is_file() and sha256_file(fp) == meta["sha256"] and sha512_file(fp) == m512["files"][rel]["sha512"]:
            ok += 1
        else:
            failed += 1
            print(f"FAILED: {rel}")
    print(f"[Suite 110G-R1] Manifest verify: {ok} OK, {failed} FAILED (schema={m256.get('schema')})")
    return 0 if failed == 0 else 1


def print_summary() -> int:
    res = get_results_dir()
    fl = read_strict_json(res / "FALSIFICATION_LEDGER_110G.json")
    atl = read_strict_json(res / "110G_EVIDENCE_ATLAS.json")
    print(
        json.dumps(
            {
                "suite": "110G-R1",
                "n_studies": len(RUNNERS),
                "n_hypotheses": fl["n_hypotheses"],
                "verdict_counts": fl["verdict_counts"],
                "atlas_cells": atl["n_cells"],
            },
            indent=2,
            allow_nan=False,
        )
    )
    return 0


def main() -> None:
    parser = argparse.ArgumentParser(description="Run, verify, or summarize Programme EC-2026 Suite 110G-R1")
    parser.add_argument("mode", nargs="?", choices=["run", "verify", "summary"], default=None)
    parser.add_argument("--verify", action="store_true", help="Verify SHA-256 and SHA-512 manifests")
    parser.add_argument("--summary", action="store_true", help="Print sealed Suite 110G-R1 summary JSON")
    parser.add_argument("--studies", nargs="*", default=list(RUNNERS.keys()))
    parser.add_argument("--with-figures", action="store_true")
    args = parser.parse_args()

    if args.verify or args.mode == "verify":
        raise SystemExit(verify_manifests())
    if args.summary or args.mode == "summary":
        raise SystemExit(print_summary())

    for sid in args.studies:
        if sid not in RUNNERS:
            raise SystemExit(f"Unknown study ID: {sid}")
        print(f"=== Running {sid} ===", flush=True)
        env = RUNNERS[sid]()
        print(f"    -> {sid}: status={env['status']}", flush=True)
    if args.with_figures:
        figs = generate_all_figures()
        print(f"Generated {len(figs)} 300-DPI PNG + PDF figure pairs.", flush=True)
        run_110gvl()
        print("Re-sealed SHA-256 and SHA-512 manifests via 110GvL.", flush=True)


if __name__ == "__main__":
    main()
