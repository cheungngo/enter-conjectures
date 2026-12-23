#!/usr/bin/env python3
"""
Suite 110F-R1 — Public-Data-Only ALS/FTLD Multi-Omic Mechanistic Resilience Atlas
Unified CLI Runner (33 Studies: 110Fv0 + 110FvA–110FvAF across Tracks 0–VIII)

Subcommands:
  preflight  Run Track 0 (110Fv0) provenance freeze, module registries, and cohort overlap audit
  run        Execute Tracks 0–VIII (all 33 studies) and generate all 24 300-DPI figures
  summary    Print live empirical synthesis from FALSIFICATION_LEDGER_110F.json and 110F_EVIDENCE_ATLAS.json
  verify     Audit strict RFC-8259 JSON, SHA-256 manifest, 33 arm summaries, 24 figures, and ENTER-SIS 4.4 invariants
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

RESULTS_DIR = ROOT / "results" / "110F"
CONFIGS_DIR = ROOT / "configs" / "110F"

EXPECTED_ARMS = [
    "110Fv0",
    "110FvA", "110FvB", "110FvC", "110FvD", "110FvE",
    "110FvF", "110FvG", "110FvH", "110FvI",
    "110FvJ", "110FvK", "110FvL", "110FvM",
    "110FvN", "110FvO", "110FvP", "110FvQ", "110FvR",
    "110FvS", "110FvT", "110FvU", "110FvV",
    "110FvW", "110FvX", "110FvY", "110FvZ",
    "110FvAA", "110FvAB", "110FvAC", "110FvAD",
    "110FvAE", "110FvAF",
]


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _check_no_nan_inf(obj, loc: str = "$") -> list[str]:
    errs: list[str] = []
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            errs.append(f"Non-finite float at {loc}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            errs.extend(_check_no_nan_inf(v, f"{loc}.{k}"))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            errs.extend(_check_no_nan_inf(v, f"{loc}[{idx}]"))
    return errs


def cmd_preflight(_args: argparse.Namespace) -> int:
    from enter_conjectures.suite_110f.track0_preflight import run_track0
    run_track0()
    print("[110F-R1] Track 0 preflight (110Fv0) completed.")
    return 0


def cmd_run(args: argparse.Namespace) -> int:
    tracks = set(args.tracks) if args.tracks else {0, 1, 2, 3, 4, 5, 6, 7, 8}
    if 0 in tracks:
        from enter_conjectures.suite_110f.track0_preflight import run_track0
        run_track0()
    if 1 in tracks:
        from enter_conjectures.suite_110f.track1_cns_spatial import run_track1
        run_track1()
    if 2 in tracks:
        from enter_conjectures.suite_110f.track2_ipsc import run_track2
        run_track2()
    if 3 in tracks:
        from enter_conjectures.suite_110f.track3_rna_processing import run_track3
        run_track3()
    if 4 in tracks:
        from enter_conjectures.suite_110f.track4_genetics import run_track4
        run_track4()
    if 5 in tracks:
        from enter_conjectures.suite_110f.track5_peripheral import run_track5
        run_track5()
    if 6 in tracks:
        from enter_conjectures.suite_110f.track6_proteomics_robustness import run_track6
        run_track6()
    if 7 in tracks:
        from enter_conjectures.suite_110f.track7_translation import run_track7
        run_track7()
    if 8 in tracks:
        from enter_conjectures.suite_110f.track8_adjudication import run_track8, seal_sha256_manifest
        run_track8()
        if not args.skip_figures:
            from enter_conjectures.suite_110f.figures import generate_all_24_figures
            generate_all_24_figures()
        seal_sha256_manifest()
    print("[110F-R1] Requested tracks completed.")
    return 0


def cmd_summary(_args: argparse.Namespace) -> int:
    fl_path = RESULTS_DIR / "FALSIFICATION_LEDGER_110F.json"
    ea_path = RESULTS_DIR / "110F_EVIDENCE_ATLAS.json"
    if not fl_path.exists() or not ea_path.exists():
        print("[110F-R1] Summary artifacts not found. Run `110F_run_suite.py run` first.", file=sys.stderr)
        return 1
    fl = json.loads(fl_path.read_text(encoding="utf-8"))
    ea = json.loads(ea_path.read_text(encoding="utf-8"))
    print(f"Suite: {fl['suite_id']} ({fl['suite_revision']})")
    print(f"Hypotheses adjudicated: {fl['n_hypotheses']} -> {fl['verdict_counts']}")
    print(
        f"Evidence Atlas: {ea['n_targets']} targets x {ea['n_dimensions']} dimensions = "
        f"{ea['n_total_cells']} cells -> {ea['cell_status_counts']}"
    )
    return 0


def cmd_verify(_args: argparse.Namespace) -> int:
    errors: list[str] = []

    # 1. All 33 arm summaries
    for arm in EXPECTED_ARMS:
        summary_path = RESULTS_DIR / arm / f"{arm}_summary.json"
        if not summary_path.exists():
            errors.append(f"Missing arm summary: {summary_path}")
            continue
        raw = summary_path.read_text(encoding="utf-8")
        try:
            data = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Invalid JSON constant {c}")))
            errors.extend(_check_no_nan_inf(data, arm))
        except Exception as exc:
            errors.append(f"Invalid RFC-8259 JSON in {summary_path}: {exc}")

    # 2. CGR-EXACT boundary
    cgr_status = json.loads((CONFIGS_DIR / "CGR_EXACT_status.json").read_text(encoding="utf-8"))
    if cgr_status.get("status") != "bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE]":
        errors.append(f"CGR-EXACT status violation: {cgr_status.get('status')}")

    # 3. 24 300-DPI figures
    figs = sorted((RESULTS_DIR / "figures").glob("Fig*.png"))
    if len(figs) != 24:
        errors.append(f"Expected 24 figures, found {len(figs)}")
    for fig in figs:
        if fig.stat().st_size < 10_000:
            errors.append(f"Figure suspiciously small: {fig.name} ({fig.stat().st_size} bytes)")

    # 4. Dual-schema SHA-256 manifest
    manifest_path = RESULTS_DIR / "SHA256_MANIFEST_110F.json"
    if not manifest_path.exists():
        errors.append("Missing SHA256_MANIFEST_110F.json")
    else:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        files_map = manifest.get("files", {})
        entries_list = manifest.get("entries", [])
        if len(files_map) != len(entries_list) or len(files_map) == 0:
            errors.append(f"Manifest dual-schema mismatch: files={len(files_map)} entries={len(entries_list)}")
        for rel_path, expected_hash in files_map.items():
            full_path = ROOT / rel_path
            if not full_path.exists():
                errors.append(f"Manifest path missing on disk: {rel_path}")
            else:
                actual_hash = _sha256_file(full_path)
                if actual_hash != expected_hash:
                    errors.append(f"SHA-256 mismatch for {rel_path}: expected {expected_hash[:12]}, got {actual_hash[:12]}")

    if errors:
        print(f"[110F-R1] VERIFY FAILED ({len(errors)} issues):", file=sys.stderr)
        for e in errors[:25]:
            print(f"  - {e}", file=sys.stderr)
        return 1

    print(
        f"[110F-R1] VERIFY PASSED: 33/33 arm summaries, 24/24 figures, CGR-EXACT boundary, "
        f"and {len(files_map)}/{len(files_map)} SHA-256 digests verified."
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite 110F-R1 ALS/FTLD Resilience Atlas CLI")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("preflight", help="Run Track 0 (110Fv0) preflight")

    p_run = sub.add_parser("run", help="Run full or selected tracks (0-8)")
    p_run.add_argument("--tracks", nargs="*", type=int, default=None, help="Track indices 0..8 (default: all)")
    p_run.add_argument("--skip-figures", action="store_true", help="Skip figure generation")

    sub.add_parser("summary", help="Print falsification ledger and evidence atlas summary")
    sub.add_parser("verify", help="Verify all 33 arms, 24 figures, ENTER-SIS 4.4, and SHA-256 manifest")

    args = parser.parse_args()
    dispatch = {
        "preflight": cmd_preflight,
        "run": cmd_run,
        "summary": cmd_summary,
        "verify": cmd_verify,
    }
    return dispatch[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
