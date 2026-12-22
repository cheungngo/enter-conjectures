#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 091L v1.0 (091Lv0 + 091LvA - 091LvX, 25 Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "091L"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_091L.json"
SUMMARY_PATH = RESULTS_DIR / "091L_MASTER_SUMMARY.json"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _reject_const(val: str) -> None:
    raise ValueError(f"Non-RFC8259 constant: {val}")


def cmd_verify() -> int:
    if not MANIFEST_PATH.is_file():
        print(f"FAIL: missing manifest {MANIFEST_PATH}", file=sys.stderr)
        return 1
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    entries = manifest.get("entries", [])
    if not entries:
        print("FAIL: manifest has no entries", file=sys.stderr)
        return 1
    mismatches = 0
    for ent in entries:
        target = RESULTS_DIR / ent["path"]
        if not target.is_file():
            print(f"MISSING: {ent['path']}", file=sys.stderr)
            mismatches += 1
            continue
        if _sha256(target) != ent["sha256"]:
            print(f"MISMATCH: {ent['path']}", file=sys.stderr)
            mismatches += 1
        if target.suffix == ".json":
            try:
                json.loads(target.read_text(encoding="utf-8"), parse_constant=_reject_const)
            except Exception as exc:
                print(f"STRICT JSON FAIL ({ent['path']}): {exc}", file=sys.stderr)
                mismatches += 1
    ms = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    if ms.get("n_studies_executed") != 25:
        print(f"FAIL: expected 25 n_studies_executed, got {ms.get('n_studies_executed')}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 091L verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 091L verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"25/25 studies & strict RFC-8259 JSONs PASS."
    )
    return 0


def cmd_summary() -> int:
    ms = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    print("Suite 091L v1.0.0 (091Lv0 + 091LvA - 091LvX, 25 Studies, ENTER-SIS 4.4)")
    print("-" * 88)
    print(
        f"  Studies executed: {ms.get('n_studies_executed')}/25 | "
        f"Modules: {ms.get('n_frozen_modules')} | Claims: {ms.get('n_preregistered_claims')} | "
        f"Audits: {ms.get('n_forensic_audits')} | bot_MISS: {ms.get('n_bot_miss_entries')} | Figures: {len(figs)}"
    )
    print(f"  Best model: {ms.get('best_supported_model')} | Atlas: {ms.get('evidence_atlas_nodes')} nodes / {ms.get('evidence_atlas_edges')} edges")
    return 0


def cmd_run() -> int:
    sys.path.insert(0, str(REPO_ROOT / "src"))
    from enter_conjectures.suite_091l import (
        pillar0_infra,
        pillar1_plasticity,
        pillar2_bioenergetics,
        pillar3_glia_spatial,
        pillar4_context_immune,
        pillar5_ageing_genetics,
        pillar6_synthesis,
        figures,
    )

    pillar0_infra.run_091lv0()
    pillar1_plasticity.run_pillar1()
    pillar2_bioenergetics.run_pillar2()
    pillar3_glia_spatial.run_pillar3()
    pillar4_context_immune.run_pillar4()
    pillar5_ageing_genetics.run_pillar5()
    pillar6_synthesis.run_pillar6()
    figures.generate_all_figures()
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Suite 091L v1.0 CLI (ENTER-SIS 4.4)")
    p.add_argument("command", choices=["verify", "summary", "run"], default="verify", nargs="?")
    args = p.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
