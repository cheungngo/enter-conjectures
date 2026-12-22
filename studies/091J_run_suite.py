#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 091J v2.0 (091Jv0 + 091JvA - 091JvX, 25 Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "091J"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_091J.json"
SUMMARY_PATH = RESULTS_DIR / "091J_MASTER_SUMMARY.json"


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
    if ms.get("n_studies_completed") != 25:
        print(f"FAIL: expected 25 n_studies_completed, got {ms.get('n_studies_completed')}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 091J verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 091J verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"25/25 studies & strict RFC-8259 JSONs PASS."
    )
    return 0


def cmd_summary() -> int:
    ms = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    claims_n = sum(ms.get("claim_classification_counts", {}).values())
    audits = ms.get("forensic_audit_counts", {})
    print("Suite 091J v2.0.0 (091Jv0 + 091JvA - 091JvX, 25 Studies, ENTER-SIS 4.4)")
    print("-" * 88)
    print(
        f"  Studies completed: {ms.get('n_studies_completed')}/25 | "
        f"Claims: {claims_n} | "
        f"Forensic audits: {audits} | "
        f"bot_MISS: {ms.get('n_bot_miss_entries')} | Figures: {len(figs)}"
    )
    print(f"  Evidence Atlas: {ms.get('evidence_atlas')}")
    return 0


def cmd_run(studies: list[str] | None = None) -> int:
    sys.path.insert(0, str(REPO_ROOT / "src"))
    from enter_conjectures.suite_091j.study_v0 import run_091jv0
    from enter_conjectures.suite_091j.study_va import run_091jva
    from enter_conjectures.suite_091j.study_vb import run_091jvb
    from enter_conjectures.suite_091j.study_vc import run_091jvc
    from enter_conjectures.suite_091j.study_vd import run_091jvd
    from enter_conjectures.suite_091j.study_ve import run_091jve
    from enter_conjectures.suite_091j.study_vf import run_091jvf
    from enter_conjectures.suite_091j.study_vg import run_091jvg
    from enter_conjectures.suite_091j.study_vh import run_091jvh
    from enter_conjectures.suite_091j.study_vi import run_091jvi
    from enter_conjectures.suite_091j.study_vj import run_091jvj
    from enter_conjectures.suite_091j.study_vk import run_091jvk
    from enter_conjectures.suite_091j.study_vl import run_091jvl
    from enter_conjectures.suite_091j.study_vm import run_091jvm
    from enter_conjectures.suite_091j.study_vn import run_091jvn
    from enter_conjectures.suite_091j.study_vo import run_091jvo
    from enter_conjectures.suite_091j.study_vp import run_091jvp
    from enter_conjectures.suite_091j.study_vq import run_091jvq
    from enter_conjectures.suite_091j.study_vr import run_091jvr
    from enter_conjectures.suite_091j.study_vs import run_091jvs
    from enter_conjectures.suite_091j.study_vt import run_091jvt
    from enter_conjectures.suite_091j.study_vu import run_091jvu
    from enter_conjectures.suite_091j.study_vv import run_091jvv
    from enter_conjectures.suite_091j.study_vw import run_091jvw
    from enter_conjectures.suite_091j.study_vx import run_091jvx

    runners = {
        "091Jv0": run_091jv0, "091JvA": run_091jva, "091JvB": run_091jvb, "091JvC": run_091jvc,
        "091JvD": run_091jvd, "091JvE": run_091jve, "091JvF": run_091jvf, "091JvG": run_091jvg,
        "091JvH": run_091jvh, "091JvI": run_091jvi, "091JvJ": run_091jvj, "091JvK": run_091jvk,
        "091JvL": run_091jvl, "091JvM": run_091jvm, "091JvN": run_091jvn, "091JvO": run_091jvo,
        "091JvP": run_091jvp, "091JvQ": run_091jvq, "091JvR": run_091jvr, "091JvS": run_091jvs,
        "091JvT": run_091jvt, "091JvU": run_091jvu, "091JvV": run_091jvv, "091JvW": run_091jvw,
        "091JvX": run_091jvx,
    }
    selected = studies if studies else list(runners.keys())
    for sid in selected:
        if sid not in runners:
            print(f"Unknown study ID: {sid}", file=sys.stderr)
            return 1
        env = runners[sid]()
        print(f"  {sid}: status={env.get('status')}")
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Suite 091J v2.0 CLI (ENTER-SIS 4.4)")
    p.add_argument("command", choices=["verify", "summary", "run"], default="verify", nargs="?")
    p.add_argument("--studies", nargs="*", default=None, help="Optional subset of study IDs for run")
    args = p.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run(args.studies)


if __name__ == "__main__":
    raise SystemExit(main())
