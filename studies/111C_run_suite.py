#!/usr/bin/env python3
"""Unified CLI entrypoint for Programme EC-2026 Suite 111C (111Cv0 + 111CvA-111CvP, Revision 111C-R1, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "111C"


def cmd_summary() -> int:
    mm = json.loads((RESULTS_DIR / "111C_master_manifest.json").read_text(encoding="utf-8"))
    vp = json.loads((RESULTS_DIR / "111CvP_integrated_atlas_and_closure.json").read_text(encoding="utf-8"))
    print(f"Suite 111C (Revision 111C-R1, ENTER-SIS 4.4) — {mm['n_studies']} studies, {mm['n_figures']} figures, {len(vp['thirty_claim_adjudication'])} claims")
    print("  Claim outcomes:", vp["claim_outcome_summary"])
    return 0


def cmd_verify() -> int:
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_111C.json").read_text(encoding="utf-8"))
    files = man.get("files", [])
    ok, bad = 0, 0
    for rec in files:
        rel = rec["relative_path"]
        p = RESULTS_DIR / rel
        if not p.is_file():
            print(f"MISSING: {rel}")
            bad += 1
            continue
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        if actual != rec["sha256"]:
            print(f"MISMATCH: {rel}")
            bad += 1
        else:
            ok += 1
    print(f"SHA-256 verification: {ok} OK, {bad} FAILED (total={len(files)})")
    return 0 if bad == 0 else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 111C CLI")
    parser.add_argument("action", nargs="?", default="summary", choices=["summary", "verify"])
    args = parser.parse_args(argv)
    if args.action == "verify":
        return cmd_verify()
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main())
