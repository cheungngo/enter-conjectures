#!/usr/bin/env python3
"""
Unified CLI for Programme EC-2026 — Suite 105B (105Bv0 + 105BvA–105BvX, Revision 105B-R2, v2.0.0).

Usage:
    PYTHONPATH=src python3 studies/105B_run_suite.py verify
    PYTHONPATH=src python3 studies/105B_run_suite.py summary
    PYTHONPATH=src python3 studies/105B_run_suite.py run
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "105B"
CONFIG_DIR = REPO_ROOT / "config" / "105B"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_verify() -> int:
    manifest_path = RESULTS_DIR / "SHA256_MANIFEST_105B.json"
    if not manifest_path.is_file():
        print(f"ERROR: Missing {manifest_path}", file=sys.stderr)
        return 1
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files_map = manifest.get("files", {})
    mismatches = []
    for rel, expected in files_map.items():
        p = RESULTS_DIR / rel
        if not p.is_file():
            mismatches.append(f"MISSING: {rel}")
        else:
            actual = _sha256(p)
            if actual != expected:
                mismatches.append(f"MISMATCH: {rel}")
    if mismatches:
        print(f"FAIL: {len(mismatches)} manifest errors:", file=sys.stderr)
        for m in mismatches[:10]:
            print("  ", m, file=sys.stderr)
        return 1
    print(
        f"PASS: Suite 105B verified — {manifest['total_files']} files "
        f"({manifest['total_figures']} 300-DPI figures), 0 SHA-256 mismatches."
    )
    return 0


def cmd_summary() -> int:
    ms = json.loads((RESULTS_DIR / "105B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    out = {
        "suite": ms["governance"]["suite"],
        "revision": ms["governance"]["revision"],
        "version": ms["governance"]["version"],
        "specification_target": ms["governance"]["specification_target"],
        "counts": ms["counts"],
        "grade_distribution": ms["grade_distribution"],
    }
    print(json.dumps(out, indent=2, allow_nan=False))
    return 0


def cmd_run() -> int:
    modules = [
        "enter_conjectures.suite_105b.run_105bv0_hydrate",
        "enter_conjectures.suite_105b.run_phase1_spatial_metabolism",
        "enter_conjectures.suite_105b.run_phase2_genetics_seaad_epi",
        "enter_conjectures.suite_105b.run_phase3_crossdisorder_pharma_atlas",
    ]
    for mod in modules:
        print(f"[105B] Running {mod} ...")
        res = subprocess.run([sys.executable, "-m", mod], check=False)
        if res.returncode != 0:
            return res.returncode
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 105B CLI")
    parser.add_argument("command", choices=["verify", "summary", "run"])
    args = parser.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
