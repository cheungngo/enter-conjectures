#!/usr/bin/env python3
"""
Unified CLI for Programme EC-2026 — Suite 106B (106Bv0 + 106BvA–106BvX, Revision 106B-R2, v2.0.0).

Usage:
    PYTHONPATH=src python3 studies/106B_run_suite.py verify
    PYTHONPATH=src python3 studies/106B_run_suite.py summary
    PYTHONPATH=src python3 studies/106B_run_suite.py run
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "106B"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_verify() -> int:
    manifest_path = RESULTS_DIR / "SHA256_MANIFEST_106B.json"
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
        f"PASS: Suite 106B verified — {manifest['total_files']} files "
        f"({manifest['total_figures']} 300-DPI figures), 0 SHA-256 mismatches."
    )
    return 0


def cmd_summary() -> int:
    ms = json.loads((RESULTS_DIR / "106B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    out = {
        "suite": ms["governance"]["suite"],
        "revision": ms["governance"]["revision"],
        "version": ms["governance"]["version"],
        "specification": ms["governance"]["specification"],
        "studies_completed": ms["studies_completed"],
        "frozen_modules": ms["frozen_modules"],
        "integrated_axes": ms["integrated_axes"],
        "prespecified_hypotheses": ms["prespecified_hypotheses"],
        "forensic_audits_passed": ms["forensic_audits_passed"],
        "figures_generated": ms["figures_generated"],
        "rigor_distribution": ms["rigor_distribution"],
        "finding_distribution": ms["finding_distribution"],
    }
    print(json.dumps(out, indent=2, allow_nan=False))
    return 0


def cmd_run() -> int:
    modules = [
        "enter_conjectures.suite_106b.run_106bv0_hydrate",
        "enter_conjectures.suite_106b.run_phase1_methylation",
        "enter_conjectures.suite_106b.run_phase2_genetics_spatial_models",
        "enter_conjectures.suite_106b.run_phase3_resilience_pharma_atlas",
    ]
    for mod in modules:
        print(f"[106B] Running {mod} ...")
        res = subprocess.run([sys.executable, "-m", mod], check=False)
        if res.returncode != 0:
            return res.returncode
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 106B CLI")
    parser.add_argument("command", choices=["verify", "summary", "run"])
    args = parser.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
