#!/usr/bin/env python3
"""
CLI Entrypoint for Suite 108Cv (108CvA–108CvT, v2.1 Audit-Remediated).

Usage:
  python3 studies/108Cv_run_suite.py --stage part1     # Run 108CvA–108CvJ
  python3 studies/108Cv_run_suite.py --stage part2     # Run 108CvK–108CvT
  python3 studies/108Cv_run_suite.py --stage v2_1      # Recompute all 6 v2.1 audit fixes
  python3 studies/108Cv_run_suite.py --stage verify    # Verify SHA-256 manifest in results/108Cv
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SUITE_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_108cv"
RES_DIR = REPO_ROOT / "results" / "108Cv"


def verify_manifest() -> int:
    mp = RES_DIR / "SHA256_MANIFEST.json"
    if not mp.exists():
        print(f"ERROR: Missing manifest {mp}")
        return 1
    manifest = json.loads(mp.read_text())
    ok, failed = 0, 0
    for rel, meta in manifest.items():
        fp = RES_DIR / rel
        if not fp.exists():
            print(f"MISSING: {rel}")
            failed += 1
            continue
        digest = hashlib.sha256(fp.read_bytes()).hexdigest()
        expected = meta["sha256"] if isinstance(meta, dict) else meta
        if digest != expected:
            print(f"MISMATCH: {rel}")
            failed += 1
        else:
            ok += 1
    print(f"SHA-256 verification: {ok} OK, {failed} FAILED (total {len(manifest)} files)")
    return 0 if failed == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="Run or verify Programme EC-2026 Suite 108Cv (v2.1).")
    ap.add_argument("--stage", choices=["part1", "part2", "v2_1", "verify"], default="verify")
    args = ap.parse_args()

    if args.stage == "verify":
        return verify_manifest()
    script_map = {
        "part1": SUITE_DIR / "run_part1_studies.py",
        "part2": SUITE_DIR / "run_part2_studies.py",
        "v2_1": SUITE_DIR / "v2_1_recompute.py",
    }
    return subprocess.call([sys.executable, str(script_map[args.stage])])


if __name__ == "__main__":
    raise SystemExit(main())
