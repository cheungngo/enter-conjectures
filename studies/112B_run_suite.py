#!/usr/bin/env python3
"""Master CLI runner, verifier & summary tool for Programme EC-2026 — Suite 112B-R3 (17 studies: 112Bv0 + 112BvA-112BvP)."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_112b import run_all


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify, summarize, or run Programme EC-2026 Suite 112B-R3")
    ap.add_argument("mode", nargs="?", choices=["verify", "summary", "run"], default="summary")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--summary", action="store_true")
    args = ap.parse_args()
    if args.verify or args.mode == "verify":
        return run_all.verify_manifest()
    if args.summary or args.mode == "summary":
        return run_all.print_summary()
    sys.argv = [sys.argv[0], "run"]
    return run_all.main()


if __name__ == "__main__":
    raise SystemExit(main())
