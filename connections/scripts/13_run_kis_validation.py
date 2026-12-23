#!/usr/bin/env python3
"""ENTER-CONNECTIONS pipeline step script."""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for _src in (ROOT / "src", ROOT.parent / "src"):
    if _src.is_dir() and str(_src) not in sys.path:
        sys.path.insert(0, str(_src))

from enter_connections.validation.kis_validator import run_kis_validation

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-manifest", action="store_true")
    args = ap.parse_args()
    res = run_kis_validation(ROOT, check_manifest=args.check_manifest)
    print(json.dumps(res, indent=2))
    return 0 if res["all_passed"] else 1

if __name__ == "__main__":
    raise SystemExit(main())
