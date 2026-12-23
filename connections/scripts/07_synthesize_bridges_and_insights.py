#!/usr/bin/env python3
"""ENTER-CONNECTIONS pipeline step script."""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for _src in (ROOT / "src", ROOT.parent / "src"):
    if _src.is_dir() and str(_src) not in sys.path:
        sys.path.insert(0, str(_src))

from enter_connections.synthesis.engine import synthesize_bridges_and_insights

def main() -> int:
    print(json.dumps(synthesize_bridges_and_insights(ROOT), indent=2))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
