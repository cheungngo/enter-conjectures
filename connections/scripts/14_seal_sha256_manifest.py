#!/usr/bin/env python3
"""ENTER-CONNECTIONS pipeline step script."""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for _src in (ROOT / "src", ROOT.parent / "src"):
    if _src.is_dir() and str(_src) not in sys.path:
        sys.path.insert(0, str(_src))

from enter_connections.provenance.manifest import build_sha256_manifest

def main() -> int:
    files = [
        *(ROOT / "knowledge").glob("*.jsonl"),
        *(ROOT / "knowledge").glob("*.json"),
        *(ROOT / "knowledge" / "scientific_bridges").glob("*.md"),
        *(ROOT / "reports").glob("*.md"),
        *(ROOT / "llm_exports").glob("*.md"),
        ROOT / "llm_exports" / "json" / "programme_context_bundle.json",
        ROOT / "dashboard" / "index.html",
    ]
    manifest = build_sha256_manifest(ROOT, [p for p in files if p.is_file()], ROOT / "manifests" / "SHA256_MANIFEST.json")
    print(json.dumps({"schema": manifest["schema"], "file_count": manifest["file_count"]}, indent=2))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
