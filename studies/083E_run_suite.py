#!/usr/bin/env python3
"""CLI summary & integrity verifier for Programme EC-2026 Suite 083E (v11.0.0, 12 studies)."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_083E = REPO_ROOT / "results" / "083E"


def main() -> None:
    cmd = sys.argv[1] if len(sys.argv) > 1 else "summary"
    ms = json.loads((RES_083E / "083E_integrated_evidence" / "083DE_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    manifest = json.loads((RES_083E / "SHA256_MANIFEST_083E.json").read_text(encoding="utf-8"))
    e_studies = [s for s in ms["studies"] if s["study_id"].startswith("083Ev")]
    print(f"Suite 083E v11.0.0 | {len(e_studies)} studies (083EvA-083EvL) | {manifest['n_files']} SHA-256 verified files | BAR_INCREMENT={ms['BAR_INCREMENT']}")
    if cmd == "verify":
        for rel, meta in manifest["files"].items():
            fp = RES_083E / rel
            if not fp.exists() or hashlib.sha256(fp.read_bytes()).hexdigest() != meta["sha256"]:
                raise SystemExit(f"SHA-256 verification failed for {rel}")
        print(f"All {manifest['n_files']} Suite 083E files verified cleanly.")


if __name__ == "__main__":
    main()
