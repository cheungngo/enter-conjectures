#!/usr/bin/env python3
"""Verification & summary CLI for Programme EC-2026 Suite 113C-R2 (53 Live Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "113C"
MANIFEST = RES_DIR / "SHA256_MANIFEST_113C_R2.json"

ALL_53 = (
    ["113Cv0"]
    + [f"113Cv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    + [f"113CvA{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
)


def verify_suite() -> dict:
    if not MANIFEST.is_file():
        raise FileNotFoundError(f"Missing manifest: {MANIFEST}")
    mf = json.loads(MANIFEST.read_text(encoding="utf-8"))
    entries = mf.get("entries", [])
    verified = 0
    for item in entries:
        rel = item["path"]
        p = RES_DIR / rel
        if not p.is_file():
            raise FileNotFoundError(f"Missing artifact in manifest: {rel}")
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        if h != item["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {rel}")
        verified += 1

    json_files = sorted(RES_DIR.rglob("*.json"))
    for jf in json_files:
        obj = json.loads(jf.read_text(encoding="utf-8"))
        json.dumps(obj, allow_nan=False)

    verdicts_present = 0
    for sid in ALL_53:
        sp = RES_DIR / sid / f"{sid}_results.json"
        d = json.loads(sp.read_text(encoding="utf-8"))
        if d.get("verdict"):
            verdicts_present += 1

    ay = json.loads((RES_DIR / "113CvAY" / "113CvAY_results.json").read_text(encoding="utf-8"))
    az = json.loads((RES_DIR / "113CvAZ" / "113CvAZ_results.json").read_text(encoding="utf-8"))
    pngs = sorted((RES_DIR / "figures").glob("*.png"))
    svgs = sorted((RES_DIR / "figures").glob("*.svg"))

    return {
        "suite": "113C",
        "revision": "113C-R2",
        "status": "PASS",
        "sha256_verified": verified,
        "strict_json_count": len(json_files),
        "n_studies": len(ALL_53),
        "non_null_verdicts": verdicts_present,
        "n_hypotheses": ay.get("n_hypotheses", 0),
        "n_figures_png": len(pngs),
        "n_figures_svg": len(svgs),
        "atlas_summary": az.get("atlas_summary", {}),
        "knowledge_graph": az.get("knowledge_graph", {}),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify and summarize Suite 113C-R2.")
    parser.add_argument("--verify", action="store_true", help="Verify SHA-256 manifest and strict JSONs.")
    parser.add_argument("--summary", action="store_true", help="Print JSON summary.")
    args = parser.parse_args()
    out = verify_suite()
    if args.summary or not args.verify:
        print(json.dumps(out, indent=2, allow_nan=False))
    else:
        print(f"Suite 113C-R2 PASS: {out['sha256_verified']} SHA-256 verified, {out['strict_json_count']} strict JSONs, {out['non_null_verdicts']}/53 verdicts")
    return 0


if __name__ == "__main__":
    sys.exit(main())
