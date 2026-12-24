#!/usr/bin/env python3
"""CLI verifier and summary reporter for Suite REV002A (Revision REV002A-R1, v1.0.0)."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "REV002A"
STUDY_IDS = (
    "REV002Av0", "REV002AvA", "REV002AvB", "REV002AvC", "REV002AvD",
    "REV002AvE", "REV002AvF", "REV002AvG", "REV002AvH",
)


def verify_suite() -> dict:
    manifest_p = RESULTS_DIR / "SHA256_MANIFEST_REV002A.json"
    if not manifest_p.is_file():
        raise FileNotFoundError(f"Missing manifest: {manifest_p}")
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    if manifest.get("schema") != "ENTER-SHA256-MANIFEST/2.0":
        raise ValueError(f"Unexpected manifest schema: {manifest.get('schema')}")
    checked = 0
    for entry in manifest["files"]:
        fp = RESULTS_DIR / entry["path"]
        if not fp.is_file():
            raise FileNotFoundError(f"Missing manifest entry: {entry['path']}")
        digest = hashlib.sha256(fp.read_bytes()).hexdigest()
        if digest != entry["sha256"] or digest != manifest["checksums"].get(entry["path"]):
            raise ValueError(f"SHA-256 mismatch for {entry['path']}")
        checked += 1

    verdicts = {}
    total_bot_miss = 0
    for sid in STUDY_IDS:
        sp = RESULTS_DIR / "studies" / f"{sid}.json"
        raw = sp.read_text(encoding="utf-8")
        if "NaN" in raw or "Infinity" in raw:
            raise ValueError(f"Non-RFC-8259 token in {sid}")
        data = json.loads(raw)
        verdicts[sid] = data.get("verdict", "UNKNOWN")
        if sid != "REV002AvH":
            total_bot_miss += int(data.get("bot_miss_count", 0))
    return {
        "suite": "REV002A",
        "version": "1.0.0",
        "studies": len(STUDY_IDS),
        "manifest_files_verified": checked,
        "verdicts": verdicts,
        "total_bot_miss": total_bot_miss,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify or summarize Suite REV002A (REV002A-R1).")
    parser.add_argument("--verify", action="store_true", help="Verify SHA-256 manifest and RFC-8259 study JSONs.")
    parser.add_argument("--summary", action="store_true", help="Print per-study verdict summary.")
    args = parser.parse_args()
    if not args.verify and not args.summary:
        args.verify = True
        args.summary = True
    report = verify_suite()
    if args.verify:
        print(
            f"[REV002A v{report['version']}] Verified {report['studies']} studies and "
            f"{report['manifest_files_verified']} SHA-256 manifest entries (total bot_MISS={report['total_bot_miss']})."
        )
    if args.summary:
        for sid, v in report["verdicts"].items():
            print(f"  {sid:10s} : {v}")


if __name__ == "__main__":
    main()
