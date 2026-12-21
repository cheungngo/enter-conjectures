#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 105A vNext (105AvA v7.0 - 105AvE v7.0)."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "105A"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_105a"
MANIFEST_PATH = RES_DIR / "SHA256_MANIFEST_105A.json"

ARMS = {
    "105AvA": ("105AvA_7.0_execution_witness.json", "105AvA_v7.py"),
    "105AvB": ("105AvB_5.0_execution_witness.json", "105AvB_v5.py"),
    "105AvC": ("105AvC_6.0_execution_witness.json", "105AvC_v6.py"),
    "105AvD": ("105AvD_7.0_execution_witness.json", "105AvD_v7.py"),
    "105AvE": ("105AvE_7.0_execution_witness.json", "105AvE_v7.py"),
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_verify() -> int:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    files_map = manifest.get("files", {})
    ok = 0
    failed = 0
    for rel, expected in files_map.items():
        p = RES_DIR / rel
        if not p.is_file() or _sha256(p) != expected:
            print(f"FAIL: {rel}")
            failed += 1
        else:
            ok += 1
    print(f"Suite 105A SHA-256 verification: {ok} OK, {failed} FAILED (total={len(files_map)})")
    return 0 if failed == 0 else 1


def cmd_summary() -> int:
    print("Suite 105A vNext (ENTER-SIS 4.4) Execution Witness Summary:")
    for arm, (wname, _) in ARMS.items():
        w = json.loads((RES_DIR / wname).read_text(encoding="utf-8"))
        bm = len(w.get("missingness_ledger", []))
        print(
            f"  {arm} v{w.get('version')} | stage={w.get('stage')} | validation={w.get('validation')} "
            f"| mode={w.get('execution_mode')} | outputs={w.get('n_outputs_hashed')} | bot_MISS={bm}"
        )
    return 0


def cmd_run(arm: str) -> int:
    targets = list(ARMS.keys()) if arm == "ALL" else [arm]
    for a in targets:
        if a not in ARMS:
            print(f"Unknown arm: {a}", file=sys.stderr)
            return 2
        script = PKG_DIR / ARMS[a][1]
        subprocess.run([sys.executable, "-W", "error", str(script)], check=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Suite 105A vNext CLI")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("verify", help="Verify dual-schema SHA-256 manifest for results/105A/")
    sub.add_parser("summary", help="Print ENTER-EXECUTION-WITNESS/1.0 summary for all 5 arms")
    p_run = sub.add_parser("run", help="Run one or all Suite 105A arms")
    p_run.add_argument("--arm", default="ALL", choices=["ALL", *ARMS.keys()])
    args = parser.parse_args(argv)
    if args.cmd == "verify":
        return cmd_verify()
    if args.cmd == "summary":
        return cmd_summary()
    return cmd_run(args.arm)


if __name__ == "__main__":
    raise SystemExit(main())
