#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 086S vNext (086S v4.0 - 086SvE v8.0)."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "086S"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_086s"
MANIFEST_PATH = RES_DIR / "SHA256_MANIFEST_086S.json"

ARMS = {
    "086S": ("086S_v4_EnterTWAS_witness.json", "arm_086s_v4.py"),
    "086SvB": ("086SvB_v6_xQTL_SMR_Coloc_witness.json", "arm_086svb_v6.py"),
    "086SvC": ("086SvC_v7_Unified_NVU_Spatial_CGR_witness.json", "arm_086svc_v7.py"),
    "086SvD": ("086SvD_v4_AgeingClocks_MultiAxis_FAERS_witness.json", "arm_086svd_v4.py"),
    "086SvE": ("086SvE_v8_DenseLD_GReX_Extra3p21_witness.json", "arm_086sve_v8.py"),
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
    print(f"Suite 086S SHA-256 verification: {ok} OK, {failed} FAILED (total={len(files_map)})")
    return 0 if failed == 0 else 1


def cmd_summary() -> int:
    print("Suite 086S vNext (ENTER-SIS 4.4) Execution Witness Summary:")
    for arm, (wname, _) in ARMS.items():
        w = json.loads((RES_DIR / wname).read_text(encoding="utf-8"))
        locks = w.get("epistemic_locks", {})
        sm = w.get("summary_metrics", {})
        bm = sm.get("missing_traits_bot_MISS", [])
        bm_count = len(bm) if isinstance(bm, (dict, list)) else 0
        print(
            f"  {arm} v{w.get('version')} | enter_sis={w.get('enter_sis_version')} "
            f"| enter_core={w.get('enter_core_version')} | bar_inc={locks.get('BAR_INCREMENT')} "
            f"| outputs={len(w.get('outputs', []))} | bot_MISS={bm_count}"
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
    parser = argparse.ArgumentParser(description="Suite 086S vNext CLI")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("verify", help="Verify dual-schema SHA-256 manifest for results/086S/")
    sub.add_parser("summary", help="Print ENTER-EXECUTION-WITNESS/1.0 summary for all 5 arms")
    p_run = sub.add_parser("run", help="Run one or all Suite 086S arms")
    p_run.add_argument("--arm", default="ALL", choices=["ALL", *ARMS.keys()])
    args = parser.parse_args(argv)
    if args.cmd == "verify":
        return cmd_verify()
    if args.cmd == "summary":
        return cmd_summary()
    return cmd_run(args.arm)


if __name__ == "__main__":
    raise SystemExit(main())
