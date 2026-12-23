#!/usr/bin/env python3
"""Unified CLI wrapper for natively integrated enter-connections (ENTER-KG / ENTER-KIS 1.0)."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
CONN_ROOT = REPO_ROOT / "connections"
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from enter_connections.cli import main as ec_cli_main
from enter_connections.validation.kis_validator import run_kis_validation


def main() -> int:
    ap = argparse.ArgumentParser(description="Run, verify, or query integrated enter-connections (ENTER-KG).")
    ap.add_argument("action", nargs="?", choices=["rebuild", "verify", "summary", "cli"], default="summary")
    ap.add_argument("extra", nargs=argparse.REMAINDER)
    args = ap.parse_args()

    if args.action == "rebuild":
        cmd = [sys.executable, str(CONN_ROOT / "scripts" / "15_run_complete_pipeline.py"), "--source", str(REPO_ROOT)]
        return subprocess.run(cmd, cwd=str(CONN_ROOT)).returncode

    if args.action == "verify":
        res = run_kis_validation(CONN_ROOT, check_manifest=True)
        print(json.dumps({
            "governance": "ENTER-KIS 1.0",
            "total_rules": res["total_rules"],
            "passed": res.get("passed", sum(1 for r in res["results"] if r["passed"])),
            "all_passed": res["all_passed"],
        }, indent=2, allow_nan=False))
        return 0 if res["all_passed"] else 1

    if args.action == "summary":
        kdir = CONN_ROOT / "knowledge"
        out = {
            "provenance": json.loads((kdir / "provenance.json").read_text(encoding="utf-8"))["counts"],
            "graph": json.loads((kdir / "graph_summary.json").read_text(encoding="utf-8")),
            "connections": json.loads((kdir / "connections_summary.json").read_text(encoding="utf-8")),
            "contradictions": json.loads((kdir / "contradictions_summary.json").read_text(encoding="utf-8")),
            "insights": json.loads((kdir / "insights_summary.json").read_text(encoding="utf-8")),
            "hypotheses": json.loads((kdir / "hypotheses_summary.json").read_text(encoding="utf-8")),
        }
        print(json.dumps(out, indent=2, allow_nan=False))
        return 0

    return ec_cli_main(args.extra)


if __name__ == "__main__":
    raise SystemExit(main())
