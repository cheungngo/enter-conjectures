#!/usr/bin/env python3
"""Master CLI runner for Programme EC-2026 Suite 108J-R2 (33 studies: 108Jv0 + 108JvA..108JvAF)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = REPO_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

RESULTS_DIR = REPO_ROOT / "results" / "108J"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_verify() -> int:
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_108J.json").read_text(encoding="utf-8"))
    mapping = man.get("sha256", {})
    if not mapping:
        mapping = {k: (v["sha256"] if isinstance(v, dict) else str(v)) for k, v in man.get("files", {}).items()}
    ok = 0
    failed = 0
    for rel, expected in mapping.items():
        fp = RESULTS_DIR / rel
        if not fp.is_file() or _sha256(fp) != expected:
            print(f"FAIL: {rel}")
            failed += 1
        else:
            ok += 1
    print(f"SHA-256 verification (Suite 108J-R2): {ok} OK, {failed} FAILED (total={len(mapping)})")
    return 0 if failed == 0 else 1


def cmd_summary() -> int:
    fl = json.loads((RESULTS_DIR / "FALSIFICATION_LEDGER_108J.json").read_text(encoding="utf-8"))
    mr = json.loads((RESULTS_DIR / "108J_MASTER_RESULTS.json").read_text(encoding="utf-8"))
    print(f"Suite 108J (Revision 108J-R2, ENTER-SIS 4.4) — {mr.get('n_studies', 33)} studies completed")
    print(f"  36-Hypothesis Verdict Distribution: {fl.get('verdict_distribution')}")
    return 0


def cmd_run() -> int:
    from enter_conjectures.suite_108j.enter_108j_common import BotMissLedger, get_paths
    from enter_conjectures.suite_108j.run_108j_part0_preflight import run_part0
    from enter_conjectures.suite_108j.run_108j_part1_srl_genetics import run_part1
    from enter_conjectures.suite_108j.run_108j_part2_cardiac_expression import run_part2
    from enter_conjectures.suite_108j.run_108j_part3_cardiorenal import run_part3
    from enter_conjectures.suite_108j.run_108j_part4_hematology import run_part4
    from enter_conjectures.suite_108j.run_108j_part5_cardioimmune import run_part5
    from enter_conjectures.suite_108j.run_108j_part6_cardioledger import run_part6
    from enter_conjectures.suite_108j.run_108j_part7_translation import run_part7
    from enter_conjectures.suite_108j.run_108j_part8_adjudication import run_part8, write_sha256_manifest
    from enter_conjectures.suite_108j.figures import generate_all_18_figures

    t0 = time.time()
    get_paths()
    bot_miss = BotMissLedger()
    all_res = {}
    stages = [
        ("Part 0 (108Jv0 Preflight)", lambda: run_part0(bot_miss)),
        ("Part 1 (108JvA-E SRL Genetics)", lambda: run_part1(bot_miss)),
        ("Part 2 (108JvF-J Cardiac Expression)", lambda: run_part2(bot_miss)),
        ("Part 3 (108JvK-N Cardio-Renal)", lambda: run_part3(bot_miss)),
        ("Part 4 (108JvO-R Hematology)", lambda: run_part4(bot_miss)),
        ("Part 5 (108JvS-W Cardio-Immune)", lambda: run_part5(bot_miss)),
        ("Part 6 (108JvX-Z CardioLedger)", lambda: run_part6(bot_miss)),
        ("Part 7 (108JvAA-AD Translation)", lambda: run_part7(bot_miss)),
        ("Part 8 (108JvAE-AF Adjudication)", lambda: run_part8(bot_miss, all_res)),
    ]
    for label, fn in stages:
        res = fn()
        if isinstance(res, dict):
            all_res.update(res)
        print(f"[OK] {label} ({time.time() - t0:.1f}s)")
    generate_all_18_figures()
    write_sha256_manifest()
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 108J-R2 CLI (33 Studies)")
    sub = parser.add_subparsers(dest="command")
    sub.add_parser("verify", help="Verify all 84 SHA-256 sealed artifacts offline")
    sub.add_parser("summary", help="Print 33-study and 36-hypothesis falsification summary")
    sub.add_parser("run", help="Execute live Suite 108J-R2 pipeline")
    args = parser.parse_args()
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary" or args.command is None:
        return cmd_summary()
    if args.command == "run":
        return cmd_run()
    return 0


if __name__ == "__main__":
    sys.exit(main())
