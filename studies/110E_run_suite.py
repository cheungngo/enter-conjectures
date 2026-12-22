#!/usr/bin/env python3
"""Master CLI runner for Programme EC-2026 — Suite 110E-R2 (33 Studies: 110Ev0 + 110EvA-110EvAF)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

RESULTS_DIR = ROOT / "results" / "110E"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_verify() -> int:
    man_path = RESULTS_DIR / "SHA256_MANIFEST_110E.json"
    man = json.loads(man_path.read_text(encoding="utf-8"))
    mapping = man.get("sha256", man.get("artifacts", {}))
    ok = 0
    failed = 0
    for rel, expected in mapping.items():
        fp = RESULTS_DIR / rel
        if not fp.is_file() or _sha256(fp) != expected:
            print(f"FAIL: {rel}")
            failed += 1
        else:
            ok += 1
    print(f"SHA-256 verification (Suite 110E-R2): {ok} OK, {failed} FAILED (total={len(mapping)})")
    return 0 if failed == 0 else 1


def cmd_summary() -> int:
    fl = json.loads((RESULTS_DIR / "FALSIFICATION_LEDGER_110E.json").read_text(encoding="utf-8"))
    atlas = json.loads((RESULTS_DIR / "110E_EVIDENCE_ATLAS.json").read_text(encoding="utf-8"))
    print("Suite 110E (Revision 110E-R2, ENTER-SIS 4.4) — 33 studies completed (110Ev0 + 110EvA-110EvAF)")
    print(f"  30-Hypothesis Verdict Distribution: {fl.get('verdict_distribution')}")
    cells = atlas.get("cells", [])
    n_obs = sum(1 for c in cells if c.get("status") == "OBSERVED")
    n_miss = len(cells) - n_obs
    print(f"  700-Cell Evidence Atlas: total={len(cells)}, observed={n_obs}, missing={n_miss}")
    return 0


def cmd_run(skip_fetch: bool, tracks: list[str]) -> int:
    from enter_conjectures.suite_110e.fetch_110e_public import fetch_all_public
    from enter_conjectures.suite_110e.run_110e_part0_preflight import run_preflight
    from enter_conjectures.suite_110e.run_110e_part1_cns_spatial import run_track1
    from enter_conjectures.suite_110e.run_110e_part2_c9orf72 import run_track2
    from enter_conjectures.suite_110e.run_110e_part3_rna_processing import run_track3
    from enter_conjectures.suite_110e.run_110e_part4_genetics import run_track4
    from enter_conjectures.suite_110e.run_110e_part5_peripheral import run_track5
    from enter_conjectures.suite_110e.run_110e_part6_cgr_atlas import run_track6
    from enter_conjectures.suite_110e.run_110e_part7_translation import run_track7
    from enter_conjectures.suite_110e.run_110e_part8_adjudication import run_track8

    if not skip_fetch:
        fetch_all_public()
    dispatch = {
        "0": run_preflight,
        "1": run_track1,
        "2": run_track2,
        "3": run_track3,
        "4": run_track4,
        "5": run_track5,
        "6": run_track6,
        "7": run_track7,
        "8": run_track8,
    }
    for t in tracks:
        if t in dispatch:
            dispatch[t]()
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 110E-R2 CLI (33 Studies)")
    sub = parser.add_subparsers(dest="command")
    sub.add_parser("verify", help="Verify all 58 SHA-256 sealed artifacts offline")
    sub.add_parser("summary", help="Print 33-study and 30-hypothesis falsification summary")
    p_run = sub.add_parser("run", help="Execute live Suite 110E-R2 tracks")
    p_run.add_argument("--skip-fetch", action="store_true", help="Skip live public dataset download")
    p_run.add_argument("--tracks", nargs="+", default=["0", "1", "2", "3", "4", "5", "6", "7", "8"])
    args = parser.parse_args()
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary" or args.command is None:
        return cmd_summary()
    if args.command == "run":
        return cmd_run(args.skip_fetch, args.tracks)
    return 0


if __name__ == "__main__":
    sys.exit(main())
