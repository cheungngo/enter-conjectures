#!/usr/bin/env python3
"""Unified CLI entrypoint for Programme EC-2026 Suite 110D (110Dv0 + 110DvA-110DvL, Revision 110D-R3, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "110D"


def cmd_summary() -> int:
    ev_path = RESULTS_DIR / "110D_MASTER_EVIDENCE_MATRIX.csv"
    df = pd.read_csv(ev_path)
    print(f"Suite 110D (Revision 110D-R3, ENTER-SIS 4.4) — {len(df)} studies completed")
    for _, r in df.iterrows():
        print(
            f"  {str(r['study_id']):6s} | Rigor={str(r['axis1_study_rigor_grade']):2s} | "
            f"Finding={str(r['axis2_finding_evidence_grade']):44s} | bot_MISS={int(r['n_bot_misses'])}"
        )
    return 0


def cmd_verify() -> int:
    man_path = RESULTS_DIR / "SHA256_MANIFEST_110D.json"
    man = json.loads(man_path.read_text(encoding="utf-8"))
    files = man.get("files", [])
    ok, bad = 0, 0
    for rec in files:
        rel = rec["relative_path"]
        p = RESULTS_DIR / rel
        if not p.is_file():
            print(f"MISSING: {rel}")
            bad += 1
            continue
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        if actual != rec["sha256"]:
            print(f"MISMATCH: {rel}")
            bad += 1
        else:
            ok += 1
    print(f"SHA-256 verification: {ok} OK, {bad} FAILED (total={len(files)})")
    return 0 if bad == 0 else 1


def cmd_run() -> int:
    src_path = str(REPO_ROOT / "src")
    if src_path not in sys.path:
        sys.path.insert(0, src_path)
    from enter_conjectures.suite_110d.study_110dv0 import run_110dv0
    from enter_conjectures.suite_110d.study_110dv_cns import run_110dva, run_110dvb, run_110dvc
    from enter_conjectures.suite_110d.study_110dv_genetics_rna import run_110dvd_and_e, run_110dvf
    from enter_conjectures.suite_110d.study_110dv_periph_comp import run_110dvg, run_110dvh, run_110dvi
    from enter_conjectures.suite_110d.study_110dv_trans import run_110dvj, run_110dvk
    from enter_conjectures.suite_110d.study_110dvl import run_110dvl

    run_110dv0()
    run_110dva()
    run_110dvb()
    run_110dvc()
    run_110dvd_and_e()
    run_110dvf()
    run_110dvg()
    run_110dvh()
    run_110dvi()
    run_110dvj()
    run_110dvk()
    run_110dvl()
    return cmd_verify()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 110D-R3 CLI")
    parser.add_argument("action", nargs="?", default="summary", choices=["summary", "verify", "run"])
    args = parser.parse_args(argv)
    if args.action == "verify":
        return cmd_verify()
    if args.action == "run":
        return cmd_run()
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main())
