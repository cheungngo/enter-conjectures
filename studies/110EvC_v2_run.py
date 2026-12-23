#!/usr/bin/env python3
"""CLI runner for upgraded Study 110EvC v2.0 (Revision 110E-R3)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_110e.study_110evc_v2.config import DEFAULT_DATA_DIR, DEFAULT_RESULTS_DIR
from enter_conjectures.suite_110e.study_110evc_v2.io_stream import sha256_file
from enter_conjectures.suite_110e.study_110evc_v2.pipeline import run_pipeline


def cmd_verify(results_dir: Path) -> int:
    man_path = results_dir / "SHA256_MANIFEST_110EvC_v2.json"
    man = json.loads(man_path.read_text(encoding="utf-8"))
    mapping = man["sha256"]
    ok = 0
    failed = 0
    for rel, expected in mapping.items():
        fp = results_dir / rel
        if not fp.is_file() or sha256_file(fp) != expected:
            print(f"FAIL: {rel}")
            failed += 1
        else:
            ok += 1
    print(f"SHA-256 verification (110EvC v2.0): {ok} OK, {failed} FAILED (total={len(mapping)})")
    return 0 if failed == 0 else 1


def cmd_summary(results_dir: Path) -> int:
    res = json.loads((results_dir / "110EvC_v2_result.json").read_text(encoding="utf-8"))
    print(f"Study {res['study_id']} v{res['version']} ({res['suite_revision']}, ENTER-SIS {res['enter_sis']})")
    print(f"  enter-genomics wired: {res['enter_genomics_wiring']['enter_genomics_wired']} ({res['enter_genomics_wiring']['versions']})")
    print(f"  Nuclei: {res['dataset_witness']['n_nuclei']:,} | Genes: {res['dataset_witness']['n_genes']:,}")
    print(f"  Verdict Distribution: {res['verdict_distribution']}")
    print(f"  Figures: {len(res['figures_generated'])}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 110EvC v2.0 CLI")
    parser.add_argument("--run", action="store_true", help="Run full live 110EvC v2.0 pipeline")
    parser.add_argument("--verify", action="store_true", help="Verify SHA-256 sealed result artifacts")
    parser.add_argument("--summary", action="store_true", help="Print concise summary of results")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    args = parser.parse_args()

    if args.run:
        run_pipeline(data_dir=args.data_dir, results_dir=args.results_dir)
        return cmd_summary(args.results_dir)
    if args.verify:
        return cmd_verify(args.results_dir)
    if args.summary:
        return cmd_summary(args.results_dir)
    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
