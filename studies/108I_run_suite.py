#!/usr/bin/env python3
"""Master CLI runner for Suite 108I (108IvA-108IvT, Molecular Resilience Atlas 8.0)."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from enter_conjectures.suite_108i.core_108i import WorkspacePaths
from enter_conjectures.suite_108i.axis1_a08_turnover import run_axis1
from enter_conjectures.suite_108i.axis2_senescence_te import run_axis2
from enter_conjectures.suite_108i.axis3_causal_genetics import run_axis3
from enter_conjectures.suite_108i.axis4_geroprotectors_pv import run_axis4
from enter_conjectures.suite_108i.axis5_soce_centenarians import run_axis5
from enter_conjectures.suite_108i.axis6_evo_clocks_atlas import run_axis6


def main() -> int:
    paths = WorkspacePaths.discover()
    all_res = {}
    for label, fn in [
        ("Axis I (108IvA-C)", lambda: run_axis1(paths)),
        ("Axis II (108IvD-F)", lambda: run_axis2(paths)),
        ("Axis III (108IvG-I)", lambda: run_axis3(paths)),
        ("Axis IV (108IvJ-L)", lambda: run_axis4(paths)),
        ("Axis V (108IvM-O)", lambda: run_axis5(paths)),
    ]:
        print(f"=== Running {label} ===")
        part = fn()
        all_res.update(part)
        for sid, sr in part.items():
            print(f"  [{sid}] {sr['status']} -> {sr['verdict']}")

    print("=== Running Axis VI (108IvP-T + Atlas 8.0 + 300-DPI Figures + SHA-256) ===")
    part6 = run_axis6(paths, all_res)
    all_res.update(part6)
    for sid, sr in part6.items():
        print(f"  [{sid}] {sr['status']} -> {sr['verdict']}")

    print(f"\nSuite 108I COMPLETE: {len(all_res)}/20 studies written to {paths.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
