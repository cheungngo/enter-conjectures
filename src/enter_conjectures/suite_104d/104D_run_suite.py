"""
Programme EC-2026 — Suite 104D Master Runner (27 Studies: 104Dv0 + 104DvA-104DvZ).
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

SCRIPTS = [
    "run_104dv0_preflight.py",
    "run_track1.py",
    "run_track2.py",
    "run_track3.py",
    "run_track4.py",
    "run_track5.py",
    "run_track6.py",
    "run_track7.py",
    "make_figures_104d.py",
]


def main() -> None:
    for sc in SCRIPTS:
        print(f"\n>>> Executing {sc} ...")
        subprocess.run([sys.executable, str(Path(__file__).resolve().parent / sc)], check=True)
    print("\n>>> Running Dual-Mode Pytest (python3 & python3 -O) ...")
    subprocess.run([sys.executable, "-m", "pytest", "-v", str(Path(__file__).resolve().parents[3] / "tests" / "test_suite_104d.py")], check=True)
    subprocess.run([sys.executable, "-O", "-m", "pytest", "-v", str(Path(__file__).resolve().parents[3] / "tests" / "test_suite_104d.py")], check=True)
    print("\n=== Programme EC-2026 Suite 104D (27/27 Studies) COMPLETE & VERIFIED ===")


if __name__ == "__main__":
    main()
