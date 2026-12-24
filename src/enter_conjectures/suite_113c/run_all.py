"""Single-command reproducible runner for Programme EC-2026 Suite 113C-R2 (53 studies)."""

from __future__ import annotations

import json
import sys

from .common import ensure_dirs
from .figures import generate_all_figures
from .stage1_track0_tracks1_2 import run_stage1
from .stage2_tracks3_4_5 import run_stage2
from .stage3_tracks6_7_8_9 import run_stage3
from .stage4_track10_integration import generate_sha256_manifest, run_stage4


def main() -> int:
    ensure_dirs()
    print("[1/5] Running Stage 1 (Track 0 + Tracks I-II: 113Cv0, 113CvA-113CvJ)...")
    s1 = run_stage1()
    print("[2/5] Running Stage 2 (Tracks III-V: 113CvK-113CvY, live GTEx v2 + enter_coloc + enter_mr + enter_spatial)...")
    s2 = run_stage2(s1["ensembl_map"])
    print("[3/5] Running Stage 3 (Tracks VI-IX: 113CvZ-113CvAS, live GSE68719/72962/156926/53987/33855 + 54-tissue GTEx + Open Targets v4)...")
    s3 = run_stage3(s1["ensembl_map"], s2["gtex_bundle"])
    print("[4/5] Running Stage 4 (Track X + Integration: 113CvAT-113CvAZ, 14,592-slot Atlas v3.1 + GraphML KG)...")
    s4 = run_stage4(s1, s2, s3)
    print("[5/5] Generating 12 publication-grade PNG + SVG figures & cryptographic SHA-256 manifest...")
    figs = generate_all_figures(s1, s2, s3, s4)
    manifest = generate_sha256_manifest()
    print(f"Suite 113C-R2 complete: 53 studies, {len(figs)} figure files (12 PNG + 12 SVG), {manifest['total_files']} manifest files.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
