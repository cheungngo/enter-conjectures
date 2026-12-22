#!/usr/bin/env python3
"""
Programme 084C (084CvA–084CvT) — Master Pipeline Orchestrator
ENTER-SIS 4.4 | Version 2.0.0 | PUBLIC_DATA_ONLY=True | BAR_INCREMENT=0

Runs all four modular execution stages in sequence:
  1. Part I   (084CvA–084CvC): Subtype TWAS, LOO-SIRT5, GTEx v8 eQTL Audit, MDD x BC Geometry & TOST
  2. Part II  (084CvD–084CvJ): scRNA Audit, Wu Visium Spatial, TCGA+METABRIC Meta, CPTAC, DepMap, GSE25066 pCR, FAERS/CT.gov
  3. Part III (084CvK–084CvR): BRCA1-BARD1, NAD+ OXPHOS-Adj, Ca2+/ER, Polyamine/Senescence, CCT/TRiC, Immune/SASP, Methylation, Telomeres
  4. Part IV  (084CvS–084CvT): CGR Atlas, Zero-Leakage TCGA->METABRIC Benchmark, 6x 300-DPI Figures, Ledgers & SHA-256 Manifest
"""

import subprocess
import sys
import time
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
STAGES = [
    ("Part I (084CvA–084CvC: Genetics & Cross-Trait Geometry)", "run_084c_part1_genetics.py"),
    ("Part II (084CvD–084CvJ: Cellular, Spatial, Multi-Omics & Clinical)", "run_084c_part2_cellular_clinical.py"),
    ("Part III (084CvK–084CvR: Cellular Maintenance & Epigenetic Audits)", "run_084c_part3_maintenance.py"),
    ("Part IV (084CvS–084CvT: Integration, Figures & SHA-256 Provenance)", "run_084c_part4_integration.py"),
]


def main() -> int:
    t0 = time.time()
    print("=" * 78)
    print("PROGRAMME 084C (084CvA–084CvT) | ENTER-SIS 4.4 | v2.0.0")
    print("=" * 78)
    for label, script_name in STAGES:
        script_path = SCRIPTS_DIR / script_name
        print(f"\n>>> Running {label}: {script_path.name}")
        ts = time.time()
        res = subprocess.run([sys.executable, str(script_path)], check=False)
        elapsed = time.time() - ts
        if res.returncode != 0:
            print(f"[FAIL] {script_name} exited with code {res.returncode} ({elapsed:.1f}s)")
            return res.returncode
        print(f"[PASS] {script_name} completed in {elapsed:.1f}s")

    total = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL 20 STUDIES (084CvA–084CvT) COMPLETED SUCCESSFULLY in {total:.1f}s")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
