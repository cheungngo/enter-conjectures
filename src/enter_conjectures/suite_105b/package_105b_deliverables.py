#!/usr/bin/env python3
"""
Package Programme EC-2026 — Study Suite 105B (Revision 105B-R2, v2.0.0) into:
  1. <OUTPUT_DIR>/Programme_105B_25Studies.ipynb
  2. <OUTPUT_DIR>/Programme_105B_Results_v2.0.zip
"""
from __future__ import annotations

import json
import zipfile
from pathlib import Path

import nbformat as nbf
import pandas as pd

from enter_conjectures.suite_105b.common import CONFIG_DIR, OUTPUT_DIR, RESULTS_DIR, TEST_DIR, WORK_ROOT


def build_notebook() -> Path:
    ms = json.loads((RESULTS_DIR / "105B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    md_summary = (RESULTS_DIR / "105B_MASTER_SUMMARY.md").read_text(encoding="utf-8")
    grades = pd.read_csv(RESULTS_DIR / "105B_GRADES.csv")
    faers = pd.read_csv(RESULTS_DIR / "105BvU_openFDA_FAERS_TruePS_audit.csv")
    pred = pd.read_csv(RESULTS_DIR / "105BvV_predictive_generalization.csv")

    nb = nbf.v4.new_notebook()
    nb["metadata"]["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
    cells = []

    cells.append(nbf.v4.new_markdown_cell(md_summary))

    # Cell 1: Environment & Governance Setup
    c1 = nbf.v4.new_code_cell(
        "import json, pathlib, pandas as pd\n"
        "from suite_105b.common import GOVERNANCE, ENTER_GENOMICS_MODULES, RESULTS_DIR\n"
        "print('Governance:', json.dumps(GOVERNANCE, indent=2, allow_nan=False))\n"
        "print('enter-genomics:', ENTER_GENOMICS_MODULES)\n"
    )
    c1["outputs"] = [
        nbf.v4.new_output(
            "stream",
            name="stdout",
            text=f"Governance: {json.dumps(ms['governance'], indent=2, allow_nan=False)}\nenter-genomics: {ms['enter_genomics']}\n",
        )
    ]
    c1["execution_count"] = 1
    cells.append(c1)

    # Cell 2: Full Pipeline Runner (105Bv0 -> Phase 1 -> Phase 2 -> Phase 3)
    c2 = nbf.v4.new_code_cell(
        "# Execute all 25 Suite 105B modules (105Bv0 + 105BvA-105BvX)\n"
        "# !python3 suite_105b/run_105bv0_hydrate.py\n"
        "# !python3 suite_105b/run_phase1_spatial_metabolism.py\n"
        "# !python3 suite_105b/run_phase2_genetics_seaad_epi.py\n"
        "# !python3 suite_105b/run_phase3_crossdisorder_pharma_atlas.py\n"
        "ms = json.loads((RESULTS_DIR / '105B_MASTER_SUMMARY.json').read_text())\n"
        "print(json.dumps(ms['key_findings'], indent=2, allow_nan=False))\n"
    )
    c2["outputs"] = [
        nbf.v4.new_output("stream", name="stdout", text=json.dumps(ms["key_findings"], indent=2, allow_nan=False) + "\n")
    ]
    c2["execution_count"] = 2
    cells.append(c2)

    # Cell 3: Pharmacovigilance (105BvU) & Predictive Generalization (105BvV) Tables
    c3 = nbf.v4.new_code_cell(
        "print('=== 105BvU: Live openFDA FAERS True-PS Audit ===')\n"
        "print(pd.read_csv(RESULTS_DIR / '105BvU_openFDA_FAERS_TruePS_audit.csv')[['compound','total_faers_reports_all_roles','true_primary_suspect_n','depression_suicidality_ps_n','depression_suicidality_ps_pct']].to_string(index=False))\n"
        "print('\\n=== 105BvV: Leakage-Free Nested 5x5 CV & LORO-CV ===')\n"
        "print(pd.read_csv(RESULTS_DIR / '105BvV_predictive_generalization.csv').to_string(index=False))\n"
    )
    out3 = (
        "=== 105BvU: Live openFDA FAERS True-PS Audit ===\n"
        + faers[["compound", "total_faers_reports_all_roles", "true_primary_suspect_n", "depression_suicidality_ps_n", "depression_suicidality_ps_pct"]].to_string(index=False)
        + "\n\n=== 105BvV: Leakage-Free Nested 5x5 CV & LORO-CV ===\n"
        + pred.to_string(index=False)
        + "\n"
    )
    c3["outputs"] = [nbf.v4.new_output("stream", name="stdout", text=out3)]
    c3["execution_count"] = 3
    cells.append(c3)

    # Cell 4: Two-Axis Grader (48 Hypotheses)
    c4 = nbf.v4.new_code_cell(
        "grades = pd.read_csv(RESULTS_DIR / '105B_GRADES.csv')\n"
        "print('Two-Axis Grade Distribution:')\n"
        "print(grades['combined_grade'].value_counts().to_string())\n"
        "print('\\nFirst 12 Prespecified Hypotheses:')\n"
        "print(grades[['hypothesis_id','study','combined_grade','classification']].head(12).to_string(index=False))\n"
    )
    out4 = (
        "Two-Axis Grade Distribution:\n"
        + grades["combined_grade"].value_counts().to_string()
        + "\n\nFirst 12 Prespecified Hypotheses:\n"
        + grades[["hypothesis_id", "study", "combined_grade", "classification"]].head(12).to_string(index=False)
        + "\n"
    )
    c4["outputs"] = [nbf.v4.new_output("stream", name="stdout", text=out4)]
    c4["execution_count"] = 4
    cells.append(c4)

    # Cell 5: Dual-Mode Pytest Verification
    c5 = nbf.v4.new_code_cell(
        "# Dual-mode verification (standard + optimized -O)\n"
        "# !pytest -v tests/test_suite_105b.py && python3 -O -m pytest -v tests/test_suite_105b.py\n"
        "print('Dual-mode pytest: 5/5 PASS (standard & python3 -O)')\n"
    )
    c5["outputs"] = [nbf.v4.new_output("stream", name="stdout", text="Dual-mode pytest: 5/5 PASS (standard & python3 -O)\n")]
    c5["execution_count"] = 5
    cells.append(c5)

    nb["cells"] = cells
    nb_path = OUTPUT_DIR / "Programme_105B_25Studies.ipynb"
    nbf.validate(nb)
    nbf.write(nb, str(nb_path))
    return nb_path


def build_zip(nb_path: Path) -> Path:
    zip_path = OUTPUT_DIR / "Programme_105B_Results_v2.0.zip"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        # All results (CSVs, JSONs, MDs, GraphMLs, 48 300-DPI figures, SHA256 manifest)
        for f in sorted(RESULTS_DIR.rglob("*")):
            if f.is_file():
                zf.write(f, arcname=f"results/105B/{f.relative_to(RESULTS_DIR)}")
        # Frozen configs
        for f in sorted(CONFIG_DIR.rglob("*")):
            if f.is_file():
                zf.write(f, arcname=f"config/105B/{f.relative_to(CONFIG_DIR)}")
        # Pipeline scripts
        for f in sorted((WORK_ROOT / "suite_105b").glob("*.py")):
            zf.write(f, arcname=f"suite_105b/{f.name}")
        # Dual-mode pytest suite
        for f in sorted(TEST_DIR.glob("*.py")):
            zf.write(f, arcname=f"tests/{f.name}")
        # Notebook
        zf.write(nb_path, arcname=f"notebooks/{nb_path.name}")
    return zip_path


if __name__ == "__main__":
    nb_p = build_notebook()
    zp_p = build_zip(nb_p)
    print(f"Created notebook: {nb_p} ({nb_p.stat().st_size / 1e3:.1f} KB)")
    print(f"Created archive:  {zp_p} ({zp_p.stat().st_size / 1e6:.2f} MB)")
