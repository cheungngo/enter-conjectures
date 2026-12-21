#!/usr/bin/env python3
"""Build unified Colab-portable Jupyter notebook Programme_103E_7Studies.ipynb containing all 7 upgraded arms."""
from __future__ import annotations

import json
import os
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
REPO_ROOT = SCRIPTS.parents[2]
OUT_NB = Path(
    os.environ.get(
        "EC2026_103E_NOTEBOOK_OUT",
        str(REPO_ROOT / "notebooks" / "Programme_103E_7Studies.ipynb"),
    )
)

ARMS = [
    ("Shared Runtime: ENTER-SIS 4.4 / enter-genomics v0.10.0 Utilities", "enter_103e_common.py"),
    ("Study 103EvA v9.0 — 19-Target cis-MR Prior Sensitivity, LOTO ACAT & Live Ensembl/GTEx v2", "arm_103eva_v9.py"),
    ("Study 103EvB v4.0 — Tension-1 PDE4C/CIST1 Forensic Audit & Molecular Distinguishability", "arm_103evb_v4.py"),
    ("Study 103EvC v7.0 — Single-Cell + Visium Spatial Attenuation, Perm10k cis-Chi2 & CRLF2 PAR1", "arm_103evc_v7.py"),
    ("Study 103EvD v10.0 — Cross-Cohort Barrier/cAMP Meta-Analysis, GWAS v2 & Chr11q13.1 Coloc", "arm_103evd_v10.py"),
    ("Study 103EvE v5.0 — NNLS Deconvolution Meta-Analysis, DeLong Meta-AUC & 3-Trial DiD Scorecard", "arm_103eve_v5.py"),
    ("Study 103EvF v4.0 — Epigenetic Scar Retention, NB-UVB Reversal & PBMC lambda_GC Deconvolution", "arm_103evf_v4.py"),
    ("Study 103EvG v4.0 — Live OpenFDA Element-Wise True-PS Audit & BrainSpan Donor-DEFF Sensitivity", "arm_103evg_v4.py"),
]


def md_cell(text: str) -> dict:
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": [line + "\n" for line in text.splitlines()],
    }


def code_cell(code: str) -> dict:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in code.splitlines()],
    }


def main() -> None:
    cells = [
        md_cell(
            "# Study 103E vNext (103EvA v9.0 – 103EvG v4.0) — ENTER-SIS 4.4 Unified Notebook\n"
            "\n"
            "Upgraded under **ENTER-SIS 4.4** using `cheungngo/enter-genomics` v0.10.0 (`BAR_INCREMENT = 0`, "
            "`PUBLIC_DATA_ONLY = True`, typed `bot_MISS != 0.0`, `ENTER-EXECUTION-WITNESS/1.0`, SHA-256 manifests).\n"
            "\n"
            "Portable across Google Colab (configure `EC2026_103E_DATA_DIR` / `COLAB_DRIVE_MOUNT`) and standalone Linux VM."
        ),
        code_cell(
            "# Optional Colab Setup: mount Google Drive & install cheungngo/enter-genomics\n"
            "import os\n"
            "try:\n"
            "    from google.colab import drive\n"
            "    mount_pt = os.environ.get('COLAB_DRIVE_MOUNT', 'drive_mount')\n"
            "    drive.mount(mount_pt)\n"
            "except ImportError:\n"
            "    print('Standalone VM environment detected.')\n"
            "# !pip install -q git+https://github.com/cheungngo/enter-genomics.git\n"
        ),
    ]

    for title, fname in ARMS:
        cells.append(md_cell(f"## {title}"))
        src = (SCRIPTS / fname).read_text(encoding="utf-8")
        cells.append(code_cell(src))

    nb = {
        "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.11"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    OUT_NB.parent.mkdir(parents=True, exist_ok=True)
    OUT_NB.write_text(json.dumps(nb, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Built unified notebook: {OUT_NB} ({len(cells)} cells, {OUT_NB.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
