#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Build the unified, AST-verified Colab notebook for Study 086S-EnterTWAS vNext
combining enter_sis44_runtime.py and all 5 upgraded arms (covering all 10 original cells).
"""
from __future__ import annotations

import ast
import json
import os
from pathlib import Path

SCRIPTS_DIR = Path(os.environ.get("EC2026_086S_SCRIPTS_DIR", str(Path(__file__).resolve().parent)))
NB_PATH = Path(os.environ.get("EC2026_086S_NOTEBOOK_PATH", str(Path(__file__).resolve().parents[3] / "notebooks" / "Programme_086S_5Studies.ipynb")))

SECTIONS = [
    (
        "# Study 086S-EnterTWAS vNext (ENTER-SIS 4.4 / `cheungngo/enter-genomics` v0.10.0)\n"
        "Unified publication-grade Colab notebook upgrading all 10 original cells (`086Sv3-EnterTWAS`, `086SvB`, `086SvBp2`, `086SvC`, `086SvCp2`, `086SvD`, `086SvDp2`, `086SvDp3`, `086SvE`, `086SvEp2`) to **ENTER-SIS 4.4** (`enter_core` v2.1.0, `BAR_INCREMENT=0`, typed `bot_MISS != 0.0`, SHA-256 `ENTER-EXECUTION-WITNESS/1.0`, and live OpenFDA FAERS True-PS pharmacovigilance).\n",
        None,
    ),
    ("## Cell 1 — Shared ENTER-SIS 4.4 Runtime (`enter_sis44_runtime.py`)", "enter_sis44_runtime.py"),
    ("## Cell 2 — Arm 086S v4.0-EnterGenomics (51-Pathway Pan-Psychiatric Enter-TWAS)", "086S_v4_EnterTWAS.py"),
    ("## Cell 3 — Arm 086SvB v6.0-EnterGenomics (1,140-Pair Brain xQTL SMR/HEIDI/Coloc + CD40 Deep-Dive)", "086SvB_v6_xQTL_SMR_Coloc.py"),
    ("## Cell 4 — Arm 086SvC v7.0-EnterGenomics (Bryois 8-Cell-Type eQTLs, VIF Pathways, Spatial & MAPK3 AP Audit)", "086SvC_v7_Unified_NVU_Spatial_CGR.py"),
    ("## Cell 5 — Arm 086SvD v4.0-EnterGenomics (Ageing Clocks, Effective Rank, Pareto Frontier & Live OpenFDA FAERS True-PS)", "086SvD_v4_AgeingClocks_MultiAxis_FAERS.py"),
    ("## Cell 6 — Arm 086SvE v8.0-EnterGenomics (Dense-LD chr3p21/MHC 6p21 GReX Kriging & Extra-3p21 Redox-Chromatin)", "086SvE_v8_DenseLD_GReX_Extra3p21.py"),
    ("## Cell 7 — Publication-Grade 300-DPI Figure Suite (`generate_086s_figures.py`)", "generate_086s_figures.py"),
]


def main() -> None:
    cells = []
    for title_md, fname in SECTIONS:
        cells.append({
            "cell_type": "markdown",
            "metadata": {},
            "source": [line + "\n" for line in title_md.splitlines()],
        })
        if fname is not None:
            src = (SCRIPTS_DIR / fname).read_text(encoding="utf-8")
            ast.parse(src, filename=fname)  # Strict AST verification
            cells.append({
                "cell_type": "code",
                "execution_count": None,
                "metadata": {},
                "outputs": [],
                "source": [line + "\n" for line in src.splitlines()],
            })

    nb = {
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {
            "kernelspec": {
                "display_name": "Python 3",
                "language": "python",
                "name": "python3",
            },
            "language_info": {
                "name": "python",
                "version": "3.11",
            },
        },
        "cells": cells,
    }
    NB_PATH.write_text(json.dumps(nb, indent=2), encoding="utf-8")
    print(f"BUILT & AST-VERIFIED NOTEBOOK: {NB_PATH} ({len(cells)} cells, {NB_PATH.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
