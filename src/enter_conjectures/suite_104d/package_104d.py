#!/usr/bin/env python3
"""Package Programme EC-2026 Suite 104D v1.0 into unified .ipynb and .zip deliverables."""
from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path

WORK = Path(os.environ.get("SUITE_104D_WORK_DIR", str(Path(tempfile.gettempdir()) / "104d_work")))
OUT_DIR = Path(os.environ.get("SUITE_104D_OUT_DIR", str(WORK / "output")))
INTERMEDIATE_DL = Path(os.environ.get("SUITE_104D_DL_DIR", str(Path(tempfile.gettempdir()) / "104d_dl")))

NB_PATH = OUT_DIR / "Programme_104D_27Studies.ipynb"
ZIP_PATH = OUT_DIR / "Programme_104D_Results_v1.0.zip"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_md_cell(text: str) -> dict:
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": [line + "\n" for line in text.splitlines()],
    }


def make_code_cell(code: str) -> dict:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in code.splitlines()],
    }


def build_notebook() -> dict:
    cells = [
        make_md_cell(
            "# Programme EC-2026 — Study Suite 104D v1.0 (27 Studies: `104Dv0` + `104DvA`–`104DvZ`)\n\n"
            "**Governance:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, "
            "`MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, `DONOR_LEVEL_INFERENCE=True`, `COMPARTMENT_QUARANTINE=True`, "
            "`PHENOTYPE_QUARANTINE=True`, `DIRECT_COMPOUND_QUARANTINE=True`, `STRICT_RFC8259_JSON=True`, `DUAL_MODE_PYTEST=True`)  \n"
            "**Algorithms:** `cheungngo/enter-genomics` (`enter_core 2.1.0`, `enter_coloc 3.1.0`, `enter_cell 0.1.0`)  \n"
            "**Methodological Inspiration:** `cheungngo/enter-conjectures`\n\n"
            "This notebook reproduces all 27 studies across 7 tracks, generates all 6 × 300-DPI publication figures, "
            "and runs dual-mode `pytest` verification (standard mode and `python3 -O`)."
        ),
        make_code_cell(
            "# 1. Environment setup & enter-genomics installation (Colab / local Jupyter)\n"
            "import os, sys, subprocess, json\n"
            "from pathlib import Path\n\n"
            "try:\n"
            "    import enter_core, enter_coloc, enter_cell\n"
            "except ImportError:\n"
            "    subprocess.check_call([\n"
            "        sys.executable, '-m', 'pip', 'install', '-q',\n"
            "        'git+https://github.com/cheungngo/enter-genomics.git',\n"
            "        'scipy', 'statsmodels', 'scikit-learn', 'pandas', 'pyarrow', 'openpyxl', 'matplotlib', 'pytest'\n"
            "    ])\n"
            "    import enter_core, enter_coloc, enter_cell\n\n"
            "print('enter_core:', getattr(enter_core, '__version__', 'installed'))\n"
            "print('enter_coloc:', getattr(enter_coloc, '__version__', 'installed'))\n"
            "print('enter_cell:', getattr(enter_cell, '__version__', 'installed'))"
        ),
        make_code_cell(
            "# 2. Locate Suite 104D source directory (unzipped archive or local workspace)\n"
            "CANDIDATES = [Path('.'), Path(tempfile.gettempdir()) / '104d_work', Path('Programme_104D_Results_v1.0')]\n"
            "SUITE_ROOT = next((p for p in CANDIDATES if (p / 'src' / '104D_run_suite.py').exists()), Path('.'))\n"
            "SRC_DIR = SUITE_ROOT / 'src'\n"
            "if str(SRC_DIR.resolve()) not in sys.path:\n"
            "    sys.path.insert(0, str(SRC_DIR.resolve()))\n"
            "print('SUITE_ROOT:', SUITE_ROOT.resolve())"
        ),
        make_md_cell(
            "## Track 0 — Mandatory Public-Data Preflight (`104Dv0`)\n"
            "Acquires 21 live public datasets (`MitoCarta 3.0`, 19 GEO/snRNA cohorts, `AnAge` Build 15), "
            "computes SHA-256 checksums, verifies G01–G15 integrity gates, and maps probes/transcripts to HGNC symbols."
        ),
        make_code_cell(
            "env = os.environ.copy()\n"
            "env['PYTHONPATH'] = str(SRC_DIR.resolve())\n"
            "subprocess.check_call([sys.executable, str(SRC_DIR / 'run_104dv0_preflight.py')], env=env)"
        ),
        make_md_cell(
            "## Tracks I–III — Direct Fatigue, Muscle–PBMC Discordance, Specificity, ISR/NAD & Cortical Neuroenergetics (`104DvA`–`104DvO`)\n"
            "- **Track I (`104DvA`–`104DvE`):** Persistent fatigue (`GSE14786`, `GSE30174`), psychomotor slowing (`GSE135524`), "
            "anhedonia/CRP (`GSE336230`), PEM longitudinal recovery (`GSE128078`), PBMC cell-composition/platelet audit (`GSE214283`, `GSE251872`).\n"
            "- **Track II (`104DvF`–`104DvJ`):** ME/CFS skeletal muscle (`GSE245661`), 17-donor within-person muscle–PBMC discordance (`104DvG`), "
            "7-cohort `MitoTransl` specificity falsification (`104DvH`), ISR overall vs interaction (`104DvI`), NAD salvage & NMN RCT (`104DvJ`).\n"
            "- **Track III (`104DvK`–`104DvO`):** 70-donor dlPFC snRNA-seq (`GSE213982`) + bulk PFC (`GSE53987`, `GSE54568`) glutamate, synaptic–OXPHOS, "
            "ambient-myelin falsification, ion homeostasis, and `BDNF` concordance."
        ),
        make_code_cell(
            "for script in ['run_track1.py', 'run_track2.py', 'run_track3.py']:\n"
            "    print(f'=== Running {script} ===')\n"
            "    subprocess.check_call([sys.executable, str(SRC_DIR / script)], env=env)"
        ),
        make_md_cell(
            "## Tracks IV–VII — Direct Maca Pharmacology, Statistical Genetics, Ageing/Epigenetics & FRS 2.0 / Evidence Atlas (`104DvP`–`104DvZ`)\n"
            "- **Track IV (`104DvP`–`104DvR`):** ChEMBL/UniProt `EPHX2` & `FAAH` (`D2`), PubChem macamide/macaene PCA, ClinicalTrials.gov v2 & GEO proxy-elimination funnel (`24 -> 20 -> 6 -> 2 -> 0`).\n"
            "- **Track V (`104DvS`–`104DvT`):** GWAS Catalog REST v2 + Ensembl GRCh38 (`SYN1` `chrX`), eQTL Catalogue R8, GTEx 8-tissue eQTLs, and `enter_coloc` multi-prior sensitivity.\n"
            "- **Track VI (`104DvU`–`104DvX`):** `SRL` (`ENSG00000185739`), skeletal-muscle ageing vs ME/CFS (`GSE242202`, `AnAge`), 5-cohort CCT/TRiC bootstrap CIs, EPIC epigenetic memory audits (`GSE268211`, `GSE220928`).\n"
            "- **Track VII (`104DvY`–`104DvZ`):** Donor-grouped nested-CV `FRS2-F`, `FRS2-P`, `FRS2-R` and 54-target × 15-axis × 13-dimension Integrated Evidence Atlas."
        ),
        make_code_cell(
            "for script in ['run_track4.py', 'run_track5.py', 'run_track6.py', 'run_track7.py']:\n"
            "    print(f'=== Running {script} ===')\n"
            "    subprocess.check_call([sys.executable, str(SRC_DIR / script)], env=env)"
        ),
        make_md_cell(
            "## Publication Figures (6 × 300 DPI) & Master Summary Inspection"
        ),
        make_code_cell(
            "subprocess.check_call([sys.executable, str(SRC_DIR / 'make_figures_104d.py')], env=env)\n\n"
            "import pandas as pd\n"
            "from IPython.display import Image, display\n\n"
            "summary_path = SUITE_ROOT / 'results' / '104D_MASTER_SUMMARY.json'\n"
            "with open(summary_path) as f:\n"
            "    master = json.load(f)\n"
            "print('Total studies verified:', master['total_studies_executed'])\n"
            "print('Biological grade distribution:', master['studies']['104DvZ']['primary_metric']['biological_grade_distribution'])\n"
            "print('Total typed bot_MISS entries:', master['total_bot_miss_entries'])\n\n"
            "atlas = pd.read_csv(SUITE_ROOT / 'results' / '104D_EVIDENCE_ATLAS.csv')\n"
            "display(atlas.head(15))\n\n"
            "for fig in sorted((SUITE_ROOT / 'figures').glob('Fig*.png')):\n"
            "    print(fig.name)\n"
            "    display(Image(filename=str(fig), width=900))"
        ),
        make_md_cell(
            "## Dual-Mode `pytest` Verification (`standard` & `python3 -O`)\n"
            "Enforces `ENTER-SIS 4.4` witness schema, strict RFC-8259 JSON (`allow_nan=False`), `BAR_INCREMENT=0`, "
            "donor-level inference, compartment quarantine, and 27/27 study completeness under both standard and `-O` optimization modes."
        ),
        make_code_cell(
            "test_file = SUITE_ROOT / 'tests' / 'test_104d_suite.py'\n"
            "print('--- Standard mode pytest ---')\n"
            "subprocess.check_call([sys.executable, '-m', 'pytest', '-v', str(test_file)], env=env)\n"
            "print('--- Optimized (-O) mode pytest ---')\n"
            "subprocess.check_call([sys.executable, '-O', '-m', 'pytest', '-v', str(test_file)], env=env)"
        ),
    ]
    return {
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


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Refresh SHA256_MANIFEST_104D.json using exact list-of-dicts schema expected by pytest
    manifest_path = WORK / "results" / "SHA256_MANIFEST_104D.json"
    manifest_entries = []
    for folder in [WORK / "results", WORK / "figures"]:
        for p in sorted(folder.rglob("*")):
            if p.is_file() and p.name != "SHA256_MANIFEST_104D.json":
                manifest_entries.append(
                    {
                        "rel_path": str(p.relative_to(WORK)),
                        "sha256": sha256_file(p),
                        "bytes": p.stat().st_size,
                    }
                )
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(
            {
                "programme": "EC-2026",
                "suite": "104D",
                "version": "1.0.0",
                "n_files": len(manifest_entries),
                "files": manifest_entries,
            },
            f,
            indent=2,
            allow_nan=False,
        )

    # 2. Write unified Jupyter notebook
    nb = build_notebook()
    with open(NB_PATH, "w", encoding="utf-8") as f:
        json.dump(nb, f, indent=2, allow_nan=False)
    with open(NB_PATH, "r", encoding="utf-8") as f:
        nb_check = json.load(f)
    if len(nb_check["cells"]) != len(nb["cells"]):
        raise RuntimeError("Notebook cell count mismatch after write")

    # 3. Build portable ZIP archive
    if ZIP_PATH.exists():
        ZIP_PATH.unlink()
    file_count = 0
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for sub in ["src", "results", "figures", "tests"]:
            base = WORK / sub
            for p in sorted(base.rglob("*")):
                if p.is_file() and "__pycache__" not in p.parts and ".pytest_cache" not in p.parts:
                    arcname = f"Programme_104D_Results_v1.0/{p.relative_to(WORK)}"
                    zf.write(p, arcname)
                    file_count += 1
        zf.write(NB_PATH, "Programme_104D_Results_v1.0/Programme_104D_27Studies.ipynb")
        file_count += 1
        zf.write(
            WORK / "results" / "Programme_104D_Master_Summary.md",
            "Programme_104D_Results_v1.0/Programme_104D_Master_Summary.md",
        )
        file_count += 1

    # 4. Clean up temporary download staging folder if present
    if INTERMEDIATE_DL.exists():
        shutil.rmtree(INTERMEDIATE_DL, ignore_errors=True)

    print(f"SHA256 manifest updated: {len(manifest_entries)} files")
    print(f"Notebook written: {NB_PATH} ({NB_PATH.stat().st_size:,} bytes, {len(nb['cells'])} cells)")
    print(f"ZIP written: {ZIP_PATH} ({ZIP_PATH.stat().st_size:,} bytes, {file_count} entries)")


if __name__ == "__main__":
    main()
