# Forensic Audit & Pipeline Upgrade Report — Suite `104D` v1.0 (`v48.0.0`)

- **Release:** `enter-conjectures v48.0.0` (`913` studies across `49` suites; all `886` prior studies preserved untouched)
- **Suite:** `104D` v1.0 — 27-Study Maca (*Lepidium meyenii*), Direct Persistent Fatigue, Psychomotor Slowing, Compartment Quarantine, Cortical Neuroenergetics, Direct-Compound EPHX2/FAAH Proxy Elimination & Molecular Resilience Atlas (`104Dv0` + `104DvA`–`104DvZ`, Tracks I–VII)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0` (`enter_core 2.1.0`, `enter_coloc 3.1.0`, `enter_cell 0.1.0`), `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `COMPARTMENT_QUARANTINE=True`, `PHENOTYPE_QUARANTINE=True`, `DIRECT_COMPOUND_QUARANTINE=True`, 54-target × 15-axis × 13-dimension Evidence Atlas (`B=8, C=14, D=4, E=4, NULL=24`), 20 typed `bot_MISS[...]` entries
- **Integrated Grader:** `enter-conjectures-grader v2.33.0` (`DRIFT-01`–`DRIFT-43`)

## Six Forensic Upgrades (`C104D-1`–`C104D-6` + `DRIFT-43`)

| Fix ID | Finding in Raw `104D` Archive | Remediation Applied in `v48.0.0` |
| --- | --- | --- |
| **`C104D-1`** | Hardcoded temp/sandbox paths in 5 pipeline modules (`suite_104d_common.py`, `104D_run_suite.py`, `package_104d.py`, `run_104dv0_preflight.py`, `run_track7.py`), 4 bare `assert` statements, and top-level `mkdir` side effects on import. | Installed 14 AST-valid, zero-bare-assert, portable modules into `src/enter_conjectures/suite_104d/` using `os.environ`/`tempfile.gettempdir()`, `Path(__file__).resolve()`, explicit `RuntimeError` guards, and lazy `ensure_work_dirs()`. |
| **`C104D-2`** | Raw `results/SHA256_MANIFEST_104D.json` used a single-schema format and placed figures outside `results/104D/figures/`. | Populated `results/104D/` with all 27 study folders (`104Dv0`–`104DvZ`), 54-target Evidence Atlas, cohort-overlap & `bot_MISS` ledgers, and 6 300-DPI PNG figures in `results/104D/figures/`, sealed in dual-schema `results/104D/SHA256_MANIFEST_104D.json` (`ENTER-SHA256-MANIFEST/2.0`, 79 files). |
| **`C104D-3`** | `Programme_104D_27Studies.ipynb` Cell 2 hardcoded a temp directory path; raw `104D_run_suite.py` lacked `verify`/`summary` subcommands. | Scrubbed `notebooks/Programme_104D_27Studies.ipynb` (13 cells, 7/7 AST-valid pure-Python code cells) and created unified `studies/104D_run_suite.py` (`verify`, `summary`, `run`). |
| **`C104D-4`** | Raw `tests/test_104d_suite.py` lacked grader `v2.33.0` and `DRIFT-43` integration checks. | Created 9 zero-bare-assert dual-mode tests in `tests/test_suite_104d.py` verifying strict RFC-8259 JSONs, 27/27 study witnesses, 54-target atlas, proxy-elimination funnel, 6 figures, dual-schema SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.33.0`, and `DRIFT-43`. |
| **`C104D-5`** | Grader `v2.32.0` lacked Suite `104D` extraction and `DRIFT-43` audit record. | Upgraded `enter-conjectures-grader` to **`v2.33.0`** (`_extract_104d`, `NEW_SUITES_V11_TO_V19`, `DRIFT-43`) and executed `studies/run_grader.py run` live across all 913 studies / 49 suites. |
| **`C104D-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v47.0.0` (886 studies / 48 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v48.0.0` (913 studies / 49 suites). |
