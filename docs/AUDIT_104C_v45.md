# Forensic Audit & Pipeline Upgrade Report — Suite `104C` v2.0 (`v45.0.0`)

- **Release:** `enter-conjectures v45.0.0` (`836` studies across `46` suites; all `809` prior studies preserved untouched)
- **Suite:** `104C` v2.0 — 27-Study Human Molecular Resilience, ME/CFS, Long COVID, OCD/Anxiety/Sleep, Bioenergetic Falsification & Comparative Longevity Atlas (`104Cv0` + `104CvA`–`104CvZ`)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `COMPARTMENT_QUARANTINE=True`, 22/27 empirical + 5/27 metadata-audited (Colab-deferred multi-GB archives), 13 typed `bot_MISS[...]` sentinels
- **Integrated Grader:** `enter-conjectures-grader v2.30.0` (`DRIFT-01`–`DRIFT-40`)

## Six Forensic Upgrades (`C104C-1`–`C104C-6` + `DRIFT-40`)

| Fix ID | Finding in Raw `104C` Archive | Remediation Applied in `v45.0.0` |
| --- | --- | --- |
| **`C104C-1`** | Scripts lived under flat `scripts/suite_104c/`, `common.py` hardcoded `/working_dir/` & `/tmp/` with top-level `mkdir` side effects, and `study_track0.py` / `study_track5_6_7ext.py` omitted `allow_nan=False`. | Packaged 7 AST-valid, zero-bare-assert, import-safe modules into `src/enter_conjectures/suite_104c/` (`ensure_dirs()`, `tempfile.gettempdir()`, strict `allow_nan=False`). |
| **`C104C-2`** | Raw archive placed results and figures at top-level `results/` and `figures/` without canonical `results/104C/` scoping or dual-schema manifest. | Organized all 27 study result & witness folders, ledgers, GraphML dependency graph, and 5 300-DPI PNG figures under `results/104C/`, sealed in dual-schema `results/104C/SHA256_MANIFEST_104C.json` (`ENTER-SHA256-MANIFEST/2.0`, 70 files). |
| **`C104C-3`** | `Programme_104C_27Studies.ipynb` hardcoded `/content/drive` and `/tmp/` in Cells 2 & 14; raw CLI lacked `verify`/`summary` subcommands. | Scrubbed `notebooks/Programme_104C_27Studies.ipynb` (21 cells, 10/10 AST-valid pure-Python code cells, zero hardcoded paths) and added unified `studies/104C_run_suite.py` (`verify`, `summary`, `run`). |
| **`C104C-4`** | Raw `tests/test_suite_104c.py` referenced `/tmp/` and lacked grader `v2.30.0` integration. | Replaced with 9 zero-bare-assert dual-mode tests in `tests/test_suite_104c.py` verifying strict RFC-8259 JSONs, 27/27 results & witnesses, frozen modules, 5 figures, dual-schema SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.30.0`, and `DRIFT-40`. |
| **`C104C-5`** | Grader `v2.29.0` lacked Suite `104C` extraction and `DRIFT-40` audit record. | Upgraded `enter-conjectures-grader` to **`v2.30.0`** (`_extract_104c`, `NEW_SUITES_V11_TO_V19`, `DRIFT-40`) and executed `studies/run_grader.py run` live across all 836 studies / 46 suites. |
| **`C104C-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v44.0.0` (809 studies / 45 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v45.0.0` (836 studies / 46 suites). |
