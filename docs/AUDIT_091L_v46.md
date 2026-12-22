# Forensic Audit & Pipeline Upgrade Report — Suite `091L` v1.0 (`v46.0.0`)

- **Release:** `enter-conjectures v46.0.0` (`861` studies across `47` suites; all `836` prior studies preserved untouched)
- **Suite:** `091L` v1.0 — 25-Study Psychedelic Neuroplasticity, Bioenergetics, Glial/Spatial, Neuroimmune, Ageing & Psychiatric Genetics Atlas (`091Lv0` + `091LvA`–`091LvX`)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, 48 frozen modules (`24` 091J + `24` 091L), 48 preregistered claims (`L-H01`–`L-H48`), 36 forensic audits (`W01`–`W36`), 15 typed `bot_MISS[...]` sentinels, Competing Models `M0`–`M6` (`M6` best supported)
- **Integrated Grader:** `enter-conjectures-grader v2.31.0` (`DRIFT-01`–`DRIFT-41`)

## Six Forensic Upgrades (`C091L-1`–`C091L-6` + `DRIFT-41`)

| Fix ID | Finding in Raw `091L` Archive | Remediation Applied in `v46.0.0` |
| --- | --- | --- |
| **`C091L-1`** | Archive bundled an empty `src/enter_conjectures/__init__.py`, hardcoded temp paths in `config.py` and pillars 1/3/4/5, and omitted `allow_nan=False` in `figures.py` L120. | Preserved canonical `enter_conjectures/__init__.py` while installing 15 AST-valid, zero-bare-assert, portable modules into `src/enter_conjectures/suite_091l/` (`tempfile.gettempdir()` in `config.py`, `allow_nan=False` in `figures.py`). |
| **`C091L-2`** | Raw `results/091L/SHA256_MANIFEST_091L.json` used a single-schema format without `ENTER-SHA256-MANIFEST/2.0` `entries`/`sha256` metadata. | Populated `results/091L/` with all 25 study folders, 48-claim ledger, 36-audit ledger, GraphML atlas & dependency graph, and 14 300-DPI PNG figures, sealed in dual-schema `results/091L/SHA256_MANIFEST_091L.json` (`ENTER-SHA256-MANIFEST/2.0`, 66 files). |
| **`C091L-3`** | `Programme_091L_25Studies.ipynb` hardcoded Drive and temp paths in Cells 0, 1, 3; `studies/091L_run_suite.py` lacked `verify` and `summary` subcommands. | Scrubbed `notebooks/Programme_091L_25Studies.ipynb` (8 cells, 7/7 AST-valid pure-Python code cells) and upgraded `studies/091L_run_suite.py` with unified `verify`, `summary`, and `run` subcommands. |
| **`C091L-4`** | Raw `tests/test_suite_091l.py` contained 29 bare `assert` statements (bypassed under `python3 -O`) and lacked grader `v2.31.0` integration. | Replaced with 9 zero-bare-assert dual-mode tests in `tests/test_suite_091l.py` verifying strict RFC-8259 JSONs, 25/25 study outputs, 48 frozen modules, 7 competing models, 14 figures, dual-schema SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.31.0`, and `DRIFT-41`. |
| **`C091L-5`** | Grader `v2.30.0` lacked Suite `091L` extraction and `DRIFT-41` audit record. | Upgraded `enter-conjectures-grader` to **`v2.31.0`** (`_extract_091l`, `NEW_SUITES_V11_TO_V19`, `DRIFT-41`) and executed `studies/run_grader.py run` live across all 861 studies / 47 suites. |
| **`C091L-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v45.0.0` (836 studies / 46 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v46.0.0` (861 studies / 47 suites). |
