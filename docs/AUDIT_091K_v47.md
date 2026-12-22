# Forensic Audit & Pipeline Upgrade Report — Suite `091K` v2.0 (`v47.0.0`)

- **Release:** `enter-conjectures v47.0.0` (`886` studies across `48` suites; all `861` prior studies preserved untouched)
- **Suite:** `091K` v2.0 — 25-Study Psychedelic Neuroplasticity, CGR Extension, Structural Pharmacology & Cross-Ancestry Psychiatric Genetics Atlas (`091Kv0` + `091KvA`–`091KvX`)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, 48-claim adjudication, 29 typed `bot_MISS[...]` sentinels, unified `091J + 091K` Evidence Atlas (`123` nodes, `122` edges), dual-hash SHA-256 + SHA-512 verification
- **Integrated Grader:** `enter-conjectures-grader v2.32.0` (`DRIFT-01`–`DRIFT-42`)

## Six Forensic Upgrades (`C091K-1`–`C091K-6` + `DRIFT-42`)

| Fix ID | Finding in Raw `091K` Archive | Remediation Applied in `v47.0.0` |
| --- | --- | --- |
| **`C091K-1`** | Archive bundled an empty `src/enter_conjectures/__init__.py` and omitted `allow_nan=False` in `data_fetch.py` line 128. | Preserved canonical `enter_conjectures/__init__.py` while installing 32 AST-valid, zero-bare-assert, portable modules into `src/enter_conjectures/suite_091k/` (`allow_nan=False` in `data_fetch.py`) + `configs/091K/`. |
| **`C091K-2`** | Raw `results/091K/SHA256_MANIFEST_091K.json` used a single-schema format without `ENTER-SHA256-MANIFEST/2.0` `entries`/`sha256` metadata. | Populated `results/091K/` with all 25 study folders, 48-claim ledger, 24-audit + `091J` remediation ledger, unified GraphML atlas, `SHA512_MANIFEST_091K.json`, and 8 300-DPI PNG figures, sealed in dual-schema `results/091K/SHA256_MANIFEST_091K.json` (`ENTER-SHA256-MANIFEST/2.0`, 71 files). |
| **`C091K-3`** | `Programme_091K_25Studies.ipynb` contained `!pip` shell magic in Cell 4 (failing Python AST) and hardcoded Drive/temp paths in Cells 2, 7, 8; `studies/091K_run_suite.py` lacked `verify`/`summary` subcommands. | Scrubbed `notebooks/Programme_091K_25Studies.ipynb` (15 cells, 7/7 AST-valid pure-Python code cells) and upgraded `studies/091K_run_suite.py` with unified `verify`, `summary`, and `run` subcommands. |
| **`C091K-4`** | Raw `tests/test_suite_091k.py` lacked grader `v2.32.0` and `DRIFT-42` integration checks. | Created 9 zero-bare-assert dual-mode tests in `tests/test_suite_091k.py` verifying strict RFC-8259 JSONs, 25/25 study outputs, frozen modules, remediation ledger, 8 figures, dual-schema SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.32.0`, and `DRIFT-42`. |
| **`C091K-5`** | Grader `v2.31.0` lacked Suite `091K` extraction and `DRIFT-42` audit record. | Upgraded `enter-conjectures-grader` to **`v2.32.0`** (`_extract_091k`, `NEW_SUITES_V11_TO_V19`, `DRIFT-42`) and executed `studies/run_grader.py run` live across all 886 studies / 48 suites. |
| **`C091K-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v46.0.0` (861 studies / 47 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v47.0.0` (886 studies / 48 suites). |
