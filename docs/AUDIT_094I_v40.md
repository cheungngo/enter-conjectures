# Forensic Audit & Pipeline Upgrade Report — Suite `094I` v2.0.0 (`v40.0.0`)

- **Release:** `enter-conjectures v40.0.0` (`728` studies across `41` suites; all `715` prior studies preserved untouched)
- **Suite:** `094I` v2.0.0 — 13-Study PTSD Molecular Resilience, Epigenomics & Neuropsychiatric Systems Atlas (`094Iv0` + `094IvA`–`094IvL`)
- **Governance:** `ENTER-SIS 4.4`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, 11 live `S1_GOLD` studies + 2 Stage-2 heavy-archive gated `S5_STAGED_ONLY / M` studies (`094IvA`, `094IvB`)
- **Integrated Grader:** `enter-conjectures-grader v2.25.0` (`DRIFT-01`–`DRIFT-35`)

## Six Forensic Upgrades (`I094-1`–`I094-6` + `DRIFT-35`)

| Fix ID | Finding in Raw `094I` Archive | Remediation Applied in `v40.0.0` |
| --- | --- | --- |
| **`I094-1`** | Standalone `ptsd_094i` namespace; `governance.py` hardcoded `/content/drive` and `/tmp/094I_cache` paths and omitted `allow_nan=False` on one POST `json.dumps` call. | Packaged 9 AST-valid, zero-bare-assert, relative-import modules in `src/enter_conjectures/suite_094i/` with env-configurable defaults (`EC2026_094I_DRIVE_DIR`, `EC2026_094I_CACHE_DIR`) and strict `allow_nan=False`. |
| **`I094-2`** | Raw `SHA256_MANIFEST_094I.json` used a single-schema format; frozen configs were separate from `results/094I/`. | Populated `results/094I/` with all 13 study JSONs, combined/witness JSONs, GraphML dependency graph, 6 300-DPI PNG figures, and 4 frozen configs (`results/094I/configs/`), sealed in dual-schema `results/094I/SHA256_MANIFEST_094I.json` (`ENTER-SHA256-MANIFEST/2.0`, 26 files). |
| **`I094-3`** | `Programme_094I_13Studies.ipynb` referenced `/content/drive` and `ptsd_094i`. | Scrubbed `notebooks/Programme_094I_13Studies.ipynb` (6 cells, 5 AST-valid code cells, zero hardcoded paths) and upgraded `studies/094I_run_suite.py` (`verify`, `summary`, `run`). |
| **`I094-4`** | `tests/test_094i_suite.py` was not integrated with repo-level dual-schema manifest or `enter-conjectures-grader v2.25.0`. | Created 9 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_094i.py` verifying strict RFC-8259 JSONs, 13/13 studies, empirical invariants, 4 configs, 6 figures, 26-file SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.25.0`, and `DRIFT-35`. |
| **`I094-5`** | Grader `v2.24.0` lacked Suite `094I` extraction and `DRIFT-35` audit record. | Upgraded `enter-conjectures-grader` to **`v2.25.0`** (`_extract_094i`, `NEW_SUITES_V11_TO_V19`, `DRIFT-35`) and executed `studies/run_grader.py run` live across all 728 studies / 41 suites. |
| **`I094-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v39.0.0` (715 studies / 40 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v40.0.0` (728 studies / 41 suites). |
