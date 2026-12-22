# Forensic Audit & Pipeline Upgrade Report — Suite `084D-R2` v2.0 (`v53.0.0`)

- **Release:** `enter-conjectures v53.0.0` (`999` studies across **`54` suites**, `740` new v11–v53 studies; all `959` prior studies preserved untouched)
- **Suite:** `084D-R2` v2.0 — 40-Study Breast Cancer, Ageing, Cellular Maintenance & Neuropsychiatric Oncology Atlas (`084Dv0` + `084DvA`–`084DvAM`; 36 strict live + 4 explicit typed `bot_MISS`)
- **Governance:** `ENTER-SIS 4.4`, `PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `RANDOM_SEED=8404`, `STRICT_RFC8259_JSON=True`, H01–H20 prespecified falsification matrix
- **Integrated Grader:** `enter-conjectures-grader v2.38.0` (`DRIFT-01`–`DRIFT-48`)

## Six Forensic Upgrades (`C084D-1`–`C084D-6` + `DRIFT-48`)

| Fix ID | Finding in Raw `084D-R2` Archive | Remediation Applied in `v53.0.0` |
| --- | --- | --- |
| **`C084D-1`** | Hardcoded temp paths in `enter_084d_common.py` and `run_084d_part9_atlas_figures.py`; 4 bare `assert` calls in `run_084d_part4_proteo_depmap.py`; 10 `json.dumps` calls missing `allow_nan=False`. | Packaged and hardened all 12 modules in `src/enter_conjectures/suite_084d/` to AST-valid, zero-bare-assert, portable code with `tempfile.gettempdir()` resolution, canonical imports, and strict `allow_nan=False`. |
| **`C084D-2`** | Raw `SHA256_MANIFEST_084D.json` used a single-schema format without `ENTER-SHA256-MANIFEST/2.0` `entries`/`sha256` metadata. | Populated `results/084D/` with all 40 study artifacts, 14 300-DPI PNG figures, 8 track summaries, and governance ledgers, sealed in dual-schema `results/084D/SHA256_MANIFEST_084D.json` (`ENTER-SHA256-MANIFEST/2.0`, 123 files). |
| **`C084D-3`** | `Programme_084D_40Studies.ipynb` contained hardcoded temp paths across 12 code cells and a Drive mount in Cell 1; no unified `verify`/`summary` CLI. | Scrubbed `notebooks/Programme_084D_40Studies.ipynb` (24 cells, 12/12 AST-valid pure-Python code cells, 0 forbidden tokens) and created unified `studies/084D_run_suite.py` (`verify`, `summary`, `run`). |
| **`C084D-4`** | Raw `scripts/tests/test_suite_084d.py` hardcoded temp and container paths and lacked grader `v2.38.0` / `DRIFT-48` checks. | Created 9 zero-bare-assert dual-mode tests in `tests/test_suite_084d.py` verifying all 40 studies, 4 typed `bot_MISS` tokens, dual-schema SHA-256 manifest, 14 figures, AST/portability, notebook, CLI, grader `v2.38.0`, and `DRIFT-48`. |
| **`C084D-5`** | Grader `v2.37.0` lacked Suite `084D` extraction and `DRIFT-48` audit record. | Upgraded `enter-conjectures-grader` to **`v2.38.0`** (`_extract_084d`, `NEW_SUITES_V11_TO_V19`, `DRIFT-48`) and executed `studies/run_grader.py run` live across all 999 studies / 54 suites. |
| **`C084D-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v52.0.0` (959 studies / 53 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v53.0.0` (999 studies / 54 suites). |
