# Forensic Audit & Pipeline Upgrade Report — Suite `074D` v5.0 (`v36.0.0`)

- **Release:** `enter-conjectures v36.0.0` (`677` studies across `37` suites; all `672` prior studies preserved untouched)
- **Suite:** `074D` v5.0 — 5 Live-Rerun Schizophrenia–Atherosclerosis Paradox Arms (`074DvB`–`074DvF` v5.0)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics` (`enter_core 2.1.0`, `enter_coloc 3.1.0`, `enter_cell 0.1.0`), `BAR_INCREMENT=0`, `STRICT_RFC8259_JSON=True`, `MISSING_AS_ZERO=False`, explicit Mechanistic Ceilings
- **Integrated Grader:** `enter-conjectures-grader v2.21.0` (`DRIFT-01`–`DRIFT-31`)

## Six Forensic Upgrades (`D074-1`–`D074-6` + `DRIFT-31`)

| Fix ID | Finding in Raw `074D` Archive | Remediation Applied in `v36.0.0` |
| --- | --- | --- |
| **`D074-1`** | Digit-prefixed non-importable filenames (`074DvB_v5.py`–`074DvF_v5.py`); 7 hardcoded `/content/drive` & `/tmp/074d_work` paths in `study_074d_common.py`. | Packaged 7 AST-valid, zero-bare-assert importable modules in `src/enter_conjectures/suite_074d/` (`arm_074dvb_v5.py`–`arm_074dvf_v5.py`, `study_074d_common.py`, `__init__.py`) with env-configurable defaults (`STUDIES_074D_ROOT`, `EC2026_074D_DRIVE_DIR`, `EC2026_074D_WORK_DIR`). |
| **`D074-2`** | Single-schema `SHA256_MANIFEST_074D_v5.json` nested inside `074DvF_data/output_v5/` without a suite-level dual-schema manifest or unified `figures/` gallery directory. | Populated `results/074D/` with all 5 `output_v5/` directories and a unified `results/074D/figures/` gallery (5 300-DPI PNGs), and generated dual-schema `results/074D/SHA256_MANIFEST_074D.json` (`ENTER-SHA256-MANIFEST/2.0`, `files` + `sha256` + `entries`). |
| **`D074-3`** | `074DvB-F_v5.ipynb` used IPython cell magics (`%%writefile`/`!`) causing 8 Python AST syntax failures and retained `/content/drive`/`/tmp/` paths; no repo-level suite CLI. | Rebuilt pure-Python AST-valid `notebooks/Programme_074D_5Studies.ipynb` (14 cells, 7 AST-valid code cells, zero hardcoded paths) and added `studies/074D_run_suite.py` (`verify`, `summary`, `run`). |
| **`D074-4`** | `scripts/test_074d_v5.py` was not integrated into repo `tests/` or linked to the suite-level SHA-256 manifest or `enter-conjectures-grader v2.21.0`. | Created 13 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_074d.py` verifying all 5 synapse ledgers, Two-Axis Grader `5/5` `S1 / A+`, empirical invariants, 5 figures, on-disk SHA-256 manifest, AST/portability/`allow_nan=False`, notebook, CLI, grader `v2.21.0`, and `DRIFT-31`. |
| **`D074-5`** | Grader `v2.20.0` lacked Suite `074D` extraction and `DRIFT-31` audit record. | Upgraded `enter-conjectures-grader` to **`v2.21.0`** (`_extract_074d`, `NEW_SUITES_V11_TO_V19`, `DRIFT-31`) and executed `studies/run_grader.py run` live across all 677 studies / 37 suites. |
| **`D074-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v35.0.0` (672 studies / 36 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v36.0.0` (677 studies / 37 suites). |
