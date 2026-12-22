# Forensic Audit & Pipeline Upgrade Report — Suite `104B` v2.0 (`v42.0.0`)

- **Release:** `enter-conjectures v42.0.0` (`759` studies across `43` suites; all `734` prior studies preserved untouched)
- **Suite:** `104B` v2.0 — 25-Study Public-Data Bioinformatics, Statistical Genomics & Translational Neuroscience Audit (`104Bv0` + `104BvA`–`104BvX`)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `COMPARTMENT_QUARANTINE=True`, `bot_MISS != 0.0` (20 typed sentinels), 26-target evidence atlas
- **Integrated Grader:** `enter-conjectures-grader v2.27.0` (`DRIFT-01`–`DRIFT-37`)

## Six Forensic Upgrades (`B104-1`–`B104-6` + `DRIFT-37`)

| Fix ID | Finding in Raw `104B` Archive | Remediation Applied in `v42.0.0` |
| --- | --- | --- |
| **`B104-1`** | `scripts/suite_104b/config.py` defaulted `WORK_ROOT` to `/tmp/104B_work`. | Packaged 12 AST-valid, zero-bare-assert, relative-import modules in `src/enter_conjectures/suite_104b/` with env-configurable `EC2026_104B_ROOT` default (zero `/tmp/` literals) and strict `allow_nan=False`. |
| **`B104-2`** | Raw `SHA256_MANIFEST_104B.json` used a single-schema format and excluded the 7 PNG figures in `figures/`; `tests/.pytest_cache` leaked in the archive. | Populated `results/104B/` with all 94 result files + 7 PNG figures (`results/104B/figures/`), excluding `.pytest_cache`, sealed in dual-schema `results/104B/SHA256_MANIFEST_104B.json` (`ENTER-SHA256-MANIFEST/2.0`, 101 files). |
| **`B104-3`** | `Programme_104B_25Studies.ipynb` had 4/4 IPython shell-magic (`!`) AST failures and hardcoded `/tmp/104B_work`. | Rebuilt pure-Python AST-valid `notebooks/Programme_104B_25Studies.ipynb` (5 cells, 4/4 AST-valid code cells, zero hardcoded paths) and added `studies/104B_run_suite.py` (`verify`, `summary`, `run`). |
| **`B104-4`** | `tests/test_suite_104b.py` referenced `/tmp/` and lacked grader `v2.27.0` integration. | Created 9 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_104b.py` verifying strict RFC-8259 JSONs, 25/25 witnesses, 26-target atlas, 7 figures, 101-file SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.27.0`, and `DRIFT-37`. |
| **`B104-5`** | Grader `v2.26.0` lacked Suite `104B` extraction and `DRIFT-37` audit record. | Upgraded `enter-conjectures-grader` to **`v2.27.0`** (`_extract_104b`, `NEW_SUITES_V11_TO_V19`, `DRIFT-37`) and executed `studies/run_grader.py run` live across all 759 studies / 43 suites. |
| **`B104-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v41.0.0` (734 studies / 42 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v42.0.0` (759 studies / 43 suites). |
