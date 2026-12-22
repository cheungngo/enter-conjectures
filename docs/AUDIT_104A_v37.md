# Forensic Audit & Pipeline Upgrade Report — Suite `104A` vNext (`v37.0.0`)

- **Release:** `enter-conjectures v37.0.0` (`682` studies across `38` suites; all `677` prior studies preserved untouched)
- **Suite:** `104A` vNext — 5 Live-Rerun Maca (*Lepidium meyenii*) Fatigue & Avolition Validation Arms (`104AvA` v9.0 – `104AvE` v6.0)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0`, `ENTER-EXECUTION-WITNESS/1.0`, `BAR_INCREMENT=0`, `PUBLIC_DATA_ONLY=True`, typed `bot_MISS`, live Ensembl GRCh38 (35/35), live OpenFDA FAERS True-PS (6/6)
- **Integrated Grader:** `enter-conjectures-grader v2.22.0` (`DRIFT-01`–`DRIFT-32`)

## Six Forensic Upgrades (`A104-1`–`A104-6` + `DRIFT-32`)

| Fix ID | Finding in Raw `104A` Archive | Remediation Applied in `v37.0.0` |
| --- | --- | --- |
| **`A104-1`** | Digit-prefixed non-importable arm scripts (`104AvA_v9.py`–`104AvE_v6.py`) hardcoding `/tmp/104A_work/scripts`; `enter_104a_common.py` hardcoding 5 `/tmp/` & `/content/drive` paths and omitting `allow_nan=False` on 1 `json.dumps` call; `generate_104a_figures.py` running `FIG_DIR.mkdir()` at import time. | Packaged 8 AST-valid, zero-bare-assert, import-safe modules in `src/enter_conjectures/suite_104a/` (`arm_104ava_v9.py`–`arm_104ave_v6.py`, `enter_104a_common.py`, `generate_104a_figures.py`, `__init__.py`) with env-configurable defaults (`EC2026_104A_DATA_DIR`, `EC2026_104A_OUT_DIR`, `EC2026_104A_DRIVE_DIR`), deferred `ensure_fig_dir()`, and strict `allow_nan=False`. |
| **`A104-2`** | Raw archive included 4 `.pytest_cache` files and per-arm manifests without a suite-level dual-schema SHA-256 manifest. | Excluded `.pytest_cache`, populated `results/104A/` (38 result files across `104AvA`–`104AvE` + 6 300-DPI PNGs in `results/104A/figures/`), and generated dual-schema `results/104A/SHA256_MANIFEST_104A.json` (`ENTER-SHA256-MANIFEST/2.0`, 44 sealed files). |
| **`A104-3`** | `104AvA-E_vNext.ipynb` retained hardcoded `/tmp/104A_work` and `/content/drive` paths; no repo-level suite CLI. | Rebuilt pure-Python AST-valid `notebooks/Programme_104A_5Studies.ipynb` (14 cells, 7 AST-valid code cells, zero hardcoded paths) and added `studies/104A_run_suite.py` (`verify`, `summary`, `run`). |
| **`A104-4`** | `tests/test_104a_vnext.py` hardcoded `/tmp/104A_work` and was not integrated with repo-level manifest or grader `v2.22.0`. | Created 13 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_104a.py` verifying all 5 witnesses/manifests, empirical invariants, 6 figures, 44-file SHA-256 manifest, AST/portability/`allow_nan=False`, notebook, CLI, grader `v2.22.0`, and `DRIFT-32`. |
| **`A104-5`** | Grader `v2.21.0` lacked Suite `104A` extraction and `DRIFT-32` audit record. | Upgraded `enter-conjectures-grader` to **`v2.22.0`** (`_extract_104a`, `NEW_SUITES_V11_TO_V19`, `DRIFT-32`) and executed `studies/run_grader.py run` live across all 682 studies / 38 suites. |
| **`A104-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v36.0.0` (677 studies / 37 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v37.0.0` (682 studies / 38 suites). |
