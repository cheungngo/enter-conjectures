# Forensic Audit & Pipeline Upgrade Report — Suite `103E` vNext (`v34.0.0`)

- **Release:** `enter-conjectures v34.0.0` (`666` studies across `35` suites; all `659` prior studies preserved untouched)
- **Suite:** `103E` vNext — 7 Live-Rerun Arms (`103EvA` v9.0, `103EvB` v4.0, `103EvC` v7.0, `103EvD` v10.0, `103EvE` v5.0, `103EvF` v4.0, `103EvG` v4.0)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0`, `ENTER-EXECUTION-WITNESS/1.0`, `PUBLIC_DATA_ONLY=true`, `BAR_INCREMENT=0`, `MISSING_AS_ZERO=false`
- **Integrated Grader:** `enter-conjectures-grader v2.19.0` (`DRIFT-01`–`DRIFT-29`)

## Six Forensic Upgrades (`E103-1`–`E103-6` + `DRIFT-29`)

| Fix ID | Finding in Raw `103E` Archive | Remediation Applied in `v34.0.0` |
| --- | --- | --- |
| **`E103-1`** | Digit-prefixed non-importable filenames (`103EvA_v9.py`–`103EvG_v4.py`); hardcoded `/tmp/103E_work` & `/content/drive` paths across all 10 scripts; module-import-time `FIG.mkdir()` in `generate_103E_vNext_figures.py`; 2 `json.dumps` calls missing `allow_nan=False` (`enter_103e_common.py`, `build_103E_vNext_notebook.py`). | Packaged 11 AST-valid importable modules under `src/enter_conjectures/suite_103e/` (`arm_103eva_v9.py`–`arm_103evg_v4.py`, `enter_103e_common.py`, `generate_103e_figures.py`, `build_103e_notebook.py`, `__init__.py`) with env-configurable defaults, deferred `ensure_fig_dir()`, and strict `allow_nan=False` everywhere. |
| **`E103-2`** | Seven per-arm manifests without a unified suite-level cryptographic manifest sealing all 50 result files and 8 300-DPI PNG figures. | Serialized all 7 arm directories (`103EvA_v9/`–`103EvG_v4/`) and 8 300-DPI PNG figures (`results/103E/figures/`) and generated dual-schema `results/103E/SHA256_MANIFEST_103E.json` (`ENTER-SHA256-MANIFEST/2.0`, 58 files, `files` + `sha256` + `entries`). |
| **`E103-3`** | Hardcoded `/tmp/103E_work` & `/content/drive` paths in 10 of 18 cells of `103EvA-G_vNext.ipynb`; no repo-level suite CLI. | Rebuilt portable `notebooks/Programme_103E_7Studies.ipynb` (18 cells, all code cells AST-valid, zero hardcoded paths) and added `studies/103E_run_suite.py` (`verify`, `summary`, `run`). |
| **`E103-4`** | `tests/test_103E_vNext.py` contained 39 bare `assert` statements (stripped under `python3 -O`), hardcoded `/tmp/` paths, and bundled `.pytest_cache/` junk. | Replaced with 15 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_103e.py` verifying all 7 witnesses, 7 summaries, live empirical invariants, real on-disk SHA-256 of all 58 files, AST/portability/`allow_nan=False`, notebook, CLI, grader `v2.19.0`, and `DRIFT-29`. |
| **`E103-5`** | Grader `v2.18.0` lacked Suite `103E` extraction and `DRIFT-29` audit record. | Upgraded `enter-conjectures-grader` to **`v2.19.0`** (`_extract_103e`, `NEW_SUITES_V11_TO_V19`, `DRIFT-29`) and executed `studies/run_grader.py run` live across all 666 studies / 35 suites. |
| **`E103-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v33.0.0` (659 studies / 34 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v34.0.0` (666 studies / 35 suites). |
