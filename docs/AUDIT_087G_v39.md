# Forensic Audit & Pipeline Upgrade Report — Suite `087G` v2.0.0 (`v39.0.0`)

- **Release:** `enter-conjectures v39.0.0` (`715` studies across `40` suites; all `702` prior studies preserved untouched)
- **Suite:** `087G` v2.0.0 — 13-Study Cross-NCD Heart–Vascular–Neurodegenerative–Psychiatric Molecular Resilience Atlas (`087Gv0` + `087GvA`–`087GvL`)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, 42-module frozen backbone (`087G-M42`, 4,189 genes), 24-hypothesis adjudication
- **Integrated Grader:** `enter-conjectures-grader v2.24.0` (`DRIFT-01`–`DRIFT-34`)

## Six Forensic Upgrades (`G087-1`–`G087-6` + `DRIFT-34`)

| Fix ID | Finding in Raw `087G` Archive | Remediation Applied in `v39.0.0` |
| --- | --- | --- |
| **`G087-1`** | Standalone `enter_087g` namespace; `pipeline_087g.py` hardcoded `/tmp/087G_work/087G_cross_ncd_atlas` and `/tmp/087G_work/cache`. | Packaged 8 AST-valid, zero-bare-assert, relative-import modules in `src/enter_conjectures/suite_087g/` with env-configurable defaults (`EC2026_087G_ROOT`, `EC2026_087G_CACHE_DIR`) and strict `allow_nan=False`. |
| **`G087-2`** | Raw `SHA256_MANIFEST_087G.json` used a single-schema format; frozen configs were separate from `results/087G/`. | Populated `results/087G/` with all 13 study JSONs, CSV/TSV/GraphML tables, 8 300-DPI PNG figures (+ CSV/JSON data), and all 6 frozen configs (`results/087G/config/`), sealed in dual-schema `results/087G/SHA256_MANIFEST_087G.json` (`ENTER-SHA256-MANIFEST/2.0`, 54 files). |
| **`G087-3`** | `Programme_087G_13Studies.ipynb` referenced `/content/drive`; `studies/087G_run_suite.py` hardcoded `/tmp/087G_work/cache`. | Scrubbed `notebooks/Programme_087G_13Studies.ipynb` (5 cells, 4 AST-valid code cells, zero hardcoded paths) and upgraded `studies/087G_run_suite.py` (`verify`, `summary`, `run`). |
| **`G087-4`** | `tests/test_087g_suite.py` was not integrated with repo-level dual-schema manifest or `enter-conjectures-grader v2.24.0`. | Created 13 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_087g.py` verifying strict RFC-8259 JSONs, 13/13 studies, empirical invariants, 24-claim ledger, `bot_MISS` ledger, 6 configs, 8 figures, 54-file SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.24.0`, and `DRIFT-34`. |
| **`G087-5`** | Grader `v2.23.0` lacked Suite `087G` extraction and `DRIFT-34` audit record. | Upgraded `enter-conjectures-grader` to **`v2.24.0`** (`_extract_087g`, `NEW_SUITES_V11_TO_V19`, `DRIFT-34`) and executed `studies/run_grader.py run` live across all 715 studies / 40 suites. |
| **`G087-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v38.0.0` (702 studies / 39 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v39.0.0` (715 studies / 40 suites). |
