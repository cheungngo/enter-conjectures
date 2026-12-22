# Forensic Audit & Pipeline Upgrade Report — Study `102C` vNext (`v50.0.0`)

- **Release:** `enter-conjectures v50.0.0` (`921` studies across **`51` suites**; all `918` prior studies preserved untouched)
- **Suite:** `102C` vNext — 3-Arm Insight-Circuit Postmortem Brain Replication, Antipsychotic Dysphoria Rescue in LINCS L1000 & Strict FEP Multi-Cohort Blood Methylation Meta-Analysis (`102CvD v5.0`, `102CvE v7.0`, `102CvG v6.0`)
- **Governance:** `ENTER-SIS 4.4`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `STRICT_RFC8259_JSON=True`, `SEED=102026`, CAMERA-VIF + split-control + LOO-3 audits, 500-compound competitive null, and deep smoking + 6-lineage leukocyte genomic inflation control
- **Integrated Grader:** `enter-conjectures-grader v2.35.0` (`DRIFT-01`–`DRIFT-45`)

## Six Forensic Upgrades (`C102C-1`–`C102C-6` + `DRIFT-45`)

| Fix ID | Finding in Raw `102C` Archive | Remediation Applied in `v50.0.0` |
| --- | --- | --- |
| **`C102C-1`** | Standalone `enter_102c` namespace and hardcoded temp cache paths in `scripts/run_102c_vnext.py`. | Integrated 7 AST-valid, zero-bare-assert, portable modules into `src/enter_conjectures/suite_102c/` with `SUITE_102C_CACHE_DIR` / `SUITE_102B_CACHE_DIR` / `tempfile.gettempdir()` resolution and canonical package imports. |
| **`C102C-2`** | Raw `results/SHA256_MANIFEST.json` used a single-schema format without `ENTER-SHA256-MANIFEST/2.0` `entries`/`sha256` metadata. | Populated `results/102C/` with all 3 arm JSON summaries, master JSON, 8 tabular CSVs, and 3 300-DPI PNG figures in `results/102C/figures/`, sealed in dual-schema `results/102C/SHA256_MANIFEST_102C.json` (`ENTER-SHA256-MANIFEST/2.0`, 15 files). |
| **`C102C-3`** | `102C_vNext_All_Scripts.ipynb` Cell 15 hardcoded temp cache paths; no unified `verify`/`summary` CLI. | Scrubbed `notebooks/102C_vNext_All_Scripts.ipynb` (22 cells, 11/11 AST-valid pure-Python code cells) and created unified `studies/102C_run_suite.py` (`verify`, `summary`, `run`). |
| **`C102C-4`** | Raw `tests/test_102c_vnext.py` lacked grader `v2.35.0`, `DRIFT-45`, and notebook/package portability checks. | Created 9 zero-bare-assert dual-mode tests in `tests/test_suite_102c.py` verifying strict RFC-8259 JSONs, all 3 arms, dual-schema SHA-256 manifest, 3 figures, AST/portability, notebook, CLI, grader `v2.35.0`, and `DRIFT-45`. |
| **`C102C-5`** | Grader `v2.34.0` lacked Suite `102C` extraction and `DRIFT-45` audit record. | Upgraded `enter-conjectures-grader` to **`v2.35.0`** (`_extract_102c`, `NEW_SUITES_V11_TO_V19`, `DRIFT-45`) and executed `studies/run_grader.py run` live across all 921 studies / 51 suites. |
| **`C102C-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v49.0.0` (918 studies / 50 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v50.0.0` (921 studies / 51 suites). |
