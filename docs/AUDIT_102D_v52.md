# Forensic Audit & Pipeline Upgrade Report — Study `102D` vNext (`v52.0.0`)

- **Release:** `enter-conjectures v52.0.0` (`959` studies across **`53` suites**, **`700` new v11–v52 studies milestone**; all `957` prior studies preserved untouched)
- **Suite:** `102D` vNext — 2-Arm CDP-Choline vs. NMN/NAD+ vs. NAC Comparative Translational Suite across LINCS L1000 Chemical & CRISPR-KO, Direct Human/Mouse CNS RNA-seq (`GSE299277`, `GSE225718`, `GSE110256`) & 6-Region Postmortem Human Brain Mito–PC Coupling (`GSE53987`, `GSE80655`) (`102DvC v7.0`, `102DvD v7.0`)
- **Governance:** `ENTER-SIS 4.4`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `STRICT_RFC8259_JSON=True`, `SEED=10260`, exact permutation testing (252 / 924 perms), blind SVA ($k=3$) + CAMERA-VIF, zero marker–cassette overlap, and 4/4 negative-control calibration
- **Integrated Grader:** `enter-conjectures-grader v2.37.0` (`DRIFT-01`–`DRIFT-47`)

## Six Forensic Upgrades (`C102D-1`–`C102D-6` + `DRIFT-47`)

| Fix ID | Finding in Raw `102D` Archive | Remediation Applied in `v52.0.0` |
| --- | --- | --- |
| **`C102D-1`** | Standalone `enter_102d` namespace and hardcoded temp cache paths in `scripts/run_102d_vnext.py`. | Integrated 6 AST-valid, zero-bare-assert, portable modules into `src/enter_conjectures/suite_102d/` with `SUITE_102D_CACHE_DIR` / `SUITE_102C_CACHE_DIR` / `SUITE_102B_CACHE_DIR` / `tempfile.gettempdir()` resolution and canonical package imports. |
| **`C102D-2`** | Raw `results/SHA256_MANIFEST.json` used a single-schema format without `ENTER-SHA256-MANIFEST/2.0` `entries`/`sha256` metadata. | Populated `results/102D/` with both arm JSON summaries, master JSON, 7 tabular CSVs, and 2 300-DPI PNG figures in `results/102D/figures/`, sealed in dual-schema `results/102D/SHA256_MANIFEST_102D.json` (`ENTER-SHA256-MANIFEST/2.0`, 12 files). |
| **`C102D-3`** | `102D_vNext_All_Scripts.ipynb` Cell 13 hardcoded temp cache paths; no unified `verify`/`summary` CLI. | Scrubbed `notebooks/102D_vNext_All_Scripts.ipynb` (18 cells, 9/9 AST-valid pure-Python code cells) and created unified `studies/102D_run_suite.py` (`verify`, `summary`, `run`). |
| **`C102D-4`** | Raw `tests/test_102d_vnext.py` lacked grader `v2.37.0`, `DRIFT-47`, and notebook/package portability checks. | Created 9 zero-bare-assert dual-mode tests in `tests/test_suite_102d.py` verifying strict RFC-8259 JSONs, both arms, dual-schema SHA-256 manifest, 2 figures, AST/portability, notebook, CLI, negative-control calibration, grader `v2.37.0`, and `DRIFT-47`. |
| **`C102D-5`** | Grader `v2.36.0` lacked Suite `102D` extraction and `DRIFT-47` audit record. | Upgraded `enter-conjectures-grader` to **`v2.37.0`** (`_extract_102d`, `NEW_SUITES_V11_TO_V19`, `DRIFT-47`) and executed `studies/run_grader.py run` live across all 959 studies / 53 suites. |
| **`C102D-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v51.0.0` (957 studies / 52 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v52.0.0` (959 studies / 53 suites, 700 new studies milestone). |
