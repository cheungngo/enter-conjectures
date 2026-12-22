# Forensic Audit & Pipeline Upgrade Report — Suite `107A` vNext (`v41.0.0`)

- **Release:** `enter-conjectures v41.0.0` (`734` studies across `42` suites; all `728` prior studies preserved untouched)
- **Suite:** `107A` vNext — 6-Arm Low-Dose Nocturnal Valproate (`300 mg QHS`) in Luteal–Menstrual Neurosteroid Withdrawal (`107AvA v8.0` – `107AvF v5.0`)
- **Governance:** `ENTER-SIS 4.4`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, 95-gene ontology (5 therapeutic nodes + 2 safety modules), `6/6` arms PASS
- **Integrated Grader:** `enter-conjectures-grader v2.26.0` (`DRIFT-01`–`DRIFT-36`)

## Six Forensic Upgrades (`A107-1`–`A107-6` + `DRIFT-36`)

| Fix ID | Finding in Raw `107A` Archive | Remediation Applied in `v41.0.0` |
| --- | --- | --- |
| **`A107-1`** | Standalone `enter_107a` namespace; `scripts/run_107a_vnext.py` hardcoded `/tmp/107A_work/cache` and `/tmp/107A_work/module_genes_107A.json`. | Packaged 6 AST-valid, zero-bare-assert, relative-import modules in `src/enter_conjectures/suite_107a/` (including hardened `pipeline_107a.py` with env-configurable `EC2026_107A_*` defaults and strict `allow_nan=False`). |
| **`A107-2`** | Raw `SHA256_MANIFEST.json` used a single-schema format without `entries` list. | Populated `results/107A/` with all 21 JSON/CSV outputs and 6 300-DPI PNG figures (`results/107A/figures/`), sealed in dual-schema `results/107A/SHA256_MANIFEST_107A.json` (`ENTER-SHA256-MANIFEST/2.0`, 27 files). |
| **`A107-3`** | `notebooks/107AvA_F_vNext.ipynb` referenced `/content/drive`. | Scrubbed `notebooks/Programme_107A_6Studies.ipynb` (4 cells, 3 AST-valid code cells, zero hardcoded paths) and added `studies/107A_run_suite.py` (`verify`, `summary`, `run`). |
| **`A107-4`** | `tests/test_107a_vnext.py` was not integrated with repo-level dual-schema manifest or `enter-conjectures-grader v2.26.0`. | Created 9 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_107a.py` verifying strict RFC-8259 JSONs, 6/6 arms, empirical invariants, 6 figures, 27-file SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.26.0`, and `DRIFT-36`. |
| **`A107-5`** | Grader `v2.25.0` lacked Suite `107A` extraction and `DRIFT-36` audit record. | Upgraded `enter-conjectures-grader` to **`v2.26.0`** (`_extract_107a`, `NEW_SUITES_V11_TO_V19`, `DRIFT-36`) and executed `studies/run_grader.py run` live across all 734 studies / 42 suites. |
| **`A107-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v40.0.0` (728 studies / 41 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v41.0.0` (734 studies / 42 suites). |
