# Forensic Audit & Pipeline Upgrade Report — Suite `084C` v2.0.0 (`v38.0.0`)

- **Release:** `enter-conjectures v38.0.0` (`702` studies across `39` suites; all `682` prior studies preserved untouched)
- **Suite:** `084C` v2.0.0 — 20-Study Breast Cancer, Ageing, Cellular Maintenance & Neuropsychiatric Genomics Programme (`084CvA`–`084CvT`)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics` (`enter_core 2.1.0`..`cgr_enter 8.1.0`), `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `RANDOM_SEED=8403`, 7 typed `bot_MISS[...]` witnesses
- **Integrated Grader:** `enter-conjectures-grader v2.23.0` (`DRIFT-01`–`DRIFT-33`)

## Six Forensic Upgrades (`C084-1`–`C084-6` + `DRIFT-33`)

| Fix ID | Finding in Raw `084C` Archive | Remediation Applied in `v38.0.0` |
| --- | --- | --- |
| **`C084-1`** | `enter_084c_common.py` and `fetch_public_wave2.py` hardcoded `/tmp/p084c` & `/tmp/enter-genomics`; 12 `json.dumps` calls across 5 scripts omitted `allow_nan=False`, allowing `NaN` literals into serialized JSON outputs. | Packaged 8 AST-valid, zero-bare-assert, import-safe modules in `src/enter_conjectures/suite_084c/` with env-configurable defaults (`EC2026_084C_ROOT`, `EC2026_084C_CACHE_DIR`, `EC2026_ENTER_GENOMICS_DIR`), `sanitize_json_obj`, and `allow_nan=False` on all 12 `json.dumps` calls. |
| **`C084-2`** | `084C_MASTER_SUMMARY.json`, `part3_maintenance_summary.json`, and `084CvL` `key_metrics_json` in `084C_EVIDENCE_LEDGER.csv` contained non-RFC-8259 `NaN` constants; `SHA256_MANIFEST.json` used a single-schema flat dict. | Sanitized all JSON files and `084C_EVIDENCE_LEDGER.csv` `key_metrics_json` rows to strict RFC-8259 (`NaN` → `null`), verified with `parse_constant`, and generated canonical dual-schema `results/084C/SHA256_MANIFEST_084C.json` (`ENTER-SHA256-MANIFEST/2.0`, 39 sealed files including 6 300-DPI PNGs). |
| **`C084-3`** | `Programme_084C_20Studies_v2.ipynb` had 4 IPython-magic AST syntax failures and 2 cells with hardcoded `/tmp/` paths; no repo-level suite CLI. | Rebuilt pure-Python AST-valid `notebooks/Programme_084C_20Studies.ipynb` (16 cells, 8 AST-valid code cells, zero hardcoded paths) and added `studies/084C_run_suite.py` (`verify`, `summary`, `run`). |
| **`C084-4`** | `tests/test_084c_suite.py` hardcoded `/tmp/p084c` and was not integrated with repo-level manifest or grader `v2.23.0`. | Created 14 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_084c.py` verifying strict RFC-8259 JSONs & CSV rows, 7 typed `bot_MISS` witnesses, Parts I–IV empirical invariants, 6 figures, 39-file SHA-256 manifest, AST/portability/`allow_nan=False`, notebook, CLI, grader `v2.23.0`, and `DRIFT-33`. |
| **`C084-5`** | Grader `v2.22.0` lacked Suite `084C` extraction and `DRIFT-33` audit record. | Upgraded `enter-conjectures-grader` to **`v2.23.0`** (`_extract_084c`, `NEW_SUITES_V11_TO_V19`, `DRIFT-33`) and executed `studies/run_grader.py run` live across all 702 studies / 39 suites. |
| **`C084-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v37.0.0` (682 studies / 38 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v38.0.0` (702 studies / 39 suites). |
