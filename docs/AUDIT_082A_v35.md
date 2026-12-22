# Forensic Audit & Pipeline Upgrade Report — Suite `082A` vNext (`v35.0.0`)

- **Release:** `enter-conjectures v35.0.0` (`672` studies across `36` suites; all `666` prior studies preserved untouched)
- **Suite:** `082A` vNext — 6 Live-Rerun Hexa-Arm MDD Symptom Multi-Omics & Pharmacovigilance Arms (`082AvB` v10.0, `082AvC` v5.0, `082AvD` v6.0, `082AvE` v8.0, `082AvF` v6.0, `082AvG` v5.0)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0` (`enter_core v2.1.0`), `ENTER-EXECUTION-WITNESS/1.0`, `PUBLIC_DATA_ONLY=true`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`
- **Integrated Grader:** `enter-conjectures-grader v2.20.0` (`DRIFT-01`–`DRIFT-30`)

## Six Forensic Upgrades (`A082-1`–`A082-6` + `DRIFT-30`)

| Fix ID | Finding in Raw `082A` Archive | Remediation Applied in `v35.0.0` |
| --- | --- | --- |
| **`A082-1`** | Digit-prefixed non-importable filenames (`082AvB_v10_*.py`–`082AvG_v5_*.py`); 12 bare `assert`s (stripped under `python3 -O`); 7 import-time `mkdir()` calls; 7 `json.dump(s)` calls missing `allow_nan=False`; hardcoded `/tmp/082a_*` paths across all scripts. | Packaged 9 AST-valid, zero-bare-assert importable modules in `src/enter_conjectures/suite_082a/` (`arm_082avb_v10.py`–`arm_082avg_v5.py`, `enter_sis44_runtime.py`, `generate_082a_figures.py`, `__init__.py`) with env-configurable defaults, deferred `mkdir()`, and strict `allow_nan=False` everywhere. |
| **`A082-2`** | No unified suite-level cryptographic manifest sealing all 27 result files (21 CSVs + 6 witnesses) and 7 300-DPI PNG figures. | Serialized all 27 result files (`results/082A/`) and 7 300-DPI PNG figures (`results/082A/figures/`) and generated dual-schema `results/082A/SHA256_MANIFEST_082A.json` (`ENTER-SHA256-MANIFEST/2.0`, 34 files, `files` + `sha256` + `entries`). |
| **`A082-3`** | Hardcoded `/tmp/082a_*` & `/content/drive` paths across 8 of 18 cells in `082AvB-G_vNext.ipynb`, plus bare `assert`s; no repo-level suite CLI. | Scrubbed and hardened `notebooks/Programme_082A_6Studies.ipynb` (18 cells, 9 AST-valid code cells, zero hardcoded paths) and added `studies/082A_run_suite.py` (`verify`, `summary`, `run`). |
| **`A082-4`** | `tests/test_082a_vnext.py` hardcoded `/tmp/082a_upgrade/` paths and did not verify a suite-level SHA-256 manifest or grader `v2.20.0`. | Replaced with 14 zero-bare-assert repo-relative dual-mode tests in `tests/test_suite_082a.py` verifying all 6 witnesses (`4/4` gates), live empirical thresholds, live FAERS CSV integrity, on-disk SHA-256 of all 34 files, AST/portability/`allow_nan=False`, notebook, CLI, grader `v2.20.0`, and `DRIFT-30`. |
| **`A082-5`** | Grader `v2.19.0` lacked Suite `082A` extraction and `DRIFT-30` audit record. | Upgraded `enter-conjectures-grader` to **`v2.20.0`** (`_extract_082a`, `NEW_SUITES_V11_TO_V19`, `DRIFT-30`) and executed `studies/run_grader.py run` live across all 672 studies / 36 suites. |
| **`A082-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v34.0.0` (666 studies / 35 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v35.0.0` (672 studies / 36 suites). |
