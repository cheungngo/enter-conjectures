# Forensic Audit & Pipeline Upgrade Report — Suite `083H` (`v14.0.0`)

**Suite:** `083H` (`083HvA`–`083HvX`, 24 multilayer molecular resilience, translational integrity & evolutionary longevity studies across 8 axes)  
**Target Release:** `cheungngo/enter-conjectures` `v14.0.0` (Molecular Resilience Atlas 14.0 — **335 studies across 15 suites**)  
**Governance:** `ENTER-SIS 4.3` (32/32 ledgers PASS, `PUBLIC_DATA_ONLY=true`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, strict RFC 8259 JSON, full SHA-256 provenance)

## 1. Forensic Audit & Five Upgrades (`H1`–`H5`)

| Fix ID | Target | Issue Identified in Attached Archive | `v14.0.0` Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **H1** | `core_083h.py`, `083H_run_suite.py` & Notebook | Cell 01 of the attached 220 KB notebook hardcoded `/content/drive`, `MyDrive`, `Dr Uccello`, and `/tmp/`; `core_083h.py` & `083H_run_suite.py` hardcoded `/tmp/` defaults. | Scrubbed all personal/Drive/`/tmp/` paths from `core_083h.py` and delivered portable, magic-free, AST-verified `notebooks/Programme_083H_24Studies.ipynb`. |
| **H2** | `083HvL` & `083HvU` CSVs | `083HvL_evolutionary_tissue_allocation.csv` was a 1-byte newline crashing `pd.read_csv()` (`EmptyDataError`); `083HvU_cross_species_intervention_consistency.csv` had 2 unannotated all-`NaN` TOST columns. | Replaced `083HvL` CSV with a parseable typed `bot_MISS` schema (`zero_imputed=False`, zero fabricated observations) and added explicit `tost_status` annotation to `083HvU`. |
| **H3** | `core_083h.py` & `tests/test_suite_083h.py` | Both used bare `assert` statements (silently stripped under `python3 -O`). | Replaced bare `assert` in `core_083h.py` with `RuntimeError` and rewrote `tests/test_suite_083h.py` with explicit `pytest.fail(...)` + full CSV parseability & strict `allow_nan=False` checks. |
| **H4** | Packaging, CLI, Docs & Manifest | Standalone `src/suite_083h` layout; runner lacked `summary`/`verify` modes. | Packaged under `src/enter_conjectures/suite_083h/` (11 modules), built `studies/083H_run_suite.py` (`summary`/`verify`/`run`), archived `docs/Programme_083H_Master_Summary.md`, and resealed `results/083H/SHA256_MANIFEST_083H.json` (**58 hashed files**). |
| **H5** | Repo Integration & Dual-Mode `pytest` | Standalone archive lacked `enter-conjectures` `v14.0.0` metadata/lockfile sync and repo-level regression tests. | Synced `v14.0.0` (335 studies across 15 suites), added `TestSuite083Hv14` to `tests/test_enter_conjectures.py`, and verified full suite under both `python3 -m pytest` and `python3 -O -m pytest`. |

## 2. Empirical Verification Summary
- **All 24 studies (`083HvA`–`083HvX`)**: 17/17 conjectures (`H01`–`H17`) adjudicated, 13 explicit typed `bot_MISS[...]` boundaries logged (`zero_imputed=False`).
- **32-Ledger Governance Audit (`ENTER-SIS 4.3`)**: **32/32 PASS**.
- **Publication Figures (300 DPI)**: All **6** PNG figures verified under `results/083H/figures/`.
- **Provenance**: `results/083H/SHA256_MANIFEST_083H.json` seals all **58** files cleanly.
