# Forensic Audit & Upgrade Report — Suite `011D` (`v1.0.0`, `enter-conjectures v69.0.0`, `DRIFT-63`)

- **Suite**: `011D` (`v1.0.0`) — ASD Developmental Neurogenomics 48-Module BERM Architecture (`33` live open-access studies `011Dv0` + `011DvA`–`011DvAF` across `9` tracks, `48` frozen BERM modules / `1,146` unique genes, `64` prespecified hypotheses `H01`–`H64` [`46` SUPPORTED, `10` REFUTED, `6` PARTIALLY_SUPPORTED, `2` INCONCLUSIVE_STAGE2_SENTINEL], `40/40` forensic audits `W01`–`W40`, GraphML Evidence Atlas `155` nodes / `122` edges, `6` 300-DPI figures, `81` sealed empirical files).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, `DONOR_LEVEL_INFERENCE=True`, `COMPARTMENT_QUARANTINE=True`, strict RFC-8259 JSON `allow_nan=False`, dual-mode zero-bare-`assert` `pytest`).
- **Grader & Knowledge Graph Integration**: `enter-conjectures-grader v2.53.0` (`DRIFT-63`, `1,265` studies across `64` suites) + `enter-connections v1.0.0` (`ENTER-KIS 1.0`, `30/30` PASS).

## Forensic Defects Identified & Resolved (`C011D-1`–`C011D-5`)

| ID | Defect / Finding | Resolution in `v69.0.0` |
|---|---|---|
| `C011D-1` | `tests/test_suite_011d.py` used 20 bare `assert` statements (silently stripped under `python3 -O`) and hardcoded a temporary work path; compiled `__pycache__/*.pyc/*.pyo` shipped in archive | Rewrote `tests/test_suite_011d.py` with `_check()` (0 bare asserts, repo-relative `results/011D/`), added portability/AST/manifest/grader/connections tests (`8/8` dual-mode PASS), and excluded `__pycache__`. |
| `C011D-2` | 8 pipeline scripts (`scripts/*.py`) and 9 code cells in `Programme_011D_33Studies.ipynb` contained hardcoded temporary paths and 4 bare `assert`s | Packaged all 8 scripts into `src/enter_conjectures/suite_011d/` with `EC2026_011D_WORK_DIR` / `tempfile.gettempdir()` defaults and `RuntimeError` guards; scrubbed & AST-verified all 19 cells of `notebooks/Programme_011D_33Studies.ipynb`. |
| `C011D-3` | `011D_SHA256_MANIFEST.json` lacked `ENTER-SHA256-MANIFEST/2.0` schema tag, `entries` list, and flat `sha256` lookup dict | Verified all `81/81` byte-identical sealed artifacts and upgraded `results/011D/011D_SHA256_MANIFEST.json` to full dual-schema `ENTER-SHA256-MANIFEST/2.0`. |
| `C011D-4` | No unified `studies/` CLI and no Suite `011D` extractor or drift record in Grader `v2.52.0` | Added `studies/011D_run_suite.py` (`--verify`, `--summary`), added `_extract_011d` (33 studies) + `"011D"` in `__suites__` / `NEW_SUITES_V11_TO_V19`, and logged `DRIFT-63` in Grader `v2.53.0`. |
| `C011D-5` | `enter-connections` knowledge graph (`ENTER-KG`) had not yet indexed Suite `011D` | Executed `enter-connections` full 15-stage pipeline live on all `1,265` studies across `64` suites (`30/30` `ENTER-KIS 1.0`, `10/10` benchmarks). |
