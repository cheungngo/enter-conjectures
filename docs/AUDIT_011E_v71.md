# Forensic Audit & Upgrade Report — Suite `011E` (`v1.0.0`, `enter-conjectures v71.0.0`, `DRIFT-65`)

- **Suite**: `011E` (`v1.0.0`) — ASD Developmental, Direct Visium v2 Spatial, BA9 Proteomics, Polyadenylation, 4-Cohort DNAm, ASDCROP Perturbation & 72-Module BERM-R Resilience Atlas (`53` live open-access studies `011Ev0` + `011EvA`–`011EvAZ` across `12` tracks, `72` frozen BERM-R modules / `1,403` unique genes, `104` prespecified hypotheses `H001`–`H104` [`69` SUPPORTED, `25` REFUTED, `7` PARTIALLY_SUPPORTED, `3` STAGE2_SENTINEL], `64/64` forensic audits `W01`–`W64`, GraphML Evidence Atlas `210` nodes / `156` edges, `16` 300-DPI figures, `132` sealed files).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, `DONOR_LEVEL_INFERENCE=True`, `COMPARTMENT_QUARANTINE=True`, strict RFC-8259 JSON `allow_nan=False`, dual-mode zero-bare-`assert` `pytest`).
- **Grader & Knowledge Graph Integration**: `enter-conjectures-grader v2.55.0` (`DRIFT-65`, `1,351` studies across `66` suites) + `enter-connections v1.0.0` (`ENTER-KIS 1.0`, `30/30` PASS).

## Forensic Defects Identified & Resolved (`C011E-1`–`C011E-5`)

| ID | Defect / Finding | Resolution in `v71.0.0` |
|---|---|---|
| `C011E-1` | `Programme_011E_53Studies.ipynb` code cell 8 (`run_011E_tracks_6_to_8.py`) was truncated mid-string at line 344, causing a hard `SyntaxError` | Replaced cell 8 with the complete, scrubbed `run_011E_tracks_6_to_8.py` and AST-verified all 15 cells of `notebooks/Programme_011E_53Studies.ipynb`. |
| `C011E-2` | All 7 pipeline scripts (`scripts/*.py`) and all 7 notebook code cells contained hardcoded temporary work/cache paths | Packaged all 7 scripts into `src/enter_conjectures/suite_011e/` with `EC2026_011E_WORK_DIR` / `EC2026_011D_WORK_DIR` / `ENTER_GENOMICS_ROOT` / `tempfile.gettempdir()` defaults (0 bare asserts, 0 forbidden paths) and scrubbed all notebook code cells. |
| `C011E-3` | `tests/test_suite_011E.py` used 17 bare `assert` statements (stripped under `python3 -O`) and hardcoded a temporary results path | Rewrote into `tests/test_suite_011e.py` with `_check()` (0 bare asserts, repo-relative `results/011E/`) and added AST/portability, dual-schema manifest, and grader `v2.55.0` / `DRIFT-65` tests (`8/8` dual-mode PASS). |
| `C011E-4` | Only a CSV manifest (`011EvAZ/011E_SHA256_MANIFEST.csv`) was shipped without a dual-schema JSON manifest | Verified all `132/132` original SHA-256 hashes and generated full dual-schema `results/011E/011E_SHA256_MANIFEST.json` (`ENTER-SHA256-MANIFEST/2.0`). |
| `C011E-5` | No unified `studies/` CLI, no Suite `011E` grader extractor or drift record, and not yet indexed in `enter-connections` | Added `studies/011E_run_suite.py`, `_extract_011e` (`53` studies) + `DRIFT-65` in Grader `v2.55.0`, and ran `enter-connections v1.0.0` live across all `1,351` studies / `66` suites (`30/30` `ENTER-KIS 1.0`, `10/10` benchmarks). |
