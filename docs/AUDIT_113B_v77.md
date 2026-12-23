# Forensic Audit & Integration Record — Suite `113B` (`113B-R1`, `v2.0.0`, Release `v77.0.0`)

- **Release:** `cheungngo/enter-conjectures v77.0.0` (`enter-conjectures-grader v2.61.0`, `DRIFT-71`)
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.0` (`PUBLIC_DATA_ONLY=True`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, `RANDOM_SEED=11302`, `MATCHED_NEGATIVE_CONTROL_PANELS=500`, strict RFC-8259 JSON `allow_nan=False`)
- **Scope:** 13 live open-access Parkinson's Disease Glutamatergic Resilience, Neuropsychiatric Genomics & CGR modules (`113Bv0` + `113BvA`–`113BvL`), `24` falsification audits (`F01`–`F24`), `20` preregistered hypotheses (`113B-H81`–`113B-H100`), `6,912`-slot Evidence Atlas (`216` observed, `6,672` `bot_MISS`), GraphML Knowledge Graph (`53` nodes / `60` edges), `8` 300-DPI PNG figures, and `25/25` dual-schema SHA-256 verified artifacts.

## Hardening & Upgrades Applied (`C113B-1`–`C113B-5` / `DRIFT-71`)
1. **`C113B-1` (Portability & Lazy Directory Initialization):** Packaged all 5 `suite_113b` modules into `src/enter_conjectures/suite_113b/`, scrubbing hardcoded temporary paths to `EC2026_113B_WORK` / `EC2026_REPO_ROOT` / `ENTER_GENOMICS_ROOT` / `tempfile.gettempdir()` defaults, converting imports to package-qualified `enter_conjectures.suite_113b.config`, and moving import-time `FIG_DIR.mkdir(...)` in `stage4_ewas_psych_falsification_atlas.py` into lazy `ensure_dirs()`.
2. **`C113B-2` (Notebook Scrubbing & AST Verification):** Scrubbed temporary paths across 8 cells in `notebooks/Programme_113B_12Studies.ipynb` and AST-verified all 15 cells with zero syntax errors.
3. **`C113B-3` (Dual-Schema Cryptographic Manifest):** Verified all `25/25` on-disk SHA-256 hashes and upgraded `results/113B/SHA256_MANIFEST_113B.json` to full canonical `ENTER-SHA256-MANIFEST/2.0` (`files`, `entries`, `sha256`, `sha256_by_path`).
4. **`C113B-4` (CLI & Dual-Mode Zero-Bare-Assert Tests):** Added portable CLI `studies/113B_run_suite.py` (`--verify`, `--summary`) and `10/10` zero-bare-assert dual-mode tests in `tests/test_suite_113b.py`.
5. **`C113B-5` (Live Grader `v2.61.0` & `enter-connections v1.0.0` Integration):** Added `_extract_113b` (13 modules) and `DRIFT-71`, executed `enter-conjectures-grader v2.61.0` across all `1,488` studies (`70` suites), and executed the full 15-stage `enter-connections v1.0.0` pipeline + `10/10` benchmarks live.
