# Forensic Integration & Hardening Audit — Suite `CONN04C-R1` (`v104.0.0`, `DRIFT-98`)

- **Suite:** `CONN04C-R1` (`v1.0.0`, 9 studies: `CONN04Cv0` + `CONN04CvA`–`CONN04CvH`)
- **Repo Version:** `enter-conjectures v104.0.0` (`Molecular Resilience Atlas 46.0`)
- **Grader Version:** `enter-conjectures-grader v2.88.0` (`DRIFT-98`, `1,942` studies / `94` suites)
- **Connections Version:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)
- **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0` | `PUBLIC_DATA_ONLY = True` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0`

## Issues Detected & Resolved (`DRIFT-98`)

1. **Bare `assert` Statement Eliminated (`-O` Safety):**
   - `stage1_v0_vA_vB_vC.py:63` used `assert len(ALL_GENES) == 40`, which is silently stripped under `python3 -O`. Replaced with an explicit `RuntimeError` guard.
2. **19 Hardcoded `/tmp/` Paths Scrubbed:**
   - Replaced `9` hardcoded `/tmp/` paths across `stage1_v0_vA_vB_vC.py` (`/tmp/enter-genomics`, `/tmp/conn04c_cache`, `/tmp/conn03c_cache`, `/tmp/conn01c_cache/Human.MitoCarta3.0.xls`, `/tmp/conn04c_results`), `stage2_vD_vE_vF_vG.py`, `stage3_vH_figs_manifest.py`, and `test_suite_conn04c.py` with `os.environ.get(...)` and repo-relative `Path(__file__).resolve().parents[3]` defaults.
   - Scrubbed `10` hardcoded `/tmp/` paths in `notebooks/Programme_CONN04C_9Studies.ipynb`.
3. **Dual-Schema SHA-256 Manifest & `ENTER-KIS 2.0` Claims Upgrade:**
   - Upgraded `SHA256_MANIFEST_CONN04C.json` from `n_files`/`files`/`entries` to canonical dual-schema `ENTER-SHA256-MANIFEST/2.0` (`file_count`, `sha256_by_path`, `checksums`, `hashes`), added `sha256_manifest.json` alias, and generated `CONN04C_enter_connections_claims.jsonl` (`7` `ENTER-KIS 2.0` structured claims) for `42` total SHA-256 sealed artifacts.
4. **Package, CLI & Dual-Mode Test Integration:**
   - Ported 4 AST-verified modules to `src/enter_conjectures/suite_conn04c/`, added `studies/CONN04C_run_suite.py`, and added `tests/test_suite_conn04c.py` passing in both standard `python3 -m pytest` and `python3 -O -m pytest`.
