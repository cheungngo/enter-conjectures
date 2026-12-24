# Forensic Integration & Hardening Audit — Suite `CONN05C-R1` (`v105.0.0`, `DRIFT-99`)

- **Suite:** `CONN05C-R1` (`v1.0.0`, 9 studies: `CONN05Cv0` + `CONN05CvA`–`CONN05CvH`)
- **Repo Version:** `enter-conjectures v105.0.0` (`Molecular Resilience Atlas 47.0`)
- **Grader Version:** `enter-conjectures-grader v2.89.0` (`DRIFT-99`, `1,951` studies / `95` suites)
- **Connections Version:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)
- **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0` | `PUBLIC_DATA_ONLY = True` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0`

## Issues Detected & Resolved (`DRIFT-99`)

1. **Zero Bare `assert` Statements Verified (`-O` Safe):**
   - AST verification confirmed `0` bare `assert` statements across all incoming `CONN05C` scripts.
2. **21 Hardcoded `/tmp/` Paths Scrubbed:**
   - Replaced `10` hardcoded `/tmp/` paths across `stage1_v0_vA_vB_vE.py`, `stage2_vC_vD_vEref_vF_vG.py`, `stage3_vH_figs_manifest.py`, and `test_suite_conn05c.py` (including `/tmp/enter-conjectures/connections/knowledge/missingness.jsonl` and cross-suite `/tmp/conn03c_cache`) with `os.environ.get(...)` and repo-relative `Path(__file__).resolve().parents[3]` defaults.
   - Scrubbed `11` hardcoded `/tmp/` paths in `notebooks/Programme_CONN05C_9Studies.ipynb`.
3. **Dual-Schema SHA-256 Manifest & `ENTER-KIS 2.0` Claims Upgrade:**
   - Upgraded `SHA256_MANIFEST_CONN05C.json` from `n_files`/`files`/`entries` to canonical dual-schema `ENTER-SHA256-MANIFEST/2.0` (`file_count`, `sha256_by_path`, `checksums`, `hashes`), added `sha256_manifest.json` alias, and generated `CONN05C_enter_connections_claims.jsonl` (`7` `ENTER-KIS 2.0` structured claims) for `43` total SHA-256 sealed artifacts.
4. **Package, CLI & Dual-Mode Test Integration:**
   - Ported 4 AST-verified modules to `src/enter_conjectures/suite_conn05c/`, added `studies/CONN05C_run_suite.py`, and added `tests/test_suite_conn05c.py` passing in both standard `python3 -m pytest` and `python3 -O -m pytest`.
