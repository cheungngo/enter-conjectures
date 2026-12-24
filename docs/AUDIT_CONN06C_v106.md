# Forensic Integration & Hardening Audit — Capstone Suite `CONN06C-R1` (`v106.0.0`, `DRIFT-100`)

- **Suite:** `CONN06C-R1` (`v1.0.0`, 9 capstone studies: `CONN06Cv0` + `CONN06CvA`–`CONN06CvH`, completing `18/18` `CONN` Programme Suites = `161` studies)
- **Repo Version:** `enter-conjectures v106.0.0` (`Molecular Resilience Atlas 48.0`)
- **Grader Version:** `enter-conjectures-grader v2.90.0` (`DRIFT-100`, `1,960` studies / `96` suites)
- **Connections Version:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)
- **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0` | `PUBLIC_DATA_ONLY = True` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0`

## Issues Detected & Resolved (`DRIFT-100`)

1. **Zero Bare `assert` Statements Verified (`-O` Safe):**
   - AST verification confirmed `0` bare `assert` statements across all incoming `CONN06C` scripts.
2. **15 Hardcoded Container & `/tmp/` Paths Scrubbed:**
   - Replaced `7` hardcoded paths across `stage1_v0_to_vG.py`, `stage2_vH_master_graph_figs_manifest.py`, and `test_suite_conn06c.py` (including leaked sandbox container paths and `/tmp/enter-conjectures/connections/knowledge`, `/tmp/conn06c_results`, `/tmp/{s}_results/...`) with `os.environ.get(...)` and repo-relative `Path(__file__).resolve().parents[3]` defaults.
   - Scrubbed `8` hardcoded container and `/tmp/` paths in `notebooks/Programme_CONN06C_9Studies.ipynb`.
3. **Dual-Schema SHA-256 Manifest & `ENTER-KIS 2.0` Claims Upgrade:**
   - Upgraded `SHA256_MANIFEST_CONN06C.json` from `n_files`/`files`/`entries` to canonical dual-schema `ENTER-SHA256-MANIFEST/2.0` (`file_count`, `sha256_by_path`, `checksums`, `hashes`), added `sha256_manifest.json` alias, preserved `CONN06CvG_enter_conjectures_v3_PR_export.jsonl` (`88` records), and generated `CONN06C_enter_connections_claims.jsonl` (`7` `ENTER-KIS 2.0` structured claims) for `45` total SHA-256 sealed artifacts.
4. **Package, CLI & Dual-Mode Test Integration:**
   - Ported 3 AST-verified modules to `src/enter_conjectures/suite_conn06c/`, added `studies/CONN06C_run_suite.py`, and added `tests/test_suite_conn06c.py` passing in both standard `python3 -m pytest` and `python3 -O -m pytest`.
