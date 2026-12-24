# Forensic Integration & Hardening Audit — Suite `CONN07A-R1` (`v107.0.0`, `DRIFT-101`)

- **Suite:** `CONN07A-R1` (`v1.0.0`, 25 prospective donor-level & spatially resolved studies: `CONN07AvA`–`CONN07AvY`)
- **Repo Version:** `enter-conjectures v107.0.0` (`Molecular Resilience Atlas 49.0`)
- **Grader Version:** `enter-conjectures-grader v2.91.0` (`DRIFT-101`, `1,985` studies / `97` suites)
- **Connections Version:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)
- **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0` | `PUBLIC_DATA_ONLY = True` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0` | `inference_unit = donor`

## Issues Detected & Resolved (`DRIFT-101`)

1. **Zero Bare `assert` Statements Verified (`-O` Safe):**
   - AST verification confirmed `0` bare `assert` statements across all `48` incoming Python files (`src/enter_conn07a/`, `studies/CONN07A/`, `tests/CONN07A/`).
2. **9 Hardcoded Container & Colab Paths Scrubbed:**
   - Replaced `5` leaked sandbox container paths in `src/enter_conn07a/ingestion.py` (`3`) and `src/enter_conn07a/stats_core.py` (`2`) with `os.environ.get(...)` and repo-relative `Path(__file__).resolve().parents[2]` defaults.
   - Scrubbed `4` hardcoded `/content/` and container paths in `notebooks/Programme_CONN07A_25Studies.ipynb`.
3. **Dual-Schema SHA-256 Manifest & `ENTER-KIS 2.0` Claims Upgrade:**
   - Upgraded `SHA256_MANIFEST_CONN07A.json` to canonical dual-schema `ENTER-SHA256-MANIFEST/2.0` (`file_count`, `sha256_by_path`, `checksums`, `hashes`), added `sha256_manifest.json` alias, and generated `CONN07A_enter_connections_claims.jsonl` (`25` `ENTER-KIS 2.0` structured claims) alongside `CONN07A_CLAIMS.jsonl` and `CONN07A_MISSINGNESS_LEDGER.jsonl`.
4. **Package, Config, CLI & Dual-Mode Test Integration:**
   - Integrated `src/enter_conn07a/` (`15` modules), `src/enter_conjectures/suite_conn07a/`, `configs/CONN07A/` (`7` YAMLs), `studies/CONN07A/` (`25` runners + `run_CONN07A.py`), `studies/CONN07A_run_suite.py`, `tests/CONN07A/` (`7` unit test modules), and `tests/test_suite_conn07a.py`.
