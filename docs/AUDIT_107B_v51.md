# Forensic Audit & Pipeline Upgrade Report — Suite `107B-R2` (`v51.0.0`)

- **Release:** `enter-conjectures v51.0.0` (`957` studies across **`52` suites**; all `921` prior studies preserved untouched)
- **Suite:** `107B-R2` — 36-Study Public-Data-Only Neurosteroid Withdrawal, Valproate Mechanism & HDAC-Sparing Repurposing Atlas (`107Bv0` + `107BvA`–`107BvAI`)
- **Governance:** `ENTER-SIS 4.4`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `STRICT_RFC8259_JSON=True`, `15`-hypothesis falsification ledger (`10 SUPPORTED / 3 FALSIFIED / 2 UNRESOLVED`), `7` typed `bot_MISS` sentinels
- **Integrated Grader:** `enter-conjectures-grader v2.36.0` (`DRIFT-01`–`DRIFT-46`)

## Six Forensic Upgrades (`C107B-1`–`C107B-6` + `DRIFT-46`)

| Fix ID | Finding in Raw `107B-R2` Archive | Remediation Applied in `v51.0.0` |
| --- | --- | --- |
| **`C107B-1`** | Raw ZIP bundled a standalone `src/enter_conjectures/__init__.py` stub; `common.py` hardcoded a temp cache path and omitted `allow_nan=False`; `track1_genetics.py` and `track6_safety_repurposing.py` used bare `assert` statements; `track1_genetics.py` and `track5_pharmacology_lincs.py` omitted `allow_nan=False` in `json.dumps`. | Preserved canonical repo `src/enter_conjectures/__init__.py` and hardened all 10 modules in `src/enter_conjectures/suite_107b/` to AST-valid, zero-bare-assert, portable code using `tempfile.gettempdir()` and strict `allow_nan=False`. |
| **`C107B-2`** | Raw `SHA256_MANIFEST_107B.json` used a single-schema format without `ENTER-SHA256-MANIFEST/2.0` `entries`/`sha256` metadata. | Populated `results/107B/` with all 36 study folders, 12 300-DPI PNG figures, 25 TSV tables, and governance ledgers, sealed in dual-schema `results/107B/SHA256_MANIFEST_107B.json` (`ENTER-SHA256-MANIFEST/2.0`, 87 files). |
| **`C107B-3`** | Raw `studies/107B_run_suite.py` lacked `verify` and `summary` subcommands and `allow_nan=False`. | Verified `notebooks/Programme_107B_36Studies.ipynb` (6 cells, 5/5 AST-valid code cells, 0 forbidden tokens) and upgraded `studies/107B_run_suite.py` with unified `verify`, `summary`, and `run` CLI subcommands. |
| **`C107B-4`** | Raw `tests/test_suite_107b.py` lacked grader `v2.36.0`, `DRIFT-46`, dual-schema manifest, and package/notebook portability checks. | Created 9 zero-bare-assert dual-mode tests in `tests/test_suite_107b.py` verifying all 36 arms, falsification/missingness ledgers, dual-schema SHA-256 manifest, 12 figures, AST/portability, notebook, CLI, grader `v2.36.0`, and `DRIFT-46`. |
| **`C107B-5`** | Grader `v2.35.0` lacked Suite `107B` extraction and `DRIFT-46` audit record. | Upgraded `enter-conjectures-grader` to **`v2.36.0`** (`_extract_107b`, `NEW_SUITES_V11_TO_V19`, `DRIFT-46`) and executed `studies/run_grader.py run` live across all 957 studies / 52 suites. |
| **`C107B-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v50.0.0` (921 studies / 51 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v51.0.0` (957 studies / 52 suites). |
