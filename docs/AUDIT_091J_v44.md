# Forensic Audit & Pipeline Upgrade Report — Suite `091J` v2.0 (`v44.0.0`)

- **Release:** `enter-conjectures v44.0.0` (`809` studies across `45` suites; all `784` prior studies preserved untouched)
- **Suite:** `091J` v2.0 — 25-Study Psychedelic Neuroplasticity, Psychiatric Genetics & Translational Genomics Atlas (`091Jv0` + `091JvA`–`091JvX`)
- **Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, 24 forensic audits (`15 PASS`, `6 FLAGGED`, `3 PARTIAL_BOT_MISS`), 48-claim adjudication, 21 typed `bot_MISS[...]` sentinels, Evidence Atlas (`136` nodes, `183` edges)
- **Integrated Grader:** `enter-conjectures-grader v2.29.0` (`DRIFT-01`–`DRIFT-39`)

## Six Forensic Upgrades (`C091-1`–`C091-6` + `DRIFT-39`)

| Fix ID | Finding in Raw `091J` Archive | Remediation Applied in `v44.0.0` |
| --- | --- | --- |
| **`C091-1`** | Archive bundled an empty `src/enter_conjectures/__init__.py`, hardcoded `/tmp/091j_cache` in `config.py`, and omitted `allow_nan=False` in `study_vg.py` `json.dumps`. | Installed all 33 AST-valid, zero-bare-assert, portable modules into `src/enter_conjectures/suite_091j/` (`tempfile.gettempdir()` in `config.py`, `allow_nan=False` in `study_vg.py`) + `configs/091J/`, preserving canonical `enter_conjectures/__init__.py`. |
| **`C091-2`** | Raw `results/091J/SHA256_MANIFEST_091J.json` used a single-schema `files` dict without `ENTER-SHA256-MANIFEST/2.0` `entries`/`sha256` metadata. | Populated `results/091J/` with all 25 study folders, 48-claim ledger, `bot_MISS` ledger, GraphML atlas, and 8 300-DPI PNG figures, sealed in dual-schema `results/091J/SHA256_MANIFEST_091J.json` (`ENTER-SHA256-MANIFEST/2.0`, 70 files). |
| **`C091-3`** | `Programme_091J_25Studies.ipynb` contained `!pip` shell magic in Cell 4 (failing Python AST) and hardcoded `/content/drive` and `/tmp/` paths in Cells 0, 2, 7, 8; `studies/091J_run_suite.py` lacked `verify` and `summary` subcommands. | Scrubbed `notebooks/Programme_091J_25Studies.ipynb` (15 cells, 7/7 AST-valid pure-Python code cells, zero hardcoded paths or magics) and upgraded `studies/091J_run_suite.py` with unified `verify`, `summary`, and `run` subcommands. |
| **`C091-4`** | Raw `tests/test_suite_091j.py` used 40 bare `assert` statements (silently bypassed under `python3 -O`) and lacked grader `v2.29.0` integration. | Replaced with 9 zero-bare-assert dual-mode tests in `tests/test_suite_091j.py` verifying strict RFC-8259 JSONs, 25/25 study outputs, empirical invariants, 8 figures, dual-schema SHA-256 manifest, AST/portability, notebook, CLI, grader `v2.29.0`, and `DRIFT-39`. |
| **`C091-5`** | Grader `v2.28.0` lacked Suite `091J` extraction and `DRIFT-39` audit record. | Upgraded `enter-conjectures-grader` to **`v2.29.0`** (`_extract_091j`, `NEW_SUITES_V11_TO_V19`, `DRIFT-39`) and executed `studies/run_grader.py run` live across all 809 studies / 45 suites. |
| **`C091-6`** | `README.md`, `pyproject.toml`, `__init__.py`, and `integration/enter_ec.lock.json` referenced `v43.0.0` (784 studies / 44 suites). | Updated all package metadata, `README.md` (with 0 broken relative links), and master documentation to `v44.0.0` (809 studies / 45 suites). |
