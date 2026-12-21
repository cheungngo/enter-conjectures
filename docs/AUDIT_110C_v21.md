# Forensic Audit & Upgrade Log — Suite `110C` (`enter-conjectures v21.0.0`)

**Audit Date:** 2026-12-21 | **Governance:** `ENTER-SIS 4.4` (`110C-R2`) | **Grader:** `enter-conjectures-grader v2.5.0`

## Forensic Upgrades Applied (`C10-1` – `C10-6`)

| Fix ID | Component | Defect Identified in Raw Bundle | Upgrade Applied in `v21.0.0` |
|---|---|---|---|
| **C10-1** | `src/enter_conjectures/suite_110c/fetch_data.py` | Contained 1 hardcoded container workspace path (`BASE = Path(...)`) and 1 `json.dumps(suppl_listings, indent=2)` call missing `allow_nan=False`. | Replaced hardcoded path with `os.environ.get("EC2026_110C_BASE", str(Path.cwd()))`, enforced `allow_nan=False`, and packaged all 9 modules under `enter_conjectures.suite_110c`. |
| **C10-2** | `notebooks/Programme_110C_13Studies.ipynb` | Cell 1 contained hardcoded Colab Drive paths; Cell 2 multi-line `!pip install` backslash continuation raised `SyntaxError: unexpected indent` on non-magic AST verification. | Scrubbed hardcoded Drive paths to portable environment variables (`$EC2026_110C_ROOT`, `$EC2026_COLAB_MOUNT`) and normalized Cell 2 `!pip install` so all 23 cells pass strict AST verification. |
| **C10-3** | `results/110C/SHA256_MANIFEST_110C.json` | Manifest verified 72/72 parent-relative hashes but lacked repo-root `"sha256"` compatibility map. | Upgraded to dual-compatible `"files"` + `"sha256"` maps sealing all 73 files in `results/110C/` with strict RFC 8259 JSON verification. |
| **C10-4** | `tests/test_suite_110c.py` | 15 dual-mode tests covered scientific results but did not assert `C10-1`/`C10-2`/`C10-3` repo-packaging invariants. | Preserved all 15 zero-bare-assert tests and added 2 dual-mode tests verifying `suite_110c` AST/portability, notebook AST/portability, and dual-schema SHA-256 manifest (`17` tests total). |
| **C10-5** | `src/enter_conjectures_grader/` (`v2.5.0`) | New 13-study `110C-R2` suite (`18/18` `C-AUDIT-01`–`C-AUDIT-18` corrections) required native two-axis grading and drift registration. | Added `_extract_110c` (13 studies + 12 conjectures `110C-H01`–`110C-H12`) and **`DRIFT-15`**, running `studies/run_grader.py run` live across all **494 studies / 22 suites / 120 conjectures / 15 drift audits**. |
| **C10-6** | `README.md`, `studies/110C_run_suite.py`, `integration/enter_ec.lock.json` | Repository specification and CLI needed full `v21.0.0` / Suite `110C` synchronization. | Added unified `studies/110C_run_suite.py`, bumped lockfile/package to `v21.0.0`, and updated every `README.md` section with 0 broken links and `193/193` dual-mode `pytest` PASS. |
