# Forensic Audit & Upgrade Report — Suite `110H-R1` (`enter-conjectures v60.0.0`)

- **Suite**: `110H-R1` — ALS/MND Molecular Resilience, Functional Validation & Translational Triangulation (`36` live studies `110HvA`–`110HvAJ` across `8` Tracks, Mean Axis A = `93.69/100`, `1,400`-cell Typed Evidence Atlas [`50 × 28`, `0` missing-as-zero], `12`-Paradox Ledger `P01`–`P12`, `14` reopened `075_MND` claims `C01`–`C14`, `24` 300-DPI PNG figures, `2` GraphML dependency graphs).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, strict RFC-8259 JSON `allow_nan=False`, zero bare asserts, dual-mode `pytest`).
- **Grader Integration**: `enter-conjectures-grader v2.45.0` (`DRIFT-55`, `1,116` studies across `59` suites).

## Forensic Defects Identified & Resolved (`C110H-1`–`C110H-7`)

| ID | Defect / Finding | Resolution in `v60.0.0` |
|---|---|---|
| `C110H-1` | `41` bare `assert` statements in `tests/test_suite_110h.py` (silently stripped under `python3 -O`) | Converted all 41 assertions to runtime `_check(cond, msg)` enforced in both standard and `-O` modes. |
| `C110H-2` | Bare `assert callable(coloc_abf)` in `suite_110h/track5_genetics.py` | Replaced with explicit runtime `if not callable(coloc_abf): raise RuntimeError(...)`. |
| `C110H-3` | Hardcoded `/tmp/110h_cache` in `suite_110h/config.py` and `/tmp/110h_heavy` in 5 track modules | Replaced with `Path(tempfile.gettempdir()) / "110h_cache"` and `$EC2026_110H_HEAVY_DIR`. |
| `C110H-4` | Scratch packaging/inspection scripts (`studies/package_110h.py` with container paths & `studies/inspect_moesm.py`) | Excluded scratch build scripts from `studies/`; upgraded `studies/110H_run_suite.py` with offline `--verify` and `--summary`. |
| `C110H-5` | Hardcoded `/content/drive` & `/tmp/` paths across `Programme_110H_36Studies.ipynb` (cells 0–8) & summary | Scrubbed to env-driven `EC2026_110H_DRIVE_ROOT`, `EC2026_REPO_ROOT`, and `tempfile.gettempdir()`; verified all code cells AST-valid. |
| `C110H-6` | Plain-text manifest only (`manifests/110H_MANIFEST_SHA256.txt`) without dual-schema JSON manifest | Preserved `110H_MANIFEST_SHA256.txt` (`113/113`) and added dual-schema `ENTER-SHA256-MANIFEST/2.0` `SHA256_MANIFEST_110H.json` (`114/114` verified). |
| `C110H-7` | Grader `v2.44.0` lacked Suite `110H` extractor & `DRIFT-55` record | Added `_extract_110h` (36 studies), updated `NEW_SUITES_V11_TO_V19`, logged `DRIFT-55` in `v2.45.0`, and verified `11/11` dual-mode Suite `110H` tests (`629/629` repo-wide). |
