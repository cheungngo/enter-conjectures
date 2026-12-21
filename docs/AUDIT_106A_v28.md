# Programme EC-2026 Suite `106A` vNext Forensic Audit & Upgrade Ledger (`v28.0.0`)

**Suite**: `106A` vNext (`106AvA` v8.0, `106AvB` v4.0, `106AvC` v4.0, `106AvD` v4.0, `106AvE` v4.0, `106AvF` v5.0; `ENTER-SIS 4.4`, `enter-genomics v0.10.0`, 6 `ENTER-EXECUTION-WITNESS/1.0` records, 7 300-DPI PNG figures incl. contact sheet, 64 SHA-256 sealed files)
**Grader Release**: `enter-conjectures-grader v2.13.0` (592 studies, 29 suites, 333 new v11–v28 studies, 246 conjectures, 29 Atlas v9.0 targets, 23 drift audits `DRIFT-01`–`DRIFT-23`)

## Upgrades Applied (`A106-1`–`A106-6` + `DRIFT-23`)

1. **`A106-1` (Portability, Hardcoded Path Scrubbing & Strict RFC 8259 JSON)**:
   - Packaged all 8 modules (`__init__.py`, `enter_sis44_runtime.py`, `106AvA_v8.py`–`106AvF_v5.py`) under `src/enter_conjectures/suite_106a/`.
   - Scrubbed all hardcoded `/content/drive/MyDrive/...` and `/tmp/...` paths to portable relative/env-var defaults, normalized runtime imports, and enforced `allow_nan=False` on JSON serialization in `enter_sis44_runtime.py` and `106AvF_v5.py`.
2. **`A106-2` (Results, 7 300-DPI PNG Figures & Dual-Schema SHA-256 Manifest)**:
   - Installed all 6 arm directories (`106AvA_v8`–`106AvF_v5`) and 7 PNG figures under `results/106A/`.
   - Built dual-schema `results/106A/SHA256_MANIFEST_106A.json` (`files` list + `sha256` repo-root map) sealing all 64 files alongside per-arm `*_SHA256_manifest.txt`.
3. **`A106-3` (Portable AST-Verified Notebook)**:
   - Scrubbed all `/content/drive`, `MyDrive`, and `/tmp/` paths from `notebooks/Programme_106A_6Studies.ipynb` and AST-verified all 8 code cells.
4. **`A106-4` (Zero-Bare-Assert Dual-Mode Test Suite)**:
   - Upgraded `tests/test_suite_106a.py` from hardcoded `/tmp/106a_upgrade` and bare `assert` statements to repo-relative paths and explicit `if not (...): raise AssertionError(...)` guards across all 20 original tests + 3 regression tests (**23 zero-bare-assert dual-mode tests**; `268/268` dual-mode `pytest`).
5. **`A106-5` (Integrated `enter-conjectures-grader v2.13.0` + `DRIFT-23`)**:
   - Added `_extract_106a` (6 studies: `106AvA`–`106AvF`), `"106A"` in `schemas.py` & `cli.py`, and `DRIFT-23` in `atlas_adjudicator.py`, then ran `studies/run_grader.py run` live.
6. **`A106-6` (Unified CLI & Comprehensive `README.md` `v28.0.0` Synchronization)**:
   - Added `studies/106A_run_suite.py` (`summary` / `verify`) and updated every section of `README.md` with 0 broken links.
