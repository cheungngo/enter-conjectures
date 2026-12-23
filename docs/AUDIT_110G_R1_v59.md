# Forensic Audit & Upgrade Report — Suite `110G-R1` (`enter-conjectures v59.0.0`)

- **Suite**: `110G-R1` — ALS × Glutamatergic Homeostasis, Multi-Omic Vulnerability & Molecular Resilience Atlas (`13` studies: `110Gv0` + `110GvA`–`110GvL`, `50` targets × `20` dimensions = `1,000`-cell Evidence Atlas, `24` prespecified hypotheses `H01`–`H24`, `10` 300-DPI PNG+PDF figures, `106`-node / `155`-edge GraphML dependency graph).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, strict RFC-8259 JSON `allow_nan=False`, zero bare asserts, dual-mode `pytest`).
- **Grader Integration**: `enter-conjectures-grader v2.44.0` (`DRIFT-54`, `1,080` studies across `58` suites).

## Forensic Defects Identified & Resolved (`C110G-1`–`C110G-6`)

| ID | Defect / Finding | Resolution in `v59.0.0` |
|---|---|---|
| `C110G-1` | Hardcoded `/tmp/ec_110g_data` fallback in `suite_110g/governance.py` | Replaced with `Path(tempfile.gettempdir()) / "ec_110g_data"` (env-overridable via `EC2026_110G_DATA_DIR`). |
| `C110G-2` | Hardcoded Colab Drive mount paths in `Programme_110G_13Studies.ipynb` (cells 2 & 8), `study_vl.py`, and `Programme_110G_Master_Summary_R1.md` | Replaced with env-driven `EC2026_110G_DRIVE_ROOT` and `tempfile.gettempdir()`; verified all notebook code cells AST-valid. |
| `C110G-3` | Single-schema `SHA256_MANIFEST_110G.json` (`schema=None`, missing `entries` array) | Upgraded to dual-schema `ENTER-SHA256-MANIFEST/2.0` (`files` dict + `entries` list) and re-sealed alongside `SHA512_MANIFEST_110G.json` (`64/64` files verified). |
| `C110G-4` | CLI `studies/110G_run_suite.py` lacked offline `--verify` / `--summary` subcommands | Added `verify`/`--verify` and `summary`/`--summary` modes while preserving `--studies` and `--with-figures`. |
| `C110G-5` | Grader `v2.43.0` lacked Suite `110G` extractor & `DRIFT-54` record | Added `_extract_110g` (13 studies), updated `NEW_SUITES_V11_TO_V19`, and logged `DRIFT-54` in `v2.44.0`. |
| `C110G-6` | Verification coverage for portability, notebook AST, dual-schema manifest & grader ingestion | Extended `tests/test_suite_110g.py` from 9 to 11 zero-bare-assert dual-mode tests (`618/618` repo-wide PASS). |
