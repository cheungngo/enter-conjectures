# Forensic Audit & Upgrade Report — Suite `110F-R1` (`enter-conjectures v62.0.0`)

- **Suite**: `110F-R1` — ALS/FTLD Multi-Omic Mechanistic Resilience Atlas (`33` live open-access studies `110Fv0` + `110FvA`–`110FvAF` across `8` Tracks, `60` falsifiable hypotheses `H01`–`H60`, `44` frozen modules [`ALS20` + `CGR-PUBLIC24`, `CGR-EXACT` explicitly `bot_MISS`], `1,920`-cell Evidence Atlas [`60 targets × 32 dimensions`], `24` 300-DPI figures, `119` sealed files).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, strict RFC-8259 JSON `allow_nan=False`, zero bare asserts, dual-mode `pytest`).
- **Grader Integration**: `enter-conjectures-grader v2.47.0` (`DRIFT-57`, `1,182` studies across `61` suites).

## Forensic Defects Identified & Resolved (`C110F-1`–`C110F-5`)

| ID | Defect / Finding | Resolution in `v62.0.0` |
|---|---|---|
| `C110F-1` | Hardcoded `/tmp/work_110f` and `/tmp/work_110f_cache` fallbacks in `suite_110f/common.py` and `/tmp/` comment in `track8_adjudication.py` | Replaced `get_work_root()` default with repo-root `Path(__file__).resolve().parents[3]` and `get_cache_dir()` with `tempfile.gettempdir()`. |
| `C110F-2` | Hardcoded `Path('/tmp/work_110f')` in `notebooks/Programme_110F_33Studies.ipynb` cell 1 | Replaced with `Path(tempfile.gettempdir()) / 'work_110f'`; verified all 18 cells AST-valid. |
| `C110F-3` | `SHA256_MANIFEST_110F.json` had dual `files`/`entries` keys but omitted top-level `"schema": "ENTER-SHA256-MANIFEST/2.0"` | Added `"schema": "ENTER-SHA256-MANIFEST/2.0"` and verified `119/119` SHA-256 digests. |
| `C110F-4` | Grader `v2.46.0` lacked Suite `110F` extractor & `DRIFT-57` record | Added `_extract_110f` (33 studies), updated `NEW_SUITES_V11_TO_V19`, and logged `DRIFT-57` in `v2.47.0`. |
| `C110F-5` | Verification coverage for portability and grader ingestion | Extended `tests/test_suite_110f.py` from 9 to 11 zero-bare-assert dual-mode tests (`648/648` repo-wide PASS). |
