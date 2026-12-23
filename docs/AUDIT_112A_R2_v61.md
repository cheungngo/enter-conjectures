# Forensic Audit & Upgrade Report — Suite `112A-R2` (`enter-conjectures v61.0.0`)

- **Suite**: `112A-R2` — NNS–Endocrine–SGLT–Microbiome Genomics Atlas (`33` live open-access studies `112Av0` + `112AvA`–`112AvAF`, `5,760`-cell `NNSLedger` [`6` compounds × `48` targets × `20` dimensions], `24` hypotheses `H01`–`H24`, `6` 300-DPI figures, `44` sealed files).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, strict RFC-8259 JSON `allow_nan=False`, zero bare asserts, dual-mode `pytest`).
- **Grader Integration**: `enter-conjectures-grader v2.46.0` (`DRIFT-56`, `1,149` studies across `60` suites).

## Forensic Defects Identified & Resolved (`C112A-1`–`C112A-6`)

| ID | Defect / Finding | Resolution in `v61.0.0` |
|---|---|---|
| `C112A-1` | Flat `src/` layout with local `from common import ...` and 2-level `BASE_DIR` | Packaged into `src/enter_conjectures/suite_112a/` with package-qualified imports and repo-root `BASE_DIR = parents[3]`. |
| `C112A-2` | Hardcoded `/content/drive` & `/tmp/eg.zip` in `build_deliverables.py` and `Programme_112A_33Studies.ipynb` (cells 1–2) | Replaced with env-driven `EC2026_112A_DRIVE_ROOT` and `tempfile.gettempdir()`; verified all notebook code cells AST-valid. |
| `C112A-3` | `SHA256_MANIFEST_112A.json` had `files` list without `sha256` lookup map & `entries` array | Upgraded to full dual-schema `ENTER-SHA256-MANIFEST/2.0` (`files` + `entries` + `sha256` dict, `44/44` verified). |
| `C112A-4` | No unified repository CLI under `studies/` | Added `studies/112A_run_suite.py` (`--verify`, `--summary`, `run`). |
| `C112A-5` | Grader `v2.45.0` lacked Suite `112A` extractor & `DRIFT-56` record | Added `_extract_112a` (33 studies), updated `NEW_SUITES_V11_TO_V19`, and logged `DRIFT-56` in `v2.46.0`. |
| `C112A-6` | Verification coverage for portability, dual-schema manifest, notebook AST & grader ingestion | Installed `tests/test_suite_112a.py` (6 QC01–QC32 tests + 2 portability/grader tests = `8/8` dual-mode PASS, `637/637` repo-wide). |
