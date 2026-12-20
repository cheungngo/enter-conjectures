# Forensic Audit & Pipeline Upgrade Report — Suite `083F` (`v12.0.0`)

**Suite:** `083F` (`083FvA`–`083FvT`, 20 integrative longevity & cellular maintenance studies)  
**Target Release:** `cheungngo/enter-conjectures` `v12.0.0` (Molecular Resilience Atlas 12.0 — **291 studies across 13 suites**)  
**Governance:** `ENTER-SIS 4.2` (`PUBLIC_DATA_ONLY=true`, `ALLOW_CONTROLLED_ACCESS=false`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, strict RFC 8259 JSON, full SHA-256 provenance)

## 1. Forensic Audit & Five Upgrades (`F1`–`F5`)

| Fix ID | Target | Issue Identified in Attached Archive | `v12.0.0` Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **F1** | `core_083f.py` & `test_suite_083f.py` | 2 `json.dumps` calls in `run_l20_narrative_consistency_audit` and 2 in `test_suite_083f.py` lacked `allow_nan=False`. | Enforced `allow_nan=False` across all JSON serialization calls and verified all 22 JSON artifacts under `results/083F/` round-trip strictly under RFC 8259. |
| **F2** | `suite_083f/` package & `Paths083F.discover()` | Standalone root imports (`from suite_083f...`) and hardcoded `results/083F_v2` path failed when packaged inside `src/enter_conjectures/`; `discover()` always mutated directories. | Packaged cleanly under `src/enter_conjectures/suite_083f/` with relative imports and upgraded `Paths083F.discover(create_dirs=True)` to auto-resolve `enter-conjectures` repo root (`results/083F/`) while preserving `ENTER_STUDIES_ROOT`. |
| **F3** | `083FvA_vT_Public_Longevity_Genomics_v2.ipynb` | Cells 1 & 3 hardcoded `/content/drive` and `MyDrive` paths; Cell 3 used a bare `assert` (stripped under `python3 -O`). | Delivered portable, magic-free, AST-verified `notebooks/Programme_083F_20Studies.ipynb` with zero hardcoded Colab/Drive/container paths and explicit `FileNotFoundError` guards. |
| **F4** | `studies/083F_run_suite.py`, `AUDIT_083F_v1_to_v2.md` & Manifest | Runner lacked `summary`/`verify` modes; `AUDIT_083F_v1_to_v2.md` contained an unescaped tab (`\text{TE}` rendered as literal tab + `ext{TE}`). | Built unified `studies/083F_run_suite.py` (`summary` / `verify` / `run`), repaired the LaTeX escape in `results/083F/AUDIT_083F_v1_to_v2.md`, and resealed `results/083F/SHA256_MANIFEST.json` (**39 hashed files**). |
| **F5** | Test Suite & Dual-Mode `pytest` | Standalone `test_suite_083f.py` pointed to `results/083F_v2` and top-level `suite_083f`. | Ported `tests/test_suite_083f.py` to `enter_conjectures.suite_083f` + `results/083F/`, added `TestSuite083Fv12` to `tests/test_enter_conjectures.py`, and verified full suite under both `python3 -m pytest` and `python3 -O -m pytest`. |

## 2. Empirical Verification Summary
- **All 20 studies (`083FvA`–`083FvT`)**: 15 `LIVE_COMPLETED`, 5 `PARTIAL_LIVE_WITH_BOT_MISS` (`083FvC`, `083FvJ`, `083FvO`, `083FvP`, `083FvR`), with **11 explicit `bot_MISS` witnesses** (`zero_imputed=False`, zero fabricated observations).
- **20-Ledger Governance Audit (`L1`–`L20`)**: **20/20 PASS** (`0` Ledger `L20` narrative-vs-results violations across 25 automated checks).
- **Publication Figures (300 DPI)**: All **7** PNG figures verified under `results/083F/figures/`.
- **Provenance**: `results/083F/SHA256_MANIFEST.json` seals all **39** files cleanly.
