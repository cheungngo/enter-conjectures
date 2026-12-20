# Forensic Audit & Pipeline Upgrade Report — Suite `083G` (`v13.0.0`)

**Suite:** `083G` (`083GvA`–`083GvT`, 20 Dynamic Molecular Resilience Atlas studies across 6 axes)  
**Target Release:** `cheungngo/enter-conjectures` `v13.0.0` (Molecular Resilience Atlas 13.0 — **311 studies across 14 suites**)  
**Governance:** `ENTER-SIS 4.2` (`PUBLIC_DATA_ONLY=true`, `ALLOW_CONTROLLED_ACCESS=false`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, 24/24 ledgers PASS, strict RFC 8259 JSON, full SHA-256 provenance)

## 1. Forensic Audit & Five Upgrades (`G1`–`G5`)

| Fix ID | Target | Issue Identified in Attached Archive | `v13.0.0` Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **G1** | `tests/test_suite_083g.py` | Used bare `assert` throughout (silently stripped under `python3 -O -m pytest`) AND checked the wrong `bot_MISS` key (`imputed_as_zero` with default `False` instead of `zero_imputed`), masking potential `zero_imputed=True` violations. | Rewrote all 8 tests using explicit `pytest.fail(...)` (identical enforcement under `python3` and `python3 -O`), fixed strict `w.get("zero_imputed") is False` check, and enforced `json.dumps(..., allow_nan=False)`. |
| **G2** | `suite_083g/` & `Paths083G.discover()` | Standalone root imports (`from suite_083g...`) broke repo-native packaging; `Paths083G.discover()` unconditionally created `geo_cache/` and `http_cache/` directories even during read-only test imports. | Packaged cleanly under `src/enter_conjectures/suite_083g/` with relative imports and upgraded `Paths083G.discover(create_dirs=True)` to auto-resolve `enter-conjectures` repo root (`results/083G/`) while honoring `ENTER_STUDIES_ROOT`. |
| **G3** | `083GvA_vT_Dynamic_Resilience_Atlas.ipynb` | Cell 02 hardcoded `/content/drive` & `MyDrive` paths; Cell 18 used a bare `assert`. | Delivered portable, magic-free, AST-verified `notebooks/Programme_083G_20Studies.ipynb` with zero hardcoded Colab/Drive/container paths and zero bare `assert`s. |
| **G4** | `studies/083G_run_suite.py`, Docs & Manifest | Runner lacked `summary`/`verify` modes; master summary was external to `docs/`. | Built unified `studies/083G_run_suite.py` (`summary` / `verify` / `run`), archived `docs/Programme_083G_Master_Results_Summary.md`, and resealed `results/083G/SHA256_MANIFEST.json` (**40 hashed files**). |
| **G5** | Repo Integration & Dual-Mode `pytest` | Standalone archive lacked `enter-conjectures` metadata/lockfile sync and repo-level regression tests. | Synced `v13.0.0` (311 studies across 14 suites), added `TestSuite083Gv13` to `tests/test_enter_conjectures.py`, and verified full suite under both `python3 -m pytest` and `python3 -O -m pytest`. |

## 2. Empirical Verification Summary
- **All 20 studies (`083GvA`–`083GvT`)**: 8 `LIVE_COMPLETED`, 12 `PARTIAL_LIVE_WITH_BOT_MISS`, with **14 explicit `bot_MISS` witnesses** (`zero_imputed=False`, zero fabricated observations).
- **24-Ledger Governance Audit (`L01`–`L24`)**: **24/24 PASS**.
- **Unified $24 \times 12$ Resilience Atlas (`083GvT`)**: SVD PC1 explains `45.8%` of variance (top 5 PCs `87.9%`), Shannon effective rank = `5.585`.
- **Publication Figures (300 DPI)**: All **10** PNG figures verified under `results/083G/figures/`.
- **Provenance**: `results/083G/SHA256_MANIFEST.json` seals all **40** files cleanly.
