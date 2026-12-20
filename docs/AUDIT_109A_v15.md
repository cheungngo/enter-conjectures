# Forensic Audit & Pipeline Upgrade Report — Suite `109A` (`v15.1.0`)

**Suite:** `109A` (`109AvA`–`109AvX`, 24 Comparative Cancer Genomics, HIV Immunogenomics & Molecular Compensation studies across 8 axes)  
**Target Release:** `cheungngo/enter-conjectures` `v15.1.0` (Molecular Resilience Atlas 15.1 — **359 studies across 16 suites**)  
**Governance:** `ENTER-SIS 4.3` (12/12 ledgers `L33`–`L44` PASS, `PUBLIC_DATA_ONLY=true`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, strict RFC 8259 JSON, full SHA-256 provenance)

## 1. Forensic Audit & Five Upgrades (`A1`–`A5`)

| Fix ID | Target | Issue Identified in Attached Archive | `v15.1.0` Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **A1** | `core_109a.py` & Notebook | `core_109a.py` and Notebook Cell 02 hardcoded `/content/drive` & `MyDrive` paths; Cell 20 used a bare `assert`. | Scrubbed `/content/drive` & `MyDrive` from `core_109a.py` and delivered portable, magic-free, AST-verified `notebooks/Programme_109A_24Studies.ipynb`. |
| **A2** | `tests/test_suite_109a.py` | Bare `assert`s silently stripped under `python3 -O`; `imputed_as_zero` checked with default `False` instead of requiring an explicit `False` witness flag. | Rewrote all 7 tests + added full CSV parseability check using explicit `pytest.fail(...)`, strict `allow_nan=False`, and explicit witness key enforcement (`python3` & `python3 -O` safe). |
| **A3** | `suite_109a/` & `fetch_api_caches_109a.py` | Standalone top-level `suite_109a` imports; `Paths109A.discover()` unconditionally created `public_cache/` on import; `fetch_api_caches_109a.py` lacked `allow_nan=False`. | Packaged cleanly under `src/enter_conjectures/suite_109a/` (7 modules) with relative imports, repo-aware `Paths109A.discover(create_dirs=True)`, and strict `allow_nan=False` in `fetch_api_caches_109a.py`. |
| **A4** | `studies/109A_run_suite.py`, Docs & Manifest | Runner lacked `summary`/`verify` modes; master summary was external to `docs/`. | Built unified `studies/109A_run_suite.py` (`summary`/`verify`/`run`), archived `docs/Programme_109A_Master_Summary.md`, and resealed `results/109A/SHA256_MANIFEST_109A.json` (**64 hashed files**). |
| **A5** | Repo Integration & Dual-Mode `pytest` | Standalone archive lacked `enter-conjectures` `v15.1.0` metadata/lockfile sync and repo-level tests. | Synced `v15.1.0` (359 studies across 16 suites), added `TestSuite109Av15` to `tests/test_enter_conjectures.py`, and verified full suite under both `python3 -m pytest` and `python3 -O -m pytest`. |

## 2. Empirical Verification Summary
- **All 24 studies (`109AvA`–`109AvX`)**: 7 `LIVE_COMPLETED`, 17 `PARTIAL_LIVE_WITH_BOT_MISS`, 19/19 conjectures (`109-H01`–`109-H19`) audited, 18 explicit `bot_MISS[...]` witnesses logged (`zero_imputed=False`).
- **12-Ledger Oncology/Immunogenomics Audit (`L33`–`L44`)**: **12/12 PASS**.
- **Publication Figures (300 DPI)**: All **10** PNG figures verified under `results/109A/figures/`.
- **Provenance**: `results/109A/SHA256_MANIFEST_109A.json` seals all **64** files cleanly.


## 2. Turnkey Stage-2 Hydration & Notebook Upgrades (`v15.1.0`, Fixes `A6`–`A8`)

| Fix ID | Target | Issue Identified in Updated `Programme_109A_Results_v1.0 (1).zip` | `v15.1.0` Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **A6** | `notebooks/Programme_109A_24Studies.ipynb` | Updated notebook Cell 02 hardcoded `/content/drive/MyDrive` paths, Cell 18 called unguarded `display(s2_df)`, and Cell 20 used bare `assert rc == 0` (stripped under `python3 -O`). | Rebuilt portable, AST-verified 21-cell notebook with env-configurable Colab mount (`ENTER_COLAB_MOUNT`), guarded `display()`, `RuntimeError` pytest gate, and zero hardcoded Drive paths. |
| **A7** | Stage-2 DepMap 24Q4 CRISPR & Resumable Downloads | Cell 18 imputed `NaN` `p_welch` as `1.0` before `bh_fdr(...)` (distorting `m`), checked `chunk["LikelyLoF"] == True` (fragile across mixed string/bool chunks), and wrote `curl -C -` directly to destination (treating interrupted >1 MB files as `[CACHED]`). | Fixed in `stage2_hydration_109a.py`: strict finite-only BH-FDR (unobservable tests stay `NaN`), chunk-safe `LikelyLoF` string/bool parsing, and atomic `.part` resumable downloads. |
| **A8** | `src/enter_conjectures/suite_109a/stage2_hydration_109a.py` & CLI | 31-URL Profile-1 download registry and 4-archive Stage-2 DepMap/GSE136125 pipeline existed only inside untestable notebook cells. | Factored into repo-native `stage2_hydration_109a.py`, wired `hydrate-profile1` & `hydrate-stage2` into `studies/109A_run_suite.py`, and added 4 `python3 -O`-safe unit tests (`test_08`–`test_11`). |
