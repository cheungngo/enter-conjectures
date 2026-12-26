# Forensic Audit & Hardening Report — Suite `rNutr` (`rNutr_R1`, `v114.0.0`, `DRIFT-108`)

## 1. Scope & Governance
- **Suite:** `rNutr` (`rNutr_R1`, `v1.0.0`, 100 studies `rNutr001`–`rNutr100` across 10 nutrition & genomics tracks).
- **Standards:** `ENTER-SIS 4.4 + ENTER-KIS 2.0`, `PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-mode `-O`-safe `pytest`.
- **Atlas Integration:** `enter-conjectures v114.0.0` (`2,273` studies across `103` suites), `enter-conjectures-grader v2.98.0` (`DRIFT-108`), `enter-connections v2.0.0` (`ENTER-KIS 2.0`).

## 2. Six Forensic Bugs Identified & Resolved
1. **Bare `assert` stripped under `python3 -O` (`run_rnutr_100.py:512`)**:
   - *Finding:* `assert len(catalog) == 100` was bypassed under optimized bytecode execution.
   - *Fix:* Replaced with explicit `_require(len(catalog) == 100, ...)` raising `RuntimeError` in `src/suite_rnutr/run_rnutr_100.py`.
2. **Import-time filesystem side effects & hardcoded scratch path (`fetch_live_data.py:28-29`, `run_rnutr_100.py:58,65-66`)**:
   - *Finding:* Both scripts called `d.mkdir(parents=True, exist_ok=True)` at module import time, and `run_rnutr_100.py` hardcoded `EC_REPO = pathlib.Path("./artifacts/file_generation/ttl=63d/intermediate/repo/enter-conjectures")`.
   - *Fix:* Moved directory creation into `_ensure_dirs()` invoked from `main()`, added `RNUTR_PIPELINE_DIR` / `ENTER_CONJECTURES_REPO` env overrides, and resolved `EC_REPO` portably relative to `__file__`.
3. **Silent `MISSING_AS_ZERO` & `None` loss in `_unlift()` (`run_rnutr_100.py:368-401`)**:
   - *Finding:* Across all `19/100` studies where `coloc_mr_twas_fmap_ldsc.status == "LIVE_COLOC_MR_TWAS_FMAP_LDSC_COMPLETED"` (with `n_shared_variants >= 2` and valid `wald_beta`), `_unlift(obj, fallback=0.0)` only inspected `.value`, causing `pp_h3=null`, `pp_h4=null`, and zero-imputed `ivw_beta=0.0`, `ivw_se=0.0`, `ivw_p=1.0`. The remaining `81/100` studies recorded `BOT_MISS_INSUFFICIENT_SHARED_GTEX_EQTLS`.
   - *Fix:* Upgraded `_unlift()` in `src/suite_rnutr/run_rnutr_100.py` to inspect `.value/.payload/.val/.estimate/.beta/.effect/.se/.std_error/.standard_error/.p_value/.pvalue` with `fallback=None` (strictly enforcing `MISSING_AS_ZERO=False`), and logged the 19 affected historical records transparently in `DRIFT-108` without fabricating replacement values.
4. **JSON float rounding underflow (`run_rnutr_100.py:81`)**:
   - *Finding:* `sanitize_json()` applied `round(v, 6)` to all floats, truncating extreme p-values / FDR q-values `< 5e-7` (e.g., `rNutr095` `acat_combined_p = 8.62e-14`) to `0.0`.
   - *Fix:* Updated `sanitize_json()` in `src/suite_rnutr/run_rnutr_100.py` to preserve scientific precision (`f"{v:.6e}"`) for `0 < abs(v) < 1e-4`.
5. **Uncalibrated `100/100 Tier A+` self-grading**:
   - *Finding:* Incoming `rNutr_R1_001_100_Master_Results.json` self-labeled all `100/100` studies `Tier A+`, despite only `44/100` passing suite-wide BH `FDR < 0.05` and `29/100` exhibiting `BRIDGE-008` macrophage-composition sign inversion in paired carotid atheroma (`GSE43292`, `N = 64`, 32 paired donors).
   - *Fix:* `enter-conjectures-grader v2.98.0` (`_extract_rnutr`, `DRIFT-108`) grades `rNutr` strictly on empirical evidence: **`100/100 S1_GOLD`** rigor paired with **`29 A+` (FDR < 0.05, confounder-survived) / `15 B` (FDR < 0.05, `BRIDGE-008` composition-gated) / `14 C` (nominal directional, `FDR >= 0.05`) / `42 D` (bounded null)**.
6. **Manifest schema & optional-package test portability**:
   - *Fix:* Upgraded `results/rNutr/SHA256_MANIFEST_rNutr_R1.json` (plus `SHA256_MANIFEST_rNutr.json` and `ENTER_SHA256_MANIFEST.json`) to tri-schema `ENTER-SHA256-MANIFEST/2.0` (`files` + `entries` + `sha256_by_path`/`checksums`/`hashes`), generated 100 normalized `ENTER-KIS 2.0` claims in `results/rNutr/rNutr_enter_connections_claims.jsonl`, and hardened `tests/rNutr/test_rnutr_r1_suite.py` to verify sealed artifacts with optional live `enter-genomics` import guards.
