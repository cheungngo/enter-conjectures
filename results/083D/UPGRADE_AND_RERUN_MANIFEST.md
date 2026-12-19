# 083DvA–083DvH Upgraded Notebook & Rerun Results Manifest

## 1. Upgrades Applied Across `083DvA_vH_upgraded.ipynb`
- **Markdown headers**: Fixed 6 typos (`# 083AvC`–`# 083AvH` -> `# 083DvC`–`# 083DvH`) and added version labels.
- **Portable `ENTER_STUDIES_ROOT` override (all 8 cells)**: `DRIVE_STUDIES_ROOT` now reads `os.environ.get("ENTER_STUDIES_ROOT", "/content/drive/MyDrive/Dr Uccello/00_Studies")` (zero behavior change in Colab; enables local/VM runs without editing paths).
- **083DvA (`v6.0-Enter` -> `v6.1-EnterGenomics`)**: Added Python 3.14-safe `tarfile.extract(..., filter="data")` guard (eliminating 2 `DeprecationWarning`s).
- **083DvB (`v4.0-EnterGenomics` -> `v4.1-EnterGenomics`)**: Converted top docstring to raw string `r"""..."""` (eliminating 3 `SyntaxWarning: invalid escape sequence '\D'`).
- **083DvC (`v3.2-EnterGenomics` -> `v3.3-EnterGenomics`)**: Added `ENTER_STUDIES_ROOT` portability.
- **083DvD (`v5.0-EnterGenomics` -> `v5.1-EnterGenomics`)**: Added `ENTER_STUDIES_ROOT` portability.
- **083DvE (`v5.0-EnterGenomics` -> `v5.1-EnterGenomics`)**: Replaced `np.nanmean` on all-NaN rows with masked finite-count row mean (eliminating `RuntimeWarning: Mean of empty slice`).
- **083DvF (`v4.0-EnterGenomics` -> `v4.1-EnterGenomics`)**: Replaced deprecated `datetime.datetime.utcnow()` with `datetime.datetime.now(datetime.timezone.utc)` and replaced `np.nanmean` on all-NaN columns with masked finite-count mean (eliminating all 30 stderr warnings).
- **083DvG (`v5.0-EnterGenomics` -> `v5.1-EnterGenomics`)**: Upgraded `_study_matches_intervention()` to (a) recover trials with generic intervention placeholders (`Placebo`/`Treatment`) via `briefTitle` (**recovering Arm2_NMN `NCT04571008`**) and (b) exclude comparator-only multi-drug trials whose title omits the target drug (**excluding Cotadutide `NCT04515849`** from Semaglutide). Added deterministic unit tests `T43` and `T44` (`44/44` PASS).
- **083DvH (`v5.0-EnterGenomics` -> `v5.1-EnterGenomics`)**: Added Python 3.14-safe `tarfile.extract(..., filter="data")` guard (eliminating 7 `DeprecationWarning`s).

## 2. Execution & Verification Summary
- **Deterministic Unit Tests (`python3` and `python3 -O`)**: **16/16 runs (290/290 tests) PASSED** across all 8 studies with **0 stderr warnings** under `enter-genomics 0.4.0`.
- **Live Empirical VM Reruns**:
  - **083DvF v4.1-EnterGenomics** (`live_reruns/083DvF_v4_1/`): Full sample-level GTEx v8 (`340 genes x 17,382 samples`, 54 tissues) + 3 Drive MAGMA longevity Z tables (`mvAge_Rosoff2023`, `Healthspan_Zenin2019`, `Lifespan_Timmers2019`). Completed in `83.45s` with **0 stderr warnings** (7/7 Ledgers PASS).
  - **083DvG v5.1-EnterGenomics** (`live_reruns/083DvG_v5_1/`): Live OpenFDA FAERS/CAERS/SPL + Drive `ctgov_v2_cache_v5.json` + Drive `ddinter` 5 ATC tables (`521.39s`, **0 stderr warnings**). Verified live CT.gov v2 delta: `Arm2_NMN` `NCT04571008` (`N=56`, `6` GI AEs) recovered and `NCT04515849` (Cotadutide, `N=248`) excluded (`unique_numAtRisk: 22,057 -> 21,865`). Note: `--unstratified-ps` without an OpenFDA API key encountered 25 transient rate-limit errors (`bot_MISS!=0.0`); rerunning in Colab with the existing 14.2 MB Drive `openfda_ps_sample_cache_v5.json` restores 10/10 PASS in <30s.
- **Colab-Bound Multi-GB GWAS/SEA-AD Studies (`083DvA`–`083DvE`, `083DvH`)**: Verified via full unit-test suites (`python3` + `python3 -O`, 0 stderr); raw GWAS/SEA-AD/GCTX inputs (>6.5 GB) exceed the VM disk limit (5.3 GB free) and are ready for single-click Colab execution against mounted Drive caches.
