# Forensic Audit & Integration Report: Suite `rNutr_R2` (`v2.0.0`, `rNutr000`–`rNutr100`) -> `enter-conjectures v120.0.0` (`DRIFT-114`)

- **Release:** `enter-conjectures v120.0.0` · `Molecular Resilience Atlas 62.0`
- **Grader:** `enter-conjectures-grader v2.104.0` (`DRIFT-114`, `2,527` studies across `106` suites)
- **Connections:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)
- **Suite Upgraded In-Place:** Suite `rNutr` (`rNutr_R1 v1.0.0`, `100` studies `rNutr001`–`rNutr100` -> `rNutr_R2 v2.0.0`, `101` studies `rNutr000`–`rNutr100`)

## 1. Incoming Code, Notebook & JSON Forensic Hygiene
- **Python scripts (`src/suite_rnutr/fetch_live_data.py`, `fetch_rnutr_r2_upgrades.py`, `run_rnutr_r2_101.py`) & `tests/rNutr/test_rnutr_r2_suite.py`:** `0` bare `assert` statements (`-O`-safe) and `1` hardcoded scratch `EC_REPO` path (`./artifacts/file_generation/ttl=63d/intermediate/repo/enter-conjectures`) in `run_rnutr_r2_101.py` L101 scrubbed to portable `pathlib.Path(__file__).resolve().parents[2]`.
- **Notebook (`notebooks/rNutr_R2_000_100_Pipeline.ipynb`):** `0` path leaks.
- **Strict RFC-8259 JSON:** All `101` study JSONs (`results/rNutr/studies/rNutr000.json`–`rNutr100.json`), `rNutr_R2_000_100_Master_Results.json`, and `MISSINGNESS_LEDGER_rNutr_R2.json` parse cleanly with `allow_nan=False` (`0` `NaN`/`Infinity`/`Lifted(` tokens).
- **Cryptographic Sealing:** Unified `130` files in `results/rNutr/` (all `101` R2 studies, `8` R2 + `6` archived R1 figures, `5` R2 + `2` archived R1 tables, `rNutr_R2_101Study_KG.{graphml,sqlite}` + archived `rNutr_R1_KG.sqlite`, `101`-claim `rNutr_enter_connections_claims.jsonl`, master results, and missingness ledgers) under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0` (`ENTER_SHA256_MANIFEST.json`, `SHA256_MANIFEST_rNutr.json`, `SHA256_MANIFEST_rNutr_R2.json`).

## 2. Scientific Upgrades Over `rNutr_R1` (`v114.0.0`)
- **Foundational `rNutr000` Added:** 2-year `r/nutrition` discourse (`10` clusters, `131` threads) vs. germline/RCT evidence (`Spearman rho = -0.7697`, TV overclaim bound `0.1445`) paired with GTEx 54-tissue Gavish-Donoho SVHT (`tau = 7.40`, `10` axes capturing `91.99%` variance).
- **Full Human Cohort Hydration (`0` `METADATA_ONLY` Remaining):** `21` hydrated human NCBI GEO cohorts (`N = 2,162` biopsies) + `10x Visium DLPFC 151673` (`3,639` spots, Moran's `I = 0.9547`).
- **Live Tabix Multi-Omic Colocalization (`51/51` Loci):** EBI eQTL Catalogue R8 (7 organs) × FinnGen R12 (8 clinical GWAS) executed via exact `2^K` HyPrColoc (`0` approximations): `SORT1` (`PP.H4 = 0.9972`, `SuSiE PIP = 0.9992`) and `MCM6` (`PP.H4 = 0.9911`) achieve `H2_FINEMAPPED`; `MTHFR` (`0.6932`) and `FADS1` (`0.6750`) pass `PP.H4 >= 0.50`; `PP.H3` firewall guards `LPA` (`0.9902`), `PDCD1` (`0.9261`), `GLP1R` (`0.9076`), and `PCSK9` (`0.7333`).
- **Pharmacovigilance, Calibration & Bridge Benchmark:** `1,600` OpenFDA FAERS True-PS reports (`16` agents × `100` reports) with analytical Woolf 95% CIs; `202`-claim dual `10-Track LOTO-CV` & `Organ-Domain LODO-CV` (`Brier = 0.08371`, `AUROC = 0.9749`); `20`-bridge `LINK-19` benchmark (`Precision@6 = 100.0%`, `Precision@10 = 100.0%`, `16/20 = 80.0%`).

## 3. Decoupled Two-Axis Grading Calibration (`DRIFT-114`)
- The incoming summary self-labeled all `101/101` studies `Tier A+`.
- `enter-conjectures-grader v2.104.0` preserves strict decoupled anti-inflation grading:
  - **Methodological Rigor:** `101 / 101` **`S1_GOLD`** (mean rigor **`99.79`**).
  - **Empirical Finding Tiers (mean priority **`80.75`**, top `rNutr095` at `92.3`):**
    - **`57 Tier A+`** (`POSITIVE`, up from `29` in R1): suite-wide BH `FDR < 0.05` and `BRIDGE-008` macrophage-composition clean (`9` studies flagged `is_causal_genetics=True` via live Tabix `PP.H4 >= 0.50`).
    - **`32 Tier B`** (`CONFOUNDED`): suite-wide BH `FDR < 0.05` but `BRIDGE-008` macrophage-composition sign inversion in paired human carotid atheroma `GSE43292` (`N = 64`, `32` paired donors).
    - **`12 Tier D`** (`NULL`): bounded null (`rNutr015`, `rNutr019`, `rNutr035`, `rNutr050`, `rNutr051`, `rNutr059`, `rNutr063`, `rNutr066`, `rNutr069`, `rNutr084`, `rNutr089`, `rNutr100`; BH `FDR >= 0.05` and nominal `cr2_p, acat_p >= 0.05`).
