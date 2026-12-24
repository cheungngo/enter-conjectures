# Programme EC-2026 — Suite CONN02 (CONN02-R1) Integration & Hardening Audit (v82.0.0)

**Release:** `cheungngo/enter-conjectures` `v82.0.0`  
**Suite:** `CONN02` (`CONN02-R1`, `v1.0.0`) — 9 Live Public-Data Studies (`CONN02v0` + `CONN02vA`–`CONN02vH`)  
**Target Axis:** Cardiac–Neuro–Metabolic Ca2+ Dyad (`SRL`–`JPH2`–`ATP2A2`–`LMNA`) & Incretin (`GLP1R`–`ORAI1`) Isoform Architecture; Adjudication of `TENS-0017` (`SRL`) & `TENS-0006` (`ATP2A2`)  
**Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY=True`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`)

## 1. Defects Found & Resolved (DRIFT-76)

1. **C02-1 (Google-Search Wrapper URLs in Master Summary):** Unwrapped 12 Google-search redirect URLs in Section 6 of `suite_conn02_master_summary.md` to canonical direct public GEO/GTEx/Ensembl/GWAS/CT.gov/OpenFDA/MitoCarta URLs in `docs/Suite_CONN02_Master_Summary.md`.
2. **C02-2 (Hardcoded Temporary & Colab Paths + Unpackaged Stage Scripts):** Extracted and hardened all 3 stage execution scripts from notebook cells into importable `src/enter_conjectures/suite_conn02/` (`stage1_srl_gtex_hf.py`, `stage2_coloc_mps_simpson.py`, `stage3_ribo_faers_kg.py`) with env-configurable `EC2026_CONN02_*` / `EC2026_CONN01_*` / `EC2026_ENTER_GENOMICS_DIR` paths and lazy `ensure_dirs()`; scrubbed all hardcoded paths from `notebooks/Programme_CONN02_9Studies.ipynb`.
3. **C02-3 (Dual-Schema Manifest & Strict RFC-8259 Verification):** Sealed all 27 files (9 strict RFC-8259 study JSONs, 4 CSV tables, 12 dual-format 300-DPI figures, 73-node/85-edge GraphML KG, 8-claim JSONL) under dual-schema `ENTER-SHA256-MANIFEST/2.0` (`results/CONN02/SHA256_MANIFEST_CONN02.json` and `sha256_manifest.json`).
4. **C02-4 (Typed Missingness & Tension Resolution Ledger):** Preserved all 43 typed `bot_MISS[...]` tokens with zero zero-imputations; locked formal resolutions for `TENS-0017` (`SRL` comp-adj RE $\beta=-0.7866, p=9.16\times 10^{-6}$), `TENS-0006` (`ATP2A2` $I^2=0.0\%, \beta=-1.0239, p=8.32\times 10^{-36}$), and Atlas v9 `SRL` tier patch (`TIER_1_SPLICING_DOMINANT_STRIATED_HUB`).
5. **C02-5 (Grader `v2.66.0` & `enter-connections` Integration):** Added `_extract_conn02` and `DRIFT-76` in `enter-conjectures-grader v2.66.0`, CLI `studies/CONN02_run_suite.py`, 10 dual-mode tests (`tests/test_suite_conn02.py`), and executed `enter-connections v1.0.0` + 10/10 benchmarks live across all 1,571 studies / 74 suites.
