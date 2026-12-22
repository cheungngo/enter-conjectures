# Forensic Audit & Upgrade Ledger — Suite `110D-R3` (`v55.0.0`, `DRIFT-50`)

**Repository:** `cheungngo/enter-conjectures` (`v55.0.0`)  
**Grader:** `enter-conjectures-grader` (`v2.40.0`, `1,001` studies / `55` suites / `50` drift records `DRIFT-01`–`DRIFT-50`)  
**Suite:** `110D` (`110Dv0` + `110DvA`–`110DvL`, 13 Studies, upgraded in-place from Revision `110D-R2` / `v23.0.0` to Revision `110D-R3` / `v55.0.0`)  
**Governance:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, strict RFC-8259 JSON `allow_nan=False`, dual-schema `ENTER-SHA256-MANIFEST/2.0`, zero bare asserts)

## Nine Forensic Upgrades + Repository Hardening (`DRIFT-50`)

1. **`stats_engine.py` import ordering (`SyntaxError` fix):** Moved `from __future__ import annotations` above `from pathlib import Path` and enforced `compile()` across all 10 `suite_110d` modules.
2. **`fetch_data.py` lazy directory creation (repo hardening):** Replaced module-top-level `CACHE_DIR.mkdir(...)` and `RESULTS_DIR.mkdir(...)` side effects with lazy `ensure_dirs()` called only on active I/O (`record_input_file`, `download_file`).
3. **`110DvK` ChEMBL `Homo sapiens` `SINGLE PROTEIN` resolution:** Replaced misassigned targets (`TBK1` mouse `CHEMBL2189160` -> human **`CHEMBL5408`**, 13,123 bioactivities; `SIRT5` QPCT `CHEMBL4508` -> human **`CHEMBL2163183`**, 1,373 bioactivities; `SARM1` -> **`CHEMBL4523350`**, 168 bioactivities; purged Starch/Polypeptides for `NMNAT2`/`NMNAT3` into explicit `UNMAPPED_IN_CHEMBL` + `bot_MISS`).
4. **`110DvK` OpenFDA FAERS analytical Woolf 95% CIs:** Populated valid 95% CIs for all 11 non-zero ROR signals (`N = 21,054,159` background reports), confirming riluzole (`ROR=2.95 [2.09–4.16]`) and edaravone (`ROR=7.12 [5.25–9.67]`) hepatic disproportionality.
5. **`110DvE` 6-tissue GTEx v8 SuSiE cis-MR (5.75x expansion):** Expanded from 3 to 6 GTEx v8 tissues (`Brain_Cortex`, `Brain_Frontal_Cortex`, `Brain_Spinal_Cord`, `Brain_Cerebellum`, `Muscle_Skeletal`, `Whole_Blood`) with highest-PIP GWAS-overlapping variant selection (`23/138` tested vs `4/69`), uncovering **3 BH-FDR < 0.05 signals** (`SARM1` Blood $\beta=+0.174, q=0.0224$; `SIRT5` Cerebellum $\beta=+0.050, q=0.0224$; `RAPGEF3` Blood $\beta=-0.085, q=0.0280, \text{PIP}=1.0$, concordant nominal in Cerebellum & Muscle) — upgrading `110DvE` in Grader `v2.40.0` from `C (61.4)` to **`A+ (85.0)`** and upgrading `C09` to `PARTIALLY_SUPPORTED`.
6. **`110DvG` Live Stage-2 `GSE239901` 450K Blood DNAm (`61` ALS vs `61` Ctrl):** Scanned 410,093 CpGs, tested 1,881 target CpGs (149 BH-FDR < 0.05; mandatory inflation audit $\lambda_{\text{GC}}=1.4194$), doubly refuting `C07` (`M17` 0/8 FDR<0.05) and corroborating `C08` (`M18` `MTHFR` $q=4.38\times 10^{-4}$) & `C09` (`M16` `ASAP1` $q=2.81\times 10^{-4}$).
7. **`110DvA`/`110DvH` GTEx v10 underscore-header fix:** Populated live TPMs across all 85 genes in `110DvH_GTEx_v10_muscle_spinal_ref.csv` and all 8 modules in `110DvA_gtex_v10_cns_baseline.csv`.
8. **`110DvC` `unwrap_lifted()` CSV serialization & `110DvJ` NMN `arm_verdict` fix:** Eliminated all serialized `Lifted(...)` strings across CSVs and populated explicit `COMPARATIVE_TREATMENT_EFFECT_NOT_ESTABLISHED` verdicts for all 245 paired basal NMN genes.
9. **Dual-schema SHA-256 sealing & verification:** Sealed **69/69** artifacts (`results/110D/SHA256_MANIFEST_110D.json`), **11** 300-DPI figures (adding `Fig11_110DvEG_R3_CisMR_and_450K_DNAm.png`), portable 28-cell notebook (`notebooks/Programme_110D_12Studies.ipynb`, 14 AST-valid code cells), and **15/15** dual-mode `pytest` tests (`tests/test_suite_110d.py`).
