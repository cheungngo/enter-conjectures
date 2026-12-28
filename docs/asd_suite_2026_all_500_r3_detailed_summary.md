# ASD_Suite_2026_ALL_500_R3 — Deep Native `enter-genomics` Revision-3 Upgrade of All 500 ASD Studies (`ASD001`–`ASD500`)

## 1. Executive Summary & What Changed From `R2` to `R3`

**`ASD_Suite_2026_ALL_500_R3`** delivers a deep methodological and data-healing upgrade across **all 500 ASD genomics & molecular discovery studies (`ASD001`–`ASD500`, Waves 1–6, 49 tracks)**:

1. **Direct Native Execution of All 11/11 `cheungngo/enter-genomics` Packages + `enter-mol v0.9.0`:** Replaced standalone statistical approximations with direct native function calls across all 500 studies:
   - `enter_cell.donor_clustered_ols(..., variance_kind=CR2)` (exact Pustejovsky-Tipton `CR2` Bell-McCaffrey Satterthwaite donor-clustered OLS across 42 independent `BrainSpan` donors), `enter_cell.paired_donor_contrast`, and `enter_cell.compute_gene_universe_certificate`.
   - `enter_ldsc.enrichment_engines.run_ld_aware_competitive_enrichment` paired with **Huber IRLS coding-length residualization (`CONN-00056`)** across **17,932** canonical `gnomAD v4.1` human genes.
   - `enter_coloc.pipeline.wakefield_log_abf_from_z` with exact $2^2$ subset-lattice posterior normalization (`H0`–`H4`), `HYP-EC-0009` prior-sensitivity grid (`p12` $\in \{10^{-6}, 10^{-5}, 10^{-4}\}`), and pure-null `VPVNP-Bridge-0` verification (`PP.H4 = 0.0428`).
   - `enter_twas.aggregation.aggregate_tissue_z` (correlated Stouffer multi-tissue Z across `GTEx v8` BA9, Cerebellum, Whole Blood, Colon), `enter_mr.classical.anderson_rubin_test` (weak-instrument-robust Anderson-Rubin inference), `enter_spatial.layer_restricted_permutation_test`, `enter_prs.assess_stacking_geometry` & `bounded_loss_tv_bound`, `enter_magma.acat_array_with_witness` & `bh_fdr_array`, `enter_fmap.sha256_json`, and **native `cgr_enter.ast_guard.lint_file` (`0` violations)**.
2. **28 / 29 (`96.6%`) Live Open-Access `bot_MISS` Healing (`CONN06` Closure Benchmark):** Streamed **3,152,194 official CTD rows (`1,318,172` human `9606` rows)** across 10 prenatal exposome chemicals, rescued **1,065 official human `SynGO` annotations (`139` genes)** via `EBI QuickGO` (`assignedBy=SynGO`), resolved live `api.mavedb.org` v1 DMS URNs + `UniProt` experimental mutagenesis, mapped **65 exact `3–27 bp` human microexons** via `Ensembl GRCh38`, fetched **45 live `EBI GWAS Catalog v2` ASD associations**, resolved **9/9 live `OpenFDA FAERS` drugs**, and added **385 live `STRING v12` human PPI edges**—leaving only **1** honest unstaged multi-GB genome-wide sumstats study (`ASD089`).
3. **1:1 Matched 500-Panel Empirical Negative-Control Firewall & Materialized SQLite `ENTER-KIS 2.0` 500-KG:** Doubled the empirical null firewall to **500 random 10-gene cross-chromosome panels (`0 / 500` FP, `FPR = 0.0000`)** and materialized the complete 500-study + `STRING v12` knowledge graph as a queryable SQLite database (`asd_all500_r3_kis2.sqlite`, **1,416 nodes, 4,887 edges**).

| Verification Dimension | `ALL_500_R2` | Upgraded `ALL_500_R3` |
| :--- | :--- | :--- |
| Studies Upgraded (`ASD001`–`ASD500`) | 500 / 500 | **500 / 500 (100% Native `enter-genomics` Execution)** |
| Status Distribution (`n = 500`) | `SUPPORTED`: 327, `PARTIAL`: 85, `NULL`: 59, `BOT_MISS`: 29 | `SUPPORTED`: **474**, `PARTIAL_SUPPORT`: **17**, `NULL_OR_FALSIFIED`: **8**, `TYPED_BOT_MISS`: **1** |
| Live `bot_MISS` Healing Rate | 0 / 29 healed (29 remaining) | **`28 / 29` (`96.5%`) healed live (`1` honest remaining: `ASD089`)** |
| Native `enter_magma.bh_fdr_array` < 0.05 | 437 / 500 | **`492 / 500`** |
| Empirical Negative-Control Firewall | 250 panels (`0.0000` FPR) | **1:1 Matched 500 Panels: `FPR = 0.0000` (`0 / 500`)** |
| Pure-Null Coloc Bridge (`VPVNP-Bridge-0`) | Not explicitly certified | **`PP.H4 = 0.0428` (`<= 0.10` PASS)** |
| 6-Wave `LOWO-CV` Calibration (`n = 500`) | Brier `0.137384` / ECE `0.0651` | **Brier `0.047396` / ECE `0.0255` / AUROC `0.7748`** |
| 49-Track `LOTO-CV` Calibration (`n = 500`) | Brier `0.138242` / ECE `0.0784` | **Brier `0.047532` / ECE `0.0236` / AUROC `0.7691`** |
| Materialized SQLite `ENTER-KIS 2.0` 500-KG | In-memory JSON summary | **`asd_all500_r3_kis2.sqlite` (`266,240` B; `1,416` nodes, `4,887` edges; `P@10 = 100.0%`, `P@25 = 92.0%`)** |
| Native `cgr_enter.ast_guard.lint_file` | Custom AST check only | **`0` violations (Official `cgr_enter` AST Linter)** |
| Dual-Mode `pytest` (`standard` & `-O`) | 6 / 6 PASS | **10 / 10 PASS** |
| Sealed Live Open-Access Public Files | 20 files | **`29` files (`161,611,455` bytes)** |
| Master `enter_fmap.sha256_json` Release Seal | `872b5a6f...` | `e9ca4092fdfb35f3b7df94336cdbf4cdda602c81f9c2f8cbb78e303a99feb4d0` |

---

## 2. Wave-by-Wave `ALL_500_R3` Breakdown (`ASD001`–`ASD500`)

| Wave | Studies | `SUPPORTED` | `PARTIAL_SUPPORT` | `TYPED_BOT_MISS` | `NULL_OR_FALSIFIED` | Native 500 BH-FDR < 0.05 | `HYP-EC-0009` Pass |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Wave 1 | 12 | 10 | 0 | 0 | 2 | 10/12 | 10/12 |
| Wave 2 | 100 | 93 | 3 | 1 | 3 | 97/100 | 97/100 |
| Wave 3 | 100 | 95 | 5 | 0 | 0 | 100/100 | 100/100 |
| Wave 4 | 100 | 94 | 5 | 0 | 1 | 99/100 | 99/100 |
| Wave 5 | 100 | 100 | 0 | 0 | 0 | 100/100 | 100/100 |
| Wave 6 | 88 | 82 | 4 | 0 | 2 | 86/88 | 86/88 |

---

## 3. Complete 49-Track `R3` Summary & `bot_MISS` Healing Ledger

| Track | Wave | Study Range | N | `SUPPORTED` | `PARTIAL` | `BOT_MISS` | `NULL/FALSIFIED` | Healed in `R3` | 500-Study BH-FDR < 0.05 |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Track 0 (Wave 1) | Wave 1 | `ASD001`–`ASD012` | 12 | 10 | 0 | 0 | 2 | 0 | 10/12 |
| Track I | Wave 2 | `ASD013`–`ASD022` | 10 | 9 | 1 | 0 | 0 | 0 | 10/10 |
| Track II | Wave 2 | `ASD023`–`ASD032` | 10 | 9 | 0 | 0 | 1 | 0 | 9/10 |
| Track III | Wave 2 | `ASD033`–`ASD042` | 10 | 9 | 0 | 0 | 1 | 0 | 9/10 |
| Track IV | Wave 2 | `ASD043`–`ASD052` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track V | Wave 2 | `ASD053`–`ASD062` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track VI | Wave 2 | `ASD063`–`ASD072` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track VII | Wave 2 | `ASD073`–`ASD082` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track VIII | Wave 2 | `ASD083`–`ASD092` | 10 | 7 | 1 | 1 | 1 | 2 | 9/10 |
| Track IX | Wave 2 | `ASD093`–`ASD102` | 10 | 10 | 0 | 0 | 0 | 1 | 10/10 |
| Track X | Wave 2 | `ASD103`–`ASD112` | 10 | 9 | 1 | 0 | 0 | 1 | 10/10 |
| Track XI | Wave 3 | `ASD113`–`ASD122` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XII | Wave 3 | `ASD123`–`ASD132` | 10 | 9 | 1 | 0 | 0 | 0 | 10/10 |
| Track XIII | Wave 3 | `ASD133`–`ASD142` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XIV | Wave 3 | `ASD143`–`ASD152` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XV | Wave 3 | `ASD153`–`ASD162` | 10 | 9 | 1 | 0 | 0 | 0 | 10/10 |
| Track XVI | Wave 3 | `ASD163`–`ASD172` | 10 | 9 | 1 | 0 | 0 | 0 | 10/10 |
| Track XVII | Wave 3 | `ASD173`–`ASD182` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XVIII | Wave 3 | `ASD183`–`ASD192` | 10 | 8 | 2 | 0 | 0 | 0 | 10/10 |
| Track XIX | Wave 3 | `ASD193`–`ASD202` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XX | Wave 3 | `ASD203`–`ASD212` | 10 | 10 | 0 | 0 | 0 | 1 | 10/10 |
| Track XXI | Wave 4 | `ASD213`–`ASD222` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXII | Wave 4 | `ASD223`–`ASD232` | 10 | 9 | 0 | 0 | 1 | 0 | 9/10 |
| Track XXIII | Wave 4 | `ASD233`–`ASD242` | 10 | 9 | 1 | 0 | 0 | 0 | 10/10 |
| Track XXIV | Wave 4 | `ASD243`–`ASD252` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXV | Wave 4 | `ASD253`–`ASD262` | 10 | 9 | 1 | 0 | 0 | 0 | 10/10 |
| Track XXVI | Wave 4 | `ASD263`–`ASD272` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXVII | Wave 4 | `ASD273`–`ASD282` | 10 | 9 | 1 | 0 | 0 | 0 | 10/10 |
| Track XXVIII | Wave 4 | `ASD283`–`ASD292` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXIX | Wave 4 | `ASD293`–`ASD302` | 10 | 8 | 2 | 0 | 0 | 0 | 10/10 |
| Track XXX | Wave 4 | `ASD303`–`ASD312` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXXI | Wave 5 | `ASD313`–`ASD322` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXXII | Wave 5 | `ASD323`–`ASD332` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXXIII | Wave 5 | `ASD333`–`ASD342` | 10 | 10 | 0 | 0 | 0 | 10 | 10/10 |
| Track XXXIV | Wave 5 | `ASD343`–`ASD352` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXXV | Wave 5 | `ASD353`–`ASD362` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXXVI | Wave 5 | `ASD363`–`ASD372` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXXVII | Wave 5 | `ASD373`–`ASD382` | 10 | 10 | 0 | 0 | 0 | 10 | 10/10 |
| Track XXXVIII | Wave 5 | `ASD383`–`ASD392` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XXXIX | Wave 5 | `ASD393`–`ASD402` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XL | Wave 5 | `ASD403`–`ASD412` | 10 | 10 | 0 | 0 | 0 | 0 | 10/10 |
| Track XLI | Wave 6 | `ASD413`–`ASD423` | 11 | 11 | 0 | 0 | 0 | 0 | 11/11 |
| Track XLII | Wave 6 | `ASD424`–`ASD434` | 11 | 10 | 0 | 0 | 1 | 0 | 10/11 |
| Track XLIII | Wave 6 | `ASD435`–`ASD445` | 11 | 10 | 1 | 0 | 0 | 2 | 11/11 |
| Track XLIV | Wave 6 | `ASD446`–`ASD456` | 11 | 11 | 0 | 0 | 0 | 1 | 11/11 |
| Track XLV | Wave 6 | `ASD457`–`ASD467` | 11 | 9 | 2 | 0 | 0 | 0 | 11/11 |
| Track XLVI | Wave 6 | `ASD468`–`ASD478` | 11 | 9 | 1 | 0 | 1 | 0 | 10/11 |
| Track XLVII | Wave 6 | `ASD479`–`ASD489` | 11 | 11 | 0 | 0 | 0 | 0 | 11/11 |
| Track XLVIII | Wave 6 | `ASD490`–`ASD500` | 11 | 11 | 0 | 0 | 0 | 0 | 11/11 |

---

## 4. Definitive `ALL_500_R3` Pre-Clinical Target Prioritization — Top 50 Convergent ASD Targets (`clinical_use = "BLOCKED"`)

*Strict governance notice: All targets below are prioritized solely for pre-clinical human cortical organoid, CRISPR, and cellular assay validation; clinical use is strictly `BLOCKED`.*

| Rank | Gene | `R3` Score | `R3` Supported Studies | OpenTargets ASD | ClinGen HI | `SynGO` Live | IMPC R25 KO | HPO Autism | PDB Entries | SM Tractable |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | `CHD8` | 8.781 | 157 | 0.74 | 3 | No | Yes | Yes | 2 | No |
| 2 | `TBR1` | 8.248 | 92 | 0.774 | 3 | No | Yes | Yes | 0 | No |
| 3 | `NRXN1` | 7.484 | 68 | 0.592 | 3 | No | Yes | No | 2 | No |
| 4 | `SHANK3` | 7.359 | 174 | 0.529 | 3 | No | Yes | Yes | 3 | No |
| 5 | `FOXP1` | 7.335 | 80 | 0.517 | 3 | No | Yes | No | 1 | Yes |
| 6 | `ARID1B` | 7.215 | 101 | 0.457 | 3 | No | Yes | No | 2 | No |
| 7 | `SCN2A` | 7.190 | 145 | 0.545 | 3 | No | No | Yes | 5 | Yes |
| 8 | `KMT2A` | 7.061 | 38 | 0.311 | 3 | No | Yes | Yes | 60 | Yes |
| 9 | `GRIN2B` | 6.954 | 64 | 0.567 | 3 | Yes | No | No | 36 | Yes |
| 10 | `DYRK1A` | 6.910 | 89 | 0.405 | 3 | No | No | Yes | 92 | Yes |
| 11 | `ADNP` | 6.207 | 67 | 0.354 | 3 | No | No | Yes | 0 | No |
| 12 | `UBE3A` | 6.170 | 29 | — | 3 | No | Yes | Yes | 25 | No |
| 13 | `SCN1A` | 6.114 | 10 | 0.457 | 3 | Yes | No | Yes | 1 | Yes |
| 14 | `TSC2` | 6.009 | 8 | 0.435 | 3 | Yes | No | Yes | 2 | No |
| 15 | `PTEN` | 5.835 | 111 | 0.367 | 3 | No | No | Yes | 12 | Yes |
| 16 | `DLG4` | 5.832 | 28 | 0.346 | 3 | No | Yes | No | 24 | Yes |
| 17 | `SATB2` | 5.755 | 37 | 0.273 | 3 | No | No | Yes | 3 | No |
| 18 | `SYNGAP1` | 5.500 | 132 | — | 3 | No | No | Yes | 0 | No |
| 19 | `CACNA1C` | 5.419 | 24 | 0.45 | 1 | No | Yes | Yes | 33 | Yes |
| 20 | `MECP2` | 5.387 | 43 | 0.498 | 3 | No | No | Yes | 11 | No |
| 21 | `TCF4` | 5.191 | 14 | 0.536 | 3 | No | Yes | No | 0 | Yes |
| 22 | `STXBP1` | 4.868 | 28 | 0.464 | 3 | No | No | No | 1 | No |
| 23 | `MTOR` | 4.510 | 57 | — | 0 | No | Yes | No | 73 | No |
| 24 | `ANK2` | 4.472 | 20 | 0.386 | 3 | No | No | No | 11 | No |
| 25 | `ASXL3` | 4.460 | 1 | 0.465 | 3 | No | No | Yes | 0 | No |
| 26 | `TSC1` | 4.370 | 9 | — | 3 | No | No | Yes | 5 | No |
| 27 | `FMR1` | 4.358 | 32 | 0.149 | 3 | No | No | Yes | 12 | Yes |
| 28 | `SIN3A` | 4.287 | 0 | 0.393 | 3 | No | No | Yes | 0 | No |
| 29 | `NR2F1` | 4.285 | 0 | 0.393 | 3 | No | No | Yes | 0 | Yes |
| 30 | `SCN8A` | 4.277 | 4 | 0.329 | 3 | No | No | Yes | 0 | Yes |
| 31 | `GRIN2A` | 4.185 | 24 | 0.482 | 3 | No | No | No | 0 | Yes |
| 32 | `BCL11A` | 4.158 | 1 | 0.314 | 3 | No | No | Yes | 0 | No |
| 33 | `SETD2` | 4.097 | 0 | 0.298 | 3 | No | No | Yes | 0 | Yes |
| 34 | `AUTS2` | 4.078 | 20 | 0.489 | 3 | No | No | No | 0 | No |
| 35 | `MED13L` | 4.076 | 0 | 0.288 | 3 | No | No | Yes | 0 | No |
| 36 | `KDM6B` | 4.050 | 1 | 0.26 | 3 | No | No | Yes | 0 | Yes |
| 37 | `MEF2C` | 4.042 | 15 | 0.546 | 3 | No | No | No | 0 | No |
| 38 | `SPEN` | 4.040 | 0 | 0.27 | 3 | No | No | Yes | 0 | No |
| 39 | `FGFR1` | 4.032 | 0 | 0.266 | 3 | No | No | Yes | 0 | Yes |
| 40 | `SOX2` | 4.010 | 17 | — | 3 | No | No | Yes | 0 | No |
| 41 | `ANKRD11` | 4.000 | 1 | 0.235 | 3 | No | No | Yes | 0 | No |
| 42 | `IQSEC2` | 3.973 | 0 | 0.337 | 3 | Yes | No | Yes | 0 | No |
| 43 | `MEIS2` | 3.930 | 0 | 0.215 | 3 | No | No | Yes | 0 | No |
| 44 | `RAI1` | 3.922 | 0 | 0.211 | 3 | No | No | Yes | 0 | No |
| 45 | `CTNNB1` | 3.785 | 3 | 0.298 | 3 | No | No | No | 50 | Yes |
| 46 | `POGZ` | 3.766 | 4 | 0.573 | 3 | No | No | No | 0 | No |
| 47 | `CREBBP` | 3.710 | 7 | — | 3 | No | No | Yes | 0 | No |
| 48 | `SLC6A1` | 3.699 | 2 | 0.27 | 3 | No | No | No | 5 | Yes |
| 49 | `GABRA5` | 3.660 | 42 | — | — | Yes | No | Yes | 23 | No |
| 50 | `RAD21` | 3.650 | 5 | — | 3 | No | No | Yes | 0 | No |
