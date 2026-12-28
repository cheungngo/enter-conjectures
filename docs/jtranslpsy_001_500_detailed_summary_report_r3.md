# Programme EC-2026 Unified Revision-3 `500`-Study Master Summary: `jTranslPSY001`–`jTranslPSY500` (`jTranslPSY_ALL_500_R3`, `v5.3.0`)

**Suite:** `jTranslPSY_ALL_500_R3` (`v5.3.0`, deep forensic rerun & algorithmic upgrade of all `500` studies `jTranslPSY001`–`jTranslPSY500` across `5` Waves `W1`–`W5` and `50` orthogonal tracks `T01`–`T50`)  
**Algorithmic Stack:** Full numerical primitives across all `11/11` [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) packages (`enter_core`, `cgr_enter`, `enter_cell`, `enter_coloc`, `enter_fmap`, `enter_ldsc`, `enter_magma`, `enter_mr`, `enter_prs`, `enter_spatial`, `enter_twas`; **`0` official `cgr_enter.ast_guard` violations**) + [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`)  
**Knowledge Lineage:** Direct live cross-mapping against [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) **`v139.0.0` (Molecular Resilience Atlas 81.0, `3,962` studies across `142` suites, `enter-connections v2.0.0`: `20` Scientific Bridges, `53` Hypotheses, `160` KIS 2.0 Contradictions, `LINK-25` & `LINK-19`)**, sealed in a 10-table SQLite FTS5 Knowledge Graph (`jTranslPSY_ALL_500_R3_KG.sqlite`)  
**Governance:** `PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `MISSING_AS_ZERO=false` (typed `bot_MISS[...]` tokens preserved) · `AUTOMATIC_CONTRADICTION_RESOLUTION=false` · `ZERO_POST_TIER_CV_LEAKAGE=true` · `ZERO_GEO_STUBS_REMAINING=true` · `ENTER-SIS 4.4` · `ENTER-KIS 2.0` · `ENTER-SHA256-MANIFEST/2.0`

## 1. Forensic Upgrade Delta (`v5.2.0` R2 → `v5.3.0` R3) & Headline Metrics (`N = 500`)

| Dimension | Prior `v5.2.0` (`ALL_500_R2`) | Upgraded `v5.3.0` (`ALL_500_R3`) | Scientific & Methodological Upgrade |
| :--- | :--- | :--- | :--- |
| Live Human GEO Contrasts & Stub Rescue | `17` contrasts (`2` RNA-seq stubs unrescued) | **`28` contrasts (`0` stubs remaining)** | Rescued `GSE68719` BA9 RNA-seq (`N=73`) & `GSE104462` ferroptosis + added `9` `GSE53987` brain contrasts (`N=205`) |
| Per-Gene Human Post-Mortem Brain Meta-Analysis | None (`0` per-gene brain meta-scores) | **`903/916` genes (`N=278` brains, `10` contrasts)** | DerSimonian–Laird RE meta-analysis across `BA46 PFC`, `Hippocampus`, `Striatum` (`SCZ`/`BD`/`MDD`) + `BA9` RNA-seq |
| `enter_fmap` & `enter_ldsc` Numerical Depth | Hash & ChrX domain helper only | **Matrix PSD (`441/500`) + LD Scores (`441/500`) + Null Ceiling (`176/500`)** | Live `assess_matrix_representation`, `compute_annotation_ld_scores` & `compare_null_models` ceiling |
| `500`-Pair Cross-Chr Negative-Control Firewall | Raw `0.5120` → PC6 `0.0600` (`>0.05`) | **Raw `0.5320` → Rank+PC6 `0.0180` → PC14 `0.0260` → Spatial `0.0000`** | All `3` deconfounded/permuted tiers strictly **`PASS <= 0.05`** (`-96.6%` FPR drop) |
| Cross-Wave Adjudication & CV Leakage Audit | Post-tier `priority_score` in `X` (`AUROC 0.9999`) | **Strictly Zero-Leakage (`9` raw bio features only)** | Eliminated `priority_score`/`rigor_score` circularity; uniform `W1`–`W5` adjudication (`231` drift-reconciled) |
| Leakage-Free `5`-Wave `LOWO-CV` (`N=500`) | `0.9998` / `0.00620` (post-tier score leak) | **AUROC `0.9042` / Brier `0.08483`** | Genuine out-of-wave generalization (`W1` `0.9387` .. `W5` `0.8657`) |
| Leakage-Free `50`-Track `LOTO-CV` (`N=500`) | `0.9999` / `0.00587` (post-tier score leak) | **AUROC `0.9053` / Brier `0.08592`** | Genuine out-of-track generalization (`Sel-Risk -23.08%` @ `80%` cov, `q90=0.4711`) |
| `enter-conjectures` Lineage Integration | `v137.0.0` text reference | **`v139.0.0` (`20` Bridges, `53` Hypotheses, `160` Tensions)** | `101` Bridge-linked & `203` KIS 2.0 tension-preserving studies; non-circular `LINK-25` & `LINK-19` |
| Official `cgr_enter.ast_guard` & Dual-Mode `pytest` | Unchecked AST / `18/18` PASS | **`0` AST Violations / `20/20` PASS** | Both `python3 -m pytest` & `python3 -O -m pytest` across `513` SHA-256-sealed files |

## 2. Deep `11/11` `cheungngo/enter-genomics` Numerical Execution Audit (`500/500` Studies)

| Package | Live Executed Primitives | `500`-Study R3 Coverage / Empirical Result |
| :--- | :--- | :--- |
| `enter_cell` | `donor_clustered_ols` (CR2) + `compute_gene_universe_certificate` + `paired_donor_contrast` | **`500/500`** studies with `10`-contrast (`N=278`) human post-mortem brain meta-scores (`500/500`); **`27` live GEO CR2 contrasts**; mean universe cov = **`0.9836`** |
| `enter_coloc` | `compute_coloc_abf_from_log_bf` (Open Targets genetic log-BF × 10-cohort Brain Meta-Z log-BF) | **`473/500`** studies; mean conditional Wakefield `PP.H4` = **`0.993`** |
| `enter_mr` | `classical.anderson_rubin_test` + `classical.heterogeneity_test` | **`441/500`** studies evaluated for weak-IV-robust causal AR $p$-value & Cochran's $Q$ |
| `enter_spatial` | `layer_restricted_permutation_test` (`13` CNS Brain Subregions vs `41` Peripheral Tissues) | **`473/500`** studies + `500`-pair cross-chr firewall (`FPR = 0.0000`) |
| `enter_ldsc` | `compute_annotation_ld_scores` + `compare_null_models` + `classify_chrx_domain` | **`441/500`** 54-tissue annotation LD scores; **`176/500`** null-disagreement ceilings imposed; **`77`** ChrX panels |
| `enter_fmap` | `assess_matrix_representation` + `count_independent_evidence` + `sha256_json` | **`441/500`** PSD correlation matrices verified; **`500/500`** independent evidence counts & SHA-256 certificates |
| `enter_prs` | `assess_stacking_geometry` + `bounded_loss_tv_bound` | **`441/500`** correlation matrices audited for condition number + transportability TV bounds |
| `enter_twas` | `compute_effective_instrument_rank` + `aggregate_tissue_z` (`correlated_stouffer`) | **`441/500`** effective rank & correlated multi-tissue Stouffer $Z$ audits |
| `enter_magma` | `acat_array_with_witness` + `bh_fdr_array` | **`500/500`** ExecutionWitness-backed omnibus ACAT + `500`-study programme BH-FDR |
| `cgr_enter` | `ast_guard.lint_file` + `ast_guard.lint_python_source` + `audit_expression_floor` | **`0` AST violations** across all production scripts, tests & notebook cells; **`500/500`** floor audits passed |
| `enter_core` | `acat` (`PValue(logp=...)`) + typed `bot_MISS[...]` `Lifted` semantics | **`500/500` `S1_GOLD`** (`210` typed `bot_MISS[...]` tokens preserved without zero-imputation) |

## 3. Strictly Leakage-Free `500`-Study Cross-Validation (`9` Raw Biological Features Only)

**Raw Feature Vector (`ZERO` `priority_score`, `rigor_score`, or design flags):** `ot_signal, gtex_tau, ba9_abs_z, brain10_mag_z, mr_neglog10p, spatial_neglog10p, twas_abs_z, ldsc_cns_ld, ldsc_ceiling`

| Validation Split | Study Scope | `A+` / `A` / `B` / `D` | Out-of-Fold Brier | Out-of-Fold AUROC | ECE |
| :--- | :--- | :---: | ---: | ---: | ---: |
| **LOWO Held-Out W1** | `jTranslPSY001`–`jTranslPSY100` | 56 / 18 / 21 / 5 | 0.08233 | 0.9387 | 0.17195 |
| **LOWO Held-Out W2** | `jTranslPSY101`–`jTranslPSY200` | 47 / 18 / 9 / 26 | 0.07866 | 0.9178 | 0.08818 |
| **LOWO Held-Out W3** | `jTranslPSY201`–`jTranslPSY300` | 63 / 11 / 9 / 17 | 0.05012 | 0.9350 | 0.05349 |
| **LOWO Held-Out W4** | `jTranslPSY301`–`jTranslPSY400` | 54 / 23 / 11 / 12 | 0.08906 | 0.8806 | 0.05442 |
| **LOWO Held-Out W5** | `jTranslPSY401`–`jTranslPSY500` | 43 / 22 / 21 / 14 | 0.12400 | 0.8657 | 0.13008 |
| **Pooled 5-Wave `LOWO-CV`** | `jTranslPSY001`–`jTranslPSY500` | **263 / 92 / 71 / 74** | **0.08483** | **0.9042** | **0.11093** |
| **50-Track `LOTO-CV` (`T01`–`T50`)** | `jTranslPSY001`–`jTranslPSY500` | **263 / 92 / 71 / 74** | **0.08592** | **0.9053** | **0.10576** |

- **Decoupled Outcome Proportions (`enter-mol v0.9.0` 95% Wilson CIs):** Positive Multi-Omic Support (`A+/A`: `355/500 = 71.0%`, 95% CI `[0.6687, 0.7481]`); Authentic `S1_GOLD × Tier D` Falsifications (`74/500 = 14.8%`, 95% CI `[0.1196, 0.1818]`).

- **Selective Risk–Coverage Curve (`N = 500`):** `100%` cov = `0.07800` → `90%` cov = `0.06000` → `80%` cov = `0.06000` (**`-23.08%`** error reduction) → `70%` cov = `0.06000` → `60%` cov = `0.06000`; Split-Conformal `q90 = 0.4711`.

## 4. Cumulative Live Human GEO CR2 Donor-Clustered OLS Meta-Atlas (`28` Contrasts Across `14` Open Matrices, `0` Stubs)

- **9-Contrast Human Post-Mortem Brain (`GSE53987`, `N=205`: BA46 PFC, Hippocampus, Striatum × SCZ, BD, MDD vs Ctrl) DerSimonian–Laird RE Meta-Analysis:** `beta_RE = 0.13884`, `SE = 0.04992`, `z = 2.7815`, `p = 0.005411`, `I^2 = 0.0%`.

- **27-Contrast Cumulative Human Brain & Blood GEO DerSimonian–Laird RE Meta-Analysis:** `beta_RE = 0.46956`, `SE = 0.1746`, `I^2 = 98.88%`.

| Cohort Contrast | Case `N` | Ctrl `N` | Mean `|beta|` Unadj | Mean `|beta|` PC1+2 Adj | PC1+2 Attenuation (%) | FDR Sig (Unadj → Adj / 50) |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| `GSE32915_NAWM_MS_vs_Ctrl` | 12 | 4 | 1.5632 | 0.4695 | **69.96%** | 0 → 0 |
| `GSE11882_Aged75plus_vs_Young55minus` | 59 | 80 | 0.477 | 0.1771 | **62.86%** | 28 → 4 |
| `GSE53987_Striatum_SCZ_vs_Ctrl` | 18 | 18 | 0.3691 | 0.1604 | **56.53%** | 0 → 0 |
| `GSE53987_Hippocampus_SCZ_vs_Ctrl` | 15 | 18 | 0.4972 | 0.217 | **56.35%** | 25 → 0 |
| `GSE20168_BA9_PD_vs_Ctrl` | 14 | 15 | 0.813 | 0.3579 | **55.97%** | 6 → 1 |
| `GSE122063_Cortex_AD_vs_Ctrl` | 56 | 44 | 0.6477 | 0.3565 | **44.96%** | 16 → 6 |
| `GSE68719_BA9_Cortex_RNAseq_NeuropsychPD_vs_Ctrl_RESCUED` | 29 | 44 | 0.8049 | 0.4485 | **44.28%** | 20 → 0 |
| `GSE53987_BA46_PFC_SCZ_vs_Ctrl` | 15 | 19 | 0.2455 | 0.1541 | **37.24%** | 0 → 2 |
| `GSE53987_Striatum_MDD_vs_Ctrl` | 16 | 18 | 0.1839 | 0.1173 | **36.2%** | 0 → 0 |
| `GSE164805_PBMC_SeverePostViral_vs_Ctrl` | 5 | 5 | 4.1882 | 2.8445 | **32.08%** | 46 → 0 |
| `GSE5281_LCM_AD_Entorhinal_vs_Visual` | 10 | 19 | 0.8233 | 0.5645 | **31.43%** | 27 → 1 |
| `GSE53987_Hippocampus_BD_vs_Ctrl` | 18 | 18 | 0.2472 | 0.171 | **30.85%** | 0 → 0 |
| `GSE5281_LCM_Neuron_AD_vs_Ctrl` | 87 | 74 | 0.4877 | 0.3472 | **28.81%** | 35 → 27 |
| `GSE122063_Cortex_VaD_vs_Ctrl` | 36 | 44 | 0.5265 | 0.3955 | **24.89%** | 6 → 8 |
| `GSE98793_WholeBlood_MDD_vs_Ctrl` | 128 | 64 | 0.1023 | 0.0806 | **21.26%** | 0 → 0 |
| `GSE11882_Female_vs_Male_Brain` | 82 | 91 | 0.1905 | 0.1584 | **16.85%** | 1 → 1 |
| `GSE53987_BA46_PFC_MDD_vs_Ctrl` | 17 | 19 | 0.149 | 0.1279 | **14.16%** | 0 → 0 |
| `GSE53987_BA46_PFC_BD_vs_Ctrl` | 17 | 19 | 0.1517 | 0.1409 | **7.08%** | 0 → 0 |
| `GSE53987_Hippocampus_MDD_vs_Ctrl` | 17 | 18 | 0.122 | 0.1198 | **1.75%** | 0 → 0 |
| `GSE7621_SubstantiaNigra_PD_vs_Ctrl` | 16 | 9 | 0.5141 | 0.506 | **1.57%** | 2 → 10 |
| `GSE12654_SCZ_vs_Ctrl` | 13 | 15 | 0.2962 | 0.2923 | **1.32%** | 0 → 0 |
| `GSE164805_PBMC_MildPostViral_vs_Ctrl` | 5 | 5 | 3.4377 | 3.4141 | **0.69%** | 40 → 10 |
| `GSE53987_MDD_vs_Ctrl` | 50 | 55 | 0.0645 | 0.0647 | **-0.32%** | 0 → 1 |
| `GSE53987_Striatum_BD_vs_Ctrl` | 17 | 18 | 0.1095 | 0.1129 | **-3.08%** | 0 → 0 |
| `GSE43292_Atheroma_vs_Intact` | 32 | 32 | 0.214 | 0.2212 | **-3.35%** | 0 → 7 |
| `GSE53987_BD_vs_Ctrl` | 52 | 55 | 0.053 | 0.0555 | **-4.63%** | 0 → 0 |
| `GSE53987_SCZ_vs_Ctrl` | 48 | 55 | 0.1114 | 0.1188 | **-6.66%** | 1 → 2 |
| `GSE104462_Human_RNAseq_Erastin_Ferroptosis_vs_CtrlFer1_RESCUED` | 3 | 6 | 1.6118 | 2.1665 | **-34.41%** | 48 → 12 |

## 5. Non-Circular `LINK-25` Causal–Observational Triangulation & `enter-conjectures v139.0.0` Alignment

Scoring `902` genes strictly from **upstream genetics + healthy reference expression** (`Open Targets v4` + `54`-tissue `GTEx v8` $\tau$ & CNS enrichment — zero disease-brain or `enter-conjectures` inputs) and evaluating out-of-sample against **independent 10-contrast post-mortem human psychiatric brain replication (`GSE53987` + `GSE68719`, `N=278`) or `enter-conjectures v139.0.0` multi-suite hubs**: `Precision@5 = 60.0%`, `Precision@10 = 70.0%`, `Precision@25 = 80.0%` (`LINK-19` Adamic-Adar cross-chromosome `210,652`-pair graph prediction: `P@5 = 60.0%`, `P@10 = 50.0%`, `P@25 = 44.0%`).

| Rank | Gene | Upstream `LINK-25` | Open Targets | GTEx 54-Tissue `Tau` | Indep 10-Brain Meta `|Z|` | Indep 10-Brain Dir `Z` | `EC v139` Links | `EC v139` Bridges |
| :---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| 1 | **`SCN1A`** | **0.8789** | 0.8773 | 0.8431 | 3.5550 | 2.7983 | 0 | `NONE` |
| 2 | **`GFAP`** | **0.8729** | 0.8715 | 0.7744 | 4.9001 | -1.5565 | 0 | `NONE` |
| 3 | **`SCN2A`** | **0.8728** | 0.8376 | 0.8486 | 1.6803 | 0.6620 | 0 | `NONE` |
| 4 | **`CACNA1A`** | **0.8669** | 0.8422 | 0.8147 | 2.1154 | -1.6123 | 0 | `NONE` |
| 5 | **`GABRG2`** | **0.8595** | 0.8306 | 0.8559 | 2.5480 | -0.3857 | 0 | `NONE` |
| 6 | **`GRIN1`** | **0.8589** | 0.8453 | 0.7761 | 2.4343 | -1.2200 | 0 | `NONE` |
| 7 | **`KCNJ10`** | **0.8506** | 0.8358 | 0.7636 | 3.3183 | -1.4541 | 0 | `NONE` |
| 8 | **`GJB6`** | **0.8496** | 0.8251 | 0.7833 | 2.7961 | -1.1928 | 0 | `NONE` |
| 9 | **`FA2H`** | **0.8410** | 0.8429 | 0.7391 | 2.0909 | -1.5016 | 0 | `NONE` |
| 10 | **`LGI1`** | **0.8405** | 0.8155 | 0.7677 | 2.4562 | -1.4844 | 0 | `NONE` |
| 11 | **`GABRB2`** | **0.8401** | 0.7766 | 0.8517 | 2.3206 | 2.1136 | 0 | `NONE` |
| 12 | **`PLP1`** | **0.8395** | 0.8536 | 0.6801 | 2.1295 | -0.7796 | 0 | `NONE` |
| 13 | **`GABRA1`** | **0.8364** | 0.7598 | 0.8740 | 2.1753 | 1.4169 | 0 | `NONE` |
| 14 | **`FOXG1`** | **0.8363** | 0.8123 | 0.8393 | 2.7561 | -2.1731 | 0 | `NONE` |
| 15 | **`GRIA2`** | **0.8352** | 0.8329 | 0.7084 | 3.1323 | -0.8996 | 0 | `NONE` |

## 6. 10-Table Relational SQLite FTS5 Knowledge Graph (`jTranslPSY_ALL_500_R3_KG.sqlite`)

Bundled inside `jTranslPSY_001_500_Results_R3.zip` (`679,936` bytes): `studies_500` (`500` rows), `studies_fts` (FTS5 index), `enter_genomics_all500_r3_audits` (`500` rows), `genes_916` (`916` rows with 54-tissue GTEx Tau, `GSE68719` BA9 CR2 $Z$, `10`-cohort human brain DL meta-$Z$, and `GSE104462` ferroptosis LFC), `drugs_cumulative` (`61` live drugs), `geo_cohorts_27` (`27` live human contrasts), `ec_v139_bridges_20` (`20` Bridges), `ec_v139_hypotheses_53` (`53` Hypotheses), `ec_v139_contradictions_160` (`160` KIS 2.0 preserved tensions), and `link25_triangulation_top50` (`50` hubs).

## 7. Complete Upgraded `500`-Study Results Ledger (`jTranslPSY001`–`jTranslPSY500`, `v5.3.0`)

| Study ID | Wave | Track | Rigor | Tier | Priority | Brain10 `|Z|` | Wakefield `PP.H4` | MR AR `p` | LDSC Null Class | MAGMA `q` | Title |
| :--- | :---: | :---: | :---: | :---: | ---: | ---: | ---: | ---: | :--- | ---: | :--- |
| `jTranslPSY001` | W1 | T01 | `S1` (99.7) | **A+** | 91.96 | 2.7475 | 0.973663 | 0.0 | `CONSISTENT` | 0.0 | Schizophrenia-Specific BA9 LeafCutter sQTL vs Total-mR |
| `jTranslPSY002` | W1 | T01 | `S1` (99.7) | **A+** | 92.37 | 2.5272 | 0.998711 | 0.0 | `CONSISTENT` | 0.0 | Cross-Organ Sarcalumenin (`SRL`) & `MAPT`/`BIN1` Isofo |
| `jTranslPSY003` | W1 | T01 | `S1` (99.7) | **A** | 91.24 | 2.3392 | 0.997671 | 0.0 | `CONSISTENT` | 0.0 | Small Regulatory RNA (miRNA/tsRNA/snoRNA) Co-Expressio |
| `jTranslPSY004` | W1 | T01 | `S1` (99.7) | **A+** | 92.36 | 2.5991 | 0.994292 | 0.0 | `CONSISTENT` | 0.0 | Astrocytic `miR-129-5p` and Glial Non-Coding RNA Targe |
| `jTranslPSY005` | W1 | T01 | `S1` (99.7) | **A+** | 91.96 | 2.7475 | 0.973663 | 0.0 | `CONSISTENT` | 0.0 | Exon-Variant Interplay in Endocrine-Psychiatric Comorb |
| `jTranslPSY006` | W1 | T01 | `S1` (99.7) | **A+** | 91.96 | 2.7475 | 0.973663 | 0.0 | `CONSISTENT` | 0.0 | Innate-Immune `OAS1` Splicing Isoform (`rs10774671`) A |
| `jTranslPSY007` | W1 | T01 | `S1` (99.7) | **A+** | 91.96 | 2.7475 | 0.973663 | 0.0 | `CONSISTENT` | 0.0 | Long Non-Coding RNA `LINC03112` & Psychiatric Locus-Sp |
| `jTranslPSY008` | W1 | T01 | `S1` (99.7) | **B** | 91.43 | 2.9535 | 0.978332 | 0.0 | `CEILING_UNRES` | 0.0 | TDP-43 Cryptic Exon Signatures (`STMN2`, `UNC13A`) in  |
| `jTranslPSY009` | W1 | T01 | `S1` (99.7) | **A+** | 93.51 | 2.6396 | 0.997333 | 0.0 | `CEILING_UNRES` | 0.0 | RNA Editing (ADAR1/ADAR2 A-to-I) Divergence Across Glu |
| `jTranslPSY010` | W1 | T01 | `S1` (99.7) | **A+** | 91.96 | 2.7475 | 0.973663 | 0.0 | `CONSISTENT` | 0.0 | Pan-Psychiatric Splicing-vs-Expression Epistemic Bench |
| `jTranslPSY011` | W1 | T02 | `S1` (99.14) | **A** | 91.79 | 4.0297 | 0.967141 | 0.0 | `CONSISTENT` | 0.0 | Local Genetic Correlation & Colocalization Between Ins |
| `jTranslPSY012` | W1 | T02 | `S1` (98.37) | **D** | 89.21 | 3.1116 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.002041 | MitoCarta 3.0 Complex I (`NDUFS1`) & Complex V (`ATP5F |
| `jTranslPSY013` | W1 | T02 | `S1` (99.14) | **A** | 91.79 | 4.0297 | 0.967141 | 0.0 | `CONSISTENT` | 0.0 | `NAMPT` NAD+ Salvage Contradiction (`HYP-EC-0038`) Dis |
| `jTranslPSY014` | W1 | T02 | `S1` (99.7) | **A** | 89.72 | 3.0401 | 0.974666 | 0.0 | `CONSISTENT` | 0.0 | `SIRT5` Mitochondrial Desuccinylation × `EIF5A` Hypusi |
| `jTranslPSY015` | W1 | T02 | `S1` (99.14) | **A** | 91.79 | 4.0297 | 0.967141 | 0.0 | `CONSISTENT` | 0.0 | Extracellular Vesicle Lipidomic-Proteomic Bioenergetic |
| `jTranslPSY016` | W1 | T02 | `S1` (99.14) | **A** | 91.42 | 2.7716 | 0.999721 | 0.0 | `CONSISTENT` | 0.0 | 7q22.3 `CCDC71L`/`PRKAR2B` Vascular-Metabolic Longevit |
| `jTranslPSY017` | W1 | T02 | `S1` (99.14) | **A+** | 92.32 | 3.2859 | 0.998386 | 0.0 | `CONSISTENT` | 0.0 | Ferroptosis & Cystine-Glutamate Antiporter (`SLC7A11`) |
| `jTranslPSY018` | W1 | T02 | `S1` (99.14) | **A** | 91.79 | 4.0297 | 0.967141 | 0.0 | `CONSISTENT` | 0.0 | Mitochondrial DNA Copy-Number & Nuclear-Encoded OXPHOS |
| `jTranslPSY019` | W1 | T02 | `S1` (99.14) | **A+** | 91.82 | 2.9244 | 0.998629 | 0.0 | `CONSISTENT` | 0.0 | Hypoxia-Induced Bioenergetic Remodeling (`LIMD1`/HIF-1 |
| `jTranslPSY020` | W1 | T02 | `S1` (99.14) | **A** | 91.79 | 4.0297 | 0.967141 | 0.0 | `CONSISTENT` | 0.0 | Immunometabolic Affective Biotype Replication Across P |
| `jTranslPSY021` | W1 | T03 | `S1` (99.7) | **A+** | 92.89 | 2.5038 | 0.991804 | 0.0 | `CEILING_UNRES` | 0.0 | Complement `C4A` & `C1q` Synaptic Pruning Context-Depe |
| `jTranslPSY022` | W1 | T03 | `S1` (99.7) | **A+** | 92.89 | 2.5038 | 0.991804 | 0.0 | `CEILING_UNRES` | 0.0 | `NFKB1` Compartment Attenuation Audit (`TENS-0017`) in |
| `jTranslPSY023` | W1 | T03 | `S1` (99.7) | **A+** | 92.22 | 2.7548 | 0.997722 | 0.0 | `CONSISTENT` | 0.0 | `CD40` Microglial-Vascular Axis (`HYP-EC-0029`, `HYP-E |
| `jTranslPSY024` | W1 | T03 | `S1` (99.7) | **A+** | 92.89 | 2.5038 | 0.991804 | 0.0 | `CEILING_UNRES` | 0.0 | Antidepressant Modulation of Neuroimmune Cytokine Netw |
| `jTranslPSY025` | W1 | T03 | `S1` (99.7) | **A+** | 92.89 | 2.5038 | 0.991804 | 0.0 | `CEILING_UNRES` | 0.0 | NeuroHIV Microglial Activation & Host Viral Restrictio |
| `jTranslPSY026` | W1 | T03 | `S1` (99.7) | **A+** | 92.89 | 2.5038 | 0.991804 | 0.0 | `CEILING_UNRES` | 0.0 | Post-COVID-19 Syndrome Neuroinflammation vs Major Depr |
| `jTranslPSY027` | W1 | T03 | `S1` (99.9) | **A+** | 92.89 | 2.5038 | 0.991804 | 0.0 | `CEILING_UNRES` | 0.0 | Kynurenine Pathway & Kynurenic Acid Multi-Omics in Lit |
| `jTranslPSY028` | W1 | T03 | `S1` (99.7) | **B** | 92.73 | 2.7202 | 0.993137 | 0.0 | `CEILING_UNRES` | 0.0 | Immune Checkpoints (`PDCD1`, `LAG3`, `CD28`, `IL7R`, ` |
| `jTranslPSY029` | W1 | T03 | `S1` (99.7) | **B** | 91.73 | 2.6437 | 0.993375 | 0.0 | `CEILING_UNRES` | 0.0 | Atopic Dermatitis / Type-2 Immunity (`IL4R`, `IL1RL1`, |
| `jTranslPSY030` | W1 | T03 | `S1` (99.7) | **A+** | 92.84 | 2.2583 | 0.988368 | 0.0 | `CEILING_UNRES` | 0.0 | Sleep Deprivation–Induced Microglial Synaptic Pruning  |
| `jTranslPSY031` | W1 | T04 | `S1` (99.7) | **A+** | 93.44 | 2.3338 | 0.997719 | 0.0 | `CONSISTENT` | 0.0 | Shared Calcium Signaling Genetics (`STIM1`, `ORAI1`, ` |
| `jTranslPSY032` | W1 | T04 | `S1` (99.7) | **B** | 91.66 | 3.2485 | 0.993269 | 0.0 | `CEILING_UNRES` | 0.0 | Cheung Glutamatergic Regimen (CGR) Core Targets (`SLC1 |
| `jTranslPSY033` | W1 | T04 | `S1` (99.7) | **A+** | 92.59 | 2.3338 | 0.997675 | 0.0 | `CONSISTENT` | 0.0 | Habenular `GPR139` & Glutamatergic-Aversion Circuitry  |
| `jTranslPSY034` | W1 | T04 | `S1` (99.7) | **A+** | 94.29 | 2.6232 | 0.997781 | 0.0 | `CEILING_UNRES` | 0.0 | Astrocytic Glutamate-GABA Shuttle (`SLC1A2`, `SLC1A3`, |
| `jTranslPSY035` | W1 | T04 | `S1` (99.9) | **A+** | 93.8 | 2.2966 | 0.997005 | 0.0 | `CONSISTENT` | 0.0 | Ketamine / Esketamine Rapid Synaptogenesis vs Epigenet |
| `jTranslPSY036` | W1 | T04 | `S1` (99.7) | **A+** | 93.7 | 2.5883 | 0.996774 | 0.0 | `CEILING_UNRES` | 0.0 | Neuronal `HTRA2` Mitochondrial-Synaptic Protease and E |
| `jTranslPSY037` | W1 | T04 | `S1` (99.7) | **A+** | 93.8 | 2.2966 | 0.997005 | 0.0 | `CONSISTENT` | 0.0 | Circulating Monocyte `GABA_A` Receptor Subunits vs Bra |
| `jTranslPSY038` | W1 | T04 | `S1` (99.7) | **A+** | 93.8 | 2.2966 | 0.997005 | 0.0 | `CONSISTENT` | 0.0 | Perineuronal Net (PNN) Extracellular Matrix & Parvalbu |
| `jTranslPSY039` | W1 | T04 | `S1` (99.7) | **A+** | 92.28 | 2.9266 | 0.935099 | 0.0 | `CEILING_UNRES` | 0.0 | Co-Implicated `ATP2A2` & `NAMPT` (`CONN-00466`, `LINK- |
| `jTranslPSY040` | W1 | T04 | `S1` (99.9) | **A+** | 93.8 | 2.2966 | 0.997005 | 0.0 | `CONSISTENT` | 0.0 | CDP-Choline, NAC, Memantine & Riluzole Multi-Omic Repu |
| `jTranslPSY041` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | Sex-Stratified Striatal & Cortical Gene Expression and |
| `jTranslPSY042` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | Druggable Proteome Triangulation of `MKRN1` and Ubiqui |
| `jTranslPSY043` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | `ESR1` & `ESR2` Convergence (`BRIDGE-011`, `HYP-EC-003 |
| `jTranslPSY044` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | Bisphenol A & Endocrine-Disrupting Chemical Network To |
| `jTranslPSY045` | W1 | T05 | `S1` (99.7) | **A+** | 91.86 | 2.8771 | 0.994168 | 0.0 | `CONSISTENT` | 0.0 | Neurosteroid Withdrawal (`ALLOPREGNANOLONE` / `GABRD`  |
| `jTranslPSY046` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | Sex-Dependent Mitochondrial OXPHOS & `GPER1` Membrane  |
| `jTranslPSY047` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | Chromosome X-Wide Association & XCI-Aware Dosage Compe |
| `jTranslPSY048` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | Sex-Specific Epigenetic & Methylation Divergence in Tr |
| `jTranslPSY049` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | PCOS, Hyperandrogenism, and Female Mood/Anxiety Comorb |
| `jTranslPSY050` | W1 | T05 | `S1` (99.7) | **B** | 90.61 | 2.7689 | 0.998042 | 0.0 | `CEILING_UNRES` | 0.0 | Sex-Stratified Antipsychotic & Antidepressant Adverse  |
| `jTranslPSY051` | W1 | T06 | `S1` (99.7) | **A+** | 92.64 | 2.6199 | 0.997188 | 0.0 | `CONSISTENT` | 0.0 | Nuclear Pore (`NUP153`, `NUP93`) & Nuclear Lamina (`LM |
| `jTranslPSY052` | W1 | T06 | `S1` (99.7) | **A+** | 93.31 | 2.4388 | 0.997997 | 0.0 | `CEILING_UNRES` | 0.0 | Post-Mitotic `BRCA1`/`BARD1` DNA Double-Strand Break R |
| `jTranslPSY053` | W1 | T06 | `S1` (99.7) | **A+** | 92.2 | 2.4531 | 0.996968 | 0.0 | `CONSISTENT` | 0.0 | `SenMayo_125` Cellular Senescence & `SLC7A11`/`CD40` ( |
| `jTranslPSY054` | W1 | T06 | `S1` (99.9) | **A+** | 92.17 | 2.5431 | 0.996848 | 0.0 | `CEILING_UNRES` | 0.0 | `HDAC1` Chromatin Remodeling Orthogonal-Axis Tension ( |
| `jTranslPSY055` | W1 | T06 | `S1` (99.7) | **A+** | 92.05 | 2.8177 | 0.992547 | 0.0 | `CONSISTENT` | 0.0 | Telomere Position Effect Over Long Distances (`TPE_OLD |
| `jTranslPSY056` | W1 | T06 | `S1` (99.7) | **A+** | 93.01 | 2.4988 | 0.996587 | 0.0 | `CONSISTENT` | 0.0 | Serotonin Transporter (`SLC6A4`) & Cortical DNA Methyl |
| `jTranslPSY057` | W1 | T06 | `S1` (99.7) | **A** | 91.4 | 4.4646 | 0.970165 | 0.0 | `CONSISTENT` | 0.0 | `NAMPT`, `ATP2A2`, and `ODC1` Coupling to `DNA_REPAIR` |
| `jTranslPSY058` | W1 | T06 | `S1` (99.7) | **A+** | 92.73 | 2.5566 | 0.996552 | 0.0 | `CEILING_UNRES` | 0.0 | `LMNA` × `QUIESCENCE` (`HYP-EC-0047`, `TENS-0027`) in  |
| `jTranslPSY059` | W1 | T06 | `S1` (99.7) | **A+** | 92.73 | 2.5566 | 0.996552 | 0.0 | `CEILING_UNRES` | 0.0 | `L1HS_TE` Retrotransposon & LAD Derepression (`108IvE` |
| `jTranslPSY060` | W1 | T06 | `S1` (99.7) | **A+** | 92.73 | 2.5566 | 0.996552 | 0.0 | `CEILING_UNRES` | 0.0 | Cross-Species Comparative Longevity (`AnAge`) × Psychi |
| `jTranslPSY061` | W1 | T07 | `S1` (99.7) | **D** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Programme-Wide Cell-Type Composition Confounding Audit |
| `jTranslPSY062` | W1 | T07 | `S1` (99.7) | **D** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Pseudoreplication vs Donor-Level Pseudobulk Re-Audit o |
| `jTranslPSY063` | W1 | T07 | `S1` (99.7) | **B** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Spatial Cortical Layer Mapping (Visium/MERFISH) of MDD |
| `jTranslPSY064` | W1 | T07 | `S1` (99.7) | **B** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Excitatory Neuron vs Microglia Pleiotropic Regulon Dis |
| `jTranslPSY065` | W1 | T07 | `S1` (99.7) | **B** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Oligodendrocyte & Myelination Lineage Vulnerability Ac |
| `jTranslPSY066` | W1 | T07 | `S1` (99.7) | **B** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Blood-to-Brain Single-Cell eQTL Concordance Atlas (`On |
| `jTranslPSY067` | W1 | T07 | `S1` (99.7) | **B** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Developmental Trajectory Mapping (`BrainSpan` Prenatal |
| `jTranslPSY068` | W1 | T07 | `S1` (99.7) | **B** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Choroid Plexus, Glymphatic & Brain-Endothelial Barrier |
| `jTranslPSY069` | W1 | T07 | `S1` (99.7) | **B** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Surgical-vs-Autopsy & Hardy Scale (`DTHHRDY`) Confound |
| `jTranslPSY070` | W1 | T07 | `S1` (99.7) | **B** | 90.15 | 2.6054 | 0.965539 | 0.0 | `CEILING_UNRES` | 0.0 | Cross-Cohort Suicide vs Non-Suicide MDD dlPFC Single-N |
| `jTranslPSY071` | W1 | T08 | `S1` (99.7) | **D** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | Prior-Sensitivity, Fieller CI & SuSiE-RSS Kriging Fire |
| `jTranslPSY072` | W1 | T08 | `S1` (99.7) | **A+** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | Shared Genetic Architecture Between Schizophrenia and  |
| `jTranslPSY073` | W1 | T08 | `S1` (99.7) | **A+** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | Posttraumatic Stress Disorder and Cardiovascular Disea |
| `jTranslPSY074` | W1 | T08 | `S1` (99.7) | **A+** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | Comorbid Anxiety and Depression: Symptom-Level Multi-T |
| `jTranslPSY075` | W1 | T08 | `S1` (99.7) | **A+** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | Trans-Ancestry (EUR/EAS/AFR) Fine-Mapping Portability  |
| `jTranslPSY076` | W1 | T08 | `S1` (99.7) | **D** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | Birth Weight, Early Neurodevelopment, and Adult Cortic |
| `jTranslPSY077` | W1 | T08 | `S1` (99.7) | **A+** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | 3p21.31 Dense Multi-Gene Locus (`LIMD1`, `GNL3`, `PBRM |
| `jTranslPSY078` | W1 | T08 | `S1` (99.7) | **A+** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | Pan-Psychiatric GWAS × Longevity/Healthspan (`mvAge`,  |
| `jTranslPSY079` | W1 | T08 | `S1` (99.7) | **A+** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | Inflammation, Affect, and Cognition (`PMID:40348744`)  |
| `jTranslPSY080` | W1 | T08 | `S1` (99.7) | **A+** | 92.57 | 2.3879 | 0.996896 | 0.0 | `CONSISTENT` | 0.0 | OCD, Tourette/Tic Disorders, and ADHD Cross-Disorder F |
| `jTranslPSY081` | W1 | T09 | `S1` (99.9) | **A+** | 93.94 | 3.2945 | 0.997076 | 0.0 | `CEILING_UNRES` | 0.0 | Psilocybin & Classic Psychedelic 5-HT2A Layer V mPFC N |
| `jTranslPSY082` | W1 | T09 | `S1` (99.9) | **A+** | 93.94 | 3.2945 | 0.997076 | 0.0 | `CEILING_UNRES` | 0.0 | Antipsychotic Ki-DDD-TWAS Metabolic & Cardiac Risk Atl |
| `jTranslPSY083` | W1 | T09 | `S1` (99.7) | **A+** | 93.94 | 3.2945 | 0.997076 | 0.0 | `CEILING_UNRES` | 0.0 | Multi-Omic Drug Repurposing for Opioid & Substance Use |
| `jTranslPSY084` | W1 | T09 | `S1` (99.9) | **A+** | 93.94 | 3.2945 | 0.997076 | 0.0 | `CEILING_UNRES` | 0.0 | GLP-1 Receptor Agonists (Semaglutide, Tirzepatide, Lir |
| `jTranslPSY085` | W1 | T09 | `S1` (99.9) | **A+** | 93.94 | 3.2945 | 0.997076 | 0.0 | `CEILING_UNRES` | 0.0 | Botanical & Nutraceutical Neuropsychiatric Compounds ( |
| `jTranslPSY086` | W1 | T09 | `S1` (99.7) | **A+** | 93.94 | 3.2945 | 0.997076 | 0.0 | `CEILING_UNRES` | 0.0 | Heart Rate Variability (HRV), Autonomic Dysfunction &  |
| `jTranslPSY087` | W1 | T09 | `S1` (99.7) | **A+** | 93.94 | 3.2945 | 0.997076 | 0.0 | `CEILING_UNRES` | 0.0 | ClinicalTrials.gov v2 Phase II/III Attrition Forensics |
| `jTranslPSY088` | W1 | T09 | `S1` (99.7) | **A+** | 94.09 | 3.0086 | 0.996088 | 0.0 | `CEILING_UNRES` | 0.0 | Antidepressant-Induced Gut Microbiota Perturbation Pat |
| `jTranslPSY089` | W1 | T09 | `S1` (99.9) | **A+** | 93.94 | 3.2945 | 0.997076 | 0.0 | `CEILING_UNRES` | 0.0 | `Rapamycin` / mTOR & `Metformin` / AMPK Geroprotector  |
| `jTranslPSY090` | W1 | T09 | `S1` (99.7) | **A+** | 93.27 | 3.0204 | 0.997958 | 0.0 | `CEILING_UNRES` | 0.0 | `GPCR` Druggable Psychiatric Targetome (`DRD2`, `HTR2A |
| `jTranslPSY091` | W1 | T10 | `S1` (99.7) | **A** | 88.61 | 2.7883 | 0.990126 | 0.0 | `CONSISTENT` | 0.0 | `C9orf72` Orthogonal-Axis Tension (`HYP-EC-0027`, `BRI |
| `jTranslPSY092` | W1 | T10 | `S1` (99.7) | **A** | 89.95 | 2.5998 | 0.996218 | 0.0 | `CONSISTENT` | 0.0 | ER Protein Quality Control (`FOXRED2`, `TXNDC16`) × `N |
| `jTranslPSY093` | W1 | T10 | `S1` (99.7) | **A** | 90.53 | 2.9395 | 0.997517 | 0.0 | `CONSISTENT` | 0.0 | `SLC7A11` × `ODC1` Polyamine-Ferroptosis Unexplored Br |
| `jTranslPSY094` | W1 | T10 | `S1` (99.7) | **A** | 89.61 | 2.8386 | 0.995967 | 0.0 | `CONSISTENT` | 0.0 | Astrocytic `APOE` Protective Isoforms & Brain-Plasma M |
| `jTranslPSY095` | W1 | T10 | `S1` (99.7) | **A** | 88.89 | 2.889 | 0.99076 | 0.0 | `CONSISTENT` | 0.0 | Parkinson's Disease Psychosis, Depression & `SARM1` Ax |
| `jTranslPSY096` | W1 | T10 | `S1` (99.7) | **A** | 88.76 | 2.1513 | 0.997742 | 2e-06 | `CONSISTENT` | 7e-06 | Gut Microbiota–Brain Cellular Compartment Crosstalk (` |
| `jTranslPSY097` | W1 | T10 | `S1` (99.7) | **A** | 88.35 | 2.6602 | 0.991095 | 0.0 | `CONSISTENT` | 0.0 | Suprachiasmatic Nucleus (SCN) & Core Circadian Clock ( |
| `jTranslPSY098` | W1 | T10 | `S1` (99.7) | **A** | 88.06 | 2.9086 | 0.984575 | 0.0 | `CONSISTENT` | 0.0 | Autophagy & Lysosomal Flux (`NBR1`, `MAP1LC3B`, `BECN1 |
| `jTranslPSY099` | W1 | T10 | `S1` (99.7) | **A** | 88.61 | 2.7883 | 0.990126 | 0.0 | `CONSISTENT` | 0.0 | Chronic Fatigue, Avolition & Anhedonia (`104A–D`) Shar |
| `jTranslPSY100` | W1 | T10 | `S1` (99.7) | **A+** | 94.52 | 3.0839 | 0.996287 | 0.0 | `CEILING_UNRES` | 0.0 | Master Synthesis & Live `enter-connections v2.1` Knowl |
| `jTranslPSY101` | W2 | T11 | `S1` (99.7) | **B** | 90.81 | 2.7773 | 0.989993 | 0.0 | `CEILING_UNRES` | 0.0 | Multi-Ancestry SuSiE-RSS Fine-Mapping of `3p21.31` Acr |
| `jTranslPSY102` | W2 | T11 | `S1` (99.7) | **A+** | 93.12 | 2.4384 | 0.99416 | 0.0 | `CONSISTENT` | 0.0 | Isoform vs. Total-mRNA Adjudication of the `7` `ISOFOR |
| `jTranslPSY103` | W2 | T11 | `S1` (99.7) | **A** | 90.17 | 2.8553 | 0.998934 | 1e-06 | `CONSISTENT` | 2e-06 | `7q22.3` (`PRKAR2B`, `CCDC71L`, `PIK3CG`) Vascular-vs- |
| `jTranslPSY104` | W2 | T11 | `S1` (99.7) | **A+** | 92.01 | 3.0723 | 0.993292 | 0.0 | `CONSISTENT` | 0.0 | TDP-43 Cryptic Exon & Poison-Exon Vulnerability Map Ac |
| `jTranslPSY105` | W2 | T11 | `S1` (99.7) | **A+** | 91.93 | 2.3856 | 0.997476 | 0.0 | `CONSISTENT` | 0.0 | Cell-Type-Resolved cis-eQTL Fine-Mapping (`Bryois 2022 |
| `jTranslPSY106` | W2 | T11 | `S1` (99.7) | **D** | 93.3 | 2.5111 | 0.998787 | 0.0 | `CONSISTENT` | 0.0 | `17q21.31` Inversion Haplotype (`MAPT` H1/H2) Pleiotro |
| `jTranslPSY107` | W2 | T11 | `S1` (99.7) | **B** | 89.72 | 2.9376 | 0.992086 | 0.0 | `CEILING_UNRES` | 0.0 | `OAS1`/`OAS2`/`OAS3` Neanderthal-Introgressed Splicing |
| `jTranslPSY108` | W2 | T11 | `S1` (99.7) | **A+** | 94.37 | 2.5466 | 0.998802 | 0.0 | `CONSISTENT` | 0.0 | 3'-UTR Alternative Polyadenylation (aQTL) vs. Coding C |
| `jTranslPSY109` | W2 | T11 | `S1` (99.7) | **A+** | 92.22 | 2.5096 | 0.996363 | 0.0 | `CEILING_UNRES` | 0.0 | Rare-Variant Burden (`gnomAD v4.1` + `ClinVar`) × Comm |
| `jTranslPSY110` | W2 | T11 | `S1` (99.7) | **A+** | 91.93 | 2.3856 | 0.997476 | 0.0 | `CONSISTENT` | 0.0 | Cross-Ancestry Polygenic Risk Score (PRS) Portability  |
| `jTranslPSY111` | W2 | T12 | `S1` (99.7) | **A** | 89.08 | 2.9885 | 0.964153 | 0.0 | `CONSISTENT` | 0.0 | `MitoCarta 3.0` Complex I–V Subunit Stoichiometry & Ag |
| `jTranslPSY112` | W2 | T12 | `S1` (99.3) | **A** | 91.27 | 3.0891 | 0.999117 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.004309 | Live Multi-Omic Verification of `HYP-EC-0041` (`SLC7A1 |
| `jTranslPSY113` | W2 | T12 | `S1` (99.7) | **A** | 89.72 | 3.0401 | 0.974666 | 0.0 | `CONSISTENT` | 0.0 | `HYP-EC-0042` (`SIRT5 <-> EIF5A`) Hypusination–Desucci |
| `jTranslPSY114` | W2 | T12 | `S1` (99.7) | **A** | 90.58 | 2.8711 | 0.993125 | 0.0 | `CONSISTENT` | 0.0 | `HYP-EC-0043` (`NDUFS1 <-> FOXRED2`) ER-to-Mitochondri |
| `jTranslPSY115` | W2 | T12 | `S1` (99.7) | **A** | 89.08 | 2.9885 | 0.964153 | 0.0 | `CONSISTENT` | 0.0 | `gnomAD v4.1` mtDNA Heteroplasmy & Nuclear-Encoded OXP |
| `jTranslPSY116` | W2 | T12 | `S1` (99.3) | **A+** | 93.84 | 2.599 | 0.999163 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.007527 | `HYP-EC-0048` (`CD40 <-> NDUFS1`) Microglial Immunomet |
| `jTranslPSY117` | W2 | T12 | `S1` (99.3) | **D** | 88.07 | 4.3137 | 0.999034 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.0 | NAD+ Salvage (`NAMPT`, `NMNAT1/2/3`) × Mitochondrial U |
| `jTranslPSY118` | W2 | T12 | `S1` (98.6) | **D** | 91.44 | 2.9117 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.003891 | Mitophagy (`PINK1`, `PRKN`, `BNIP3L`, `FUNDC1`) Transc |
| `jTranslPSY119` | W2 | T12 | `S1` (99.3) | **A** | 91.53 | 2.8117 | 0.999509 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.007058 | Mitochondrial Ribosome (`MRPL`/`MRPS`) & Integrated St |
| `jTranslPSY120` | W2 | T12 | `S1` (99.7) | **A** | 89.08 | 2.9885 | 0.964153 | 0.0 | `CONSISTENT` | 0.0 | Pan-Disease Mitochondrial-Metabolic Drug Repurposing S |
| `jTranslPSY121` | W2 | T13 | `S1` (99.7) | **D** | 92.64 | 2.6199 | 0.997188 | 0.0 | `CONSISTENT` | 0.0 | Resolving `jTranslPSY051` (`NUP153`/`NUP93`/`LMNA` Tie |
| `jTranslPSY122` | W2 | T13 | `S1` (99.7) | **A+** | 92.73 | 3.0735 | 0.996939 | 0.0 | `CEILING_UNRES` | 0.0 | Post-Mitotic `BRCA1`/`BARD1` DNA Double-Strand Break R |
| `jTranslPSY123` | W2 | T13 | `S1` (99.7) | **A+** | 92.99 | 3.1764 | 0.996531 | 0.0 | `CONSISTENT` | 0.0 | `HYP-EC-0047` (`LMNA <-> QUIESCENCE`) Adult Neural Ste |
| `jTranslPSY124` | W2 | T13 | `S1` (99.3) | **D** | 87.55 | 3.6089 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.000345 | `TPE_OLD` (`ISG15` / Subtelomeric 1p36.33) Telomere-Le |
| `jTranslPSY125` | W2 | T13 | `S1` (99.7) | **A+** | 91.89 | 3.4137 | 0.952647 | 0.0 | `CEILING_UNRES` | 0.0 | `HYP-EC-0049` (`NAMPT <-> DNA_REPAIR`) & `HYP-EC-0052` |
| `jTranslPSY126` | W2 | T13 | `S1` (99.3) | **D** | 87.49 | 2.2359 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.025983 | `HYP-EC-0034` (`HDAC1` Chromatin Remodeling Orthogonal |
| `jTranslPSY127` | W2 | T13 | `S1` (99.7) | **B** | 90.67 | 2.479 | 0.989125 | 0.0 | `CEILING_UNRES` | 0.0 | Lamina-Associated Domain (LAD) & `L1HS_TE` Retrotransp |
| `jTranslPSY128` | W2 | T13 | `S1` (99.3) | **D** | 92.02 | 3.0461 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.002525 | `LMNA` Progerin-Site & Missense Variant Structural-Con |
| `jTranslPSY129` | W2 | T13 | `S1` (99.3) | **D** | 91.24 | 2.0142 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.044612 | Epigenetic Clock Confounding Firewall: Smoking, Cell C |
| `jTranslPSY130` | W2 | T13 | `S1` (99.7) | **A** | 91.16 | 3.0489 | 0.998238 | 0.0 | `CONSISTENT` | 0.0 | Nuclear Pore Transportome (`NUP*`, `XPO1`, `KPNB1`, `R |
| `jTranslPSY131` | W2 | T14 | `S1` (99.7) | **A+** | 92.77 | 2.951 | 0.996585 | 0.0 | `CEILING_UNRES` | 0.0 | Programme-Wide `146`-Tension Composition Confounding B |
| `jTranslPSY132` | W2 | T14 | `S1` (99.7) | **D** | 92.22 | 2.6164 | 0.992513 | 0.0 | `CEILING_UNRES` | 0.0 | Pseudoreplication Inflation Audit: Cell-Level Wilcoxon |
| `jTranslPSY133` | W2 | T14 | `S1` (99.3) | **D** | 89.16 | 1.7652 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.078315 | Hardy Scale (`DTHHRDY`) & Post-Mortem Interval (PMI) A |
| `jTranslPSY134` | W2 | T14 | `S1` (99.7) | **B** | 92.22 | 2.6164 | 0.992513 | 0.0 | `CEILING_UNRES` | 0.0 | Cortical Layer-Specific (`L1`–`L6` & White Matter) Spa |
| `jTranslPSY135` | W2 | T14 | `S1` (99.3) | **A+** | 93.35 | 2.0762 | 0.998663 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.032278 | Excitatory Neuron vs. Microglia Pleiotropic Regulon Di |
| `jTranslPSY136` | W2 | T14 | `S1` (99.7) | **B** | 91.59 | 2.4961 | 0.990716 | 0.0 | `CEILING_UNRES` | 0.0 | Oligodendrocyte & Myelination Lineage Vulnerability At |
| `jTranslPSY137` | W2 | T14 | `S1` (99.7) | **B** | 92.22 | 2.6164 | 0.992513 | 0.0 | `CEILING_UNRES` | 0.0 | Prenatal-to-Adult Human Brain Developmental Trajectory |
| `jTranslPSY138` | W2 | T14 | `S1` (99.3) | **A** | 90.92 | 2.4523 | 0.999735 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.012447 | Blood–Brain Barrier, Endothelial & Choroid Plexus Tran |
| `jTranslPSY139` | W2 | T14 | `S1` (99.7) | **B** | 92.22 | 2.6164 | 0.992513 | 0.0 | `CEILING_UNRES` | 0.0 | Entorhinal vs. Prefrontal Cortex Selective Vulnerabili |
| `jTranslPSY140` | W2 | T14 | `S1` (99.3) | **A** | 91.19 | 2.6056 | 0.998233 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.01734 | Cross-Cohort Suicide vs. Non-Suicide MDD dlPFC Single- |
| `jTranslPSY141` | W2 | T15 | `S1` (99.3) | **D** | 88.75 | 1.9953 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.046569 | `HYP-EC-0026` (`C4A` `CONTEXT_DEPENDENCE`) Complement  |
| `jTranslPSY142` | W2 | T15 | `S1` (99.7) | **A+** | 92.82 | 2.3975 | 0.989433 | 0.0 | `CONSISTENT` | 0.0 | `HYP-EC-0046` (`SLC7A11 <-> CD40`, Top Adamic-Adar `6. |
| `jTranslPSY143` | W2 | T15 | `S1` (99.7) | **D** | 90.27 | 2.9103 | 0.962427 | 0.0 | `CONSISTENT` | 0.0 | Resolving `jTranslPSY028` (`PDCD1`/`LAG3`/`IL7R` Tier- |
| `jTranslPSY144` | W2 | T15 | `S1` (99.7) | **B** | 90.61 | 2.8965 | 0.992602 | 0.0 | `CEILING_UNRES` | 0.0 | `OAS`–RNase L–`RTCB` RNA Repair & Interferon-Stimulate |
| `jTranslPSY145` | W2 | T15 | `S1` (99.7) | **B** | 90.85 | 2.6834 | 0.998935 | 0.0 | `CEILING_UNRES` | 0.0 | Cancer–HIV–Viral Restriction Molecular Compensation (` |
| `jTranslPSY146` | W2 | T15 | `S1` (99.3) | **D** | 91.14 | 2.9026 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.003997 | Immunometabolic Biotype Stability & Falsification Audi |
| `jTranslPSY147` | W2 | T15 | `S1` (99.3) | **A** | 88.6 | 1.9647 | 0.998066 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.103287 | `TENS-0017` (`NFKB1`) & `HYP-EC-0039` (`NFKB1 <-> FOXR |
| `jTranslPSY148` | W2 | T15 | `S1` (99.7) | **A+** | 94.35 | 3.4068 | 0.998383 | 0.0 | `CEILING_UNRES` | 0.0 | Microglial Homeostatic-to-DAM Transition (`TREM2`, `TY |
| `jTranslPSY149` | W2 | T15 | `S1` (99.7) | **A+** | 92.76 | 2.155 | 0.994781 | 0.0 | `CEILING_UNRES` | 0.0 | Whole-Blood vs. Brain Trans-eQTL Hub Architecture (`eQ |
| `jTranslPSY150` | W2 | T15 | `S1` (99.3) | **A+** | 92.69 | 2.7712 | 0.998954 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.011181 | Checkpoint Inhibitor Neuro-Immune Toxicity (`OpenFDA F |
| `jTranslPSY151` | W2 | T16 | `S1` (99.7) | **A+** | 93.46 | 2.6098 | 0.998697 | 0.0 | `CONSISTENT` | 0.0 | `BRIDGE-017`/`018` (`STIM1`) & `HYP-EC-0050` (`ATP2A2  |
| `jTranslPSY152` | W2 | T16 | `S1` (99.3) | **D** | 79.47 | 1.1813 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.237482 | `HYP-EC-0027` & `BRIDGE-019` (`C9orf72` `ORTHOGONAL_AX |
| `jTranslPSY153` | W2 | T16 | `S1` (99.3) | **D** | 85.0 | 2.7037 | 0.998576 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.004878 | `BRIDGE-006` (`FOXRED2`/`TXNDC16` & 6-BrTrp ER Protein |
| `jTranslPSY154` | W2 | T16 | `S1` (99.3) | **A+** | 95.76 | 2.7071 | 0.99943 | bot_MISS[MR_LT3] | `CEILING_UNRES` | 0.001595 | NMDA/AMPA/Kainate Receptor Subunit (`GRIN2A`, `GRIN2B` |
| `jTranslPSY155` | W2 | T16 | `S1` (99.3) | **D** | 90.06 | 1.7466 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.08136 | GABAergic Interneuron Subtype (`PVALB`, `SST`, `VIP`,  |
| `jTranslPSY156` | W2 | T16 | `S1` (99.3) | **A** | 89.46 | 3.4498 | 0.999305 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.001122 | `SARM1` Axonal Wallerian Degeneration & NAD+ Depletion |
| `jTranslPSY157` | W2 | T16 | `S1` (99.9) | **A+** | 93.47 | 2.8592 | 0.993073 | 0.0 | `CONSISTENT` | 0.0 | Psychedelic & Rapid-Acting Antidepressant Neuroplastic |
| `jTranslPSY158` | W2 | T16 | `S1` (99.3) | **D** | 90.44 | 1.506 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.132327 | Voltage-Gated Calcium Channel (`CACNA1C`, `CACNA1D`, ` |
| `jTranslPSY159` | W2 | T16 | `S1` (99.3) | **A** | 88.03 | 3.4528 | 0.999089 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.000633 | Unfolded Protein Response (`EIF2AK3`/PERK, `ERN1`/IRE1 |
| `jTranslPSY160` | W2 | T16 | `S1` (99.3) | **D** | 92.1 | 3.03 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.002659 | Synaptic Vesicle Proteostasis (`SNCA`, `SYN1/2`, `VAMP |
| `jTranslPSY161` | W2 | T17 | `S1` (99.7) | **A+** | 91.96 | 2.9132 | 0.99581 | 0.0 | `CEILING_UNRES` | 0.0 | X-Chromosome Inactivation (`XCI`) Escapee (`KDM6A`, `K |
| `jTranslPSY162` | W2 | T17 | `S1` (99.3) | **A+** | 93.85 | 2.9382 | 0.999184 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.006747 | `HYP-EC-0031` (`ESR1`) & `BRIDGE-011` (`ESR2`) Estroge |
| `jTranslPSY163` | W2 | T17 | `S1` (99.3) | **D** | 93.33 | 3.6796 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.000265 | `HYP-EC-0032` (`GLP1R` `CONTEXT_DEPENDENCE`) Pancreati |
| `jTranslPSY164` | W2 | T17 | `S1` (99.7) | **A+** | 93.31 | 3.2031 | 0.996874 | 0.0 | `CONSISTENT` | 0.0 | Sex-Stratified Bioenergetic (`MitoCarta 3.0`) × Estrog |
| `jTranslPSY165` | W2 | T17 | `S1` (99.3) | **D** | 89.9 | 2.5707 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.01066 | `chrX` Rare-Variant Constraint (`gnomAD v4.1`) & Neuro |
| `jTranslPSY166` | W2 | T17 | `S1` (99.7) | **A+** | 93.31 | 3.2031 | 0.996874 | 0.0 | `CONSISTENT` | 0.0 | Sex-Stratified Genetic Correlation ($r_g$) Architectur |
| `jTranslPSY167` | W2 | T17 | `S1` (99.3) | **A** | 91.19 | 2.6056 | 0.998233 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.01734 | Androgen (`AR`) & Glucocorticoid (`NR3C1`/`FKBP5`) Nuc |
| `jTranslPSY168` | W2 | T17 | `S1` (99.3) | **A** | 89.8 | 3.3392 | 0.99897 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.001786 | Thyroid–Brain Axis (`DIO2`, `TSHR`, `THRA`, `THRB`, `S |
| `jTranslPSY169` | W2 | T17 | `S1` (99.7) | **A+** | 93.2 | 2.8844 | 0.998591 | 0.0 | `CONSISTENT` | 0.0 | Incretin & Metabolic-Hormone Co-Agonist Targets (`GIPR |
| `jTranslPSY170` | W2 | T17 | `S1` (99.7) | **A+** | 94.52 | 3.323 | 0.998644 | 0.0 | `CONSISTENT` | 0.0 | Lipid–Psychiatry Pleiotropy (`PCSK9`, `HMGCR`, `APOE`, |
| `jTranslPSY171` | W2 | T18 | `S1` (99.7) | **A+** | 95.33 | 2.4056 | 0.996158 | 0.0 | `CONSISTENT` | 0.0 | Deep Mutational Scanning (`ProteinGym` × `MaveDB`) Cal |
| `jTranslPSY172` | W2 | T18 | `S1` (99.3) | **D** | 87.15 | 1.9819 | 0.998903 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.094656 | `BRIDGE-020` (`LIMD1`) & `HYP-EC-0033` (`GPR139`) Orph |
| `jTranslPSY173` | W2 | T18 | `S1` (99.3) | **A** | 91.53 | 2.0648 | 0.999462 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.039231 | Intrinsically Disordered Protein (IDP) & Phase-Separat |
| `jTranslPSY174` | W2 | T18 | `S1` (99.7) | **A+** | 93.33 | 2.8439 | 0.986717 | 0.0 | `CONSISTENT` | 0.0 | PROTAC / Molecular Glue E3-Ligase (`CRBN`, `VHL`, `DCA |
| `jTranslPSY175` | W2 | T18 | `S1` (99.7) | **A+** | 91.94 | 2.7087 | 0.997991 | 0.0 | `CONSISTENT` | 0.0 | Censored Bioactivity (`>`, `<` Left/Right-Censored `IC |
| `jTranslPSY176` | W2 | T18 | `S1` (99.9) | **A+** | 91.94 | 2.7087 | 0.997991 | 0.0 | `CONSISTENT` | 0.0 | Covalent Inhibitor Cysteine-Reactivity & Off-Target El |
| `jTranslPSY177` | W2 | T18 | `S1` (99.7) | **A+** | 91.94 | 2.7087 | 0.997991 | 0.0 | `CONSISTENT` | 0.0 | `STRING v12.0` Physical vs. Functional PPI Edge Strati |
| `jTranslPSY178` | W2 | T18 | `S1` (99.7) | **A+** | 94.21 | 3.0204 | 0.998034 | 0.0 | `CEILING_UNRES` | 0.0 | Allosteric vs. Orthosteric GPCR Binding Pocket Conserv |
| `jTranslPSY179` | W2 | T18 | `S1` (99.7) | **A+** | 92.25 | 3.0724 | 0.90681 | 0.0 | `CONSISTENT` | 0.0 | Post-Translational Modification (PTM: Phosphorylation, |
| `jTranslPSY180` | W2 | T18 | `S1` (99.7) | **A+** | 91.94 | 2.7087 | 0.997991 | 0.0 | `CONSISTENT` | 0.0 | Therapeutic Antibody & Biologic Target Surfaceome Acce |
| `jTranslPSY181` | W2 | T19 | `S1` (99.7) | **A+** | 95.25 | 2.6037 | 0.994957 | 0.0 | `CONSISTENT` | 0.0 | Inverse Comorbidity Genetics Between Cancer and Neurod |
| `jTranslPSY182` | W2 | T19 | `S1` (99.3) | **A** | 90.93 | 3.5328 | 0.999859 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.000279 | `HYP-EC-0040` (`SLC7A11 <-> ODC1`) & `HYP-EC-0051` (`S |
| `jTranslPSY183` | W2 | T19 | `S1` (99.3) | **D** | 89.9 | 2.5707 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.01066 | Cross-Species Comparative Longevity (`AnAge`) × `GenAg |
| `jTranslPSY184` | W2 | T19 | `S1` (99.7) | **A+** | 93.34 | 2.5905 | 0.998513 | 0.0 | `CONSISTENT` | 0.0 | Pan-Cancer vs. Normal-Tissue (`TCGA` vs. `GTEx`) Synth |
| `jTranslPSY185` | W2 | T19 | `S1` (99.3) | **D** | 92.86 | 2.0398 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.042047 | Cellular Senescence (`SASP` / `SenMayo`) Tissue-Specif |
| `jTranslPSY186` | W2 | T19 | `S1` (99.7) | **A+** | 94.53 | 2.2835 | 0.997283 | 0.0 | `CONSISTENT` | 0.0 | Clonal Hematopoiesis (`DNMT3A`, `TET2`, `ASXL1`, `JAK2 |
| `jTranslPSY187` | W2 | T19 | `S1` (99.9) | **A+** | 92.28 | 2.8651 | 0.996853 | 0.0 | `CONSISTENT` | 0.0 | `DrugAge` × `LINCS L1000` × `Open Targets` Geroprotect |
| `jTranslPSY188` | W2 | T19 | `S1` (98.83) | **A+** | 91.84 | 2.6286 | 0.999694 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.012866 | Autophagy–Lysosome (`TFEB`, `BECN1`, `ATG5`, `GBA1`, ` |
| `jTranslPSY189` | W2 | T19 | `S1` (99.7) | **A+** | 92.55 | 3.0258 | 0.992806 | 0.0 | `CONSISTENT` | 0.0 | Human Brain Aging Transcriptomic Divergence: `GSE11882 |
| `jTranslPSY190` | W2 | T19 | `S1` (99.7) | **A+** | 93.42 | 2.5401 | 0.992872 | 0.0 | `CONSISTENT` | 0.0 | Organ-Specific Biological Aging Clocks from `GTEx` RNA |
| `jTranslPSY191` | W2 | T20 | `S1` (99.7) | **A+** | 93.06 | 3.0854 | 0.985736 | 0.0 | `CONSISTENT` | 0.0 | `PharmGKB` × `gnomAD v4.1` × `OpenFDA FAERS` Global Ph |
| `jTranslPSY192` | W2 | T20 | `S1` (99.9) | **D** | 92.86 | 3.3254 | 0.988332 | 0.0 | `CONSISTENT` | 0.0 | Botanical & Nutraceutical `PAINS` / Assay-Interference |
| `jTranslPSY193` | W2 | T20 | `S1` (99.7) | **A+** | 92.91 | 2.4232 | 0.98761 | 0.0 | `CONSISTENT` | 0.0 | Micronutrient & Amino-Acid Biomarker Causal Hierarchy  |
| `jTranslPSY194` | W2 | T20 | `S1` (99.7) | **A+** | 92.86 | 3.3254 | 0.988332 | 0.0 | `CONSISTENT` | 0.0 | `OpenFDA FAERS` True-PS vs. Naive Co-Prescribed Confou |
| `jTranslPSY195` | W2 | T20 | `S1` (99.7) | **A+** | 92.86 | 3.3254 | 0.988332 | 0.0 | `CONSISTENT` | 0.0 | `ClinicalTrials.gov v2` Phase II/III Termination Autop |
| `jTranslPSY196` | W2 | T20 | `S1` (99.7) | **A+** | 93.75 | 2.3646 | 0.997912 | 0.0 | `CONSISTENT` | 0.0 | Neuroimaging–Transcriptomics (`OpenNeuro` × `Allen Bra |
| `jTranslPSY197` | W2 | T20 | `S1` (99.9) | **A+** | 92.86 | 3.3254 | 0.988332 | 0.0 | `CONSISTENT` | 0.0 | Drug-Induced Perturbation Synergy & Backfire Audit (`S |
| `jTranslPSY198` | W2 | T20 | `S1` (99.7) | **D** | 92.86 | 3.3254 | 0.988332 | 0.0 | `CONSISTENT` | 0.0 | Empirical Negative-Control & Cross-Chromosome Permutat |
| `jTranslPSY199` | W2 | T20 | `S1` (99.3) | **D** | 89.9 | 2.5707 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.01066 | `707` `bot_MISS` Missingness Witnesses & `160` `ENTER- |
| `jTranslPSY200` | W2 | T20 | `S1` (99.7) | **A+** | 92.86 | 3.3254 | 0.988332 | 0.0 | `CONSISTENT` | 0.0 | Master `10`-Track Leave-One-Track-Out (`LOTO-CV`) Meta |
| `jTranslPSY201` | W3 | T21 | `S1` (99.7) | **B** | 87.76 | 2.3731 | 0.996803 | 1.4e-05 | `CEILING_UNRES` | 4.8e-05 | Core Molecular Clock (`ARNTL`, `CLOCK`, `PER1/2/3`, `C |
| `jTranslPSY202` | W3 | T21 | `S1` (99.7) | **B** | 90.08 | 2.4227 | 0.995912 | 0.0 | `CEILING_UNRES` | 0.0 | Chronotype, Insomnia & Sleep-Duration Bidirectional MR |
| `jTranslPSY203` | W3 | T21 | `S1` (99.3) | **A+** | 92.75 | 2.0629 | 0.998757 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.019535 | Melatonin Receptor (`MTNR1A`, `MTNR1B`) Glycemic vs. C |
| `jTranslPSY204` | W3 | T21 | `S1` (99.3) | **D** | 89.66 | 2.9772 | 0.998654 | bot_MISS[MR_LT3] | `CEILING_UNRES` | 0.005654 | Time-of-Death (`TOD`) Circadian Phase Confounding Fire |
| `jTranslPSY205` | W3 | T21 | `S1` (99.65) | **A+** | 93.02 | 3.0456 | 0.999025 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.000673 | Orexin/Hypocretin (`HCRTR1`, `HCRTR2`, `HCRT`) & Dual  |
| `jTranslPSY206` | W3 | T21 | `S1` (99.7) | **B** | 89.01 | 3.3515 | 0.991697 | 0.0 | `CEILING_UNRES` | 0.0 | `SIRT1`–`NAMPT`–`ARNTL` Circadian–NAD+ Oscillator Coup |
| `jTranslPSY207` | W3 | T21 | `S1` (99.7) | **A** | 91.79 | 2.1612 | 0.996144 | 0.0 | `CONSISTENT` | 0.0 | Circadian Disruption of Innate Immunity (`TLR4`, `NFKB |
| `jTranslPSY208` | W3 | T21 | `S1` (99.9) | **A** | 90.23 | 2.7704 | 0.997469 | 0.0 | `CONSISTENT` | 0.0 | `GSK3B` & `CSNK1D`/`CSNK1E` Lithium-Responsive Circadi |
| `jTranslPSY209` | W3 | T21 | `S1` (99.7) | **A+** | 94.38 | 2.7081 | 0.997924 | 0.0 | `CONSISTENT` | 0.0 | Chronopharmacology Target Expression Oscillation Audit |
| `jTranslPSY210` | W3 | T21 | `S1` (99.7) | **A** | 91.2 | 3.1413 | 0.995685 | 0.0 | `CONSISTENT` | 0.0 | Sleep Architecture & Glymphatic Clearance (`AQP4`, `SN |
| `jTranslPSY211` | W3 | T22 | `S1` (99.7) | **B** | 89.93 | 2.2708 | 0.99029 | 0.0 | `CEILING_UNRES` | 0.0 | `GMrepo` Cross-Disease Gut Taxa Convergence Audit Acro |
| `jTranslPSY212` | W3 | T22 | `S1` (99.7) | **A** | 91.39 | 2.3974 | 0.991107 | 0.0 | `CONSISTENT` | 0.0 | Tryptophan–Kynurenine–Indole (`IDO1`, `TDO2`, `KMO`, ` |
| `jTranslPSY213` | W3 | T22 | `S1` (99.7) | **D** | 87.26 | 2.1818 | 0.997224 | 0.000677 | `CEILING_UNRES` | 0.002152 | Short-Chain Fatty Acid (SCFA) Receptor (`FFAR2`, `FFAR |
| `jTranslPSY214` | W3 | T22 | `S1` (99.7) | **B** | 91.82 | 2.327 | 0.981615 | 0.0 | `CEILING_UNRES` | 0.0 | Secondary Bile Acid Nuclear Receptors (`NR1H4`/FXR, `G |
| `jTranslPSY215` | W3 | T22 | `S1` (99.3) | **D** | 93.15 | 2.9848 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.003077 | Trimethylamine N-Oxide (`FMO3`, `TMAO`) Vascular vs. N |
| `jTranslPSY216` | W3 | T22 | `S1` (99.7) | **D** | 93.27 | 2.8533 | 0.996666 | 0.0 | `CONSISTENT` | 0.0 | `ABO`/`FUT2` Secretor-Status & `LCT` Host-Microbiome G |
| `jTranslPSY217` | W3 | T22 | `S1` (99.42) | **A+** | 94.53 | 2.6659 | 0.996106 | 0.0 | `CONSISTENT` | 0.0 | Enteric Nervous System (`RET`, `EDNRB`, `SNCA`, `LRRK2 |
| `jTranslPSY218` | W3 | T22 | `S1` (99.9) | **A** | 90.08 | 3.5631 | 0.998589 | 0.0 | `CONSISTENT` | 0.0 | Microbial-Derived Polyamines (`Putrescine`, `Spermidin |
| `jTranslPSY219` | W3 | T22 | `S1` (99.9) | **B** | 89.93 | 2.2708 | 0.99029 | 0.0 | `CEILING_UNRES` | 0.0 | Antibiotic-Induced Dysbiosis & Neuropsychiatric Advers |
| `jTranslPSY220` | W3 | T22 | `S1` (99.7) | **B** | 89.93 | 2.2708 | 0.99029 | 0.0 | `CEILING_UNRES` | 0.0 | `ChEMBL` Microbial Metabolite Small-Molecule Bioactivi |
| `jTranslPSY221` | W3 | T23 | `S1` (99.7) | **A+** | 93.37 | 2.5888 | 0.996244 | 0.0 | `CONSISTENT` | 0.0 | `ENCODE SCREEN` Distal Enhancer (`dELS`) vs. Promoter  |
| `jTranslPSY222` | W3 | T23 | `S1` (99.7) | **A+** | 92.84 | 2.1417 | 0.995131 | 0.0 | `CONSISTENT` | 0.0 | `JASPAR 2024` Transcription Factor Motif-Disrupting Fi |
| `jTranslPSY223` | W3 | T23 | `S1` (99.7) | **A** | 91.41 | 3.3689 | 0.994458 | 0.0 | `CEILING_UNRES` | 0.0 | `ChIP-Atlas` Master Regulator Enrichment of All `29` M |
| `jTranslPSY224` | W3 | T23 | `S1` (99.7) | **D** | 86.6 | 2.4175 | 0.998679 | 5.6e-05 | `CEILING_UNRES` | 0.00019 | `HYP-EC-0036` (`LINC03112`) & Brain-Enriched `lncRNA`  |
| `jTranslPSY225` | W3 | T23 | `S1` (99.7) | **A+** | 93.37 | 2.5888 | 0.996244 | 0.0 | `CONSISTENT` | 0.0 | `miR-137`, `miR-124`, `miR-132` & `miR-29` `TargetScan |
| `jTranslPSY226` | W3 | T23 | `S1` (99.3) | **D** | 90.56 | 4.0777 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 5.2e-05 | `CTCF` Anchor & TAD-Boundary Disruption Constraint (`g |
| `jTranslPSY227` | W3 | T23 | `S1` (99.7) | **A+** | 93.37 | 2.5888 | 0.996244 | 0.0 | `CONSISTENT` | 0.0 | `eQTL Catalogue` Uniformly Reprocessed `txQTL` / `leaf |
| `jTranslPSY228` | W3 | T23 | `S1` (99.7) | **A+** | 93.37 | 2.5888 | 0.996244 | 0.0 | `CONSISTENT` | 0.0 | Super-Enhancer (`SE`) Vulnerability in Post-Mitotic Ne |
| `jTranslPSY229` | W3 | T23 | `S1` (99.7) | **A+** | 93.84 | 3.1658 | 0.99444 | 0.0 | `CONSISTENT` | 0.0 | Bidirectional Promoter & Antisense Transcript (`BACE1- |
| `jTranslPSY230` | W3 | T23 | `S1` (99.7) | **A+** | 92.0 | 3.1288 | 0.999748 | 0.0 | `CONSISTENT` | 0.0 | `3'-UTR` RNA-Binding Protein (`RBFOX1`, `FMR1`, `CELF4 |
| `jTranslPSY231` | W3 | T24 | `S1` (99.7) | **A+** | 92.0 | 3.1205 | 0.997707 | 0.0 | `CONSISTENT` | 0.0 | `Tabula Sapiens` `24`-Organ Macrophage/Myeloid vs. Bra |
| `jTranslPSY232` | W3 | T24 | `S1` (99.7) | **A+** | 92.93 | 3.0745 | 0.996723 | 0.0 | `CONSISTENT` | 0.0 | Whole-Blood MDD Biomarker Quarantine (`GSE98793`, `N = |
| `jTranslPSY233` | W3 | T24 | `S1` (99.7) | **A+** | 92.93 | 3.0745 | 0.996723 | 0.0 | `CONSISTENT` | 0.0 | Peripheral Blood Huntington's Disease (`GSE1751`) vs.  |
| `jTranslPSY234` | W3 | T24 | `S1` (99.7) | **A+** | 92.7 | 3.0304 | 0.997932 | 0.0 | `CONSISTENT` | 0.0 | `Human Cell Atlas` Vascular Endothelial Heterogeneity  |
| `jTranslPSY235` | W3 | T24 | `S1` (99.7) | **A** | 90.82 | 2.5604 | 0.999588 | 0.0 | `CONSISTENT` | 0.0 | `Tabula Sapiens` Fibroblast & Smooth-Muscle `LMNA`/`CC |
| `jTranslPSY236` | W3 | T24 | `S1` (99.3) | **A+** | 94.87 | 2.9571 | 0.999227 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.001029 | Cross-Organ Adipose, Liver, Pancreas & Hypothalamus Si |
| `jTranslPSY237` | W3 | T24 | `S1` (99.3) | **D** | 87.92 | 3.0612 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.002407 | Skeletal Muscle vs. Brain Bioenergetic Aging (`MitoCar |
| `jTranslPSY238` | W3 | T24 | `S1` (99.7) | **A+** | 93.57 | 2.7044 | 0.998023 | 0.0 | `CONSISTENT` | 0.0 | Single-Cell Cell-Cycle & Quiescence (`G0`/`G1`/`S`/`G2 |
| `jTranslPSY239` | W3 | T24 | `S1` (99.7) | **A+** | 93.09 | 2.3079 | 0.997355 | 0.0 | `CEILING_UNRES` | 0.0 | Immune-Receptor (`BCR`/`TCR` & `HLA`) Diversity Proxy  |
| `jTranslPSY240` | W3 | T24 | `S1` (99.7) | **A+** | 92.76 | 2.5599 | 0.998162 | 0.0 | `CONSISTENT` | 0.0 | Cross-Platform Single-Cell Assay Capture Asymmetry (`1 |
| `jTranslPSY241` | W3 | T25 | `S1` (99.7) | **A+** | 93.25 | 2.6368 | 0.997579 | 0.0 | `CONSISTENT` | 0.0 | mRNA-to-Protein Discordance Audit (`GTEx` RNA vs. `Hum |
| `jTranslPSY242` | W3 | T25 | `S1` (99.7) | **A+** | 93.28 | 2.8439 | 0.99559 | 0.0 | `CONSISTENT` | 0.0 | Alzheimer's & Parkinson's Brain Phosphoproteome (`PRID |
| `jTranslPSY243` | W3 | T25 | `S1` (98.6) | **D** | 91.29 | 3.2615 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.001226 | CSF & Plasma Sphingolipid / Ceramide Metabolomics (`Me |
| `jTranslPSY244` | W3 | T25 | `S1` (99.7) | **A+** | 93.86 | 3.309 | 0.99867 | 0.0 | `CONSISTENT` | 0.0 | Plasma `pQTL` vs. Brain `eQTL` Drug-Target Validation  |
| `jTranslPSY245` | W3 | T25 | `S1` (99.3) | **A** | 91.67 | 2.5952 | 0.999619 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.01714 | Amino-Acid & Branched-Chain Amino Acid (`BCAA`: `PPM1K |
| `jTranslPSY246` | W3 | T25 | `S1` (99.3) | **A+** | 93.95 | 3.6804 | 0.999172 | bot_MISS[MR_LT3] | `CONSISTENT` | 7.3e-05 | Acylcarnitine & Mitochondrial Fatty-Acid Oxidation (`C |
| `jTranslPSY247` | W3 | T25 | `S1` (99.7) | **A+** | 92.28 | 3.3246 | 0.991998 | 0.0 | `CONSISTENT` | 0.0 | Proteasome & Ubiquitin-Conjugating System (`PSMB5`, `P |
| `jTranslPSY248` | W3 | T25 | `S1` (99.7) | **A+** | 93.31 | 3.4619 | 0.994126 | 0.0 | `CONSISTENT` | 0.0 | Purine, Urate & Adenosine (`SLC2A9`, `ABCG2`, `ADORA2A |
| `jTranslPSY249` | W3 | T25 | `S1` (99.3) | **D** | 92.96 | 2.3793 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.017881 | Extracellular Vesicle & Exosome Cargo (`CD63`, `CD81`, |
| `jTranslPSY250` | W3 | T25 | `S1` (99.3) | **A+** | 95.08 | 2.8834 | 0.999053 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.000104 | One-Carbon & Homocysteine (`MTHFR`, `MTR`, `CBS`, `BHM |
| `jTranslPSY251` | W3 | T26 | `S1` (99.42) | **A+** | 95.12 | 2.9662 | 0.997897 | 0.0 | `CONSISTENT` | 0.0 | `Orphadata` Rare Neurodevelopmental & Metabolic Monoge |
| `jTranslPSY252` | W3 | T26 | `S1` (99.42) | **A+** | 95.12 | 2.9662 | 0.997897 | 0.0 | `CONSISTENT` | 0.0 | `ClinVar` Variant-of-Uncertain-Significance (`VUS`) Re |
| `jTranslPSY253` | W3 | T26 | `S1` (99.7) | **A+** | 95.34 | 2.2801 | 0.997475 | 0.0 | `CEILING_UNRES` | 0.0 | Channelopathy Continuum (`SCN1A`, `SCN2A`, `SCN8A`, `K |
| `jTranslPSY254` | W3 | T26 | `S1` (99.35) | **A+** | 93.58 | 2.9291 | 0.998466 | 0.0 | `CONSISTENT` | 0.0 | Lysosomal Storage Disease Heterozygote Carrier Burden  |
| `jTranslPSY255` | W3 | T26 | `S1` (99.7) | **A+** | 92.72 | 2.8447 | 0.998395 | 0.0 | `CEILING_UNRES` | 0.0 | Chromatinopathy & Epigenetic-Machinery (`KMT2A/D`, `KD |
| `jTranslPSY256` | W3 | T26 | `S1` (99.7) | **A+** | 93.68 | 3.1242 | 0.997298 | 0.0 | `CONSISTENT` | 0.0 | Mitochondrial Monogenic Encephalomyopathy (`POLG`, `SU |
| `jTranslPSY257` | W3 | T26 | `S1` (99.3) | **A** | 90.99 | 2.3009 | 0.9992 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.032827 | `22q11.2`, `16p11.2`, `1q21.1` & `15q13.3` Recurrent N |
| `jTranslPSY258` | W3 | T26 | `S1` (99.7) | **A+** | 93.11 | 2.9723 | 0.998432 | 0.0 | `CONSISTENT` | 0.0 | Repeat-Expansion Neurologic Loci (`C9orf72`, `HTT`, `A |
| `jTranslPSY259` | W3 | T26 | `S1` (99.42) | **A+** | 94.04 | 2.7186 | 0.996975 | 0.0 | `CEILING_UNRES` | 0.0 | Rare Auto-Inflammatory & Interferonopathy (`TREX1`, `I |
| `jTranslPSY260` | W3 | T26 | `S1` (99.42) | **A+** | 95.12 | 2.9662 | 0.997897 | 0.0 | `CONSISTENT` | 0.0 | `Orphadata` Orphan-Drug Repurposing Triangulation (`DG |
| `jTranslPSY261` | W3 | T27 | `S1` (99.7) | **A+** | 94.67 | 3.1344 | 0.995683 | 0.0 | `CONSISTENT` | 0.0 | `CIViC` Clinical Evidence-Level (`A`–`E`) Calibration  |
| `jTranslPSY262` | W3 | T27 | `S1` (99.7) | **A+** | 93.34 | 2.5905 | 0.998513 | 0.0 | `CONSISTENT` | 0.0 | `BRCA1`/`BARD1`/`PALB2`/`RAD51C` Homologous Recombinat |
| `jTranslPSY263` | W3 | T27 | `S1` (99.7) | **A+** | 94.24 | 2.6882 | 0.995114 | 0.0 | `CONSISTENT` | 0.0 | Glioblastoma (`IDH1`, `ATRX`, `TP53`, `EGFR`, `PTEN`,  |
| `jTranslPSY264` | W3 | T27 | `S1` (99.65) | **D** | 88.1 | 3.57 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.000399 | Chemotherapy-Induced Cognitive Impairment ("Chemobrain |
| `jTranslPSY265` | W3 | T27 | `S1` (99.3) | **A+** | 95.28 | 2.8671 | 0.998411 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.004151 | Paraneoplastic Autoimmune Encephalitis Antigens (`GRIN |
| `jTranslPSY266` | W3 | T27 | `S1` (99.7) | **B** | 92.14 | 2.5845 | 0.992882 | 0.0 | `CEILING_UNRES` | 0.0 | Tumor-Immune Microenvironment (`CD40`, `PDCD1`, `LAG3` |
| `jTranslPSY267` | W3 | T27 | `S1` (99.7) | **A+** | 94.74 | 2.5777 | 0.99698 | 0.0 | `CEILING_UNRES` | 0.0 | `TP53`, `KRAS`, `PIK3CA` & `CDKN2A` Somatic Driver Hot |
| `jTranslPSY268` | W3 | T27 | `S1` (99.7) | **A+** | 93.72 | 3.579 | 0.996766 | 0.0 | `CEILING_UNRES` | 0.0 | Drug-Resistance Bypass Kinases (`MET`, `AXL`, `FGFR1`, |
| `jTranslPSY269` | W3 | T27 | `S1` (99.7) | **A** | 90.5 | 3.0426 | 0.966213 | 0.0 | `CONSISTENT` | 0.0 | Metabolic Reprogramming (`SLC7A11`, `GLS`, `IDH1/2`, ` |
| `jTranslPSY270` | W3 | T27 | `S1` (99.7) | **D** | 86.38 | 2.3284 | 0.993321 | 0.000506 | `CONSISTENT` | 0.001502 | `DGIdb` Druggable Genome Coverage Audit Across All `73 |
| `jTranslPSY271` | W3 | T28 | `S1` (99.7) | **A+** | 94.18 | 2.667 | 0.99757 | 0.0 | `CEILING_UNRES` | 0.0 | Sex-Stratified 6-Region Human MDD Brain Meta-Analysis  |
| `jTranslPSY272` | W3 | T28 | `S1` (99.3) | **A+** | 91.94 | 2.1947 | 0.998702 | bot_MISS[MR_LT3] | `CEILING_UNRES` | 0.017603 | Cross-Disorder Corticolimbic Convergence (`SCZ`, `BD`, |
| `jTranslPSY273` | W3 | T28 | `S1` (99.42) | **A+** | 95.23 | 2.664 | 0.99794 | 0.0 | `CONSISTENT` | 0.0 | Substantia Nigra Parkinson's Disease Replicability Met |
| `jTranslPSY274` | W3 | T28 | `S1` (99.35) | **D** | 93.75 | 3.0616 | 0.998015 | 0.0 | `CONSISTENT` | 0.0 | Laser-Capture Microdissected (`LCM`) Neuron AD (`GSE52 |
| `jTranslPSY275` | W3 | T28 | `S1` (99.7) | **A+** | 94.18 | 2.667 | 0.99757 | 0.0 | `CEILING_UNRES` | 0.0 | Entorhinal vs. Visual Cortex Selective Vulnerability i |
| `jTranslPSY276` | W3 | T28 | `S1` (99.7) | **A+** | 94.18 | 2.667 | 0.99757 | 0.0 | `CEILING_UNRES` | 0.0 | Large-Sample Cortical AD eQTL/Expression Co-Network (` |
| `jTranslPSY277` | W3 | T28 | `S1` (99.3) | **A+** | 94.79 | 3.3818 | 0.999083 | bot_MISS[MR_LT3] | `CONSISTENT` | 0.000298 | Normal Brain Aging (`GSE11882`, `GSE48350` Controls) v |
| `jTranslPSY278` | W3 | T28 | `S1` (99.7) | **A** | 91.59 | 2.4171 | 0.998076 | 0.0 | `CEILING_UNRES` | 0.0 | Regional Brain Sex-Dimorphism Stability Across Aging & |
| `jTranslPSY279` | W3 | T28 | `S1` (99.9) | **D** | 94.18 | 2.667 | 0.99757 | 0.0 | `CEILING_UNRES` | 0.0 | Antidepressant & Antipsychotic Postmortem Exposure Con |
| `jTranslPSY280` | W3 | T28 | `S1` (99.7) | **A+** | 94.18 | 2.667 | 0.99757 | 0.0 | `CEILING_UNRES` | 0.0 | Unified `8`-Cohort Human Brain Resilience Consensus Si |
| `jTranslPSY281` | W3 | T29 | `S1` (99.7) | **A+** | 92.55 | 2.3322 | 0.997644 | 0.0 | `CONSISTENT` | 0.0 | `WikiPathways` × `Reactome` `500`-Pathway Competitive  |
| `jTranslPSY282` | W3 | T29 | `S1` (99.7) | **A+** | 92.55 | 2.3322 | 0.997644 | 0.0 | `CONSISTENT` | 0.0 | `STRING v12.0` Random-Walk Network Diffusion of `20` ` |
| `jTranslPSY283` | W3 | T29 | `S1` (99.7) | **A+** | 92.55 | 2.3322 | 0.997644 | 0.0 | `CONSISTENT` | 0.0 | Pathway-Partitioned Polygenic Risk Scores (`pPRS`) for |
| `jTranslPSY284` | W3 | T29 | `S1` (99.7) | **A+** | 92.55 | 2.3322 | 0.997644 | 0.0 | `CONSISTENT` | 0.0 | `Harmonizome` Multi-Modal Gene-Attribute Integration ( |
| `jTranslPSY285` | W3 | T29 | `S1` (99.3) | **D** | 89.9 | 2.5707 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.01066 | Gene-Length & Recombination-Rate Bias Audit in `MAGMA` |
| `jTranslPSY286` | W3 | T29 | `S1` (99.7) | **A+** | 92.55 | 2.3322 | 0.997644 | 0.0 | `CONSISTENT` | 0.0 | Cross-Organ Pleiotropic Hub Decomposition (`SH2B3`, `A |
| `jTranslPSY287` | W3 | T29 | `S1` (99.3) | **D** | 89.9 | 2.5707 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.01066 | Evolutionary Selection (`gnomAD` Constraint × `AnAge`  |
| `jTranslPSY288` | W3 | T29 | `S1` (99.7) | **A+** | 92.55 | 2.3322 | 0.997644 | 0.0 | `CONSISTENT` | 0.0 | Drug-Target Pathway Proximity (`STRING v12.0` Shortest |
| `jTranslPSY289` | W3 | T29 | `S1` (99.7) | **A+** | 92.55 | 2.3322 | 0.997644 | 0.0 | `CONSISTENT` | 0.0 | `cgr_enter` Poly-Pathway Synergy & Backfire Formal Bou |
| `jTranslPSY290` | W3 | T29 | `S1` (99.7) | **A+** | 92.55 | 2.3322 | 0.997644 | 0.0 | `CONSISTENT` | 0.0 | Pan-Tissue `GTEx` Gene-Co-Expression Module Preservati |
| `jTranslPSY291` | W3 | T30 | `S1` (99.3) | **B** | 90.59 | 2.1456 | 0.998953 | bot_MISS[MR_LT3] | `CEILING_UNRES` | 0.019223 | `5`-Ancestry (`EUR`, `EAS`, `AFR`, `AMR`, `SAS`) Credi |
| `jTranslPSY292` | W3 | T30 | `S1` (99.7) | **A+** | 93.29 | 2.998 | 0.995499 | 0.0 | `CONSISTENT` | 0.0 | `enter-mol v0.9.0` Selective Risk & Abstention Curve C |
| `jTranslPSY293` | W3 | T30 | `S1` (99.7) | **D** | 93.29 | 2.998 | 0.995499 | 0.0 | `CONSISTENT` | 0.0 | Winner's Curse & Publication-Bias Shrinkage Audit Comp |
| `jTranslPSY294` | W3 | T30 | `S1` (99.7) | **A+** | 93.29 | 2.998 | 0.995499 | 0.0 | `CONSISTENT` | 0.0 | Sample-Overlap Inflation Audit in Two-Sample Mendelian |
| `jTranslPSY295` | W3 | T30 | `S1` (99.3) | **D** | 89.9 | 2.5707 | bot_MISS[COLOC_LT2] | bot_MISS[MR_LT3] | `CONCORDANT_OR_SI` | 0.01066 | `METADATA_PRECEDENCE_ARTIFACT` (`3` Tensions) & Genome |
| `jTranslPSY296` | W3 | T30 | `S1` (99.7) | **A+** | 93.29 | 2.998 | 0.995499 | 0.0 | `CONSISTENT` | 0.0 | Cross-Suite Knowledge-Graph Drift Audit (`DRIFT-131` → |
| `jTranslPSY297` | W3 | T30 | `S1` (99.7) | **A+** | 93.29 | 2.998 | 0.995499 | 0.0 | `CONSISTENT` | 0.0 | Multi-Wave Leave-One-Wave-Out (`3`-Wave `LOWO-CV`) Gen |
| `jTranslPSY298` | W3 | T30 | `S1` (99.7) | **A+** | 93.29 | 2.998 | 0.995499 | 0.0 | `CONSISTENT` | 0.0 | Reproducibility Stress-Test: Independent `100`-Seed Pe |
| `jTranslPSY299` | W3 | T30 | `S1` (99.7) | **A+** | 92.76 | 3.0968 | 0.972744 | 0.0 | `CONSISTENT` | 0.0 | Cross-Domain Meta-Triangulation: `jTranslPSY` (`300` S |
| `jTranslPSY300` | W3 | T30 | `S1` (99.7) | **A+** | 93.29 | 2.998 | 0.995499 | 0.0 | `CONSISTENT` | 0.0 | Programme EC-2026 `300`-Study Unified Capstone (`jTran |
| `jTranslPSY301` | W4 | T31 | `S1` (99.7) | **A+** | 93.2 | 2.3509 | 0.996917 | 0.0 | `CONSISTENT` | 0.0 | Fetal-to-Adult Cortical Isoform Switch Trajectory Acro |
| `jTranslPSY302` | W4 | T31 | `S1` (99.7) | **A+** | 94.14 | 2.4477 | 0.995676 | 0.0 | `CONSISTENT` | 0.0 | Mid-Fetal Deep-Layer Projection Neuron Enrichment of H |
| `jTranslPSY303` | W4 | T31 | `S1` (99.7) | **A** | 90.78 | 2.285 | 0.996976 | 0.0 | `CONSISTENT` | 0.0 | GABAergic Interneuron Migration (`DLX1/2`, `LHX6`, `ER |
| `jTranslPSY304` | W4 | T31 | `S1` (99.7) | **A+** | 92.49 | 3.1671 | 0.998761 | 0.0 | `CONSISTENT` | 0.0 | Synaptic Pruning Complement Cascade (`C4A`, `C3`, `C1Q |
| `jTranslPSY305` | W4 | T31 | `S1` (99.7) | **A+** | 93.03 | 2.54 | 0.995908 | 0.0 | `CONSISTENT` | 0.0 | Chromatin-Remodeling Complex (`BAF`/`SWI-SNF`: `SMARCA |
| `jTranslPSY306` | W4 | T31 | `S1` (99.7) | **A+** | 92.96 | 3.7045 | 0.998399 | 0.0 | `CONSISTENT` | 0.0 | Radial Glia-to-Astrocyte Gliogenic Switch (`NFIA`, `NF |
| `jTranslPSY307` | W4 | T31 | `S1` (99.7) | **A+** | 94.59 | 2.3778 | 0.996477 | 0.0 | `CEILING_UNRES` | 0.0 | Prenatal Cortical Folding & Microcephaly/Macrocephaly  |
| `jTranslPSY308` | W4 | T31 | `S1` (99.7) | **A+** | 92.39 | 2.7328 | 0.99527 | 0.0 | `CONSISTENT` | 0.0 | Axon Guidance (`ROBO1/2`, `SLIT1/2`, `DCC`, `NTN1`) Re |
| `jTranslPSY309` | W4 | T31 | `S1` (99.42) | **B** | 92.47 | 2.8582 | 0.989744 | 0.0 | `CEILING_UNRES` | 0.0 | Early Postnatal Myelination (`MBP`, `PLP1`, `MOG`, `OL |
| `jTranslPSY310` | W4 | T31 | `S1` (99.7) | **D** | 93.11 | 2.7575 | 0.99507 | 0.0 | `CEILING_UNRES` | 0.0 | Epistemic Firewall: Fetal-vs-Adult Peripheral Blood Pr |
| `jTranslPSY311` | W4 | T32 | `S1` (99.7) | **A** | 91.16 | 2.6673 | 0.998169 | 0.0 | `CONSISTENT` | 0.0 | BBB Tight-Junction Integrity (`CLDN5`, `OCLN`, `TJP1`, |
| `jTranslPSY312` | W4 | T32 | `S1` (99.7) | **A** | 91.7 | 3.2232 | 0.986964 | 0.0 | `CONSISTENT` | 0.0 | Glymphatic Aquaporin-4 Polarization (`AQP4`, `SNTA1`,  |
| `jTranslPSY313` | W4 | T32 | `S1` (99.7) | **A+** | 93.08 | 3.2156 | 0.997824 | 0.0 | `CEILING_UNRES` | 0.0 | Brain Pericyte Survival Axis (`PDGFRB`, `ANPEP`, `ABCC |
| `jTranslPSY314` | W4 | T32 | `S1` (99.7) | **A** | 91.51 | 3.0761 | 0.998037 | 0.0 | `CONSISTENT` | 0.0 | BBB Efflux Transporters (`ABCB1`, `ABCG2`, `ABCC1`, `S |
| `jTranslPSY315` | W4 | T32 | `S1` (99.7) | **B** | 91.92 | 2.4764 | 0.999332 | 0.0 | `CEILING_UNRES` | 0.0 | Ischemic Stroke Acute Peripheral Immune Cascade (`GSE1 |
| `jTranslPSY316` | W4 | T32 | `S1` (99.7) | **A** | 90.64 | 3.0257 | 0.997096 | 0.0 | `CONSISTENT` | 0.0 | Cerebral Amyloid Angiopathy & Lipoprotein Transport (` |
| `jTranslPSY317` | W4 | T32 | `S1` (99.7) | **A+** | 92.14 | 2.6469 | 0.996548 | 0.0 | `CEILING_UNRES` | 0.0 | Endothelial Nitric Oxide & Neurovascular Coupling (`NO |
| `jTranslPSY318` | W4 | T32 | `S1` (99.7) | **B** | 91.11 | 2.7359 | 0.984974 | 0.0 | `CEILING_UNRES` | 0.0 | Meningeal Lymphatic Drainage (`VEGFC`, `FLT4`, `PROX1` |
| `jTranslPSY319` | W4 | T32 | `S1` (99.7) | **A+** | 92.4 | 2.7509 | 0.988934 | 0.0 | `CONSISTENT` | 0.0 | Choroid Plexus Epithelial Barrier (`TTR`, `FOLR1`, `KL |
| `jTranslPSY320` | W4 | T32 | `S1` (99.7) | **D** | 91.69 | 2.8954 | 0.97936 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: Coronary Artery vs Brain Cortex `e |
| `jTranslPSY321` | W4 | T33 | `S1` (99.7) | **D** | 88.91 | 2.8188 | 0.99617 | 9.1e-05 | `CONSISTENT` | 0.000298 | Whole-Blood Epigenetic Age Acceleration (`GSE40279`, ` |
| `jTranslPSY322` | W4 | T33 | `S1` (99.7) | **A+** | 93.68 | 2.6329 | 0.997844 | 0.0 | `CONSISTENT` | 0.0 | Prefrontal Cortex Lifespan & Schizophrenia DNA Methyla |
| `jTranslPSY323` | W4 | T33 | `S1` (99.7) | **D** | 88.47 | 2.19 | 0.99914 | 2e-06 | `CEILING_UNRES` | 7e-06 | Schizophrenia Whole-Blood `EWAS` (`GSE80417`, `N=675`) |
| `jTranslPSY324` | W4 | T33 | `S1` (99.7) | **A** | 90.02 | 3.1596 | 0.979758 | 0.0 | `CONSISTENT` | 0.0 | HPA-Axis Stress Glucocorticoid Methylation (`NR3C1`, ` |
| `jTranslPSY325` | W4 | T33 | `S1` (99.7) | **A+** | 93.7 | 2.621 | 0.99405 | 0.0 | `CEILING_UNRES` | 0.0 | DNA Methyltransferase & Demethylase Machinery (`DNMT1` |
| `jTranslPSY326` | W4 | T33 | `S1` (99.7) | **B** | 90.4 | 2.6058 | 0.995285 | 0.0 | `CEILING_UNRES` | 0.0 | Histone Deacetylase (`HDAC1/2/4/6`, `SIRT1/3/6`) Chrom |
| `jTranslPSY327` | W4 | T33 | `S1` (99.7) | **A+** | 92.64 | 2.6582 | 0.997822 | 0.0 | `CEILING_UNRES` | 0.0 | Polycomb Repressive Complex (`EZH2`, `EED`, `SUZ12`, ` |
| `jTranslPSY328` | W4 | T33 | `S1` (99.7) | **A+** | 94.6 | 2.4618 | 0.997099 | 0.0 | `CONSISTENT` | 0.0 | One-Carbon Folate–Homocysteine Methyl-Donor Cycle (`MT |
| `jTranslPSY329` | W4 | T33 | `S1` (99.7) | **A** | 91.07 | 2.699 | 0.99887 | 0.0 | `CEILING_UNRES` | 0.0 | Circadian Epigenetic Coupling: `BMAL1`/`CLOCK` Histone |
| `jTranslPSY330` | W4 | T33 | `S1` (99.7) | **A+** | 92.37 | 2.9192 | 0.993996 | 0.0 | `CONSISTENT` | 0.0 | Cross-Tissue Blood-to-PFC Epigenetic Transferability B |
| `jTranslPSY331` | W4 | T34 | `S1` (99.7) | **A** | 91.39 | 2.7227 | 0.997074 | 0.0 | `CONSISTENT` | 0.0 | Sphingolipid & Ceramide Synthase Axis (`CERS2`, `UGT8` |
| `jTranslPSY332` | W4 | T34 | `S1` (99.7) | **A+** | 91.97 | 2.544 | 0.994568 | 0.0 | `CONSISTENT` | 0.0 | Normal-Appearing White Matter (`GSE32915`) Early Chole |
| `jTranslPSY333` | W4 | T34 | `S1` (99.7) | **B** | 89.78 | 2.9332 | 0.99282 | 0.0 | `CEILING_UNRES` | 0.0 | Endocannabinoid Tone (`FAAH`, `MGLL`, `CNR1`, `CNR2`,  |
| `jTranslPSY334` | W4 | T34 | `S1` (99.7) | **A+** | 93.04 | 2.8531 | 0.996949 | 0.0 | `CONSISTENT` | 0.0 | Neurosteroidogenesis (`TSPO`, `STAR`, `CYP11A1`, `SRD5 |
| `jTranslPSY335` | W4 | T34 | `S1` (99.7) | **B** | 90.61 | 3.553 | 0.994309 | 0.0 | `CEILING_UNRES` | 0.0 | Omega-3/6 Polyunsaturated Fatty Acid Desaturases (`FAD |
| `jTranslPSY336` | W4 | T34 | `S1` (99.7) | **A+** | 93.82 | 2.7954 | 0.996098 | 0.0 | `CEILING_UNRES` | 0.0 | Plasmalogen & Peroxisomal Ether-Lipid Synthesis (`GNPA |
| `jTranslPSY337` | W4 | T34 | `S1` (99.7) | **B** | 91.82 | 2.8383 | 0.996534 | 0.0 | `CEILING_UNRES` | 0.0 | Phospholipase A2 & Eicosanoid Neuroinflammation (`PLA2 |
| `jTranslPSY338` | W4 | T34 | `S1` (99.7) | **A+** | 93.66 | 2.9112 | 0.996233 | 0.0 | `CONSISTENT` | 0.0 | Apolipoprotein & Lipid-Droplet Microglia (`TREM2`, `AP |
| `jTranslPSY339` | W4 | T34 | `S1` (99.7) | **A+** | 92.87 | 3.1153 | 0.996223 | 0.0 | `CONSISTENT` | 0.0 | Ganglioside & Sialic-Acid Synaptic Membrane Architectu |
| `jTranslPSY340` | W4 | T34 | `S1` (99.7) | **D** | 94.82 | 2.9486 | 0.997699 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: Statin (`HMGCR`) & PCSK9 Inhibitio |
| `jTranslPSY341` | W4 | T35 | `S1` (99.7) | **A** | 90.72 | 3.1739 | 0.994002 | 0.0 | `CEILING_UNRES` | 0.0 | Core Macroautophagy Initiation (`ULK1`, `BECN1`, `ATG5 |
| `jTranslPSY342` | W4 | T35 | `S1` (99.47) | **A+** | 93.59 | 2.7046 | 0.9966 | 0.0 | `CONSISTENT` | 0.0 | Lysosomal Storage Heterozygote Risk Convergence (`GBA1 |
| `jTranslPSY343` | W4 | T35 | `S1` (99.7) | **A** | 91.16 | 2.3896 | 0.996556 | 0.0 | `CONSISTENT` | 0.0 | TFEB/MITF Lysosomal Biogenesis Master Transcriptional  |
| `jTranslPSY344` | W4 | T35 | `S1` (99.7) | **A** | 90.92 | 2.4189 | 0.989923 | 0.0 | `CEILING_UNRES` | 0.0 | Stress-Granule & `LLPS` RNA-Binding Protein Disorder ( |
| `jTranslPSY345` | W4 | T35 | `S1` (99.47) | **A** | 89.48 | 2.4499 | 0.998174 | 0.0 | `CONSISTENT` | 0.0 | PINK1–PRKN Mitophagy vs Alternative `BNIP3`/`FUNDC1` P |
| `jTranslPSY346` | W4 | T35 | `S1` (99.7) | **A** | 91.66 | 3.1789 | 0.997486 | 0.0 | `CONSISTENT` | 0.0 | 26S Ubiquitin–Proteasome Subunit Stoichiometry (`PSMB5 |
| `jTranslPSY347` | W4 | T35 | `S1` (99.7) | **A+** | 92.04 | 3.4245 | 0.995808 | 0.0 | `CONSISTENT` | 0.0 | Chaperone-Mediated Autophagy (`HSPA8`, `LAMP2`, `HSP90 |
| `jTranslPSY348` | W4 | T35 | `S1` (99.7) | **A** | 89.39 | 2.382 | 0.997653 | 0.0 | `CONSISTENT` | 0.0 | Endolysosomal Retromer Complex (`VPS35`, `VPS26A`, `VP |
| `jTranslPSY349` | W4 | T35 | `S1` (99.9) | **A** | 90.38 | 2.5856 | 0.981496 | 0.0 | `CONSISTENT` | 0.0 | Small-Molecule Autophagy Inducers (`Sirolimus`, `Sperm |
| `jTranslPSY350` | W4 | T35 | `S1` (99.7) | **D** | 89.38 | 3.257 | 0.999018 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: Bulk-Tissue Autophagy mRNA vs Post |
| `jTranslPSY351` | W4 | T36 | `S1` (99.7) | **A+** | 94.3 | 2.6633 | 0.997895 | 0.0 | `CONSISTENT` | 0.0 | Voltage-Gated Sodium Channel Nociception (`SCN9A`, `SC |
| `jTranslPSY352` | W4 | T36 | `S1` (99.7) | **A+** | 93.01 | 2.9108 | 0.993698 | 0.0 | `CONSISTENT` | 0.0 | CGRP & Migraine–Depression Pleiotropic Neurovascular A |
| `jTranslPSY353` | W4 | T36 | `S1` (99.7) | **A+** | 93.71 | 2.6196 | 0.994606 | 0.0 | `CONSISTENT` | 0.0 | Vagal Cholinergic Anti-Inflammatory Reflex (`CHRNA7`,  |
| `jTranslPSY354` | W4 | T36 | `S1` (99.7) | **A+** | 94.32 | 3.0398 | 0.992366 | 0.0 | `CONSISTENT` | 0.0 | Cardiac-Brain Autonomic Coupling (`ADRB1`, `ADRB2`, `C |
| `jTranslPSY355` | W4 | T36 | `S1` (99.7) | **A+** | 93.53 | 2.7371 | 0.991733 | 0.0 | `CEILING_UNRES` | 0.0 | Opioid–Endorphin–Dynorphin Hedonic & Pain Circuit (`OP |
| `jTranslPSY356` | W4 | T36 | `S1` (99.7) | **A+** | 95.57 | 2.6908 | 0.995577 | 0.0 | `CONSISTENT` | 0.0 | Vestibular, Cochlear & Tinnitus–Anxiety Sensory-Gating |
| `jTranslPSY357` | W4 | T36 | `S1` (99.7) | **A** | 90.7 | 2.53 | 0.998248 | 0.0 | `CONSISTENT` | 0.0 | Olfactory Bulb & Early Prodromal Neurodegeneration (`O |
| `jTranslPSY358` | W4 | T36 | `S1` (99.7) | **A+** | 92.59 | 2.9729 | 0.958916 | 0.0 | `CONSISTENT` | 0.0 | Brainstem Respiratory Chemoreception & Panic-Disorder  |
| `jTranslPSY359` | W4 | T36 | `S1` (99.7) | **A** | 90.29 | 2.5003 | 0.997525 | 0.0 | `CONSISTENT` | 0.0 | Skeletal-Muscle Myokine–Brain Interoceptive Axis (`FND |
| `jTranslPSY360` | W4 | T36 | `S1` (99.7) | **D** | 92.18 | 2.6851 | 0.998977 | 0.0 | `CEILING_UNRES` | 0.0 | Epistemic Firewall: Rodent-to-Human DRG Pain Ortholog  |
| `jTranslPSY361` | W4 | T37 | `S1` (99.7) | **A+** | 92.9 | 2.6463 | 0.997937 | 0.0 | `CONSISTENT` | 0.0 | Human-Accelerated Region (`HAR`) Target Genes (`NPAS3` |
| `jTranslPSY362` | W4 | T37 | `S1` (99.7) | **A** | 89.45 | 2.9006 | 0.992105 | 0.0 | `CONSISTENT` | 0.0 | Human vs Non-Human Primate Prefrontal & Cerebellar Exp |
| `jTranslPSY363` | W4 | T37 | `S1` (99.7) | **A** | 91.3 | 2.4873 | 0.99781 | 0.0 | `CONSISTENT` | 0.0 | Recurrent Neuropsychiatric Copy-Number Variant (`16p11 |
| `jTranslPSY364` | W4 | T37 | `S1` (99.7) | **B** | 90.88 | 3.07 | 0.988906 | 0.0 | `CEILING_UNRES` | 0.0 | Neanderthal/Archaic Introgression & Innate-Immune–Mood |
| `jTranslPSY365` | W4 | T37 | `S1` (99.7) | **B** | 91.28 | 3.0748 | 0.995919 | 0.0 | `CEILING_UNRES` | 0.0 | Comparative Mammalian Longevity (`HAGR AnAge`) × Human |
| `jTranslPSY366` | W4 | T37 | `S1` (99.7) | **D** | 86.72 | 2.5329 | 0.996876 | 0.009645 | `CONSISTENT` | 0.012653 | Human-Specific Segmental Duplications (`NOTCH2NL`, `SR |
| `jTranslPSY367` | W4 | T37 | `S1` (99.7) | **A** | 91.61 | 3.053 | 0.998004 | 0.0 | `CONSISTENT` | 0.0 | Tandem Repeat Expansion Loci (`C9orf72`, `HTT`, `ATXN1 |
| `jTranslPSY368` | W4 | T37 | `S1` (99.7) | **A+** | 93.93 | 2.6567 | 0.995812 | 0.0 | `CONSISTENT` | 0.0 | Balancing Selection & Antagonistic Pleiotropy Between  |
| `jTranslPSY369` | W4 | T37 | `S1` (99.7) | **A** | 90.93 | 2.7824 | 0.994 | 0.0 | `CONSISTENT` | 0.0 | Cross-Species Evolutionary Conservation of Circadian & |
| `jTranslPSY370` | W4 | T37 | `S1` (99.7) | **D** | 93.65 | 2.787 | 0.997161 | 0.0 | `CEILING_UNRES` | 0.0 | Epistemic Firewall: Gene-Length Confounding in `HAR` a |
| `jTranslPSY371` | W4 | T38 | `S1` (99.7) | **A+** | 93.13 | 3.0239 | 0.991196 | 0.0 | `CONSISTENT` | 0.0 | `CYP2D6` & `CYP2C19` Ultra-Rapid vs Poor Metabolizer B |
| `jTranslPSY372` | W4 | T38 | `S1` (99.9) | **A+** | 92.02 | 2.5572 | 0.998581 | 0.0 | `CONSISTENT` | 0.0 | `HLA-B*15:02` / `HLA-A*31:01` Severe Cutaneous Adverse |
| `jTranslPSY373` | W4 | T38 | `S1` (99.7) | **A+** | 93.84 | 2.2663 | 0.996355 | 0.0 | `CONSISTENT` | 0.0 | Antipsychotic Metabolic Syndrome & Weight-Gain Pharmac |
| `jTranslPSY374` | W4 | T38 | `S1` (99.9) | **A+** | 94.17 | 2.6407 | 0.998184 | 0.0 | `CONSISTENT` | 0.0 | Lithium Response & Nephrotoxicity/Thyroid Safety Pharm |
| `jTranslPSY375` | W4 | T38 | `S1` (99.9) | **A** | 89.78 | 2.2705 | 0.997498 | 0.0 | `CONSISTENT` | 0.0 | Clozapine Agranulocytosis & Myocarditis Pharmacogenomi |
| `jTranslPSY376` | W4 | T38 | `S1` (99.7) | **B** | 91.96 | 2.7325 | 0.998971 | 0.0 | `CEILING_UNRES` | 0.0 | Glucuronidation (`UGT1A4`, `UGT2B7`, `UGT2B15`) & Mood |
| `jTranslPSY377` | W4 | T38 | `S1` (99.7) | **A+** | 94.94 | 2.341 | 0.997218 | 0.0 | `CONSISTENT` | 0.0 | QTc Prolongation & Arrhythmia Liability (`KCNH2`/hERG, |
| `jTranslPSY378` | W4 | T38 | `S1` (99.7) | **A** | 91.19 | 2.1827 | 0.992962 | 0.0 | `CONSISTENT` | 0.0 | ADHD Stimulant & Non-Stimulant Pharmacogenomics (`CES1 |
| `jTranslPSY379` | W4 | T38 | `S1` (99.9) | **A+** | 92.88 | 3.03 | 0.978214 | 0.0 | `CONSISTENT` | 0.0 | Ketamine/Esketamine & Psychedelic (`Psilocybin`, `MDMA |
| `jTranslPSY380` | W4 | T38 | `S1` (99.7) | **D** | 92.2 | 3.2355 | 0.995217 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: `OpenFDA FAERS` Reporting-Bias & C |
| `jTranslPSY381` | W4 | T39 | `S1` (99.7) | **A+** | 92.54 | 3.2266 | 0.998353 | 0.0 | `CEILING_UNRES` | 0.0 | `LINCS L1000` (`GSE92742`) Transcriptomic Signature Re |
| `jTranslPSY382` | W4 | T39 | `S1` (99.7) | **A+** | 92.44 | 2.4592 | 0.997497 | 0.0 | `CONSISTENT` | 0.0 | CRISPR Essentiality (`DepMap`) Safety Filter for CNS D |
| `jTranslPSY383` | W4 | T39 | `S1` (99.7) | **A+** | 92.1 | 2.4844 | 0.988758 | 0.0 | `CONSISTENT` | 0.0 | Network-Proximity Drug Repositioning on `STRING v12.0` |
| `jTranslPSY384` | W4 | T39 | `S1` (99.7) | **A+** | 92.92 | 3.2901 | 0.995698 | 0.0 | `CEILING_UNRES` | 0.0 | Kinase-Inhibitor CNS Repositioning & Off-Target Polyph |
| `jTranslPSY385` | W4 | T39 | `S1` (99.7) | **B** | 90.83 | 2.1784 | 0.989712 | 0.0 | `CEILING_UNRES` | 0.0 | GPCR Allosteric & Biased-Agonism Psychiatric Target At |
| `jTranslPSY386` | W4 | T39 | `S1` (99.7) | **A+** | 92.82 | 2.6191 | 0.998132 | 0.0 | `CONSISTENT` | 0.0 | GLP-1 / GIP Receptor Agonist (`GLP1R`, `GIPR`, `GCG`)  |
| `jTranslPSY387` | W4 | T39 | `S1` (99.7) | **A+** | 94.92 | 2.5874 | 0.99592 | 0.0 | `CEILING_UNRES` | 0.0 | Ion-Channel Modulators (`KCNQ2/3`, `CACNA1C`, `HCN1`,  |
| `jTranslPSY388` | W4 | T39 | `S1` (99.7) | **A+** | 93.26 | 3.1013 | 0.993315 | 0.0 | `CEILING_UNRES` | 0.0 | Senolytic & Anti-Inflammatory Repositioning (`BCL2L1`, |
| `jTranslPSY389` | W4 | T39 | `S1` (99.7) | **A+** | 93.33 | 2.6533 | 0.989725 | 0.0 | `CONSISTENT` | 0.0 | Multi-Target Synergistic Drug-Pair Scoring via `STRING |
| `jTranslPSY390` | W4 | T39 | `S1` (99.7) | **D** | 92.59 | 2.3625 | 0.995868 | 0.0 | `CEILING_UNRES` | 0.0 | Epistemic Firewall: Cancer-Cell-Line `L1000` (`GSE9274 |
| `jTranslPSY391` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | Four-Wave Leave-One-Wave-Out (`LOWO-CV`, `W1`–`W4`, `N |
| `jTranslPSY392` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | Forty-Track Leave-One-Track-Out (`LOTO-CV`, `T01`–`T40 |
| `jTranslPSY393` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | Unified `400`-Study Selective Risk–Coverage Frontier ( |
| `jTranslPSY394` | W4 | T40 | `S1` (99.7) | **D** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | 200-Pair Cross-Chromosome Empirical Negative-Control F |
| `jTranslPSY395` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | Cumulative `15`-Cohort Live Human GEO CR2 Donor-Cluste |
| `jTranslPSY396` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | `ENTER-KIS 2.0` Contradiction-Preservation Ledger: Aud |
| `jTranslPSY397` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | `LINK-19` + Wave-4 Adamic-Adar Link-Prediction Benchma |
| `jTranslPSY398` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | Full `11/11` `enter-genomics` AST, Missingness (`bot_M |
| `jTranslPSY399` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | Unified `400`-Study Relational SQLite FTS5 Knowledge G |
| `jTranslPSY400` | W4 | T40 | `S1` (99.7) | **A+** | 92.56 | 3.2493 | 0.997224 | 0.0 | `CONSISTENT` | 0.0 | Programme EC-2026 Century-Quadruple Capstone (`jTransl |
| `jTranslPSY401` | W5 | T41 | `S1` (99.7) | **B** | 88.98 | 2.9804 | 0.994522 | 0.0 | `CEILING_UNRES` | 0.0 | `m6A` Writer–Eraser–Reader Machinery (`METTL3`, `METTL |
| `jTranslPSY402` | W5 | T41 | `S1` (99.7) | **A+** | 93.2 | 2.9567 | 0.988181 | 0.0 | `CONSISTENT` | 0.0 | A-to-I RNA Editing (`ADAR`, `ADARB1`, `ADARB2`) Recodi |
| `jTranslPSY403` | W5 | T41 | `S1` (99.7) | **B** | 89.27 | 3.0639 | 0.991894 | 0.0 | `CEILING_UNRES` | 0.0 | Alternative Polyadenylation (`CPSF1/2`, `CSTF2`, `NUDT |
| `jTranslPSY404` | W5 | T41 | `S1` (99.7) | **B** | 90.06 | 2.9822 | 0.998557 | 0.0 | `CEILING_UNRES` | 0.0 | RNA `m5C` Methyltransferases (`NSUN2`, `NSUN6`, `TRDMT |
| `jTranslPSY405` | W5 | T41 | `S1` (99.7) | **A** | 91.63 | 2.5367 | 0.993367 | 0.0 | `CONSISTENT` | 0.0 | Synaptic Circular RNA (`circRNA`) Biogenesis Regulator |
| `jTranslPSY406` | W5 | T41 | `S1` (99.7) | **B** | 89.15 | 2.54 | 0.986511 | 0.0 | `CEILING_UNRES` | 0.0 | Nonsense-Mediated Decay (`UPF1`, `UPF2`, `UPF3B`, `SMG |
| `jTranslPSY407` | W5 | T41 | `S1` (99.42) | **B** | 91.03 | 2.714 | 0.997908 | 0.0 | `CEILING_UNRES` | 0.0 | tRNA Modification & Codon-Optimality Enzymes (`ELP1`,  |
| `jTranslPSY408` | W5 | T41 | `S1` (99.7) | **A** | 91.11 | 3.4315 | 0.981472 | 0.0 | `CEILING_UNRES` | 0.0 | Pseudouridine Synthases (`PUS1`, `PUS7`, `DKC1`, `RPUS |
| `jTranslPSY409` | W5 | T41 | `S1` (99.7) | **B** | 90.58 | 2.9529 | 0.998305 | 0.0 | `CEILING_UNRES` | 0.0 | RNA Exosome & Decapping Degradation Machinery (`EXOSC3 |
| `jTranslPSY410` | W5 | T41 | `S1` (99.7) | **D** | 90.47 | 2.7373 | 0.982562 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: Bulk-RNA Abundance vs True `m6A`/A |
| `jTranslPSY411` | W5 | T42 | `S1` (99.7) | **A+** | 93.39 | 2.9173 | 0.996767 | 0.0 | `CEILING_UNRES` | 0.0 | SNARE Fusion Machinery (`STX1A`, `SNAP25`, `VAMP2`, `S |
| `jTranslPSY412` | W5 | T42 | `S1` (99.7) | **B** | 91.1 | 2.7394 | 0.994359 | 0.0 | `CEILING_UNRES` | 0.0 | Presynaptic Active-Zone Scaffolds (`RIMS1`, `BSN`, `PC |
| `jTranslPSY413` | W5 | T42 | `S1` (99.7) | **A+** | 92.12 | 2.7993 | 0.996347 | 0.0 | `CEILING_UNRES` | 0.0 | Clathrin-Mediated Synaptic Vesicle Endocytosis (`DNM1` |
| `jTranslPSY414` | W5 | T42 | `S1` (99.7) | **B** | 91.63 | 2.7649 | 0.989501 | 0.0 | `CEILING_UNRES` | 0.0 | Post-Synaptic Density (`PSD`) Core Scaffolds (`DLG4`/P |
| `jTranslPSY415` | W5 | T42 | `S1` (99.7) | **B** | 90.65 | 2.9303 | 0.992568 | 0.0 | `CEILING_UNRES` | 0.0 | Trans-Synaptic Adhesion Complexes (`NRXN1`, `NLGN1/3/4 |
| `jTranslPSY416` | W5 | T42 | `S1` (99.7) | **A** | 90.51 | 3.5472 | 0.978505 | 0.0 | `CONSISTENT` | 0.0 | Dendritic Local Translation (`FMR1`, `CPEB1`, `ARC`, ` |
| `jTranslPSY417` | W5 | T42 | `S1` (99.7) | **A+** | 94.85 | 2.8518 | 0.995872 | 0.0 | `CEILING_UNRES` | 0.0 | Inhibitory Gephyrin–Collybistin (`GPHN`, `ARHGEF9`, `G |
| `jTranslPSY418` | W5 | T42 | `S1` (99.7) | **A** | 91.38 | 2.5829 | 0.996627 | 0.0 | `CONSISTENT` | 0.0 | Vesicular Neurotransmitter Transporters (`SLC17A7`/VGL |
| `jTranslPSY419` | W5 | T42 | `S1` (99.7) | **B** | 91.55 | 2.7658 | 0.992863 | 0.0 | `CEILING_UNRES` | 0.0 | Perineuronal Net (`PNN`) Extracellular Matrix Stabiliz |
| `jTranslPSY420` | W5 | T42 | `S1` (99.7) | **D** | 92.31 | 2.6586 | 0.996922 | 0.0 | `CEILING_UNRES` | 0.0 | Epistemic Firewall: Synaptic Gene-Set Neuronal-Fractio |
| `jTranslPSY421` | W5 | T43 | `S1` (99.7) | **A** | 90.51 | 2.7809 | 0.99722 | 0.0 | `CONSISTENT` | 0.0 | Astrocyte–Neuron Lactate Shuttle (`SLC16A1`/MCT1, `SLC |
| `jTranslPSY422` | W5 | T43 | `S1` (99.7) | **A+** | 93.12 | 3.1255 | 0.988076 | 0.0 | `CEILING_UNRES` | 0.0 | Astrocytic Glutamate Uptake & Recycling (`SLC1A2`/EAAT |
| `jTranslPSY423` | W5 | T43 | `S1` (99.7) | **B** | 90.56 | 3.2759 | 0.998364 | 0.0 | `CEILING_UNRES` | 0.0 | Reactive Astrocyte A1/A2 Polarization (`C3`, `SERPING1 |
| `jTranslPSY424` | W5 | T43 | `S1` (99.7) | **A+** | 93.2 | 3.294 | 0.989705 | 0.0 | `CONSISTENT` | 0.0 | Homeostatic vs Disease-Associated Microglia (`P2RY12`, |
| `jTranslPSY425` | W5 | T43 | `S1` (99.7) | **A** | 91.39 | 2.6175 | 0.994099 | 0.0 | `CONSISTENT` | 0.0 | Oligodendrocyte Precursor Cell (`OPC`) Differentiation |
| `jTranslPSY426` | W5 | T43 | `S1` (99.7) | **A+** | 93.58 | 3.0962 | 0.965201 | 0.0 | `CONSISTENT` | 0.0 | Neurotrophic Factor–Receptor Triads (`BDNF`, `NTRK2`,  |
| `jTranslPSY427` | W5 | T43 | `S1` (99.7) | **A+** | 94.31 | 2.7853 | 0.996536 | 0.0 | `CONSISTENT` | 0.0 | Gap-Junction Panglial Syncytium (`GJA1`/Cx43, `GJB6`/C |
| `jTranslPSY428` | W5 | T43 | `S1` (99.7) | **A** | 89.95 | 3.0949 | 0.999366 | 0.0 | `CONSISTENT` | 0.0 | Microglial Phagocytic Eat-Me / Don't-Eat-Me Checkpoint |
| `jTranslPSY429` | W5 | T43 | `S1` (99.7) | **A+** | 93.95 | 2.7855 | 0.99455 | 0.0 | `CONSISTENT` | 0.0 | Brain-Derived TGF-Beta & Microglial Maturation (`TGFB1 |
| `jTranslPSY430` | W5 | T43 | `S1` (99.7) | **D** | 92.6 | 2.9473 | 0.997783 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: Binary A1/A2 Astrocyte & M1/M2 Mic |
| `jTranslPSY431` | W5 | T44 | `S1` (99.7) | **A** | 89.6 | 2.7743 | 0.995993 | 0.0 | `CONSISTENT` | 0.0 | Core Ferroptosis Axis (`GPX4`, `SLC7A11`, `ACSL4`, `LP |
| `jTranslPSY432` | W5 | T44 | `S1` (99.7) | **A+** | 93.18 | 2.6772 | 0.993662 | 0.0 | `CEILING_UNRES` | 0.0 | Brain Iron Import–Storage–Export (`TFRC`, `SLC11A2`/DM |
| `jTranslPSY433` | W5 | T44 | `S1` (99.7) | **A+** | 92.91 | 2.9489 | 0.995567 | 0.0 | `CONSISTENT` | 0.0 | Copper Transport & Cuproptosis Axis (`ATP7A`, `ATP7B`, |
| `jTranslPSY434` | W5 | T44 | `S1` (99.7) | **D** | 88.3 | 2.6457 | 0.979774 | 1e-06 | `CONSISTENT` | 2e-06 | Synaptic Zinc Transporters (`SLC30A3`/ZnT3, `SLC39A8`/ |
| `jTranslPSY435` | W5 | T44 | `S1` (99.7) | **A** | 89.4 | 2.8412 | 0.995174 | 0.0 | `CONSISTENT` | 0.0 | Selenoproteome (`SELENOP`, `GPX1`, `GPX4`, `TXNRD1`, ` |
| `jTranslPSY436` | W5 | T44 | `S1` (99.9) | **A** | 91.35 | 2.7969 | 0.995036 | 0.0 | `CEILING_UNRES` | 0.0 | NRF2–KEAP1 Antioxidant Master Switch (`NFE2L2`, `KEAP1 |
| `jTranslPSY437` | W5 | T44 | `S1` (99.7) | **A+** | 94.64 | 2.7458 | 0.99797 | 0.0 | `CONSISTENT` | 0.0 | Manganese Homeostasis (`SLC30A10`, `SLC39A14`, `SLC39A |
| `jTranslPSY438` | W5 | T44 | `S1` (99.7) | **A+** | 93.25 | 2.4061 | 0.993441 | 0.0 | `CEILING_UNRES` | 0.0 | NADPH Oxidase (`NOX1`, `NOX2/CYBB`, `NOX4`, `NCF1`, `R |
| `jTranslPSY439` | W5 | T44 | `S1` (99.9) | **A+** | 92.32 | 3.2289 | 0.997945 | 0.0 | `CONSISTENT` | 0.0 | Glutathione & Transsulfuration Biosynthesis (`GSS`, `G |
| `jTranslPSY440` | W5 | T44 | `S1` (99.7) | **D** | 90.6 | 2.5232 | 0.989156 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: Oral Iron/Antioxidant Supplementat |
| `jTranslPSY441` | W5 | T45 | `S1` (99.7) | **A** | 91.64 | 2.6974 | 0.977911 | 0.0 | `CONSISTENT` | 0.0 | Brain Thyroid Hormone Transport & Deiodinase Activatio |
| `jTranslPSY442` | W5 | T45 | `S1` (99.7) | **A+** | 94.11 | 2.5982 | 0.996452 | 0.0 | `CONSISTENT` | 0.0 | Hypothalamic Leptin–Melanocortin Energy-Mood Axis (`LE |
| `jTranslPSY443` | W5 | T45 | `S1` (99.7) | **A** | 91.49 | 3.1502 | 0.99677 | 0.0 | `CEILING_UNRES` | 0.0 | Brain Insulin Signaling & Type-3 Diabetes Hypothesis ( |
| `jTranslPSY444` | W5 | T45 | `S1` (99.7) | **A** | 91.62 | 2.9487 | 0.996169 | 0.0 | `CONSISTENT` | 0.0 | Ghrelin–Orexin–MCH Feeding–Arousal–Reward Circuit (`GH |
| `jTranslPSY445` | W5 | T45 | `S1` (99.7) | **D** | 87.66 | 3.4155 | 0.995098 | 0.000656 | `CEILING_UNRES` | 2e-06 | Adipokine–Brain Inflammatory Crosstalk (`ADIPOQ`, `ADI |
| `jTranslPSY446` | W5 | T45 | `S1` (99.9) | **A+** | 92.41 | 2.6484 | 0.991763 | 0.0 | `CONSISTENT` | 0.0 | Oxytocin–Vasopressin Social-Stress Neuropeptide Axis ( |
| `jTranslPSY447` | W5 | T45 | `S1` (99.9) | **B** | 92.57 | 2.8393 | 0.995972 | 0.0 | `CEILING_UNRES` | 0.0 | Estrogen & Progesterone Brain Receptor Isoforms (`ESR1 |
| `jTranslPSY448` | W5 | T45 | `S1` (99.7) | **A+** | 94.48 | 2.9369 | 0.994414 | 0.0 | `CONSISTENT` | 0.0 | Androgen & Kisspeptin–GnRH Neuroendocrine Axis (`AR`,  |
| `jTranslPSY449` | W5 | T45 | `S1` (99.7) | **A+** | 93.17 | 2.6645 | 0.996384 | 0.0 | `CEILING_UNRES` | 0.0 | Growth-Hormone / IGF-1 Somatotropic Aging Axis (`GH1`, |
| `jTranslPSY450` | W5 | T45 | `S1` (99.7) | **D** | 91.52 | 2.497 | 0.983742 | 0.0 | `CEILING_UNRES` | 0.0 | Epistemic Firewall: Peripheral Serum Hormone/Adipokine |
| `jTranslPSY451` | W5 | T46 | `S1` (99.7) | **A+** | 93.13 | 2.9885 | 0.994232 | 0.0 | `CEILING_UNRES` | 0.0 | Cohesin–CTCF Loop-Extrusion Machinery (`CTCF`, `RAD21` |
| `jTranslPSY452` | W5 | T46 | `S1` (99.7) | **A+** | 93.81 | 2.4251 | 0.994871 | 0.0 | `CONSISTENT` | 0.0 | Long-Range `Hi-C` Enhancer-to-Gene Wiring at Psychiatr |
| `jTranslPSY453` | W5 | T46 | `S1` (99.7) | **B** | 88.8 | 2.4228 | 0.996743 | 0.0 | `CEILING_UNRES` | 0.0 | Neuronal Activity-Dependent Super-Enhancers & Immediat |
| `jTranslPSY454` | W5 | T46 | `S1` (99.7) | **A+** | 92.83 | 2.3996 | 0.997526 | 0.0 | `CEILING_UNRES` | 0.0 | Lamina-Associated Domains (`LADs`) & Nuclear-Periphery |
| `jTranslPSY455` | W5 | T46 | `S1` (99.7) | **A+** | 92.78 | 2.9587 | 0.996544 | 0.0 | `CEILING_UNRES` | 0.0 | Mediator Complex & Enhancer-Promoter Bridging (`MED12` |
| `jTranslPSY456` | W5 | T46 | `S1` (99.7) | **A+** | 92.55 | 3.1988 | 0.994228 | 0.0 | `CEILING_UNRES` | 0.0 | Topoisomerase-IIβ (`TOP2B`, `TOP1`, `TDP1`, `TDP2`) Lo |
| `jTranslPSY457` | W5 | T46 | `S1` (99.7) | **A** | 89.29 | 3.2343 | 0.996463 | 0.0 | `CONSISTENT` | 0.0 | Polycomb 3D Silencing Hubs & H3K27me3 Compartments (`R |
| `jTranslPSY458` | W5 | T46 | `S1` (99.7) | **A+** | 93.2 | 2.569 | 0.997185 | 0.0 | `CEILING_UNRES` | 0.0 | Phase-Separated Transcriptional Condensates (`BRD4`, ` |
| `jTranslPSY459` | W5 | T46 | `S1` (99.7) | **A** | 91.03 | 2.7059 | 0.995992 | 0.0 | `CONSISTENT` | 0.0 | TAD-Boundary Structural-Variant Disruption Vulnerabili |
| `jTranslPSY460` | W5 | T46 | `S1` (99.7) | **D** | 93.07 | 2.6282 | 0.993803 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: Nearest-Gene Heuristic vs `Hi-C` 3 |
| `jTranslPSY461` | W5 | T47 | `S1` (99.7) | **A** | 90.08 | 2.7489 | 0.985332 | 0.0 | `CONSISTENT` | 0.0 | Post-Viral Leukocyte Interferon-Stimulated Gene (`ISG` |
| `jTranslPSY462` | W5 | T47 | `S1` (99.7) | **B** | 90.91 | 2.2917 | 0.995825 | 0.0 | `CEILING_UNRES` | 0.0 | Severe vs Mild Post-Viral Cytokine-Neurotoxicity Axis  |
| `jTranslPSY463` | W5 | T47 | `S1` (99.7) | **A+** | 93.0 | 2.4775 | 0.985106 | 0.0 | `CONSISTENT` | 0.0 | Herpesvirus (`EBV`/`HSV-1`/`HHV-6`) Host Entry & Laten |
| `jTranslPSY464` | W5 | T47 | `S1` (99.23) | **A+** | 92.02 | 3.0532 | 0.996022 | 0.0 | `CEILING_UNRES` | 0.0 | cGAS–STING Cytosolic DNA-Sensing Pathway (`CGAS`, `STI |
| `jTranslPSY465` | W5 | T47 | `S1` (99.35) | **D** | 86.76 | 2.4151 | 0.99824 | 0.000113 | `CEILING_UNRES` | 0.000377 | Endogenous Retrovirus (`HERV`) Epigenetic Silencing Ma |
| `jTranslPSY466` | W5 | T47 | `S1` (99.7) | **A** | 89.5 | 2.2231 | 0.981164 | 0.0 | `CONSISTENT` | 0.0 | NLRP3 Inflammasome & Pyroptosis Cascade (`NLRP3`, `PYC |
| `jTranslPSY467` | W5 | T47 | `S1` (99.7) | **A+** | 94.19 | 3.2272 | 0.987696 | 0.0 | `CEILING_UNRES` | 0.0 | Autoimmune Encephalitis Synaptic Autoantigen Genes (`G |
| `jTranslPSY468` | W5 | T47 | `S1` (99.9) | **A+** | 92.95 | 2.927 | 0.998137 | 0.0 | `CEILING_UNRES` | 0.0 | Antiviral Drug Repurposing (`Valacyclovir`, `Baricitin |
| `jTranslPSY469` | W5 | T47 | `S1` (99.7) | **B** | 91.19 | 3.0189 | 0.999129 | 0.0 | `CEILING_UNRES` | 0.0 | Blood–Brain Barrier Viral-Entry & Complement-Coagulati |
| `jTranslPSY470` | W5 | T47 | `S1` (99.7) | **D** | 90.96 | 3.1372 | 0.967861 | 0.0 | `CEILING_UNRES` | 0.0 | Epistemic Firewall: Acute ICU/Sepsis Leukocyte Shift C |
| `jTranslPSY471` | W5 | T48 | `S1` (99.7) | **A** | 90.72 | 2.8103 | 0.995903 | 0.0 | `CEILING_UNRES` | 0.0 | ESCRT-Dependent Exosome Biogenesis (`TSG101`, `PDCD6IP |
| `jTranslPSY472` | W5 | T48 | `S1` (99.7) | **A+** | 92.91 | 2.6592 | 0.995494 | 0.0 | `CEILING_UNRES` | 0.0 | Neuron-Derived Exosome (`NDE`) Surface Capture Markers |
| `jTranslPSY473` | W5 | T48 | `S1` (99.7) | **B** | 91.28 | 3.722 | 0.999495 | 0.0 | `CEILING_UNRES` | 0.0 | Astrocyte-Derived Exosome (`ADE`) Markers (`GLAST/SLC1 |
| `jTranslPSY474` | W5 | T48 | `S1` (99.7) | **A+** | 93.17 | 2.7559 | 0.996474 | 0.0 | `CONSISTENT` | 0.0 | Prion-Like Tau, Alpha-Synuclein & TDP-43 Exosomal Prop |
| `jTranslPSY475` | W5 | T48 | `S1` (99.7) | **A+** | 94.02 | 3.6901 | 0.997818 | 0.0 | `CEILING_UNRES` | 0.0 | CSF & Plasma Neurodegeneration Biomarker Quartet (`NEF |
| `jTranslPSY476` | W5 | T48 | `S1` (99.7) | **B** | 92.21 | 2.5068 | 0.993219 | 0.0 | `CEILING_UNRES` | 0.0 | Circulating Cell-Free RNA (`cfRNA`) & Whole-Blood MDD  |
| `jTranslPSY477` | W5 | T48 | `S1` (99.7) | **D** | 87.06 | 3.1269 | 0.997738 | 0.000203 | `CONSISTENT` | 0.000144 | Ceramide-Dependent ESCRT-Independent EV Release (`SMPD |
| `jTranslPSY478` | W5 | T48 | `S1` (99.7) | **B** | 89.89 | 2.9663 | 0.935271 | 0.0 | `CEILING_UNRES` | 0.0 | Choroid-Plexus & CSF Secretome Transporters (`TTR`, `C |
| `jTranslPSY479` | W5 | T48 | `S1` (99.7) | **A** | 90.42 | 2.6061 | 0.996922 | 0.0 | `CONSISTENT` | 0.0 | Platelet-Derived Serotonin & BDNF Release (`SLC6A4`, ` |
| `jTranslPSY480` | W5 | T48 | `S1` (99.7) | **D** | 90.98 | 2.8884 | 0.990274 | 0.0 | `CONSISTENT` | 0.0 | Epistemic Firewall: Soluble `L1CAM` vs True Neuron-Der |
| `jTranslPSY481` | W5 | T49 | `S1` (99.7) | **B** | 91.68 | 2.937 | 0.997755 | 0.0 | `CEILING_UNRES` | 0.0 | LINE-1 Retrotransposon Restriction & Reverse-Transcrip |
| `jTranslPSY482` | W5 | T49 | `S1` (99.7) | **A** | 90.97 | 2.4804 | 0.987539 | 0.0 | `CEILING_UNRES` | 0.0 | Nucleolar Stress & Ribosome Biogenesis (`NPM1`, `FBL`, |
| `jTranslPSY483` | W5 | T49 | `S1` (99.7) | **A+** | 92.71 | 3.378 | 0.995449 | 0.0 | `CONSISTENT` | 0.0 | Telomere Maintenance & Shelterin Complex (`TERT`, `TER |
| `jTranslPSY484` | W5 | T49 | `S1` (99.7) | **A+** | 93.38 | 2.528 | 0.996184 | 0.0 | `CEILING_UNRES` | 0.0 | Short Tandem Repeat (`STR`) Instability & Mismatch-Rep |
| `jTranslPSY485` | W5 | T49 | `S1` (99.7) | **A+** | 94.01 | 2.6438 | 0.994904 | 0.0 | `CONSISTENT` | 0.0 | G-Quadruplex (`G4`) Unwinding Helicases (`DHX36`, `BLM |
| `jTranslPSY486` | W5 | T49 | `S1` (99.7) | **A** | 91.11 | 3.3845 | 0.998189 | 0.0 | `CEILING_UNRES` | 0.0 | R-Loop Resolution Enzymes (`SETX`, `RNASEH1`, `RNASEH2 |
| `jTranslPSY487` | W5 | T49 | `S1` (99.7) | **B** | 89.14 | 2.1824 | 0.992796 | 0.0 | `CEILING_UNRES` | 0.0 | Centromeric & Pericentromeric Satellite Integrity (`CE |
| `jTranslPSY488` | W5 | T49 | `S1` (99.7) | **A** | 91.1 | 2.9212 | 0.989504 | 0.0 | `CONSISTENT` | 0.0 | Alu-Mediated Exonization & Splicing Modulators (`HNRNP |
| `jTranslPSY489` | W5 | T49 | `S1` (99.7) | **B** | 90.87 | 2.5678 | 0.995576 | 0.0 | `CEILING_UNRES` | 0.0 | Nuclear Pore Complex (`NUP98`, `NUP153`, `NUP214`, `RA |
| `jTranslPSY490` | W5 | T49 | `S1` (99.7) | **D** | 92.76 | 2.3666 | 0.994021 | 0.0 | `CEILING_UNRES` | 0.0 | Epistemic Firewall: Short-Read Microarray/RNA-seq Blin |
| `jTranslPSY491` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | Five-Wave Leave-One-Wave-Out (`LOWO-CV`, `W1`–`W5`, `N |
| `jTranslPSY492` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | Fifty-Track Leave-One-Track-Out (`LOTO-CV`, `T01`–`T50 |
| `jTranslPSY493` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | Unified `500`-Study Selective Risk–Coverage Frontier ( |
| `jTranslPSY494` | W5 | T50 | `S1` (99.7) | **D** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | 300-Pair Cross-Chromosome Empirical Negative-Control F |
| `jTranslPSY495` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | Cumulative `18+`-Contrast Live Human GEO CR2 Donor-Clu |
| `jTranslPSY496` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | `ENTER-KIS 2.0` Contradiction-Preservation Ledger Acro |
| `jTranslPSY497` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | `LINK-19` + Wave-5 Synaptic/Glial Adamic-Adar Link-Pre |
| `jTranslPSY498` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | Full `11/11` `enter-genomics` AST, Explicit `bot_MISS` |
| `jTranslPSY499` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | Unified `500`-Study Relational SQLite FTS5 Knowledge G |
| `jTranslPSY500` | W5 | T50 | `S1` (99.7) | **A+** | 92.13 | 2.7622 | 0.997726 | 0.0 | `CONSISTENT` | 0.0 | Programme EC-2026 `500`-Study Milestone Capstone (`jTr |
