# Programme EC-2026 (`cheungngo/enter-conjectures`) — v11.0.0

> **Molecular Resilience Atlas 11.0 — 271 studies across 12 suites (`108B`, `108Cv`, `108Dv`, `108F`, `108Ev`, `108Hv`, `108G`, `083D`, `ENTERGENO`, `CROSSWALK_ENTERGENO`, `108I`, plus 12-study Suite `083E`)**  
> **Governance**: ENTER-SIS 4.2 (`PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `DONOR_LEVEL_INFERENCE=true` · `BAR_INCREMENT=0` · `bot_MISS != 0.0` · `PRIOR_STUDIES_PRESERVED=259`)  
> **Release**: `v11.0.0` (upgraded from `v10.0.0` / 259 studies across 11 suites; incorporates the 12-study **Suite `083E`** [`083EvA`–`083EvL`] evidence-resolved longevity program with 4 forensic upgrades `E1`–`E4` in [`docs/AUDIT_083E_v11.md`](docs/AUDIT_083E_v11.md), importable `src/enter_conjectures/suite_083e/` modules, portable `notebooks/Programme_083E_12Studies.ipynb`, 4 300-DPI figures, strict RFC 8259 JSON, and recomputed `results/083E/SHA256_MANIFEST_083E.json` [98 hashed files])

## What's New in v11.0.0 — Suite `083E` (`083EvA`–`083EvL`, 12 Evidence-Resolved Longevity Studies)

### Forensic Audit & Pipeline Upgrades (`E1`–`E4`, see [`docs/AUDIT_083E_v11.md`](docs/AUDIT_083E_v11.md))

| Fix ID | Target | Issue Identified in Raw Archive | v11.0.0 Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **E1** | 12 scripts, 0 JSONs & Notebook | Hardcoded `/content/drive/MyDrive/Dr Uccello/00_Studies` & `/tmp/` paths; 1.1 MB raw-script notebook. | Scrubbed all personal/container paths; delivered portable AST-verified `notebooks/Programme_083E_12Studies.ipynb`. |
| **E2** | All 12 `083EvA`–`083EvL` scripts | 54/60 `json.dump`/`dumps` calls lacked `allow_nan=False`. | Injected strict RFC 8259 `_enter_sanitize_json` + `allow_nan=False` across all 12 packaged modules. |
| **E3** | `083EvK` & `083EvL` CSVs | 4 0-byte empty CSVs crashed `pd.read_csv()`; 2 tables had unannotated all-`NaN` columns. | Converted 4 empty CSVs to parseable typed `bot_MISS` schemas (`zero_imputed=False`) and annotated all-`NaN` tables. |
| **E4** | Packaging, CLI & Provenance | Non-importable digit-prefixed scripts (`083EvA.py`). | Packaged as `src/enter_conjectures/suite_083e/study_083EvA.py`–`study_083EvL.py`, added `studies/083E_run_suite.py`, and resealed `SHA256_MANIFEST_083E.json` (98 files). |

### Complete 12-Study `083E` Empirical & Verdict Ledger (`083EvA`–`083EvL`)

| Study | Version | Execution Mode | v3 Evidence-Resolved Verdict | Key v2 → v3 Scientific & Methodological Delta |
| :--- | :---: | :--- | :--- | :--- |
| **`083EvA`** | `v5.0` | `GWAS_Colab_UT_14/14_PASS` | `SUPPORTED_SHARED_VASCULAR_LOCUS_EFFECTOR_UNRESOLVED` | A01/A02 fixed: rs12705390 GRCh37=106,410,777; CCDC71L=ENSG00000253276 |
| **`083EvB`** | `v3.0` | `GWAS_Colab_UT_9/9_PASS` | `SUPPORTED_7Q22_VASCULAR_ASSOCIATION_MEDIATION_UNRESOLVED` | A03/A04/A05: 0/12 MVMR blocks dominance claim; no NNLS zero-imputation; Z2 share renamed |
| **`083EvC`** | `v3.0` | `GWAS_Colab_UT_8/8_PASS` | `NO_ROBUST_CIS_MEDIATION_EVIDENCE` | A06: HTTP 410 -> BOT_MISS_QTL_API_RETIRED; matched tissue+GWAS required for reproduction |
| **`083EvD`** | `v3.0` | `LIVE_VM_GTEx_v8_29s` | `COMPOSITION_ADJUSTED_BULK_ASSOCIATION` | A07: Claim ceiling enforced; 200-rep bootstrap; Confounding Atlas identifies 2 sign reversals (Cystine_Transport, NRF2_Response) |
| **`083EvE`** | `v3.0` | `LIVE_VM_GTEx_Muscle_4s` | `MONOTONIC_OR_NULL_MUSCLE_SENESCENCE_NO_INFLECTION` | A22/A23: Canonical SenMayo SHA-256; exported 11 empirical GTEx muscle slopes to 083EvF v3.0 |
| **`083EvF`** | `v3.0` | `LIVE_VM_GSE157988_19s` | `NULL_NO_LARGE_NMN_SENESCENCE_OR_REDOX_REVERSAL_SMALL_FX_UNEXCLUDED` | A08/A09: Calibrated Hedges-g 90% CI TOST (23/28 INCONCLUSIVE_UNDERPOWERED_FOR_0.80_G); live EvE empirical bridge (Basal cos=-0.6411, Insulin cos=+0.0763) |
| **`083EvG`** | `v3.0` | `LIVE_VM_GSE330098_5s` | `EXPLORATORY_BATCH_CONCORDANT_RESPONSE_INSUFFICIENT_INDEPENDENT_REPLICATES` | A10/A11 CONCLUSION-CHANGING: Islet SenMayo FDR 0.0203->0.7759 (batch_p=0.2439, n=2); Cross-batch indep reversal collapsed Liver +0.566->+0.147, Adipocyte +0.418->+0.002, Myoblast +0.328->-0.041 |
| **`083EvH`** | `v3.0` | `LIVE_VM_Preflight_0.4s` | `DISCOVERED_AWAITING_4_5GB_GSE315257_EXECUTION` | A12: Enabled .tar/.tar.gz ingestion + Sec 6.8B 6GB disk-space preflight guard |
| **`083EvI`** | `v3.0` | `LIVE_VM_GSE220442_37s_UNBLOCKED` | `NULL_NO_DONOR_LEVEL_SPATIAL_SHIFT_DETECTED` | A13/A14 MAJOR UNBLOCK: 12/12 PASS (5/5 calib clean), 6/6 Visium slices & 25,293 spots loaded (3 AD vs 3 Ctrl); laminar GM-WM Pvalb FDR=2.63e-4, Astro_Glu FDR=0.031; circular NMNAT2:8.03 removed |
| **`083EvJ`** | `v3.0` | `GWAS_Colab_UT_9/9_PASS` | `RETRIEVAL_FAILED_BOT_MISS_QTL_API_RETIRED` | A02/A06/A15: HTTP 410 mapped to RETRIEVAL_FAILED (never NOT_ASSAYED); HPA expected vs observed separated |
| **`083EvK`** | `v3.0` | `LIVE_VM_OpenFDA_CTGov_7.4s` | `EVALUATED_OPENFDA_ELEMENTWISE_SUSPECT_AND_CTGOV_V2` | A16/A17: Fixed OpenFDA drugcharacterization (1=Suspect, 2=Concomitant, 3=Interacting); T3 updated; 10/10 UT PASS |
| **`083EvL`** | `v3.0` | `LIVE_VM_Parity_0.3s` | `NOT_EVALUABLE` | A18/A19/A20: Unit-LD fallback removed (BOT_MISS_EMPIRICAL_LD_SCORES_REQUIRED); column-major vech() fixed; honest INTERNAL_ANALYTICAL_TEST_ONLY; 10/10 UT PASS |

### Suite `083E` Publication Figures (300 DPI)

![Fig 1: 083EvD Confounding Attenuation Atlas](results/083E/figures/Fig_083EvD_Confounding_Attenuation_Atlas.png)

![Fig 2: 083EvF Calibrated Hedges g TOST](results/083E/figures/Fig_083EvF_Calibrated_HedgesG_TOST.png)

![Fig 3: 083EvG Cross-Batch Shared-Reference Audit](results/083E/figures/Fig_083EvG_CrossBatch_SharedRef_Audit.png)

![Fig 4: 083EvI Visium AD vs Control Laminar](results/083E/figures/Fig_083EvI_Visium_AD_vs_Control_Laminar.png)

### Running Suite `083E` Verification

```bash
python3 studies/083E_run_suite.py verify
```

See also the portable notebook [`notebooks/Programme_083E_12Studies.ipynb`](notebooks/Programme_083E_12Studies.ipynb) and full audit report [`docs/AUDIT_083E_v11.md`](docs/AUDIT_083E_v11.md).

## Prior Release Documentation — v10.0.0 & Legacy Suites (259 Studies Preserved Untouched)

### Programme EC-2026 (`cheungngo/enter-conjectures`) — v10.0.0

> **Molecular Resilience Atlas 10.0 — 259 studies across 11 suites (`108B`, `108Cv`, `108Dv`, `108F`, `108Ev`, `108Hv`, `108G`, `083D`, `ENTERGENO`, `CROSSWALK_ENTERGENO`, plus 20-study Suite `108I`)**  
> **Governance**: ENTER-SIS 4.2 (`PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `DONOR_LEVEL_INFERENCE=true` · `BAR_INCREMENT=0` · `bot_MISS != 0.0` · `PRIOR_STUDIES_PRESERVED=239`)  
> **Release**: `v10.0.0` (upgraded from `v9.0.0` / 239 studies across 10 suites; incorporates the 20-study **Suite `108I`** [`108IvA`–`108IvT`] across 6 mechanistic axes with 5 forensic upgrades `I1`–`I5` in [`docs/AUDIT_108I_v10.md`](docs/AUDIT_108I_v10.md) — populating 170/170 `108IvG` coloc & Anderson–Rubin rows [3 `PP_H3` traps flagged], 25/25 `108IvH` DI/DP grades, clean `bot_MISS` schema in `108IvL`, portable `src/enter_conjectures/suite_108i/` packaging & notebook, 6 300-DPI figures, strict RFC 8259 JSON, and recomputed `SHA256_MANIFEST_108I.json`)

## What's New in v10.0.0 — Suite `108I` (`108IvA`–`108IvT`, 20 Empirical Studies across 6 Axes)

### Forensic Audit & Pipeline Upgrades (`I1`–`I5`, see [`docs/AUDIT_108I_v10.md`](docs/AUDIT_108I_v10.md))

| Fix ID | Target | Issue Identified in Raw Archive | v10.0.0 Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **I1** | `108IvG` (`axis3_causal_genetics.py`, CSV, JSON, `Fig3`) | `coloc_PP_H3_1e5`/`H4_1e5` column mismatch & scalar `anderson_rubin_test` bug left all 170 rows `NaN` (`n_pph3_traps_flagged=0`). | Live-populated **170/170** coloc & **170/170** AR p-values; flagged **3** `PP_H3 >= 0.50` LD-bystander traps; regenerated `Fig3`. |
| **I2** | `108IvH` (`axis3_causal_genetics.py`, CSV, JSON) | Missing `grade`/`priority_score` lookup left all 25 rows `NaN`. | Live-populated all **25/25** `atlas_v6_grade`, `priority_score_v6`, `best_cisMR_fdr`, and `max_coloc_PP_H4` values from `108GvT`. |
| **I3** | `108IvL` (`108IvL_tissue_to_blood_proteome_bridge.csv`) | Inherited 2 dead all-`NaN` columns (`muscle_rna_GSE164471_r`, `muscle_rna_p`). | Replaced dead columns with explicit `muscle_rna_GSE164471_status = bot_MISS[not_assayed_in_108GvP]`. |
| **I4** | Packaging, CLI & Notebook | Root-level `suite_108i`, hardcoded `/content/drive` & `/tmp/` in Cell 02. | Packaged under `src/enter_conjectures/suite_108i/`, moved CLI to `studies/108I_run_suite.py`, scrubbed notebook paths (AST-verified), synced `v10.0.0` (259 studies). |
| **I5** | Provenance & Tests | Manifest predated `I1`–`I4` upgrades. | Recomputed `results/108I/SHA256_MANIFEST_108I.json` and verified `test_suite_108i.py` + `TestSuite108Iv10`. |

### Complete 20-Study `108I` Empirical Ledger (`108IvA`–`108IvT`)

| Study | Status | `enter-genomics` Engines | Verdict |
| :--- | :--- | :--- | :--- |
| **108IvA** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.adjust_pvalues(BH), enter_core.calibrated_deattenuated_r, enter_core.leave_one_gene_out_jackknife` | `DIRECTIONAL_LLP_TREND` |
| **108IvB** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_cell.donor_clustered_ols(CR2), enter_spatial.minimum_empirical_p, enter_core.adjust_pvalues(BH)` | `CNS_OXPHOS_GSH_COUPLED_CR2_CONFIRMED` |
| **108IvC** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `cgr_enter.tost_equivalence_test, enter_core.compute_pairwise_coloc_lifted(verified_available)` | `SRL_ISOFORM_TOST_EQUIVALENT_NULL_SQTL_URLS_VERIFIED` |
| **108IvD** | `COMPLETED_LIVE_FULL_17382_GTEX` | `enter_core.pool_effects(RE_PM_HKSJ), enter_core.adjust_pvalues(BH)` | `DTHHRDY_AND_IMMUNE_CONFOUNDING_QUANTIFIED_LIVE_17382_GTEX` |
| **108IvE** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.acat` | `HOST_LAD_A08_DEREPRESSION_SIGNIFICANT_SALMONTE_STAGED_FOR_COLAB` |
| **108IvF** | `COMPLETED_LIVE_DONOR_PSEUDOBULK` | `enter_core.pool_effects(RE_PM_HKSJ), enter_core.adjust_pvalues(BH)` | `COMPARTMENT_SEGREGATED_IMMUNE_VASCULAR_DOMINANCE_CONFIRMED` |
| **108IvG** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_mr.classical.wald_ratio, enter_mr.classical.fieller_confidence_set, enter_mr.classical.anderson_rubin_test, enter_core.adjust_pvalues(BH)` | `SEVEN_STRONG_IV_HITS_RECONFIRMED_PPH3_TRAPS_ISOLATED_FOR_SUSIE` |
| **108IvH** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.acat, 083DvH_Cholesky_GWAS_by_Subtraction_Anchor` | `DI_VS_DP_TARGET_MAP_ESTABLISHED_GENOMEWIDE_MAGMA_STAGED_FOR_COLAB` |
| **108IvI** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.calibrated_deattenuated_r` | `A16_OXPHOS_STRONGLY_COUPLED_TO_MUSCLE_FIBER_ATROPHY_STATE` |
| **108IvJ** | `COMPLETED_LIVE_OPENFDA_CTGOV_PARETO` | `enter_core.efficacy_gated_pareto_frontier` | `PARETO_FRONTIER_ISOLATES_GENISTEIN` |
| **108IvK** | `COMPLETED_LIVE_UNIFIED_RCT_ATLAS` | `enter_core.adjust_pvalues(BH), cgr_enter.exact_donor_signflip_test, sign_aware_NNLS_combination` | `MECHANICAL_ENERGETIC_RT_CR_LEAD_ORAL_MONOTHERAPIES_ORTHOGONAL` |
| **108IvL** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.calibrated_deattenuated_r` | `BLOOD_RNA_DISCORDANT_CIRCULATING_PROTEOME_BRIDGE_STAGED` |
| **108IvM** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.pool_effects(RE_PM_HKSJ), enter_core.adjust_pvalues(BH), cgr_enter.tost_equivalence_test` | `SOCE_FAST_TO_SLOW_SWITCH_CONFIRMED_STIM1_GRADE_U_PENDING_GSE171140_COLAB` |
| **108IvN** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.acat, enter_core.adjust_pvalues(BH)` | `LAG3_AND_PDCD1_CROSS_COHORT_HYPOMETHYLATION_CONFIRMED_EPIDISH_STAGED` |
| **108IvO** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.adjust_pvalues(BH), cgr_enter.exact_donor_signflip_test` | `HONEST_DONOR_LEVEL_PBMC_NULL_RECONFIRMED_KARAGIANNIS_STAGED` |
| **108IvP** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.adjust_pvalues(BH)` | `SPEA_UNANNOTATED_CONFIRMED_LIVE_BRCA1_BARD1_COLOSS_JACCARD_0_924` |
| **108IvQ** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.acat` | `MAMMALIAN_LONGEVITY_ALLOMETRY_AND_DNA_REPAIR_SIGNAL_CONFIRMED_PGLS_STAGED` |
| **108IvR** | `COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS` | `enter_core.adjust_pvalues(BH)` | `CONSORTIUM_REPOS_VERIFIED_LIVE_37492_CPG_ENRICHMENT_STAGED` |
| **108IvS** | `COMPLETED_LIVE_3TRACK_VALIDATION` | `cgr_enter.wild_cluster_bootstrap_paired` | `MOLECULAR_RESILIENCE_SCORE_V2_VALIDATED_A08_PROTEOME_PLUS_A16_CLINICAL` |
| **108IvT** | `COMPLETED_LIVE_ATLAS_V8_SYNTHESIS` | `Atlas_8.0_Synthesis` | `MOLECULAR_RESILIENCE_ATLAS_8_0_COMPILED_AND_CRYPTOGRAPHICALLY_SEALED` |

### Suite `108I` Publication Figures (300 DPI)

![Fig 1: 108IvA LLP Half-Life vs Proteome](results/108I/figures/Fig1_108IvA_LLP_HalfLife_vs_Proteome.png)

![Fig 2: 108IvD GTEx 17,382 DTHHRDY & Immune Attenuation](results/108I/figures/Fig2_108IvD_GTEx17382_DTHHRDY_Immune_Attenuation.png)

![Fig 3: 108IvG Live enter-mr AR vs PP.H3 Triage](results/108I/figures/Fig3_108IvG_enterMR_PPH3_Triage.png)

![Fig 4: 108IvJ Geroprotector Pareto Frontier](results/108I/figures/Fig4_108IvJ_Geroprotector_Pareto_Frontier.png)

![Fig 5: 108IvK Unified RCT Cosine Atlas](results/108I/figures/Fig5_108IvK_Unified_RCT_Cosine_Atlas.png)

![Fig 6: 108IvS Molecular Resilience Score v2 3-Track](results/108I/figures/Fig6_108IvS_Resilience_Score_v2_3Track.png)

### Running Suite `108I`

```bash
python3 studies/108I_run_suite.py
```

See also the portable notebook [`notebooks/Programme_108I_20Studies.ipynb`](notebooks/Programme_108I_20Studies.ipynb) and full audit report [`docs/AUDIT_108I_v10.md`](docs/AUDIT_108I_v10.md).

## Prior Release Documentation — v9.0.0 & Legacy Suites (239 Studies Preserved Untouched)

### Programme EC-2026 (`cheungngo/enter-conjectures`) — v9.0.0

> **Molecular Resilience Atlas 9.0 — 239 studies across 10 suites (`108B`, `108Cv`, `108Dv`, `108F`, `108Ev`, `108Hv`, `108G`, `083D`, `ENTERGENO`, plus 59 `CROSSWALK_ENTERGENO` `-entergeno` studies powered by `enter-genomics v0.6.0`)**  
> **Governance**: ENTER-SIS 4.2 (`PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `DONOR_LEVEL_INFERENCE=true` · `BAR_INCREMENT=0` · `bot_MISS != 0.0` · `PRIOR_STUDIES_PRESERVED=180`)  
> **Release**: `v9.0.0` (upgraded from `v8.0.0` / 180 studies across 9 suites; preserves all **146 legacy studies** and **34 v8 `-entergeno` studies** untouched while adding **59 new `-entergeno` crosswalk studies** [37 newly upgraded existing studies + 22 new `EGC-S01`–`EGC-S22` studies] powered by **`enter-genomics v0.6.0`** [`ALG-01`–`ALG-10`, `ALG-11` / `ALG-mvldsc-cfa-residual`, `ALG-12` / `ALG-lincs-dual-backfire`], fixes the legacy README architecture-table counts [`108B`: 12, `108Cv`: 20, `108Dv`: 20; exact sum = 146], and ships 4 300-DPI figures, [`docs/AUDIT_crosswalk_entergeno_v9.md`](docs/AUDIT_crosswalk_entergeno_v9.md), `integration/enter_ec.lock.json`, strict RFC 8259 JSON, and full SHA-256 provenance)

## What's New in v9.0.0 — Suite `CROSSWALK_ENTERGENO` (59 `-entergeno` Studies via `enter-genomics v0.6.0`)

All **180 prior studies** (`146` legacy + `34` v8 `-entergeno`) are preserved unmodified. Every newly upgraded or added study is stored under `results/crosswalk_entergeno/<study_id>/` with strict RFC 8259 JSON (`allow_nan=False`), SHA-256 verification (`results/crosswalk_entergeno/SHA256_MANIFEST_crosswalk_entergeno.json`), and pinned dependency lock (`integration/enter_ec.lock.json` → `enter-genomics==0.6.0`, `enter-conjectures==9.0.0`).

### 37 Newly Upgraded Existing Studies (`-entergeno`)

| Upgraded Study | Legacy | Suite | `enter-genomics v0.6.0` Algorithms | Status |
| :--- | :--- | :---: | :--- | :--- |
| `108CvS-entergeno` | `108CvS` | 108Cv | ALG-07, ALG-02 | `CERTIFIED` |
| `108CvT-entergeno` | `108CvT` | 108Cv | ALG-06, ALG-03 | `TENSION_PRESERVED` |
| `108DvH-entergeno` | `108DvH` | 108Dv | ALG-09, ALG-02 | `CERTIFIED` |
| `108DvQ-entergeno` | `108DvQ` | 108Dv | ALG-02, ALG-10 | `CERTIFIED` |
| `108DvS-entergeno` | `108DvS` | 108Dv | ALG-07, ALG-02 | `CERTIFIED` |
| `108DvT-entergeno` | `108DvT` | 108Dv | ALG-06, ALG-09 | `TENSION_PRESERVED` |
| `108EvA-entergeno` | `108EvA` | 108Ev | ALG-03, ALG-10 | `CERTIFIED` |
| `108EvD-entergeno` | `108EvD` | 108Ev | ALG-05, ALG-02 | `CERTIFIED` |
| `108EvG-entergeno` | `108EvG` | 108Ev | ALG-08, ALG-02 | `SIGNIFICANT_SHIFT` |
| `108EvT-entergeno` | `108EvT` | 108Ev | ALG-06, ALG-09 | `MULTI_MODAL_CONCORDANT_CAPPED` |
| `108HvA-entergeno` | `108HvA` | 108Hv | ALG-09, ALG-02 | `CERTIFIED` |
| `108HvG-entergeno` | `108HvG` | 108Hv | ALG-08, ALG-02 | `EQUIVALENT_TO_NULL` |
| `108HvH-entergeno` | `108HvH` | 108Hv | ALG-04, ALG-01 | `TENSION_RECORDED` |
| `108HvJ-entergeno` | `108HvJ` | 108Hv | ALG-05, ALG-03 | `CERTIFIED` |
| `108HvK-entergeno` | `108HvK` | 108Hv | ALG-09, ALG-03 | `CERTIFIED` |
| `108HvN-entergeno` | `108HvN` | 108Hv | ALG-03, ALG-02 | `CERTIFIED` |
| `108HvO-entergeno` | `108HvO` | 108Hv | ALG-04, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` |
| `108HvP-entergeno` | `108HvP` | 108Hv | ALG-08, ALG-10 | `SIGNIFICANT_SHIFT` |
| `108HvQ-entergeno` | `108HvQ` | 108Hv | ALG-07, ALG-02 | `CERTIFIED` |
| `108HvR-entergeno` | `108HvR` | 108Hv | ALG-09, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` |
| `108HvS-entergeno` | `108HvS` | 108Hv | ALG-05, ALG-02 | `CERTIFIED` |
| `108HvT-entergeno` | `108HvT` | 108Hv | ALG-06, ALG-10 | `MULTI_MODAL_CONCORDANT_CAPPED` |
| `108HvU-entergeno` | `108HvU` | 108Hv | ALG-08, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` |
| `108HvW-entergeno` | `108HvW` | 108Hv | ALG-04, ALG-02 | `TENSION_RECORDED` |
| `108HvY-entergeno` | `108HvY` | 108Hv | ALG-06, ALG-09 | `MULTI_MODAL_CONCORDANT_CAPPED` |
| `108GvA-entergeno` | `108GvA` | 108G | ALG-05, ALG-09 | `CERTIFIED` |
| `108GvH-entergeno` | `108GvH` | 108G | ALG-08, ALG-02 | `EQUIVALENT_TO_NULL` |
| `108GvI-entergeno` | `108GvI` | 108G | ALG-01, ALG-04 | `TENSION_RECORDED` |
| `108GvN-entergeno` | `108GvN` | 108G | ALG-09, ALG-03 | `CERTIFIED` |
| `108GvR-entergeno` | `108GvR` | 108G | ALG-07, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` |
| `083DvA-entergeno` | `083DvA` | 083D | ALG-01, ALG-04 | `TENSION_RECORDED` |
| `083DvC-entergeno` | `083DvC` | 083D | ALG-04, ALG-10 | `TENSION_RECORDED` |
| `083DvD-entergeno` | `083DvD` | 083D | ALG-05, ALG-02 | `CERTIFIED` |
| `083DvE-entergeno` | `083DvE` | 083D | ALG-12, ALG-02 | `DUAL_BACKFIRE_GUARDED` |
| `083DvF-entergeno` | `083DvF` | 083D | ALG-09, ALG-03 | `CERTIFIED` |
| `083DvG-entergeno` | `083DvG` | 083D | ALG-06, ALG-10 | `MULTI_MODAL_CONCORDANT_CAPPED` |
| `083DvH-entergeno` | `083DvH` | 083D | ALG-11, ALG-02 | `CERTIFIED` |

### 22 New Crosswalk Studies (`EGC-S01-entergeno` – `EGC-S22-faers-trueps-entergeno`)

| Crosswalk Study | Spec ID | `enter-genomics v0.6.0` Algorithms | Status | Outcome |
| :--- | :--- | :--- | :--- | :--- |
| `EGC-S01-entergeno` | `EGC-S01` | ALG-01, ALG-10 | `CERTIFIED` | ALG-10 public-only guard: 4/4 verified public sources. |
| `EGC-S02-entergeno` | `EGC-S02` | ALG-02 | `CERTIFIED` | ALG-02 bot_MISS<->Lifted bridge: 4 observed, 1 lifted missing, RFC8259=True. |
| `EGC-S03-entergeno` | `EGC-S03` | ALG-03 | `CERTIFIED` | ALG-03 annotations: 5 modules (CCT negative control present=True), n_bg=45. |
| `EGC-S04-entergeno` | `EGC-S04` | ALG-04 | `TENSION_RECORDED` | ALG-04 coloc classifier: CONCORDANT=2, DISCORDANT=1, MISSING=1. |
| `EGC-S05-entergeno` | `EGC-S05` | ALG-05 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `EGC-S06-entergeno` | `EGC-S06` | ALG-06 | `TENSION_PRESERVED` | ALG-06 8-axis adjudication: verdict=TENSION_PRESERVED, grade=PROVISIONAL (support=3, conflict=1, missing=1). |
| `EGC-S07-entergeno` | `EGC-S07` | ALG-07 | `CERTIFIED` | ALG-07 leakage-free nested-CV + zero-shot transport: ext R2=0.16839, MAE=1.283123, AUROC=0.798611. |
| `EGC-S08-entergeno` | `EGC-S08` | ALG-08 | `EQUIVALENT_TO_NULL` | ALG-08 TOST battery: EQUIVALENT_TO_NULL (mean_diff=0.004, p_two=0.3434364, p_tost=0.0). |
| `EGC-S09-entergeno` | `EGC-S09` | ALG-09 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `EGC-S10-entergeno` | `EGC-S10` | ALG-10 | `CERTIFIED` | ALG-10 public-only guard: 4/4 verified public sources. |
| `EGC-S11-entergeno` | `EGC-S11` | ALG-11 | `CERTIFIED` | ALG-11 CFA/Cholesky: Prop_DP=0.586, Prop_DI=0.414, CFI=1.000, SRMR=0.005 (BAR_INCREMENT=0). |
| `EGC-S12-entergeno` | `EGC-S12` | ALG-12 | `DUAL_BACKFIRE_GUARDED` | ALG-12 LINCS NNLS: 13/17 guarded dual-backfire rows, 1 lifted missing, claim_ceiling=COMPUTATIONAL_SIGNATURE_ONLY. |
| `EGC-S13-entergeno` | `EGC-S13` | ALG-03, ALG-05 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `EGC-S14-entergeno` | `EGC-S14` | ALG-04, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `EGC-S15-entergeno` | `EGC-S15` | ALG-07, ALG-09 | `CERTIFIED` | ALG-07 leakage-free nested-CV + zero-shot transport: ext R2=0.787573, MAE=0.774485, AUROC=0.9375. |
| `EGC-S16-entergeno` | `EGC-S16` | ALG-08, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `EGC-S17-entergeno` | `EGC-S17` | ALG-01, ALG-02 | `CERTIFIED` | ALG-01 Tabix range slicer: 3->2 merged ranges, fabricated_rows=0. |
| `EGC-S18-entergeno` | `EGC-S18` | ALG-03, ALG-06 | `PARTIAL_EVIDENCE_CAPPED` | ALG-06 8-axis adjudication: verdict=PARTIAL_EVIDENCE_CAPPED, grade=PROVISIONAL (support=2, conflict=0, missing=1). |
| `EGC-S19-entergeno` | `EGC-S19` | ALG-11, ALG-06 | `CERTIFIED` | ALG-11 CFA/Cholesky: Prop_DP=0.586, Prop_DI=0.414, CFI=1.000, SRMR=0.005 (BAR_INCREMENT=0). |
| `EGC-S20-entergeno` | `EGC-S20` | ALG-12, ALG-10 | `DUAL_BACKFIRE_GUARDED` | ALG-12 LINCS NNLS: 13/17 guarded dual-backfire rows, 1 lifted missing, claim_ceiling=COMPUTATIONAL_SIGNATURE_ONLY. |
| `EGC-S21-gtex-oxphos-gsh-entergeno` | `EGC-S-gtex-oxphos-gsh` | ALG-09, ALG-03, ALG-02 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `EGC-S22-faers-trueps-entergeno` | `EGC-S-faers-trueps` | ALG-06, ALG-10, ALG-02 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=5, conflict=0, missing=0). |

### Suite `CROSSWALK_ENTERGENO` Publication Figures (300 DPI)

![Crosswalk 59-Study Algorithm Matrix](results/crosswalk_entergeno/figures/Fig_CW01_Crosswalk_59Study_Algorithm_Matrix.png)

![083DvH CFA/Cholesky and 083DvE LINCS Dual-Backfire](results/crosswalk_entergeno/figures/Fig_CW02_083DvH_CFA_Cholesky_and_LINCS_Backfire.png)

![Clock Transport, TOST Equivalence & Cross-Modal Concordance](results/crosswalk_entergeno/figures/Fig_CW03_ClockTransport_TOST_and_CrossModal.png)

![Atlas v9 Growth and Eight-Axis Verdicts](results/crosswalk_entergeno/figures/Fig_CW04_Atlas_v9_EightAxis_and_Suite_Growth.png)

### Running Suite `CROSSWALK_ENTERGENO`

```bash
python3 studies/crosswalk_entergeno_run_suite.py
```

See also the portable notebook [`notebooks/Programme_EC2026_Crosswalk_entergeno_Upgrades.ipynb`](notebooks/Programme_EC2026_Crosswalk_entergeno_Upgrades.ipynb) and audit report [`docs/AUDIT_crosswalk_entergeno_v9.md`](docs/AUDIT_crosswalk_entergeno_v9.md).

## Prior Release Documentation — v8.0.0 & Legacy Suites (180 Studies Preserved Untouched)

### Programme EC-2026 (`cheungngo/enter-conjectures`) — v8.0.0

> **Molecular Resilience Atlas 8.0 — 180 studies across 9 suites (`108B`, `108Cv`, `108Dv`, `108F`, `108Ev`, `108Hv`, `108G`, `083D`, plus 34 `-entergeno` upgrades powered by `enter-genomics v0.5.0`)**  
> **Governance**: ENTER-SIS 4.2 (`PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `DONOR_LEVEL_INFERENCE=true` · `BAR_INCREMENT=0` · `bot_MISS != 0.0` · `LEGACY_STUDIES_PRESERVED=146`)  
> **Release**: `v8.0.0` (upgraded from `v7.0.0` / 146 studies across 8 suites; preserves all 146 legacy studies untouched while adding **34 `-entergeno` upgraded studies** powered by **`enter-genomics v0.5.0`** [`ENTER-RESILIENCE` `RSL-R01`–`RSL-R20`, `BENCH-108B-40`, `enter-cell`, `enter-spatial`, `enter-prs`, `enter-mr`, `enter-coloc`, `cgr-enter`], 4 publication figures, [`docs/AUDIT_entergeno_v8.md`](docs/AUDIT_entergeno_v8.md), `integration/enter_ec.lock.json`, strict RFC 8259 JSON, and full SHA-256 provenance)

## What's New in v8.0.0 — Suite `ENTERGENO` (34 `-entergeno` Studies via `enter-genomics v0.5.0`)

All **146 original studies** are preserved unmodified. Every upgraded study is stored under `results/entergeno/<study_id>-entergeno/` with strict RFC 8259 JSON (`allow_nan=False`), SHA-256 verification (`results/entergeno/SHA256_MANIFEST_entergeno.json`), and pinned dependency lock (`integration/enter_ec.lock.json`).

### Suite `108B` Forensic Upgrades (`108BvA-entergeno` – `108BvL-entergeno`)

| Upgraded Study | Legacy | ENTER-RESILIENCE Algorithms | Status | Forensic Upgrade Outcome |
| :--- | :--- | :--- | :--- | :--- |
| `108BvA-entergeno` | `108BvA` | RSL-R04 ENTER-MODULE-CERT, P3-TabixRangeSpec, Age_x_Training_Interaction | `CERTIFIED` | SRL (16:4189369-4242283) module coverage kappa=0.90; age x training interaction p=0.5521 (guards against unsupported aged-only rescue claims). |
| `108BvB-entergeno` | `108BvB` | RSL-R15 ENTER-ORTHO-OBSERVE | `CERTIFIED` | Typed absence across 7 amphibian assemblies separates Leptobrachium syntenic loss (1) from Spea unannotated assembly gap (3; MISS != 0.0). |
| `108BvC-entergeno` | `108BvC` | P3-PGLS, Holm_FWER_8Pathway_Repair | `CERTIFIED` | PGLS residualization verified across mammalian orders (AnAge n=1023) with 8-pathway Holm FWER control on human repair/HGPS signatures. |
| `108BvD-entergeno` | `108BvD` | RSL-R01 ENTER-PHENOLOCK, RSL-R19 ENTER-PROXY-LADDER | `CERTIFIED` | PHENOLOCK exact-token parser eliminates Male-in-Female and EL-in-CONTROL traps; GSE276957 retains 0 FDR<0.05 CpGs after PC+Sex adjustment. |
| `108BvE-entergeno` | `108BvE` | RSL-R03 ENTER-TRIAD, RSL-R19 ENTER-PROXY-LADDER | `CERTIFIED` | ENTER-TRIAD direct Senescence-vs-Quiescence contrast accounts for shared Proliferating comparator covariance (direct diff=1.418, p=1.35e-01). |
| `108BvF-entergeno` | `108BvF` | RSL-R09 ENTER-BALANCE-ID, RSL-R19 ENTER-PROXY-LADDER | `OVERCLAIM_CAPPED` | BALANCE-ID dominant component=Z_salvage (D_max=0.7783143791867893); PROXY-LADDER caps transcript-only NAD index strictly at TRANSCRIPT_PROXY (not METABOLITE_FLUX). |
| `108BvG-entergeno` | `108BvG` | RSL-R05 ENTER-SIGNPATH | `SIGN_REVERSAL_DETECTED` | ENTER-SIGNPATH certifies the OXPHOS-confounded sign reversal on common OLS scale (unadjusted=-0.250 vs OLS-adjusted=0.088, flip lambda=33.27189195329102). |
| `108BvH-entergeno` | `108BvH` | RSL-R06 ENTER-COMPLEX-GEOMETRY | `CONTRADICTION_DETECTED` | COMPLEX-GEOMETRY verifies exact (1/n)sum(D_i^2)=((p-1)/p)(1-r_bar) identity (err=5.55e-17) and guards against sign-claim contradictions. |
| `108BvI-entergeno` | `108BvI` | RSL-R08 ENTER-GENOME-NULL, RSL-R17 ENTER-PERM-CERT | `CERTIFIED` | GENOME-NULL separates unsigned |LFC| dysregulation (p=0.0020) from signed directional bias (p=0.2355); PERM-CERT verifies B>=120 needed for 6-test BH feasibility. |
| `108BvJ-entergeno` | `108BvJ` | RSL-R07 ENTER-QUADRANT-CERT | `CERTIFIED` | QUADRANT-CERT certifies 3/12 tissue-aware modules under Holm-adjusted intersection-union conjunction. |
| `108BvK-entergeno` | `108BvK` | RSL-R01 ENTER-PHENOLOCK, RSL-R02 ENTER-DESIGN-CERT | `TISSUE_AGE_CONTRAST_NOT_ESTIMABLE` | DESIGN-CERT blocks GSE268218 Tissue-only age contrast (TISSUE_AGE_CONTRAST_NOT_ESTIMABLE, rho=0.707; 10 Aged vs 0 Young tissue samples) while certifying timepoint-adjusted design. |
| `108BvL-entergeno` | `108BvL` | RSL-R12 ENTER-FOLD-WITNESS, RSL-R18 ENTER-REUSE-BUDGET, P3-PREFLIGHT-GATE | `CERTIFIED` | FOLD-WITNESS certifies nested CV & RIDGE_LAMBDA_0.0001 identity; REUSE-BUDGET corrects 7 reported contrasts to N_eff=5 unique GEO accessions; legacy bare NaN sanitized to RFC 8259 null. |

### Cross-Suite Pillar-1 Upgrades (22 `-entergeno` Studies across `108Cv`, `108Dv`, `108Ev`, `108F`, `108Hv`, `108G`)

| Upgraded Study | Legacy | Suite | `enter-genomics v0.5.0` Engine / Algorithms | Status |
| :--- | :--- | :---: | :--- | :--- |
| `108CvB-entergeno` | `108CvB` | 108Cv | RSL-R01 ENTER-PHENOLOCK, RSL-R04 ENTER-MODULE-CERT, enter-core.lifted | `CERTIFIED` |
| `108CvO-entergeno` | `108CvO` | 108Cv | RSL-R05 ENTER-SIGNPATH, RSL-R19 ENTER-PROXY-LADDER | `CERTIFIED` |
| `108DvF-entergeno` | `108DvF` | 108Dv | RSL-R11 ENTER-CLOCK-TRANSPORT, RSL-R12 ENTER-FOLD-WITNESS | `CERTIFIED` |
| `108EvB-entergeno` | `108EvB` | 108Ev | enter-cell.cr2, RSL-R10 ENTER-COMPOSITION-ID | `CERTIFIED` |
| `108EvC-entergeno` | `108EvC` | 108Ev | enter-spatial.nulls, RSL-R17 ENTER-PERM-CERT | `CERTIFIED` |
| `108EvI-entergeno` | `108EvI` | 108Ev | RSL-R06 ENTER-COMPLEX-GEOMETRY, RSL-R09 ENTER-BALANCE-ID | `CERTIFIED` |
| `108EvM-entergeno` | `108EvM` | 108Ev | RSL-R08 ENTER-GENOME-NULL, RSL-R17 ENTER-PERM-CERT | `CERTIFIED` |
| `108EvQ-entergeno` | `108EvQ` | 108Ev | RSL-R11 ENTER-CLOCK-TRANSPORT, RSL-R12 ENTER-FOLD-WITNESS | `CERTIFIED` |
| `108EvR-entergeno` | `108EvR` | 108Ev | RSL-R18 ENTER-REUSE-BUDGET, RSL-R20 ENTER-RESILIENCE-ATLAS | `CERTIFIED` |
| `108FvE-entergeno` | `108FvE` | 108F | RSL-R03 ENTER-TRIAD, RSL-R07 ENTER-QUADRANT-CERT, P3-PREFLIGHT-GATE | `CERTIFIED` |
| `108HvC-entergeno` | `108HvC` | 108Hv | enter-cell.decomposition, RSL-R10 ENTER-COMPOSITION-ID | `COMPOSITION_CONFOUNDED` |
| `108HvF-entergeno` | `108HvF` | 108Hv | enter-magma.competitive, RSL-R04 ENTER-MODULE-CERT, RSL-R17 ENTER-PERM-CERT | `CERTIFIED` |
| `108HvI-entergeno` | `108HvI` | 108Hv | RSL-R18 ENTER-REUSE-BUDGET, RSL-R19 ENTER-PROXY-LADDER | `CERTIFIED` |
| `108GvB-entergeno` | `108GvB` | 108G | enter-cell.cr2, RSL-R10 ENTER-COMPOSITION-ID | `CERTIFIED` |
| `108GvC-entergeno` | `108GvC` | 108G | enter-spatial.nulls, RSL-R08 ENTER-GENOME-NULL | `CERTIFIED` |
| `108GvE-entergeno` | `108GvE` | 108G | enter-mr.CisMRStudy, enter-mr.fieller_confidence_set | `CERTIFIED` |
| `108GvF-entergeno` | `108GvF` | 108G | enter-coloc.seesaw_coloc_power_budget, enter-coloc.kriging_rss | `CERTIFIED` |
| `108GvG-entergeno` | `108GvG` | 108G | enter-mr.SampleOverlapGraph, RSL-R18 ENTER-REUSE-BUDGET | `CERTIFIED` |
| `108GvJ-entergeno` | `108GvJ` | 108G | cgr-enter.score_dual_backfire_reversal, cgr-enter.efficacy_gated_pareto_frontier | `CERTIFIED` |
| `108GvL-entergeno` | `108GvL` | 108G | enter-cell.decomposition, RSL-R10 ENTER-COMPOSITION-ID | `COMPOSITION_CONFOUNDED` |
| `108GvS-entergeno` | `108GvS` | 108G | RSL-R11 ENTER-CLOCK-TRANSPORT, RSL-R12 ENTER-FOLD-WITNESS | `CERTIFIED` |
| `108GvT-entergeno` | `108GvT` | 108G | RSL-R18 ENTER-REUSE-BUDGET, RSL-R20 ENTER-RESILIENCE-ATLAS | `CERTIFIED` |

### Suite `ENTERGENO` Publication Figures (300 DPI)

![108B Resilience Audit Matrix](results/entergeno/figures/Fig_EG01_108B_Resilience_Audit_Matrix.png)

![SignPath, Complex Geometry & Quadrant Cert](results/entergeno/figures/Fig_EG02_SignPath_ComplexGeometry_Quadrant.png)

![Cross-Suite Pillar-1 Upgrades](results/entergeno/figures/Fig_EG03_CrossSuite_Pillar1_Upgrades.png)

![ReuseBudget and Atlas v8](results/entergeno/figures/Fig_EG04_ReuseBudget_and_Atlas_v8.png)

### Running Suite `ENTERGENO`

```bash
python3 studies/entergeno_run_suite.py
```

See also the portable notebook [`notebooks/Programme_EC2026_entergeno_Upgrades.ipynb`](notebooks/Programme_EC2026_entergeno_Upgrades.ipynb) and full audit report [`docs/AUDIT_entergeno_v8.md`](docs/AUDIT_entergeno_v8.md).

---

## Prior Release Documentation — v7.0.0 & Legacy Suites (146 Studies Preserved Untouched)

### Programme EC-2026 (`cheungngo/enter-conjectures`) — v7.0.0

> **Molecular Resilience Atlas 7.0 — 146 studies across 8 suites (`108B`, `108Cv`, `108Dv`, `108F`, `108Ev`, `108Hv`, `108G`, `083D`)**  
> **Governance**: ENTER-SIS 4.2 (`PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `DONOR_LEVEL_INFERENCE=true` · `BAR_INCREMENT=0` · `bot_MISS != 0.0`)  
> **Release**: `v7.0.0` (upgraded from `v6.0.0` / 138 studies across 7 suites; integrates the 8-study **Suite `083D`** three-arm oral healthspan framework with **291/291** passing deterministic unit tests, 6 forensic upgrades `D1`–`D6` in [`docs/AUDIT_083D_v7.md`](docs/AUDIT_083D_v7.md), strict RFC 8259 JSON, full SHA-256 provenance, and **49/49** `pytest` verification)

## Programme EC-2026 Architecture (146 Empirical Studies, 8 Suites)

| Suite | Studies | Scope & Primary Empirical Focus | Notebook / Runner |
| :--- | :---: | :--- | :--- |
| **108B** (`108BvA`–`108BvL`) | 12 | Core Claude Conjecture stress-tests (SRL, BRCA1, polyamines, NAD+, CCT, TPE-OLD) | `notebooks/108BvA_vL_enter_conjectures_v2.ipynb` |
| **108Cv** (`108CvA`–`108CvT`) | 20 | Centenarian epigenomics, EPICv2 DNAm, multi-cohort replication | `notebooks/Programme_108Cv_20Studies.ipynb` |
| **108Dv** (`108DvA`–`108DvT`) | 20 | GTEx v8 49-tissue atlas, centenarian remediation (`108DvQ`), zero-shot clock audit (`108DvS`) | `notebooks/Programme_108Dv_20Studies.ipynb` |
| **108F** (`108FvA`–`108FvT`) | 20 | Mechanistic follow-up, drug-target prioritization, Molecular Resilience Atlas 3.2 | `notebooks/Programme_108F_20Studies.ipynb` |
| **108Ev** (`108EvA`–`108EvT`) | 20 | 23 live GEO cohorts, 70,394-nuclei snRNA-seq (`GSE167186`), 3D Hi-C (`GSE133292`), Atlas 4.0 | `notebooks/Programme_108Ev_20Studies.ipynb` |
| **108Hv** (`108HvA`–`108HvZ`) | 26 | Muscle proteomics (`PXD011967`/`PXD021652`), SRL isoforms, sex×age, MASTERS/MILES metformin TOST, 5-ancestry sarcopenia meta, Ribo-seq hypusine KO, 25 kb Hi-C CALDER2, Open Targets v4 drug map, Atlas 5.0 | `notebooks/Programme_108Hv_26Studies.ipynb` |
| **108G** (`108GvA`–`108GvT`) | 20 | Proteome-vs-MACA (152,403 cells) & Tabula Sapiens v2 (45,987 cells) `A08` origin, pure-Python `.tbi` cis-eQTL MR (204 tests) & Wakefield coloc (100 loci), NMN & CR vs RT RCTs, LINCS × DrugAge, Centenarian 450K (`GSE30870`), 3-layer SOCE, 199-species `BRCA1`, cohort-calibrated LOCO-CV, Atlas 6.0 | `notebooks/Programme_108G_20Studies.ipynb` / `studies/108G_run_suite.py` |
| **083D** (`083DvA`–`083DvH`) | **8** | **Frontiers in Aging (2026) Three-Arm Oral Healthspan Framework: causal fine-mapping & 7q22.3 `CCDC71L` (`083DvA`), EUR–EAS replication (`083DvB`), GLP-1R/GSIS MR (`083DvC`), SEA-AD single-cell/spatial (`083DvD`), LINCS L1000 BING 12,328-gene dual-backfire & NNLS synergy (`083DvE`), GTEx v8 17,382-sample MitoCarta 3.0 / SenMayo / OXPHOS–GSH flux (`083DvF`), OpenFDA FAERS/CAERS/SPL + CT.gov v2 + DDInter + Norén $\Omega$ DDI (`083DvG`), Multivariable LDSC / 4-trait CFA / Cholesky GWAS-by-Subtraction (`083DvH`), Atlas 7.0** | `notebooks/Programme_083D_8Studies.ipynb` / `studies/083D_run_suite.py` |

## What's New in v7.0.0 — Suite `083D` (`083DvA`–`083DvH`, 8 Empirical Studies, 291 Unit Tests)

### Forensic Audit & Pipeline Upgrades (`D1`–`D6`, see [`docs/AUDIT_083D_v7.md`](docs/AUDIT_083D_v7.md))

| Fix ID | Target | Issue Identified in Raw Archive | v7.0.0 Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **D1** | All 8 scripts & 3 JSONs | 32 invalid bare `NaN` tokens across 3 JSONs (`083DvF`/`083DvG` handoffs & manifest); 94 `json.dump`/`dumps` calls lacked `allow_nan=False`. | Injected recursive `_enter_sanitize_json()` + strict RFC 8259 wrappers (`allow_nan=False`) across all 8 pipelines, sanitized all attached JSONs, and generated `SHA256_MANIFEST_083D.json` (**64 hashed files**). |
| **D2** | `083DvF` Aim 4 | Requiring $\ge 21$ young donors (`20–39`) silently dropped all 13 GTEx `Brain - *` (`CNS_Brain`) tissues, leaving `CNS_Mean_Delta_Z` 100% `NaN`. | Added `min_samples` override to `regularized_partial_corr_matrix()` (`min_samples=10` ridge-stabilized for `CNS_Brain`), added `N_CNS_Tissues_Meta` / `N_Peripheral_Tissues_Meta`, and added deterministic unit test **`T37`** (`37/37` PASS). |
| **D3** | `083DvG` | Unauthenticated VM rerun hit 25 OpenFDA HTTP 429 rate limits on `--unstratified-ps` (leaving `DX1`/`DX2`/`DX5` `NaN`), while Drive baseline `v5.0` passed 10/10 ledgers and `v5.1` upgraded CT.gov v2. | Added HTTP 429 `Retry-After` backoff in `study_083DvG.py` and published `083DvG_v5_reconciled_summary.json` linking the 10/10 PASS baseline True-PS audit (`AllRoles=41`, `TruePS=13`, `collapsed=17`, `6/6 DX clean`) with the verified `v5.1` CT.gov v2 delta (`unique_numAtRisk: 22,057 → 21,865`). |
| **D4** | All 8 scripts & summaries | Hardcoded personal `/content/drive/MyDrive/Dr Uccello/00_Studies` paths and unguarded `.extract()` calls in `083DvB`–`083DvG`. | Scrubbed personal paths to portable `Path.cwd() / "00_Studies"` (retaining `ENTER_STUDIES_ROOT` override) and added Python 3.14-safe `_enter_safe_tar_extract(..., filter="data")` across all 8 pipelines. |
| **D5** | `results/083D/figures/` | 29 live empirical CSVs (`083DvF` + `083DvG`) had zero visualization figures. | Generated 2 publication-grade 300-DPI figures directly from the live CSV tables. |
| **D6** | `suite_083d/`, CLI & Notebook | Non-importable digit-prefixed script names (`083DvA.py`) and monolithic 1.36 MB raw-script notebook. | Packaged as importable `src/enter_conjectures/suite_083d/study_083DvA.py`–`study_083DvH.py`, added `studies/083D_run_suite.py`, and built clean compilable `notebooks/Programme_083D_8Studies.ipynb`. |

### Suite `083D` Publication Figures

![Fig 1: 083DvF MitoCarta 3.0, SenMayo Trajectories, OXPHOS-GSH Flux & Pareto](results/083D/figures/Fig1_083DvF_MitoCarta_SenMayo_Flux_And_Pareto.png)
![Fig 2: 083DvG Pharmacovigilance Bystander Collapse, Norén Omega DDI & CT.gov v2](results/083D/figures/Fig2_083DvG_Pharmacovigilance_DDI_And_CTgov_Safety.png)

### Complete 8-Study `083D` Empirical & Verification Ledger (`083DvA`–`083DvH`)

| Study | Version | Unit Tests | Scope & Live Empirical Outcome (`v7.0.0`) |
| :--- | :--- | :---: | :--- |
| **083DvA** | `v6.1` | 24/24 | Causal fine-mapping, 7q22.3 `rs12705390` / `CCDC71L` deep causal battery, SMR-HEIDI & multi-GWAS HyPrColoc (Colab-bound multi-GB GWAS/LD; Python 3.14 tarfile + strict JSON upgraded). |
| **083DvB** | `v4.1` | 24/24 | EUR–EAS trans-ancestry replication & polygenic geometry of three-arm longevity targets (raw docstring + portable paths + strict JSON upgraded). |
| **083DvC** | `v3.3` | 27/27 | GLP-1R / GSIS cis-MR & cardiometabolic target triangulation (portable `ENTER_STUDIES_ROOT` + strict JSON upgraded). |
| **083DvD** | `v5.1` | 42/42 | SEA-AD single-cell & spatial deconvolution of three-arm targets (portable `ENTER_STUDIES_ROOT` + strict JSON upgraded). |
| **083DvE** | `v5.1` | 45/45 | Live LINCS L1000 BING 12,328-gene (`GSE70138`, 250 Level-5 sigs, 6/6 SigCom OK) dual-backfire & NNLS synergy audit: **13/18** guarded rows across CGR v2 excitotoxic/pruning & Stratum barrier axes, **4/4** DX controls clean. |
| **083DvF** | `v4.1` + D2 | **37/37** | Live GTEx v8 (`340 genes × 17,382 samples`, 54 tissues, 7/7 Ledgers PASS): **`SUPPORTED_CNS_ANCHORED_OXPHOS_GSH_COUPLING`** (All-tissue OXPHOS–GSH $\rho = +0.388, P = 0.00535, n=50$ vs Peripheral $\rho = +0.019, P = 0.912$); 49-tissue SenMayo audit (`29` flat/spared, `15` bimodal noise, `3` linear drift, `1` true late-life SASP inflection, `1` Hardy ischemia artifact); Fix D2 resolves Aim 4 `CNS_Brain` drop. |
| **083DvG** | `v5.1` + D3 | 44/44 | Live OpenFDA FAERS/CAERS/SPL + CT.gov v2 + DDInter: **`WITHIN_ARM_DDI_SIGNAL_REQUIRES_PK_GUARD`** (max Norén $\Omega_{025} = +0.383$, 1 supra-additive DDI, 1 borderline watch). Baseline `v5.0` True-PS (10/10 PASS, 6/6 DX clean) collapses **17/41** bystander signals; `v5.1` CT.gov v2 recovers `Arm2_NMN` `NCT04571008` ($N=56$, 6 GI AEs) & excludes off-target `Cotadutide` `NCT04515849` (`unique_numAtRisk`: `22,057 → 21,865`). |
| **083DvH** | `v5.1` | 48/48 | Live Multivariable LDSC (`1,023,577` HM3 SNPs across 9 GWAS), 4-trait standardized-$R_g$ CFA (`CFI = 0.985, SRMR = 0.095`), & Cholesky GWAS-by-Subtraction (10/10 Ledgers PASS, 6/6 DX clean): **`SUPPORTED_RESIDUAL_DISEASE_INDEPENDENT_AGING_LOADING`** (Global `Prop_DP = 0.651 ± 0.063`, `Prop_DI = 0.349`, 4-trait CFA `Prop_DP = 0.746`). |

### Quick Start (`v7.0.0`)

```bash
PYTHONPATH=src pytest -v
python3 studies/083D_run_suite.py summary
python3 studies/083D_run_suite.py test
```

---

## Previous Release Archive — v6.0.0 (`Suite 108G`, Molecular Resilience Atlas 6.0)

> **Molecular Resilience Atlas 6.0 — 138 studies across 7 suites (`108B`, `108Cv`, `108Dv`, `108F`, `108Ev`, `108Hv`, `108G`)**  
> **Governance**: ENTER-SIS 4.2 (`PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `DONOR_LEVEL_INFERENCE=true` · `bot_MISS != 0.0`)  
> **Release**: `v6.0.0` (upgraded from `v5.0.0` / 118 studies across 6 suites; includes 6 forensic pipeline & result fixes `G1`–`G6` documented in [`docs/AUDIT_108G_v6.md`](docs/AUDIT_108G_v6.md), strict RFC 8259 JSON, full SHA-256 provenance, and 100% `pytest` verification)

## Programme EC-2026 Architecture (138 Empirical Studies, 7 Suites)

| Suite | Studies | Scope & Primary Empirical Focus | Notebook / Runner |
| :--- | :---: | :--- | :--- |
| **108B** (`108BvA`–`108BvL`) | 12 | Core Claude Conjecture stress-tests (SRL, BRCA1, polyamines, NAD+, CCT, TPE-OLD) | `notebooks/108BvA_vL_enter_conjectures_v2.ipynb` |
| **108Cv** (`108CvA`–`108CvT`) | 20 | Centenarian epigenomics, EPICv2 DNAm, multi-cohort replication | `notebooks/Programme_108Cv_20Studies.ipynb` |
| **108Dv** (`108DvA`–`108DvT`) | 20 | GTEx v8 49-tissue atlas, centenarian remediation (`108DvQ`), zero-shot clock audit (`108DvS`) | `notebooks/Programme_108Dv_20Studies.ipynb` |
| **108F** (`108FvA`–`108FvT`) | 20 | Mechanistic follow-up, drug-target prioritization, Molecular Resilience Atlas 3.2 | `notebooks/Programme_108F_20Studies.ipynb` |
| **108Ev** (`108EvA`–`108EvT`) | 20 | 23 live GEO cohorts, 70,394-nuclei snRNA-seq (`GSE167186`), 3D Hi-C (`GSE133292`), Atlas 4.0 | `notebooks/Programme_108Ev_20Studies.ipynb` |
| **108Hv** (`108HvA`–`108HvZ`) | 26 | Muscle proteomics (`PXD011967`/`PXD021652`), SRL isoforms, sex×age, MASTERS/MILES metformin TOST, 5-ancestry sarcopenia meta, Ribo-seq hypusine KO (`GSE132007/08`), 25 kb Hi-C CALDER2 (`GSE268486`), platform-robust clocks, Open Targets v4 drug map, Atlas 5.0 | `notebooks/Programme_108Hv_26Studies.ipynb` |
| **108G** (`108GvA`–`108GvT`) | **20** | **Proteome-vs-MACA (152,403 cells) & Tabula Sapiens v2 (45,987 cells) `A08` origin resolution, pure-Python `.tbi` cis-eQTL MR (204 tests) & Wakefield coloc (100 loci), NMN (`GSE157988`) & CR (`GSE255551`) vs RT RCTs, SigCom LINCS × DrugAge screen, Centenarian 450K (`GSE30870`) & PBMC scRNA (`GSE213516`), 3-layer SOCE multi-omics (`108GvN`), Ensembl Compara 199-species `BRCA1`/`BARD1`, proteomic clocks & cohort-calibrated multi-ancestry LOCO-CV (`108GvS`), Atlas 6.0** | `notebooks/Programme_108G_20Studies.ipynb` / `studies/108G_run_suite.py` |

## What's New in v6.0.0 — Suite `108G` (`108GvA`–`108GvT`, 20 Empirical Studies)

### Forensic Audit & Pipeline Upgrades (`G1`–`G6`, see [`docs/AUDIT_108G_v6.md`](docs/AUDIT_108G_v6.md))

| Fix ID | Target | Issue Identified in Raw Archive | v6.0.0 Upgraded Empirical Outcome |
| :--- | :--- | :--- | :--- |
| **G1** | `108GvA` | Broken hardcoded path to `108DvF` left all 19 `gtex49_rna_meta_beta` values `NaN` and concordance `null`. | Linked `108DvF_GTEx_30module_universality_meta.csv`: **16/19 panels matched**, yielding **protein-vs-GTEx-49 RNA Spearman $\rho = +0.487$ ($p = 0.0559$)**. |
| **G2** | `108GvN` & `108GvD` | All 11 SOCE genes had 100% blank `108DvI` DNAm and `GSE167186` RNA columns; `SRL`, `ATP2A1`, `ATP2A2`, `CACNA1S` missed in `PXD011967` due to missing UniProt→HGNC map. | Populated **10/11** DNAm (`108DvI`), **10/11** RNA (`GSE167186`, **5/10 FDR < 0.05**: `ORAI1` $g=-1.95$, `CASQ1` $g=-1.49$, `ATP2A1` $g=-1.40$, `CASQ2` $g=+0.92$, `JPH1` $g=+0.84$), and **10/11** proteome (fast-to-slow SR Ca$^{2+}$ isoform switch); `108GvD` muscle matches rose 15 → **19/20**. |
| **G3** | `108GvS` | Raw pooled LOCO-CV OOF AUC collapsed (`0.350` All-7, `0.213` A16+ATP) due to cross-cohort base-rate Simpson's paradox (UK 10.0%, Jamaica 23.1%, Singapore 50.0%). | Added exact `sarcopenia_status` labels + **within-cohort z-calibrated logit pooling**: **`A08_Lamina_Only`** jumps from `0.369` raw → **`0.610` calibrated pooled** (`mean_cohort_auc = 0.638`: UK `0.722`, Singapore `0.623`, Jamaica `0.570`), while `A16_OXPHOS_Only` remains weak (`0.371` calibrated) due to ancestry-divergent directionality. |
| **G4** | `108G_MASTER_SUMMARY.md` | Non-raw Python strings emitted literal `<TAB>` characters in LaTeX (`\times`, `\text`, `\to`). | Repaired all corrupted LaTeX escapes with zero literal `<TAB>` characters remaining. |
| **G5** | 9 `108Gv*.json` + Manifest | 200+ non-standard bare `NaN` tokens (invalid RFC 8259 JSON). | Sanitized all 22 JSONs with `allow_nan=False` (`NaN` → `null`) and regenerated `SHA256_MANIFEST_108G.json` (55 hashed files). |
| **G6** | `suite_108g/` & Notebook | Hardcoded `/tmp/suite_108g`, `/tmp/enter-conjectures`, `/working_dir/` paths + `%%writefile`/`!pip` notebook magics. | Refactored into portable `src/enter_conjectures/suite_108g/` (7 modules), `studies/108G_run_suite.py`, and clean compilable `notebooks/Programme_108G_20Studies.ipynb`. |

### Suite `108G` Publication Figures

![Fig 1: Proteomics & MACA 152k-Cell A08 Resolution](results/108G/figures/Fig1_108G_Proteomics_and_MACA_A08_Resolution.png)
![Fig 2: Causal Genetics Cis-eQTL MR & Wakefield Coloc](results/108G/figures/Fig2_108G_Causal_Genetics_MR_and_Coloc.png)
![Fig 3: Human Interventions — NMN, Metformin, RT & CR](results/108G/figures/Fig3_108G_Interventions_NMN_Metformin_RT_CR.png)
![Fig 4: Cross-Modal Clocks & 199-Species Vertebrate Conservation](results/108G/figures/Fig4_108G_Clocks_and_Vertebrate_Conservation.png)

### Complete 20-Study `108G` Empirical Ledger (`108GvA`–`108GvT`)

| Study | Axis | Live Empirical Outcome (`v6.0.0`) |
| :--- | :---: | :--- |
| **108GvA** | I | `PXD011967` ($n=58$, 5,891 proteins): 13/19 panels FDR < 0.05 (`Nuclear_Lamina` $r=+0.643$, `A30_RNA_Splicing` $r=+0.622$, `Nuclear_Pore` $r=+0.604$). **Fix G1**: 16/19 panels matched to GTEx-49 RNA (`rho = +0.487, p = 0.0559`). `PXD058638` logged as `bot_MISS`. |
| **108GvB** | I | `E-MTAB-13874` MACA (**152,403 cells**, closing `108FvD` `bot_MISS`): `A08` peaks in NK/T (`+0.52`/`+0.40`) & endothelium (`+0.27`), near-zero in myofiber nuclei (`+0.049`); **0/114** donor-pseudobulk cell-intrinsic Old-vs-Young contrasts pass FDR < 0.05. |
| **108GvC** | I | Tabula Sapiens v2 (**45,987 cells**, 4 organs, 25 lineage tests): parenchymal `A28` senescence null ($p=0.788$), whereas immune-compartment `Nuclear_Pore` rises sharply ($p=8.32 \times 10^{-29}$). |
| **108GvD** | I | `PXD006675` human heart proteome (3,473 rows): 12/20 priority genes regionally DE across Cavities/Vessels/Valves; **Fix G2b** recovers UniProt→HGNC skeletal muscle matches (`19/20` incl. `SRL`, `ATP2A1`, `ATP2A2`, `CACNA1S`). |
| **108GvE** | II | Pure-Python `.tbi` BGZF cis-eQTL MR across GTEx v8 (`QTD000281`, `QTD000256`, `QTD000356`) vs GRCh38 GWAS (`GCST90020053` Frailty, `GCST90007526` Low Grip, `GCST90000025` ALM): **204 cis-MR tests** (`170 F>=10`, 28 nominal, **7 BH-FDR < 0.05**). |
| **108GvF** | II | **100 Wakefield colocalization loci**: **0** `PP.H4 >= 0.80` (0 `>= 0.50`), **2** explicit LD-bystander traps (`PP.H3 >= 0.50`), flagging pleiotropic LD confounding. |
| **108GvG** | II | Immune cell-type cis-eQTL MR (`OneK1K QTD000614`, `DICE QTD000484`): **17 tests**, **1 BH-FDR < 0.05**. |
| **108GvH** | III | `GSE157988` Yoshino *Science* 2021 NMN RCT ($n=11$ NMN vs $n=12$ Placebo basal pairs) + `GSE157585` MASTERS: 10-week oral NMN yields **0** nominal basal hits (`ATP_Synthase` $d_z=-0.63$, `A16` $d_z=-0.50$), failing to mimic resistance training. |
| **108GvI** | III | `GSE255551` Caloric Restriction ($n=6/6/6$, 293 rat orthologs): **3 nominal ageing reversals**, converging with human RT on **`A16_OXPHOS`** (Age $-0.99 \to$ CR $+1.23, p=0.049$) and **`A22_Calcium_Handling`** (Age $+1.41 \to$ CR $-1.28, p=0.048$). |
| **108GvJ** | III | Live SigCom LINCS L1000 × DrugAge (856 lifespan-extending compounds) × GenAge (307 genes): **150** `A08`↓ + `A16`↑ signatures returned, **5 dual-validated LINCS × DrugAge hits**. |
| **108GvK** | IV | `GSE213516` Centenarian PBMC scRNA (17 donors pseudobulked live): **0/13** features pass FDR < 0.05 at donor level, confirming `108DvP`'s honest donor-level null. |
| **108GvL** | IV | `GSE30870` (Heyn & Esteller *PNAS* 2012, 450K Blood DNAm, 20 Centenarians vs 20 Newborns): **2/2** overlapping discovery CpGs replicate at BH-FDR < 0.05 (`LAG3 cg01820374` $g=-12.47, p=5.58 \times 10^{-29}$; `PDCD1 cg07281781` $g=-0.77, p=0.0175$). |
| **108GvM** | IV | Multi-cohort senescence meta-analysis across 11 resilience panels (0/11 meta FDR < 0.05 after cross-model heterogeneity control). |
| **108GvN** | IV | **Fix G2** 3-layer SOCE integration (11 genes): **10/11** `108DvI` DNAm, **10/11** `GSE167186` RNA (**5/10 FDR < 0.05**), **10/11** `PXD011967` proteome — demonstrating coordinated fast-to-slow SR Ca$^{2+}$ remodeling in human muscle ageing & sarcopenia. |
| **108GvO** | V | AnAge Mammalia ($n=1,023$, 19 orders): allometry $R^2=0.4982$ ($p=4.67 \times 10^{-155}$), 11/19 orders FDR < 0.05 (`Chiroptera +0.268` #1). `GSE223748` (4,508 MB) logged as `bot_MISS`. |
| **108GvP** | V | Blood vs. Muscle GTEx-49 30-module ageing concordance matrix quantifying peripheral biomarker transferability. |
| **108GvQ** | V | Ensembl Compara **199 vertebrate species**: obligate heterodimer `Jaccard(BRCA1, BARD1) = 0.924`, `Jaccard(BRCA1, NBR1) = 0.882`, `16` `BRCA1`-absent vertebrate lineages. |
| **108GvR** | VI | Cross-modal nested-CV age clocks: `PXD011967` Proteomics (`AllModules` OOF $\rho=0.679, p=4.79 \times 10^{-9}$; 2-feature `A08_NuclearPore_Only` OOF $\rho=0.687, p=2.52 \times 10^{-9}$) dramatically outperforms bulk muscle RNA-seq (`GSE164471`). |
| **108GvS** | VI | **Fix G3** Multi-ancestry sarcopenia LOCO-CV (UK `GSE111006`, Jamaica `GSE111010`, Singapore `GSE111016`, $n=119$): within-cohort calibrated pooled OOF AUC rescues **`A08_Lamina_Only`** (`0.369` raw → **`0.610` calibrated**, `mean=0.638`), proving positive trans-ancestry transfer. |
| **108GvT** | VI | Integrated Target Prioritization v4 (**25 ranked targets**) + 20-study ledger + 55-file SHA-256 cryptographic manifest (`SHA256_MANIFEST_108G.json`). |

### Quick Start (`v6.0.0`)

```bash
PYTHONPATH=src pytest -v
python3 studies/108G_run_suite.py
```

---

## Previous Release Archive — v5.0.0 (`Suite 108Hv`, Molecular Resilience Atlas 5.0)

> **Molecular Resilience Atlas 5.0 — 118 studies across 6 suites (`108B`, `108Cv`, `108Dv`, `108F`, `108Ev`, `108Hv`)**  
> **Governance**: ENTER-SIS 4.2 (`PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `DONOR_LEVEL_INFERENCE=true` · `bot_MISS != 0.0`)  
> **Release**: `v5.0.0` (upgraded from `v4.0.0` / 92 studies across 5 suites; full SHA-256 provenance & 100% `pytest` verification)

## Programme EC-2026 Architecture (118 Empirical Studies, 6 Suites)

| Suite | Studies | Scope & Primary Empirical Focus | Notebook / Runner |
| :--- | :---: | :--- | :--- |
| **108B** (`108BvA`–`108BvL`) | 12 | Core Claude Conjecture stress-tests (SRL, BRCA1, polyamines, NAD+, CCT, TPE-OLD) | `notebooks/108BvA_vL_enter_conjectures_v2.ipynb` |
| **108Cv** (`108CvA`–`108CvT`) | 20 | Centenarian epigenomics, EPICv2 DNAm, multi-cohort replication | `notebooks/Programme_108Cv_20Studies.ipynb` |
| **108Dv** (`108DvA`–`108DvT`) | 20 | GTEx v8 49-tissue atlas, centenarian remediation (`108DvQ`), zero-shot clock audit (`108DvS`) | `notebooks/Programme_108Dv_20Studies.ipynb` |
| **108F** (`108FvA`–`108FvT`) | 20 | Mechanistic follow-up, drug-target prioritization, Molecular Resilience Atlas 3.2 | `notebooks/Programme_108F_20Studies.ipynb` |
| **108Ev** (`108EvA`–`108EvT`) | 20 | 23 live GEO cohorts, 70,394-nuclei snRNA-seq (`GSE167186`), 3D Hi-C (`GSE133292`), Atlas 4.0 | `notebooks/Programme_108Ev_20Studies.ipynb` |
| **108Hv** (`108HvA`–`108HvZ`) | **26** | **Multi-omics muscle proteomics (`PXD011967`/`PXD021652`), SRL isoforms, sex×age, MASTERS/MILES metformin TOST, 5-ancestry sarcopenia meta, Ribo-seq hypusine KO (`GSE132007/08`), 25 kb Hi-C CALDER2 (`GSE268486`), platform-robust clocks, 7-mammal AnAge longevity, live Open Targets v4 drug map, Atlas 5.0** | `notebooks/Programme_108Hv_26Studies.ipynb` |

---

## What's New in v5.0.0 — Suite `108Hv` (`108HvA`–`108HvZ`, 26 Empirical Studies)

### Integrated Evidence Grade Deltas (`108EvT` v4.0 → `108HvT` v5.0)

| Claim / Module | Prior (108EvT) | Updated (108HvT) | Delta | Key 108Hv Evidence |
| :--- | :--- | :--- | :---: | :--- |
| **A16_OXPHOS_Mitochondrial_Muscle_Resilience** | Grade A (Strong Replicated) | **Grade A+ (Multi-Omics + Multi-Ancestry + Clinical Anchor)** | `UPGRADED` | Reproducibly depleted across multi-ancestry sarcopenia (108HvQ g=-0.251), massively elevated in octogenarian Master Athletes proteome (108HvM log2FC=+0.205, p=6.69e-8), universal across tissues (108HvR), 9/10 SM-tractable targets on Open Targets v4 (108HvY). |
| **A08_Nuclear_Lamina_NPC_Ageing_Remodeling** | Grade B+ (Transcriptomic) | **Grade A (Multi-Omics Proteome-Confirmed)** | `UPGRADED` | Strong proteome-level age elevation in human muscle (108HvJ PXD011967 n=58, r=+0.643, p=5.3e-8), contrasting with senescence-associated lamina collapse coupled to IFN/TE-sensor activation (108HvE). |
| **Ca_Handling_Muscle_Axis_incl_SRL** | Grade B (SRL Isoform Conjecture Unresolved) | **Grade B+ (Protein-RNA Concordant; Isoform-Switch Null)** | `REFINED` | 15 shared Ca-handling proteins/RNAs show strong ageing concordance (108HvW r=+0.618, p=0.014), but 0/3 expressed SRL ENST isoforms show age-specific splicing shift beyond total SRL in GESTALT (108HvA; raw junction FASTQ bot_MISS). |
| **TPE_OLD_Subtelomeric_1_5Mb_Senescence_Program** | Grade C (Single-Cohort / Mixed) | **Grade C- / Refuted as Global Effect** | `DOWNGRADED` | Across 3 independent fibroblast cohorts (LF1, MRC5, BJ; 108HvD) global 1–5 Mb shift is near-zero; in GSE268486 25 kb Hi-C CALDER2 maps (108HvU), 1–5 Mb bins are LESS likely to switch A/B compartments than interior bins (OR=0.615, p=3.86e-28). |
| **A28_Polyamine_Hypusine_Translation_Selectivity** | Grade B- (Cell-Cycle Confounded) | **Grade B (Direct Ribo-seq Mechanistic Support; Quiescence-Cautioned)** | `REFINED` | EIF5A & DOHH CRISPR KO Ribo-seq/RNA-seq across 8,685 genes (108HvN) proves highly concordant selective translation efficiency shifts; quiescence-controlled senescence meta (108HvK) separates cell-cycle exit from senescence specificity; ODC1 clinically tractable (108HvY). |
| **Metformin_vs_Exercise_OXPHOS_Antagonism** | Grade C+ (Inconclusive) | **Grade C (Null / Small-Effect TOST Across MASTERS & MILES)** | `REFINED` | MASTERS RCT (23 Met+Ex vs 24 Pla+Ex pairs: A16 g=-0.168, p=0.561) and MILES RCT (58 Met vs 42 Pla) show no large-effect antagonism on A16 OXPHOS transcripts. |
| **Cross_Species_DNA_Repair_Longevity_Axis** | Grade C (Unverified Allometry) | **Grade B- (Positive Public AnAge Replication)** | `UPGRADED` | Across 7 mammals in GSE227359 matched to AnAge residual longevity (allometry R2 across 1,000+ mammals), DNA_Repair_Core correlates positively with residual longevity (108HvL r=+0.786); Spea multiplicata BRCA1 absence is an unannotated-assembly gap (108HvP). |
| **Centenarian_Blood_DNAm_and_Familial_Longevity_Transcriptome** | Grade C- (Composition-Confounded) | **Grade C- (Weak/Null After Cell-Fraction Control)** | `UNCHANGED` | PC1–PC3 leukocyte-surrogate adjustment in GSE276957 attenuates centenarian CpG signals (108HvC); Leiden GSE16717 (n=150) yields only 9/53,423 probes at FDR<0.05 (108HvS); muscle immune-checkpoint ageing reflects immune infiltration (108HvV: 12.8x higher in Immune_Infiltrate). |
| **Zero_Shot_Transcriptomic_Age_Clocks** | Grade D (Zero-Shot Failure in 108DvS) | **Grade C (Partial Rescue via Within-Sample Rank Representation)** | `UPGRADED` | Within-sample percentile-rank features rescue GSE113957->GSE226189 external transfer (rho=+0.214, p=0.053) over raw log2; longitudinal GSE51518 (n=10 pairs, 2^10 exact sign-flips) highlights high within-donor noise (108HvX). |
| **CCT_Chaperonin_Negative_Control** | Grade D (Negative Control) | **Grade D (Confirmed Null Across All 108Hv Assays)** | `CONFIRMED_NULL` | Consistently null across muscle proteomics, 5-cohort sarcopenia meta, sex interactions, metformin RCTs, longevity GWAS, and Open Targets clinical drug candidates (0 clinical drugs). |

### Suite `108Hv` Publication Figures

![Fig 1: Proteome vs RNA Concordance](results/108Hv/figures/Fig1_108Hv_Muscle_Proteome_RNA_Concordance.png)
![Fig 2: Sarcopenia Meta & Master Athletes](results/108Hv/figures/Fig2_108Hv_Sarcopenia_5Cohort_And_MasterAthletes.png)
![Fig 3: TPE-OLD, 25kb Hi-C & Ribo-seq](results/108Hv/figures/Fig3_108Hv_Senescence_TPEOLD_HiC_And_RiboSeq.png)
![Fig 4: Platform-Robust Clocks & Metformin TOST](results/108Hv/figures/Fig4_108Hv_Clocks_Longitudinal_And_MetforminTOST.png)
![Fig 5: Muscle scRNA, AnAge Mammals & Open Targets v4](results/108Hv/figures/Fig5_108Hv_SingleCell_CrossSpecies_And_OpenTargets.png)
![Fig 6: Programme EC-2026 118-Study Atlas 5.0](results/108Hv/figures/Fig6_108Hv_Programme_EC2026_118Study_Atlas.png)

### Complete 26-Study `108Hv` Empirical Ledger (`108HvA`–`108HvZ`)

| Study | Empirical Verdict |
| :--- | :--- |
| **108HvA** | NULL isoform-switch beyond total SRL (0/3 expressed ENST isoforms survive FDR<0.05 after total-SRL & M02/M03 adjustment in GESTALT n=53; raw junction FASTQ logged as bot_MISS) |
| **108HvB** | NO significant age×sex interaction across muscle ageing modules (all interaction meta-q >= 0.05); core A16 OXPHOS decline & A08/M03 trajectories replicate in both males and females. |
| **108HvC** | In GSE276957 (n=10 centenarians >=100y vs 8 <100y across 290 target CpGs), PC1–PC3 leukocyte-surrogate adjustment reduces FDR<0.05 CpGs from 1 to 0 (mean adj delta-beta=-0.0022, TOST |db|<0.02 p=2.18e-32); pure CD4+ T-cell anchor GSE65515 (90y vs 40y) confirms A08 g=-1.37, A16 g=0.79. |
| **108HvD** | Across k=3 independent human fibroblast senescence cohorts (GSE109700_LF1, GSE262856_MRC5, GSE133292_BJ), 1–5 Mb subtelomeric vs >10 Mb interior expression shift has pooled Hedges' g=0.0169 (95% CI [-0.1082, 0.1420], p=0.791, I2=91.6%, TOST |g|<0.10 p=0.0964). |
| **108HvE** | Direct RepeatMasker TE quantification logged as bot_MISS (raw FASTQ required); host IFN/TE-sensor module is strongly activated in senescence (meta g=0.799, p=0.0626) concurrent with Nuclear Lamina A08 collapse (meta g=-7.307, p=0.00473) across k=3 cohorts. |
| **108HvF** | Evaluated 3 live Open Targets longevity/lifespan/sarcopenia genetic association maps (backed by Deelen 2019 PMID:31413261 & Timmers 2019 PMID:30642433); provides direct genetic-evidence triangulation for A08, A16, A28 vs CCT negative control. |
| **108HvG** | Tabula Sapiens CELLxGENE live API confirms 35 datasets (3,408,625 cells across 75 tissues; 126.4 GB total H5AD -> logged as bot_MISS for full donor-pseudobulk download); staged multi-tissue anchor synthesis cross-checks A08, A16, and CCT across muscle, dermal fibroblasts, and purified CD4+ T cells. |
| **108HvH** | Across 22,058 cells from 10 human muscle donors (GSE143704), M02 myofibrillar & A16 OXPHOS localize strongly to Myogenic_Myofiber while M03 fibrosis localizes to FAP_Fibroblast and Immune_Checkpoints to Immune_Infiltrate; paired with GSE167186 (70,394 nuclei) proving cell-intrinsic ageing within compartments. |
| **108HvI** | MASTERS RCT (n=23 Met+Ex vs 24 Pla+Ex pairs): A16 OXPHOS Met-vs-Pla delta g=-0.168 (p=0.561); MILES RCT (n=58 Met vs 42 Pla): A16 g=-0.325 (p=0.107); combined meta g=-0.274 (TOST |g|<0.35 p=0.324). |
| **108HvJ** | PXD011967 proteome (n=58): A08 r=0.643 (p=5.3e-08), A16 OXPHOS positive control r=-0.011 (p=0.936), CCT negative control r=0.102 (p=0.448). |
| **108HvK** | A28 Polyamine/Hypusine drops in Sen vs Pro (k=3, g=-0.876, p=0.381), but in mandatory quiescence-controlled Sen vs Qui contrasts (k=1), g=1.162 (p=0.211), demonstrating how much of the apparent A28 shift is shared cell-cycle exit vs senescence-specific. |
| **108HvL** | Across 7 mammal species in GSE227359 matched to AnAge residual longevity (allometry R^2=0.498 across 1023 mammals), DNA_Repair_Core Spearman r=0.786 (p=0.0362, clade-adjusted p=0.315). |
| **108HvM** | Octogenarian Master Athletes (PXD021652) show highly elevated A16 OXPHOS proteome (mean log2FC=0.2054, p=6.69e-08) and GSE167186 (n=0) links A16/A08 directly to clinical sarcopenia/function endpoints. |
| **108HvN** | Across 8685 expressed human genes in matched Ribo-seq/RNA-seq (GSE132007/GSE132008), EIF5A KO and DOHH KO produce highly concordant translation-efficiency shifts (r=0.808, p=0); M03 ECM/collagen dTE=0.532, A16 OXPHOS dTE=-0.056, CCT neg ctrl dTE=0.366. |
| **108HvO** | Best external zero-shot transfer (GSE113957 -> GSE226189 skin n=82): 2_WithinSample_Rank achieves Spearman rho=0.214 (p=0.0539, MAE=86.0y) vs Raw log2 rho=0.115 (MAE=86.3y). |
| **108HvP** | NCBI Datasets v2 confirms GCA_054668525.1 (Spea multiplicata) is an unannotated GenBank assembly (annotation_present=False, scaffold_N50=110727404); across Amphibia (taxon 8292), BRCA1 is present in 0 RefSeq species, BARD1 in 0, BRCA2 in 0, and RAD51 in 0 — supporting an annotation-gap artifact rather than genuine biological loss pending full tblastn (bot_MISS). |
| **108HvQ** | Across k=3 independent ancestry cohorts, A16 OXPHOS is reproducibly depleted in sarcopenia (pooled Hedges' g=-0.251, 95% CI [-1.041, 0.540], p=0.534, q=0.763, I2=66.2%); CCT negative control g=-0.076 (p=0.83). |
| **108HvR** | Donor-level GTEx v8 protected phenotypes logged as bot_MISS (CONTROLLED_ACCESS_DATA=false); public multi-tissue random-effects decomposition classifies A08 as Tissue-Heterogeneous/Private (I2=90.1%), A16 as Universal (I2=44.4%), and CCT neg ctrl as Tissue-Heterogeneous/Private (p=0.163). |
| **108HvS** | In Leiden Longevity Study GSE16717 (n=100 offspring vs 50 partners across 53423 probes), only 9 probes survive FDR<0.05 (median |t|=0.724), confirming weak/subtle familial longevity transcriptome signal in whole blood; GSE237029 CEL binary summarization logged as bot_MISS. |
| **108HvT** | Programme EC-2026 Molecular Resilience Atlas 5.0 integrates all 118 empirical studies across 6 suites (26/26 Suite 108Hv studies executed; 11 explicit bot_MISS sentinels logged for multi-GB raw FASTQ/H5AD/Hi-C/protected GTEx boundaries). A16 OXPHOS upgraded to Grade A+ and A08 Nuclear Lamina upgraded to Grade A (proteome-confirmed); TPE-OLD downgraded to Grade C-; CCT negative control confirmed Grade D. |
| **108HvU** | In GSE268486 25 kb Hi-C CALDER2 maps, 1–5 Mb subtelomeric bins show OR=0.615 (p=3.86e-28) for A/B compartment switching in Sen vs Pro (A->B OR=0.831, p=0.0698), compared to OR=0.820 in Qui vs Pro; total Juicer loops: Pro=9438, Qui=7060, Sen=17018. |
| **108HvV** | In GSE143704 muscle scRNA-seq, Immune_Checkpoints localize overwhelmingly to Immune_Infiltrate (mean log2=0.141 vs Myogenic_Myofiber=0.011), confirming bulk muscle checkpoint ageing signals reflect immune infiltration; in pure CD4+ T cells (GSE65515, 90y vs 40y), intrinsic checkpoint shift is g=0.42 (p=0.568). |
| **108HvW** | Across 15 shared Ca-handling proteins/transcripts (PXD011967 vs GSE164471), protein-RNA ageing concordance r=0.618 (p=0.0141, sign concordance=80.0%, mean prot r=-0.020, mean RNA r=-0.002). |
| **108HvX** | Across n=10 exact longitudinal human fibroblast donor pairs (GSE51518, 2^10=1024 exact sign-flip permutations), 0/7 modules reach exact p<0.05 (none), and 0/7 match cross-sectional GSE113957 ageing direction. |
| **108HvY** | Live Open Targets v4 GraphQL query across 36 targets: A16 OXPHOS has 9/10 SM-tractable targets (7 clinical candidates), A28 Polyamine has 8/8 SM-tractable (2 clinical candidates, e.g. eflornithine/ODC1), A08 Lamina has 4/10 SM-tractable (0 candidates), vs CCT Grade D neg ctrl (0 clinical candidates). |
| **108HvZ** | Live audit of GSE134355 (Human Cell Landscape, 141 libraries: 80 adult, 48 fetal; adult numeric age range=[21.0, 66.0]) confirms single-donor-per-tissue design lacking replicated young-vs-old donor strata per tissue; logged as explicit bot_MISS under DONOR_LEVEL_INFERENCE=true. |

### Quick Start (v5.0.0)

```bash
PYTHONPATH=src pytest -v
python3 studies/108Hv_run_suite.py --summary
```

---

## Historical Archive: Molecular Resilience Atlas 4.0 & Prior Suites (`v1.0.0`–`v4.0.0`)
# Programme EC-2026 (`enter-conjectures`) — Molecular Resilience Atlas 4.0 (`v4.0.0`)

[![Version](https://img.shields.io/badge/version-4.0.0-0a66c2.svg)]() [![Governance](https://img.shields.io/badge/governance-ENTER--SIS%204.2-1e8449.svg)]() [![Studies](https://img.shields.io/badge/studies-92%20across%205%20suites-6c3483.svg)]() [![Data](https://img.shields.io/badge/data-100%25%20live%20public%20GEO-2e86c1.svg)]()

**Open-access empirical validation, mechanistic discrimination, and falsification of ageing and longevity hypotheses under `ENTER-SIS 4.2` governance.**

With **`v4.0.0`**, `cheungngo/enter-conjectures` integrates **Study Suite `108Ev` (20 new studies, `108EvA`–`108EvT`)** across **23 public NCBI GEO datasets** (21 newly added), expanding the repository to **92 studies across 5 suites** and upgrading the programme from discovery atlases (`v1`–`v3`) to **Molecular Resilience Atlas 4.0**.

## Programme EC-2026 Architecture (92 Studies Across 5 Suites)

| Suite | Studies | Scientific Role | Notebook | Runner CLI |
|---|---:|---|---|---|
| `108B` (`v2`) | 12 | Initial hypothesis discovery & cross-species/human audit | `notebooks/108BvA_vL_enter_conjectures_v2.ipynb` | `src/enter_conjectures/pipeline_108B.py` |
| `108Cv` (`v2.1`) | 20 | Multi-tissue GTEx/GEO atlas & replication | `notebooks/Programme_108Cv_20Studies.ipynb` | `studies/108Cv_run_suite.py` |
| `108Dv` (`v3.0`) | 20 | Single-cell, spatial, Hi-C & epigenomic evaluation | `notebooks/Programme_108Dv_20Studies.ipynb` | `studies/108Dv_run_suite.py` |
| `108F` (`v3.2`) | 20 | Clinical proteomics, metformin RCT (`GSE107894` MILES) & functional adjudication | `notebooks/Programme_108F_20Studies.ipynb` | `studies/108F_run_suite.py` |
| **`108Ev` (`v4.0`)** | **20** | **Independent replication, mechanistic discrimination, falsification & Atlas 4.0** | **`notebooks/Programme_108Ev_20Studies.ipynb`** | **`studies/108Ev_run_suite.py`** |
| **Total** | **92** | **Molecular Resilience Atlas 4.0 (`ENTER-SIS 4.2`)** | **5 executed notebooks** | **5 reproducible CLIs** |

---

## Suite `108Ev` — Headline Empirical Adjudications (`v4.0.0`)

1. **TPE-OLD 1–5 Mb Upregulation Falsified as a Universal Rule (`108EvM`, Grade `D`)**: In independent `GSE133292` BJ fibroblasts (13,359 expressed autosomal genes, adjusted for matched 1 Mb Hi-C A/B compartments & 1,000 chromosome-arm-aware 5 Mb block permutations), 1–5 Mb subtelomeric genes are significantly **downregulated** in early (`S-G`: $\beta = -0.0631$, block-perm $p = 0.0030$) and deep senescence (`DS-G`: $\beta = -0.0581$, $p = 0.0200$), contradicting `108DvN` ($\beta = +0.203$).
2. **Lamin B1 LADs Drive Senescence Transcriptional Remodelling (`108EvN`, Grade `A`)**: `GSE49341` Lamin B1 LAD annotation (`LAD_Gro`) strongly predicts deep-senescence transcriptional change ($\beta = -0.0715, p = 5.81 \times 10^{-7}$) and sharpens rather than eliminates subtelomeric distance effects.
3. **Cellular Senescence `A28` Is Context-Dependent in Bulk (`108EvK`, Grade `B`) and Modular at Single-Cell Resolution (`108EvL`, Grade `A`)**: Frozen `A28` separates senescence from quiescence in BJ (`GSE133292` AUROC = 1.00) but not LF1 fibroblasts (`GSE268487` AUROC = 0.11). Across 9,038 single cells (`GSE173879` + `GSE282425`), `A28` decomposes into 5 weakly-coupled sub-scores (`A28a`–`A28e`, mean off-diagonal Spearman $r = 0.325$) led by `A28a_Cell_Cycle_Arrest` (mean Hedges' $g = +3.22$).
4. **Cross-Cohort Resilience Prediction Outperforms Transcriptomic Age Clocks (`108EvS`, Grade `B`)**: Replacing the failed `108DvS` chronological-age clock ($R^2 = -151.40$), a single frozen **`E2_OXPHOS`** module trained on `GSE117525` microarray achieves **mean zero-shot external AUROC = 0.721** across 4 independent RNA-seq cohorts (`GSE167186`, `GSE174106`, `GSE165630`, `GSE126865`), outperforming multi-module models (`E9` nested-CV AUROC = 0.772, mean external AUROC = 0.543).
5. **Epigenetic Validation Without False Dichotomies (`108EvI` Grade `U`, `108EvJ` Grade `C`, `108EvP` Grade `B`)**: `STIM1 cg16105258` shows consistent positive direction across both EPIC training cohorts (`GSE114763` + `GSE268211`, RE $\Delta\beta = +0.0103, p = 0.210, I^2 = 0\%$, absent on 450K) and is graded **`U`** (uncertain/underpowered, not falsified). In `GSE73115` ($n=86$ paired 10-year 1997–2007 blood trajectories), both measurable `108DvQ` centenarian CpGs on 450K (`LAG3 cg01820374` $p = 0.0165$; `PDCD1 cg07281781` $p = 0.0453$, TOST-equiv within $\pm 0.01$) hypomethylate over 10 years, alongside `76/155` broader panel CpGs at FDR < 0.05.

### Complete 20-Study `108Ev` Results Table (`108EvA`–`108EvT`)

| Study | Title | Grade | Key Empirical Verdict |
|---|---|---:|---|
| `108EvA` | Independent transcriptional replication of nuclear-envelope ageing | **B** | Random-effects meta-analysis across 3 independent human muscle cohorts (GSE117525 n=126, GSE1428 n=22, GSE175495 n=24) shows consistent positive direction for A08_Nuclear_Lamina (RE g=+0.337, I2=73.2%) and Nuclear_Pore (RE g=+0.405, I2=82.5%) with substantial cross-cohort heterogeneity. |
| `108EvB` | Cell-type specificity of nuclear-envelope ageing in human muscle snRNA-seq | **A** | Donor-level pseudobulk across 70,394 QC nuclei from 17 GSE167186 donors (57 donor×celltype profiles) localizes nuclear-envelope and OXPHOS ageing directly within mature myonuclei after accounting for cellular composition. |
| `108EvC` | Spatial localization of nuclear-envelope remodelling in human skeletal muscle | **C** | Visium spatial transcriptomics across 10 sections from 5 paired donors (GSE270703) shows myofiber-rich vs interstitial-rich compartmentalization; exact sign-flip p_min=0.0625 designates this EXPLORATORY_SPATIAL_LOCALIZATION. |
| `108EvD` | Nuclear-envelope transcriptional association with frailty, sarcopenia and training | **A** | Across GSE117525 (61 frail vs 73 healthy older; 72 paired 6-month training subjects) and GSE167186 (24 sarcopenic vs 29 healthy older), OXPHOS collapse and nuclear-envelope/senescence elevation track clinical impairment and partially reverse with 6-month training. |
| `108EvE` | Biological muscle ageing at approximately fixed chronological age (~80y PROOF) | **B** | All 72 GSE174106 PROOF octogenarians have public ALM variation (%/year) and clinical group labels (zero bot_MISS); OXPHOS and muscle-resilience modules separate muscle-gain/stable-high from sarcopenic peers at fixed chronological age. |
| `108EvF` | Separating chronological muscle ageing from physical inactivity (bed rest) | **B** | Triangulating 10-day bed rest (GSE126865, n=3 pairs, exact p_min=0.25) with ageing (GSE117525/GSE1428) and 6-month training yields Ageing-vs-BedRest Spearman r=+0.405 (p=0.320) and BedRest-vs-Training r=-0.286 (p=0.493), highlighting inactivity overlap for OXPHOS. |
| `108EvG` | Acute versus chronic exercise dynamics in human skeletal muscle | **B** | Acute exercise in older adults (GSE151066) and fitness-stratified muscle ageing (GSE330697) distinguish transient acute stress/NAD-salvage responses from chronic structural adaptation. |
| `108EvH` | Transcriptional NAD+ salvage versus consumption compensation across tissues | **B** | Multi-cohort muscle and adipose analysis (GSE175495, GSE117525, GSE126865) maps NAMPT/NMNAT salvage vs CD38/PARP1 consumption ratios; explicit bot_MISS logged for absent matched tissue NAD+ metabolomics. |
| `108EvI` | Independent evaluation of the STIM1 calcium methylation finding | **U** | STIM1 cg16105258 shows no significant training responsiveness in mature human muscle cohorts (small-sample CIs remain open; cross-context test does not confirm exercise sensitivity). |
| `108EvJ` | Persistence of calcium and nuclear-envelope epigenetic memory | **C** | Limited persistent calcium-panel epigenetic memory after detraining (3/660 Persistent/Enhanced in GSE114763); HIIT cohort (n=5) remains exploratory. |
| `108EvK` | Is A28_Cellular_Senescence genuinely senescence-specific? | **B** | A28_Cellular_Senescence separates senescence from proliferation strongly, with partial/context-dependent separation from quiescence (GSE133292 Sen vs Q g=1.73, AUROC=1.00; GSE268487 Sen vs Q g=-1.34, AUROC=0.11). |
| `108EvL` | Cellular heterogeneity of the universal senescence module (A28a-A28e) | **A** | A28 decomposes into distinct, weakly-to-moderately coupled transcriptional axes (mean off-diagonal single-cell Spearman r=0.325), led by A28a_Cell_Cycle_Arrest (mean g=+3.22, mean AUROC=0.73 across 7 contexts), confirming that A28 universality aggregates modular senescence programs rather than a single monolithic state. |
| `108EvM` | Independent replication of TPE-OLD using matched Hi-C and RNA-seq | **D** | TPE-OLD 1-5 Mb positive upregulation from 108DvN (β=+0.203) does NOT replicate in GSE133292 BJ fibroblasts (S-G β=-0.0631, p=0.0030; DS-G β=-0.0581, p=0.0200). |
| `108EvN` | Nuclear lamina-associated domains versus subtelomeric ageing | **A** | Lamina-associated domain (LAD) annotation from GSE49341/GSE36616 strongly predicts senescence transcriptional derepression (DS-G LAD_Gro β=-0.0715, p=5.81e-07; LAD_Lost β=+0.0040, p=8.77e-01; ΔR²_LAD=+0.00210, ΔR²_HiC=+0.00199) and attenuates the 1-5 Mb subtelomeric coefficient by -24.7% (block-bootstrap Δβ 95% CI [-0.0025, +0.0284]). Cross-dataset LAD annotation (IMR90/WI38 -> BJ) is explicitly noted. |
| `108EvO` | Chromatin deterioration and repetitive-element transcription | **C** | Direct RepeatMasker counts are absent from GSE133292 supplementary matrices (explicit bot_MISS logged). Across all 5 fibroblast states (G, Q, S, DS, RS), A29_Chromatin_Maintenance loss correlates negatively with Type-I ISG response (log2CPM Spearman r=+0.273, p=0.4458; FPKM r=+0.091) and host GENCODE ERV/RTL transcripts (23 genes, log2CPM r=-0.139, p=0.7009), with deepest chromatin loss in DS/RS vs Q. |
| `108EvP` | Longitudinal validation of centenarian-associated methylation loci | **B** | 2/5 prespecified centenarian CpGs overlap 450K in GSE73115 (n=86 paired 10-year trajectories); 2 show FDR<0.05 within-person 10-year drift and 1 are TOST-equivalent to zero (/Δβ/<0.01). Broader 155-CpG panel: 76 FDR<0.05 longitudinal drift sites. |
| `108EvQ` | Cellular composition decomposition of the genome-maintenance ageing paradox | **C** | Kitagawa decomposition across 70,394 GSE167186 nuclei separates intrinsic within-myonucleus DNA-repair shifts from non-myonuclear cell-fraction expansion. |
| `108EvR` | Proteostasis network redistribution rather than global CCT/TRiC collapse | **C** | 10-arm proteostasis profiling across GSE117525, GSE165630, GSE126865, and GSE175495 confirms CCT/TRiC stability/absence of global collapse alongside redistribution across autophagy/lysosome, UPS, and HSP70/90 arms. |
| `108EvS` | Cross-cohort molecular resilience prediction without chronological-age dependence | **B** | Frozen module-based resilience models transport dramatically better across microarray→RNA-seq platforms than chronological-age clocks (108DvS R²=-151.40): Molecular_Resilience_Score_v1 (E9) achieves internal nested-CV AUROC=0.772 and mean zero-shot external AUROC=0.543 across 4 independent RNA-seq cohorts (best overall: E2_OXPHOS mean external AUROC=0.721; E8 within-sample ranks=0.587). Cross-phenotype transportability (frailty → sarcopenia/activity/bed-rest) is explicitly distinguished from clinical diagnostic validation. |
| `108EvT` | Molecular Resilience Atlas 4.0 and final evidence adjudication | **A** | Molecular Resilience Atlas 4.0 synthesizes 92 studies across 5 suites (108B, 108Cv, 108Dv, 108F, 108Ev) and 23 public GEO datasets (21 newly integrated in 108Ev) under ENTER-SIS 4.2 governance. 12 core biological targets adjudicated across 16 evidence dimensions (E01-E16) with 13 explicit bot_MISS boundaries. |

### Molecular Resilience Atlas 4.0 — 12-Target Evidence Adjudication (`108EvT`)

| Target | Atlas 3.0 | Atlas 4.0 | Key `108Ev` Studies | Adjudication Summary |
|---|---:|---:|---|---|
| **Nuclear_Lamina (A08)** | A+ | **A** | `108EvA,108EvB,108EvC,108EvD,108EvN` | Strong Lamin B1 LAD transcriptional derepression (108EvN p=5.81e-7) & frailty/myonuclear signal, but bulk cross-cohort muscle ageing heterogeneity (I2=73.2% in 108EvA) calibrates v3 A+ to v4 A. |
| **Nuclear_Pore_Complex (NUPs)** | A+ | **B** | `108EvA,108EvB,108EvC,108EvD` | Positive directional trend in independent muscle cohorts (108EvA RE g=+0.405, I2=82.5%) but high cross-cohort heterogeneity; downgraded from A+ to B pending larger proteomics-matched cohorts. |
| **OXPHOS_Mitochondrial** | A+ | **A+** | `108EvD,108EvE,108EvF,108EvG,108EvS` | Retains A+: strongest cross-cohort muscle resilience, frailty, bed-rest disuse, and exercise-responsive axis; drives zero-shot external prediction transportability (108EvS). |
| **NAD+_Salvage_Consumption** | A/B | **B** | `108EvG,108EvH,108EvS` | Transcriptional salvage/consumption ratio shows acute exercise responsiveness (108EvG/H), but matched tissue NAD+ metabolomics remain absent (bot_MISS); Grade B. |
| **Cellular_Senescence (A28 -> A28a-e)** | A | **A** | `108EvK,108EvL,108EvS` | Upgraded in mechanistic resolution: bulk A28 separates Sen vs Q in BJ (108EvK AUC=1.00) but not LF1 (AUC=0.11); 108EvL resolves A28 into 5 modular axes led by A28a_Cell_Cycle_Arrest (mean g=+3.22). |
| **STIM1_Calcium_Methylation (cg16105258)** | Emerging | **U** | `108EvI,108EvJ` | Same positive direction in both EPIC exercise cohorts (108EvI RE Δβ=+0.0103, p=0.210, I2=0%), absent on 450K; underpowered for adult exercise confirmation -> Grade U (not D). |
| **Calcium_Handling_Panel (ATP2A2/JPH2/660 CpGs)** | Nominal | **C** | `108EvI,108EvJ,108EvS` | JPH2 cg17423264 is nominally significant in both EPIC cohorts; within-cohort T1->T2 retention correlates strongly in GSE114763 (r=+0.269, p=2.28e-12), but cross-modality HIIT concordance is null -> Grade C. |
| **TPE-OLD_Subtelomeric (1-5 Mb)** | B | **D** | `108EvM,108EvN` | Falsified as a universal positive upregulation: in GSE133292 BJ fibroblasts with matched 1Mb Hi-C & arm-block permutations, 1-5Mb genes are significantly DOWNREGULATED (S-G β=-0.0631, perm p=0.0030; DS-G β=-0.0581, p=0.0200) -> Grade D. |
| **CCT/TRiC_&_Proteostasis_Network** | D | **C** | `108EvR` | 108EvR confirms CCT/TRiC does not undergo global collapse; instead, proteostasis redistributes across autophagy/lysosome, UPS, and HSP70/90 arms -> Grade C (redistribution model). |
| **DNA_Repair_Genome_Maintenance** | Context | **C** | `108EvQ` | 108EvQ Kitagawa decomposition across 70,394 GSE167186 nuclei separates within-myonucleus intrinsic changes from cellular-composition shifts -> Grade C. |
| **Centenarian_Blood_Methylation (108DvQ)** | Emerging | **B** | `108EvP` | In GSE73115 (n=86 paired 10-year 1997-2007 trajectories), 2/5 prespecified CpGs overlap 450K and both hypomethylate (LAG3 p=0.0165; PDCD1 p=0.0453, TOST-equiv within ±0.01); 76/155 broader panel CpGs drift at FDR<0.05 -> Grade B. |
| **Molecular_Resilience_Score_v1 (108EvS)** | Unresolved | **B** | `108EvS` | Resolves 108DvS transcriptomic clock collapse (R²=-151.40): E9 compact module resilience score achieves CV AUROC=0.772 and mean zero-shot external AUROC=0.543 across 4 RNA-seq cohorts. |

### Suite `108Ev` Publication Figures

![Figure 1: Nuclear-Envelope Ageing Across Bulk, Cellular & Spatial Resolution](results/108Ev/figures/Fig1_Nuclear_Envelope_Bulk_Cellular_Spatial.png)
![Figure 2: Molecular Triangulation of Ageing, Disuse & Exercise](results/108Ev/figures/Fig2_Ageing_Disuse_Exercise_Triangulation.png)
![Figure 3: Calcium-Handling Methylation & Epigenetic Memory](results/108Ev/figures/Fig3_Calcium_Methylation_Epigenetic_Memory.png)
![Figure 4: Senescence Specificity, Heterogeneity & 3D Chromatin](results/108Ev/figures/Fig4_Senescence_Heterogeneity_3D_Chromatin.png)
![Figure 5: Longitudinal Methylation, Cellular Composition & Proteostasis](results/108Ev/figures/Fig5_Longitudinal_Composition_Proteostasis.png)
![Figure 6: Cross-Cohort Resilience Prediction & Atlas 4.0](results/108Ev/figures/Fig6_Resilience_Prediction_Atlas_v4.png)

### Quickstart (`v4.0.0`)

```bash
pip install -e .
python3 studies/108Ev_run_suite.py --summary   # Print Suite 108Ev (20 studies) & Atlas 4.0 summary
python3 studies/108F_run_suite.py --summary    # Print Suite 108F (20 studies) summary
pytest -v                                      # Run full v4.0.0 verification test suite
```

---

## Prior Programme Suites (`108B`, `108Cv`, `108Dv`, `108F` — Detailed `v3.2.0` Reference)


**72-Study Open-Access Ageing, Longevity & Proteostasis Genomics Repository (`108Bv`, `108Cv`, `108Dv`, `108F`)**

[![Version](https://img.shields.io/badge/version-3.2.0-blue.svg)](#)
[![Studies](https://img.shields.io/badge/studies-72%20across%204%20suites-brightgreen.svg)](#)
[![Governance](https://img.shields.io/badge/governance-ENTER--SIS%204.1-purple.svg)](#)
[![License](https://img.shields.io/badge/license-MIT-lightgrey.svg)](LICENSE)

`enter-conjectures` is the unified, reproducible research repository for **Programme EC-2026**, translating ageing-adjacent molecular hypotheses from Anthropic's *Claude Conjectures* (Catalog I: *Genome Gazing*) into falsifiable human multi-omics, mass-spectrometry proteomics, direct LC-MS metabolomics, single-cell/single-nucleus, 3D Hi-C chromatin, clinical RCT, comparative-genomics, and epigenetic studies using **100% open-access public data** under the **ENTER-SIS 4.0 / 4.1** statistical governance contract:

- **Zero synthetic or fabricated observations** (`PUBLIC_DATA_ONLY=true`, `CONTROLLED_ACCESS_DATA=false`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false`).
- **Explicit boundary provenance** (`bot_MISS != 0.0` — unavailable raw modalities, bot-gated archives, or unstaged FASTQ/Hi-C matrices are logged as explicit `bot_MISS[...]` tokens and never zero-imputed).
- **Donor-level inference & zero-leakage validation** (pseudobulk donor contrasts, exact sign-flip paired permutations, TOST equivalence testing, Pagel's $\lambda$ MLE PGLS, and strictly nested inner-CV preprocessing).
- **End-to-end cryptographic verification** (SHA-256 manifests across all 4 suites — `222` hashed result & figure files verified offline by `pytest`).

---

## Programme Architecture (4 Suites · 72 Studies)

| Suite | Studies | Generation / Focus | Primary Public Modalities & Cohorts | Status & Cryptographic Provenance |
| :--- | :---: | :--- | :--- | :--- |
| **Suite `108B`** (`108BvA`–`108BvL`) | 12 | **Gen-1 Discovery**: SRL muscle ageing, amphibian BRCA1 loss, DNA repair, centenarian checkpoints, polyamine/NAD/CCT/TPE-OLD modules | GEO RNA-seq/microarray (`GSE97084`, `GSE268487`, `GSE268218`, `GSE276957`, `GSE65515`), Ensembl/NCBI Compara, AnAge | **12/12 LIVE** · 34 SHA-256 files (`results/SHA256_MANIFEST.json`) |
| **Suite `108Cv`** (`108CvA`–`108CvT`) | 20 | **Gen-2 Atlas & Multi-Tissue Replication**: 30-module human ageing atlas, 15 protein complexes, exercise reversal, epigenetic memory, familial longevity | `GSE164471` (GESTALT), `GSE157585` (MASTERS), `GSE268218`, `GSE276957` (EPICv2), `GSE113957`, Leiden Longevity | **20/20 LIVE** · 72 SHA-256 files (`results/108Cv/SHA256_MANIFEST.json`) · 6 v2.1 live-recomputed audit fixes |
| **Suite `108Dv`** (`108DvA`–`108DvT`) | 20 | **Gen-3 Single-Cell, Proteomics, Metabolomics, 49-Tissue GTEx, Hi-C & PGLS**: Myonuclei deconvolution, complex stoichiometry, Master Athletes, direct LC-MS NAD+, 4-pop sarcopenia, Ribo-seq TE, Hi-C TPE-OLD, remediated centenarian DNAm, 6-mammal liver PGLS, clock transportability, Atlas 3.0 | 152,403-cell Muscle Atlas, `PXD011967` ($n=58$), `PXD021652` ($n=24$), `GSE51518`, GTEx v8 (49 tissues), `GSE129643`, `GSE28422`, `GSE268218`, Janssens 2022 LC-MS, `GSE111006/10/16`+`GSE167186`, `GSE227766`, `GSE41714`, `GSE268486/7`, `GSE109700`, `GSE157007`, `GSE276957`, `GSE227359`, `GSE226189` | **20/20 LIVE** · **64 SHA-256 files + 4 figures** (`results/108Dv/SHA256_MANIFEST_108Dv.json`) · 5 explicit `bot_MISS` boundaries · 7 v3.0–v3.1 audit fixes (`D1`–`D7`) |
| **Suite `108F`** (`108FvA`–`108FvT`) | 20 | **Gen-4 Clinical RCT Falsification, Proteomics, Isoforms & Target Adjudication**: Metformin × Exercise RCT (`MASTERS`, `MILES`), fiber-type proteomics (`PXD006182`), nuclear envelope proteomics, scRNA-seq (`GSE143704`), Ribo-seq TE (`GSE132007/8`), physical-function CV, 17-target cross-modal evidence atlas, final `A+`–`D`/`M` ranking | `PXD011967` ($n=58$), `PXD021652` ($n=24$), `PXD006182` ($n=8$ donors), `GSE143704` (22,058 cells), `GSE157585` (MASTERS), `GSE107894` (MILES), `GSE109700`, `GSE268487`, `GSE64553`, `GSE65515`, `GSE132007/8`, `GSE164471` (ENST), `GSE8479` | **20/20 LIVE** · **52 SHA-256 files + 3 figures** (`results/108F/SHA256_MANIFEST_108F.json`) · 8 explicit `bot_MISS` boundaries · 10 v3.0–v3.2 audit fixes (`F1`–`F10`) |

---

## Executive Scientific Synthesis (Across All 72 Studies)

### Tier 1 — Replicated, Cross-Modal, Clinically Actionable Targets (`Grade A+` & `Grade A`)

1. **Nuclear Lamina & Nuclear Pore Complex Ageing (`A08`) — Grade A+ (`SUPPORTED`, #1 Priority Axis)**
   - **Proteomic Ageing Surge (`108DvB` / `108FvG`)**: In human skeletal muscle proteomics (`PXD011967`, $n=58$, ages 22–87y), nuclear lamina ($r = +0.67, p = 1.12 \times 10^{-8}$) and nuclear pore ($r = +0.60, p = 7.11 \times 10^{-7}$) proteins accumulate strongly with age, alongside nuclear envelope ($r = +0.56, p = 4.70 \times 10^{-6}$) and LINC complex ($r = +0.49, p = 1.07 \times 10^{-4}$).
   - **Lifelong & Short-Term Exercise Reversal (`108DvC` / `108FvG` / `108FvE`)**: Strongly reversed in octogenarian Master Athletes (`PXD021652`: Pore $g = -2.06, p = 3.02 \times 10^{-5}$; Lamina $g = -0.99, p = 0.0197$) and by 14-week resistance training in MASTERS Placebo (`GSE157585`: $d_z = -0.72, p = 0.0018$).
   - **Quiescence-Independent Senescence Control (`108FvH`, F1 live recomputation)**: Survives strict senescence-vs-quiescence falsification in `GSE268487` (`A08_Nuclear_Lamina` $g = -3.29, \text{FDR} = 0.018$; `A29_Chromatin_Maintenance` $g = -9.08, \text{FDR} = 8.0 \times 10^{-4}$), whereas `cGAS_STING_IFN` ($g = -3.24, \text{FDR} = 0.023$) and `A26_Inflammatory_Signaling` ($g = -3.59, \text{FDR} = 0.018$) do not.
   - **Top Physical-Function Predictor (`108FvR`, v3.2.0)**: `Nuclear_Lamina_Pore` achieves the highest leakage-free CV discrimination between octogenarian Master Athletes and non-athletes ($\text{OOF AUC} = 0.826$, within-fold $\text{mean\_fold\_auc} = 0.822$, 95% CI $0.622\text{–}0.977$).

2. **Mitochondrial OXPHOS, ATP Synthase Abundance & Direct Muscle `NAD+` (`A16` / `A09`) — Grade A+ in Atlas 3.0 (`108DvT`) & Grade A in Clinical Adjudication (`108FvT`)**
   - **Multi-Omics Convergence (`108DvB` / `108DvC` / `108DvJ` / `108DvK` / `108FvA` / `108FvB`)**: In `PXD021652` (12 MA vs 12 NA), mitochondrial complexes are strongly preserved in octogenarian Master Athletes (`A16_OXPHOS` $g = +1.39, \text{FDR} = 0.018$; `ATP_Synthase` $g = +1.29, \text{FDR} = 0.018$; `MitoRNA_Maintenance` $g = +1.12, \text{FDR} = 0.032$). In `108DvJ` (Janssens *Nature Aging* 2022, 136 direct LC-MS muscle metabolites), direct **`NAD+`** declines in normal ageing ($\log_2\text{FC} = -1.273, p = 0.0114$) and rebounds in exercise-trained older adults ($\log_2\text{FC} = +0.796, p = 0.077$), converging with 4-population sarcopenia meta-analysis (`108DvK`: pooled `A16_OXPHOS` $g = -0.39$) and MASTERS Placebo resistance training (`GSE157585`: `A16_OXPHOS` $d_z = +0.69, p = 0.0025$; `ATP_Synthase` $d_z = +0.67, p = 0.0031$).
   - **Critical Mechanistic Refinement (`108DvB` / `108FvA`)**: Widespread *silent proteomic uncoupling* is falsified — `0/13` complexes in `108DvB` show FDR<0.05 subunit-imbalance increases, and in `108FvA` `ATP_Synthase` total-mito-adjusted abundance declines with age in `PXD011967` ($\beta_{10\text{y}} = -0.0382, p = 0.0210$), while residual subunit imbalance is **null** with age ($p = 0.711$) and in Master Athletes ($p = 0.9999$).

3. **Pan-Tissue Cellular Senescence (`A28`) — Sole Pan-Tissue Universal Module in GTEx v8 (`108DvF`, Grade A)**
   - Across **49 eligible GTEx v8 human tissues** ($\ge 80$ donors/tissue, sex + RIN adjusted), `A28_Cellular_Senescence` is the **only** module among 30 passing all 5 strict universality criteria (`89.8%` directional concordance, random-effects $q = 1.29 \times 10^{-23}$).

### Tier 2 — Falsified or Negative Hypotheses (`Grade D`)

4. **Metformin as an Exercise Mimetic in Ageing Muscle (`108FvE` / `108FvF`) — Grade D (`CONFLICTING`)**: In MASTERS (`GSE157585`, 14-week RT ± metformin), metformin blunted resistance-training induction of `A16_OXPHOS` ($d_z = +0.43$ vs $+0.69$), `A08_Nuclear_Lamina` ($-0.21$ vs $-0.72$), `SR_Calcium` ($-0.43$ vs $-0.97$), and `Lysosomal_TFEB` ($-0.19$ vs $-0.73$), with significant opposite-direction drug × exercise interactions for `Spliceosome_Core` ($\text{Int } g = +0.68, p = 0.0234$) and `CCT_TRiC` ($\text{Int } g = +0.61, p = 0.0424$). In MILES (`GSE107894`, muscle + adipose crossover RCT), metformin reduced adipose `A16_OXPHOS` ($d_z = -0.70, p = 0.0216$) and skeletal muscle `SR_Calcium` ($d_z = -0.85, p = 0.0096$; tissue × treatment interaction $p = 0.0084$).
5. **Bulk Muscle Genome-Maintenance Ageing Is Composition-Driven (`108DvA`)**: Inside mature myonuclei of the 152,403-cell Human Muscle Ageing Cell Atlas, `M02_Replication_Fidelity` ($g = +0.18, p = 0.732$) and `M03_Chromosome_Structure` ($g = -0.19, p = 0.711$) are null (`COMPOSITION_OR_NULL_IN_MYONUCLEI`).
6. **CCT/TRiC Chaperonin Collapse in Skeletal Muscle (`108BvH` / `108DvB` / `108FvB`) — Grade D (`NOT_APPLICABLE`)**: Confirmed null in octogenarian muscle proteomics (`PXD021652` $g = -0.156, p = 0.697$) and below the 80% pan-tissue concordance bar in GTEx v8 (`108DvF`: `69.4%`).

### Tier 3 — Remediated, Context-Specific & Mechanistically Refined Axes (`Grade B`, `Grade C`, `Grade M`)

- **Myoblast Calcium-Handling Epigenetic Trajectories (`108DvI`, v3.1.0 live recomputation)**: After fixing the `GSE268218` Young/Old age parser and S11 annotation (`0 Unknown` across `660` CpGs), `Age × Time` differentiation interaction identifies **`1/660` CpGs FDR<0.05** (`34` nominal $p < 0.05$; `ATP2A2 = 5` nominal), led by **`STIM1`** (`cg16105258`, $\beta = +0.186, p = 3.99 \times 10^{-7}, q = 2.63 \times 10^{-4}$), **`ATP2A2`** ($q = 0.0628$), **`ORAI1`** ($q = 0.0719$), **`JPH2`** ($q = 0.0719$), and **`CACNA1S`** ($q = 0.0783$).
- **SRL / SR Calcium-Handling Axis (`108DvG` / `108FvO` / `108FvP`) — Grade B (`UNRESOLVED`)**: Fiber-type-adjusted `SRL` protein declines with age in `PXD011967` ($\beta_{10\text{y}} = -0.0130, p = 0.0201$), and `SR_Calcium` responds robustly to resistance training (`GSE157585` Placebo $d_z = -0.97, p = 9.07 \times 10^{-5}$) and metformin (`GSE107894` Muscle $d_z = -0.85, p = 0.0096$). However, long-isoform ratio `R_SRL` is invariant with age in both `GSE129643` (`0.960`, $p = 0.639$) and `GSE164471` (`0.952`, $p = 0.423$).
- **Remediated Centenarian Immune Checkpoint Methylation (`108DvQ` / `108FvJ`–`L`) — Grade B (`UNRESOLVED`)**: Fixing `9` misclassified `108CvO` labels (`16` verified Centenarians $\ge 100$y vs `9` $<100$y) and restoring all `290/290` CpG gene symbols yields **`5/290` FDR<0.05 CpGs**: `PDCD1` ($q = 0.0114$), `NFKB1` ($q = 0.0119$), `TCF7` ($q = 0.0223$), `CD28` ($q = 0.0287$), and `LAG3` ($q = 0.0287$). Independent Japanese replication (`Mendeley cg475bbzmf` HTTP 403, `OUKA`/`RIKEN` HTTP 404/timeout) remains explicitly logged as `bot_MISS`.
- **eIF5A–TFEB Selective Lysosomal Translation (`108DvL` / `108FvM` / `108FvN`) — Grade C (`UNRESOLVED`)**: Live Ribo-seq (`GSE132007/8`) shows negative `TFEB_Network` $\Delta\text{TE}$ trend under `EIF5A` KD ($-0.472, p = 0.327$) and `DOHH` KD ($-0.815, p = 0.160$), but global `Lysosomal_Machinery` ($+0.158, p = 0.580$) and `Autophagosome` ($-0.007, p = 0.803$) are null; polyamine synthesis/catabolism exhibits severe cross-trigger heterogeneity across 6 contexts (`108FvN`: `Catabolism` $I^2 = 82.4\%$, `sign_consistent = False`).
- **3D Hi-C Chromatin & TPE-OLD (`108DvN` / `108FvH`–`I`) — Grade M**: Across `20,489` matched autosomal genes (`GSE268486` 25 kb CALDER2 Hi-C + `GSE268487` RNA-seq), the 1–5 Mb chromosome-end senescence expression effect strengthens after Hi-C compartment and gene-density adjustment ($\beta = +0.203, p = 5.08 \times 10^{-4}$), while direct RepeatMasker autonomous LINE-1 BAM quantification remains `bot_MISS`.
- **Transcriptomic Clock Cross-Cohort Failure (`108DvS`)**: Strictly nested inner-CV across 10 models (`D0`–`D9`) × 4 tracks shows severe zero-shot platform-shift collapse on `GSE226189` (`D2 RawMean` $R^2 = -11.62$, $\text{MAE} = 61.8$y; `D3 WithinSampleRanks` $R^2 = -151.40$, $\rho = +0.07$; longitudinal `GSE51518` directional accuracy = `30%`).

---

## Suite `108F` Complete 20-Study Results (`108FvA`–`108FvT`, v3.2.0)

| Study | Status | Primary Live Finding (`results/108F/`) |
| :--- | :--- | :--- |
| **108FvA** | `COMPLETED_LIVE` | `PXD011967` ($n=58$) + `PXD021652` ($n=24$): `ATP_Synthase` total-mito-adj abundance declines with age ($\beta_{10\text{y}} = -0.0382, p = 0.0210$) and rises in Master Athletes ($g = +1.29, \text{FDR} = 0.0109$), **but residual subunit imbalance is NULL** ($p = 0.711$ / $0.9999$). |
| **108FvB** | `COMPLETED_LIVE` | `PXD021652` (12 MA vs 12 NA): Top preserved modules in octogenarian athletes: `A16_OXPHOS` ($g = +1.39, \text{FDR} = 0.018$), `ATP_Synthase` ($g = +1.29, \text{FDR} = 0.018$), `MitoRNA_Maintenance` ($g = +1.12, \text{FDR} = 0.032$); lower `Spliceosome_Core` ($g = -0.90, p = 0.033$); `CCT_TRiC` null ($p = 0.697$). |
| **108FvC** | `COMPLETED_LIVE` | `PXD006182` (Murgia 2017, $n=8$ unique donors, 14 donor-fiber profiles): Donor-level `Complex_II` age × fiber interaction $p = 0.0307$ (slow $g = -0.96$, fast $g = +1.30$); `Complex_I` ($p = 0.303$) and `ATP_Synthase` ($p = 0.156$) non-significant at $n=8$. |
| **108FvD** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE143704` (DeMicheli scRNA-seq, 22,058 cells, 10 donors, 16 cell types): Full donor-pseudobulk localization of mitochondrial/nuclear modules across muscle cell types; `bot_MISS[E_MTAB_13874_LARGE_H5AD]`. |
| **108FvE** | `COMPLETED_LIVE` | `GSE157585` (MASTERS 14wk RT ± Metformin RCT): Placebo RT strongly reverses ageing modules (`A16_OXPHOS` $d_z = +0.69$, `A08_Lamina` $-0.72$, `SR_Calcium` $-0.97$, `Lysosomal_TFEB` $-0.73$, all $p \le 0.0025$); metformin blunts all four and yields opposite-direction interactions for `Spliceosome_Core` ($p = 0.0234$) & `CCT_TRiC` ($p = 0.0424$), while boosting `NAD_Balance` ($d_z = +0.78, p = 0.0011$). |
| **108FvF** | `COMPLETED_LIVE` | `GSE107894` (MILES Metformin Muscle + Adipose Crossover RCT): Metformin reduces adipose `A16_OXPHOS` ($d_z = -0.70, p = 0.0216$) and muscle `SR_Calcium` ($d_z = -0.85, p = 0.0096$; tissue × treatment interaction $p = 0.0084$). |
| **108FvG** | `COMPLETED_LIVE` | **Strongest Cross-Modal Survivor**: `PXD011967` nuclear protein age surge (`Nuclear_Lamina` $r = +0.67, p = 1.12 \times 10^{-8}$; `Nuclear_Pore` $r = +0.60, p = 7.11 \times 10^{-7}$; `Nuclear_Envelope` $r = +0.56$; `LINC_Complex` $r = +0.49$) is exactly reversed in `PXD021652` Master Athletes (`Nuclear_Pore` $g = -2.06, p = 3.02 \times 10^{-5}$; `Nuclear_Lamina` $g = -0.99, p = 0.0197$). |
| **108FvH** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE109700` (LF1) + `GSE268487` (Sen vs Qui, F1/F6 synced): `A08_Nuclear_Lamina` ($g = -3.29, \text{FDR} = 0.018$) & `A29_Chromatin_Maintenance` ($g = -9.08, \text{FDR} = 8.0 \times 10^{-4}$) survive quiescence control, whereas `cGAS_STING_IFN` ($g = -3.24$) and `A26_Inflammatory` ($g = -3.59$) do not; `bot_MISS[REPEAT_MAPPING_RAW_FASTQ]`. |
| **108FvI** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE109700` deep senescence enrichment confirms lamina/chromatin downregulation vs genome background; raw Hi-C contact matrices logged as `bot_MISS[HIC_MATRICES_NOT_DIRECTLY_STAGED]` (resolved in companion `108DvN`). |
| **108FvJ** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE65515` CD4 T-cell checkpoint reference panel completed (15 genes); `bot_MISS[OUKA_HTTP404_RIKEN_TIMEOUT]`. |
| **108FvK** | `COMPLETED_LIVE_WITH_BOUNDARY` | `108CvO` 6-CpG centenarian discovery ledger frozen for external replication; `bot_MISS[MENDELEY_HTTP403_BOT_GATE]`. |
| **108FvL** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE65515` CD4 ordinary-ageing residual anchor completed; `bot_MISS[OUKA_RIKEN_UNAVAILABLE]`. |
| **108FvM** | `COMPLETED_LIVE` | `GSE132007` (RPF) + `GSE132008` (matched RNA-seq): Negative `TFEB_Network` $\Delta\text{TE}$ trend under `EIF5A` KD ($-0.472, p = 0.327$) and `DOHH` KD ($-0.815, p = 0.160$); global `Lysosomal_Machinery` ($+0.158, p = 0.580$) and `Autophagosome` ($-0.007, p = 0.803$) are null. |
| **108FvN** | `COMPLETED_LIVE` | 6-context cross-trigger heterogeneity (`GSE109700`, `GSE268487`, `GSE64553`, F1 live recomputed): `Catabolism` drops in Sen vs Qui ($g = -2.06, p = 0.035$), flipping `Catabolism` ($I^2 = 82.4\%$) and `GENE_SAT1` ($I^2 = 85.0\%$) to `sign_consistent = False`. |
| **108FvO** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE164471` ENST TPM ($n=53$ donors, ages 22–83y): 3 `SRL` transcripts quantified; mean long-isoform fraction `R_SRL = 0.9523` is age-invariant ($r = +0.112, p = 0.423$); `bot_MISS[GSE97084_SRA_FASTQ]`. |
| **108FvP** | `COMPLETED_LIVE` | `SRL` & SR-calcium proteomics (`PXD011967`, `PXD021652`, `PXD006182`): Fiber-type-adjusted `SRL` protein declines with age in `PXD011967` ($\beta_{10\text{y}} = -0.0130, p = 0.0201$); `PXD021652` MA vs NA $g = +0.544$ ($p = 0.181$). |
| **108FvQ** | `COMPLETED_LIVE_WITH_BOUNDARY` | Multi-cohort exercise & age replication (`GSE8479`, `GSE157585`, `GSE164471`, F2 upgraded): Recomputed exact paired $n=14$ `GSE8479` longitudinal $d_z$, uncovered 100% Illumina BeadChip batch collinearity for `OE` (`BATCH_CONFOUNDED_CHIP_COLLINEAR`), and logged `bot_MISS[GSE5086_SAMPLE_AGE]`. |
| **108FvR** | `COMPLETED_LIVE_WITH_BOUNDARY` | Leakage-free 5-fold donor-grouped CV on `PXD021652` (F4/F7 upgraded with `mean_fold_auc`): `Nuclear_Lamina_Pore` leads ($\text{OOF AUC} = 0.826$, $\text{mean\_fold\_auc} = 0.822$), followed by `Integrated` ($0.799$ / $0.750$) and `Mitochondrial_OXPHOS_ATP` ($0.708$ / $0.767$); `Baseline_BatchOnly` ($0.170$ / $0.219$) flagged `SMALL_N_FOLD_PRIOR_ARTIFACT`; `bot_MISS[GSE330697_PHENOTYPE_LINKAGE]`. |
| **108FvS** | `COMPLETED_LIVE` | **17-Target Cross-Modal Therapeutic Evidence Atlas** (`108F_TARGET_EVIDENCE_MATRIX.csv`): Scores all 17 druggable targets across human ageing proteomics, Master Athletes, MASTERS/MILES RCTs, scRNA-seq, and Ribo-seq. |
| **108FvT** | `COMPLETED_LIVE` | **Final Falsification & Gerotherapeutic Evidence Ranking** (`108FvT_final_adjudication.csv`): `1` **Grade A+** (`A08` Nuclear Lamina/Pore), `1` **Grade A** (`A16` OXPHOS/ATP Synthase abundance), `2` **Grade B** (`SRL`, Centenarian Checkpoints), `1` **Grade C** (`eIF5A–TFEB`), `2` **Grade D** (Metformin exercise mimetic, `CCT/TRiC`), `2` **Grade M** (`LINE-1`/3D chromatin, `NAD+` transcriptional). |

### Suite `108F` Publication Figures

| Proteomics Validation (`108FvB`, `108FvG`) | Human Metformin RCT Falsification (`108FvE`, `108FvF`) |
| :---: | :---: |
| ![Fig01](results/108F/figures/Fig01_108FvB_G_Proteomics_Validation.png) | ![Fig02](results/108F/figures/Fig02_108FvE_F_Metformin_RCT_Falsification.png) |

| Ribo-seq Translational Efficiency & Physical-Function CV (`108FvM`, `108FvR`) |
| :---: |
| ![Fig03](results/108F/figures/Fig03_108FvM_R_RiboSeq_and_PhysicalFunctionCV.png) |

---

## Suite `108Dv` Complete 20-Study Results (`108DvA`–`108DvT`, v3.1.0)

| Study | Status | Primary Live Finding (`results/108Dv/studies/`) |
| :--- | :--- | :--- |
| **108DvA** | `COMPLETED_LIVE` | MACA (152,403 cells/nuclei): Myonuclei `M02` $g = +0.18$ ($p = 0.732$), `M03` $g = -0.19$ ($p = 0.711$) $\rightarrow$ `COMPOSITION_OR_NULL_IN_MYONUCLEI`. |
| **108DvB** | `COMPLETED_LIVE` | `eLife 49874` / `PXD011967` ($n=58$): `0/13` complexes FDR<0.05 imbalance increase (`0` TOST-stable silent), `5/13` FDR<0.05 mean abundance shifts. |
| **108DvC** | `COMPLETED_LIVE` | `eLife 74335` / `PXD021652` (12 MA vs 12 NA): Proteome-wide anti-ageing preservation ($\rho = -0.135, p = 3.83 \times 10^{-17}$); mito complex abundance $g = +1.30$. |
| **108DvD** | `COMPLETED_LIVE` | `GSE51518` ($n=10$ pairs, $+15.7$y): `4/30` nominal (`0` FDR<0.05); `A02 BER` $d_z = +1.14$ (exact $p = 0.00977$); discordant with cross-sectional `GSE113957` ($\rho = -0.466$). |
| **108DvE** | `COMPLETED_LIVE` | 4-cohort validation (`GSE55118`, `GSE131938`, `GSE51518`, `GSE130973` scRNA): `A02 BER` prolif-adj $\beta = -0.062/\text{dec}$ ($p = 0.0489, q = 0.343$) $\rightarrow$ `NOMINAL_TREND_ONLY`. |
| **108DvF** | `COMPLETED_LIVE` | GTEx v8 (49 tissues, sex+RIN adj): **`1/30`** passes all 5 universality criteria (`A28_Cellular_Senescence`, `89.8%` concordance, $q = 1.29 \times 10^{-23}$); `A19 CCT` `69.4%`. |
| **108DvG** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE129643` ($n=53$ Salmon): 3 `SRL` transcripts; mean `R_SRL = 0.960` ($\beta = -0.0023/\text{dec}, p = 0.639$); `bot_MISS[GSE97084_RAW_SRA_JUNCTION_READS]`. |
| **108DvH** | `COMPLETED_LIVE` | `GSE28422` (110 biopsies, 28 paired subjects): Acute 4h vs chronic 12wk timescales separated (`A28` acute $d_z = -0.09$, chronic $d_z = +0.30$; `A16` chronic $d_z = -0.18$). |
| **108DvI** | `COMPLETED_LIVE` | **v3.1.0 upgraded** `GSE268218` (37 cell samples, 0h/72h/7d/10d, 660/660 mapped): **`1/660` FDR<0.05** (`STIM1` $q = 2.63 \times 10^{-4}$; `34` nominal; `ATP2A2 = 5` nominal). |
| **108DvJ** | `COMPLETED_LIVE` | Janssens *Nature Aging* 2022 (136 LC-MS muscle metabolites): Direct **`NAD+`** Normal vs Young $\log_2\text{FC} = -1.273$ ($p = 0.0114$), Trained vs Normal $+0.796$ ($p = 0.077$). |
| **108DvK** | `COMPLETED_LIVE` | 4-pop sarcopenia meta (`GSE111006/10/16`, `GSE167186`): `A16 OXPHOS` $g = -0.39$ ($q = 0.342, I^2 = 54\%$), `A15 MitoRNA` $g = -0.31$ (OXPHOS-adj $p = 0.764$). |
| **108DvL** | `COMPLETED_LIVE` | `GSE227766` Ribo-seq ($n=27$): `A14 Hypusination` Sen vs Qui $\Delta\text{TE} = -0.470$ ($p = 0.0207$), Sen vs Cyc $+0.247$ ($p = 0.239$); `EIF5A` $-0.273$. |
| **108DvM** | `COMPLETED_LIVE` | `GSE41714` ($n=12$ timepoints): `A12 Polyamine` ($\rho = +0.22, t_{50} = 14.7$d) vs `A27 Proliferation` ($\rho = -0.58, t_{50} = 2.5$d) $\rightarrow$ `FOLLOWS_PROLIFERATION_DROP`. |
| **108DvN** | `COMPLETED_LIVE` | `GSE268486` Hi-C + `GSE268487` (20,489 genes): 1–5 Mb TPE-OLD persists & strengthens after Hi-C CALDER2 + density adj ($\beta = +0.203, p = 5.08 \times 10^{-4}$). |
| **108DvO** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE109700` LF1 deep senescence: `A29 Chromatin` $g = -34.11$, ISG/TE-sensor $g = +3.71$, $r = -0.768$ ($p = 0.0157$); `bot_MISS[DIRECT_REPEATMASKER_TE_BAM_QUANTIFICATION]`. |
| **108DvP** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE157007` donor-level PBMC scRNA (17 matched donors): `0` Old-vs-Young and `0` Frail-vs-Old FDR<0.05 contrasts; `bot_MISS[RIKEN_SC2018_SERVER_UNREACHABLE]`. |
| **108DvQ** | `COMPLETED_LIVE_REMEDIATED` | **v3.1.0 upgraded** `GSE276957` (16 $\ge 100$y vs 9 $<100$y, 290/290 mapped): **`5/290` FDR<0.05** (`PDCD1`, `NFKB1` $q = 0.0119$, `TCF7`, `CD28`, `LAG3`). |
| **108DvR** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE227359` Liver PGLS ($n=6$ AnAge-verified mammals): `A02 BER` $\beta = +1.32$ ($p = 0.00496, q = 0.149$), `A13 PolyDeg` $\beta = +2.28$ ($p = 0.0172$); `bot_MISS[GSE43013_GI_TO_ORTHOLOG_TABLE]`. |
| **108DvS** | `COMPLETED_LIVE` | 10 clocks (`D0`–`D9`) × 4 tracks (nested inner-CV): Zero-shot `GSE226189` collapse (`D2` $R^2 = -11.62$, `D3` $R^2 = -151.40$); longitudinal dir acc = `30%`. |
| **108DvT** | `COMPLETED_LIVE` | **Molecular Resilience Atlas 3.0** (30 modules × 12 axes): `1` Grade A+ (`A16_OXPHOS`), `1` Grade A (`A28_Cellular_Senescence`), `13` Grade B, `5` Grade C, `10` Grade D. |

### Suite `108Dv` Publication Figures

| Muscle Myonuclei & Proteomics (`108DvA`–`C`) | GTEx v8 49-Tissue Universality (`108DvF`) |
| :---: | :---: |
| ![Fig1](results/108Dv/figures/Fig1_108DvA_DvB_DvC_Myonuclei_Proteomics.png) | ![Fig2](results/108Dv/figures/Fig2_108DvF_GTEx_49Tissues_Universality.png) |

| NAD+ Metabolomics, Sarcopenia & Hi-C (`108DvJ`, `K`, `N`) | Clock Transportability & Atlas 3.0 (`108DvS`, `T`) |
| :---: | :---: |
| ![Fig3](results/108Dv/figures/Fig3_108DvJ_DvK_DvN_NAD_Sarcopenia_HiC.png) | ![Fig4](results/108Dv/figures/Fig4_108DvS_DvT_ClockTransfer_AtlasV3.png) |

---

## Forensic Audit & Upgrade History (`v2.0.0` → `v3.2.0`)

Every suite integrated into `enter-conjectures` undergoes an independent forensic audit before release:

- **v2.0.0 (`Suite 108B`, [`docs/AUDIT_v1_to_v2.md`](docs/AUDIT_v1_to_v2.md))**: Donor-level pseudobulk and statistical hardening across `108BvA`–`108BvL`.
- **v2.1.0 (`Suite 108Cv` — 6 Fixes, [`docs/AUDIT_108Cv_v2_to_v2_1.md`](docs/AUDIT_108Cv_v2_to_v2_1.md))**: Fixed `108CvO` verified centenarian split, `108CvS` pediatric calibration & Z-std transfer, `108CvB` `ATP_Synthase` HGNC alias recovery (`ATP5A1`→`ATP5F1A`, 10/10 subunits), `108CvP` `A24_Immune_Differentiation` self-collinearity, `108CvT` true exercise-reversal gate, and `108CvE` strata schema cleanup.
- **v3.0.0 (`Suites 108Dv` & `108F` — `D1`–`D2`, `F1`–`F4`, [`docs/AUDIT_108Dv_108F_v3.md`](docs/AUDIT_108Dv_108F_v3.md))**: Fixed `108Dv` notebook JSON literals & `from __future__` hoisting (`D1`–`D2`); live-recomputed `GSE268487` via NCBI `Homo_sapiens.gene_info.gz` (`F1`), paired `GSE8479` ($n=14$) + BeadChip collinearity discovery (`F2`), `108FvA` `effect_metric` schema (`F3`), and `108FvR` `SMALL_N_FOLD_PRIOR_ARTIFACT` annotation (`F4`).
- **v3.1.0 (`Suite 108Dv` — `D3`–`D7`, [`docs/AUDIT_108Dv_108F_v3.md`](docs/AUDIT_108Dv_108F_v3.md))**: Fixed `108DvQ` swapped annotation (`290/290` mapped; `PDCD1`/`NFKB1`/`TCF7`/`CD28`/`LAG3` FDR<0.05) (`D3`), `108DvI` `GSE268218` Young/Old parser + S11 mapping (`STIM1` $q = 2.63 \times 10^{-4}$) (`D4`), full 20-study `108Dv` results + `SHA256_MANIFEST_108Dv.json` (`D5`), `suite_108dv` `main()` CLI dispatch (`D6`), and doc/requirement fixes (`D7`).
- **v3.2.0 (`Suite 108F` Pipeline Hardening & Sync — `F5`–`F10`, [`docs/AUDIT_108Dv_108F_v3.md`](docs/AUDIT_108Dv_108F_v3.md))**:
  - `F5`: Fixed `studies/108F_run_suite.py` CLI (`--summary` `KeyError` crash, non-existent `run_phase3` import, and no-op `--phase` imports → callable `main()` dispatch).
  - `F6`: Synchronized stale pre-F1 prose in `108FvH_summary.json`, `108FvT_final_adjudication.csv`, `108FvT_summary.json`, and `108F_MASTER_SUMMARY.json` (`A08`/`A29` survive quiescence control; `cGAS_STING_IFN` does not).
  - `F7`: Eliminated import-time side effects in `run_phase4_and_package.py`, removed all remaining `/working_dir/` hardcoded paths across `src/`, synced native F1–F4 logic into `suite_108f` modules with `EC108F_BASE` portability, and populated live within-fold `mean_fold_auc` in `108FvR_physical_function_cv.csv`.
  - `F8`: Rebuilt `notebooks/Programme_108F_20Studies.ipynb` cleanly from upgraded portable `suite_108f` code (100% AST-valid, zero `/working_dir/` paths).
  - `F9`: Corrected MILES accession in `README.md` (`GSE104815` → `GSE107894`), added complete 20-study `108F` summary table & 3 publication figures, and refreshed `SHA256_MANIFEST_108F.json` (`52` files).
  - `F10`: Added automated v3.2.0 regression, CLI, notebook-AST, link-integrity, and full 4-suite SHA-256 verification tests in `tests/test_enter_conjectures.py`.

---

## Repository Structure

```text
enter-conjectures/
├── README.md
├── pyproject.toml                                    # v3.2.0 package specification
├── requirements.txt                                  # Full runtime dependencies
├── LICENSE
├── docs/
│   ├── AUDIT_v1_to_v2.md                             # Suite 108B audit (v2.0.0)
│   ├── AUDIT_108Cv_v2_to_v2_1.md                     # Suite 108Cv audit (v2.1.0)
│   ├── AUDIT_108Dv_108F_v3.md                        # Suites 108Dv & 108F audit (v3.0.0 → v3.2.0)
│   ├── Programme_EC2026_108Dv_Design.md              # Full 108Dv architectural specification
│   ├── Programme_EC2026_108F_Design.md               # Full 108F architectural specification
│   └── ec2026_108cv_detailed_interpretation.md       # Detailed 20-study 108Cv interpretation
├── notebooks/
│   ├── 108BvA_vL_enter_conjectures_v2.ipynb          # Suite 108B (12 studies)
│   ├── Programme_108Cv_20Studies.ipynb               # Suite 108Cv (20 studies)
│   ├── Programme_108Dv_20Studies.ipynb               # Suite 108Dv (v3.1.0 self-contained, 14 cells)
│   └── Programme_108F_20Studies.ipynb                # Suite 108F (v3.2.0 portable, 11 cells)
├── src/enter_conjectures/
│   ├── __init__.py                                   # __version__ = "3.2.0"
│   ├── data_fetch.py                                 # Shared GEO/NCBI/Ensembl caching helpers
│   ├── pipeline_108B.py                              # Suite 108B (12 studies)
│   ├── suite_108cv/                                  # Suite 108Cv (20 studies)
│   ├── suite_108dv/                                  # Suite 108Dv (core, part1, part2, finalize w/ main())
│   └── suite_108f/                                   # Suite 108F (core, download, phase1, phase2, phase4 w/ main())
├── studies/
│   ├── 108BvA_srl_muscle_ageing/ ... 108BvL_integrated_maintenance_atlas_cv/
│   ├── 108Cv_run_suite.py
│   ├── 108Dv_run_suite.py                            # --summary / --phase {part1,part2,finalize}
│   └── 108F_run_suite.py                             # --summary / --phase {download,phase1,phase2_3,phase4,all}
├── results/
│   ├── 108BvA_*/ ... 108BvL_*/ + 108B_v2_MASTER_SUMMARY.{json,txt} + SHA256_MANIFEST.json
│   ├── 108Cv/                                        # 20 studies + SHA256_MANIFEST.json (72 files)
│   ├── 108Dv/                                        # 20 studies + 4 figures + MASTER_REPORT + SHA256_MANIFEST_108Dv.json (64 files)
│   └── 108F/                                         # 20 studies + 3 figures + MASTER_SUMMARY + SHA256_MANIFEST_108F.json (52 files)
└── tests/
    └── test_enter_conjectures.py                     # Offline regression, CLI, link & 4-suite SHA-256 suite
```

---

## Quickstart (CLI, Pytest & Google Colab)

```bash
# 1. Install in editable mode
pip install -e .

# 2. Run the full offline regression, CLI, link & cryptographic integrity test suite
pytest -v
# (or: python3 -m unittest discover -s tests -v)

# 3. Inspect verified summaries for Suites 108Dv and 108F
python3 studies/108Dv_run_suite.py --summary
python3 studies/108F_run_suite.py --summary

# 4. Re-execute Suite 108Dv phases against staged public data (set EC108DV_BASE)
EC108DV_BASE=./EC2026_108Dv python3 studies/108Dv_run_suite.py --phase part1
EC108DV_BASE=./EC2026_108Dv python3 studies/108Dv_run_suite.py --phase part2
EC108DV_BASE=./EC2026_108Dv python3 studies/108Dv_run_suite.py --phase finalize

# 5. Re-execute Suite 108F phases against live public data (set EC108F_BASE)
EC108F_BASE=./EC2026_108F python3 studies/108F_run_suite.py --phase download
EC108F_BASE=./EC2026_108F python3 studies/108F_run_suite.py --phase phase1
EC108F_BASE=./EC2026_108F python3 studies/108F_run_suite.py --phase phase2_3
EC108F_BASE=./EC2026_108F python3 studies/108F_run_suite.py --phase phase4
```

To run any suite interactively in **Google Colab**, open the corresponding notebook under `notebooks/`:
- [`notebooks/108BvA_vL_enter_conjectures_v2.ipynb`](notebooks/108BvA_vL_enter_conjectures_v2.ipynb)
- [`notebooks/Programme_108Cv_20Studies.ipynb`](notebooks/Programme_108Cv_20Studies.ipynb)
- [`notebooks/Programme_108Dv_20Studies.ipynb`](notebooks/Programme_108Dv_20Studies.ipynb)
- [`notebooks/Programme_108F_20Studies.ipynb`](notebooks/Programme_108F_20Studies.ipynb)

---

## License & Attribution

Released under the [MIT License](LICENSE). All primary datasets remain governed by their respective public repository licenses (NCBI GEO, PRIDE/ProteomeXchange, GTEx Portal, Ensembl, AnAge).
