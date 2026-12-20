# Programme EC-2026 — Suite `108I` (`108IvA`–`108IvT`) Empirical Execution Report (Atlas 8.0)

**Governance:** `ENTER-SIS 4.2` (`PUBLIC_DATA_ONLY=true`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false`, `bot_MISS != 0.0`, strict RFC 8259 JSON)
**Studies Executed:** `20/20` (`108IvA`–`108IvT`) using `cheungngo/enter-genomics` (`v0.4.0`)
**Figures Generated (300 DPI):** `6`
**Explicit `bot_MISS` Boundaries Logged:** `16` (all with Colab Pro staging cells in `Programme_108I_20Studies.ipynb`)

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
