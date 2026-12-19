# Programme 108Cv — Master Execution & Findings Report (Studies 108CvA–108CvT)

- **Governance**: `ENTER-SIS 4.0` | `PUBLIC_DATA_ONLY=true` | `BAR_INCREMENT=0` | `bot_MISS != 0.0`
- **Generated (UTC)**: `2026-12-19T14:43:10.822810+00:00`
- **Studies Executed**: 20 / 20 (`108CvA`–`108CvT`) on 13 harmonized live public expression cohorts, 2 live methylation cohorts (`GSE268218`, `GSE276957`), Ensembl Compara (9 vertebrates), NCBI Datasets v2 (*X. laevis* homoeologs + 6 amphibian assemblies), AnAge, and GRCh38.p14 official coordinates.

## Governance Corrections Applied (18/18 Verified)
- Zero `.fillna(0.0)` for missing counts (`bot_MISS != 0.0`).
- Shared-reference stoichiometric imbalance (`complex_imbalance_shared_ref`), paired `paired_dz` for `GSE97084`, verified HGPS labels parsed from `GSE113957_matrix_18573.txt.gz`, separate unpooled conditions in `GSE262856`.
- GRCh38.p14 chromosome-end distance without negative clipping (`108CvM`).
- Strictly leakage-free nested 5-fold CV on healthy `GSE113957` (HGPS held out) + locked zero-shot external validation on `GSE226189` (`n=82`) (`108CvS`).

## Explicit Sandbox `bot_MISS` Boundaries (No Fabrication)
- `108CvC`: `bot_MISS[H5PY_NOT_INSTALLED_IN_SANDBOX_BULK_DECONVOLUTION_COMPLETED]` (bulk 6-cell-type deconvolution completed on `GSE167186`).
- `108CvD`: `bot_MISS[RAW_FASTQ_EXON_JUNCTION_QUANT_300GB_NOT_STAGED]` (live Ensembl `SRL` transcript structure verified: 21 transcripts, 20 spanning `rs58255304`).
- `108CvH`: `bot_MISS[DIRECT_NAD_METABOLOMICS]` (transcriptional NAD+ synthesis/consumption/salvage proxy completed across 5 cohorts).
- `108CvK`: `bot_MISS[WHOLE_GENOME_FASTA_TBLASTN_MINIPROT_NOT_STAGED]` (live Ensembl Compara + NCBI *X. laevis* `.L`/`.S` homoeologs + assembly QC completed).
- `108CvN`: `bot_MISS[RAW_FASTQ_REPEATMASKER_NOT_STAGED]` (chromatin/lamina/cGAS-STING/ISG proxy axis completed across senescence, HGPS, and ageing).
- `108CvO`: `bot_MISS[RIKEN_SC2018_AND_GSE157007_SINGLE_CELL_NOT_STAGED]` (`GSE65515` CD4, `GSE237029` PBMC, and `GSE276957` EPICv2 290 CpGs completed).
- `108CvR`: `bot_MISS[GTEX_MULTI_ORGAN_BULK_NOT_STAGED]` (3 tissues / 7 cohorts random-effects meta-analysis completed).

## Study-by-Study Summary
- **108CvA**: `{"n_cohorts": 4, "primary_endpoint_frail_vs_healthy_older_unadj": [{"cohort": "GSE117525", "contrast": "FrailOlder_vs_HealthyOlder", "design": "Unpaired", "r1": 0.29253481835102235, "r0": 0.33768433098202494, "delta_r": -0.045149512631002586, "ci_lo": -0.20623361885454253, "ci_hi...`
- **108CvB**: `{"n_tests": 60, "n_imbalance_fdr05": 31, "category_counts": {"Other_or_Null": 23, "Cat_III_DecAbund_DecCoord": 18, "Cat_V_IncAbund_DecCoord": 7, "Cat_II_DecAbund_StableCoord": 6, "Cat_I_StableAbund_DecCoord": 6}, "category_I_hits": [{"cohort": "GSE167186_Muscle_SarcVsYoung", "com...`
- **108CvC**: `{"snrna_h5_status": "bot_MISS[H5PY_NOT_INSTALLED_IN_SANDBOX_BULK_DECONVOLUTION_COMPLETED]", "summary": [{"cohort": "GSE113957", "tissue": "Fibroblast", "module": "M01_DNA_Repair", "raw_beta": -0.2426323341830315, "raw_p": 5.084496379154707e-05, "adj_beta": 0.0861550645886505, "ad...`
- **108CvD**: `{"verified_gene": "SRL (ENSG00000185739, chr16)", "n_srl_transcripts": 21, "n_spanning_rs58255304": 20, "R_SRL_isoform_ratio": "bot_MISS[RAW_FASTQ_EXON_JUNCTION_QUANT_300GB_NOT_STAGED]", "expression_summary": [{"cohort": "GSE97084", "contrast": "Older_vs_Young_Pre", "effect": -0....`
- **108CvE**: `{"stratum_summary": [{"timepoint": "0h", "n_aged": 4, "n_young": 7, "n_fdr05": 0, "n_nom05": 85, "mean_db": 0.02886245610389611}, {"timepoint": "72h", "n_aged": 4, "n_young": 7, "n_fdr05": 1, "n_nom05": 83, "mean_db": 0.02305010096861472}, {"timepoint": "7d", "n_aged": 3, "n_youn...`
- **108CvF**: `{"gse268487_direct_sen_vs_qui_top": [{"branch": "Synthesis", "gene": "ODC1", "lfc_sen_vs_qui": 2.5268059024762084, "g_sen_vs_qui": 13.627898568878479, "p_sen_vs_qui": 0.0003430387375446823, "q_sen_vs_qui": 0.005831658538259598}, {"branch": "Synthesis", "gene": "SRM", "lfc_sen_vs_...`
- **108CvG**: `{"partial_correlations": [{"cohort": "GSE113957", "n": 133, "target_module": "Lysosomal_TFEB", "r_raw": 0.33950575998383353, "p_raw": 6.392813102435456e-05, "r_adj_age_cc": 0.4956202495276898, "p_adj_age_cc": 1.3159393958084441e-09, "q_adj": 2.6318787916168883e-09}, {"cohort": "G...`
- **108CvH**: `{"metabolomics_note": "Transcriptional proxy study only; direct NAD+/NADH metabolomics not staged (bot_MISS[DIRECT_NAD_METABOLOMICS]).", "key_submodules": [{"cohort": "GSE113957", "context": "Age", "submodule": "NR_Kinase", "effect": 0.28510530648957594, "p": 0.000880158916199264...`
- **108CvI**: `{"nested_models": [{"cohort": "GSE113957", "n": 133, "model": "M1_Unadjusted", "beta_per_10yr": -0.04670080541991596, "se": 0.017932154498632415, "ci_lo": -0.08184782823723549, "ci_hi": -0.01155378260259643, "p": 0.010269271429610028, "r2": 0.049225488242192306}, {"cohort": "GSE1...`
- **108CvJ**: `{"replication_table": [{"pathway": "A01_Homologous_Recombination", "gse113957_r_all": -0.3790833953830054, "gse113957_p_all": 6.806557553873897e-06, "gse113957_r_adult20": -0.3765546807077144, "gse113957_p_adult20": 6.400510462872942e-05, "gse113957_cc_adj_beta10y": 0.02550205539...`
- **108CvK**: `{"n_amphibian_assemblies_qc": 6, "xlaevis_homoeologs_found": 21, "xlaevis_brca1_bard1_nbr1": {"BRCA1": ["brca1.L(9_10L)"], "BARD1": ["bard1.L(9_10L)"], "NBR1": ["nbr1.L(9_10L)", "nbr1.S(9_10S)"], "VAT1": ["vat1.L(9_10L)", "vat1.S(9_10S)"], "RPL27": ["rpl27.S(9_10S)", "rpl27.L(9_1...`
- **108CvL**: `{"n_genes": 24, "n_species": 9, "species_completeness": {"anolis_carolinensis": 0.958, "danio_rerio": 0.917, "gallus_gallus": 0.917, "heterocephalus_glaber_female": 0.875, "leptobrachium_leishanense": 0.75, "loxodonta_africana": 0.958, "mus_musculus": 1.0, "myotis_lucifugus": 1.0...`
- **108CvM**: `{"n_expressed_genes_mapped_grch38": 22682, "n_invalid_negative_coords_flagged_nan": 0, "obs_diff_1_5Mb_vs_interior_sen_vs_qui": 0.04193396589930924, "chr_stratified_perm_p_1000": 0.02097902097902098, "bins": [{"dist_bin": "0-500kb", "n_genes": 342, "mean_lfc_sen_vs_qui": -0.14558...`
- **108CvN**: `{"te_bam_repeatmasker_status": "bot_MISS[RAW_FASTQ_REPEATMASKER_NOT_STAGED]", "gse113957_n_healthy_verified": 133, "gse113957_n_hgps_verified": 10, "contrasts": [{"cohort": "GSE268487", "contrast": "Sen_vs_Qui", "module": "A29_Chromatin_Maintenance", "g": -15.081501513366968, "se...`
- **108CvO**: `{"single_cell_status": "bot_MISS[RIKEN_SC2018_AND_GSE157007_SINGLE_CELL_NOT_STAGED]", "immune_module_contrasts": [{"cohort": "GSE65515_CD4", "contrast": "90y_vs_40y", "module": "Cytotoxic_CD4", "g": 2.165511579625323, "se": 1.0283255159680453, "ci_lo": 0.14999356832795385, "ci_hi...`
- **108CvP**: `{"cohort": "GSE16717 (Leiden Longevity Study)", "group_counts": {"long-lived sib": 50, "control": 50, "offspring": 50}, "mean_age_by_group": {"control": 61.95, "long-lived sib": 93.4, "offspring": 60.79}, "n_offspring_adj_fdr05": 0, "n_offspring_adj_nom05": 0, "n_longlived_sib_fd...`
- **108CvQ**: `{"n_species_gse227359_liver": 7, "species_used": ["Beaver", "LongTailedMacaque", "Baboon", "WhiteFootedMouse", "SugarGlider", "Chipmunk", "Bear"], "quadrant_counts": {"Q2_LongLivedUp_AgeingDown_Protective": 19, "Q1_Both_Up_Compensatory": 5, "Q3_Both_Down": 4, "Q4_LongLivedDown_Ag...`
- **108CvR**: `{"n_cohorts": 7, "tissues_covered": ["Fibroblast", "Skeletal_Muscle", "Blood_Immune"], "gtex_multi_organ_status": "bot_MISS[GTEX_MULTI_ORGAN_BULK_NOT_STAGED]", "classification_counts": {"Tissue_Specific_or_Heterogeneous": 29, "Weak_or_Null": 1}, "universal_modules": [], "top_meta...`
- **108CvS**: `{"n_train_healthy": 133, "n_heldout_hgps": 10, "n_external_gse226189": 82, "delta_R2_coordination_over_mean": -0.06701069613975402, "internal_nested_cv": [{"model": "M0_Baseline_Median", "MAE_mean": 25.624812030075184, "MAE_sd": 0.09703035921804853, "RMSE_mean": 29.15576530224141...`
- **108CvT**: `{"n_modules": 30, "evidence_grade_counts": {"Grade_B_Replicated": 24, "Grade_C_Preliminary": 3, "Grade_A_HighConfidence": 2, "Grade_D_Null_or_Discordant": 1}, "grade_A_modules": ["A08_Nuclear_Lamina", "A16_OXPHOS"], "top_exercise_reversed": [{"module": "A28_Cellular_Senescence", ...`


## v2.1 Forensic Audit Remediations (Live Recomputed)

All 6 forensic audit catches identified in `docs/ec2026_108cv_detailed_interpretation.md` have been patched in source code and live-recomputed:

1. **`108CvO` (CRITICAL — Fixed)**: Verified numeric-ID join of `GSE276957` (`n=16` centenarians `age>=100` vs `n=9` controls `age<100`). FDR < 0.05 CpGs = **6** (Welch) / **2** (sex-adjusted OLS); nominal `p < 0.05` = **66** (Welch) / **53** (sex-adjusted).
2. **`108CvS` (HIGH — Fixed)**: `M3` within-cohort z-standardized `GSE226189` transfer yields `MAE = 17.24y`, `R² = -0.317`, `r = 0.117` (vs locked zero-shot `MAE = 79.66y`, `R² = -18.01`). Pediatric-calibrated HGPS acceleration vs `n=14` healthy children (`<=10y`): raw `+48.6y`, healthy pediatric OOF `+34.6y`, calibrated `+13.9y` (`Hedges' g = 1.54`, `p = 0.01672`).
3. **`108CvB` (MODERATE — Fixed)**: HGNC legacy aliases recovered `ATP_Synthase` (`n_subunits` > 0 in both `GSE113957` and `GSE226189`); total imbalance FDR < 0.05 hits = **32 / 60**.
4. **`108CvP` (MODERATE — Fixed)**: `A24_Immune_Differentiation` modeled with `age+sex` (no self-collinear `immune_proxy`): `offspring_adj_beta = -0.1173`, `se = 0.1314`, `p = 0.3741`; total offspring FDR < 0.05 = **0**.
5. **`108CvT` (MODERATE — Fixed)**: Tightened true exercise-reversal gate yields **3** true reversals led by `A27_Cellular_Proliferation` (`dz = +0.636`); Grade A modules = **2**.
6. **`108CvE` (MINOR — Fixed)**: `108CvE_epigenetic_memory_classification.csv` now emits clean `db_0h/q_0h`, `db_72h/q_72h`, and `db_7d/q_7d` columns with zero 100%-NaN schema artifacts.
