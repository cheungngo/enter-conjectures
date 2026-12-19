# Programme EC-2026 — Suite 108Hv Technical & Governance Audit (v4.0.0 → v5.0.0)

- **Governance**: ENTER-SIS 4.2 (`PUBLIC_DATA_ONLY=true`, `CONTROLLED_ACCESS_DATA=false`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false`, `DONOR_LEVEL_INFERENCE=true`, `bot_MISS != 0.0`).
- **Scope**: 26 new empirical studies (`108HvA`–`108HvZ`), expanding `cheungngo/enter-conjectures` from **92 studies / 5 suites (v4.0.0)** to **118 studies / 6 suites (v5.0.0)**.
- **Explicit `bot_MISS` Boundaries Logged**: 11 (multi-GB raw FASTQ/H5AD/Hi-C archives, Affymetrix binary CEL probe summarization, and dbGaP protected GTEx donor-level phenotypes).

## Key Evidence Grade Transitions (`108EvT` → `108HvT`)

| Claim / Module | Prior (v4.0) | Updated (v5.0) | Delta |
| :--- | :--- | :--- | :---: |
| A16_OXPHOS_Mitochondrial_Muscle_Resilience | Grade A (Strong Replicated) | Grade A+ (Multi-Omics + Multi-Ancestry + Clinical Anchor) | `UPGRADED` |
| A08_Nuclear_Lamina_NPC_Ageing_Remodeling | Grade B+ (Transcriptomic) | Grade A (Multi-Omics Proteome-Confirmed) | `UPGRADED` |
| Ca_Handling_Muscle_Axis_incl_SRL | Grade B (SRL Isoform Conjecture Unresolved) | Grade B+ (Protein-RNA Concordant; Isoform-Switch Null) | `REFINED` |
| TPE_OLD_Subtelomeric_1_5Mb_Senescence_Program | Grade C (Single-Cohort / Mixed) | Grade C- / Refuted as Global Effect | `DOWNGRADED` |
| A28_Polyamine_Hypusine_Translation_Selectivity | Grade B- (Cell-Cycle Confounded) | Grade B (Direct Ribo-seq Mechanistic Support; Quiescence-Cautioned) | `REFINED` |
| Metformin_vs_Exercise_OXPHOS_Antagonism | Grade C+ (Inconclusive) | Grade C (Null / Small-Effect TOST Across MASTERS & MILES) | `REFINED` |
| Cross_Species_DNA_Repair_Longevity_Axis | Grade C (Unverified Allometry) | Grade B- (Positive Public AnAge Replication) | `UPGRADED` |
| Centenarian_Blood_DNAm_and_Familial_Longevity_Transcriptome | Grade C- (Composition-Confounded) | Grade C- (Weak/Null After Cell-Fraction Control) | `UNCHANGED` |
| Zero_Shot_Transcriptomic_Age_Clocks | Grade D (Zero-Shot Failure in 108DvS) | Grade C (Partial Rescue via Within-Sample Rank Representation) | `UPGRADED` |
| CCT_Chaperonin_Negative_Control | Grade D (Negative Control) | Grade D (Confirmed Null Across All 108Hv Assays) | `CONFIRMED_NULL` |

## Explicit `bot_MISS` Sentinels

- **108HvA**: bot_MISS[SRL_RAW_SPLICE_JUNCTION_FASTQ]: Raw SRA FASTQ/BAM splice-junction reads for GSE97084/GSE164471/GSE257558 exceed sandbox disk bounds (>14 GB for GSE164471_RAW.tar); isoform-level ENST TPM from GSE164471 (GESTALT) and total SRL gene counts from GSE97084 & GSE257558 are empirically analyzed.
- **108HvC**: bot_MISS[FULL_EPICV2_IDAT_CELL_REF]: Full 935k EPICv2 IDATs for FlowSorted.BloodExtended reference deconvolution are not staged on disk; PCA surrogate cell-fraction adjustment (PC1–PC3 explaining 78.2% variance) is applied on the 290 target CpGs alongside pure-CD4+ anchor GSE65515.
- **108HvE**: bot_MISS[TE_REPEATMASKER_RAW_FASTQ]: Direct RepeatMasker/TEtranscripts quantification of LINE-1/ERV/Alu loci requires multi-GB raw SRA FASTQ downloads and STAR+TEtranscripts realignment for GSE109700/GSE268487, exceeding sandbox disk bounds; deposited count matrices contain RefSeq/Ensembl host genes only. Host cGAS-STING/Type-I IFN TE-sensor vs Nuclear Lamina (A08) coupling is empirically quantified across all cohorts.
- **108HvG**: bot_MISS[TABULA_SAPIENS_MULTI_GB_H5AD]: Tabula Sapiens CELLxGENE collection (35 datasets, 3,408,625 cells, total H5AD assets = 126.4 GB, max single H5AD = 41.9 GB) exceeds sandbox 3 GB disk limit; live CELLxGENE API inventory and staged multi-tissue cohort synthesis (muscle, fibroblasts, CD4+ T cells) are reported.
- **108HvH**: bot_MISS[E_MTAB_13874_H5AD_SIZE]: Full E-MTAB-13874 Human Muscle Ageing Cell Atlas H5AD exceeds sandbox 3 GB disk bounds; live GSE143704 De Micheli Human Muscle Atlas (22,058 cells, 10 donors) + staged GSE167186 (70,394 nuclei, 17 donors) are empirically analyzed.
- **108HvP**: bot_MISS[SPEA_1GB_GENOME_TBLASTN]: Local tblastn/miniprot alignment against the full ~1.1 Gb GCA_054668525.1 genome FASTA is not staged in sandbox (3 GB disk bound & no local BLAST+/miniprot binary); NCBI Datasets v2 confirms assembly metadata (unannotated GenBank assembly) and Amphibia taxon-8292 RefSeq ortholog conservation across all 6 syntenic genes (BRCA1, BARD1, NBR1, VAT1, BRCA2, RAD51).
- **108HvR**: bot_MISS[GTEX_V8_PROTECTED_DONOR_AGE_MATRIX]: Donor-level GTEx v8 exact age + (1|donor) + tissue mixed-effects modeling requires dbGaP controlled-access donor-level phenotypes (`CONTROLLED_ACCESS_DATA=false` under ENTER-SIS 4.2); public cross-tissue random-effects variance decomposition (tau^2, I^2) across Muscle RNA/Proteome, Dermal Fibroblasts, and CD4+ T cells is empirically executed.
- **108HvS**: bot_MISS[GSE237029_CEL_ANNOTATION_ARRAY]: GSE237029 raw Affymetrix Clariom D .CEL/.CHP binary archives require oligo/affy R Bioconductor probe summarization not installed in Python sandbox; GSE16717 (n=150 Leiden) full probe-level screen and GSE65515 pure CD4+ RNA-seq anchor are empirically analyzed.
- **108HvU**: bot_MISS[HIC_RAW_2.4GB_MATRICES]: Raw .hic files (GSE268486_pro_inter.hic = 2.4 GB each) exceed sandbox disk bounds; full 25 kb CALDER2 A/B sub-compartment switch maps and Juicer merged chromatin loop calls (Pro, Qui, Sen) from GSE268486 are empirically analyzed.
- **108HvV**: bot_MISS[GSE157007_706MB_RAW_TAR]: GSE157007_RAW.tar (706 MB PBMC scRNA matrices) was audited via series matrix metadata only to preserve sandbox disk headroom; GSE143704 muscle scRNA immune-infiltrate localization and GSE65515 pure CD4+ T-cell 90y-vs-40y ageing are empirically quantified.
- **108HvZ**: bot_MISS[HCL_GSE134355_884MB_AND_LIMITED_AGE_SPAN]: GSE134355_RAW.tar (884 MB) contains single-donor-per-tissue adult snapshots (mostly middle-aged donors without replicated young-vs-old age strata per tissue), precluding donor-level ageing inference (DONOR_LEVEL_INFERENCE=true under ENTER-SIS 4.2).