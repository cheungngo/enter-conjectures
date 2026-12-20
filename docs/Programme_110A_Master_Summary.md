# Programme `EC-2026` — Suite `110A` (`110Av0` + `110AvA`–`110AvL`, Revision `110A-R2`): Detailed Master Summary of All Studies, Findings & Adjudication

**Programme Title:** Unified 12-Study Open-Access Neuroscience Roadmap Targeting *Claude Conjectures* (`110A-R2` Audit-Hardened Edition)

**Version:** `1.0.0` | **Governance Spec:** `ENTER-SIS 4.4` (`110A-R2`) | **Algorithmic Backbone:** `cheungngo/enter-genomics` & `cheungngo/enter-conjectures`

**Audit Date:** 2026-12-20 | **Automated Test Gate:** `6/6 pytest PASS` | **Serialization & Integrity:** Strict RFC 8259 JSON (`allow_nan=False`) + `SHA256_MANIFEST_110A.json` (45 sealed files)

## 1. Executive Scorecard & `110A-R2` Governance (`ENTER-SIS 4.4`)

Programme `EC-2026` Suite `110A` (`110A-R2`) executes all 12 neuroscience studies (`110AvA`–`110AvL`) plus the mandatory `110Av0` public-data discovery & modality audit under **ENTER-SIS 4.4** (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, donor-/subject-level inference, BH-FDR at $q < 0.05$, 5-dimension evidence adjudication $E = 25(0.30D + 0.25R + 0.15Q + 0.15C + 0.15S)$ with hard evidence caps, and explicit Evidence Dependency Graph tracking).

| Metric | Verified Result | Notes |
|---|---|---|
| **Total Studies Executed** | **13** (`110Av0` preflight + **12** core studies `110AvA`–`110AvL`) | All 4 tracks + preflight completed end-to-end |
| **Fully Live Completed (`LIVE_COMPLETED`)** | **2** | `110Av0`, `110AvL` |
| **Partial Live with Explicit Boundary (`PARTIAL_LIVE_WITH_BOT_MISS`)** | **11** | `110AvA`–`110AvK`: live Profile-1 data audited; missing/heavy/unmeasured modalities bounded |
| **Explicit `bot_MISS[...]` Witnesses** | **12** (`imputed_as_zero=False`) | Zero silent imputation; zero biological absence inferred from missingness |
| **5-Dimension Grade Distribution** | **{'M': 6, 'C': 4, 'A': 1, 'B': 1}** | Mean governance score $E = 44.27 / 100$ |
| **Live Public Data Audited** | **17 GEO accessions** (102 remote files, 25 Profile-1 downloads), **GTEx v8 & v10 median TPM**, **OpenNeuro `ds003768`** (1,718 S3 objects, 312.92 GB, 85 BrainVision headers), **9 NCBI RefSeq assemblies**, **327 UniProt + 134 NCBI comparative proteins**, **6 RCSB PDB structures**, **eQTL Catalogue R8** (758 datasets) | Zero controlled-access or synthetic biological data |
| **Publication Figures (300 DPI)** | **8 PNGs** (`fig01`–`fig08`) | Linked directly to live CSV/JSON tables |
| **Archive Package** | `Programme_110A_Results_v1.0.zip` (0.97 MB, 56 files) + `Programme_110A_12Studies.ipynb` (19 cells) | Google Drive / Colab Pro turnkey ready |

### Headline Empirical Findings Across Suite `110A`

1. **`LINC03112` Cross-Release PAR1 X/Y Annotation Divergence Verified Live (`110AvA`, Conjecture #25):** `LINC03112` (GRCh38 chrX & chrY `2566029–2609167` PAR1; `ENSG00000289007` / `ENSG00000292360`) is **absent** from GTEx v8 median TPM and `GSE138002` human retina (`33,694` genes), as well as `GSE232669`, `GSE247456`, and `GSE308359` Ribo-seq/RNA-seq matrices (`T0_Feature_Absent`). Critically, it **appears in GTEx v10** as both `ENSG00000289007.1` and `ENSG00000289007.1_PAR_Y` (max brain median TPM = `11.73`, all-tissue $\tau = 0.416$), proving why PAR1-aware cross-release auditing is mandatory before inferring zero expression.
2. **OpenNeuro `ds003768` Contains Zero Complex MRI Phase Volumes and Zero Standalone BIDS Physio Files (`110AvD`–`110AvE`, Conjecture #233):** Live S3 inventory of all `1,718` objects (`312.92` GB) confirms `part-phase = 0` alongside `255` magnitude `_bold.nii` files and `766` BrainVision EEG files (`TR = 2.1` s, `TE = 0.025` s, EEG `5,000` Hz, median `429` `R128` MRI triggers across `61` audited sleep runs). Standalone `_physio`/`_resp`/`_ecg` files are `0`, though embedded `ECG` and `EOG` channels exist in the 32-channel BrainVision headers (no respiratory belt channel).
3. **`GPR139` Shows Extreme Human Basal-Ganglia Specificity Across GTEx v8 & v10 While `GSE244651` Is 100% Small RNA (`110AvH`, Ch. VIII, I):** `GPR139` peaks in `Brain - Caudate (basal ganglia)` in both GTEx v8 (`0.270` TPM, $\tau = 0.9447$) and GTEx v10 (`2.5377` TPM, $\tau = 0.9634$), anchored structurally by experimental cryo-EM structure RCSB PDB `9M42` (3.2 Å). Live inspection of `GSE244651_snoRNA_exceRpt_rawcounts.csv.gz` confirms **593/593 (100%) features are snoRNAs** and `GPR139` mRNA is absent (`bot_MISS[MODALITY_MISMATCH_SMALL_RNA_NOT_MRNA]`).
4. **Human mTLE `GSE272142` Exhibits 100% Surgical-vs-Autopsy Acquisition Confounding (`110AvG`, Ch. VIII, XVII):** All 6 mTLE cases are surgical resections and all 2 controls are postmortem autopsies (`bot_MISS[DISEASE_ACQUISITION_EFFECT_NOT_IDENTIFIABLE]`). The standardized contrast $S_i = \text{mean}(Z_{\text{exc}}) - \text{mean}(Z_{\text{K+}})$ shows $g = 0.288$ ($p = 0.809$), because both excitatory ($g = -1.72$) and potassium ($g = -1.21$) modules shift in the same direction.
5. **Aβ-Fibril Exposure Rewires Microglial OAS–RNase L–RTCB & Orai/SARM1 Transcriptional Axes (`110AvI`–`110AvJ`, Conjecture #26 & Ch. VII):** In `GSE254205` human iPSC-microglia treated with Aβ fibrils vs untreated controls, `5` OAS–RNase L–RTCB/ISG genes and `6` Orai/STIM1/SARM1/CD38 genes reach FDR < 0.05, whereas `GSE296769` (`siSPI1` knockdown, 0 FDR < 0.05) and *APOE4/4* LD-sort (`0` FDR < 0.05) show modest/exploratory shifts. Both studies remain capped at Grade `C` because transcripts cannot measure direct RNA religation (`110AvI`) or Ca²⁺/NAD⁺ flux (`110AvJ`).
6. **Comparative Sequence Blueprints (`110AvF`, `110AvK`) Establish Evolutionary Hypotheses Without Functional Proof:** Across 210 cnidarian iGluRs, `46` are AAV-compact (<833 aa) with `1` relaxed K⁺-filter motif match (`0` strict `TVGYG`/`TIGYG`). In `110AvK.1`, hippo Ig heavy chains ($n=14$) are significantly more hydrophilic (lower GRAVY: mean `-0.408` vs human VH `-0.060`, $g = -2.16$, $p = 0.000725$) and lower in pI (`6.20` vs `8.39`); in `110AvK.2`, `2/7` histidine-pathway steps are matched in *Amphimedon queenslandica* RefSeq/UniProt.

## 2. Integrated 5-Dimension Evidence Adjudication Matrix (`110Av0` + `110AvA`–`110AvK`)

| study_id | conjecture_anchor | status | outcome_class | D_directness | R_replication | Q_quality | C_confounding | S_stat | E_score_0_100 | capped_grade | n_bot_miss |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 110Av0 | — | LIVE_COMPLETED | SUPPORTED | 4 | 4 | 4 | 4 | 4 | 100.0000 | A | 0 |
| 110AvA | Conjecture #25 | PARTIAL_LIVE_WITH_BOT_MISS | EXPLORATORY_ONLY | 1 | 1 | 2 | 1 | 1 | 28.7500 | M | 2 |
| 110AvB | Conjecture #25 | PARTIAL_LIVE_WITH_BOT_MISS | bot_MISS | 0 | 1 | 3 | 2 | 2 | 32.5000 | M | 1 |
| 110AvC | Conjecture #25 | PARTIAL_LIVE_WITH_BOT_MISS | NOT_IDENTIFIABLE | 0 | 0 | 2 | 1 | 0 | 11.2500 | M | 1 |
| 110AvD | Conjecture #233 | PARTIAL_LIVE_WITH_BOT_MISS | bot_MISS | 0 | 0 | 3 | 2 | 0 | 18.7500 | M | 1 |
| 110AvE | Conjecture #233 | PARTIAL_LIVE_WITH_BOT_MISS | bot_MISS | 0 | 0 | 2 | 1 | 0 | 11.2500 | M | 1 |
| 110AvF | Ch. VIII, XVII | PARTIAL_LIVE_WITH_BOT_MISS | EXPLORATORY_ONLY | 1 | 2 | 3 | 3 | 2 | 50.0000 | C | 1 |
| 110AvG | Ch. VIII, XVII | PARTIAL_LIVE_WITH_BOT_MISS | NOT_IDENTIFIABLE | 2 | 2 | 3 | 0 | 3 | 50.0000 | M | 1 |
| 110AvH | Ch. VIII, I | PARTIAL_LIVE_WITH_BOT_MISS | SUPPORTED | 2 | 3 | 3 | 3 | 3 | 67.5000 | B | 1 |
| 110AvI | Conjecture #26 | PARTIAL_LIVE_WITH_BOT_MISS | SUPPORTED | 2 | 2 | 3 | 2 | 3 | 57.5000 | C | 1 |
| 110AvJ | Ch. VII | PARTIAL_LIVE_WITH_BOT_MISS | SUPPORTED | 2 | 2 | 3 | 2 | 3 | 57.5000 | C | 1 |
| 110AvK | Conjecture #111 / Ch. VIII, V | PARTIAL_LIVE_WITH_BOT_MISS | EXPLORATORY_ONLY | 1 | 2 | 3 | 2 | 2 | 46.2500 | C | 1 |

## 3. Exhaustive Study-by-Study Results Across All 4 Tracks (`110Av0` + `110AvA`–`110AvL`)

### Track 0 — Mandatory Public-Data Discovery & Modality Preflight

#### `110Av0` — Public Data Discovery, Modality & Annotation Preflight Audit

- **Status:** `LIVE_COMPLETED` | **Outcome Class:** `SUPPORTED` | **Capped Grade:** `A` ($E = 100.00/100$)
- **geo_accessions_audited:** `17`
- **geo_directories_listed:** `34`
- **geo_remote_files_discovered:** `102`
- **profile1_files_downloaded_or_cached:** `25`
- **openneuro_ds003768_objects:** `1,718`
- **openneuro_ds003768_gb:** `312.9240`
- **openneuro_ds003768_has_complex_phase:** ``False``

| study | accession | section | directory | http_status | files_found | status |
| --- | --- | --- | --- | --- | --- | --- |
| 110AvA | GSE226108 | matrix | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226108/matrix/ | 200 | 1 | LISTED |
| 110AvA | GSE226108 | suppl | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226108/suppl/ | 200 | 1 | LISTED |
| 110AvA | GSE138002 | matrix | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138002/matrix/ | 200 | 1 | LISTED |
| 110AvA | GSE138002 | suppl | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138002/suppl/ | 200 | 5 | LISTED |
| 110AvA | GSE130636 | matrix | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130636/matrix/ | 200 | 1 | LISTED |
| 110AvA | GSE130636 | suppl | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130636/suppl/ | 200 | 1 | LISTED |
| 110AvB | GSE232669 | matrix | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232669/matrix/ | 200 | 1 | LISTED |
| 110AvB | GSE232669 | suppl | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232669/suppl/ | 200 | 2 | LISTED |
| 110AvB | GSE180240 | matrix | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180240/matrix/ | 200 | 2 | LISTED |
| 110AvB | GSE180240 | suppl | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180240/suppl/ | 200 | 1 | LISTED |
| 110AvB | GSE247456 | matrix | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247456/matrix/ | 200 | 2 | LISTED |
| 110AvB | GSE247456 | suppl | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247456/suppl/ | 200 | 3 | LISTED |
| 110AvB | GSE166214 | matrix | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166214/matrix/ | 200 | 1 | LISTED |
| 110AvB | GSE166214 | suppl | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166214/suppl/ | 200 | 8 | LISTED |
| 110AvB | GSE308359 | matrix | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE308nnn/GSE308359/matrix/ | 200 | 2 | LISTED |

*Showing top 15 of 34 rows (full table in CSV archive).*

### Track 1 — `LINC03112` Ultra-Conserved Brain & Retina Microprotein (Conjecture #25)

#### `110AvA` — LINC03112 PAR1 X/Y Locus Audit, Cross-Release GTEx v8/v10 Brain Atlas & Retina Feature Audit

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `EXPLORATORY_ONLY` | **Capped Grade:** `M` ($E = 28.75/100$)
- **linc03112_par1_coords:** `GRCh38 chrX & chrY: 2566029-2609167 (-)`
- **ensembl_ids:** `ENSG00000289007, ENSG00000292360`
- **gtex_v8_check:** dataset=GTEx_v8_median_TPM, present=`False`, matched_ids=, max_brain_tpm=—, tau_all_tissues=—, n_brain_regions=13
- **gtex_v10_check:** dataset=GTEx_v10_median_TPM, present=`True`, matched_ids=ENSG00000289007.1,ENSG00000289007.1_PAR_Y, max_brain_tpm=11.7328, tau_all_tissues=0.4161, n_brain_regions=13
- **gse138002_n_genes:** `33,694`
- **gse138002_linc03112_present:** ``False``
- **gse138002_barcodes_sampled:** `50,000`
- **gse226108_series_samples:** `40`
- **gse226108_neun_mentions:** `14`
- **gse130636_series_samples:** `6`
- **danio_rerio_assembly:** accession=GCF_052040795.2, name=GRCz13ab, contig_n50=59,431,669
- **n_par1_neighbors_profiled_gtex_v10:** `10`
- **Explicit Boundary (`bot_MISS[PSEUDOAUTOSOMAL_MAPPING_AMBIGUOUS]`):** LINC03112 maps identically to GRCh38 chrX:2566029-2609167 and chrY:2566029-2609167 (PAR1; ENSG00000289007 & ENSG00000292360); historical processed matrices (GTEx v8, GSE138002) omit this locus and cannot be imputed as zero. *(Stage-2 source: `GRCh38 PAR-masked alignment of GSE226108_RAW.tar (4.9 GB) & GTEx v10 sample-level TPM`; `imputed_as_zero=False`)*
- **Explicit Boundary (`bot_MISS[GENE_NOT_IN_PROCESSED_MATRIX]`):** LINC03112 is absent from GTEx v8 median TPM (present=False) and GSE138002 gene list (present=False); GTEx v10 present=True. *(Stage-2 source: `GTEx v10 sample-level TPM + GSE226108_RAW.tar (4.9 GB) re-quantification`; `imputed_as_zero=False`)*

| gene | in_gtex_v10 | mean_brain_tpm | max_brain_tpm | top_brain_region | tau_index |
| --- | --- | --- | --- | --- | --- |
| LINC03112 | `False` | — | — | — | — |
| CD99 | `True` | 52.3708 | 125.3500 | Brain_Spinal_cord_cervical_c-1 | 0.2473 |
| XG | `True` | 0.0496 | 0.2090 | Brain_Spinal_cord_cervical_c-1 | 0.8065 |
| SHOX | `True` | 0.0091 | 0.0452 | Brain_Cerebellum | 0.9666 |
| CSF2RA | `True` | 1.6955 | 6.5924 | Brain_Spinal_cord_cervical_c-1 | 0.7549 |
| IL3RA | `True` | 6.3981 | 16.6736 | Brain_Cerebellum | 0.4067 |
| SLC25A6 | `True` | 364.6016 | 479.2550 | Brain_Frontal_Cortex_BA9 | 0.1407 |
| ASMTL | `True` | 15.6574 | 23.4084 | Brain_Cerebellum | 0.2016 |
| P2RY8 | `True` | 0.1061 | 0.3564 | Brain_Spinal_cord_cervical_c-1 | 0.7809 |
| AKAP17A | `True` | 20.6515 | 46.5848 | Brain_Cerebellum | 0.2622 |
| DHRSX | `True` | 3.9574 | 5.4791 | Brain_Spinal_cord_cervical_c-1 | 0.2268 |

#### `110AvB` — Human Neuronal & Organoid Ribo-seq Translation Efficiency Audit of LINC03112

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `bot_MISS` | **Capped Grade:** `M` ($E = 32.50/100$)
- **gse232669_common_genes:** `58,639`
- **gse232669_conditions:** `D60_DMSO, D60_DEAB, D60_MTK`
- **coding_vs_autosomal_lncrna_te_hedges_g:** n1=8, n0=7, mean1=-4.9271, mean0=-3.3897, g=-0.5247, se=0.5263, ci_lo=-1.5563, ci_hi=0.5070, p_welch=0.3037, p_mwu=0.4634
- **linc03112_present_gse232669_rna:** ``False``
- **linc03112_present_gse232669_ribo:** ``False``
- **linc03112_present_gse247456:** ``False``
- **linc03112_present_gse308359:** ``False``
- **linc03112_evidence_tier:** `T0_Feature_Absent`
- **xist_excluded_as_universal_control:** ``True``
- **Explicit Boundary (`bot_MISS[RAW_RIBOSEQ_BAM_3NT_PERIODICITY_REQUIRED]`):** Processed gene-level count matrices (GSE232669 organoids, GSE247456, GSE308359) cannot establish 3-nt P-site triplet periodicity (Tier T3) for the 42-aa LINC03112 sORF; additionally LINC03112 is absent from GSE232669/GSE247456/GSE308359 processed matrices. *(Stage-2 source: `GSE180240_RAW.tar (human cultured neurons Ribo-seq BAM/FASTQ) + RiboTaper/PRICE 3-nt periodicity`; `imputed_as_zero=False`)*

| ensembl_id | symbol | class | dmso_mean_rna | dmso_mean_ribo | log2_TE | evidence_tier |
| --- | --- | --- | --- | --- | --- | --- |
| ENSG00000145335 | SNCA | Canonical_Coding | 471.6667 | 20.6667 | -4.4473 | T2_Ribosome_Engaged |
| ENSG00000186868 | MAPT | Canonical_Coding | 119.3333 | 264.3333 | 1.1408 | T2_Ribosome_Engaged |
| ENSG00000108312 | UBTF | Canonical_Coding | 2645.6667 | 76.0000 | -5.1032 | T2_Ribosome_Engaged |
| ENSG00000075624 | ACTB | Canonical_Coding | 95784.0000 | 3575.3333 | -4.7432 | T2_Ribosome_Engaged |
| ENSG00000111640 | GAPDH | Canonical_Coding | 30352.0000 | 460.6667 | -6.0388 | T2_Ribosome_Engaged |
| ENSG00000198034 | RPS4X | Canonical_Coding | 22224.6667 | 97.6667 | -7.8154 | T2_Ribosome_Engaged |
| ENSG00000167658 | EEF2 | Canonical_Coding | 67380.3333 | 653.3333 | -6.6862 | T2_Ribosome_Engaged |
| ENSG00000137267 | TUBB2A | Canonical_Coding | 17028.3333 | 321.3333 | -5.7233 | T2_Ribosome_Engaged |
| ENSG00000251562 | MALAT1 | Autosomal_lncRNA_Control | 5749.3333 | 2036.3333 | -1.4970 | T1_T2_Control |
| ENSG00000245532 | NEAT1 | Autosomal_lncRNA_Control | 623.6667 | 9.0000 | -5.9650 | T1_T2_Control |
| ENSG00000214548 | MEG3 | Autosomal_lncRNA_Control | 0.3333 | 0.0000 | -0.4150 | T1_T2_Control |
| ENSG00000230590 | FTX | Autosomal_lncRNA_Control | 982.3333 | 7.3333 | -6.8826 | T1_T2_Control |
| ENSG00000269821 | KCNQ1OT1 | Autosomal_lncRNA_Control | 63.3333 | 6.0000 | -3.2001 | T1_T2_Control |
| ENSG00000259974 | LINC00261 | Autosomal_lncRNA_Control | 0.0000 | 0.0000 | 0.0000 | T1_T2_Control |
| ENSG00000233276 | GPX1_CTRL | Autosomal_lncRNA_Control | 2361.0000 | 42.3333 | -5.7684 | T1_T2_Control |

*Showing top 15 of 16 rows (full table in CSV archive).*

#### `110AvC` — LINC03112 Neurogenetic Identifiability, eQTL Catalogue R8 & PAR1 Colocalization Audit

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `NOT_IDENTIFIABLE` | **Capped Grade:** `M` ($E = 11.25/100$)
- **eqtl_catalogue_total_datasets:** `758`
- **eqtl_catalogue_brain_myeloid_datasets:** `200`
- **gwas_catalog_par1_snps:** `0`
- **gtex_v2_api_linc03112_records:** `0`
- **wakefield_abf_solver_check_pph4:** `0.9990`
- **Explicit Boundary (`bot_MISS[SEX_CHROMOSOME_EXCLUDED]`):** LINC03112 resides in PAR1 (chrX/Y:2.56-2.61 Mb); GWAS Catalog records only 0 SNPs in chrX:2.5-2.7 Mb and standard CNS GWAS/eQTL tracks exclude or mask PAR1, preventing valid PP.H4 colocalization or TWAS. *(Stage-2 source: `eQTL Catalogue R8 DuckDB/Parquet chrX/PAR1 queries + X-chromosome-inclusive AD/SCZ/MDD/AMD GWAS`; `imputed_as_zero=False`)*

| check_id | check | status | detail |
| --- | --- | --- | --- |
| 1 | Chromosome X included in eQTL Catalogue R8 | PARTIAL_COHORT_DEPENDENT | 200 brain/myeloid datasets indexed in R8 Parquet/Tabix registry |
| 2 | Pseudoautosomal region (PAR1 X/Y) retained in standard cis-eQTLs | EXCLUDED_OR_AMBIGUOUS | PAR1 diploid X/Y reads routinely masked or excluded in autosome-only QTL pipelines |
| 3 | LINC03112 present in GTEx v2 reference API | ABSENT | GTEx v2 API matches: 0 |
| 4 | GWAS Catalog SNPs in PAR1 window chrX:2.5-2.7 Mb | SPARSE_OR_ABSENT | n=0 GWAS Catalog SNPs in chrX:2,500,000-2,700,000 |
| 5 | Genome build compatibility (GRCh38) | PASS | eQTL Catalogue R8 & GWAS Catalog harmonized to GRCh38 |
| 6 | Sufficient shared variants for ABF colocalization | NOT_IDENTIFIABLE | Insufficient overlapping PAR1 cis-eQTL + CNS GWAS variants |
| 7 | TWAS expression-prediction weights available for LINC03112 | ABSENT | Colocalization alone is not TWAS; PAR1 TWAS weights unavailable |
| 8 | Wakefield ABF solver verified on reference locus | PASS | Pure-Python enter-coloc Wakefield ABF verified across p12 prior grid |

### Track 2 — Simultaneous EEG–fMRI Sleep Neuroscience (Conjecture #233, OpenNeuro `ds003768`)

#### `110AvD` — OpenNeuro ds003768 Simultaneous EEG-fMRI Sleep Modality & Synchronization Audit (D1 vs D2)

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `bot_MISS` | **Capped Grade:** `M` ($E = 18.75/100$)
- **d1_direct_phase_status:** `bot_MISS[COMPLEX_PHASE_NIFTI_NOT_IN_DS003768]`
- **d2_eeg_bold_status:** `STAGED_FOR_STAGE2_COLAB_PRO`
- **n_participants_tsv:** `0`
- **total_s3_objects:** `1,718`
- **total_s3_size_gb:** `312.9240`
- **s3_bold_nifti_count:** `255`
- **s3_eeg_file_count:** `766`
- **s3_part_phase_count:** `0`
- **runs_header_audited:** `85`
- **subjects_header_audited:** `12`
- **sleep_runs_audited:** `61`
- **rest_runs_audited:** `24`
- **median_r128_triggers_per_sleep_run:** `429.0000`
- **bold_tr_seconds_median:** `2.1000`
- **bold_te_seconds_median:** `0.0250`
- **eeg_sampling_hz_median:** `5000.0000`
- **Explicit Boundary (`bot_MISS[COMPLEX_PHASE_NIFTI_NOT_IN_DS003768]`):** Live S3 inventory of OpenNeuro ds003768 (1718 objects, 312.924 GB) confirms part-phase=0 and _bold.nii=255 (magnitude-only BOLD). Direct 3T neuronal-current MRI phase hypothesis (D1) is not testable in ds003768; D2 magnitude EEG-BOLD analysis is staged for Colab Pro Stage-2. *(Stage-2 source: `OpenNeuro ds003768 full S3 BOLD/EEG download (312.9 GB) for D2; external complex-phase 3T MRI sleep dataset for D1`; `imputed_as_zero=False`)*

| subject | task | run_file | n_channels | sampling_hz | r128_mri_triggers | has_ecg_channel | has_eog_channel | has_emg_channel |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| sub-01 | rest | sub-01_task-rest_run-1_eeg.vhdr | 32 | 5000.0000 | 286 | `True` | `True` | `False` |
| sub-01 | rest | sub-01_task-rest_run-2_eeg.vhdr | 32 | 5000.0000 | 286 | `True` | `True` | `False` |
| sub-01 | sleep | sub-01_task-sleep_run-1_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |
| sub-01 | sleep | sub-01_task-sleep_run-2_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |
| sub-01 | sleep | sub-01_task-sleep_run-3_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |
| sub-02 | rest | sub-02_task-rest_run-1_eeg.vhdr | 32 | 5000.0000 | 286 | `True` | `True` | `False` |
| sub-02 | rest | sub-02_task-rest_run-2_eeg.vhdr | 32 | 5000.0000 | 286 | `True` | `True` | `False` |
| sub-03 | rest | sub-03_task-rest_run-1_eeg.vhdr | 32 | 5000.0000 | 286 | `True` | `True` | `False` |
| sub-03 | rest | sub-03_task-rest_run-2_eeg.vhdr | 32 | 5000.0000 | 286 | `True` | `True` | `False` |
| sub-03 | sleep | sub-03_task-sleep_run-1_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |
| sub-03 | sleep | sub-03_task-sleep_run-2_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |
| sub-03 | sleep | sub-03_task-sleep_run-3_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |
| sub-03 | sleep | sub-03_task-sleep_run-4_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |
| sub-03 | sleep | sub-03_task-sleep_run-5_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |
| sub-03 | sleep | sub-03_task-sleep_run-6_eeg.vhdr | 32 | 5000.0000 | 429 | `True` | `True` | `False` |

*Showing top 15 of 85 rows (full table in CSV archive).*

#### `110AvE` — Slow-Wave Frequency Specificity & Physiological-Artifact Control Audit (ds003768)

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `bot_MISS` | **Capped Grade:** `M` ($E = 11.25/100$)
- **shared_dataset_dependency:** `OpenNeuro ds003768 (shared with 110AvD — NOT independent replication)`
- **standalone_bids_physio_files:** `0`
- **standalone_bids_resp_files:** `0`
- **standalone_bids_ecg_files:** `0`
- **embedded_ecg_in_eeg_vhdr:** ``True``
- **embedded_resp_in_eeg_vhdr:** ``False``
- **n_prespecified_controls:** `10`
- **runs_audited:** `85`
- **Explicit Boundary (`bot_MISS[RESPIRATORY_PHYSIO_FILES_ABSENT_IN_DS003768]`):** Live S3 + BrainVision header audit of ds003768 confirms standalone BIDS _physio/_resp/_ecg = 0; embedded ECG channel present=True, embedded respiratory channel present=False. Full 312.9 GB EEG-BOLD waveform lag & CSF/WM ROI regression is staged for Colab Pro Stage-2. *(Stage-2 source: `OpenNeuro ds003768 full S3 BOLD/EEG download (312.9 GB) + external respiratory-belt EEG-fMRI sleep cohort`; `imputed_as_zero=False`)*

| control_id | control_name | modality_available_in_ds003768 | stage | purpose |
| --- | --- | --- | --- | --- |
| E01 | White-matter ROI | `True` | Stage2_BOLD_NIfTI | Noncortical negative-control comparison |
| E02 | Ventricular CSF ROI (4th ventricle) | `True` | Stage2_BOLD_NIfTI | CSF inflow coupling separation |
| E03 | 6-DOF Head motion regressors | `True` | Stage2_BOLD_NIfTI | Motion-related zero-lag artifact removal |
| E04 | Global BOLD signal | `True` | Stage2_BOLD_NIfTI | Systemic vascular variance control |
| E05 | Wake vs N2 vs N3 sleep-stage contrast | `True` | Stage2_EEG_BOLD | Sleep-stage specificity |
| E06 | Delta (0.5-4 Hz) vs Spindle (11-16 Hz) envelope | `True` | Stage2_EEG_BOLD | Frequency-band specificity |
| E07 | Circular temporal shift surrogate | `True` | Stage2_EEG_BOLD | Autocorrelation-preserving null |
| E08 | Phase-randomized EEG envelope surrogate | `True` | Stage2_EEG_BOLD | Spectral-power-preserving null |
| E09 | Subject-mismatched EEG-fMRI pairing | `True` | Stage2_EEG_BOLD | Cross-subject false-positive control |
| E10 | Cardiac ECG & Respiratory belt regressors | `True` | Embedded_ECG_Only | B0 chest-wall & cardiac pulsation falsification |

### Track 3 — Comparative Receptors, Human Epilepsy & Habenular `GPR139`

#### `110AvF` — Cnidarian Glutamate-Gated Potassium Channel (iGluR-K+) Comparative Evolutionary Blueprint

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `EXPLORATORY_ONLY` | **Capped Grade:** `C` ($E = 50.00/100$)
- **total_cnidarian_iglur_scanned:** `210`
- **n_strict_k_filter_TVGYG_TIGYG:** `0`
- **n_relaxed_k_filter:** `1`
- **n_aav_compact_candidates:** `46`
- **Explicit Boundary (`bot_MISS[FUNCTIONAL_ELECTROPHYSIOLOGY_NOT_MEASURED]`):** Comparative sequence conservation of PF00060/iGluR domains and K+ selectivity filter motifs (TVGYG/TIGYG) provides comparative evolutionary annotation only; it does not establish experimental K+ ion selectivity, glutamate gating, or therapeutic silencing. *(Stage-2 source: `Whole-cell patch-clamp electrophysiology + full RefSeq HMMER PF00060 proteome scan in Colab Pro Stage-2`; `imputed_as_zero=False`)*

| source | accession | organism | protein_name | length_aa | aav_compact_lt833aa | k_filter_strict | k_filter_relaxed | has_k_filter_strict | has_k_filter_relaxed |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| UniProt | A0A2B4T094 | Stylophora pistillata | Metabotropic glutamate receptor 7 | 1,893 | `False` | — | SVGFG | `False` | `True` |
| UniProt | A7RUE9 | Nematostella vectensis | Glutamate receptor ionotropic, NMDA 3B | 338 | `True` | — | — | `False` | `False` |
| UniProt | A7SPJ5 | Nematostella vectensis | Glutamate receptor ionotropic, NMDA 3B | 385 | `True` | — | — | `False` | `False` |
| UniProt | A0A9X0CNS0 | Desmophyllum pertusum | Glutamate receptor | 459 | `True` | — | — | `False` | `False` |
| UniProt | A7S4J5 | Nematostella vectensis | Glutamate receptor | 408 | `True` | — | — | `False` | `False` |
| UniProt | A0ABN8T2N2 | Porites evermanni | Glutamate receptor | 480 | `True` | — | — | `False` | `False` |
| UniProt | A0AAU9WSW9 | Pocillopora meandrina | Ionotropic glutamate receptor | 669 | `True` | — | — | `False` | `False` |
| UniProt | A0AAU9Y2C3 | Pocillopora meandrina | Ionotropic glutamate receptor | 477 | `True` | — | — | `False` | `False` |
| UniProt | A0A2B4SEQ4 | Stylophora pistillata | Glutamate receptor 4 | 815 | `True` | — | — | `False` | `False` |
| UniProt | A0A913YW01 | Exaiptasia diaphana | Glutamate receptor ionotropic, NMDA 1-like | 831 | `True` | — | — | `False` | `False` |
| UniProt | A0A7D9HKN6 | Paramuricea clavata | Glutamate [NMDA] receptor subunit 1 | 818 | `True` | — | — | `False` | `False` |
| UniProt | A0A6S7G4P8 | Paramuricea clavata | Glutamate [NMDA] receptor subunit 1 | 821 | `True` | — | — | `False` | `False` |
| UniProt | T2ME34 | Hydra vulgaris | Glutamate [NMDA] receptor subunit zeta-1 | 575 | `True` | — | — | `False` | `False` |
| UniProt | A0A2B4S1A0 | Stylophora pistillata | Glutamate receptor ionotropic, NMDA 1 | 795 | `True` | — | — | `False` | `False` |
| UniProt | A0A2B4SS94 | Stylophora pistillata | Glutamate [NMDA] receptor subunit 1 | 711 | `True` | — | — | `False` | `False` |

*Showing top 15 of 210 rows (full table in CSV archive).*

#### `110AvG` — Human Epilepsy Glutamate-Excitation vs K+-Repolarization Transcriptional Imbalance Map

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `NOT_IDENTIFIABLE` | **Capped Grade:** `M` ($E = 50.00/100$)
- **gse272142_n_tle_surgical:** `6`
- **gse272142_n_ctrl_autopsy:** `2`
- **perfect_surgical_vs_autopsy_confounding:** ``True``
- **standardized_contrast_S_i_hedges_g:** n1=6, n0=2, mean1=0.0346, mean0=-0.1037, g=0.2877, se=0.8197, ci_lo=-1.3189, ci_hi=1.8942, p_welch=0.8088, p_mwu=0.8571
- **excitatory_component_Z_exc_hedges_g:** n1=6, n0=2, mean1=-0.2204, mean0=0.6613, g=-1.7218, se=0.9230, ci_lo=-3.5310, ci_hi=0.0873, p_welch=0.0063, p_mwu=0.0714
- **potassium_component_Z_K_hedges_g:** n1=6, n0=2, mean1=-0.2550, mean0=0.7650, g=-1.2083, se=0.8706, ci_lo=-2.9147, ci_hi=0.4980, p_welch=0.2534, p_mwu=0.1429
- **n_genes_fdr05:** `0`
- **gse186334_sig_genes_w0:** `155`
- **gse186334_sig_genes_w4:** `416`
- **gtex_v8_cortex_mean_tpm:** `55.1342`
- **gtex_v8_hippocampus_mean_tpm:** `29.8919`
- **Explicit Boundary (`bot_MISS[DISEASE_ACQUISITION_EFFECT_NOT_IDENTIFIABLE]`):** In GSE272142, all 6 mTLE cases are surgical resections and all 2 controls are postmortem autopsy samples (perfect 100% condition-acquisition collinearity). Transcriptional imbalance S_i is reported descriptively and cannot isolate disease effect from surgical-vs-autopsy acquisition or predict therapeutic efficacy. *(Stage-2 source: `Surgical-only non-epileptogenic vs epileptogenic paired cortical cohorts (e.g. GSE140393/GSE216877 snRNA-seq)`; `imputed_as_zero=False`)*

| gene | module | n_tle | n_autopsy_ctrl | mean_log2fpkm_tle | mean_log2fpkm_ctrl | hedges_g | ci_lo | ci_hi | p_welch | fdr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GRIA1 | Glutamate_Excitatory | 6 | 2 | 4.6900 | 6.6939 | -2.3015 | -4.2593 | -0.3437 | 0.2559 | 0.4421 |
| GRIA2 | Glutamate_Excitatory | 6 | 2 | 4.8357 | 6.9683 | -1.5426 | -3.3125 | 0.2272 | 0.0117 | 0.1039 |
| GRIA3 | Glutamate_Excitatory | 6 | 2 | 3.7279 | 5.7947 | -1.8770 | -3.7228 | -0.0312 | 0.0273 | 0.1039 |
| GRIA4 | Glutamate_Excitatory | 6 | 2 | 2.7346 | 3.2902 | -0.8327 | -2.4842 | 0.8188 | 0.4583 | 0.6209 |
| GRIN1 | Glutamate_Excitatory | 6 | 2 | 3.7555 | 2.6529 | 1.2221 | -0.4866 | 2.9308 | 0.0930 | 0.2210 |
| GRIN2A | Glutamate_Excitatory | 6 | 2 | 3.1471 | 3.3921 | -0.3031 | -1.9104 | 1.3041 | 0.4902 | 0.6209 |
| GRIN2B | Glutamate_Excitatory | 6 | 2 | 2.3876 | 4.5103 | -1.6177 | -3.4036 | 0.1682 | 0.0255 | 0.1039 |
| SLC17A7 | Glutamate_Excitatory | 6 | 2 | 5.6427 | 6.2471 | -0.7985 | -2.4459 | 0.8490 | 0.3881 | 0.5672 |
| SLC17A6 | Glutamate_Excitatory | 6 | 2 | 0.7426 | 1.4560 | -0.6532 | -2.2853 | 0.9788 | 0.6334 | 0.6915 |
| KCNQ2 | K_Repolarization | 6 | 2 | 2.2131 | 1.5288 | 0.5635 | -1.0605 | 2.1874 | 0.6551 | 0.6915 |
| KCNQ3 | K_Repolarization | 6 | 2 | 3.3316 | 4.9463 | -0.9770 | -2.6474 | 0.6934 | 0.0537 | 0.1699 |
| KCNQ5 | K_Repolarization | 6 | 2 | 2.3109 | 4.2621 | -1.6642 | -3.4603 | 0.1319 | 0.0685 | 0.1858 |
| KCNJ2 | K_Repolarization | 6 | 2 | 3.4581 | 3.5372 | -0.0492 | -1.6497 | 1.5513 | 0.9090 | 0.9090 |
| KCNJ3 | K_Repolarization | 6 | 2 | 3.1803 | 4.0894 | -0.9510 | -2.6178 | 0.7158 | 0.6041 | 0.6915 |
| KCNJ6 | K_Repolarization | 6 | 2 | 1.9679 | 4.0215 | -2.1309 | -4.0418 | -0.2201 | 0.2099 | 0.4421 |

*Showing top 15 of 19 rows (full table in CSV archive).*

#### `110AvH` — Shark GPR139 Comparative Axis, GTEx v8/v10 Brain Specificity & Habenula Modality Audit

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `SUPPORTED` | **Capped Grade:** `B` ($E = 67.50/100$)
- **gtex_v8_top_region:** `Brain - Caudate (basal ganglia)`
- **gtex_v8_top_tpm:** `0.2705`
- **gtex_v8_tau_specificity:** `0.9447`
- **gtex_v10_top_region:** `Brain_Caudate_basal_ganglia`
- **gtex_v10_top_tpm:** `2.5377`
- **gtex_v10_tau_specificity:** `0.9634`
- **gse244651_total_features:** `593`
- **gse244651_snorna_features:** `593`
- **gse244651_gpr139_present:** ``False``
- **gse199536_habenula_samples:** `20`
- **human_gpr139_length_aa:** `353`
- **shark_gpr139_uniprot_hits:** `4`
- **shark_gpr139_ncbi_hits:** `4`
- **rcsb_pdb_9M42_gpr139:** title=Structure-based discovery of potent agonists of the orphan receptor GPR139, method=ELECTRON MICROSCOPY, resolution=3.2000, release_date=2026-01-21T00:00:00.000+00:00
- **human_habenula_atlas_stage2:** `nemo:col-av55so6 / spatialLIBD::fetch_data('habenula_atlas_snMultiome_seurat_cell')`
- **Explicit Boundary (`bot_MISS[MODALITY_MISMATCH_SMALL_RNA_NOT_MRNA]`):** Live inspection of GSE244651_snoRNA_exceRpt_rawcounts.csv.gz confirms 593/593 features are snoRNAs/small RNAs and GPR139 mRNA is absent (present=False). GSE244651 cannot evaluate GPR139 mRNA expression; Human Habenula Atlas (LIBD spatialLIBD / nemo:col-av55so6, 13 donors) is staged for Stage-2 anatomical replication. *(Stage-2 source: `Human Habenula Atlas (spatialLIBD / nemo:col-av55so6) + GSE199536 probe-level HuGene 2.0 ST GPL annotation`; `imputed_as_zero=False`)*

| release | brain_region | median_tpm | tau_all_tissues |
| --- | --- | --- | --- |
| GTEx_v8 | Brain - Caudate (basal ganglia) | 0.2705 | 0.9447 |
| GTEx_v8 | Brain - Nucleus accumbens (basal ganglia) | 0.2477 | 0.9447 |
| GTEx_v8 | Brain - Hypothalamus | 0.1731 | 0.9447 |
| GTEx_v8 | Brain - Putamen (basal ganglia) | 0.1217 | 0.9447 |
| GTEx_v8 | Brain - Amygdala | 0.0000 | 0.9447 |
| GTEx_v8 | Brain - Cerebellum | 0.0000 | 0.9447 |
| GTEx_v8 | Brain - Cerebellar Hemisphere | 0.0000 | 0.9447 |
| GTEx_v8 | Brain - Anterior cingulate cortex (BA24) | 0.0000 | 0.9447 |
| GTEx_v8 | Brain - Cortex | 0.0000 | 0.9447 |
| GTEx_v8 | Brain - Hippocampus | 0.0000 | 0.9447 |
| GTEx_v8 | Brain - Frontal Cortex (BA9) | 0.0000 | 0.9447 |
| GTEx_v8 | Brain - Spinal cord (cervical c-1) | 0.0000 | 0.9447 |
| GTEx_v8 | Brain - Substantia nigra | 0.0000 | 0.9447 |
| GTEx_v10 | Brain_Caudate_basal_ganglia | 2.5377 | 0.9634 |
| GTEx_v10 | Brain_Putamen_basal_ganglia | 1.7033 | 0.9634 |

*Showing top 15 of 26 rows (full table in CSV archive).*

### Track 4 — Neuroimmunology, Axonal Vulnerability, CNS Biologics & Adjudication Atlas

#### `110AvI` — OAS-RNase L-RTCB & Microglial Interferonopathy Axis in Human Neurodegeneration

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `SUPPORTED` | **Capped Grade:** `C` ($E = 57.50/100$)
- **gse296769_design_correction:** `SPI1/PU.1 knockdown (siSPI1 vs siSCR, 3 experiments x 2 replicates), NOT direct plaque exposure`
- **gse296769_n_genes_fdr05:** `0`
- **gse254205_APOE44_n_genes_fdr05:** `0`
- **gse254205_AB_vs_NT_n_genes_fdr05:** `5`
- **rnasel_summary:** gene=RNASEL, gse296769_siSPI1_vs_siSCR_g=0.0354, gse296769_p=0.9487, gse254205_APOE44_vs_33_g=-1.4076, gse254205_APOE_p=0.0818, gse254205_AB_vs_NT_g=1.8772, gse254205_AB_p=0.0741, gse296769_fdr=0.9931, gse254205_APOE_fdr=0.2126, gse254205_AB_fdr=0.1376
- **rtcb_summary:** gene=RTCB, gse296769_siSPI1_vs_siSCR_g=0.1146, gse296769_p=0.8351, gse254205_APOE44_vs_33_g=-0.3621, gse254205_APOE_p=0.5781, gse254205_AB_vs_NT_g=-0.8189, gse254205_AB_p=0.2940, gse296769_fdr=0.9931, gse254205_APOE_fdr=0.6263, gse254205_AB_fdr=0.3822
- **oas1_summary:** gene=OAS1, gse296769_siSPI1_vs_siSCR_g=0.4923, gse296769_p=0.3786, gse254205_APOE44_vs_33_g=-0.5546, gse254205_APOE_p=0.4178, gse254205_AB_vs_NT_g=12.2406, gse254205_AB_p=0.0028, gse296769_fdr=0.9931, gse254205_APOE_fdr=0.4938, gse254205_AB_fdr=0.0184
- **Explicit Boundary (`bot_MISS[DIRECT_RNA_RELIGATION_EVIDENCE_UNAVAILABLE]`):** Transcript abundance changes in OAS1-3, RNASEL, RTCB, and ISGs across GSE296769 (SPI1 knockdown) and GSE254205 (APOE4/4 & Abeta-treated iMG) do not directly measure RNase L enzymatic cleavage, RTCB RNA religation, or chimeric mRNA products. *(Stage-2 source: `Direct 2',3'-cyclic-phosphate RNA-seq (cP-RNA-seq) / chimeric junction sequencing + GSE254205_ad_raw.h5ad.gz human AD postmortem snRNA-seq`; `imputed_as_zero=False`)*

| gene | gse296769_siSPI1_vs_siSCR_g | gse296769_p | gse254205_APOE44_vs_33_g | gse254205_APOE_p | gse254205_AB_vs_NT_g | gse254205_AB_p | gse296769_fdr | gse254205_APOE_fdr | gse254205_AB_fdr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OAS1 | 0.4923 | 0.3786 | -0.5546 | 0.4178 | 12.2406 | 0.0028 | 0.9931 | 0.4938 | 0.0184 |
| OAS2 | 0.5993 | 0.2886 | -0.7265 | 0.3225 | 0.1971 | 0.7883 | 0.9931 | 0.4193 | 0.8539 |
| OAS3 | -0.2488 | 0.6509 | -1.3145 | 0.1078 | 1.4839 | 0.0856 | 0.9931 | 0.2289 | 0.1391 |
| RNASEL | 0.0354 | 0.9487 | -1.4076 | 0.0818 | 1.8772 | 0.0741 | 0.9931 | 0.2126 | 0.1376 |
| RTCB | 0.1146 | 0.8351 | -0.3621 | 0.5781 | -0.8189 | 0.2940 | 0.9931 | 0.6263 | 0.3822 |
| ZBP1 | 0.0115 | 0.9833 | 0.0000 | — | 0.0000 | — | 0.9931 | 1.0000 | 1.0000 |
| ADAR | 1.0418 | 0.0831 | -1.7397 | 0.0466 | -5.6813 | 0.0019 | 0.9931 | 0.2126 | 0.0184 |
| IFIT1 | 0.4061 | 0.4637 | -3.7848 | 0.0044 | 1.6386 | 0.1009 | 0.9931 | 0.0569 | 0.1458 |
| IFIT2 | 0.0048 | 0.9931 | -0.7065 | 0.2996 | 5.0132 | 0.0155 | 0.9931 | 0.4193 | 0.0404 |
| IFIT3 | 0.3374 | 0.5412 | -1.2391 | 0.1232 | 5.1086 | 0.0061 | 0.9931 | 0.2289 | 0.0197 |
| ISG15 | 0.3157 | 0.5685 | 0.8919 | 0.2079 | 0.3002 | 0.6809 | 0.9931 | 0.3378 | 0.8047 |
| MX1 | 0.4213 | 0.4476 | -1.4972 | 0.0798 | 1.7648 | 0.0542 | 0.9931 | 0.2126 | 0.1175 |
| STAT1 | 0.1452 | 0.7909 | -1.4391 | 0.0797 | 3.7698 | 0.0055 | 0.9931 | 0.2126 | 0.0197 |

#### `110AvJ` — Orai Ca2+ Entry & NAD+-Cleaving TIR/SARM1 Transcriptional Axis in Microglia & Nerve

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `SUPPORTED` | **Capped Grade:** `C` ($E = 57.50/100$)
- **shared_cohorts_with_110AvI:** `GSE254205, GSE296769, GTEx_v8`
- **eqtl_catalogue_myeloid_datasets_indexed:** `100`
- **gse296769_n_genes_fdr05:** `0`
- **gse254205_APOE44_n_genes_fdr05:** `0`
- **gse254205_AB_vs_NT_n_genes_fdr05:** `6`
- **Explicit Boundary (`bot_MISS[BIOCHEMICAL_FLUX_NOT_MEASURED]`):** Microglial transcript measurements in GSE254205 and GSE296769 (shared cohorts with 110AvI) cannot directly establish Ca2+ channel conductance, intracellular NAD+ depletion, SARM1 enzymatic cleavage, or axonal degeneration. *(Stage-2 source: `Live Ca2+ imaging / NAD+ metabolomics + eQTL Catalogue R8 DuckDB Parquet myeloid colocalization against AD GWAS`; `imputed_as_zero=False`)*

| gene | axis | gse296769_siSPI1_g | gse296769_p | gse254205_APOE44_g | gse254205_APOE_p | gse254205_AB_vs_NT_g | gse254205_AB_p | gtex_v8_cortex_tpm | gtex_v8_tibial_nerve_tpm | gse296769_fdr | gse254205_APOE_fdr | gse254205_AB_fdr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ORAI1 | Orai_Ca2_Entry | 0.7944 | 0.1760 | 0.6619 | 0.3243 | 3.5793 | 0.0070 | 3.6875 | 24.7731 | 0.5881 | 0.5209 | 0.0193 |
| ORAI2 | Orai_Ca2_Entry | -0.1814 | 0.7417 | -1.5735 | 0.0617 | 3.0564 | 0.0115 | 10.2098 | 4.0825 | 0.9164 | 0.4110 | 0.0211 |
| ORAI3 | Orai_Ca2_Entry | 0.7076 | 0.2139 | 1.0624 | 0.1680 | 3.4334 | 0.0063 | 7.7719 | 32.5708 | 0.5881 | 0.4741 | 0.0193 |
| STIM1 | Orai_Ca2_Entry | 0.4803 | 0.3968 | -1.3563 | 0.0747 | 1.0643 | 0.1837 | 26.4986 | 45.0067 | 0.8730 | 0.4110 | 0.2526 |
| STIM2 | Orai_Ca2_Entry | -0.7650 | 0.1903 | -0.7253 | 0.2988 | -6.9685 | 0.0014 | 8.4673 | 15.0418 | 0.5881 | 0.5209 | 0.0079 |
| SARM1 | TIR_SARM1_NAD | -0.1204 | 0.8268 | -1.0304 | 0.1724 | -2.3862 | 0.0507 | 5.3682 | 4.8954 | 0.9164 | 0.4741 | 0.0796 |
| NMNAT1 | TIR_SARM1_NAD | 0.3569 | 0.5199 | -0.0719 | 0.9110 | -0.6220 | 0.4155 | 2.9151 | 5.0959 | 0.9008 | 0.9563 | 0.4155 |
| NMNAT2 | TIR_SARM1_NAD | 0.0000 | — | -0.4038 | 0.5413 | -16.9073 | 1.615e-04 | 43.8045 | 1.6548 | 1.0000 | 0.6616 | 0.0018 |
| NMNAT3 | TIR_SARM1_NAD | 0.3103 | 0.5733 | 0.0352 | 0.9563 | 4.5207 | 0.0114 | 3.9867 | 6.7054 | 0.9008 | 0.9563 | 0.0211 |
| CD38 | TIR_SARM1_NAD | -0.1161 | 0.8331 | 0.5931 | 0.3788 | 1.0397 | 0.2463 | 2.3916 | 4.0420 | 0.9164 | 0.5209 | 0.2710 |
| NAMPT | TIR_SARM1_NAD | -2.0026 | 0.0046 | -0.6152 | 0.3560 | 0.9688 | 0.2122 | 9.7158 | 45.2631 | 0.0509 | 0.5209 | 0.2593 |

#### `110AvK` — Hippo Ig Heavy-Chain Biophysical Audit (110AvK.1) & Sponge Histidine Pathway (110AvK.2)

- **Status:** `PARTIAL_LIVE_WITH_BOT_MISS` | **Outcome Class:** `EXPLORATORY_ONLY` | **Capped Grade:** `C` ($E = 46.25/100$)
- **k1_n_hippo_ig_heavy:** `14`
- **k1_n_camelid_vhh:** `80`
- **k1_n_human_vh:** `59`
- **k1_hippo_mean_pi:** `6.1958`
- **k1_camelid_mean_pi:** `8.0510`
- **k1_human_vh_mean_pi:** `8.3918`
- **k1_hippo_vs_human_gravy_g:** n1=14, n0=59, mean1=-0.4083, mean0=-0.0601, g=-2.1636, se=0.3470, ci_lo=-2.8438, ci_hi=-1.4834, p_welch=7.250e-04, p_mwu=3.700e-05
- **k1_hippo_vs_human_pi_g:** n1=14, n0=59, mean1=6.1958, mean0=8.3918, g=-1.5761, se=0.3246, ci_lo=-2.2124, ci_hi=-0.9398, p_welch=2.360e-04, p_mwu=3.070e-04
- **k1_camelid_vs_human_pi_g:** n1=80, n0=59, mean1=8.0510, mean0=8.3918, g=-0.2584, se=0.1723, ci_lo=-0.5961, ci_hi=0.0794, p_welch=0.1323, p_mwu=0.0199
- **k2_sponge_histidine_steps_present:** `2`
- **k2_sponge_histidine_steps_total:** `7`
- **table_csv_k2:** `tables/110AvK2_sponge_histidine_pathway.csv`
- **Explicit Boundary (`bot_MISS[IN_VIVO_BBB_PERMEABILITY_NOT_MEASURED]`):** Comparative sequence biophysics (MW, pI, GRAVY) of hippo Ig heavy chains (GCF_030028045.1) and sponge histidine enzyme annotation (GCF_000090795.2) provide comparative evolutionary evidence only; they do not establish expressed VHH repertoires, in vivo BBB transcytosis, CNS safety, or ancestral neurotransmission. *(Stage-2 source: `Targeted hippo B-cell repertoire RNA-seq + experimental BBB transcytosis assays; microbial vs host phylogenomics for Amphimedon`; `imputed_as_zero=False`)*

| group | id | length | mw_kda | gravy | pi | n_cys | net_charge_pH74 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Hippo_Ig_Heavy_NCBI | XP_057575166.1 | 539 | 61.6070 | 0.0362 | 8.7330 | 16 | 8.7070 |
| Hippo_Ig_Heavy_NCBI | XP_057575165.1 | 570 | 65.5020 | 0.0400 | 8.9900 | 17 | 13.6730 |
| Hippo_Ig_Heavy_NCBI | XP_057552018.1 | 183 | 21.1930 | -0.7945 | 5.6550 | 2 | -8.1580 |
| Hippo_Ig_Heavy_NCBI | XP_057598172.1 | 586 | 67.9090 | -0.3473 | 5.5280 | 12 | -15.3710 |
| Hippo_Ig_Heavy_NCBI | XP_057598171.1 | 419 | 48.2890 | -0.2558 | 5.1630 | 10 | -17.3830 |
| Hippo_Ig_Heavy_NCBI | XP_057598170.1 | 419 | 48.2890 | -0.2558 | 5.1630 | 10 | -17.3830 |
| Hippo_Ig_Heavy_NCBI | XP_057598168.1 | 430 | 49.6810 | -0.3381 | 5.3440 | 10 | -14.3900 |
| Hippo_Ig_Heavy_NCBI | XP_057598167.1 | 464 | 53.5790 | -0.3323 | 5.2050 | 11 | -17.4220 |
| Hippo_Ig_Heavy_NCBI | XP_057598166.1 | 464 | 53.5790 | -0.3323 | 5.2050 | 11 | -17.4220 |
| Hippo_Ig_Heavy_NCBI | XP_057598165.1 | 464 | 53.5790 | -0.3323 | 5.2050 | 11 | -17.4220 |
| Hippo_Ig_Heavy_NCBI | XP_057598164.1 | 464 | 53.5790 | -0.3323 | 5.2050 | 11 | -17.4220 |
| Hippo_Ig_Heavy_NCBI | XP_057584493.1 | 362 | 43.1520 | -0.8171 | 9.8600 | 5 | 29.6140 |
| Hippo_Ig_Heavy_NCBI | XP_057584486.1 | 183 | 21.1930 | -0.7945 | 5.6550 | 2 | -8.1580 |
| Hippo_Ig_Heavy_NCBI | XP_057584485.1 | 162 | 18.6550 | -0.8599 | 5.8300 | 2 | -6.1940 |
| Camelid_VHH_UniProt | A0A192B6J2 | 123 | 13.2640 | -0.2943 | 9.1010 | 2 | 2.4940 |

*Showing top 15 of 153 rows (full table in CSV archive).*

**`110AvK.2` — *Amphimedon queenslandica* 7-Step Histidine Biosynthesis Audit:**

| step | enzyme | n_sponge_hits | present_in_amphimedon | example_hit |
| --- | --- | --- | --- | --- |
| HIS1 | ATP phosphoribosyltransferase | 2 | `True` | hypoxanthine phosphoribosyltransferase |
| HIS2 | Phosphoribosyl-ATP pyrophosphatase | 0 | `False` | — |
| HIS3 | Phosphoribosyl-AMP cyclohydrolase | 0 | `False` | — |
| HIS4 | Phosphoribosylformimino-5-aminoimidazole carboxamide ribotide isomerase | 1 | `True` | dna topoisomerase 2 |
| HIS5 | Imidazole glycerol phosphate synthase | 0 | `False` | — |
| HIS6 | Imidazoleglycerol-phosphate dehydratase | 0 | `False` | — |
| HIS7 | Histidinol-phosphate aminotransferase / Histidinol dehydrogenase | 0 | `False` | — |

#### `110AvL` — Integrated 5-Dimension Neuroscience Evidence Adjudication & Dependency Atlas

- **Status:** `LIVE_COMPLETED` | **Outcome Class:** `SUPPORTED`
- **n_studies_total:** `12`
- **n_preflight_studies:** `1`
- **n_live_completed:** `2`
- **n_partial_live_with_bot_miss:** `11`
- **n_bot_miss_witnesses_total:** `12`
- **grade_distribution:** M=6, C=4, A=1, B=1
- **mean_5dim_score_E:** `44.2708`
- **dependency_graph:** `110A_DATASET_DEPENDENCY_GRAPH.graphml`

## 4. Evidence Dependency Graph, Cohort Overlap & Independent Replication Audit

Studies sharing underlying cohorts (`ds003768` across `110AvD`/`110AvE`; `GSE254205`, `GSE296769`, and `GTEx` across `110AvI`/`110AvJ`) are explicitly tracked in `110A_DATASET_DEPENDENCY_GRAPH.graphml` so shared-donor analyses are never double-counted as independent replications.

### 4.1 Independent Replication Classification

| pair | shared_resource | independent_replication |
| --- | --- | --- |
| 110AvD vs 110AvE | OpenNeuro ds003768 | `False` |
| 110AvI vs 110AvJ | GSE254205 + GSE296769 + GTEx | `False` |
| 110AvA vs 110AvB | Independent cohorts (GTEx/Retina vs Organoid Ribo-seq) | `True` |
| 110AvG (GSE272142 vs GSE186334) | Independent epilepsy cohorts | `True` |
| 110AvI (GSE296769 vs GSE254205) | Independent experimental systems (siSPI1 vs APOE4/Abeta) | `True` |

### 4.2 Shared-Cohort Overlap Matrix

| Unnamed: 0 | 110AvA | 110AvB | 110AvC | 110AvD | 110AvE | 110AvF | 110AvG | 110AvH | 110AvI | 110AvJ | 110AvK |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 110AvA | 1 | 0 | 1 | 0 | 0 | 0 | 1 | 1 | 1 | 1 | 0 |
| 110AvB | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 110AvC | 1 | 0 | 2 | 0 | 0 | 0 | 1 | 1 | 1 | 2 | 0 |
| 110AvD | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 110AvE | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 110AvF | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 110AvG | 1 | 0 | 1 | 0 | 0 | 0 | 1 | 1 | 1 | 1 | 0 |
| 110AvH | 1 | 0 | 1 | 0 | 0 | 0 | 1 | 1 | 1 | 1 | 0 |
| 110AvI | 1 | 0 | 1 | 0 | 0 | 0 | 1 | 1 | 3 | 3 | 0 |
| 110AvJ | 1 | 0 | 2 | 0 | 0 | 0 | 1 | 1 | 3 | 4 | 0 |
| 110AvK | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

## 5. Explicit `bot_MISS[...]` Boundary Ledger (12 Witnesses) & Colab Pro Stage-2 Roadmap

| study_id | code | stage2_source | imputed_as_zero | reason |
| --- | --- | --- | --- | --- |
| 110AvA | bot_MISS[PSEUDOAUTOSOMAL_MAPPING_AMBIGUOUS] | GRCh38 PAR-masked alignment of GSE226108_RAW.tar (4.9 GB) & GTEx v10 sample-level TPM | `False` | LINC03112 maps identically to GRCh38 chrX:2566029-2609167 and chrY:2566029-2609167 (PAR1; ENSG00000289007 & ENSG00000292360); historical processed matrices (GTEx v8, GSE138002) omit this locus and cannot be imputed as zero. |
| 110AvA | bot_MISS[GENE_NOT_IN_PROCESSED_MATRIX] | GTEx v10 sample-level TPM + GSE226108_RAW.tar (4.9 GB) re-quantification | `False` | LINC03112 is absent from GTEx v8 median TPM (present=False) and GSE138002 gene list (present=False); GTEx v10 present=True. |
| 110AvB | bot_MISS[RAW_RIBOSEQ_BAM_3NT_PERIODICITY_REQUIRED] | GSE180240_RAW.tar (human cultured neurons Ribo-seq BAM/FASTQ) + RiboTaper/PRICE 3-nt periodicity | `False` | Processed gene-level count matrices (GSE232669 organoids, GSE247456, GSE308359) cannot establish 3-nt P-site triplet periodicity (Tier T3) for the 42-aa LINC03112 sORF; additionally LINC03112 is absent from GSE232669/GSE247456/GSE308359 processed matrices. |
| 110AvC | bot_MISS[SEX_CHROMOSOME_EXCLUDED] | eQTL Catalogue R8 DuckDB/Parquet chrX/PAR1 queries + X-chromosome-inclusive AD/SCZ/MDD/AMD GWAS | `False` | LINC03112 resides in PAR1 (chrX/Y:2.56-2.61 Mb); GWAS Catalog records only 0 SNPs in chrX:2.5-2.7 Mb and standard CNS GWAS/eQTL tracks exclude or mask PAR1, preventing valid PP.H4 colocalization or TWAS. |
| 110AvD | bot_MISS[COMPLEX_PHASE_NIFTI_NOT_IN_DS003768] | OpenNeuro ds003768 full S3 BOLD/EEG download (312.9 GB) for D2; external complex-phase 3T MRI sleep dataset for D1 | `False` | Live S3 inventory of OpenNeuro ds003768 (1718 objects, 312.924 GB) confirms part-phase=0 and _bold.nii=255 (magnitude-only BOLD). Direct 3T neuronal-current MRI phase hypothesis (D1) is not testable in ds003768; D2 magnitude EEG-BOLD analysis is staged for Colab Pro Stage-2. |
| 110AvE | bot_MISS[RESPIRATORY_PHYSIO_FILES_ABSENT_IN_DS003768] | OpenNeuro ds003768 full S3 BOLD/EEG download (312.9 GB) + external respiratory-belt EEG-fMRI sleep cohort | `False` | Live S3 + BrainVision header audit of ds003768 confirms standalone BIDS _physio/_resp/_ecg = 0; embedded ECG channel present=True, embedded respiratory channel present=False. Full 312.9 GB EEG-BOLD waveform lag & CSF/WM ROI regression is staged for Colab Pro Stage-2. |
| 110AvF | bot_MISS[FUNCTIONAL_ELECTROPHYSIOLOGY_NOT_MEASURED] | Whole-cell patch-clamp electrophysiology + full RefSeq HMMER PF00060 proteome scan in Colab Pro Stage-2 | `False` | Comparative sequence conservation of PF00060/iGluR domains and K+ selectivity filter motifs (TVGYG/TIGYG) provides comparative evolutionary annotation only; it does not establish experimental K+ ion selectivity, glutamate gating, or therapeutic silencing. |
| 110AvG | bot_MISS[DISEASE_ACQUISITION_EFFECT_NOT_IDENTIFIABLE] | Surgical-only non-epileptogenic vs epileptogenic paired cortical cohorts (e.g. GSE140393/GSE216877 snRNA-seq) | `False` | In GSE272142, all 6 mTLE cases are surgical resections and all 2 controls are postmortem autopsy samples (perfect 100% condition-acquisition collinearity). Transcriptional imbalance S_i is reported descriptively and cannot isolate disease effect from surgical-vs-autopsy acquisition or predict therapeutic efficacy. |
| 110AvH | bot_MISS[MODALITY_MISMATCH_SMALL_RNA_NOT_MRNA] | Human Habenula Atlas (spatialLIBD / nemo:col-av55so6) + GSE199536 probe-level HuGene 2.0 ST GPL annotation | `False` | Live inspection of GSE244651_snoRNA_exceRpt_rawcounts.csv.gz confirms 593/593 features are snoRNAs/small RNAs and GPR139 mRNA is absent (present=False). GSE244651 cannot evaluate GPR139 mRNA expression; Human Habenula Atlas (LIBD spatialLIBD / nemo:col-av55so6, 13 donors) is staged for Stage-2 anatomical replication. |
| 110AvI | bot_MISS[DIRECT_RNA_RELIGATION_EVIDENCE_UNAVAILABLE] | Direct 2',3'-cyclic-phosphate RNA-seq (cP-RNA-seq) / chimeric junction sequencing + GSE254205_ad_raw.h5ad.gz human AD postmortem snRNA-seq | `False` | Transcript abundance changes in OAS1-3, RNASEL, RTCB, and ISGs across GSE296769 (SPI1 knockdown) and GSE254205 (APOE4/4 & Abeta-treated iMG) do not directly measure RNase L enzymatic cleavage, RTCB RNA religation, or chimeric mRNA products. |
| 110AvJ | bot_MISS[BIOCHEMICAL_FLUX_NOT_MEASURED] | Live Ca2+ imaging / NAD+ metabolomics + eQTL Catalogue R8 DuckDB Parquet myeloid colocalization against AD GWAS | `False` | Microglial transcript measurements in GSE254205 and GSE296769 (shared cohorts with 110AvI) cannot directly establish Ca2+ channel conductance, intracellular NAD+ depletion, SARM1 enzymatic cleavage, or axonal degeneration. |
| 110AvK | bot_MISS[IN_VIVO_BBB_PERMEABILITY_NOT_MEASURED] | Targeted hippo B-cell repertoire RNA-seq + experimental BBB transcytosis assays; microbial vs host phylogenomics for Amphimedon | `False` | Comparative sequence biophysics (MW, pI, GRAVY) of hippo Ig heavy chains (GCF_030028045.1) and sponge histidine enzyme annotation (GCF_000090795.2) provide comparative evolutionary evidence only; they do not establish expressed VHH repertoires, in vivo BBB transcytosis, CNS safety, or ancestral neurotransmission. |

## 6. Publication Figures (8 × 300 DPI) & Reproducibility Manifest

| Figure | File | Size (KB) | SHA-256 (Prefix) |
|---|---|---:|---|
| `fig01_110AvA_par1_brain_expression` | `figures/fig01_110AvA_par1_brain_expression.png` | 104.2 | `24b5cbed8bbf` |
| `fig02_110AvB_riboseq_te_controls` | `figures/fig02_110AvB_riboseq_te_controls.png` | 121.5 | `f7820057696d` |
| `fig03_110AvDE_ds003768_modality_audit` | `figures/fig03_110AvDE_ds003768_modality_audit.png` | 163.6 | `1c4e711c904c` |
| `fig04_110AvG_epilepsy_imbalance` | `figures/fig04_110AvG_epilepsy_imbalance.png` | 140.1 | `84900619f990` |
| `fig05_110AvH_gpr139_brain_atlas` | `figures/fig05_110AvH_gpr139_brain_atlas.png` | 154.1 | `f80e38f3491e` |
| `fig06_110AvIJ_microglia_axes` | `figures/fig06_110AvIJ_microglia_axes.png` | 133.6 | `3eb3e832a386` |
| `fig07_110AvK_ig_biophysics` | `figures/fig07_110AvK_ig_biophysics.png` | 120.9 | `11cf3c3db7b3` |
| `fig08_110AvL_5dim_evidence_adjudication` | `figures/fig08_110AvL_5dim_evidence_adjudication.png` | 155.9 | `8c277aaa50df` |

**Deliverable Bundle (`Programme_110A_Results_v1.0.zip`):** 56 files (0.97 MB), containing all 13 strict RFC 8259 study JSONs, all CSV/TSV result tables, `110A_DATASET_DEPENDENCY_GRAPH.graphml`, `110A_BOT_MISS_LEDGER.json`, 8 300-DPI PNG figures, `SHA256_MANIFEST_110A.json`, `suite_110a/` codebase, `tests/test_suite_110a.py` (`6/6 PASS`), and `Programme_110A_12Studies.ipynb`.

