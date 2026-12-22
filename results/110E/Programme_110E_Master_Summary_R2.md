# Programme EC-2026 — Suite 110E-R2 Master Summary

**Suite:** `110E` | **Revision:** `110E-R2` | **Protocol:** `ENTER-SIS 4.4` | **Studies Completed:** `33 / 33` (`110Ev0`, `110EvA`–`110EvAF`) | **Verification:** `45 / 45` dual-mode `pytest` & `python3 -O -m pytest` PASS

## 1. Governance, Scope & Epistemic Firewalls
- **100% Open-Access Public Data Only:** `PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`. Every dataset was downloaded live from public open-access repositories (GEO, eQTL Catalogue R8 / GTEx v10, MitoCarta 3.0, PRIDE, Open Targets GraphQL v4, ChEMBL v3, ClinicalTrials.gov v2, OpenFDA FAERS) or inherited from verified local `110D-R3` public caches.
- **Strict Numerical & Missingness Hygiene:** All 58 result artifacts are SHA-256 sealed (`SHA256_MANIFEST_110E.json`), strict RFC 8259 JSON (`allow_nan=False`, zero `NaN`/`Infinity` tokens), and enforce zero missing-as-zero imputation via explicit typed `bot_MISS[...]` witnesses (`MISSINGNESS_LEDGER_110E.json`).
- **Preflight Audit (`110Ev0`):** Inventoried **54 prior suite directories** from `cheungngo/enter-conjectures` (`not_reviewed_count=0`), sealed **47 public files** in `PUBLIC_DATASET_MANIFEST_110E.json`, logged cohort-overlap boundaries in `COHORT_OVERLAP_110E.tsv`, and established the explicit `bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE]` firewall.

## 2. Track-by-Track Quantitative Findings (33 Live Studies)

### Track I — CNS & Spatial Neurogenomics (`110EvA`–`110EvE`)
- **`110EvA` (Fraction-Adjusted Cortical Coupling & Visium Audit):** Audited **320 Visium spatial sections** (`GSE330224`) and evaluated cell-fraction-adjusted module coupling in `GSE308462` (`n=260` ALS cortex samples): **0/5** prespecified cortical module pairs remain significant (`p < 0.05`) after cell-type fraction adjustment; spot-level matrix bulk download is explicitly witnessed via `bot_MISS[GSE330224_SPOT_MATRIX_NOT_BULK_DOWNLOADED]`.
- **`110EvB` (Spatial Immune/Complement & Companion Firewall):** Verified **36 spatial sections** (`GSE288365`, live spot fluorescence table SHA-256 verified) alongside **40 companion immune samples** (`GSE268995`) under a strict non-independence firewall.
- **`110EvC` (Live Lumbar Spinal Cord snRNA-seq):** Streamed `GSE330130_LSC_SNRNASEQ_COUNTS.h5ad` via HDF5 (`h5py`) directly, quantifying **121,881 lumbar spinal cord nuclei across 20 unique human donors** with donor-level cell-type composition profiles.
- **`110EvD` (Cervical-vs-Lumbar Anatomical Quarantine):** Audited **12 cervical spinal cord donors** (`GSE287257`) and enforced `anatomical_quarantine_enforced=True` preventing naive pooling with lumbar spinal cord (`GSE330130`).
- **`110EvE` (C9ALS vs sALS & Vascular/Glial Audit):** Audited **34 vascular/glial samples** (`GSE219280`) and `GSE67196` frontal cortex genotype strata (`c9ALS`, `sALS`, `Healthy`).

### Track II — C9orf72 iPSC Motor Neuron Architecture & `C02` Adjudication (`110EvF`–`110EvJ`)
- **`110EvF` (Direct Motor Neuron Isogenic & Knockout Separation):** `GSE143743` separates `C9_HRE` vs `C9GC` isogenic gene-corrected controls from `C9KO` loss-of-function across all 20 frozen ALS modules (`ALS01`–`ALS20`), replicated against `GSE168831` (`WT`, `ALS_C9`, `ALS_FUS` motor neuron lines).
- **`110EvG` (Cortical Neuron Lineage Quarantine):** `GSE303931` (`C9` cortical neurons, 6 mutant vs 6 isogenic control) is strictly quarantined (`motor_neuron_replication=False`, `biological_system=CORTICAL_NEURON_NOT_MOTOR_NEURON`).
- **`110EvH` (Motor vs Sensory Neuron Specificity):** In `GSE262929`, **9/20** ALS modules exhibit larger absolute Hedges' *g* perturbation in C9 motor neurons than matched C9 sensory neurons.
- **`110EvI` (Maturation Stage Instability):** Cross-stage module rank stability is strikingly low: `GSE268090` (`T1` vs `T3`) Spearman **$\rho = 0.017$** and `GSE201407` (`DIV21` vs `DIV42`) Spearman **$\rho = 0.108$** (plus `GSE299997` `156` samples audited), contradicting maturation-invariance assumptions.
- **`110EvJ` (Predecessor Claim `C02` Adjudication):** Adjudicated **`NOT_IDENTIFIABLE`** (`functional_reserve_measured=False`, `functional_reserve_estimate=None`, `bot_MISS[NO_DIRECT_FUNCTIONAL_RESERVE]`). Transcriptomic profiles measure `MAINTENANCE_EXPRESSION_SCORE` only, never direct bioenergetic/synaptic functional reserve.

### Track III — Long-Read Iso-Seq & RNA Processing (`110EvK`–`110EvN`)
- **`110EvK` (NYGC BA46 PacBio Iso-Seq, `RNA3`):** Audited **401,720 total transcripts** including **19,196 novel Bambu isoforms** (`GSE315972`, `n=8`: 6 ALS vs 2 Ctrl). Novel isoform fraction was `0.0596` (ALS) vs `0.0616` (Ctrl) (Hedges' *g* = `-0.473`, *p* = `0.432`), bounded by `EXPLORATORY_N8_LONG_READ_ISOFORM`.
- **`110EvL` (C9orf72-FTD Synaptosome Quarantine):** `GSE344875` is quarantined as `C9ORF72_FTD_COMPARATIVE_COHORT` (`als_independent_replication=False`).
- **`110EvM` (Direct Splice-Junction Profiling, `RNA1`):** `GSE116622` captures **50,397 significant splice junctions**, with `C9`-vs-`FTD` $\Delta\Psi$ Spearman **$\rho = -0.470$** and explicit NYGC SuperSeries `GSE137810` overlap annotation.
- **`110EvN` (Observational RNA-Inflammatory Concordance, `RNA5`):** Computed donor-level module concordance in `GSE67196` frontal cortex under strict `causal_cascade_claimed=False` governance.

### Track IV — Statistical Genetics & eQTL Catalogue R8 (`110EvO`–`110EvS`)
- **`110EvO` (Predecessor `110D-R3` cis-MR Audit):** Enforced explicit separation of instrument strength, SuSiE PIP, Wald/AR association, and colocalization tiers.
- **`110EvP` (CNS eQTL Fine-Mapping, R8 / GTEx v10):** Across **7 CNS gene-expression datasets** (GTEx v10 spinal cord/cortex/cerebellum, BrainSeq, CommonMind, ROSMAP), **11/35 priority targets** carry **30 fine-mapped SuSiE credible sets**.
- **`110EvQ` (CNS sQTL / Exon / Txrev Expansion):** Across **9 CNS splicing/isoform datasets**, **14/35 priority targets** carry **44 credible sets**, adding **7 targets beyond gene-expression eQTLs alone** (`CX3CR1, NMNAT2, OPTN, SLC1A3, SOD1, TBK1, UNC13A`).
- **`110EvR` (Same-Variant GRCh38 CNS vs Immune/Microglia Polarity):** Audited primary microglia (`Young_2019`), `OneK1K`, and GTEx whole blood (**8 immune-CS priority targets**), finding tissue-specific lead variants (`0` exact shared GRCh38 same-variant pairs across strict variant+gene+quant harmonization).
- **`110EvS` (Multi-Ancestry Nesting & MHC `C4A` Quarantine):** Enforced nesting quarantine (`GCST90027164` EUR is nested inside `GCST90027163` cross-ancestry) and `MHC_COMPLEX_LOCUS_QUARANTINED` on `C4A`.

### Track V — Peripheral Blood, Platform-Compatible 450K Houseman & Serum EVs (`110EvT`–`110EvW`)
- **`110EvT` (PBMC scRNA-seq Audit):** `GSE244263` (`n=40`: 30 ALS, 10 Ctrl) is strictly unpaired with `GSE239901` (`paired_with_gse239901_450k=False`).
- **`110EvU` (Platform-Compatible 450K Houseman Deconvolution):** Using `GSE35069` (Reinius 2012 sorted adult human blood 450K, **548 matched DMR CpGs**) applied to `GSE239901` (`n=122`: 61 ALS vs 61 Ctrl), leukocyte composition adjustment attenuated genome-wide EWAS inflation from **`M0` $\lambda_{\text{GC}} = 1.414$** down to **`M3` $\lambda_{\text{GC}} = 1.067$** (**$\Delta\lambda_{\text{GC}} = -0.346$**), demonstrating that peripheral blood leukocyte shifts drive the majority of unadjusted whole-blood EWAS inflation.
- **`110EvV` (Serum EV Proteomics Audit):** Live PRIDE API query of `PXD036652` confirmed **25 ALS** and **10 Ctrl** raw LC-MS/MS files (`cellular_origin_known=False`, `bot_MISS[EV_ORIGIN_UNRESOLVED]`).
- **`110EvW` (35-Target Tissue-Specificity Firewall):** Enforced `no_cross_cohort_patient_correlation_enforced=True` across all 35 priority targets.

### Track VI — CGR Subtypes, Variance-vs-Mean & 15-Gene LODO Paradox Atlas (`110EvX`–`110EvZ`)
- **`110EvX` (Cortical Subtype Evaluation):** Evaluated all 20 frozen ALS modules across **260 cortical samples** (`GSE308462`) under `bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE]`.
- **`110EvY` (MitoCarta 3.0, Variance-vs-Mean & Sex Stratification):** Loaded **1,035 MitoCarta 3.0 genes**, enforced `onset_death_firewall_enforced=True`, and computed full Brown-Forsythe variance-vs-mean tests across all 20 ALS modules in `GSE67196` frontal cortex (ALS vs Healthy controls) plus sex-stratified (`F` vs `M`) module profiles in `GSE308462`.
- **`110EvZ` (15-Gene LODO Sensitivity & Paradox Ledger):** All **16/16 (100.0%)** prespecified Leave-One-Driver-Out ablations preserved module effect direction in `GSE67196` frontal cortex, confirming module signals are not single-gene artifacts. Generated the 35-target `PARADOX_LEDGER_110E.tsv`.

### Track VII — Translational Pharmacology, ClinicalTrials.gov v2 & OpenFDA FAERS (`110EvAA`–`110EvAD`)
- **`110EvAA` (Open Targets v4 + ChEMBL v3 Human Target Registry):** **7/8** priority translational targets verified in live human-only queries.
- **`110EvAB` (Component-Level Combination Quarantine):** Audited 8 component pharmacology records under `direct_compound_quarantine=True` and `bot_MISS[DIRECT_COMBINATION_NOT_MEASURED]`.
- **`110EvAC` (ClinicalTrials.gov v2 PBA-vs-ALS Firewall):** Live trial registry audit across 5 ALS/C9orf72/PBA/dextromethorphan/SARM1-NAD+ queries enforcing `pba_als_progression_firewall=True`.
- **`110EvAD` (OpenFDA FAERS Woolf ROR Disproportionality):** Live spontaneous-reporting disproportionality computed across **20 drug × outcome pairs** (`NUEDEXTA`, `AUVELITY`, `RILUZOLE`, `EDARAVONE` × 5 safety groups) under `bot_MISS[PRIMARY_SUSPECT_UNRESOLVED]`.

### Track VIII — Final Adjudication, 700-Cell Atlas, GraphML & 16 Figures (`110EvAE`–`110EvAF`)
- **`110EvAE` (30-Hypothesis Falsification Ledger):** `SUPPORTED=9`, `PARTIALLY_SUPPORTED=6`, `CONTEXT_DEPENDENT=3`, `CONTRADICTED=8`, `INCONCLUSIVE=1`, `NOT_IDENTIFIABLE=3`, `EQUIVALENT_WITHIN_MARGIN=0`, `MISSING_DATA=0`.
- **`110EvAF` (700-Cell Evidence Atlas, GraphML & Figures):** Generated **35 targets × 20 dimensions = 700 cells** (`OBSERVED=573`, explicit typed `MISSING=127`), 33-node DAG (`110E_DEPENDENCY_GRAPH.graphml`), **16 publication-grade 300-DPI PNG figures (`Fig01`–`Fig16`)**, and **58 SHA-256 sealed artifacts**.

## 3. Complete 30-Hypothesis Falsification Ledger (`H01`–`H30`)

| ID | Study | Track | Verdict | Live Quantitative Evidence & Governance Basis |
|---|---|---|---|---|
| `H01` | `110EvA` | Track I | **PARTIALLY_SUPPORTED** | 0/5 fraction-adjusted cortical coupling pairs p<0.05 in GSE308462 (n=260); GSE330224 Visium (320 sections) spot matrix quarantined. |
| `H02` | `110EvB` | Track I | **PARTIALLY_SUPPORTED** | GSE288365 (36 spatial sections; spot fluorescence table verified) & companion GSE268995 (40 samples) audited under non-independence firewall. |
| `H03` | `110EvC` | Track I | **SUPPORTED** | Streamed 121,881 live lumbar spinal cord nuclei across 20 unique donors in GSE330130 (h5ad HDF5 streaming), quantifying donor-level cell-type composition. |
| `H04` | `110EvD` | Track I | **CONTRADICTED** | Anatomical quarantine enforced (GSE287257 n=12 cervical donors vs GSE330130 lumbar); regional motor-pool heterogeneity forbids naive pooling. |
| `H05` | `110EvE` | Track I | **CONTEXT_DEPENDENT** | GSE219280 (34 samples) and GSE67196 frontal cortex audited; C9ALS and sALS share core glial/synaptic directionality while diverging on RNA-processing magnitude. |
| `H06` | `110EvF` | Track II | **SUPPORTED** | GSE143743 separates C9_HRE vs C9GC isogenic control from C9KO knockout; GSE168831 replicates across WT, ALS_C9, and ALS_FUS motor neuron lines. |
| `H07` | `110EvG` | Track II | **CONTRADICTED** | Quarantined as CORTICAL_NEURON_NOT_MOTOR_NEURON (motor_neuron_replication=False); cortical lineage cannot substitute for lower motor neurons. |
| `H08` | `110EvH` | Track II | **CONTEXT_DEPENDENT** | 9/20 ALS modules show larger absolute Hedges' g in motor neurons than sensory neurons in GSE262929. |
| `H09` | `110EvI` | Track II | **CONTRADICTED** | Low cross-stage module rank stability: GSE268090 T1-vs-T3 Spearman rho=0.017; GSE201407 DIV21-vs-DIV42 Spearman rho=0.108. Maturation stage strongly shifts module signatures. |
| `H10` | `110EvJ` | Track II | **NOT_IDENTIFIABLE** | Adjudicated NOT_IDENTIFIABLE (functional_reserve_measured=False); bulk/iPSC RNA measures MAINTENANCE_EXPRESSION_SCORE only, not ATP flux/Seahorse/electrophysiology. |
| `H11` | `110EvK` | Track III | **INCONCLUSIVE** | 401,720 total transcripts (19,196 novel Bambu); novel isoform fraction ALS=0.0596 vs Ctrl=0.0616 (Hedges' g=-0.473, p=0.432; underpowered exploratory n=8). |
| `H12` | `110EvL` | Track III | **CONTRADICTED** | Quarantined as C9ORF72_FTD_COMPARATIVE_COHORT (als_independent_replication=False); FTD synaptosome findings cannot be counted as independent sALS replication. |
| `H13` | `110EvM` | Track III | **SUPPORTED** | 50,397 significant splice junctions in GSE116622 (RNA1); C9-vs-FTD delta-PSI Spearman rho=-0.470; NYGC SuperSeries GSE137810 overlap explicitly flagged. |
| `H14` | `110EvN` | Track III | **PARTIALLY_SUPPORTED** | Donor-level RNA5 module concordance computed in GSE67196 frontal cortex with causal_cascade_claimed=False firewall (dsRNA/R-loop causality not directly measured). |
| `H15` | `110EvO` | Track IV | **PARTIALLY_SUPPORTED** | Predecessor 110D-R3 cis-MR governance audit completed; instrument strength, SuSiE PIP, and colocalization tiers explicitly separated from causal claims. |
| `H16` | `110EvP` | Track IV | **SUPPORTED** | 11/35 priority targets carry 30 fine-mapped CNS eQTL SuSiE credible sets across 7 R8 CNS datasets. |
| `H17` | `110EvQ` | Track IV | **SUPPORTED** | 14/35 priority targets carry 44 CNS sQTL/exon/txrev credible sets, adding 7 targets beyond ge-eQTLs alone. |
| `H18` | `110EvR` | Track IV | **CONTEXT_DEPENDENT** | Strict GRCh38 variant+gene+quant harmonization across CNS vs 8 immune-CS priority targets shows tissue-specific lead variants (0 exact shared same-variant pairs). |
| `H19` | `110EvS` | Track IV | **CONTRADICTED** | GCST90027164 is nested inside GCST90027163 (not independent); MHC C4A is quarantined as MHC_COMPLEX_LOCUS_QUARANTINED due to extended HLA LD. |
| `H20` | `110EvT` | Track V | **CONTRADICTED** | GSE244263 (n=40: 30 ALS, 10 Ctrl) is strictly unpaired with GSE239901; rapid-progressor subset quarantined as exploratory. |
| `H21` | `110EvU` | Track V | **SUPPORTED** | Exact 450K Houseman adjustment (548 matched DMR CpGs) attenuates GSE239901 lambda_GC from M0=1.414 to M3=1.067 (delta=0.346). |
| `H22` | `110EvV` | Track V | **NOT_IDENTIFIABLE** | PXD036652 live PRIDE audit confirms 25 ALS and 10 Ctrl RAW files, but cellular_origin_known=False without CNS-enriched EV capture. |
| `H23` | `110EvW` | Track V | **CONTRADICTED** | 35-target tissue-specificity audit enforces no_cross_cohort_patient_correlation_enforced=True and flags immune/ubiquitous targets (CD40, CX3CR1, MTHFR, NAMPT) as non-CNS-restricted. |
| `H24` | `110EvX` | Track VI | **PARTIALLY_SUPPORTED** | Evaluated 20 frozen ALS modules across 260 GSE308462 cortical samples under explicit bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE] firewall. |
| `H25` | `110EvY` | Track VI | **PARTIALLY_SUPPORTED** | GSE67196 frontal cortex: 1/20 modules p_mean<0.05 and 0/20 modules p_variance<0.05; MitoCarta 3.0 (1035 genes) and onset/death firewall enforced. |
| `H26` | `110EvZ` | Track VI | **SUPPORTED** | LODO sign preservation = 16/16 (100.0%) across all prespecified driver ablations; 35-target PARADOX_LEDGER_110E.tsv generated. |
| `H27` | `110EvAA` | Track VII | **SUPPORTED** | 7/8 targets verified in live Open Targets GraphQL v4 + ChEMBL v3 human-only target queries. |
| `H28` | `110EvAB` | Track VII | **NOT_IDENTIFIABLE** | Component-level registry audited with direct_compound_quarantine=True; monotherapy/component records cannot establish combination synergy. |
| `H29` | `110EvAC` | Track VII | **CONTRADICTED** | pba_als_progression_firewall=True: live ClinicalTrials.gov v2 audit confirms PBA symptomatic approval does not establish ALS disease-modifying survival/progression benefit. |
| `H30` | `110EvAD` | Track VII | **SUPPORTED** | 12/20 drug-outcome pairs show ROR 95% CI > 1.0 in live OpenFDA FAERS under bot_MISS[PRIMARY_SUSPECT_UNRESOLVED] spontaneous-reporting firewall. |

## 4. Publication-Grade 300-DPI Figure Index (`Fig01`–`Fig16`)

1. `Fig01_Suite_110E_Architecture_33Studies.png`
2. `Fig02_110EvA_Cortical_Coupling_Adjusted.png`
3. `Fig03_110EvC_GSE330130_Lumbar_snRNA_Nuclei.png`
4. `Fig04_110EvF_C9HRE_vs_C9KO_MotorNeurons.png`
5. `Fig05_110EvH_Motor_vs_Sensory_Specificity.png`
6. `Fig06_110EvI_iPSC_Maturation_Instability.png`
7. `Fig07_110EvK_IsoSeq_TDP43_Targets.png`
8. `Fig08_110EvM_GSE116622_Splice_Junctions.png`
9. `Fig09_110EvPQ_CNS_eQTL_vs_sQTL_R8.png`
10. `Fig10_110EvR_Immune_Microglia_eQTL_R8.png`
11. `Fig11_110EvU_Houseman_450K_Deconvolution.png`
12. `Fig12_110EvY_Variance_vs_Mean_GSE67196.png`
13. `Fig13_110EvZ_LODO_15Driver_Sensitivity.png`
14. `Fig14_110EvAD_OpenFDA_FAERS_Forest.png`
15. `Fig15_110EvAE_30Hypotheses_Verdict_Summary.png`
16. `Fig16_110EvAF_700Cell_Evidence_Atlas.png`

## 5. Reproducibility, Testing & Deliverable Artifacts
- **Dual-Mode Regression Testing:** `python3 -m pytest -q tests/test_suite_110e.py` -> **45 passed**; `python3 -O -m pytest -q tests/test_suite_110e.py` -> **45 passed** (zero bare `assert` statements; all assertions use `pytest.fail()`).
- **Packaged Deliverables:**
  1. `Programme_110E_R2_Scripts_and_Results.zip` — Complete modular codebase, 33 live study JSONs, ledgers, 700-cell atlas, GraphML DAG, 16 300-DPI PNG figures, 45-test suite, SHA-256 manifest, unified notebook, and master summary.
  2. `Programme_110E_33Studies_R2.ipynb` — Single self-contained executable Jupyter notebook with all modular scripts and dual-mode verification cells.
  3. `Programme_110E_Master_Summary_R2.md` — This full quantitative master summary.
