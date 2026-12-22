# Programme `EC-2026` — Suite `110D` Master Empirical Summary (Revision `110D-R3`, `ENTER-SIS 4.4`)

**Generated (UTC):** 2026-12-22T06:59:13Z  
**Governance:** `PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, `STRICT_RFC8259_JSON=True`  
**Algorithms Applied:** `cheungngo/enter-genomics` (`MissingWitness`, `EvidenceAxes`, `donor_pseudobulk_contrast`, `partial_correlation`, `shared_single_signal_marginal_abf`, `roc_auc_with_degeneracy_flags`, `audit_feature_leakage`, `separate_within_vs_between_arm`, `compute_ror_safe`, `evaluate_compound_claim`)  

## 1. Two-Axis Study Rigor vs. Finding Evidence Matrix (13 Studies)

| Study | Title | Axis 1 (Rigor) | Axis 2 (Finding Evidence) | `bot_MISS` Count |
|---|---|---|---:|---:|
| `110Dv0` | Public-Data Discovery, Download Integrity, Modality and Donor Audit | A | PREFLIGHT_INFRASTRUCTURE | 1 |
| `110DvA` | Cell-Type-Specific ALS-FTLD Motor Cortex Molecular Resilience Atlas | A- | C_STAGE1_BASELINE_ONLY | 3 |
| `110DvB` | C9orf72 Neuron-Glia Divergence and Stress-Reserve Imbalance | A | B_TRANSCRIPTIONAL_IMBALANCE_SUPPORTED_STAGE1 | 3 |
| `110DvC` | Multi-Region STMN2, TDP-43, Mitochondrial and Proteostasis Vulnerability Atlas | A | A- | 2 |
| `110DvD` | ALS-Depression Shared Genetic Architecture and Locus-Level Colocalization | A | B_LOCUS_SPECIFIC_NULL_AND_DISTINCT_SIGNALS | 2 |
| `110DvE` | Genetic Evidence for Bioenergetic, Autophagy and Vesicle-Trafficking Drivers | A | B_TARGETED_GENETIC_TRIANGULATION | 1 |
| `110DvF` | TDP-43 Loss, RNA Processing, Retrotransposon-Associated and Innate Immune Signatures | A | A | 2 |
| `110DvG` | Cross-Platform Blood Transcriptomics and Peripheral Epigenetic Triad Validation | A | A- | 2 |
| `110DvH` | ALS Skeletal Muscle, Nuclear-Pore, Calcium Handling and Neuromuscular Resilience | A | B_EXPLORATORY_DISEASE_MUSCLE | 1 |
| `110DvI` | Mammalian Conservation and Lifespan Scaling of MND-Associated Genes | A | B_CONSERVATION_BASELINE | 1 |
| `110DvJ` | Human NMN and Semaglutide Perturbation Signatures versus ALS Molecular Dysregulation | A | C_MOLECULAR_PERTURBATION_ONLY | 2 |
| `110DvK` | ALS Target Tractability, Pharmacovigilance and Clinical-Trial Evidence Atlas | A | B_TRANSLATIONAL_EVIDENCE_LANDSCAPE | 3 |
| `110DvL` | Integrated Molecular Resilience Atlas, Claim Closure and Evidence Adjudication | A | A_INTEGRATED_ADJUDICATION | 1 |

## 2. Empirical Adjudication of All 14 Original `075_MND` Claims

| Claim | Original Hypothesis | Primary Studies | E-Score | Adjudication Status | Key Empirical Result |
|---|---|---|---:|---|---|
| `C01` | Shared neuroimmune pruning in ALS and depression | 110DvA, 110DvD | 48.0 | **REFINED_OR_CONTEXT_DEPENDENT** | 9/11 loci null (PP.H4<0.003); HLA-B distinct signals (PP.H3=0.737); C4A PP.H4=0.908 with mandatory MHC LD caveat; CNS M11 strongly elevated in ALS cervical cord (g=+1.52, q=4.0e-8). |
| `C02` | C9orf72 stress-reserve imbalance | 110DvA, 110DvB, 110DvC | 43.8 | **NOT_STATISTICALLY_RESOLVED** | GSE219281 255 records modality-separated (114 RNA, 79 ChIP, 34 snRNA, 28 snATAC; 46GB archive Stage-2). Bulk GSE153960 Delta_SR is near-null in spinal cord (g=+0.04, p=0.85) and negative in frontal cortex (g=-0.35). |
| `C03` | OXPHOS depletion with NAD+ compensation | 110DvA, 110DvB, 110DvC, 110DvH | 67.4 | **REFINED_OR_CONTEXT_DEPENDENT** | ALS skeletal muscle (GSE41414) shows OXPHOS depletion (M02 g=-1.18, p=0.037), whereas bulk cervical spinal cord (GSE153960) shows co-elevated M02 (g=+0.88) and NAD+ M03 (g=+0.82, q=6.4e-4); blood M03 also elevated (IVW g=+0.38, q=6.3e-8). |
| `C04` | Opposing growth signaling and mitochondrial maintenance | 110DvA, 110DvC | 55.6 | **PARTIALLY_SUPPORTED** | Multi-region GSE153960 shows region-dependent M12/M13/M02 shifts across 421 donors; single-nucleus ALS vs FTLD contrast deferred to Stage-2 GSE174332. |
| `C05` | TDP-43-associated RNA-processing disruption | 110DvC, 110DvF | 91.6 | **CORROBORATED** | STMN2 robustly depleted in TDP-43 KD motor neurons (GSE121569 log2FC=-1.14 + 10 DEXSeq exon bins) and independently replicated in paired human TDP-43- vs TDP-43+ neuronal nuclei (GSE126542 log2FC=-1.16). |
| `C06` | Innate immune association with RNA pathology | 110DvF, 110DvC | 67.4 | **PARTIALLY_SUPPORTED** | Innate immune/complement transcription elevated in ALS CNS (M11 g=+1.52) and blood (M15 IVW g=+0.15, q=0.052); direct dsRNA cleavage and ERV repeats remain bot_MISS. |
| `C07` | Peripheral protocadherin signature | 110DvG | 34.2 | **CONTRADICTED_OR_NULL_IN_BLOOD** | M17 protocadherins are DOUBLY NULL in whole-blood expression (GSE112676 g=+0.031, GSE112680 g=+0.099, IVW meta g=+0.053, q=0.418, I2=0%) AND live Stage-2 GSE239901 450K DNAm (0/8 BH-FDR<0.05 CpGs, top PCDHGA1 cg22056102 q=0.254). |
| `C08` | Sarcosine/NMDA peripheral signature | 110DvG | 75.1 | **CORROBORATED** | M18 sarcosine/one-carbon replicated across both Illumina platforms (IVW g=-0.296, q=3.33e-5, I2=0.0%) AND corroborated in live Stage-2 GSE239901 450K DNAm (7/203 FDR<0.05 CpGs, top MTHFR cg17514528 dBeta=-0.052, q=4.38e-4; lambda_GC=1.42 caveat). |
| `C09` | Trafficking and vesicle signature | 110DvA, 110DvC, 110DvE, 110DvG | 65.9 | **PARTIALLY_SUPPORTED** | Altered in ALS CNS (110DvC), corroborated in 110DvE 6-tissue cis-MR via RAPGEF3 (Whole Blood beta=-0.085, q_AR=0.028, PIP=1.0; concordant nominal in Cerebellum & Muscle) and GSE239901 450K DNAm (28/287 CpGs, top ASAP1 q=2.81e-4), while bulk blood mRNA is null (IVW g=+0.116, q=0.108). |
| `C10` | Nuclear-pore and calcium vulnerability | 110DvC, 110DvH | 52.9 | **PARTIALLY_SUPPORTED** | ALS muscle (GSE41414) shows massive NMJ denervation (M19 g=+2.58, q=0.0065) and nominal nuclear-pore/CCT remodeling (M08 g=+1.48, M06 g=+1.37), but calcium/SOCE M09 is null (g=-0.12, p=0.81); distinct from normal ageing (rho=+0.30). |
| `C11` | Evolutionary maintenance association | 110DvI | 56.1 | **PARTIALLY_SUPPORTED** | 442 domain-validated ortholog records across 22 mammals & 10 clades (zero substring FPs); high conservation of core MND genes, strictly capped at evolutionary plausibility. |
| `C12` | NMN-associated molecular reversal | 110DvJ | 43.4 | **REFINED_OR_CONTEXT_DEPENDENT** | Participant-blocked GSE157988 (11 NMN vs 12 Placebo basal) yields modest positive reversal vs ALS CNS (R_rev=+0.215) but null vs ALS muscle (R_rev=-0.048); non-ALS context. |
| `C13` | Semaglutide-associated molecular reversal | 110DvJ | 39.2 | **REFINED_OR_CONTEXT_DEPENDENT** | GSE330098 raw counts (DRIFT-16 compliant) show positive reversal only in pancreatic islet (R_rev=+0.227, p=0.001) and NEGATIVE/disease-aligned direction in neuron (R_rev=-0.232, p=0.002) and skeletal myoblast (R_rev=-0.258, p=0.002). |
| `C14` | Clinical translation of nominated targets | 110DvE, 110DvJ, 110DvK | 54.5 | **PARTIALLY_SUPPORTED** | Human ChEMBL SINGLE PROTEIN audit (110D-R3): GLP1R (113,886), MTOR (17,668), TBK1 (13,123, corrected from mouse CHEMBL2189160), SIRT1 (3,684), GPR139 (1,798), SIRT5 (1,373, corrected from QPCT; plus FDR-sig cis-MR), SARM1 (168; plus FDR-sig cis-MR beta=+0.174, q_AR=0.022); NMNAT2/NMNAT3 unmapped in ChEMBL (R2 Starch/Polypeptides purged). FAERS with Woolf 95% CIs confirms riluzole (ROR=2.95 [2.09-4.16]) & edaravone (ROR=7.12 [5.25-9.67]) hepatic signals. |

## 3. Publication Figures Generated (300 DPI)

- `figures/Fig01_110DvC_CNS_Module_Heatmap.png`
- `figures/Fig02_110DvBC_STMN2_StressReserve.png`
- `figures/Fig03_110DvD_ALS_Depression_Coloc.png`
- `figures/Fig04_110DvF_TDP43_Replication.png`
- `figures/Fig05_110DvG_Blood_Meta_Mimics.png`
- `figures/Fig06_110DvH_ALS_vs_Ageing_Muscle.png`
- `figures/Fig07_110DvI_Mammalian_Conservation.png`
- `figures/Fig08_110DvJ_Intervention_Reversal.png`
- `figures/Fig09_110DvK_Tractability_FAERS.png`
- `figures/Fig10_110DvL_Claim_Closure_Atlas.png`
- `figures/Fig11_110DvEG_R3_CisMR_and_450K_DNAm.png`
