# Programme EC-2026 — Suite 111A Master Empirical Summary (Revision 111A-R2, ENTER-SIS 4.4)

## Study Execution Matrix (13/13 Canonical Studies)
| Study | Title | Rigor | Evidence |
|---|---|---|---|
| `111Av0` | Public-Data Preflight, Phenotype Lock and Biological-Unit Audit | `S5` | `A+` |
| `111AvA` | Developmental, Regional and Sex-Dependent Estrogen Receptor Atlas | `S4` | `A` |
| `111AvB` | Time-Dependent Estradiol Transcriptional Response and Equivalence in Human Cerebral Organoids | `S5` | `A` |
| `111AvC` | X-Chromosome Inactivation Erosion and Female hiPSC Confounding Atlas | `S4` | `B` |
| `111AvD` | Cross-Model Schizophrenia Neurodevelopmental Signature Replication | `S4` | `B` |
| `111AvE` | Glycolysis-OXPHOS-ER Calcium Coordination and Cellular Maintenance | `S5` | `A` |
| `111AvF` | Spatial Cortical-Layer and Cell-Composition Dissection of Schizophrenia | `S4` | `A` |
| `111AvG` | Synaptic and Calcium-Pump Isoform Usage in Schizophrenia | `S4` | `B` |
| `111AvH` | Brain Cell-Type eQTL/sQTL Colocalization and Genetic Evidence for Schizophrenia | `S4` | `A` |
| `111AvI` | Drug-Naive First-Episode Schizophrenia Blood Validation and Epigenetic Generalization | `S5` | `A` |
| `111AvJ` | Estrogenic and Bioenergetic Pharmacology, Clinical Trials and Pharmacovigilance | `S4` | `A` |
| `111AvK` | Cross-Modal Sex-Bioenergetics-Calcium Evidence Atlas | `S5` | `A` |
| `111AvL` | Master Adjudication, Claim Closure, Dependency Graph and SHA-256 Certification | `S5` | `A+` |

## 18-Claim Closure Matrix (`SCZ-01` – `SCZ-18`)
| Claim | Grade | E-Score | Status | Empirical Rationale |
|---|---|---:|---|---|
| `SCZ-01` | `S4/B` | 72.8 | PARTIAL_CONTEXT_DEPENDENT | BrainSpan prenatal mean log2-RPKM: GPER1=None, ESR1=0.0603, ESR2=0.1027; receptor RNA does not prove activity. |
| `SCZ-02` | `S4/A` | 72.8 | SUPPORTED_QUALIFIED | ESR1/ESR2 show low prenatal/cortical RNA detectability across BrainSpan, GTEx v10, HPA, and WA09 organoids. |
| `SCZ-03` | `S5/N` | 76.8 | REFUTED_OR_QUALIFIED_TIME_DEPENDENT | GSE355836 10 nM E2 organoids: 24h n=5 pairs (p_min=0.0625, nom=738); 7d n=13 pairs (nom=439, FDR<0.05=0); module-level TOST separates bounded vs responsive pathways. |
| `SCZ-04` | `S5/M` | 31.2 | UNRESOLVED_MEASUREMENT_UNAVAILABLE | bot_MISS[DIRECT_ER_CA2_FLUX_NOT_MEASURED] & bot_MISS[GPER1_SPECIFIC_MEDIATION_UNMEASURED]; RNA cannot establish non-genomic Ca2+ rescue. |
| `SCZ-05` | `S4/B` | 55.6 | CHALLENGED_CONFOUNDING_SUSCEPTIBLE | GSE322198 has 228 records from 6 donor lines (gene rows unlabeled on GEO); female PFC XCI proxy enrichment p=0.24398254305824718; TOP XCI unmeasured. |
| `SCZ-06` | `S4/B` | 64.4 | CONTEXT_DEPENDENT_HETEROGENEOUS | Cross-model meta-analysis across GSE92874 (NPC), GSE125999 (30 interneuron donors), GSE133534 (16 organoid donors) & postmortem brain reveals model-specific directionality. |
| `SCZ-07` | `S5/A` | 76.5 | SUPPORTED_TRANSCRIPTIONAL_COORDINATION | Ledoit-Wolf shrinkage Delta C_m and B_energy (Z_glyc - Z_OXPHOS) quantified across GSE53987 (PFC/HPC/STR) and GSE21138 (BA46); RNA coordination != flux. |
| `SCZ-08` | `S4/B` | 64.4 | PLAUSIBLE_TRANSCRIPTIONAL_COORDINATION | B_calcium and Ledoit-Wolf coordination evaluated alongside ATP2A2/ATP2B1-4 gene stability; enzymatic SERCA/PMCA activity unmeasured. |
| `SCZ-09` | `S4/B` | 59.2 | EXPLORATORY_PARTIAL_DTU | GSE282551 SQANTI3 (2538 isoforms across 29 genes) + paired GSE282552 DTU: 2 nominal (p<0.05), 0 FDR<0.05. |
| `SCZ-10` | `S4/C` | 44.5 | WEAK_OR_UNSUPPORTED_IN_BRAIN_GENETICS | PLN has zero Open Targets SCZ GWAS/L2G support (0.0000) and very low CNS expression across GTEx v10 / BrainSpan. |
| `SCZ-11` | `S4/A+` | 81.5 | SUPPORTED_STRONG_CELL_TYPE_ANCHOR | ABCA8 localizes strongly to Oligodendrocyte / White Matter (WM) compartment in DLPFC and attenuates under M3 cell-composition adjustment. |
| `SCZ-12` | `S4/A` | 77.2 | SUPPORTED_LAYER6_AND_GWAS_ANCHORED | NR4A2 localizes to cortical Layer 6 (L6) marker compartment with suggestive Open Targets SCZ GWAS/L2G support (0.3284). |
| `SCZ-13` | `S5/U` | 61.9 | UNSUPPORTED_BY_FORMAL_INTERACTION | Formal Diagnosis x Sex interaction tests across 4 postmortem brain cohorts yielded 0 FDR<0.05 genes; female-only p<0.05 != interaction. |
| `SCZ-14` | `S4/A` | 84.1 | SELECTIVE_SUBSET_ONLY | Only a selective subset has strong Open Targets SCZ GWAS/L2G support (CACNA1C, ATP2A2, ESR2); 25/30 candidates have zero GWAS support. |
| `SCZ-15` | `S5/B` | 73.8 | MODERATE_OR_LIMITED_CROSS_TISSUE_TRANSPORT | Frozen within-sample rank transport tested without refitting in GSE243841 (84 drug-naive FES vs 97 CON) with leukocyte-composition sensitivity. |
| `SCZ-16` | `S3/M` | 38.1 | PENDING_STAGE2_SIGNAL_HYDRATION | GSE152027 (800 profiles: 290 SCZ, 307 FEP, 203 CON) audited; 2.61 GB processed signal matrix staged for Colab Pro Stage-2; DNAm != RNA replication. |
| `SCZ-17` | `S4/A` | 77.8 | SUPPORTED_TARGET_PHARMACOLOGY_AND_TRIALS | Live ChEMBL confirms potent human ligands for ESR1 (CHEMBL206), ESR2 (CHEMBL242), GPER1 (CHEMBL5872), ATP2A2 (CHEMBL3901); CT.gov v2 documents human SCZ trials for Estradiol & Raloxifene. |
| `SCZ-18` | `S5/M` | 44.9 | NOT_ESTABLISHED_EVIDENCE_CEILING | openFDA FAERS shows elevated VTE reporting disproportionality for SERMs/estrogens without ROLE_COD=PS; clinical efficacy/safety not established for therapeutic recommendation. |