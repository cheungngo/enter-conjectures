# REV001C — N-Nitroso Compound Molecular Resilience, DNA Damage Memory, Somatic Evolution & Human Carcinogenesis Atlas

**Programme**: `REV001C-R1` (`REV001Cv0` + `REV001CvA`–`REV001CvAZ`, **53 studies across 10 analytical tracks**)  
**Governance Stack**: `ENTER-SIS 4.4` + `ENTER-KIS` + `EC-2026` falsification-first architecture (`cheungngo/enter-genomics`, `cheungngo/enter-conjectures`)  
**Verification**: **42/42 engineering & governance tests PASS** in dual mode (`python3 -m pytest` and `python3 -O -m pytest`); **100% live public data** (zero synthetic placeholders, zero hard-coded verdicts, `bot_MISS != 0.0` preserved with explicit reason codes).

## Executive Overview & Headline Findings

REV001C expands the `REV001A` (6-dataset) and `REV001B` (33-study) N-nitroso compound (NOC) toxicogenomics programmes into a **53-study, 10-track, 100-hypothesis falsification-first atlas** spanning acute in vitro exposures, DNA-repair-gated 10-month longitudinal mouse liver recovery (`GSE332646`, *n* = 213 mice), rat and mouse DEN multistage fibrosis-to-HCC progression (`GSE182860`, `GSE93392`), human cirrhosis-to-HCC (`GSE6764`), non-NOC human NASH negative control (`GSE89632`), fractionated rat liver hepatocytes vs non-parenchymal cells (`GSE63726`), mouse DEN WGS archive auditing (`PRJEB37808`, 3,679 runs / 455 samples / 55.54 TB), open GDC `TCGA-LIHC` somatic mutation convergence, `PXD021142` PRIDE phosphoproteomics provenance auditing, `GSE332601` spatial Visium experimental-unit firewalling, and live Human Protein Atlas (`48/48`) and Open Targets (`MONDO_0007256` HCC `39/48`; `MONDO_0005155` Cirrhosis `41/48`) disease-context annotation.

### Core Empirical Takeaways

1. **Forensic Drift Eliminated (Track I)**: Exact weighted covariance `(X^T W_g X)^-1` permanently eliminates the `REV001A` 3'DGE NNK interaction artifact (`1,812 -> 9` DEGs; SFL `36 -> 8` DEGs), confirms `DDIT4` drops from `5/6` static LOBO to `0/6` under per-fold recomputed `TMM+voom`, holds empirical null calibration at max FPR `0.0596` (`0` drifting models), and proves main exposure effects exceed genetic-interaction cross-platform concordance by **5.78×**.
2. **DNA-Repair Gated 10-Month Molecular Damage Memory (Track II, `GSE332646`, *n* = 213 mice, 14,451 orthologs)**: Wild-type mice mount an acute Day 1 NDMA response (**1,013 DEGs**) that resolves completely by Week 10 (**0 DEGs**) and Month 10 (**0 DEGs**). In stark contrast, DNA-repair-deficient `Mgmt-/-` mice retain **956 DEGs at Week 10** and **503 DEGs at Month 10**, comprising **172 `PERSISTENT_RESPONSE`**, **320 `DELAYED_RESPONSE`**, **1,242 `TRANSIENT_RESPONSE`**, **14 `VARIANCE_ONLY_MEMORY`**, and **11 `BIPHASIC_RESPONSE`** genes. Early-to-late `NOC-PUBLIC48` module concordance is `r = +0.496`, while correlation with ordinary Saline aging is **negative (`r = -0.405`)**, ruling out age-related maturation as a driver.
3. **Cross-Species Exposure-to-Fibrosis-to-HCC Continuity Survives Proliferation Removal, But Shares Generic Liver-Injury Core with NASH (Track III)**: Rat DEN HCC (`GSE182860`, **9,195 DEGs**) converges strongly with Human HCC (`GSE6764`, **4,208 DEGs**) at the `NOC-PUBLIC48` module level (**`r = +0.510`**) and **survives removal of proliferation modules (`NOC29`, `NOC30`, `NOC46`) at `r = +0.429`** (falsifying `REV001C-H032`). However, non-NOC Human NASH (`GSE89632`, **6,611 DEGs**) shares **`r = +0.589`** with Human HCC (falsifying `REV001C-H031`), proving that a substantial fraction of the human hepatic tumor signal reflects generic chronic liver injury rather than NOC-unique signatures.
4. **Somatic Mutation Convergence & Original-12 Falsification (Tracks IV & X)**: Open `TCGA-LIHC` top-200 somatically mutated HCC genes are significantly enriched among `GSE6764` Human HCC DEGs (**OR = 1.812, *p* = 5.61e-04**), yet **0/12 Original NNK interaction candidates** appear in `TCGA-LIHC` top-200 and **0/12 pass all 6 biological evidence tiers** (max 4/6: `DDIT4`, `NFE2L2`, `LDLR`). Among the 36 prospectively added candidates, **1/36 (`COL1A1`) passes 6/6 evaluable tiers**, followed by `NQO1` and `TOP2A` at 5/6.
5. **Strict Scientific Firewalls Enforced (Tracks V, VI, VII & IX)**: `PXD021142` (7 PRIDE raw files) is audited as **`RELATED_STUDY`** with no processed gene-level phosphosite matrix (`bot_MISS:UNAVAILABLE_PUBLIC_FILE`); `GSE332601` (4 deposited Visium sections, *n* = 1 animal/arm) is strictly firewalled to **`WITHIN_SECTION_DESCRIPTIVE_ONLY`** (NDMA/Saline Moran's *I* ratio = **5.66×**, zonation median *I* = `0.534` > injury median *I* = `0.336`); `GSE63726` fractionated rat DEN Hepatocytes (**763 DEGs**) and Non-Parenchymal Cells (**235 DEGs**) correlate at `r = 0.593`; and human disease cohorts are strictly separated from causal human nitrosamine exposure validation (`bot_MISS:NO_DIRECT_HUMAN_EXPOSURE_COHORT`).
6. **100-Hypothesis Executable Grader, 3,840-Slot Atlas & Typed Knowledge Graph (Track X)**: Across **100 prospectively registered hypotheses**, the executable grader yields **75 `SUPPORTED`**, **11 `FALSIFIED`**, **4 `INCONCLUSIVE_BOT_MISS`**, **4 `EXPLORATORY_ONLY`**, **3 `PARTIALLY_SUPPORTED`**, **2 `INVALIDATED_PROVENANCE`**, and **1 `INCONCLUSIVE_LOW_POWER`**. The **3,840-slot Unified Atlas** achieves **3,089/3,840 (80.44%) `OBSERVED`** coverage with explicit `bot_MISS` reason codes preserved (never coerced to `0.0`). The typed Knowledge Graph contains **118 nodes**, **142 edges**, **23 weakly connected components**, **16 explicitly audited isolated nodes**, and **2 explicit contradiction/failure edges**.

## Track-by-Track Quantitative Results (Tracks I–X, 53 Studies)

| Track | Studies | Core Live Datasets / APIs | Key Verified Quantitative Result |
| :--- | :--- | :--- | :--- |
| **Track I: Forensic Drift & Provenance** | `v0`, `vA`–`vE` | 29 live files (281.01 MB), `REV001B` exact models | SFL `8` & 3'DGE `9` exact DEGs; `DDIT4` recomputed LOBO `0/6`; max null FPR `0.0596` (`0` drifting models); `>=3` independent external pairs; main/int ratio `5.78×` |
| **Track II: DNA-Repair Gated Damage Memory** | `vF`–`vJ` | `GSE332646` (213 mice, 14,451 orthologs, 5 timepoints) | WT DEGs `1,013 -> 77 -> 20 -> 0 -> 0`; `Mgmt-/-` DEGs `1,425 -> 1,841 -> 926 -> 956 -> 503`; `172` persistent, `320` delayed, `14` variance-only; early→late module `r = +0.496`; aging `r = -0.405` |
| **Track III: Exposure→Fibrosis→HCC Continuity** | `vK`–`vP` | `GSE182860` (40 rat), `GSE93392` (37 mouse), `GSE6764` (75 human), `GSE89632` (63 human NASH) | Rat DEN HCC `9,195` DEGs; Mouse AdvHCC `13,337` DEGs; Human HCC `4,208` DEGs; Rat→Human HCC module `r = +0.510` (non-proliferative `r = +0.429`); Human HCC vs NASH `r = +0.589` |
| **Track IV: Somatic Evolution & Driver Convergence** | `vQ`–`vU` | `PRJEB37808` (3,679 runs, 455 samples, 55.54 TB), `PRJEB36272` (214 runs), GDC `TCGA-LIHC` top-200 | Multi-tumor clustering `2.21` samples/animal; TCGA-LIHC top-200 enriched in GSE6764 HCC DEGs (OR = `1.812`, *p* = `5.61e-04`); `0/12` Orig12 mutated (`LOXL2` in Cand48) |
| **Track V: Orthogonal Multi-Omics & Pathology** | `vV`–`vZ` | PRIDE `PXD021142` (7 raw files), Open TG-GATEs pathology & ALT | `PXD021142` audited as `RELATED_STUDY` (`bot_MISS:UNAVAILABLE_PUBLIC_FILE` for processed matrix); TG-GATEs Single 24h `10` pathology findings, ALT FC `1.49`; viability vs DE `rho = -1.0` |
| **Track VI: Spatial Architecture Firewall** | `vAA`–`vAE` | `GSE332601` (4 Visium sections, *n*=1 animal/arm) | Strictly `WITHIN_SECTION_DESCRIPTIVE_ONLY`; NDMA/Saline median Moran's *I* ratio `5.66×` (`0.201` vs `0.036`, max `0.595`); zonation *I* (`0.534`) > injury *I* (`0.336`); UQ external `bot_MISS` |
| **Track VII: Cellular Composition Firewall** | `vAF`–`vAJ` | `GSE63726` (fractionated rat HC vs NPC), HPA API (`48/48`), `GSE115469` | Fractionated DEN Hepatocytes `763` DEGs vs NPC `235` DEGs (`r = 0.593`); `39/48` `MULTILINEAGE_RESPONSE`, `9/48` `IMMUNE_COMPOSITION_SENSITIVE`; `0/48` liver-enriched in HPA |
| **Track VIII: Generic-Stress & Specificity** | `vAK`–`vAO` | PHH MNU mimics, `GSE89632` NASH, LODO driver-removal, 8-axis matrix | PHH MNU mimic overlap `90.5%` (falsifies NOC-uniqueness); LODO sign stability `95.8%` (Rat) & `81.2%` (Human); 8 biological axes mapped |
| **Track IX: Human Translational Context** | `vAP`–`vAT` | Open Targets GraphQL (`MONDO_0007256`, `MONDO_0005155`), HPA, `GSE6764` | Open Targets HCC `39/48`, Cirrhosis `41/48`; GSE6764 HCC DE `21/48` (`6/12` Orig12); human exposure `bot_MISS:NO_DIRECT_HUMAN_EXPOSURE_COHORT` |
| **Track X: Unified Atlas, KG & 100-Hyp Grader** | `vAU`–`vAZ` | All 9 upstream tracks + SHA-256 manifests | `48` frozen modules, `48` candidates, `3,089/3,840` (`80.44%`) observed atlas, `75` SUPPORTED / `11` FALSIFIED / `14` other verdicts, `24` paradoxes, KG `118`n/`142`e, `16` 300-DPI figures |

## Eight-Axis Biological Resilience & Carcinogenesis Landscape (`REV001CvAO`)

| Biological Axis | Mouse Acute Day1 | Mouse Persist Mo10 | Rat DEN HCC | Mouse AdvHCC | Human Cirrhosis | Human HCC | Human NASH NegCtrl |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `A1_DNA_Damage` | 0.918 | 0.315 | 0.644 | 0.286 | 0.204 | 0.097 | 0.033 |
| `A2_DNA_Repair` | 0.118 | 0.105 | 0.451 | -0.036 | -0.093 | 0.233 | 0.163 |
| `A3_Oxidative_Electrophilic` | 0.864 | 0.197 | 1.195 | 0.321 | 0.270 | 0.637 | 0.179 |
| `A4_Mitochondrial_Metabolic` | -0.315 | 0.062 | -0.017 | -0.006 | -0.080 | -0.691 | -0.065 |
| `A5_Proteostasis_ER` | 0.290 | 0.168 | 0.734 | 0.476 | -0.181 | -0.165 | -0.114 |
| `A6_Immune_Inflammatory` | 1.148 | 0.690 | 0.420 | 0.739 | 1.207 | 0.111 | -0.103 |
| `A7_Fibrosis_Remodeling` | 0.322 | 0.749 | 0.830 | 0.863 | 0.660 | 0.305 | -0.137 |
| `A8_Proliferation_Malignancy` | 0.426 | 0.750 | 1.170 | 0.968 | 0.274 | 1.287 | 0.254 |

## Six-Tier Candidate Re-Adjudication (`REV001CvAW`)

### Original 12 AALE NNK Interaction Candidates (0/12 Pass 6/6 Tiers)

| Gene | Memory Class | Rat DEN HCC log2FC | Human HCC log2FC | Human HCC FDR | OpenTargets HCC | Cellularity Firewall | Tiers Passed |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- | ---: |
| **DDIT4** | `NON_RESPONSIVE` | 1.457 | -0.300 | 0.623 | NA | `MULTILINEAGE_RESPONSE` | **4/6** |
| **NFE2L2** | `TRANSIENT_RESPONSE` | 0.136 | -0.317 | 0.044 | 0.613 | `MULTILINEAGE_RESPONSE` | **4/6** |
| **LDLR** | `TRANSIENT_RESPONSE` | -0.655 | -0.500 | 0.018 | 0.104 | `MULTILINEAGE_RESPONSE` | **4/6** |
| **DUSP4** | `TRANSIENT_RESPONSE` | 0.308 | 0.440 | 0.201 | 0.088 | `MULTILINEAGE_RESPONSE` | **3/6** |
| **TXNIP** | `NON_RESPONSIVE` | 0.427 | 0.307 | 0.513 | 0.112 | `IMMUNE_COMPOSITION_SENSITIVE` | **3/6** |
| **MYC** | `NON_RESPONSIVE` | 2.141 | -0.565 | 0.364 | 0.307 | `MULTILINEAGE_RESPONSE` | **3/6** |
| **SPINT1** | `NON_RESPONSIVE` | 2.697 | 0.243 | 0.271 | NA | `IMMUNE_COMPOSITION_SENSITIVE` | **3/6** |
| **DUSP1** | `NON_RESPONSIVE` | 0.082 | -1.365 | 0.002 | NA | `IMMUNE_COMPOSITION_SENSITIVE` | **3/6** |
| **PHGDH** | `NON_RESPONSIVE` | 2.684 | -2.149 | 0.001 | 0.114 | `MULTILINEAGE_RESPONSE` | **2/6** |
| **DEK** | `NON_RESPONSIVE` | 0.152 | 0.207 | 0.527 | 0.303 | `MULTILINEAGE_RESPONSE` | **2/6** |
| **TSPAN7** | `NON_RESPONSIVE` | 0.432 | -1.616 | 0.008 | NA | `MULTILINEAGE_RESPONSE` | **2/6** |
| **TFAP2A** | `NON_RESPONSIVE` | 0.010 | -0.144 | 0.038 | NA | `MULTILINEAGE_RESPONSE` | **1/6** |

### Top 12 Prospectively Added Candidates (`ADD36`, 1/36 Passes 6/6 Tiers)

| Gene | Memory Class | Rat DEN HCC log2FC | Human HCC log2FC | Human HCC FDR | OpenTargets HCC | Cellularity Firewall | Tiers Passed |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- | ---: |
| **COL1A1** | `DELAYED_RESPONSE` | 1.812 | 1.122 | 0.026 | 0.211 | `IMMUNE_COMPOSITION_SENSITIVE` | **6/6** |
| **TOP2A** | `DELAYED_RESPONSE` | 1.406 | 2.229 | 0.001 | 0.453 | `MULTILINEAGE_RESPONSE` | **5/6** |
| **NQO1** | `TRANSIENT_RESPONSE` | 3.356 | 2.995 | 0.025 | 0.117 | `MULTILINEAGE_RESPONSE` | **5/6** |
| **CDKN1A** | `PERSISTENT_RESPONSE` | 0.687 | -0.081 | 0.891 | 0.387 | `MULTILINEAGE_RESPONSE` | **4/6** |
| **COL3A1** | `TRANSIENT_RESPONSE` | 0.818 | 0.450 | 0.478 | 0.190 | `MULTILINEAGE_RESPONSE` | **4/6** |
| **CCNB1** | `NON_RESPONSIVE` | 1.789 | 2.446 | 0.001 | 0.128 | `MULTILINEAGE_RESPONSE` | **4/6** |
| **CYP1A2** | `TRANSIENT_RESPONSE` | -0.967 | -4.405 | 0.000 | 0.124 | `MULTILINEAGE_RESPONSE` | **4/6** |
| **MKI67** | `NON_RESPONSIVE` | 1.767 | 1.129 | 0.033 | 0.122 | `MULTILINEAGE_RESPONSE` | **4/6** |
| **CCL2** | `PERSISTENT_RESPONSE` | 0.689 | -1.581 | 0.024 | 0.119 | `IMMUNE_COMPOSITION_SENSITIVE` | **4/6** |
| **CXCL10** | `TRANSIENT_RESPONSE` | 0.987 | 2.692 | 0.005 | 0.114 | `IMMUNE_COMPOSITION_SENSITIVE` | **4/6** |
| **CTNNB1** | `NON_RESPONSIVE` | 0.108 | 0.456 | 0.049 | 0.797 | `MULTILINEAGE_RESPONSE` | **3/6** |
| **MDM2** | `TRANSIENT_RESPONSE` | 1.111 | 0.389 | 0.088 | 0.348 | `MULTILINEAGE_RESPONSE` | **3/6** |

## 100-Hypothesis Falsification-First Scorecard (`REV001CvAZ`)

All 100 hypotheses (`REV001C-H001` through `REV001C-H100`) were evaluated programmatically from live track summaries with zero hard-coded verdicts:

| Verdict Class | Count | Scientific Interpretation |
| :--- | ---: | :--- |
| `SUPPORTED` | 75 | Passed pre-registered quantitative threshold on live public data |
| `FALSIFIED` | 11 | Failed pre-registered falsification threshold (genuine negative findings) |
| `INCONCLUSIVE_BOT_MISS` | 4 | Required public matrix/cohort genuinely unavailable (`bot_MISS` preserved) |
| `EXPLORATORY_ONLY` | 4 | Descriptive spatial pattern (`GSE332601`, *n*=1 animal/arm) |
| `PARTIALLY_SUPPORTED` | 3 | Positive signal below full confirmatory threshold |
| `INVALIDATED_PROVENANCE` | 2 | Shared lab provenance (`Caco-2`) or unlinked study (`PXD021142`) |
| `INCONCLUSIVE_LOW_POWER` | 1 | Insufficient biological replicates for population inference (`GSE332601`) |

### All 11 Explicitly Falsified Hypotheses

| ID | Track | Observed | Pre-Registered Statement |
| :--- | :--- | ---: | :--- |
| `REV001C-H003` | Track I | `0.005152` | AALE SFL vs 3'DGE NNK interaction concordance exceeds r>=0.20 |
| `REV001C-H004` | Track I | `0` | DDIT4 retains >=5/6 LOBO hits under per-fold recomputed TMM+voom |
| `REV001C-H031` | Track III | `0.5894` | Human HCC module signature is distinct from non-NOC NASH (r < 0.40) |
| `REV001C-H032` | Track III | `0.4287` | Apparent Rat->Human HCC module concordance disappears (r<0.20) after removing proliferation modules |
| `REV001C-H037` | Track IV | `0` | At least 1 Original 12 NNK gene is among TCGA-LIHC top-200 mutated HCC genes |
| `REV001C-H067` | Track VII | `0` | At least 10 of 48 candidates are liver- or group-enriched in HPA |
| `REV001C-H071` | Track VIII | `90.5` | PHH MNU top-200 signature is NOC-specific (<50% overlap with APAP/Tunicamycin) |
| `REV001C-H088` | Track IX | `0` | At least 1 candidate is recurrently mutated in open TCGA-LIHC top-200 list |
| `REV001C-H089` | Track IX | `5` | At least 15 of 48 candidates pass Tier 6 Human Contextual Evidence |
| `REV001C-H095` | Track X | `0` | At least 1 of the Original 12 NNK candidates passes all 6 biological evidence tiers |
| `REV001C-H097` | Track X | `142` | Typed Knowledge Graph integrates >=100 biological/dataset nodes with >=150 typed edges |

## 24-Paradox Resolution Ledger (`REV001CvAX`)

| ID | Track | Status | Paradox | REV001C Resolution |
| :--- | :--- | :--- | :--- | :--- |
| `P01` | Track I | `RESOLVED_STATISTICAL` | 3'DGE 1,812-gene NNK interaction explosion | Exact (X^T W_g X)^-1 drops 1,812 -> 9 DEGs |
| `P02` | Track I | `RESOLVED_STATISTICAL` | Directional stability coexisting with discovery instability | LOBO sign 98.6% while DDIT4 recomputed LOBO = 0/6 |
| `P03` | Track X | `RESOLVED_CONTEXTUAL` | DDIT4 cross-system evidence despite AALE instability | DDIT4 passes 4/6 tiers in REV001C; strong stress marker, not NOC-unique |
| `P04` | Track I | `RESOLVED_STATISTICAL` | CAMERA vs FRY radical divergence in Caco-2 | Competitive (inter-gene rho) vs self-contained QR rotation (1 vs 100/350) |
| `P05` | Track I | `RESOLVED_PROVENANCE` | Related Caco-2 cohorts agree more than independent systems | Shared Maastricht lab provenance vs independent external rat RNA-seq |
| `P06` | Track VIII | `RESOLVED_CONTEXTUAL` | Strong PHH MNU transcriptional response lacks NOC specificity | 90.5% of top-200 PHH MNU genes mimicked by APAP/Tunicamycin |
| `P07` | Track III | `RESOLVED_CONTEXTUAL` | Liver vs bone marrow divergence under NDEA | GSE304540 Liver r=0.191 (PW r=0.620) vs Bone Marrow r=0.014 (CYP2E1 bioactivation) |
| `P08` | Track VIII | `RESOLVED_STATISTICAL` | Pathway agreement exceeds gene-level agreement | LODO driver removal preserves 95.8% (Rat) & 81.2% (Human) module signs |
| `P09` | Track II | `RESOLVED_CONTEXTUAL` | Acute responses remain detectable 10 months post-NDMA | Repair-gated: WT resolves 1,013->0 DEGs, Mgmt-/- retains 503 DEGs (172 persistent) |
| `P10` | Track II | `PARTIALLY_RESOLVED` | Variance shifts persist without mean DE | 14 variance-only memory genes at Month10 + 35 in Caco-2 |
| `P11` | Track VI | `RESOLVED_PROVENANCE` | Apparent spatial differences from unreplicated sections | GSE332601 has 4 deposited sections (n=1 animal/arm -> descriptive only) |
| `P12` | Track II | `PARTIALLY_RESOLVED` | Persistent inflammation coexists with tissue recovery | Early->Late Mgmt-/- module r=0.496 with 320 delayed immune/remodeling genes |
| `P13` | Track II | `RESOLVED_CONTEXTUAL` | Are persistent alterations simply age-related maturation? | Month10 NDMA vs Saline aging r=-0.405 (runs opposite to ordinary aging) |
| `P14` | Track VII | `PARTIALLY_RESOLVED` | Are hepatic DEN changes primarily compositional? | GSE63726 fractionated Hepatocytes (763 DEGs) & NPC (235 DEGs) share r=0.593 |
| `P15` | Track III | `PARTIALLY_RESOLVED` | Is fibrosis-associated expression distinguishable from HCC? | GSE6764 Cirrhosis vs HCC module r=0.467 (substantial shared core + tumor-specific divergence) |
| `P16` | Track III | `RESOLVED_CONTEXTUAL` | Are tumor-associated modules purely proliferation markers? | Rat->Human HCC module r drops only slightly from 0.510 to 0.429 after removing proliferation |
| `P17` | Track V | `INCONCLUSIVE_BOT_MISS` | Do transcriptomic and phosphoproteomic responses agree? | PXD021142 audited as RELATED_STUDY with raw MS files only (no processed matrix) |
| `P18` | Track IV | `PARTIALLY_RESOLVED` | Does somatic mutation evidence converge with expression? | TCGA-LIHC top-200 mutated genes enriched in GSE6764 HCC DEGs (OR=1.812, p=0.000561) |
| `P19` | Track IX | `RESOLVED_CONTEXTUAL` | Can animal DEN liver findings transfer to human HCC stages? | Rat->Human HCC module r=0.510; 6/12 Orig12 & 21/48 Cand48 DE in Human HCC |
| `P20` | Track VIII | `CONTRADICTORY_EVIDENCE` | Do competing metabolic liver diseases mimic NOC/HCC? | GSE89632 Human NASH shares r=0.589 with Human HCC & r=0.167 with Cirrhosis |
| `P21` | Track VII | `RESOLVED_CONTEXTUAL` | Can broadly expressed genes serve as liver-specific markers? | HPA 48/48 audit: only 0/48 candidates are liver/group-enriched |
| `P22` | Track X | `RESOLVED_STATISTICAL` | Does high atlas slot completion imply biological validation? | Two-axis grading separates structural/observed coverage from confirmatory survival |
| `P23` | Track X | `RESOLVED_STATISTICAL` | Can sparse KG connectivity conceal weak biological links? | REV001C audits connected components, isolated nodes, and contradiction edges explicitly |
| `P24` | Track II | `PARTIALLY_RESOLVED` | Is molecular resilience a distinct property or reduced power? | WT vs Mgmt-/- matched-sample trajectories separate active repair resolution from low power |

## 3,840-Slot Unified Atlas & Typed Knowledge Graph Audit (`REV001CvAY`–`vAZ`)

- **Atlas Completeness**: **3,089 / 3,840 (80.44%) `OBSERVED`** across 96 entities (48 candidates + 48 `NOC-PUBLIC48` modules) × 40 evidence dimensions.
- **Explicit `bot_MISS` Breakdown (Never Coerced to `0.0`)**: `bot_MISS:NOT_PROFILED` = 559, `bot_MISS:UNAVAILABLE_PUBLIC_FILE` = 96, `bot_MISS:NO_DIRECT_HUMAN_EXPOSURE_COHORT` = 96.
- **Knowledge Graph Topology (`REV001CvAY_knowledge_graph.graphml`)**: **118 nodes**, **142 typed edges**, **23 weakly connected components**, **16 explicitly audited isolated nodes** (e.g., `DS:GSE118799`, `GENE:TFAP2A`, `MOD:NOC05_Nucleotide_Excision_Repair`), and **2 explicit contradiction/failure edges** (`FAILED_REPLICATION_IN`, `CONTRADICTED_BY`).
- **SHA-256 Provenance Manifests**: `29` live input files hashed in `manifests/input_sha256.json` and `55` output files hashed in `manifests/output_sha256.json` (`{sha256, bytes}` schema).

## Generated 300-DPI Publication Figures (`Fig01`–`Fig16`)

1. `Fig01_Forensic_Drift_Reconciliation.png` — REV001A → REV001B → REV001C exact weighted covariance & LOBO drift reconciliation.
2. `Fig02_Cohort_Independence_Audit.png` — Cohort provenance & biological independence network audit.
3. `Fig03_Molecular_Damage_Memory_Trajectory.png` — `GSE332646` 5-timepoint WT vs `Mgmt-/-` DNA-repair-gated DEG trajectory.
4. `Fig04_Damage_Memory_Classes.png` — `Mgmt-/-` Day 1 → Month 10 molecular damage memory classes (1,242 transient, 320 delayed, 172 persistent, 14 variance-only, 11 biphasic).
5. `Fig05_Rat_DEN_HCC_Modules.png` — Top perturbed `NOC-PUBLIC48` modules in `GSE182860` Rat DEN HCC.
6. `Fig06_Mouse_Multistage_HCC.png` — `GSE93392` Mouse DEN Adenoma vs Advanced HCC module progression.
7. `Fig07_CrossSpecies_Human_HCC_Convergence.png` — Rat DEN HCC → Human HCC (`GSE6764`) module convergence (`r = 0.510`, non-proliferative `r = 0.429`).
8. `Fig08_Somatic_Mutation_vs_DE_Convergence.png` — Open `TCGA-LIHC` top-200 mutated gene enrichment in `GSE6764` Human HCC DEGs (`OR = 1.812, p = 5.61e-4`).
9. `Fig09_Orthogonal_Multiomics_Audit.png` — Open TG-GATEs pathology/ALT & `PXD021142` PRIDE audit.
10. `Fig10_Spatial_Zonation_vs_Injury.png` — `GSE332601` spatial Moran's *I* zonation vs injury (descriptive *n* = 1/arm firewall).
11. `Fig11_Cellularity_Firewall_48.png` — `GSE63726` fractionated Hepatocyte vs NPC (`r = 0.593`) & HPA cellularity firewall.
12. `Fig12_Generic_Stress_Specificity_Challenges.png` — PHH MNU mimic overlap (90.5%), Human HCC vs NASH (`r = 0.589`), Bone Marrow negative control, and LODO stability (95.8%).
13. `Fig13_8Axis_Resilience_Landscape.png` — Eight-axis molecular resilience & carcinogenesis heatmap across mouse, rat, human HCC, and NASH.
14. `Fig14_6Tier_Candidate_Matrix.png` — Six-tier re-adjudication comparing Original 12 (`0/12` at 6/6) vs Additional 36 (`1/36` at 6/6).
15. `Fig15_24Paradox_And_KG_Audit.png` — 24-paradox resolution status & typed KG topology audit.
16. `Fig16_100Hypothesis_Falsification_Scorecard.png` — 100-hypothesis executable falsification-first scorecard across Tracks I–X.
