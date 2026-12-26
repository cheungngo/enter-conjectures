# Programme EC-2026 (`v54.0.0`) Unified Grading Master Report (`grader v2.99.0`)

- **Generated (UTC)**: `2026-12-26T15:39:59Z`
- **Governance**: `ENTER-SIS 4.4` (`TWO_AXIS_DECOUPLING=true`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`)
- **Total Coverage**: **2294 studies** across **104 suites** (**259** Core v1–v10 + **1482** New v11–v54), **342 sub-study conjectures/hypotheses** (`083H` H01–H17 + `109B` H01–H20 + `109C` H01–H24 + `109D` C01–C36 + `110A` H01–H11 + `110C` H01–H12 + `110B` H01–H12 + `110D` H01–H12 + `111A` H01–H12 + `111B` H01–H12 + `111C` H01–H30 + `111D` H01–H48 + `105B` H01–H48 + `106B` H01–H48), and **29 Atlas v9.0 targets/modules**
- **Legacy & Cross-Suite Drift Issues Flagged**: **109** (Study/Finding Conflations Fixed: `108EvI, 108EvM, 110BvC, 110BvG, 110BvH, 105BvC, 106BvD, CONN07AvD, CONN07AvE, CONN07AvU, REV001EvB, REV001EvE, REV001EvF, REV001EvG, REV001EvK, REV001EvL, REV001EvM, REV001EvN, REV001EvO, REV001EvQ, REV001EvR, REV001EvU, rDrugN009, rDrugN010, rDrugN017, rDrugN022, 109FvN, 109FvP, rOnc008, rOnc013`)

## 1. Suite-by-Suite Finding Tier Matrix (All 104 Suites, 2294 Studies)

| Suite | Wave | N | A++ | A+ | A | B | C | D | X | U | M | Mean Priority |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **108B** | CORE (v1-v10) | 12 | 0 | 2 | 0 | 2 | 8 | 0 | 0 | 0 | 0 | 66.4 |
| **108Cv** | CORE (v1-v10) | 20 | 0 | 1 | 11 | 0 | 7 | 0 | 1 | 0 | 0 | 72.7 |
| **108Dv** | CORE (v1-v10) | 20 | 0 | 3 | 2 | 4 | 11 | 0 | 0 | 0 | 0 | 69.5 |
| **108F** | CORE (v1-v10) | 20 | 0 | 6 | 2 | 0 | 8 | 2 | 0 | 2 | 0 | 72.8 |
| **108Ev** | CORE (v1-v10) | 20 | 0 | 0 | 4 | 7 | 6 | 2 | 0 | 1 | 0 | 70.4 |
| **108Hv** | CORE (v1-v10) | 26 | 0 | 0 | 1 | 10 | 10 | 5 | 0 | 0 | 0 | 66.8 |
| **108G** | CORE (v1-v10) | 20 | 0 | 6 | 5 | 2 | 5 | 2 | 0 | 0 | 0 | 77.6 |
| **083D** | CORE (v1-v10) | 8 | 0 | 4 | 3 | 0 | 0 | 0 | 0 | 0 | 1 | 81.7 |
| **ENTERGENO** | CORE (v1-v10) | 34 | 0 | 1 | 23 | 3 | 3 | 0 | 3 | 1 | 0 | 76.9 |
| **CROSSWALK_ENTERGENO** | CORE (v1-v10) | 59 | 0 | 23 | 17 | 0 | 0 | 6 | 12 | 1 | 0 | 82.1 |
| **108I** | CORE (v1-v10) | 20 | 0 | 4 | 5 | 3 | 5 | 1 | 1 | 1 | 0 | 75.3 |
| **083E** | NEW (v11-v75) | 12 | 0 | 2 | 2 | 0 | 0 | 4 | 0 | 1 | 3 | 72.2 |
| **083F** | NEW (v11-v75) | 20 | 0 | 10 | 0 | 1 | 4 | 3 | 0 | 2 | 0 | 82.4 |
| **083G** | NEW (v11-v75) | 20 | 0 | 4 | 0 | 6 | 3 | 0 | 0 | 5 | 2 | 70.9 |
| **083H** | NEW (v11-v75) | 24 | 0 | 5 | 8 | 1 | 6 | 1 | 3 | 0 | 0 | 77.3 |
| **109A** | NEW (v11-v75) | 24 | 0 | 2 | 5 | 9 | 7 | 0 | 0 | 1 | 0 | 72.1 |
| **109B** | NEW (v11-v75) | 12 | 0 | 5 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 80.6 |
| **109C** | NEW (v11-v75) | 24 | 0 | 6 | 8 | 7 | 3 | 0 | 0 | 0 | 0 | 78.4 |
| **109D** | NEW (v11-v75) | 12 | 0 | 5 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 84.2 |
| **ENTERGENO3** | NEW (v11-v75) | 61 | 0 | 28 | 33 | 0 | 0 | 0 | 0 | 0 | 0 | 83.5 |
| **110A** | NEW (v11-v75) | 13 | 0 | 4 | 1 | 0 | 3 | 1 | 0 | 1 | 3 | 67.0 |
| **110C** | NEW (v11-v75) | 13 | 0 | 5 | 6 | 0 | 0 | 1 | 0 | 0 | 1 | 78.6 |
| **110B** | NEW (v11-v75) | 13 | 0 | 2 | 2 | 2 | 1 | 5 | 0 | 0 | 1 | 73.8 |
| **110D** | NEW (v11-v75) | 13 | 0 | 5 | 0 | 3 | 4 | 1 | 0 | 0 | 0 | 74.0 |
| **111A** | NEW (v11-v75) | 13 | 0 | 7 | 0 | 5 | 0 | 1 | 0 | 0 | 0 | 79.4 |
| **111B** | NEW (v11-v75) | 12 | 0 | 4 | 1 | 0 | 6 | 0 | 0 | 0 | 1 | 68.2 |
| **111C** | NEW (v11-v75) | 17 | 0 | 9 | 0 | 4 | 0 | 2 | 0 | 1 | 1 | 80.4 |
| **111D** | NEW (v11-v75) | 24 | 0 | 14 | 0 | 9 | 0 | 0 | 0 | 0 | 1 | 81.7 |
| **106A** | NEW (v11-v75) | 6 | 0 | 4 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 84.7 |
| **105A** | NEW (v11-v75) | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.5 |
| **105B** | NEW (v11-v75) | 25 | 0 | 14 | 0 | 10 | 0 | 1 | 0 | 0 | 0 | 82.1 |
| **106B** | NEW (v11-v75) | 25 | 0 | 8 | 0 | 16 | 0 | 1 | 0 | 0 | 0 | 79.0 |
| **086S** | NEW (v11-v75) | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.7 |
| **103B** | NEW (v11-v75) | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 7 | 46.7 |
| **103E** | NEW (v11-v75) | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.7 |
| **082A** | NEW (v11-v75) | 6 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.8 |
| **074D** | NEW (v11-v75) | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.8 |
| **104A** | NEW (v11-v75) | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.8 |
| **084C** | NEW (v11-v75) | 20 | 0 | 15 | 0 | 2 | 0 | 2 | 0 | 0 | 1 | 83.9 |
| **087G** | NEW (v11-v75) | 13 | 0 | 9 | 0 | 3 | 0 | 1 | 0 | 0 | 0 | 84.2 |
| **094I** | NEW (v11-v75) | 13 | 0 | 4 | 0 | 6 | 0 | 1 | 0 | 0 | 2 | 75.6 |
| **107A** | NEW (v11-v75) | 6 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.7 |
| **104B** | NEW (v11-v75) | 25 | 0 | 14 | 0 | 7 | 0 | 4 | 0 | 0 | 0 | 82.8 |
| **011C** | NEW (v11-v75) | 25 | 0 | 16 | 0 | 6 | 0 | 3 | 0 | 0 | 0 | 83.6 |
| **091J** | NEW (v11-v75) | 25 | 0 | 15 | 0 | 7 | 0 | 3 | 0 | 0 | 0 | 83.3 |
| **104C** | NEW (v11-v75) | 27 | 0 | 9 | 0 | 10 | 0 | 5 | 0 | 0 | 3 | 77.7 |
| **091L** | NEW (v11-v75) | 25 | 0 | 14 | 0 | 9 | 0 | 2 | 0 | 0 | 0 | 82.4 |
| **091K** | NEW (v11-v75) | 25 | 0 | 15 | 0 | 6 | 0 | 1 | 0 | 0 | 3 | 80.2 |
| **104D** | NEW (v11-v75) | 27 | 0 | 11 | 0 | 7 | 0 | 7 | 0 | 0 | 2 | 79.8 |
| **102B** | NEW (v11-v75) | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.6 |
| **102C** | NEW (v11-v75) | 3 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.6 |
| **107B** | NEW (v11-v75) | 36 | 0 | 32 | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 86.3 |
| **102D** | NEW (v11-v75) | 2 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.7 |
| **084D** | NEW (v11-v75) | 40 | 0 | 35 | 0 | 1 | 0 | 0 | 0 | 0 | 4 | 83.9 |
| **102E** | NEW (v11-v75) | 2 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.5 |
| **110E** | NEW (v11-v75) | 33 | 0 | 11 | 0 | 10 | 0 | 8 | 0 | 1 | 3 | 75.1 |
| **108J** | NEW (v11-v75) | 33 | 0 | 9 | 11 | 8 | 0 | 4 | 0 | 0 | 1 | 77.7 |
| **110G** | NEW (v11-v75) | 13 | 0 | 3 | 0 | 10 | 0 | 0 | 0 | 0 | 0 | 75.3 |
| **110H** | NEW (v11-v75) | 36 | 0 | 10 | 3 | 22 | 0 | 0 | 0 | 0 | 1 | 75.3 |
| **112A** | NEW (v11-v75) | 33 | 0 | 11 | 5 | 11 | 0 | 5 | 0 | 0 | 1 | 77.8 |
| **110F** | NEW (v11-v75) | 33 | 0 | 19 | 3 | 7 | 0 | 0 | 0 | 1 | 3 | 78.9 |
| **112B** | NEW (v11-v75) | 17 | 0 | 7 | 0 | 8 | 0 | 2 | 0 | 0 | 0 | 79.7 |
| **112C** | NEW (v11-v75) | 33 | 0 | 9 | 1 | 21 | 0 | 1 | 0 | 1 | 0 | 75.5 |
| **011D** | NEW (v11-v75) | 33 | 0 | 15 | 0 | 14 | 0 | 4 | 0 | 0 | 0 | 80.1 |
| **112D** | NEW (v11-v75) | 33 | 0 | 9 | 3 | 20 | 0 | 0 | 0 | 0 | 1 | 76.4 |
| **011E** | NEW (v11-v75) | 60 | 0 | 28 | 0 | 24 | 0 | 8 | 0 | 0 | 0 | 80.1 |
| **113A** | NEW (v11-v75) | 53 | 0 | 27 | 0 | 21 | 0 | 4 | 0 | 0 | 1 | 79.2 |
| **084E** | NEW (v11-v75) | 40 | 0 | 20 | 9 | 9 | 0 | 2 | 0 | 0 | 0 | 81.1 |
| **109E** | NEW (v11-v75) | 24 | 0 | 5 | 14 | 3 | 0 | 1 | 0 | 0 | 1 | 78.1 |
| **113B** | NEW (v11-v75) | 13 | 0 | 7 | 3 | 1 | 0 | 2 | 0 | 0 | 0 | 82.9 |
| **113C** | NEW (v11-v75) | 53 | 0 | 41 | 0 | 0 | 6 | 2 | 0 | 2 | 2 | 82.7 |
| **REV001** | NEW (v11-v75) | 12 | 0 | 9 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 86.4 |
| **CONN01** | NEW (v11-v75) | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 86.6 |
| **CONN02** | NEW (v11-v75) | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 86.3 |
| **REV001B** | NEW (v11-v75) | 33 | 0 | 28 | 0 | 0 | 0 | 4 | 0 | 1 | 0 | 86.3 |
| **CONN03** | NEW (v11-v75) | 9 | 0 | 8 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 87.0 |
| **REV002A** | NEW (v11-v75) | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.5 |
| **CONN04** | NEW (v11-v75) | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 86.5 |
| **CONN05** | NEW (v11-v75) | 8 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.8 |
| **REV002B** | NEW (v11-v75) | 27 | 0 | 16 | 0 | 5 | 0 | 5 | 0 | 0 | 1 | 83.1 |
| **CONN06** | NEW (v11-v75) | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87.5 |
| **REV001C** | NEW (v11-v75) | 53 | 0 | 49 | 0 | 0 | 0 | 2 | 0 | 0 | 2 | 86.2 |
| **CONN01B** | NEW (v11-v75) | 13 | 0 | 12 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 87.5 |

## 2. Study-Level Distributions (Axis 1 — All 2294 Studies)

| Execution Status | Count | | Audit Status | Count | | Rigor Tier | Count |
| :--- | ---: | :---: | :--- | ---: | :---: | :--- | ---: |
| `LIVE_COMPLETE` | 1593 | | `CERTIFIED` | 2195 | | `S1_GOLD` | 2134 |
| `PARTIAL_BOT_MISS` | 691 | | `GUARDED` | 22 | | `S2_HIGH` | 140 |
| `STAGED_COLAB` | 10 | | `CAPPED` | 24 | | `S3_STANDARD` | 6 |
| | | | `CONFOUNDED` | 29 | | `S5_STAGED_ONLY` | 10 |
| | | | `UNAUDITED` | 24 | | | |

## 3. Finding-Level Tier Totals (All 2294 Studies vs. 1482 New v11–v54 Studies vs. 342 Conjectures)

| Finding Tier | All 2294 Studies | New 1482 Studies (`083E`–`011E`) | 342 Sub-Study Conjectures (`083H`+`109B`+`109C`+`109D`+`110A`+`110C`+`110B`+`110D`+`111A`+`111B`+`111C`+`111D`+`105B`+`106B`) |
| :---: | ---: | ---: | ---: |
| **A++** | 0 | 0 | 0 |
| **A+** | 1269 | 783 | 0 |
| **A** | 206 | 129 | 180 |
| **B** | 386 | 337 | 53 |
| **C** | 125 | 44 | 83 |
| **D** | 208 | 117 | 5 |
| **X** | 20 | 3 | 4 |
| **U** | 27 | 17 | 10 |
| **M** | 53 | 52 | 7 |

## 4. Spotlight: Top Findings from the 55 New Suites (`083E`–`011E`, 1482 Studies)

| Study | Suite | Tier | Confounder Flag | Novelty | Impact | Robustness | Priority | Claim Summary |
| :--- | :--- | :---: | :--- | ---: | ---: | ---: | ---: | :--- |
| `083FvQ` | 083F | **A+** | `PASS` | 92.0 | 92.0 | 98.0 | **94.4** | Context-Specific Human Metformin Atlas (MILES, MASTERS, Bed-Rest, 7d Recovery) & Decoupled Orga |
| `083FvS` | 083F | **A+** | `PASS` | 92.0 | 92.0 | 98.0 | **94.4** | Human Randomized Arterial Quercetin Trial (GSE278420 Exact 924 Randomization) & Reconciled GTEx |
| `083FvA` | 083F | **A+** | `PASS` | 92.0 | 92.0 | 97.2 | **94.1** | SRL Isoform Usage (ENST00000399609/537996/572111), Calcium Handling (M11), Aging & Resistance T |
| `083FvT` | 083F | **A+** | `PASS` | 84.0 | 92.0 | 98.0 | **92.4** | 10-Vector Skeletal Muscle Resilience Geometry Across 11 Human Cohorts (A, S, E, D, R, I1-I5) &  |
| `REV001BvT` | REV001B | **A+** | `PASS` | 92.0 | 86.0 | 98.0 | **92.3** | Suite REV001B-R1 (Track IV, FALSIFIED,SUPPORTED): Mgmt-/- DNA-Repair Gating of Mouse Liver NDMA |
| `083FvN` | 083F | **A+** | `PASS` | 92.0 | 86.0 | 97.2 | **92.0** | Mammalian Comparative Longevity Transcriptomics: PGLS + Body-Mass Adjustment (GSE227359) & Reas |
| `083GvN` | 083G | **A+** | `PASS` | 92.0 | 86.0 | 97.2 | **92.0** | Cross-Population Genetic (Track 1) & 5-Cohort Molecular Transport (Track 2) [REPLICATED_DIRECTI |
| `CONN01BvI` | CONN01B | **A+** | `PASS` | 92.0 | 86.0 | 97.2 | **92.0** | ORAI1 49-tissue GTEx v8 conditional eQTL (20 independent signals; rs4760125 Whole_Blood/Pancrea |
| `083GvA` | 083G | **A+** | `PASS` | 82.0 | 92.0 | 98.0 | **91.9** | Repeated Disuse Molecular Memory (GSE310344 B -> A1 -> R -> A2 & GSE224900 Bed Rest) [REPLICATE |
| `109DvL` | 109D | **A+** | `PASS` | 82.0 | 92.0 | 98.0 | **91.9** | Immunotherapy Provenance Audit (YUMM/MC38/ENA) & Programme 109D Integrated Master Atlas [REPLIC |
| `EGC-sci-v17X-18-entergeno` | ENTERGENO3 | **A+** | `PASS` | 82.0 | 92.0 | 98.0 | **91.9** | Evidence-Grade Stability Under Cohort Removal & Claim Lineage SPOF Audit [EMPIRICAL_DEPOSITED_R |
| `109CvP` | 109C | **A+** | `PASS` | 82.0 | 92.0 | 97.2 | **91.6** | Longitudinal Host Epigenetic Recovery [REPLICATED_DIRECTIONAL_ASSOCIATION, Legacy Grade A] |
| `083HvU` | 083H | **A+** | `PASS` | 78.0 | 92.0 | 98.0 | **90.9** | Evolutionary Conservation of Intervention-Associated Molecular Responses — COMPLETED_EMPIRICAL |
| `109BvD` | 109B | **A+** | `PASS` | 78.0 | 92.0 | 98.0 | **90.9** | Natural PD-1 Loss & Human Immunotherapy Toxicity [SUPPORTED, Legacy Grade A] |
| `083HvQ` | 083H | **A+** | `PASS` | 82.0 | 92.0 | 95.0 | **90.7** | Independent External Validation of Molecular Resilience Score v2 — COMPLETED_EMPIRICAL |
| `083FvB` | 083F | **A+** | `PASS` | 84.0 | 86.0 | 98.0 | **90.3** | DNA Repair & Replication Fidelity (M01-M04): Senescence vs Quiescence vs Proliferation & GESTAL |
| `113CvU` | 113C | **A+** | `PASS` | 84.0 | 86.0 | 98.0 | **90.3** | Suite 113C-R2 (Track V, CGR-v2=Permissive): SUPPORTED_REPLICATED [LIVE_GTEX_V2_API + R1_GTEX_V1 |
| `113CvV` | 113C | **A+** | `PASS` | 84.0 | 86.0 | 98.0 | **90.3** | Suite 113C-R2 (Track V, CGR-v2=Permissive): SUPPORTED_REPLICATED [LIVE_GTEX_V2_54TISSUE_EXPRESS |
| `113CvW` | 113C | **A+** | `PASS` | 84.0 | 86.0 | 98.0 | **90.3** | Suite 113C-R2 (Track V, CGR-v2=Initiator): SUPPORTED_REPLICATED [LIVE_GTEX_V2_API + LIVE_ENTER_ |
| `113CvX` | 113C | **A+** | `PASS` | 84.0 | 86.0 | 98.0 | **90.3** | Suite 113C-R2 (Track V, CGR-v2=Initiator): PARTIALLY_SUPPORTED [R1_AUDITED_GWAS_CROSSWALK + LIV |

## 5. Sub-Study Conjecture & Hypothesis Ledger (`083H` H01–H17, `109B` H01–H20, `109C` H01–H24 & `109D` C01–C36, 342 Claims)

| Conjecture ID | Suite | Linked Studies | Raw Status | Tier | Confounder | Priority | Statement |
| :--- | :--- | :--- | :--- | :---: | :--- | ---: | :--- |
| `083H-H01` | 083H | `A,C` | `PARTIALLY_SUPPORTED_GLIAL` | **B** | `PASS` | 67.9 | Cellular redox coordination failure |
| `083H-H02` | 083H | `B` | `STAGE2_GATED_EXPLORATORY_CEILING` | **C** | `PASS` | 55.8 | Neighborhood-dependent neuronal maintenance |
| `083H-H03` | 083H | `D` | `MIXED_CONSERVATIVE_UNDER_TOST` | **C** | `PASS` | 55.8 | Translational buffering failure |
| `083H-H04` | 083H | `E` | `STAGE2_GATED` | **C** | `PASS` | 55.8 | Subcellular maintenance displacement |
| `083H-H05` | 083H | `F` | `PARTIALLY_SUPPORTED` | **B** | `PASS` | 67.9 | Multiprotein-complex production imbalance |
| `083H-H06` | 083H | `G` | `LEVEL3_TRIANGULATED` | **C** | `PASS` | 55.8 | Regulatory-layer compensation |
| `083H-H07` | 083H | `H` | `RNA_PROXY_ONLY_STAGE2_ATAC` | **C** | `PASS` | 55.8 | Chromatin accessibility buffering |
| `083H-H08` | 083H | `I` | `TESTED_COVARIATE_ADJUSTED` | **C** | `PASS` | 55.8 | Nuclear architectural vulnerability |
| `083H-H09` | 083H | `J` | `STRONGLY_SUPPORTED` | **A** | `PASS` | 78.4 | Senescence-associated inflammatory & proliferation mimicry |
| `083H-H10` | 083H | `K` | `EMPIRICALLY_TESTED_MAMMALIA` | **C** | `PASS` | 55.8 | Evolutionary conservation of maintenance relationships |
| `083H-H11` | 083H | `L` | `TISSUE_CONTRAST_TESTED` | **C** | `PASS` | 55.8 | Differential cellular maintenance allocation |
| `083H-H12` | 083H | `M` | `EMPIRICALLY_QUANTIFIED` | **C** | `PASS` | 55.8 | Aging-longevity evolutionary opposition |
| `083H-H13` | 083H | `N` | `PARTIALLY_SUPPORTED_H3_TRAPS` | **B** | `PASS` | 67.9 | Multi-signal genetic heterogeneity |
| `083H-H14` | 083H | `O` | `CATALOGUE_AND_API_VERIFIED` | **C** | `PASS` | 55.8 | RNA-protein genetic disconnection |
| `083H-H15` | 083H | `P` | `SUPPORTED_FOR_SRL_AND_ISOFORMS` | **A** | `PASS` | 78.4 | Isoform-specific maintenance |
| `083H-H16` | 083H | `V` | `EMPIRICALLY_DECOMPOSED` | **C** | `COMPOSITION_CONFOUNDED` | 51.8 | Coordination-based resilience |
| `083H-H17` | 083H | `W` | `CONTINUOUS_LATENT_DIMENSIONS_PREFERRED` | **C** | `PASS` | 55.8 | Multiple reproducible resilience states |
| `109B-H01` | 109B | `109BvA` | `PARTIALLY_SUPPORTED_PROVENANCE_GAP` | **B** | `PROVENANCE_CONFOUNDED` | 64.4 | MC38 genomic provenance contributes to interlaboratory heterogeneity |
| `109B-H02` | 109B | `109BvA` | `SUPPORTED` | **A** | `PASS` | 78.9 | Tumor identity cannot be recovered reliably from host-cell expression alone |
| `109B-H03` | 109B | `109BvB` | `NOT_IDENTIFIABLE` | **U** | `PASS` | 49.1 | Apparent amphibian BRCA1 absence persists after annotation-quality adjustment |
| `109B-H04` | 109B | `109BvB` | `DIRECTIONAL_ONLY` | **C** | `PASS` | 56.3 | BARD1 retention distinguishes evolutionary repair architectures |
| `109B-H05` | 109B | `109BvB` | `SUPPORTED` | **A** | `PASS` | 78.9 | Historical HRD and contemporary repair transcription can diverge |
| `109B-H06` | 109B | `109BvC` | `REPLICATED` | **A** | `PASS` | 78.9 | Replication- and repair-associated hypermutation differ beyond mutation burden |
| `109B-H07` | 109B | `109BvC` | `SUPPORTED` | **A** | `PASS` | 78.9 | POLE-associated molecular effects differ between cancer lineages |
| `109B-H08` | 109B | `109BvD` | `EVALUATED_LIVE` | **A** | `PASS` | 78.9 | Baseline immune organization contributes to clinical toxicity associations |
| `109B-H09` | 109B | `109BvD` | `SUPPORTED` | **B** | `COMPOSITION_CONFOUNDED` | 64.4 | Leukocyte composition explains part of checkpoint-associated clinical variation |
| `109B-H10` | 109B | `109BvE` | `SUPPORTED` | **A** | `PASS` | 78.9 | Human HIV-associated immune signatures vary by cellular compartment |
| `109B-H11` | 109B | `109BvE` | `SUPPORTED` | **A** | `PASS` | 78.9 | Cross-cohort immune associations weaken after age and treatment adjustment |
| `109B-H12` | 109B | `109BvF` | `REPLICATED` | **A** | `COMPOSITION_CONFOUNDED` | 74.9 | B2M genomic disruption and low RNA expression are distinct tumor states |
| `109B-H13` | 109B | `109BvG` | `SUPPORTED` | **A** | `PASS` | 78.9 | RNA stress-associated transcription does not establish RNA-processing activity |
| `109B-H14` | 109B | `109BvG` | `NOT_MEASURED` | **M** | `PASS` | 39.6 | Noncanonical translation evidence frequently lacks independent protein confirmat |
| `109B-H15` | 109B | `109BvH` | `SUPPORTED` | **B** | `COMPOSITION_CONFOUNDED` | 64.4 | Blood-based HIV-associated epigenetic aging is partially composition-dependent |
| `109B-H16` | 109B | `109BvH` | `NOT_MEASURED` | **M** | `PASS` | 39.6 | Longitudinal methylation changes differ before and after cellular adjustment |
| `109B-H17` | 109B | `109BvI` | `NOT_MEASURED` | **M** | `PASS` | 39.6 | cXnorep39 evolutionary preservation exceeds matched noncanonical ORF expectation |
| `109B-H18` | 109B | `109BvI` | `REPLICATED` | **A** | `PASS` | 78.9 | X-linked tumor transcription exhibits tissue-dependent sex associations |
| `109B-H19` | 109B | `109BvJ` | `SUPPORTED` | **B** | `COMPOSITION_CONFOUNDED` | 64.4 | Repeat-associated expression varies with genomic neighborhood and cellular state |
| `109B-H20` | 109B | `109BvK` | `DIRECTIONAL_ONLY` | **C** | `PASS` | 56.3 | Hippo immunoglobulin domain architecture represents independent evolutionary rem |
| `109C-H01` | 109C | `109CvA` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | DNA replication/repair modules change earlier than mito/inflammatory modules |
| `109C-H02` | 109C | `109CvB` | `EXPLORATORY_ONLY` | **C** | `PASS` | 56.8 | Methylation and transcriptional timing differ across maintenance pathways |
| `109C-H03` | 109C | `109CvC` | `EXPLORATORY_ONLY` | **C** | `PASS` | 56.8 | SURF1 fibroblasts combine ordinary ageing with disease-specific alterations |
| `109C-H04` | 109C | `109CvD` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 68.9 | Age-dependent muscle differences are larger in acute exercise than basal trainin |
| `109C-H05` | 109C | `109CvE` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Muscle calcium-handling shifts alter coordination with OXPHOS |
| `109C-H06` | 109C | `109CvF` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 68.9 | Multi-subunit proteostasis balance captures exercise effects beyond mean express |
| `109C-H07` | 109C | `109CvG` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | A subset of signatures distinguishes senescence from quiescence across models |
| `109C-H08` | 109C | `109CvH` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 68.9 | Subtelomeric senescence changes depend on chromatin/baseline context beyond dist |
| `109C-H09` | 109C | `109CvI` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 68.9 | NAD, polyamine, autophagy and mitochondrial coupling changes across lifespan |
| `109C-H10` | 109C | `109CvJ` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Apparent DNA repair elevation in unstable tumors attenuates after proliferation  |
| `109C-H11` | 109C | `109CvK` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 68.9 | Continuous genomic-transcriptional discordance outperforms binary quadrants |
| `109C-H12` | 109C | `109CvL` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 68.9 | MMR transcription provides subtype-dependent prognostic info in external CRC |
| `109C-H13` | 109C | `109CvM` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `COMPOSITION_CONFOUNDED` | 75.4 | Substantial bulk cancer expression variance reflects cellular composition |
| `109C-H14` | 109C | `109CvN` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 68.9 | Ageing maintenance signatures distribute differently across tumor and stroma |
| `109C-H15` | 109C | `109CvO` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Multicellular heterogeneity adds prognostic information beyond stage |
| `109C-H16` | 109C | `109CvP` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Host methylation and epigenetic age show differential recovery under ART |
| `109C-H17` | 109C | `109CvQ` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `COMPOSITION_CONFOUNDED` | 75.4 | Whole-blood epigenetic ageing splits into composition-robust vs sensitive CpGs |
| `109C-H18` | 109C | `109CvR` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Inter-individual methylation variability captures age information beyond mean sh |
| `109C-H19` | 109C | `109CvS` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Apparent vertebrate gene absences reflect nomenclature and annotation gaps |
| `109C-H20` | 109C | `109CvT` | `EXPLORATORY_ONLY` | **C** | `PASS` | 56.8 | Maintenance conservation associates with mammalian longevity residuals |
| `109C-H21` | 109C | `109CvU` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Multisubunit maintenance complexes show higher evolutionary retention than singl |
| `109C-H22` | 109C | `109CvV` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Compact Molecular Resilience Score 3.0 generalizes better than high-dimensional  |
| `109C-H23` | 109C | `109CvW` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `PASS` | 79.4 | Relative-rank pathway representations generalize better across platforms |
| `109C-H24` | 109C | `109CvX` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | **A** | `COMPOSITION_CONFOUNDED` | 75.4 | Confounding-penalized evidence grading yields more reproducible rankings |
| `C01` | 109D | `109DvA` | `REPLICATED` | **A** | `COMPOSITION_CONFOUNDED` | 75.7 | Peto-paradox mammalian tumor-suppressor expansion vs TCGA TP53 DDR confounding |
| `C02` | 109D | `109DvA` | `REPLICATED` | **A** | `PASS` | 79.7 | Proliferation + FGA adjustment collapses apparent TP53-DDR elevation to null |
| `C03` | 109D | `109DvA` | `SUPPORTED` | **A** | `PASS` | 79.7 | AnAge mammalian longevity residual scaling across 1,023 species |
| `C04` | 109D | `109DvB` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 69.2 | ALT-proxy ATRX/DAXX mutational status decouples from bulk DDR after proliferatio |
| `C05` | 109D | `109DvB` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 69.2 | TERT vs ATRX/DAXX transcriptional-genomic discordance across 4 TCGA cohorts |
| `C06` | 109D | `109DvB` | `SUPPORTED` | **A** | `PASS` | 79.7 | Pan-cancer telomere maintenance heterogeneity (PM-HKSJ I2 > 30%) |
| `C07` | 109D | `109DvC` | `SUPPORTED` | **A** | `PASS` | 79.7 | Genomic VHL loss vs WT-low VHL share Hypoxia (D08) elevation in TCGA-KIRC |
| `C08` | 109D | `109DvC` | `SUPPORTED` | **A** | `PASS` | 79.7 | Genomic VHL loss vs WT-low VHL diverge sharply on MitoCarta 3.0 OXPHOS (g=-0.625 |
| `C09` | 109D | `109DvC` | `SUPPORTED` | **A** | `PASS` | 79.7 | Renal subtype specificity of VHL-OXPHOS coupling across KIRC/KIRP/KICH |
| `C10` | 109D | `109DvD` | `REPLICATED` | **A** | `PASS` | 79.7 | GTEx v8 SRL Muscle_Skeletal splicing dominance (105 sQTLs vs 1 eQTL, p=9.26e-186 |
| `C11` | 109D | `109DvD` | `REPLICATED` | **A** | `PASS` | 79.7 | Pan-tissue regulatory class separation (D1 Splicing-Dominant across 48 pairs) |
| `C12` | 109D | `109DvD` | `REPLICATED` | **A** | `PASS` | 79.7 | Isoform-only aging switches in GSE164471 GESTALT skeletal muscle (FDR<0.05) |
| `C13` | 109D | `109DvE` | `SUPPORTED` | **A** | `PASS` | 79.7 | GSE112087 forensic lane-collapse (120 libraries -> 60 unique donors) |
| `C14` | 109D | `109DvE` | `REPLICATED` | **A** | `PASS` | 79.7 | Cross-cohort SLE D13 ISG replication across GSE112087 & GSE72509 (g=+1.43 & +1.5 |
| `C15` | 109D | `109DvE` | `REPLICATED` | **A** | `COMPOSITION_CONFOUNDED` | 75.7 | Composition-adjusted SLE D13 persistence after Myeloid+T-cell control |
| `C16` | 109D | `109DvF` | `REPLICATED` | **A** | `PASS` | 79.7 | CCLE proteome x DepMap 24Q4 RNA-seq within-gene coupling (n=370 lines, 10,982 ge |
| `C17` | 109D | `109DvF` | `REPLICATED` | **A** | `PASS` | 79.7 | Stoichiometric buffering of multi-subunit protein complexes (g=-1.665, p=1.45e-1 |
| `C18` | 109D | `109DvF` | `REPLICATED` | **A** | `PASS` | 79.7 | Detection-fraction bias is minimal across non-imputed protein abundances (rho=+0 |
| `C19` | 109D | `109DvG` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 69.2 | HIV+ whole blood exhibits positive Horvath DNAmAge-Age acceleration in GSE53840 |
| `C20` | 109D | `109DvG` | `CONTEXT_DEPENDENT` | **B** | `PASS` | 69.2 | Flow-cytometry leukocyte & CD38/CD8 activation markers attenuate viral-load EAA  |
| `C21` | 109D | `109DvG` | `REPLICATED` | **A** | `PASS` | 79.7 | GSE217633 96-week ART achieves 85.2% viral suppression (<50 copies/mL) across 18 |
| `C22` | 109D | `109DvH` | `SUPPORTED` | **A** | `PASS` | 79.7 | GSE268487 3-contrast algebra separates H1 senescence-specific up from H2/H6 shar |
| `C23` | 109D | `109DvH` | `SUPPORTED` | **A** | `PASS` | 79.7 | Multi-modality senescence concordance in GSE262856 MRC5 and GSE63577 fibroblast  |
| `C24` | 109D | `109DvH` | `REPLICATED` | **A** | `PASS` | 79.7 | Standard gene-level public RNA-seq matrices lack dedicated TE/LINE-1 subfamily q |
| `C25` | 109D | `109DvI` | `SUPPORTED` | **A** | `PASS` | 79.7 | Structural XIST-Sex collinearity (r=0.922, VIF>6.7) distorts naive joint models |
| `C26` | 109D | `109DvI` | `SUPPORTED` | **A** | `PASS` | 79.7 | XCI-escape 7-gene score robustly couples with D13 ISG across all 9/9 specificati |
| `C27` | 109D | `109DvI` | `REPLICATED` | **A** | `PASS` | 79.7 | Female-vs-male XCI-escape elevation replicates across non-BRCA TCGA cohorts (KIR |
| `C28` | 109D | `109DvJ` | `SUPPORTED` | **A** | `PASS` | 79.7 | Arm J1 permutation test quantifies age-associated inter-module covariance drift |
| `C29` | 109D | `109DvJ` | `SUPPORTED` | **A** | `PASS` | 79.7 | Arm J2 strictly leakage-free nested CV isolates frozen-reference covariance devi |
| `C30` | 109D | `109DvJ` | `SUPPORTED` | **A** | `PASS` | 79.7 | Multi-tissue human aging generalization across muscle (GSE164471/167186) & fibro |
| `C31` | 109D | `109DvK` | `REPLICATED` | **A** | `PASS` | 79.7 | Zenin healthspan GWAS polarity-aligned replication of canonical aging loci (p<5e |
| `C32` | 109D | `109DvK` | `SUPPORTED` | **A** | `PASS` | 79.7 | GTEx v8 Whole_Blood cis-eQTL anchoring of healthspan loci with Wakefield ABF PIP |
| `C33` | 109D | `109DvK` | `REPLICATED` | **A** | `PASS` | 79.7 | OpenFDA FAERS element-wise True-PS filtering separates primary suspect from co-m |
| `C34` | 109D | `109DvL` | `REPLICATED` | **A** | `PROVENANCE_CONFOUNDED` | 75.7 | GSE84264 YUMM melanoma locked baseline vs MC38 IO cohorts (GSE189469/GSE273488)  |
| `C35` | 109D | `109DvL` | `REPLICATED` | **A** | `PASS` | 79.7 | ENA PRJEB56522 live API run manifest verification |
| `C36` | 109D | `109DvL` | `REPLICATED` | **A** | `PASS` | 79.7 | End-to-end ENTER-SIS 4.4 governance (zero synthetic data, zero silent imputation |
| `110A-H01` | 110A | `110AvA` | `EXPLORATORY_ONLY` | **C** | `PASS` | 55.8 | [Conjecture #25] LINC03112 PAR1 X/Y Locus Audit, Cross-Release GTEx v8/v10 Brain |
| `110A-H02` | 110A | `110AvB` | `bot_MISS` | **M** | `PASS` | 39.1 | [Conjecture #25] Human Neuronal & Organoid Ribo-seq Translation Efficiency Audit |
| `110A-H03` | 110A | `110AvC` | `NOT_IDENTIFIABLE` | **U** | `PASS` | 48.6 | [Conjecture #25] LINC03112 Neurogenetic Identifiability, eQTL Catalogue R8 & PAR |
| `110A-H04` | 110A | `110AvD` | `bot_MISS` | **M** | `PASS` | 39.1 | [Conjecture #233] OpenNeuro ds003768 Simultaneous EEG-fMRI Sleep Modality & Sync |
| `110A-H05` | 110A | `110AvE` | `bot_MISS` | **M** | `PASS` | 39.1 | [Conjecture #233] Slow-Wave Frequency Specificity & Physiological-Artifact Contr |
| `110A-H06` | 110A | `110AvF` | `EXPLORATORY_ONLY` | **C** | `PASS` | 55.8 | [Ch. VIII, XVII] Cnidarian Glutamate-Gated Potassium Channel (iGluR-K+) Comparat |
| `110A-H07` | 110A | `110AvG` | `NOT_IDENTIFIABLE` | **U** | `COMPOSITION_CONFOUNDED` | 44.6 | [Ch. VIII, XVII] Human Epilepsy Glutamate-Excitation vs K+-Repolarization Transc |
| `110A-H08` | 110A | `110AvH` | `SUPPORTED` | **A** | `PASS` | 78.4 | [Ch. VIII, I] Shark GPR139 Comparative Axis, GTEx v8/v10 Brain Specificity & Hab |
| `110A-H09` | 110A | `110AvI` | `SUPPORTED` | **A** | `PASS` | 78.4 | [Conjecture #26] OAS-RNase L-RTCB & Microglial Interferonopathy Axis in Human Ne |
| `110A-H10` | 110A | `110AvJ` | `SUPPORTED` | **A** | `PASS` | 78.4 | [Ch. VII] Orai Ca2+ Entry & NAD+-Cleaving TIR/SARM1 Transcriptional Axis in Micr |
| `110A-H11` | 110A | `110AvK` | `EXPLORATORY_ONLY` | **C** | `PASS` | 55.8 | [Conjecture #111 / Ch. VIII, V] Hippo Ig Heavy-Chain Biophysical Audit (110AvK.1 |
| `110C-H01` | 110C | `110CvA` | `SUPPORTED` | **A** | `PASS` | 78.4 | Human Habenula and Basal-Ganglia GPR139 Spatial Transcriptomic Atlas |
| `110C-H02` | 110C | `110CvB` | `EQUIVALENT_TO_NULL` | **D** | `PASS` | 76.5 | Within-Patient Epileptic Cortical Excitability and Cell-Type Localization |
| `110C-H03` | 110C | `110CvC` | `REPLICATED` | **A** | `PASS` | 78.4 | Nuclear-Envelope and Nuclear-Pore Maintenance Across Human Brain and Skeletal Mu |
| `110C-H04` | 110C | `110CvD` | `bot_MISS` | **M** | `PASS` | 39.1 | Neuroimmune and Molecular Maintenance Genetic Colocalization Atlas |
| `110C-H05` | 110C | `110CvE` | `REPLICATED` | **A** | `PASS` | 78.4 | Human Neurodegenerative and Systemic Myeloid Transcriptional Concordance |
| `110C-H06` | 110C | `110CvF` | `REPLICATED` | **A** | `PASS` | 78.4 | Longitudinal OXPHOS-Redox-Calcium Transcriptional Coordination |
| `110C-H07` | 110C | `110CvG` | `SUPPORTED` | **A** | `PASS` | 78.4 | Pan-Mammalian Longevity and Molecular Maintenance Evolution |
| `110C-H08` | 110C | `110CvH` | `SUPPORTED` | **A** | `PASS` | 78.4 | Cancer-Neurodegeneration Molecular Polarity and Proteomic Concordance |
| `110C-H09` | 110C | `110CvI` | `SUPPORTED` | **A** | `PASS` | 78.4 | Comparative Protein Annotation Reliability and Evolutionary Conservation Atlas |
| `110C-H10` | 110C | `110CvJ` | `SUPPORTED` | **A** | `PASS` | 78.4 | PAR1 Annotation, Tissue-Specific Isoform Usage and Neuronal Translation Evidence |
| `110C-H11` | 110C | `110CvK` | `SUPPORTED` | **A** | `PASS` | 78.4 | Public Pharmacogenomic, Transcriptomic and Drug-Safety Evidence Atlas |
| `110C-H12` | 110C | `110CvL` | `SUPPORTED` | **A** | `PASS` | 78.4 | Integrated Molecular Resilience Atlas and Cross-Suite Evidence Adjudication |
| `110B-H01` | 110B | `110BvA` | `SUPPORTED_METHODOLOGICAL` | **A** | `PASS` | 78.4 | LINC03112 and Pseudoautosomal Annotation Evolution Atlas |
| `110B-H02` | 110B | `110BvB` | `PRELIMINARY_BULK_STAGE2_SPATIAL_PENDING` | **C** | `PASS` | 55.8 | Human Habenula GPR139 Spatial and Cell-Type-Specific Expression Atlas |
| `110B-H03` | 110B | `110BvC` | `DIVERGENT_OR_NULL_WITHIN_PATIENT` | **D** | `PASS` | 76.5 | Within-Patient Epileptic Excitability and Potassium-Repolarization Atlas |
| `110B-H04` | 110B | `110BvD` | `PARTIAL_OR_COHORT_SPECIFIC` | **C** | `PASS` | 55.8 | Sleep Deprivation, Circadian Disruption and Molecular Maintenance Failure |
| `110B-H05` | 110B | `110BvE` | `ATTENUATED_OR_NULL_AFTER_CELL_ADJ` | **D** | `PASS` | 76.5 | DNA Repair, Replication Independence and Regional Human Brain Ageing |
| `110B-H06` | 110B | `110BvF` | `REPLICATED_TRANSCRIPTIONAL_COUPLING` | **A** | `PASS` | 78.4 | Polyamine–Hypusination–Autophagy Coupling in Brain Ageing |
| `110B-H07` | 110B | `110BvG` | `OXPHOS_ADJUSTED_DECONFOUNDING_COMPLETE` | **C** | `COMPOSITION_CONFOUNDED` | 51.8 | Mitochondrial RNA Maintenance and NAD+ Resilience in Human Neurodegeneration |
| `110B-H08` | 110B | `110BvH` | `UNSUPPORTED_GENERALIZATION` | **A** | `PASS` | 78.4 | Human Alzheimer's Microglial Response: From Cell Models to Postmortem Tissue |
| `110B-H09` | 110B | `110BvI` | `NO_SUBTELOMERIC_EXCESS_OR_DEPLETED` | **C** | `PASS` | 55.8 | Alzheimer's Epigenetic Remodelling and Subtelomeric Vulnerability |
| `110B-H10` | 110B | `110BvJ` | `INDEPENDENTLY_REPLICATED_MUSCLE_REVERSAL` | **X** | `PASS` | 71.6 | Exercise-Responsive Molecular Maintenance and Cross-Tissue Ageing |
| `110B-H11` | 110B | `110BvK` | `MULTI_COHORT_COORDINATION_ASSESSED` | **C** | `PASS` | 55.8 | Molecular Complex Coordination Collapse Across Human Ageing |
| `110B-H12` | 110B | `110BvL` | `FLAGSHIP_EXTERNAL_BENCHMARK_VERIFIED` | **C** | `PASS` | 55.8 | Integrated Molecular Resilience Atlas and Externally Validated Age-Prediction Be |
| `110D-H01` | 110D | `110DvA` | `C_STAGE1_BASELINE_ONLY` | **C** | `PASS` | 55.8 | Cell-Type-Specific ALS-FTLD Motor Cortex Molecular Resilience Atlas |
| `110D-H02` | 110D | `110DvB` | `B_TRANSCRIPTIONAL_IMBALANCE_SUPPORTED_STAGE1` | **A** | `PASS` | 78.4 | C9orf72 Neuron-Glia Divergence and Stress-Reserve Imbalance |
| `110D-H03` | 110D | `110DvC` | `A-` | **C** | `PASS` | 55.8 | Multi-Region STMN2, TDP-43, Mitochondrial and Proteostasis Vulnerability Atlas |
| `110D-H04` | 110D | `110DvD` | `B_LOCUS_SPECIFIC_NULL_AND_DISTINCT_SIGNALS` | **D** | `PASS` | 76.5 | ALS-Depression Shared Genetic Architecture and Locus-Level Colocalization |
| `110D-H05` | 110D | `110DvE` | `B_TARGETED_GENETIC_TRIANGULATION` | **C** | `PASS` | 55.8 | Genetic Evidence for Bioenergetic, Autophagy and Vesicle-Trafficking Drivers |
| `110D-H06` | 110D | `110DvF` | `A` | **C** | `PASS` | 55.8 | TDP-43 Loss, RNA Processing, Retrotransposon-Associated and Innate Immune Signat |
| `110D-H07` | 110D | `110DvG` | `A-` | **C** | `PASS` | 55.8 | Cross-Platform Blood Transcriptomics and Peripheral Epigenetic Triad Validation |
| `110D-H08` | 110D | `110DvH` | `B_EXPLORATORY_DISEASE_MUSCLE` | **C** | `PASS` | 55.8 | ALS Skeletal Muscle, Nuclear-Pore, Calcium Handling and Neuromuscular Resilience |
| `110D-H09` | 110D | `110DvI` | `B_CONSERVATION_BASELINE` | **C** | `PASS` | 55.8 | Mammalian Conservation and Lifespan Scaling of MND-Associated Genes |
| `110D-H10` | 110D | `110DvJ` | `C_MOLECULAR_PERTURBATION_ONLY` | **C** | `PASS` | 55.8 | Human NMN and Semaglutide Perturbation Signatures versus ALS Molecular Dysregula |
| `110D-H11` | 110D | `110DvK` | `B_TRANSLATIONAL_EVIDENCE_LANDSCAPE` | **C** | `PASS` | 55.8 | ALS Target Tractability, Pharmacovigilance and Clinical-Trial Evidence Atlas |
| `110D-H12` | 110D | `110DvL` | `A_INTEGRATED_ADJUDICATION` | **C** | `PASS` | 55.8 | Integrated Molecular Resilience Atlas, Claim Closure and Evidence Adjudication |
| `111A-H01` | 111A | `111AvA` | `SUPPORTED_QUALIFIED` | **A** | `PASS` | 78.4 | Developmental, Regional and Sex-Dependent Estrogen Receptor Atlas |
| `111A-H02` | 111A | `111AvB` | `REFUTED_OR_QUALIFIED_TIME_DEPENDENT` | **D** | `PASS` | 76.5 | Time-Dependent Estradiol Transcriptional Response and Equivalence in Human Cereb |
| `111A-H03` | 111A | `111AvC` | `CHALLENGED_CONFOUNDING_SUSCEPTIBLE` | **C** | `COMPOSITION_CONFOUNDED` | 51.8 | X-Chromosome Inactivation Erosion and Female hiPSC Confounding Atlas |
| `111A-H04` | 111A | `111AvD` | `CONTEXT_DEPENDENT_HETEROGENEOUS` | **B** | `PASS` | 67.9 | Cross-Model Schizophrenia Neurodevelopmental Signature Replication |
| `111A-H05` | 111A | `111AvE` | `SUPPORTED_TRANSCRIPTIONAL_COORDINATION` | **A** | `PASS` | 78.4 | Glycolysis-OXPHOS-ER Calcium Coordination and Cellular Maintenance |
| `111A-H06` | 111A | `111AvF` | `SUPPORTED_STRONG_CELL_TYPE_ANCHOR` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Spatial Cortical-Layer and Cell-Composition Dissection of Schizophrenia |
| `111A-H07` | 111A | `111AvG` | `EXPLORATORY_PARTIAL_DTU` | **C** | `PASS` | 55.8 | Synaptic and Calcium-Pump Isoform Usage in Schizophrenia |
| `111A-H08` | 111A | `111AvH` | `SELECTIVE_SUBSET_ONLY` | **C** | `PASS` | 55.8 | Brain Cell-Type eQTL/sQTL Colocalization and Genetic Evidence for Schizophrenia |
| `111A-H09` | 111A | `111AvI` | `MODERATE_OR_LIMITED_CROSS_TISSUE_TRANSPORT` | **C** | `PASS` | 55.8 | Drug-Naive First-Episode Schizophrenia Blood Validation and Epigenetic Generaliz |
| `111A-H10` | 111A | `111AvJ` | `SUPPORTED_TARGET_PHARMACOLOGY_AND_TRIALS` | **A** | `PASS` | 78.4 | Estrogenic and Bioenergetic Pharmacology, Clinical Trials and Pharmacovigilance |
| `111A-H11` | 111A | `111AvK` | `SUPPORTED_TRANSCRIPTIONAL_COORDINATION` | **A** | `PASS` | 78.4 | Cross-Modal Sex-Bioenergetics-Calcium Evidence Atlas |
| `111A-H12` | 111A | `111AvL` | `SUPPORTED_QUALIFIED` | **A** | `PASS` | 78.4 | Master Adjudication, Claim Closure, Dependency Graph and SHA-256 Certification |
| `111B-H01` | 111B | `111BvA, 111BvC, 111BvE` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-19: Sigma-1 and ER-calcium transcripts show coordinated variation |
| `111B-H02` | 111B | `111BvB` | `METADATA_OR_COVERAGE_ONLY` | **C** | `PASS` | 55.8 | SCZ-20: Glutamatergic receptor loci share cell-type-specific genetic signals |
| `111B-H03` | 111B | `111BvE` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-21: GABAergic and ER-calcium transcriptional coordination differs in SCZ mod |
| `111B-H04` | 111B | `111BvA` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-22: Estrogen-associated transcription differs by age and sex |
| `111B-H05` | 111B | `111BvD` | `METADATA_OR_COVERAGE_ONLY` | **C** | `PASS` | 55.8 | SCZ-23: Selected perturbation signatures oppose SCZ-associated transcription |
| `111B-H06` | 111B | `111BvC` | `METADATA_OR_COVERAGE_ONLY` | **C** | `PASS` | 55.8 | SCZ-24: Glial and neuronal maintenance signatures have different spatial distrib |
| `111B-H07` | 111B | `111BvI` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-25: Mitochondrial maintenance differences persist after OXPHOS adjustment |
| `111B-H08` | 111B | `111BvI` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-26: NAD+ transcriptional balance differs across SCZ-associated contexts |
| `111B-H09` | 111B | `111BvI` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-27: Polyamine and hypusination signatures covary with synaptic maintenance |
| `111B-H10` | 111B | `111BvJ` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-28: CCT/TRiC coordination differs independently of mean expression |
| `111B-H11` | 111B | `111BvJ` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-29: DNA-maintenance and subtelomeric signals show reproducible enrichment |
| `111B-H12` | 111B | `111BvK` | `ADJUDICATED_EMPIRICAL` | **C** | `PASS` | 55.8 | SCZ-30: Molecular modules add out-of-sample information beyond covariates |
| `111C-H01` | 111C | `111CvA` | `SUPPORTED_REPLICATED` | **A** | `PASS` | 78.4 | SCZ transcriptional effects resemble healthy cortical ageing |
| `111C-H02` | 111C | `111CvA` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Ageing convergence differs between neurons and glia/bulk |
| `111C-H03` | 111C | `111CvA` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | SCZ-associated molecular changes interact with chronological age |
| `111C-H04` | 111C | `111CvB` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Astrocytic glutamate-clearance transcription (M25) is altered |
| `111C-H05` | 111C | `111CvB` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Astrocyte-neuron glutamine-associated coordination is disrupted |
| `111C-H06` | 111C | `111CvC` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | PV neurons show distinct energy-maintenance vulnerability |
| `111C-H07` | 111C | `111CvC` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Chloride-transporter expression balance differs in SCZ |
| `111C-H08` | 111C | `111CvC` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | LTP-associated transcription differs by cortical layer |
| `111C-H09` | 111C | `111CvD` | `SUPPORTED_REPLICATED` | **A** | `PASS` | 78.4 | GPER1 predominance is developmentally and cell-type restricted |
| `111C-H10` | 111C | `111CvD` | `UNDERPOWERED` | **U** | `PASS` | 48.6 | Estradiol response differs across eligible organoid cell types |
| `111C-H11` | 111C | `111CvD` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | ER calcium and synaptic transcriptional coordination is altered |
| `111C-H12` | 111C | `111CvE` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | MitoRNA maintenance differs independently of OXPHOS |
| `111C-H13` | 111C | `111CvE` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Respiratory-chain coordination differs between diagnostic groups |
| `111C-H14` | 111C | `111CvF` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | NAD-associated transcription exhibits a compensatory imbalance |
| `111C-H15` | 111C | `111CvF` | `SUPPORTED_REPLICATED` | **A** | `PASS` | 78.4 | NAD-associated changes correlate with redox maintenance |
| `111C-H16` | 111C | `111CvG` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | Polyamine-associated transcription differs in SCZ neurons |
| `111C-H17` | 111C | `111CvG` | `SUPPORTED_REPLICATED` | **A** | `PASS` | 78.4 | Hypusination-associated transcription tracks synaptic translation |
| `111C-H18` | 111C | `111CvH` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | CCT/TRiC coordination is reduced in SCZ |
| `111C-H19` | 111C | `111CvH` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Proteostasis coordination changes without a comparable mean shift |
| `111C-H20` | 111C | `111CvI` | `MEASUREMENT_UNAVAILABLE` | **C** | `PASS` | 55.8 | Spatial neuron-glia metabolic associations differ in SCZ |
| `111C-H21` | 111C | `111CvJ` | `SUPPORTED_REPLICATED` | **A** | `PASS` | 78.4 | ABCA8 localization persists without marker self-inclusion |
| `111C-H22` | 111C | `111CvJ` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Oligodendrocyte maturation-associated signatures differ in SCZ |
| `111C-H23` | 111C | `111CvK` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | SCZ-associated CpGs are enriched for developmental/ageing remodeling |
| `111C-H24` | 111C | `111CvK` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | SCZ-associated methylation variability is distinguishable from mean effects |
| `111C-H25` | 111C | `111CvL` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | DNA-repair transcription overlaps with normal cortical ageing |
| `111C-H26` | 111C | `111CvL` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | SCZ-associated expression changes are subtelomerically enriched |
| `111C-H27` | 111C | `111CvM` | `NOT_ESTIMABLE` | **C** | `PASS` | 55.8 | Selected molecular maintenance loci share genetic and regulatory signals |
| `111C-H28` | 111C | `111CvN` | `SUPPORTED_REPLICATED` | **A** | `PASS` | 78.4 | Specific molecular maintenance signatures distinguish SCZ from BD and MDD |
| `111C-H29` | 111C | `111CvO` | `SUPPORTED_SINGLE_COHORT` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Frozen CNS modules retain peripheral associations after composition adjustment |
| `111C-H30` | 111C | `111CvP` | `SUPPORTED_REPLICATED` | **A** | `PASS` | 78.4 | Integrated maintenance modules improve external prediction over baseline |
| `111D-H01` | 111D | `111DvA` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | SCZ resembles normal ageing within specific cell types |
| `111D-H02` | 111D | `111DvA` | `SUPPORTED_INDEPENDENT_REPLICATION` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Bulk convergence persists after composition adjustment |
| `111D-H03` | 111D | `111DvB` | `PLATFORM_SENSITIVE` | **C** | `PASS` | 55.8 | Ageing convergence varies systematically across platforms |
| `111D-H04` | 111D | `111DvB` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Common-gene restriction reduces direction discordance |
| `111D-H05` | 111D | `111DvC` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | PV energy deficits exceed excitatory-neuron deficits |
| `111D-H06` | 111D | `111DvC` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Respiratory complexes show heterogeneous effects |
| `111D-H07` | 111D | `111DvD` | `UNDERPOWERED` | **U** | `PASS` | 48.6 | Astrocyte clearance differs within discordant twins |
| `111D-H08` | 111D | `111DvD` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Unaffected co-twins exhibit familial-risk-associated signatures |
| `111D-H09` | 111D | `111DvE` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | Glutamate uptake and synthesis exhibit opposing changes |
| `111D-H10` | 111D | `111DvE` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Glutamine transport differs independently of OXPHOS |
| `111D-H11` | 111D | `111DvF` | `MEASUREMENT_UNAVAILABLE` | **C** | `PASS` | 55.8 | Neuron-glia spatial associations differ in SCZ |
| `111D-H12` | 111D | `111DvF` | `MEASUREMENT_UNAVAILABLE` | **C** | `PASS` | 55.8 | Differences remain after cortical-layer adjustment |
| `111D-H13` | 111D | `111DvG` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | GPER1 developmental changes survive donor correction |
| `111D-H14` | 111D | `111DvG` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Receptor trajectories differ among cellular lineages |
| `111D-H15` | 111D | `111DvH` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Estradiol transcriptional effects vary with time |
| `111D-H16` | 111D | `111DvH` | `UNDERPOWERED` | **U** | `PASS` | 48.6 | Selected effects meet prespecified equivalence criteria |
| `111D-H17` | 111D | `111DvI` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | ER-mitochondrial contact transcription differs in SCZ |
| `111D-H18` | 111D | `111DvI` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Mitochondrial RNA subsystems differ after OXPHOS adjustment |
| `111D-H19` | 111D | `111DvJ` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | NAD-redox coupling differs between brain and blood |
| `111D-H20` | 111D | `111DvJ` | `COMPOSITION_SENSITIVE` | **C** | `COMPOSITION_CONFOUNDED` | 51.8 | Coupling differences persist after composition adjustment |
| `111D-H21` | 111D | `111DvK` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Hypusination tracks synaptic translation independently of general translation |
| `111D-H22` | 111D | `111DvK` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | SCZ modifies that relationship |
| `111D-H23` | 111D | `111DvL` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Proteostasis pathways show opposing transcriptional changes |
| `111D-H24` | 111D | `111DvL` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Covariance differences persist without corresponding mean changes |
| `111D-H25` | 111D | `111DvM` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | ABCA8 has within-oligodendrocyte disease associations |
| `111D-H26` | 111D | `111DvM` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Lipid maintenance alterations are separable from myelin abundance |
| `111D-H27` | 111D | `111DvN` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | CD40-associated transcription differs in specific lineages |
| `111D-H28` | 111D | `111DvN` | `NOT_SUPPORTED` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Neurovascular associations persist after composition adjustment |
| `111D-H29` | 111D | `111DvO` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Methylation instability exceeds the empirical null |
| `111D-H30` | 111D | `111DvO` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Age-associated methylation overlap replicates independently |
| `111D-H31` | 111D | `111DvP` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Subtelomeric depletion replicates across brain cohorts |
| `111D-H32` | 111D | `111DvP` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Effects persist after chromosome-arm and expression matching |
| `111D-H33` | 111D | `111DvQ` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Selected loci share SCZ GWAS and brain eQTL signals |
| `111D-H34` | 111D | `111DvQ` | `MEASUREMENT_UNAVAILABLE` | **C** | `PASS` | 55.8 | Shared signals differ across cell types |
| `111D-H35` | 111D | `111DvR` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Functional regulatory associations concentrate in resilience modules |
| `111D-H36` | 111D | `111DvR` | `MEASUREMENT_UNAVAILABLE` | **C** | `PASS` | 55.8 | Existing functional target assignments improve upon nearest-gene mapping |
| `111D-H37` | 111D | `111DvS` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | TWAS-associated genes are enriched in maintenance pathways |
| `111D-H38` | 111D | `111DvS` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Enrichment survives dominant-locus removal |
| `111D-H39` | 111D | `111DvT` | `NOT_SUPPORTED` | **A** | `PASS` | 78.4 | Identical SCZ-specific signatures replicate across cohorts |
| `111D-H40` | 111D | `111DvT` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | SCZ and BD share a broader maintenance pattern |
| `111D-H41` | 111D | `111DvU` | `DIRECTIONALLY_DISCORDANT` | **X** | `PASS` | 71.6 | Peripheral M21 association replicates independently |
| `111D-H42` | 111D | `111DvU` | `SUPPORTED_SINGLE_COHORT` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Peripheral effects persist after composition adjustment |
| `111D-H43` | 111D | `111DvV` | `MEDICATION_SENSITIVE` | **C** | `PASS` | 55.8 | Medication-associated expression explains part of the postmortem signature |
| `111D-H44` | 111D | `111DvV` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Selected transcriptional associations survive stress-signature adjustment |
| `111D-H45` | 111D | `111DvW` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | MR18 improves external prediction beyond covariates |
| `111D-H46` | 111D | `111DvW` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | MR18 exceeds matched random-module performance |
| `111D-H47` | 111D | `111DvX` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Multiple molecular domains converge on common transcriptional axes |
| `111D-H48` | 111D | `111DvX` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Convergence persists after shared-cohort and shared-gene correction |
| `105B-H01` | 105B | `105BvA` | `COMPOSITION_SENSITIVE` | **C** | `COMPOSITION_CONFOUNDED` | 51.8 | AD-associated and psychiatric-associated gene sets exhibit divergent spatial enr |
| `105B-H02` | 105B | `105BvA` | `COMPOSITION_SENSITIVE` | **C** | `COMPOSITION_CONFOUNDED` | 51.8 | AD vs psychiatric spatial enrichment divergence persists after accounting for ce |
| `105B-H03` | 105B | `105BvB` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Spatial coupling of glutamatergic and resilience modules decays monotonically ac |
| `105B-H04` | 105B | `105BvB` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Within-donor neighborhood retention exceeds layer-preserving and tissue-mask-pre |
| `105B-H05` | 105B | `105BvC` | `SEX_INTERACTION_UNCERTAIN` | **C** | `PASS` | 55.8 | Donor-collapsed SLC7A11 x Astro_Glutamate_Cycle coupling is reduced in SCZ dlPFC |
| `105B-H06` | 105B | `105BvC` | `SEX_INTERACTION_UNCERTAIN` | **C** | `PASS` | 55.8 | Diagnosis-by-sex interaction modulates SLC7A11-glutamate uncoupling while explic |
| `105B-H07` | 105B | `105BvD` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | SCZ alters spatial coordination between astrocytic glutamate clearance (SLC1A2/G |
| `105B-H08` | 105B | `105BvD` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | SLC7A11 uncoupling persists after driver-gene removal from overlapping astrocyte |
| `105B-H09` | 105B | `105BvE` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | ER calcium handling (ATP2A2/ITPR1/ORAI1/MFN2) is dysregulated in SCZ cortex and  |
| `105B-H10` | 105B | `105BvE` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | 108BvG OXPHOS-adjustment test: mitochondrial RNA maintenance association shifts  |
| `105B-H11` | 105B | `105BvF` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | NAD salvage/consumption transcriptional ratio (NAMPT/NMNAT2 vs CD38/PARP1/SARM1) |
| `105B-H12` | 105B | `105BvF` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | NAD-redox transcriptional balance remains associated with glutathione/mitochondr |
| `105B-H13` | 105B | `105BvG` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | HOMER1 exhibits allele-aligned cross-disorder genetic divergence between SCZ and |
| `105B-H14` | 105B | `105BvG` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Cross-disorder genetic correlation separates psychiatric (SCZ/BD/MDD) from neuro |
| `105B-H15` | 105B | `105BvH` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | Brain cell-type cis-eQTL colocalization (enter_coloc ABF/SuSiE) identifies share |
| `105B-H16` | 105B | `105BvH` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | Brain mQTL vs eQTL colocalization concordance distinguishes regulatory classes a |
| `105B-H17` | 105B | `105BvI` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | eQTL Catalogue R8 splicing/isoform QTL inventory covers prioritized 105B genes ( |
| `105B-H18` | 105B | `105BvI` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Transcript-specific splicing regulatory specificity diverges from gene-level eQT |
| `105B-H19` | 105B | `105BvJ` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | SEA-AD public multi-region inventory establishes exact RNA, ATAC, spatial, and p |
| `105B-H20` | 105B | `105BvJ` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Continuous pseudoprogression and Braak/CERAD pathology correlate with cognitive  |
| `105B-H21` | 105B | `105BvK` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Quantitative IBA1, amyloid (6e10), and tau (AT8) neuropathology correlate with m |
| `105B-H22` | 105B | `105BvK` | `NOT_SUPPORTED` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Re-audit of legacy 56.7% IBA1 mediation shows cross-sectional statistical decomp |
| `105B-H23` | 105B | `105BvL` | `REGION_SENSITIVE` | **C** | `PASS` | 55.8 | Cortical L5 vs L4 transcriptional vulnerability couples with neurovascular unit  |
| `105B-H24` | 105B | `105BvL` | `MEASUREMENT_UNAVAILABLE` | **C** | `PASS` | 55.8 | Noncortical caudate (CaH) is explicitly excluded from cortical L5-L4 laminar con |
| `105B-H25` | 105B | `105BvM` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | LTP/synaptic (HOMER1/CAMK2A) and astrocyte-metabolism (SLC1A2/GLUL) modules unde |
| `105B-H26` | 105B | `105BvM` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Glial maturation (OLIG2/MOG) and neurovascular modules show distinct development |
| `105B-H27` | 105B | `105BvN` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | SCZ cortical DNA methylation (GSE61380/GSE280053/106AvA-C) exhibits mean-shift ( |
| `105B-H28` | 105B | `105BvN` | `SUPPORTED_INDEPENDENT_REPLICATION` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Candidate 105B loci show directional DNAm polarity across brain and blood cohort |
| `105B-H29` | 105B | `105BvO` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Epigenetic age acceleration (Horvath/Cortical clocks) and diagnosis-by-age inter |
| `105B-H30` | 105B | `105BvO` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Subtelomeric (0-1 Mb / 1-5 Mb) methylation enrichment is tested against chromoso |
| `105B-H31` | 105B | `105BvP` | `REGION_SENSITIVE` | **C** | `PASS` | 55.8 | Direct cross-diagnosis contrasts (SCZ vs BD, SCZ vs MDD, BD vs MDD) in GSE53987  |
| `105B-H32` | 105B | `105BvP` | `REGION_SENSITIVE` | **C** | `PASS` | 55.8 | Diagnosis-by-region interactions across PFC, HIP, and STR reveal region-specific |
| `105B-H33` | 105B | `105BvQ` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | ALS/FTD prefrontal expression (GSE314526) shares glutamatergic/mitochondrial/pro |
| `105B-H34` | 105B | `105BvQ` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | SLC7A11 and L5-IT vs L5-ET neuronal markers show disorder-dependent concordance  |
| `105B-H35` | 105B | `105BvR` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | E/I chloride homeostasis (SLC12A5/SLC12A2) and GABAergic markers show coordinate |
| `105B-H36` | 105B | `105BvR` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | CCT chaperonin subunit coordination (TCP1/CCT2-8) and polyamine-hypusination (OD |
| `105B-H37` | 105B | `105BvS` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Oligodendrocyte myelin and lipid transport modules (MBP/PLP1/ABCA8/CHPT1) distin |
| `105B-H38` | 105B | `105BvS` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | White-matter lipid resilience signal persists after ABCA8 driver-gene removal an |
| `105B-H39` | 105B | `105BvT` | `PLATFORM_SENSITIVE` | **C** | `PASS` | 55.8 | Measured LINCS/L1000 chemical signatures for prespecified compounds (Roflumilast |
| `105B-H40` | 105B | `105BvT` | `PLATFORM_SENSITIVE` | **C** | `PASS` | 55.8 | PDE4B vs PDE4D genetic/chemical signature comparison is strictly framed as a ret |
| `105B-H41` | 105B | `105BvU` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Live openFDA FAERS True-Primary-Suspect audit re-evaluates depression/suicidalit |
| `105B-H42` | 105B | `105BvU` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | ClinicalTrials.gov v2 registry audit catalogs active/completed psychiatric and n |
| `105B-H43` | 105B | `105BvV` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Leakage-free donor-grouped nested 5x5 CV and LORO-CV quantify generalization of  |
| `105B-H44` | 105B | `105BvV` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Resilience signature AUROC/R2 is benchmarked against 500 matched random-gene neg |
| `105B-H45` | 105B | `105BvW` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | All 24 mandatory forensic audits (105B-AUDIT-01 to 105B-AUDIT-24) are executed a |
| `105B-H46` | 105B | `105BvW` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Mechanistic ceilings and bot_MISS sentinels downgrade unsupported causal or clin |
| `105B-H47` | 105B | `105BvX` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Two-axis automated grading (S1-S4 x A+-M) synthesizes all 48 hypotheses and 96 m |
| `105B-H48` | 105B | `105BvX` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Cross-track integration distinguishes disorder-specific spatial/genetic signatur |
| `106B-H01` | 106B | `106BvA` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Longitudinal clozapine initiation in GSE237561 alters blood DNAm at SCZ DMP anch |
| `106B-H02` | 106B | `106BvA` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | A subset of SCZ blood DMPs remains directionally invariant after longitudinal cl |
| `106B-H03` | 106B | `106BvB` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | SCZ blood/brain cohorts show elevated methylation variance (VMPs) orthogonal to  |
| `106B-H04` | 106B | `106BvB` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Smoking-proxy and leukocyte adjustment attenuate hematopoietic VMPs (GFI1/AHRR)  |
| `106B-H05` | 106B | `106BvC` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | Epigenetic age acceleration differs between SCZ/clozapine-treated and control do |
| `106B-H06` | 106B | `106BvC` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | SCZ methylation abnormalities show non-random subtelomeric positional enrichment |
| `106B-H07` | 106B | `106BvD` | `DIRECTIONALLY_DISCORDANT` | **X** | `PASS` | 71.6 | Multi-region brain DNAm meta-analysis (dlPFC/PFC/STG/BA8) identifies directional |
| `106B-H08` | 106B | `106BvD` | `DIRECTIONALLY_DISCORDANT` | **X** | `PASS` | 71.6 | Regional heterogeneity (I2) and power/TOST equivalence distinguish shared cortic |
| `106B-H09` | 106B | `106BvE` | `COMPOSITION_SENSITIVE` | **C** | `COMPOSITION_CONFOUNDED` | 51.8 | Multi-compartment FANS reference (GSE234520) separates Oligodendrocyte from Astr |
| `106B-H10` | 106B | `106BvE` | `COMPOSITION_SENSITIVE` | **C** | `COMPOSITION_CONFOUNDED` | 51.8 | Cell-fraction collinearity and donor age confounding explain bulk glial proporti |
| `106B-H11` | 106B | `106BvF` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Purified neuronal/oligodendrocyte RNA-seq (GSE112523, GSE107638) shows direction |
| `106B-H12` | 106B | `106BvF` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Direct SCZ vs BD contrast in sorted NeuN+ neurons identifies diagnosis-selective |
| `106B-H13` | 106B | `106BvG` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Bidirectional MR and MVMR separate shared genetic liability from SCZ->ANX->MDD m |
| `106B-H14` | 106B | `106BvG` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | PGC3 EUR and EAS SCZ genetic effects show positive trans-ancestry directional co |
| `106B-H15` | 106B | `106BvH` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Cell-type brain eQTL/sQTL colocalization (eQTL Catalogue + Bryois) distinguishes |
| `106B-H16` | 106B | `106BvH` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | C10ORF26/WBP1L and NRXN2 exhibit high-posterior colocalization across brain regu |
| `106B-H17` | 106B | `106BvI` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | SCZ noncoding MPRA (GSE225815) and ATAC-seq (GSE225816) provide orthogonal funct |
| `106B-H18` | 106B | `106BvI` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Multi-rung evidence scoring (GWAS->ATAC->MPRA->QTL->Coloc) concentrates on synap |
| `106B-H19` | 106B | `106BvJ` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Donor-level spatial pseudobulk across GSE307403 and GSE333974 replicates Sup_GM  |
| `106B-H20` | 106B | `106BvJ` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Visium-Xenium donor metadata crosswalk confirms distinct spatial modalities with |
| `106B-H21` | 106B | `106BvK` | `UNDERPOWERED` | **U** | `PASS` | 48.6 | Astrocyte-neuron glutamatergic neighborhood coupling (SLC1A2/GLUL/GRIN/GRIA) dif |
| `106B-H22` | 106B | `106BvK` | `UNDERPOWERED` | **U** | `PASS` | 48.6 | Leave-one-driver-gene-out sensitivity verifies whether glutamatergic neighborhoo |
| `106B-H23` | 106B | `106BvL` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Cortical DMP/VMP genes align non-randomly with Sup_GM/WM spatial expression doma |
| `106B-H24` | 106B | `106BvL` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Promoter vs gene-body methylation shows distinct directional alignment with lami |
| `106B-H25` | 106B | `106BvM` | `UNDERPOWERED` | **U** | `PASS` | 48.6 | Discordant MZ twin SCZ astrocytes (GSE191248) exhibit glutamatergic/redox pertur |
| `106B-H26` | 106B | `106BvM` | `UNDERPOWERED` | **U** | `PASS` | 48.6 | Human iPSC neuron/interneuron cohorts (GSE182875, GSE125999) show partial pathwa |
| `106B-H27` | 106B | `106BvN` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | LINCS L1000 audit confirms Quad_Memantine_Metformin_Sulf_Riluz dual-hazard rever |
| `106B-H28` | 106B | `106BvN` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Leave-one-compound-out ablation verifies that Sulforaphane/Riluzole buffer Meman |
| `106B-H29` | 106B | `106BvO` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Element-wise True-PS openFDA FAERS disproportionality identifies distinct advers |
| `106B-H30` | 106B | `106BvO` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | ClinicalTrials.gov v2 landscape documents active clinical maturity gaps for Mema |
| `106B-H31` | 106B | `106BvP` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | Mitochondrial RNA/OXPHOS and NAD-salvage modules show coordinated transcriptiona |
| `106B-H32` | 106B | `106BvP` | `SUPPORTED_SINGLE_COHORT` | **A** | `PASS` | 78.4 | OXPHOS-adjusted mitochondrial maintenance separates intrinsic mtRNA/NAD balance  |
| `106B-H33` | 106B | `106BvQ` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | Polyamine and hypusination (ODC1/SRM/EIF5A/DHPS) and CCT chaperonin modules show |
| `106B-H34` | 106B | `106BvQ` | `NOMINAL_ONLY` | **C** | `PASS` | 55.8 | Leave-one-subunit-out sensitivity confirms proteostasis coordination signals are |
| `106B-H35` | 106B | `106BvR` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Oligodendrocyte myelin and lipid transport modules (MBP/PLP1/MAG/ABCA8) are alte |
| `106B-H36` | 106B | `106BvR` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | ABCA8 driver-removal and oligodendrocyte abundance adjustment separate cell-intr |
| `106B-H37` | 106B | `106BvS` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Immune checkpoint and neurovascular modules (CD40/TREM2/CLDN5/C1QA) persist or a |
| `106B-H38` | 106B | `106BvS` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | Vascular and microglial resilience axes show distinct regional patterns across P |
| `106B-H39` | 106B | `106BvT` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Direct pairwise contrasts (SCZ vs BD, SCZ vs MDD) in GSE53987 separate SCZ-selec |
| `106B-H40` | 106B | `106BvT` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Repeated-region donor-blocked modeling prevents pseudoreplication across PFC, Hi |
| `106B-H41` | 106B | `106BvU` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `PASS` | 67.9 | First-episode psychosis (GSE152026/152027) and chronic SCZ blood cohorts share a |
| `106B-H42` | 106B | `106BvU` | `SUPPORTED_CONTEXT_DEPENDENT` | **B** | `COMPOSITION_CONFOUNDED` | 63.9 | Smoking and leukocyte composition account for a measurable fraction of chronic-o |
| `106B-H43` | 106B | `106BvV` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Leakage-free nested 5x5 and LOCO-CV classifiers outperform 500 matched random-pa |
| `106B-H44` | 106B | `106BvV` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Cross-cohort external validation quantifies realistic performance degradation re |
| `106B-H45` | 106B | `106BvW` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | All 24 mandatory forensic audits (106B-AUDIT-01 to 24) execute with zero silent  |
| `106B-H46` | 106B | `106BvW` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Mechanistic Ceiling Register explicitly bounds every observational, proxy, and u |
| `106B-H47` | 106B | `106BvX` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Integrated 96-module / 24-axis SCZ Molecular Resilience Atlas synthesizes multi- |
| `106B-H48` | 106B | `106BvX` | `SUPPORTED_INDEPENDENT_REPLICATION` | **A** | `PASS` | 78.4 | Two-Axis Automated Grader (S1-S4 x A+-M) and dual-mode pytest verify 100% determ |

## 6. Legacy & Cross-Suite Drift Audit (`DRIFT-01`–`DRIFT-109`)

| Issue ID | Category | Affected Entity | Severity | Resolution |
| :--- | :--- | :--- | :---: | :--- |
| `DRIFT-01` | `CROSS_VERSION_PRIOR_MISQUOTE` | A16_OXPHOS_Mitochondrial_Muscle_Resilience | **HIGH** | All grade deltas are computed programmatically against serialized CSV ledgers, never hand-typed. |
| `DRIFT-02` | `CROSS_VERSION_PRIOR_MISQUOTE` | A08_Nuclear_Lamina_NPC_Ageing_Remodeling | **HIGH** | All grade deltas are computed programmatically against serialized CSV ledgers, never hand-typed. |
| `DRIFT-03` | `CROSS_VERSION_PRIOR_MISQUOTE` | TPE_OLD_Subtelomeric_1_5Mb_Senescence_Program | **HIGH** | All grade deltas are computed programmatically against serialized CSV ledgers, never hand-typed. |
| `DRIFT-04` | `UNGRADED_ATLAS_ROWS` | CCDC71L, GLP1R, SenMayo_125, L1HS_TE | **HIGH** | Atlas v9 adjudicator deterministically grades all 29/29 entities with zero NaN tiers. |
| `DRIFT-05` | `SUBSTRING_SCORING_BUG` | NDUFS1, SRL | **HIGH** | Numeric threshold (best_cis_mr_fdr < 0.05) decoupled from orthogonal LD_BYSTANDER_H3 flag and -12.0 penalty. |
| `DRIFT-06` | `STUDY_FINDING_CONFLATION` | 108EvM (TPE-OLD Hi-C + Block-Permutation Falsification) | **MEDIUM** | Two-axis decoupling separates Study Rigor Tier (S1-S5) from Finding Evidence Tier (A++-M). |
| `DRIFT-07` | `HARDCODED_GRADE_OVERRIDE` | A09 (NAD+ Salvage/Consumption) | **MEDIUM** | Zero hardcoded module-ID promotions; NAMPT/A09 retains typed M when metabolomics are unassayed. |
| `DRIFT-08` | `STATUS_VOCABULARY_PROLIFERATION` | Suites 083E-109B (10 distinct status strings in 083H alone) | **MEDIUM** | All 371 studies normalized into strict 3-value ExecutionStatus enum while preserving raw_status_original. |
| `DRIFT-09` | `LIVE_STATUS_WITH_BOT_MISS_WITNESS` | 083FvA, 083FvD, 083FvF, 083FvH, 083FvM, 083FvN | **MEDIUM** | classify_execution_status() enforces bot_miss_count > 0 -> PARTIAL_BOT_MISS across all 17 suites. |
| `DRIFT-10` | `STUDY_VS_HYPOTHESIS_GRANULARITY` | 109B-H03, 109B-H14, 109B-H16, 109B-H17 | **MEDIUM** | Added dedicated conjecture_hypothesis_grades_37 ledger grading all 083H (H01-H17) & 109B (H01-H20) sub-claims individually. |
| `DRIFT-11` | `SINGLE_ARM_COLLINEARITY_GUARD` | 109CvP (GSE53840 n1=111 HIV+, n0=0 HIV-) & 109CvM_sc_compartment_shifts.csv | **HIGH** | Grader enforces SINGLE_ARM_COLLINEARITY_GUARDED flag and verifies n0=0 contrasts are never promoted as two-arm HIV findings. |
| `DRIFT-12` | `BOT_MISS_STATUS_AND_CONTRAST_GUARD` | 109DvF (Gygi CCLE MS_DETECTION_LIMIT_NOT_QUANTIFIED) & 109DvC (TCGA-KICH n_genomic=1) | **LOW** | Grader enforces PARTIAL_BOT_MISS execution status whenever bot_miss_count > 0 and preserves zero_imputed=False. |
| `DRIFT-13` | `SHARED_FIXTURE_AND_PATH_PORTABILITY_AUDIT` | ENTERGENO3 (61 -entergeno studies & suite_entergeno3/runner.py) | **LOW** | Grader verifies 61 distinct ENTERGENO3 study outputs, strict RFC 8259 compliance, and 129-file SHA-256 manifest integrity. |
| `DRIFT-14` | `ANNOTATION_CONTRADICTION_AND_SUBSTRING_FP` | 110AvA (GTEx v10 PAR1 ENSG00000289007.1) & 110AvK.2 (Amphimedon HIS1/HIS4) | **MEDIUM** | Grader records PAR1_GTEX_V10_AUDITED_DRIFT14 and SUBSTRING_FP_AUDITED_DRIFT14 flags and prevents false-positive keyword matches from inflating Tier. |
| `DRIFT-15` | `CROSS_SUITE_AUDIT_AND_PORTABILITY_HARDENING` | Suite 110C (110Cv0-110CvL, fetch_data.py, 110CvB/D/I/J) | **LOW** | Grader verifies 13 Suite 110C-R2 studies, 27 zero_imputed=False bot_MISS witnesses, and 73-file dual-schema SHA-256 manifest. |
| `DRIFT-16` | `PORTABILITY_ANNOTATION_AND_PERMUTATION_HARDENING` | Suite 110B (110Bv0-110BvL, 110BvA crosswalk, 110BvK Spliceosome/ATP_Synthase) | **MODERATE** | Grader verifies 13 Suite 110B-R1 studies, 16 imputed_as_zero=False bot_MISS witnesses, forensic_audit_v22 on 110BvA/110BvK, and 53-file dual-schema SHA-256 manifest. |
| `DRIFT-17` | `PORTABILITY_AND_STRICT_JSON_HARDENING` | Suite 110D (110Dv0-110DvL, fetch_data.py, governance.py, stats_engine.py, study_110dv_trans.py) | **LOW** | Grader verifies 13 Suite 110D-R2 ALS/FTD/MND studies, 14 Study-075 claim closures, 25 bot_MISS witnesses, and 66-file dual-schema SHA-256 manifest. |
| `DRIFT-18` | `PORTABILITY_AND_STRICT_JSON_HARDENING` | Suite 111A (111Av0-111AvL, core_111a.py, fetch_data.py, Programme_111A_13Studies.ipynb) | **LOW** | Grader verifies 13 Suite 111A-R2 schizophrenia studies, 18 SCZ claim closures, 40 bot_MISS witnesses, and 77-file dual-schema SHA-256 manifest. |
| `DRIFT-19` | `STAGED_PREFLIGHT_INTEGRITY_AND_PORTABILITY` | Suite 111B (111BvA-111BvL, SCZ-19..SCZ-30, Programme_111B_12Studies.ipynb) | **INFO** | Grader faithfully grades 111BvA-111BvK as S5_STAGED_ONLY / Tier M (E0 pending public hydration) and 111BvL as preflight adjudication, preventing any evidence inflation. |
| `DRIFT-20` | `CROSS_SUITE_AUDIT_AND_PORTABILITY_HARDENING` | Suite 111C (111Cv0-111CvP, core_111c.py, fetch_data.py, Programme_111C_17Studies.ipynb) | **LOW** | Grader verifies 17 Suite 111C-R1 studies (111Cv0-111CvP), 30 claims (111C-H01..111C-H30), 48 frozen modules, 32 300-DPI figures, and 54-file dual-schema SHA-256 manifest. |
| `DRIFT-21` | `EMPIRICAL_HYDRATION_UPGRADE_AND_SCHEMA_SYNC` | Suite 111B v2.2.0 (111BvA-111BvL, SCZ-19..SCZ-30, Programme_111B_12Studies.ipynb) | **MODERATE** | Grader v2.11.0 dynamically grades Suite 111B v2.2.0 across E2 empirical (111BvA,E,H,I,J,K,L), E1 metadata/coverage audits (111BvB,C,D,F), and honest E0 Tier M pending hydration (111BvG) with zero evidence inflation. |
| `DRIFT-22` | `PORTABILITY_RFC8259_AND_SPATIAL_BOUNDARY_INTEGRITY` | Suite 111D (111DvA-111DvX, 111D-H01..111D-H48, Programme_111D_24Studies.ipynb) | **MODERATE** | Grader v2.12.0 ingests all 24 Suite 111D studies and 48 claims (111D-H01..111D-H48), grading 111DvF honestly as Tier M without evidence inflation. |
| `DRIFT-23` | `PORTABILITY_RFC8259_AND_DUAL_MODE_TEST_HARDENING` | Suite 106A vNext (106AvA v8.0 - 106AvF v5.0, Programme_106A_6Studies.ipynb, test_suite_106a.py) | **MODERATE** | Grader v2.13.0 ingests all 6 ENTER-EXECUTION-WITNESS/1.0 verified Suite 106A vNext arms with full two-axis scoring and typed bot_MISS tracking. |
| `DRIFT-24` | `PORTABILITY_RFC8259_AND_DUAL_MODE_TEST_HARDENING` | Suite 105A vNext (105AvA v7.0 - 105AvE v7.0, Programme_105A_5Studies.ipynb, test_suite_105a.py) | **MODERATE** | Grader v2.14.0 ingests all 5 ENTER-EXECUTION-WITNESS/1.0 verified Suite 105A vNext arms with full two-axis scoring and typed bot_MISS tracking. |
| `DRIFT-25` | `PORTABILITY_RFC8259_AND_DUAL_MODE_TEST_HARDENING` | Suite 105B (105Bv0 + 105BvA-105BvX, 105B-H01..105B-H48, Programme_105B_25Studies.ipynb, test_suite_105b.py) | **MODERATE** | Grader v2.15.0 ingests all 25 Suite 105B studies (105Bv0 + 105BvA-105BvX) and all 48 prespecified hypotheses (105B-H01..105B-H48) with two-axis scoring and explicit 9-sentinel bot_MISS boundary tracking. |
| `DRIFT-26` | `PORTABILITY_IMPORT_GUARD_AND_DUAL_MODE_TEST_HARDENING` | Suite 106B (106Bv0 + 106BvA-106BvX, 106B-H01..106B-H48, Programme_106B_25Studies.ipynb, test_suite_106b.py) | **MODERATE** | Grader v2.16.0 ingests all 25 Suite 106B studies (106Bv0 + 106BvA-106BvX) and all 48 prespecified hypotheses (106B-H01..106B-H48) with two-axis scoring and explicit 10-sentinel bot_MISS boundary tracking. |
| `DRIFT-27` | `PORTABILITY_STRICT_JSON_AND_MANIFEST_HARDENING` | Suite 086S (086S v4.0, 086SvB v6.0, 086SvC v7.0, 086SvD v4.0, 086SvE v8.0, Programme_086S_5Studies.ipynb, test_suite_086s.py) | **MODERATE** | Grader v2.17.0 extracts and scores all 5 Suite 086S vNext arms (086S v4.0 - 086SvE v8.0) across 652 total studies (33 suites) with two-axis scoring, strict RFC-8259 JSON enforcement, and dual-schema SHA-256 manifest verification (32 files, 6 figures). |
| `DRIFT-28` | `STAGED_PREFLIGHT_HONESTY_PORTABILITY_AND_MANIFEST_HARDENING` | Suite 103B (103BvA, 103BvD-103BvI, Programme_103B_7Studies.ipynb, test_suite_103b.py) | **MODERATE** | Grader v2.18.0 extracts all 7 Suite 103B studies across 659 total studies (34 suites) and grades all 7 honestly as STAGED_COLAB / S5_STAGED_ONLY / Finding Tier M (zero grade inflation) until empirical Colab CSV/TXT tables are serialized into results/103B/. |
| `DRIFT-29` | `PORTABILITY_STRICT_JSON_IMPORT_GUARD_AND_MANIFEST_HARDENING` | Suite 103E (103EvA v9.0 - 103EvG v4.0, Programme_103E_7Studies.ipynb, test_suite_103e.py) | **MODERATE** | Grader v2.19.0 ingests all 7 live-rerun Suite 103E vNext arms (103EvA v9.0 - 103EvG v4.0) across 666 total studies (35 suites) with ENTER-EXECUTION-WITNESS/1.0 verification, explicit typed bot_MISS boundary tracking (CRLF2 PAR1, GWAS Catalog audit, BrainSpan raw zip HTML error), and dual-schema 58-file SHA-256 manifest enforcement. |
| `DRIFT-30` | `PORTABILITY_BARE_ASSERT_STRICT_JSON_AND_MANIFEST_HARDENING` | Suite 082A (082AvB v10.0 - 082AvG v5.0, Programme_082A_6Studies.ipynb, test_suite_082a.py) | **MODERATE** | Grader v2.20.0 ingests all 6 live-rerun Suite 082A vNext arms (082AvB v10.0 - 082AvG v5.0) across 672 total studies (36 suites) with ENTER-EXECUTION-WITNESS/1.0 4/4-gate verification, live 8/8 OpenFDA FAERS True-PS audit integration, and dual-schema 34-file SHA-256 manifest enforcement. |
| `DRIFT-31` | `PORTABILITY_NOTEBOOK_AST_AND_MANIFEST_HARDENING` | Suite 074D (074DvB - 074DvF v5.0, Programme_074D_5Studies.ipynb, test_suite_074d.py) | **MODERATE** | Grader v2.21.0 ingests all 5 live-rerun Suite 074D v5.0 arms (074DvB - 074DvF) across 677 total studies (37 suites) with ENTER-SIS 4.4 governance verification, explicit Mechanistic Ceilings, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-32` | `PORTABILITY_ALLOW_NAN_AND_MANIFEST_HARDENING` | Suite 104A (104AvA v9.0 - 104AvE v6.0, Programme_104A_5Studies.ipynb, test_suite_104a.py) | **MODERATE** | Grader v2.22.0 ingests all 5 live-rerun Suite 104A vNext arms (104AvA v9.0 - 104AvE v6.0) across 682 total studies (38 suites) with ENTER-SIS 4.4 / ENTER-EXECUTION-WITNESS/1.0 verification and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-33` | `RFC8259_NAN_JSON_PORTABILITY_AND_NOTEBOOK_AST_HARDENING` | Suite 084C (084CvA - 084CvT v2.0.0, Programme_084C_20Studies.ipynb, test_suite_084c.py) | **HIGH** | Grader v2.23.0 ingests all 20 live Suite 084C v2.0.0 studies (084CvA - 084CvT) across 702 total studies (39 suites) with strict RFC-8259 JSON enforcement, 7 typed bot_MISS witnesses, and dual-schema SHA-256 manifest verification. |
| `DRIFT-34` | `PORTABILITY_PACKAGE_INTEGRATION_AND_MANIFEST_HARDENING` | Suite 087G (087Gv0 + 087GvA - 087GvL v2.0.0, Programme_087G_13Studies.ipynb, test_suite_087g.py) | **MODERATE** | Grader v2.24.0 ingests all 13 live Suite 087G v2.0.0 studies (087Gv0 + 087GvA - 087GvL) across 715 total studies (40 suites) with ENTER-SIS 4.4 governance, 24-hypothesis adjudication, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-35` | `PORTABILITY_PACKAGE_INTEGRATION_AND_MANIFEST_HARDENING` | Suite 094I (094Iv0 + 094IvA - 094IvL v2.0.0, Programme_094I_13Studies.ipynb, test_suite_094i.py) | **MODERATE** | Grader v2.25.0 ingests all 13 Suite 094I v2.0.0 studies (094Iv0 + 094IvA - 094IvL; 11 live S1_GOLD + 2 Stage-2 gated S5_STAGED_ONLY/M) across 728 total studies (41 suites) with ENTER-SIS 4.4 governance and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-36` | `PORTABILITY_PACKAGE_INTEGRATION_AND_MANIFEST_HARDENING` | Suite 107A (107AvA v8.0 - 107AvF v5.0, Programme_107A_6Studies.ipynb, test_suite_107a.py) | **MODERATE** | Grader v2.26.0 ingests all 6 live Suite 107A vNext arms (107AvA v8.0 - 107AvF v5.0) across 734 total studies (42 suites) with ENTER-SIS 4.4 governance and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-37` | `NOTEBOOK_AST_PORTABILITY_AND_MANIFEST_HARDENING` | Suite 104B (104Bv0 + 104BvA - 104BvX v2.0, Programme_104B_25Studies.ipynb, test_suite_104b.py) | **MODERATE** | Grader v2.27.0 ingests all 25 live Suite 104B v2.0 studies (104Bv0 + 104BvA - 104BvX) across 759 total studies (43 suites) with ENTER-SIS 4.4 governance, compartment quarantine, 26-target atlas, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-38` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 011C (011Cv0 + 011CvA - 011CvX v2.0, Programme_011C_25Studies.ipynb, test_suite_011c.py) | **MODERATE** | Grader v2.28.0 ingests all 25 live Suite 011C v2.0 studies (011Cv0 + 011CvA - 011CvX) across 784 total studies (44 suites) with ENTER-SIS 4.4 governance, 48-claim adjudication, 24/24 forensic audits, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-39` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 091J (091Jv0 + 091JvA - 091JvX v2.0, config.py, study_vg.py, Programme_091J_25Studies.ipynb, test_suite_091j.py) | **MODERATE** | Grader v2.29.0 ingests all 25 live Suite 091J v2.0 studies (091Jv0 + 091JvA - 091JvX) across 809 total studies (45 suites) with ENTER-SIS 4.4 governance, 48-claim adjudication, 24 forensic audits, 21 typed bot_MISS sentinels, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-40` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 104C (104Cv0 + 104CvA - 104CvZ v2.0, common.py, study_track0.py, study_track5_6_7ext.py, Programme_104C_27Studies.ipynb, test_suite_104c.py) | **MODERATE** | Grader v2.30.0 ingests all 27 live Suite 104C v2.0 studies (104Cv0 + 104CvA - 104CvZ) across 836 total studies (46 suites) with ENTER-SIS 4.4 governance, 13 typed bot_MISS sentinels, explicit MISSING_MODALITY_ONLY accounting for Colab-deferred heavy archives, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-41` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 091L (091Lv0 + 091LvA - 091LvX v1.0, config.py, figures.py, pillars 1/3/4/5, Programme_091L_25Studies.ipynb, test_suite_091l.py) | **MODERATE** | Grader v2.31.0 ingests all 25 live Suite 091L v1.0 studies (091Lv0 + 091LvA - 091LvX) across 861 total studies (47 suites) with ENTER-SIS 4.4 governance, 48 frozen modules, 48-claim adjudication, 36 forensic audits, competing models M0-M6 (M6 best supported), and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-42` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 091K (091Kv0 + 091KvA - 091KvX v2.0, data_fetch.py, Programme_091K_25Studies.ipynb, test_suite_091k.py) | **MODERATE** | Grader v2.32.0 ingests all 25 live Suite 091K v2.0 studies (091Kv0 + 091KvA - 091KvX) across 886 total studies (48 suites) with ENTER-SIS 4.4 governance, 48-claim adjudication, 29 typed bot_MISS sentinels, unified 091J+091K atlas (123 nodes, 122 edges), and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-43` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 104D (104Dv0 + 104DvA - 104DvZ v1.0, suite_104d_common.py, 104D_run_suite.py, package_104d.py, run_104dv0_preflight.py, run_track7.py, make_figures_104d.py, Programme_104D_27Studies.ipynb) | **MODERATE** | Grader v2.33.0 ingests all 27 live Suite 104D v1.0 studies (104Dv0 + 104DvA - 104DvZ) across 913 total studies (49 suites) with ENTER-SIS 4.4 governance, compartment/phenotype/direct-compound quarantine, 54-target x 15-axis x 13-dimension Evidence Atlas, 20 typed bot_MISS entries, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-44` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 102B (102BvB v3.0 - 102BvE v8.0, run_102b_vnext.py, 102B_vNext_All_Scripts.ipynb, SHA256_MANIFEST_102B.json) | **MODERATE** | Grader v2.34.0 ingests all 5 live Study 102B vNext arms (102BvB, 102BvBp2, 102BvC, 102BvD, 102BvE) across 918 total studies (50 suites) with ENTER-SIS 4.4 governance, ENTER M2+M7+M8 POLYGENIC_PASS audit, 159-gene CGR SuSiE backbone, 3-cohort synapse ledger, LINCS L1000 reversal benchmark, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-45` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 102C (102CvD v5.0, 102CvE v7.0, 102CvG v6.0, run_102c_vnext.py, 102C_vNext_All_Scripts.ipynb, SHA256_MANIFEST_102C.json) | **MODERATE** | Grader v2.35.0 ingests all 3 live Study 102C vNext arms (102CvD, 102CvE, 102CvG) across 921 total studies (51 suites) with ENTER-SIS 4.4 governance, GSE53987+GSE80655 cortical replication (r=0.7272), LINCS L1000 dysphoria rescue (DXO+Piracetam Delta=-0.353), GSE152026+GSE152027 FEP methylation meta-analysis (17 FDR<0.05 CpGs, 9 DMRs), and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-46` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 107B-R2 (src/enter_conjectures/suite_107b/*, studies/107B_run_suite.py, SHA256_MANIFEST_107B.json) | **MODERATE** | Grader v2.36.0 ingests all 36 live Suite 107B-R2 studies (107Bv0 + 107BvA-107BvAI) across 957 total studies (52 suites) with ENTER-SIS 4.4 governance, preserving all 3 major falsifications (107BvI cell-type attenuation, 107BvP peripheral-to-central TOST null, 107BvX 300mg QHS ER HDAC-sparing falsification), 7 major positive replications, 15-hypothesis falsification ledger, 7 typed bot_MISS sentinels, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-47` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 102D (102DvC v7.0, 102DvD v7.0, run_102d_vnext.py, 102D_vNext_All_Scripts.ipynb, SHA256_MANIFEST_102D.json) | **MODERATE** | Grader v2.37.0 ingests both live Study 102D vNext arms (102DvC, 102DvD) across 959 total studies (53 suites, 700 new v11-v52 studies) with ENTER-SIS 4.4 governance, direct human neuronal CDP-choline ABCA7 reversal (GSE299277 r=-0.8008), NR/NAD+ Alpers organoid reversal (GSE225718 r=-0.7109), 6-region Mito-GSH/Vesicle/CGR coupling meta-analysis (GSE53987+GSE80655), and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-48` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 084D-R2 (src/enter_conjectures/suite_084d/*, Programme_084D_40Studies.ipynb, studies/084D_run_suite.py, SHA256_MANIFEST_084D.json) | **MODERATE** | Grader v2.38.0 ingests all 40 live Suite 084D-R2 studies (36 strict live + 4 explicit typed bot_MISS: 084DvC, 084DvH, 084DvAF, 084DvAH) across 999 total studies (54 suites, 740 new v11-v53 studies) with ENTER-SIS 4.4 governance, H01-H20 prespecified falsification matrix, 14 300-DPI figures, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-49` | `PORTABILITY_AND_MANIFEST_HARDENING` | Suite 102E (102EvA v3.0, 102EvB v9.0, arm_a.py, run_102e_vnext.py, 102E_vNext_All_Scripts.ipynb, SHA256_MANIFEST_102E.json) | **MODERATE** | Grader v2.39.0 ingests both live Study 102E vNext arms (102EvA, 102EvB) across 1,001 total studies (55 suites, 742 new v11-v54 studies — 1,000+ studies milestone) with ENTER-SIS 4.4 governance, SEA-AD 4-region Tier-2 Astro_Glutamate_Cycle confirmation (p=3.04e-5), live 6-region SCZ meta-analysis, 14-section Visium + ENTER M1 Huber-Voronoi, 27-donor MERFISH proximity, LIBD spatialDLPFC_SCZ bridge, and dual-schema SHA-256 manifest enforcement. |
| `DRIFT-50` | `SUITE_110D_R3_FORENSIC_UPGRADE_AND_LIVE_STAGE2` | Suite 110D (110Dv0-110DvL, fetch_data.py, stats_engine.py, study_110dv_genetics_rna.py, study_110dv_periph_comp.py, study_110dv_trans.py) | **HIGH** | Grader v2.40.0 verifies all 13 Suite 110D-R3 studies (1,001 total studies across 55 suites), 14 Study-075 claim closures (C09 upgraded to PARTIALLY_SUPPORTED), 69-file dual-schema SHA-256 manifest, and 15/15 dual-mode Suite 110D tests. |
| `DRIFT-51` | `SUITE_110E_R2_PORTABILITY_DUAL_MANIFEST_AND_GRADER` | Suite 110E (110Ev0 + 110EvA-110EvAF, enter_110e_common.py, run_110e_part8_adjudication.py, Programme_110E_33Studies_R2.ipynb) | **HIGH** | Grader v2.41.0 ingests all 33 live Suite 110E-R2 studies across 1,034 total studies (56 suites, 775 new v11-v56 studies), enforcing epistemic firewalls (Houseman 450K lambda_GC 1.414->1.067, C02 NOT_IDENTIFIABLE, anatomical/lineage/MHC/PBA quarantines). |
| `DRIFT-52` | `SUITE_108J_R2_PORTABILITY_DUAL_MANIFEST_AND_GRADER` | Suite 108J (108Jv0 + 108JvA-108JvAF, enter_108j_common.py, Programme_108J_33Studies.ipynb, SHA256_MANIFEST_108J.json) | **HIGH** | Grader v2.42.0 ingests all 33 live Suite 108J-R2 studies across 1,067 total studies (57 suites, 808 new v11-v57 studies), including live SRL cardiac sQTLs, GSE144413 malaria exclusion, pangolin PDCD1 GeneID 118970805 correction, OpenFDA FAERS True-PS ICI myocarditis (nivolumab ROR=29.86), and PhysioNet BIDMC 1.0.0 ECG-PPG PLV=0.871 (p=0.001465). |
| `DRIFT-53` | `STUDY_110EVC_V2_DIAGNOSIS_RESOLUTION_AND_KITAGAWA_AUDIT` | Study 110EvC v2.0.0 (110E-R3, GSE330130, study_110evc_v2/config.py, enter_genomics_bridge.py) | **HIGH** | Grader v2.43.0 enriches 110EvC within Suite 110E across all 1,067 studies (57 suites, 53 drift issues), preserving Suite 110E-R2's 58-file manifest untouched while verifying 8/8 dual-mode 110EvC v2.0.0 tests. |
| `DRIFT-54` | `SUITE_110G_R1_PORTABILITY_DUAL_MANIFEST_AND_GRADER` | Suite 110G-R1 (110Gv0 + 110GvA-110GvL, suite_110g/governance.py, study_vl.py, Programme_110G_13Studies.ipynb, SHA256_MANIFEST_110G.json) | **HIGH** | Grader v2.44.0 ingests all 13 live Suite 110G-R1 studies across 1,080 total studies (58 suites, 821 new v11-v59 studies, 54 drift issues), verifying eQTL Catalogue R8 QTD000201 N=203 vs R7 N=126, GSE288365 Visium 7,471-spot 1-hop coupling, TDP-43 10.9x synaptic complexity-matched enrichment (p=0.02), and FDA FAERS 2026 Q3 strict PS 421,403-case audit. |
| `DRIFT-55` | `SUITE_110H_R1_ASSERT_HARDENING_PORTABILITY_AND_GRADER` | Suite 110H-R1 (110HvA-110HvAJ, suite_110h/config.py, track5_genetics.py, test_suite_110h.py, Programme_110H_36Studies.ipynb) | **HIGH** | Grader v2.45.0 ingests all 36 live Suite 110H-R1 studies across 1,116 total studies (59 suites, 857 new v11-v60 studies, 55 drift issues), capturing Seahorse 0/41 FDR vs axonal transport dissociation (E5), Chia Olink plasma replication (2,868 proteins, rho=0.4753), whole-blood mimic specificity drop (AUROC 0.7412->0.5528), 500 CT.gov v2 ALS trials, FAERS 21.05M True-PS audit (tofersen myelitis ROR=295.96), 12-paradox ledger, 14 reopened 075_MND claims, and 1,400-cell typed atlas. |
| `DRIFT-56` | `SUITE_112A_R2_PACKAGING_PORTABILITY_AND_GRADER` | Suite 112A-R2 (112Av0 + 112AvA-112AvAF, suite_112a/build_deliverables.py, Programme_112A_33Studies.ipynb, SHA256_MANIFEST_112A.json) | **HIGH** | Grader v2.46.0 ingests all 33 live Suite 112A-R2 studies across 1,149 total studies (60 suites, 890 new v11-v61 studies, 56 drift issues), verifying RCSB cryo-EM 9NOW/9NOV/9NOT/9UTC sweet-receptor engagement, 0 SGLT1/SGLT2 ChEMBL inhibition assays, 87x HPA / 48.64x GTEx SLC5A2 renal restriction, 0/48 TAS1R coloc hits, GSE50244 islet + MitoCarta LODO resilience, TOST glycemic equivalence (p=0.00799), 341 CT.gov v2 trials, separated CAERS/FAERS True-PS surveillance, and 5,760-cell NNSLedger. |
| `DRIFT-57` | `SUITE_110F_R1_PORTABILITY_SCHEMA_AND_GRADER` | Suite 110F-R1 (110Fv0 + 110FvA-110FvAF, suite_110f/common.py, track8_adjudication.py, Programme_110F_33Studies.ipynb, SHA256_MANIFEST_110F.json) | **HIGH** | Grader v2.47.0 ingests all 33 live Suite 110F-R1 studies across 1,182 total studies (61 suites, 923 new v11-v62 studies, 57 drift issues), enforcing the CGR-EXACT bot_MISS boundary across 44 frozen modules (ALS20 + CGR-PUBLIC24) and 60 falsifiable hypotheses. |
| `DRIFT-58` | `STUDY_110EVM_V2_SIGNFLIP_AND_GSE67196_RESCUE` | Study 110EvM v2.0.0 (110E-R3, GSE116622 + GSE67196, study_110evm_v2/config.py) | **HIGH** | Grader v2.48.0 enriches 110EvM within Suite 110E across all 1,182 studies (61 suites, 58 drift issues), preserving Suite 110E-R2's 58-file manifest untouched while verifying 8/8 dual-mode 110EvM v2.0.0 tests. |
| `DRIFT-59` | `SUITE_112B_R2_PACKAGING_PORTABILITY_AND_GRADER` | Suite 112B-R2 (112Bv0 + 112BvA-112BvP, suite_112b/enter_112b_common.py, step7_package_deliverables.py, Programme_112B_17Studies.ipynb, SHA256_MANIFEST_112B.json) | **HIGH** | Grader v2.49.0 ingests all 17 live Suite 112B-R2 studies across 1,199 total studies (62 suites, 940 new v11-v64 studies, 59 drift issues), verifying 7 cryo-EM structures (9NOW aspartame / 9NOV sucralose polarity 0.723 vs SGLT 0.479), 227x proximal-tubule transporter enrichment, EEC SLC5A1=54.2 vs TAS1R2/3=0.0, carnivore TAS1R2=3/8 vs SLC5A2/SLC5A1/SLC22A6=7/8, PubChem/Tox21 OR=57.77 with Sucralose-6-acetate COVERAGE_GAP, FAERS 5 sweetener co-reports (H39 REFUTED), and 11,760-slot NNSLedger v2.1. |
| `DRIFT-60` | `SUITE_112B_R3_INPLACE_ALGORITHMIC_AND_EMPIRICAL_UPGRADE` | Suite 112B-R3 (112Bv0 + 112BvA-112BvP, suite_112b/, Programme_112B_17Studies.ipynb, SHA256_MANIFEST_112B_R3.json) | **HIGH** | Grader v2.50.0 upgrades Suite 112B in-place across all 1,199 studies (62 suites, 60 drift issues), reflecting R3 rigor/evidence upgrades (112BvA/C/E/M/O -> A+, 112BvH -> A/E3) and verifying 13/13 dual-mode tests. |
| `DRIFT-61` | `SUITE_112C_R1_PACKAGING_PORTABILITY_AND_GRADER` | Suite 112C-R1 (112Cv0 + 112CvA-112CvAF, suite_112c/enter_112c_common.py, step6_package_112c.py, Programme_112C_33Studies.ipynb, SHA256_MANIFEST_112C.json) | **HIGH** | Grader v2.51.0 ingests all 33 live Suite 112C-R1 studies across 1,232 total studies (63 suites, 973 new v11-v66 studies, 61 drift issues), verifying 834-study crosswalk (not_reviewed_count=0), 11 compounds & 120 GRCh38 anchors, GSE50244 77-donor recovery & M0->M3 cell-intrinsic OXPHOS survival (H64 REFUTED), SLC22A6-SLC22A8 4,181 bp shared LD block (H59), 9-structure cryo-EM polarity 0.715 vs 0.479 (H65), 498 matched-AID Tox21 OR=172.08 with S6A NOT_MEASURED (H66), 12 paradoxes (PRX-05..PRX-16), and 47,520-slot NNSLedger v3.0. |
| `DRIFT-62` | `STUDY_110EVQ_V2_CAUSAL_SQTL_MR_COLOC_AND_POLARITY_UPGRADE` | Study 110EvQ v2.0.0 (110E-R3, 24 eQTL Catalogue R8 datasets, GCST90027164 ALS GWAS, study_110evq_v2/config.py) | **HIGH** | Grader v2.52.0 enriches 110EvQ within Suite 110E across all 1,232 studies (63 suites, 62 drift issues), preserving Suite 110E-R2 artifacts untouched alongside results/110E/110EvQ_v2/. |
| `DRIFT-63` | `SUITE_011D_V1_PORTABILITY_ASSERT_AND_GRADER_INTEGRATION` | Suite 011D v1.0.0 (011Dv0 + 011DvA-011DvAF, suite_011d/*.py, Programme_011D_33Studies.ipynb, 011D_SHA256_MANIFEST.json, tests/test_suite_011d.py) | **HIGH** | Grader v2.53.0 ingests all 33 live Suite 011D studies across 1,265 total studies (64 suites, 1,006 new v11-v69 studies, 63 drift issues), verifying 4-Axis BERM donor-CV R2=0.687 vs Binary 0.286, 62.0% bulk composition attenuation, Earlier-vs-Later ASD LDSC rg=0.416, 240,659-cell MERFISH spatial coupling (23/24 hops), SHANK3 organoid concordance rho=+0.417, 3-cohort brain DNAm refutation (0/48 FDR), 272,217 OpenFDA FAERS True-PS reports, and 40/40 forensic audits. |
| `DRIFT-64` | `SUITE_112D_R1_PORTABILITY_MANIFEST_AND_GRADER_INTEGRATION` | Suite 112D-R1 (112Dv0 + 112DvA-112DvAF, suite_112d/*.py, Programme_112D_33Studies.ipynb, SHA256_MANIFEST_112D.json, tests/test_suite_112d.py) | **HIGH** | Grader v2.54.0 ingests all 33 Suite 112D-R1 studies across 1,298 total studies (65 suites, 1,039 new v11-v70 studies, 64 drift issues), verifying GSE285905 aspartame dose-response (3,707 FDR<0.05, rho=0.4872), GSE212589 Ace-K brain-region specificity (32 rats, rho=0.0026), MAGIC 2026 8/8 credible sets (glucose 4/7 vs sweet-taste 1/6), honest Tier M bot_MISS on Dryad 401-gated 112DvO, R01-R16 reconciliations, PRX-17..PRX-32 paradoxes, and 161,280-slot NNSLedger v4.0. |
| `DRIFT-65` | `SUITE_011E_V1_NOTEBOOK_SYNTAX_PORTABILITY_AND_GRADER_INTEGRATION` | Suite 011E v1.0.0 (011Ev0 + 011EvA-011EvAZ, suite_011e/*.py, Programme_011E_53Studies.ipynb, 011E_SHA256_MANIFEST.json, tests/test_suite_011e.py) | **HIGH** | Grader v2.55.0 ingests all 53 live Suite 011E studies across 1,351 total studies (66 suites, 1,092 new v11-v71 studies, 65 drift issues), verifying 72 frozen BERM-R modules, KCC2/NKCC1 cubic log2(PCW) reconciliation (BrainCloud R2=0.561), spatialLIBD ASD Visium v2 (LSIM-LAM rho=0.989), ASDCROP 23-gene convergence (rho=+0.629), SHANK3-vs-CNTNAP2 anti-correlation (rho=-0.522), CGR 10,000-panel falsification (0/6 FDR<0.05), openFDA FAERS field reconciliation, 64/64 forensic audits, and 104 hypotheses. |
| `DRIFT-66` | `SUITE_112D_R2_IN_PLACE_ALGORITHMIC_AND_EMPIRICAL_UPGRADE` | Suite 112D-R2 v2.0.0 (112Dv0 + 112DvA-112DvAF, suite_112d/*.py, Programme_112D_R2_33Studies.ipynb, SHA256_MANIFEST_112D_R2.json, tests/test_suite_112d.py) | **HIGH** | Grader v2.56.0 re-grades all 33 upgraded Suite 112D-R2 studies in-place across 1,351 total studies (66 suites, 1,092 new v11-v75 studies, 66 drift issues), lifting 112DvJ, 112DvW, and 112DvX to SUPPORTED (A+/A) while honestly preserving 112DvO at Tier M (Dryad HTTP 401 gate). |
| `DRIFT-67` | `SUITE_011E_V2_TRACK12_PORTABILITY_MANIFEST_AND_GRADER_UPGRADE` | Suite 011E v2.0.0 / 011E-R2 (011Ev0 + 011EvA-011EvBG, suite_011e/*.py, Programme_011E_v2_60Studies.ipynb, 011E_v2_SHA256_MANIFEST.json, docs/Suite_011E_v2_Master_Summary.md, tests/test_suite_011e.py) | **HIGH** | Grader v2.57.0 ingests all 60 live Suite 011E v2.0.0 studies across 1,358 total studies (66 suites, 1,099 new v11-v75 studies, 67 drift issues), verifying +7 Track 12 enter-genomics studies (011EvBA-011EvBG), 24 cgr-v2.grok.me Synapse Ledger sets (27/30 6-layer ACAT FDR<0.05), BrainSpan CR2 timing (18/20 Postnatal-vs-Prenatal FDR<0.05), 1 Mb physical LOLO, live GTEx v8 brain cis-eQTL Fieller-MR (13/25 genes; LRRK2 gated PP.H4=0.000869), enter_spatial B=999 laminar nulls (8/8 q=0.001), enter_ldsc LOBO + 59/72 BERM-R ACAT, live openFDA FAERS (21,043,907 reports) + 58 CT.gov v2 ASD trials + 5 enter-conjectures bridges, 76/76 audits PASS, 124 hypotheses, and 20 300-DPI figures. |
| `DRIFT-68` | `SUITE_113A_R1_FAERS_DOUBLE_ENCODING_REPAIR_PORTABILITY_AND_GRADER_INTEGRATION` | Suite 113A-R1 (113Av0 + 113AvA-113AvAZ, suite_113a/*.py, Programme_113A_53Studies.ipynb, results/113A/113AvAV/113AvAV_results.json, results/113A/SHA256_MANIFEST.json, docs/Suite_113A_R1_Master_Summary.md, tests/test_suite_113a.py) | **HIGH** | Grader v2.58.0 ingests all 53 live Suite 113A-R1 PD studies across 1,411 total studies (67 suites, 1,152 new v11-v75 studies, 68 drift issues), verifying D30 MAGMA (19,203 genes, 121 FDR<0.05), D27 PD Dementia GWAS (6.15M SNPs, APOE HR=2.413 p=2.32e-15), 26 RNA-processing QTL targets missed by ge, GSE157783 midbrain snRNA-seq (41,435 nuclei, 2.36x microglia, 28.5x CADPS2+), D36 CSF GluCer falsification (N=274, p=0.2779), GSE99039->GSE6613 blood mimic collapse (AUROC=0.4655), live Open Targets v4 (8,994 PD targets), 5,130 CT.gov v2 PD trials, live repaired OpenFDA FAERS True-PS, 16 paradoxes, 80 hypotheses, 2,400-cell atlas, and 6 300-DPI figures. |
| `DRIFT-69` | `SUITE_084E_V1_PORTABILITY_IMPORT_MKDIR_DUAL_MANIFEST_AND_GRADER_INTEGRATION` | Suite 084E v1.0.0 (084EvA-084EvAN, suite_084e/*.py, Programme_084E_40Studies_v1.ipynb, results/084E/SHA256_MANIFEST_084E.json, tests/test_suite_084e.py) | **MEDIUM** | Grader v2.59.0 ingests all 40 live Suite 084E v1.0.0 studies across 1,451 total studies (68 suites, 1,192 new v11-v75 studies, 69 drift issues), resolving 084CvH CCT/TRiC 8/8 essentiality (084EvB), GSE69914 stochastic epigenetic dispersion (1,392 variance-only CpGs, 084EvH), GSE161529 streaming recovery (428,024 cells / 69 profiles, 084EvJ), brain metastasis admixture (d=3.0492, 084EvAB) & 228.72x Myeloid neuroimmune enrichment (084EvAE), PAM50 circularity (0.9599 vs random 0.8927, 084EvAK), zero-leakage external pCR validation (I-SPY2 Delta AUROC=+0.0001, 084EvAI), internal RPPA increment (+0.0125 p=0.0343, 084EvAJ), 30 prespecified hypotheses (20 SUPPORTED, 7 PARTIAL, 3 REFUTED), 8 300-DPI figures, and 084EvAN audit PASS. |
| `DRIFT-70` | `SUITE_109E_V1_PORTABILITY_IMPORT_MKDIR_DUAL_MANIFEST_AND_GRADER_INTEGRATION` | Suite 109E v1.0.0 (109EvA-109EvX, suite_109e/run_programme_109e.py, Programme_109E_24Studies.ipynb, results/109E/SHA256_MANIFEST_109E.json) | **RESOLVED** | Grader v2.60.0 ingests all 24 live Suite 109E v1.0.0 studies (17 LIVE_COMPLETED, 7 PARTIAL_LIVE_WITH_BOT_MISS) across 1,475 total studies (69 suites, 1,216 new v11-v76 studies) with live enter-connections v1.0.0 indexing. |
| `DRIFT-71` | `SUITE_113B_R1_PORTABILITY_IMPORT_MKDIR_DUAL_MANIFEST_AND_GRADER_INTEGRATION` | Suite 113B-R1 v2.0.0 (113Bv0 + 113BvA-113BvL, suite_113b/*.py, Programme_113B_12Studies.ipynb, results/113B/SHA256_MANIFEST_113B.json) | **RESOLVED** | Grader v2.61.0 ingests all 13 live Suite 113B-R1 v2.0.0 modules across 1,488 total studies (70 suites, 1,229 new v11-v77 studies) with live enter-connections v1.0.0 indexing. |
| `DRIFT-72` | `SUITE_113C_R1_BARE_ASSERTS_PORTABILITY_DUAL_MANIFEST_AND_GRADER_INTEGRATION` | Suite 113C-R1 v1.0.0 (113Cv0 + 113CvA-113CvAZ, suite_113c/*.py, Programme_113C_53Studies.ipynb, results/113C/SHA256_MANIFEST_113C.json) | **RESOLVED** | Grader v2.62.0 ingests all 53 live Suite 113C-R1 v1.0.0 studies across 1,541 total studies (71 suites, 1,282 new v11-v78 studies) with live enter-connections v1.0.0 indexing. |
| `DRIFT-73` | `SUITE_113C_R2_UPGRADE_LIVE_APIS_EXPLICIT_VERDICTS_ZERO_ASSERTS_AND_REGRADING` | Suite 113C-R2 v2.0.0 (113Cv0 + 113CvA-113CvAZ, src/enter_conjectures/suite_113c/, notebooks/Programme_113C_R2_53Studies.ipynb, results/113C/SHA256_MANIFEST_113C_R2.json) | **RESOLVED** | RESOLVED in enter-conjectures v79.0.0 (grader v2.63.0): live re-grading across all 1,541 studies / 71 suites with live enter-connections v1.0.0 indexing and dual-mode pytest verification. |
| `DRIFT-74` | `SERIES_REV001_NOC_6DATASET_PORTABILITY_BOT_MISS_AND_GRADER_INTEGRATION` | Series REV001 v1.0.0 (REV001vA-REV001vL / NOC-H01..NOC-H12, src/enter_conjectures/suite_rev001/, notebooks/Programme_REV001_NOC_6Dataset_Toxicogenomics.ipynb, results/REV001/SHA256_MANIFEST_REV001.json) | **RESOLVED** | RESOLVED in enter-conjectures v80.0.0 (grader v2.64.0): live grading across all 1,553 studies / 72 suites with live enter-connections v1.0.0 indexing and dual-mode pytest verification. |
| `DRIFT-75` | `SUITE_CONN01_LINK19_PORTABILITY_PACKAGING_AND_GRADER_INTEGRATION` | Suite CONN01 v1.0.0 (CONN01v0 + CONN01vA-CONN01vH, src/enter_conjectures/suite_conn01/, notebooks/Programme_CONN01_9Studies.ipynb, results/CONN01/SHA256_MANIFEST_CONN01.json) | **RESOLVED** | Packaged src/enter_conjectures/suite_conn01/, scrubbed notebook, added CLI studies/CONN01_run_suite.py and tests/test_suite_conn01.py, graded all 9 studies in enter-conjectures-grader v2.65.0, and ran enter-connections v1.0.0 live. |
| `DRIFT-76` | `SUITE_CONN02_SRL_DYAD_PORTABILITY_URL_SCRUB_AND_GRADER_INTEGRATION` | Suite CONN02 v1.0.0 (CONN02v0 + CONN02vA-CONN02vH, src/enter_conjectures/suite_conn02/, notebooks/Programme_CONN02_9Studies.ipynb, results/CONN02/SHA256_MANIFEST_CONN02.json) | **RESOLVED** | RESOLVED in enter-conjectures v82.0.0 (grader v2.66.0): live grading across all 1,571 studies / 74 suites with live enter-connections v1.0.0 indexing and dual-mode pytest verification. |
| `DRIFT-77` | `SUITES_111C_111D_R2_LIVE_UPGRADE_PORTABILITY_AND_GRADER_INTEGRATION` | Suites 111C-R2 (17 studies) & 111D-R2 (24 studies) (src/enter_conjectures/suite_111c/r2/, suite_111d/r2/, results/111C_R2/, results/111D_R2/) | **RESOLVED** | RESOLVED in enter-conjectures v83.0.0 (grader v2.67.0): re-graded 111C-R2 & 111D-R2 in place across all 1,571 studies / 74 suites with live enter-connections v1.0.0 indexing and dual-mode pytest verification. |
| `DRIFT-78` | `SUITE_REV001B_NOC_RESILIENCE_PORTABILITY_ASSERT_FIX_AND_GRADER_INTEGRATION` | Suite REV001B v1.0.0 (REV001Bv0 + REV001BvA-REV001BvAF, src/enter_conjectures/suite_rev001b/, notebooks/Programme_REV001B_NOC_Molecular_Resilience_Atlas.ipynb, results/REV001B/SHA256_MANIFEST_REV001B.json) | **RESOLVED** | RESOLVED in enter-conjectures v84.0.0 (grader v2.68.0): live grading across all 1,604 studies / 75 suites with live enter-connections v1.0.0 indexing and dual-mode pytest verification. |
| `DRIFT-79` | `SUITE_CONN03_CD40_NVU_PORTABILITY_URL_SCRUB_AND_GRADER_INTEGRATION` | Suite CONN03 v1.0.0 (CONN03v0 + CONN03vA-CONN03vH, src/enter_conjectures/suite_conn03/, notebooks/Programme_CONN03_9Studies.ipynb, docs/Suite_CONN03_Master_Summary.md) | **RESOLVED** | Extracted and hardened 3 stage modules in src/enter_conjectures/suite_conn03/ with env-configurable tempfile.gettempdir() defaults and main() guards, scrubbed Programme_CONN03_9Studies.ipynb and decoded all 12 URLs in docs/Suite_CONN03_Master_Summary.md, added dual-schema sha256_manifest.json alias (31 sealed files) and studies/CONN03_run_suite.py, added _extract_conn03 in grader v2.69.0 (1,613 studies / 76 suites), rebuilt enter-connections v1.0.0 live, and verified dual-mode pytest. |
| `DRIFT-80` | `SUITE_REV002A_IMMUNOMETABOLIC_PORTABILITY_PER_STUDY_JSON_AND_GRADER_INTEGRATION` | Suite REV002A v1.0.0 (REV002Av0 + REV002AvA-REV002AvH, src/enter_conjectures/suite_rev002a/, notebooks/Programme_REV002A_9Studies.ipynb, results/REV002A/SHA256_MANIFEST_REV002A.json) | **RESOLVED** | Hardened 3 stage modules in src/enter_conjectures/suite_rev002a/ with env-configurable tempfile.gettempdir() defaults and main() guards, scrubbed Programme_REV002A_9Studies.ipynb and decoded redirect URL in docs/Suite_REV002A_Master_Summary.md, materialized 9 strict RFC-8259 per-study JSONs and dual-schema ENTER-SHA256-MANIFEST/2.0 (42 sealed files + sha256_manifest.json alias), added studies/REV002A_run_suite.py and _extract_rev002a in grader v2.70.0 (1,622 studies / 77 suites), rebuilt enter-connections v1.0.0 live, and verified dual-mode pytest. |
| `DRIFT-81` | `SUITE_CONN04_ALS_PD_ADJUDICATION_ASSERT_PORTABILITY_AND_GRADER_INTEGRATION` | Suite CONN04 v1.0.0 (CONN04v0 + CONN04vA-CONN04vH, src/enter_conjectures/suite_conn04/, notebooks/Programme_CONN04_9Studies.ipynb, results/CONN04/SHA256_MANIFEST_CONN04.json) | **RESOLVED** | Replaced bare assert with explicit RuntimeError guard; extracted hardened src/enter_conjectures/suite_conn04/ with EC2026_CONN04_* env-configurable paths; scrubbed notebook paths and decoded all 11 redirect URLs in docs/Suite_CONN04_Master_Summary.md; upgraded SHA256_MANIFEST_CONN04.json + sha256_manifest.json alias to dual-schema; wired _extract_conn04 in enter-conjectures-grader v2.71.0 (1,631 studies / 78 suites). |
| `DRIFT-82` | `SUITE_CONN05_7Q22_EFFECTOR_PORTABILITY_REDIRECT_AND_GRADER_INTEGRATION` | Suite CONN05 v1.0.0 (CONN05v0 + CONN05vA-CONN05vG, src/enter_conjectures/suite_conn05/, notebooks/Programme_CONN05_8Studies.ipynb, results/CONN05/SHA256_MANIFEST_CONN05.json) | **RESOLVED** | Extracted hardened src/enter_conjectures/suite_conn05/ with EC2026_CONN05_* env-configurable paths and main() guards; scrubbed notebook paths and decoded the redirect URL in docs/Suite_CONN05_Master_Summary.md; upgraded SHA256_MANIFEST_CONN05.json + sha256_manifest.json alias to dual-schema; wired _extract_conn05 in enter-conjectures-grader v2.72.0 (1,639 studies / 79 suites). |
| `DRIFT-83` | `SUITE_REV002B_IMMUNOMETABOLIC_ATLAS_ASSERT_PORTABILITY_AND_GRADER_INTEGRATION` | Suite REV002B v1.0.0 (REV002Bv0 + REV002BvA-REV002BvZ, src/enter_conjectures/suite_rev002b/, notebooks/Programme_REV002B_27Studies.ipynb, results/REV002B/SHA256_MANIFEST_REV002B.json) | **RESOLVED** | Replaced bare assert with explicit RuntimeError guard; moved rev002b_common.py directory creation into lazy ensure_dirs() with EC2026_REV002B_* env-configurable paths across 10 modules in src/enter_conjectures/suite_rev002b/; scrubbed notebook paths; upgraded SHA256_MANIFEST_REV002B.json + sha256_manifest.json alias to dual-schema; wired _extract_rev002b in enter-conjectures-grader v2.73.0 (1,666 studies / 80 suites). |
| `DRIFT-84` | `SUITE_CONN06_PROLIFERATION_KIS11_PORTABILITY_MANIFEST_AND_GRADER_INTEGRATION` | Suite CONN06 v1.0.0 (CONN06v0 + CONN06vA-CONN06vH, src/enter_conjectures/suite_conn06/, notebooks/Programme_CONN06_9Studies.ipynb, results/CONN06/SHA256_MANIFEST_CONN06.json) | **RESOLVED** | Extracted hardened src/enter_conjectures/suite_conn06/ with EC2026_CONN06_* env-configurable paths and main() guards; scrubbed notebook paths; upgraded SHA256_MANIFEST_CONN06.json + sha256_manifest.json alias to dual-schema; wired _extract_conn06 in enter-conjectures-grader v2.74.0 (1,675 studies / 81 suites). |
| `DRIFT-85` | `SUITE_REV001C_NOC_ATLAS_ASSERT_PORTABILITY_SHA256_AND_GRADER_INTEGRATION` | Suite REV001C v1.0.0 (REV001Cv0 + REV001CvA-REV001CvAZ, src/enter_conjectures/suite_rev001c/, notebooks/REV001C_NOC_Molecular_Resilience_Atlas_ENTER_SIS44.ipynb, results/REV001C/SHA256_MANIFEST_REV001C.json) | **RESOLVED** | Replaced all 7 bare asserts with explicit RuntimeError guards and routed paths via EC2026_REV001C_* env defaults in src/enter_conjectures/suite_rev001c/; resealed manifests/output_sha256.json on track10_summary.json; scrubbed notebook cell 1; materialized 53 strict RFC-8259 per-study JSONs and dual-schema ENTER-SHA256-MANIFEST/2.0 (110 sealed files + sha256_manifest.json alias); wired _extract_rev001c in enter-conjectures-grader v2.75.0 (1,728 studies / 82 suites). |
| `DRIFT-86` | `SUITE_CONN01B_TRIAXIS_OXPHOS_PORTABILITY_MANIFEST_KIS11_AND_GRADER_INTEGRATION` | Suite CONN01B v1.0.0 (CONN01Bv0 + CONN01BvA-CONN01BvH, src/enter_conjectures/suite_conn01b/, notebooks/Programme_CONN01B_9Studies.ipynb, results/CONN01B/SHA256_MANIFEST_CONN01B.json) | **RESOLVED** | Extracted hardened src/enter_conjectures/suite_conn01b/ with EC2026_CONN01B_* env-configurable paths and main() guards; scrubbed notebook paths; upgraded claims JSONL to ENTER-KIS 1.1 schema; upgraded SHA256_MANIFEST_CONN01B.json + sha256_manifest.json alias to dual-schema (47 sealed files); updated Suite_CONN01B_Master_Summary.md; wired _extract_conn01b in enter-conjectures-grader v2.76.0 (1,737 studies / 83 suites). |
| `DRIFT-87` | `SUITE_CONN02B_ATP2A2_LMNA_PORTABILITY_MANIFEST_AND_GRADER_INTEGRATION` | Suite CONN02B v1.0.0 (CONN02Bv0 + CONN02BvA-CONN02BvH, src/enter_conjectures/suite_conn02b/, results/CONN02B/SHA256_MANIFEST_CONN02B.json) | **RESOLVED** | Scrubbed hardcoded paths, sealed dual-schema ENTER-SHA256-MANIFEST/2.0, and wired _extract_conn02b in enter-conjectures-grader (v93.0.0). |
| `DRIFT-88` | `SUITE_CONN03B_NVU_CD40_PORTABILITY_MANIFEST_AND_GRADER_INTEGRATION` | Suite CONN03B v1.0.0 (CONN03Bv0 + CONN03BvA-CONN03BvH, src/enter_conjectures/suite_conn03b/, results/CONN03B/SHA256_MANIFEST_CONN03B.json) | **RESOLVED** | Scrubbed hardcoded paths, sealed dual-schema ENTER-SHA256-MANIFEST/2.0, and wired _extract_conn03b in enter-conjectures-grader (v94.0.0). |
| `DRIFT-89` | `SUITE_CONN04B_SPLICING_FERROPTOSIS_PORTABILITY_MANIFEST_AND_GRADER_INTEGRATION` | Suite CONN04B v1.0.0 (CONN04Bv0 + CONN04BvA-CONN04BvH, src/enter_conjectures/suite_conn04b/, results/CONN04B/SHA256_MANIFEST_CONN04B.json) | **RESOLVED** | Scrubbed hardcoded paths, sealed dual-schema ENTER-SHA256-MANIFEST/2.0, and wired _extract_conn04b in enter-conjectures-grader (v95.0.0). |
| `DRIFT-90` | `SUITE_REV002C_IMMUNOMETABOLIC_ATLAS_PORTABILITY_MANIFEST_AND_GRADER_INTEGRATION` | Suite REV002C v1.0.0 (41 Studies: REV002Cv0 + REV002CvA-REV002CvAN, src/enter_conjectures/suite_rev002c/, results/REV002C/SHA256_MANIFEST_REV002C.json) | **RESOLVED** | Scrubbed hardcoded paths, sealed dual-schema ENTER-SHA256-MANIFEST/2.0, and wired _extract_rev002c in enter-conjectures-grader (v96.0.0). |
| `DRIFT-91` | `SUITE_REV001D_79STUDY_NOC_ATLAS_PORTABILITY_MANIFEST_AND_GRADER_INTEGRATION` | Suite REV001D v1.0.0 (79 Studies: REV001Dv0 + REV001DvA-REV001DvBZ, src/enter_conjectures/suite_rev001d/, results/REV001D/SHA256_MANIFEST_REV001D.json) | **RESOLVED** | Scrubbed hardcoded paths, sealed dual-schema ENTER-SHA256-MANIFEST/2.0, and wired _extract_rev001d in enter-conjectures-grader (v97.0.0). |
| `DRIFT-92` | `SUITE_CONN05B_7Q22_XCI_TPEOLD_PORTABILITY_MANIFEST_AND_GRADER_INTEGRATION` | Suite CONN05B v1.0.0 (CONN05Bv0 + CONN05BvA-CONN05BvH, src/enter_conjectures/suite_conn05b/, results/CONN05B/SHA256_MANIFEST_CONN05B.json) | **RESOLVED** | Replaced all 13 hardcoded /tmp/ paths with env-configurable defaults, sealed 45 files under ENTER-SHA256-MANIFEST/2.0, and wired _extract_conn05b in enter-conjectures-grader (v98.0.0). |
| `DRIFT-93` | `SUITE_CONN06B_FIREWALL_ANCESTRY_KIS20_PIPELINE_RESTORATION_AND_GRADER_INTEGRATION` | Suite CONN06B v1.0.0 (CONN06Bv0 + CONN06BvA-CONN06BvH, src/enter_conjectures/suite_conn06b/, src/enter_conjectures_grader/, src/enter_connections/, results/CONN06B/SHA256_MANIFEST_CONN06B.json) | **RESOLVED** | Extracted and hardened 7 modules in src/enter_conjectures/suite_conn06b/, scrubbed Programme_CONN06B_9Studies.ipynb, upgraded claims to ENTER-KIS 2.0, sealed dual-schema ENTER-SHA256-MANIFEST/2.0 (42 files), restored CONN02B-CONN05B/REV002C/REV001D and added _extract_conn06b + DRIFT-87..DRIFT-93 in enter-conjectures-grader v2.83.0 (1,902 studies / 90 suites), and upgraded enter-connections to v2.0.0 (ENTER-KIS 2.0). |
| `DRIFT-94` | `SUITE_CONN01B_R2_WAVE3_ORAI1_FINEMAP_AORTA_SCRNA_FAERS_ROR_AND_PATH_HARDENING` | Suite CONN01B-R2 v2.0.0 (CONN01BvI, CONN01BvJ, CONN01BvK, CONN01BvH_R2; src/enter_conjectures/suite_conn01b_r2/, results/CONN01B_R2/SHA256_MANIFEST_CONN01B_R2.json) | **RESOLVED** | Ported and hardened 8 modules in src/enter_conjectures/suite_conn01b_r2/ (parents[3] root fix + repo-local results/CONN01B_R2 defaults), added studies/CONN01B_R2_run_suite.py (--verify/--summary), extended _extract_conn01b with CONN01BvI/vJ/vK/vH_R2, and logged DRIFT-94 in enter-conjectures-grader v2.84.0 (v100.0.0, 1,906 studies / 90 suites). |
| `DRIFT-95` | `SUITE_CONN01C_SENESCENCE_SOCE_SIMPSON_FIREWALL_PORTABILITY_AND_GRADER_INTEGRATION` | Suite CONN01C-R1 v1.0.0 (CONN01Cv0 + CONN01CvA-CONN01CvH; src/enter_conjectures/suite_conn01c/, notebooks/Programme_CONN01C_9Studies.ipynb, results/CONN01C/SHA256_MANIFEST_CONN01C.json) | **RESOLVED** | Scrubbed all 25 hardcoded /tmp/ paths across src/enter_conjectures/suite_conn01c/ and notebooks/Programme_CONN01C_9Studies.ipynb, upgraded 8 claims to ENTER-KIS 2.0 (CONN01C_enter_connections_claims.jsonl), resealed 41 artifacts under dual-schema ENTER-SHA256-MANIFEST/2.0, added studies/CONN01C_run_suite.py (--verify/--summary), wired _extract_conn01c and DRIFT-95 in enter-conjectures-grader v2.85.0 (v101.0.0, 1,915 studies / 91 suites). |
| `DRIFT-96` | `SUITE_CONN02C_NEUROIMMUNE_SPLICING_ASSERT_FIX_PORTABILITY_AND_GRADER_INTEGRATION` | Suite CONN02C-R1 v1.0.0 (CONN02Cv0 + CONN02CvA-CONN02CvH; src/enter_conjectures/suite_conn02c/, notebooks/Programme_CONN02C_9Studies.ipynb, results/CONN02C/SHA256_MANIFEST_CONN02C.json) | **RESOLVED** | Replaced bare assert in stage1_v0_vA_vB_vC.py with explicit RuntimeError guard, scrubbed all 25 hardcoded /tmp/ paths across src/enter_conjectures/suite_conn02c/ and notebooks/Programme_CONN02C_9Studies.ipynb, upgraded 8 claims to ENTER-KIS 2.0 (CONN02C_enter_connections_claims.jsonl), resealed 43 artifacts under dual-schema ENTER-SHA256-MANIFEST/2.0, added studies/CONN02C_run_suite.py (--verify/--summary), and wired _extract_conn02c + DRIFT-96 in enter-conjectures-grader v2.86.0 (v102.0.0, 1,924 studies / 92 suites). |
| `DRIFT-97` | `SUITE_CONN03C_BRIDGE006_ERAD_KYNURENINE_ASSERT_FIX_PORTABILITY_AND_GRADER_INTEGRATION` | Suite CONN03C-R1 v1.0.0 (CONN03Cv0 + CONN03CvA-CONN03CvH; src/enter_conjectures/suite_conn03c/, notebooks/Programme_CONN03C_9Studies.ipynb, results/CONN03C/SHA256_MANIFEST_CONN03C.json) | **RESOLVED** | Replaced bare assert in stage1_v0_vA_vB_vC.py with explicit RuntimeError guard, scrubbed all 23 hardcoded /tmp/ paths across src/enter_conjectures/suite_conn03c/ and notebooks/Programme_CONN03C_9Studies.ipynb, upgraded 8 claims to ENTER-KIS 2.0 (CONN03C_enter_connections_claims.jsonl), resealed 42 artifacts under dual-schema ENTER-SHA256-MANIFEST/2.0, added studies/CONN03C_run_suite.py (--verify/--summary), and wired _extract_conn03c + DRIFT-97 in enter-conjectures-grader v2.87.0 (v103.0.0, 1,933 studies / 93 suites). |
| `DRIFT-98` | `SUITE_CONN04C_BRIDGE007_HIV_CANCER_CNS_ASSERT_FIX_PORTABILITY_AND_GRADER_INTEGRATION` | Suite CONN04C-R1 v1.0.0 (CONN04Cv0 + CONN04CvA-CONN04CvH; src/enter_conjectures/suite_conn04c/, notebooks/Programme_CONN04C_9Studies.ipynb, results/CONN04C/SHA256_MANIFEST_CONN04C.json) | **RESOLVED** | Retain Suite CONN04C-R1 (9/9 S1_GOLD x A+) as canonical Wave-3 BRIDGE-007 HIV-Cancer-CNS, 1000G AFR LD portability & HYP-EC-0024/0025 closure baseline. |
| `DRIFT-99` | `SUITE_CONN05C_5ANCESTRY_LD_RESCUE_TENSION_CLOSURE_PORTABILITY_AND_GRADER_INTEGRATION` | Suite CONN05C-R1 v1.0.0 (CONN05Cv0 + CONN05CvA-CONN05CvH; src/enter_conjectures/suite_conn05c/, notebooks/Programme_CONN05C_9Studies.ipynb, results/CONN05C/SHA256_MANIFEST_CONN05C.json) | **RESOLVED** | Retain Suite CONN05C-R1 (9/9 S1_GOLD x A+) as canonical Wave-3 5-ancestry LD fine-mapping rescue, 4-tension ENTER-KIS 2.0 closure & LINK-10 firewall baseline. |
| `DRIFT-100` | `SUITE_CONN06C_WAVE3_CAPSTONE_161STUDY_MASTER_RELEASE_PATH_SCRUB_AND_GRADER_INTEGRATION` | Capstone Suite CONN06C-R1 v1.0.0 (CONN06Cv0 + CONN06CvA-CONN06CvH; src/enter_conjectures/suite_conn06c/, notebooks/Programme_CONN06C_9Studies.ipynb, results/CONN06C/SHA256_MANIFEST_CONN06C.json) | **RESOLVED** | Retain Capstone Suite CONN06C-R1 (9/9 S1_GOLD x A+) as canonical Wave-3 18-suite / 161-study Programme EC-2026 Master Release baseline. |
| `DRIFT-101` | `SUITE_CONN07A_25STUDY_PROSPECTIVE_LINEAGE_SPATIAL_FALSIFICATION_PATH_SCRUB_AND_GRADER_INTEGRATION` | Suite CONN07A-R1 v1.0.0 (CONN07AvA-CONN07AvY, 25 studies; src/enter_conn07a/, configs/CONN07A/, studies/CONN07A/, notebooks/Programme_CONN07A_25Studies.ipynb, results/CONN07A/SHA256_MANIFEST_CONN07A.json) | **RESOLVED** | Retain Suite CONN07A-R1 (25/25 S1_GOLD: 13 A+, 9 A/context, 3 D/refuted) as canonical prospective lineage & spatial falsification baseline. |
| `DRIFT-102` | `SUITE_REV001E_25STUDY_FORENSIC_REFIT_PATH_SCRUB_AND_SCHEMA_DRIVEN_GRADER_INTEGRATION` | Suite REV001E-R1 v1.0.0 (REV001Ev0 + REV001EvA-REV001EvX, 25 studies across 7 tracks; src/suite_rev001e/, notebooks/Programme_REV001E_25Studies.ipynb, results/REV001E/SHA256_MANIFEST_REV001E.json) | **RESOLVED** | Retain Suite REV001E-R1 (25/25 S1_GOLD: 13 A+ / 12 D) under schema-driven DRIFT-97 grading with zero grade inflation. |
| `DRIFT-103` | `SUITE_RDRUGN_21STUDY_MULTIOMIC_COLAB_PATH_SCRUB_AND_GRADER_INTEGRATION` | Suite rDrugN_R1 v1.0.0 (rDrugN000-rDrugN020, 21 studies across Preflight + Tracks A-F; src/rdrugn_suite/, notebooks/rDrugN000_rDrugN020_EnterGenomics_Suite.ipynb, results/rDrugN/SHA256_MANIFEST_rDrugN.json) | **RESOLVED** | Retain Suite rDrugN_R1 (21/21 S1_GOLD: 18 A+ / 3 D) with explicit preservation of the 3 falsification/null boundaries (rDrugN009, rDrugN010, rDrugN017). |
| `DRIFT-104` | `SUITE_109F_25STUDY_HIV_RESILIENCE_PATH_SCRUB_ASSERT_FIX_AND_GRADER_INTEGRATION` | Suite 109F-R2 v2.0.0 (109Fv0 + 109FvA-109FvX, 25 studies across Tracks 0-6; src/suite_109f/, notebooks/Programme_109F_25Studies.ipynb, results/109F/SHA256_MANIFEST_109F.json) | **RESOLVED** | Crosses the 100-suite milestone (2,056 studies) with full -O dual-mode safety, portable path resolution, grounded D grading for 109FvN (327K-CpG NAD+ depletion bounded null) and 109FvP (83.72% Huber-IRLS proliferation confounding), and typed bot_MISS provenance on 109FvG/109FvI/109FvQ without zero-imputation. |
| `DRIFT-105` | `SUITE_RSUP_48STUDY_UNIFIED_R2_SYNTAX_PATH_SCRUB_AND_GRADER_INTEGRATION` | Suite rSup (rSup_ALL_R2 v2.0.0, rSup001-rSup048, 48 unified studies across Waves 1-3; src/suite_rsup/, notebooks/rSup001_rSup048_EnterGenomics_Unified_R2_Suite.ipynb, results/rSup/SHA256_MANIFEST_rSup.json) | **RESOLVED** | Integrates Suite rSup as the 101st suite (2,104 total studies) with full compile-checked Python 3 / -O safety, portable environment-variable path resolution, optional enter-genomics test guards in tests/rSup/test_rsup_all_r2_invariants.py, and 48/48 S1_GOLD x A+ grading. |
| `DRIFT-106` | `SUITE_RBH_61STUDY_UNIFIED_R3_ASSERT_PATH_SCRUB_AND_GRADER_INTEGRATION` | Suite rBH (rBH-ALL-R3 v3.0.0, rBH000-rBH060, 61 unified studies across Waves 0-4; src/suite_rbh/, notebooks/rBH000_rBH060_R3_EnterGenomics_Suite.ipynb, results/rBH/SHA256_MANIFEST_rBH.json) | **RESOLVED** | Integrates Suite rBH as the 102nd suite (2,165 total studies) with full -O dual-mode safety (34 bare asserts replaced with _check()/RuntimeError), portable environment-variable path resolution, optional enter-genomics/online test guards in tests/rBH/test_rbh_all_r3_suite.py, and 61/61 S1_GOLD x A+ grading. |
| `DRIFT-107` | `SUITE_RDRUGN_R2_WAVE2_8STUDY_EXTENSION_CACHE_STRIP_PATH_SCRUB_AND_GRADER_INTEGRATION` | Suite rDrugN Wave-2 (rDrugN_R2 v2.0.0, rDrugN021-rDrugN028 extending rDrugN000-rDrugN020 -> 29 unified studies; src/rdrugn2_suite/, notebooks/rDrugN021_rDrugN028_EnterGenomics_Suite.ipynb, results/rDrugN/SHA256_MANIFEST_rDrugN.json) | **RESOLVED** | Extends Suite rDrugN in-place from 21 to 29 studies (2,173 total studies across 102 suites) with stripped .pytest_cache, zero path leaks, -O-safe tests/rDrugN/test_rdrugn2_suite.py, and grounded S1_GOLD x D bounded-null adjudication on rDrugN022. |
| `DRIFT-108` | `SUITE_RNUTR_100STUDY_ASSERT_UNLIFT_ROUNDING_AND_EMPIRICAL_GRADING_INTEGRATION` | Suite rNutr (rNutr_R1 v1.0.0, rNutr001-rNutr100, 100 nutrition & genomics studies across 10 tracks; src/suite_rnutr/, notebooks/rNutr_R1_001_100_Pipeline.ipynb, results/rNutr/SHA256_MANIFEST_rNutr_R1.json) | **RESOLVED** | Integrates Suite rNutr as the 103rd suite (2,273 total studies) with full -O dual-mode safety, portable env-var paths, strict anti-inflation empirical grading (29 A+ / 15 B / 14 C / 42 D vs incoming 100/100 A+), and transparent logging of the 19 historical _unlift coloc/MR records without synthetic imputation. |
| `DRIFT-109` | `SUITE_RONC_21STUDY_TRI_SCHEMA_MANIFEST_KIS2_NORMALIZATION_AND_GRADER_INTEGRATION` | Suite rOnc (rOnc_R1 v1.0.0, rOnc000-rOnc020, 21 live multi-omic oncology studies across Preflight + Tracks A-E; src/ronc_suite/, notebooks/rOnc000_rOnc020_EnterGenomics_Suite.ipynb, results/rOnc/SHA256_MANIFEST_rOnc.json) | **RESOLVED** | Integrates Suite rOnc as the 104th suite (2,294 total studies) with tri-schema SHA-256 sealing, normalized ENTER-KIS 2.0 claims, dual-mode -O-safe tests, and preserved decoupled grading (21 S1_GOLD: 15 A+ / 3 A / 1 B / 2 D). |
