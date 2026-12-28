> **Repository Integration & DRIFT-133 Reconciliation (`enter-conjectures v139.0.0`, `enter-conjectures-grader v2.123.0`):** Integrated into `enter-conjectures v139.0.0` (*Molecular Resilience Atlas 81.0*, **3,962** studies across **142** suites; **400** integrated `jMolPSY` studies: Wave 1 `001`–`100` + Waves 3–5 `201`–`500`; Wave 2 `101`–`200` not yet attached). Path leaks and bare asserts scrubbed, schemas harmonized (`rigor_tier: S1_GOLD`), and CV/capstone governance studies decoupled to `Tier A`.

# Programme EC-2026 Wave 5 (`jMolPSY_R5`): Detailed Execution Summary (`jMolPSY401`–`jMolPSY500` & 500-Study Grand Unified Meta-Atlas)

**Suite:** `jMolPSY_R5` (`ECW5_001`–`ECW5_100` / `jMolPSY401`–`jMolPSY500`)  
**Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6` (`100%` open-access public data, `0` controlled-access files, `0` synthetic observations, `BAR_INCREMENT = 0`, `bot_MISS != 0.0`)  
**Algorithmic Stack:** All `11/11` [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`v0.10.0`) packages + [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`, `9/9` `ALGORITHM_CONTRACTS` verified) inspired by [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v137.0.0`).

## 1. Executive Headline Metrics (Wave 5 & 500-Study Grand Unified Meta-Atlas)

| Metric | Wave 5 (`jMolPSY401`–`500`) | Grand 5-Wave Meta-Atlas (`jMolPSY001`–`500`) |
| :--- | :---: | :---: |
| **Total Studies Executed** | `100 / 100` (`100% S1_GOLD`) | **`500 / 500`** (`100% S1_GOLD`, `50` Orthogonal Tracks) |
| **Empirical Finding Tiers (`401`–`499` / Cumulative)** | `A+`: **82** · `A`: **8** · `B`: **0** · `D`: **9/99** (`9.1%`) | Cumulative Tier `D`: **`54/495`** (`10.9%`) |
| **Mean Rigor / Mean Priority** | `98.59` / `93.77` | Capstone `jMolPSY500`: Rigor `99.3` / Priority `97.8` |
| **5-Wave `LOWO-CV` (`jMolPSY499`, `n = 494`)** | — | **`AUROC = 0.8779`** (`95% CI 0.8225–0.9229`) · **`Brier = 0.07154`** · `ECE = 0.01998` |
| **50-Track `LOTO-CV` (`jMolPSY499`, `n = 494`)** | — | **`AUROC = 0.8783`** (`95% CI 0.826–0.9223`) · **`Brier = 0.07148`** · `ECE = 0.01195` |
| **Live Open-Access Public Files Sealed** | `8` new Wave-5 files (`SHA-256`) | **`53`** cumulative sealed public files |
| **Zero-Imputation & Dual-Mode `pytest`** | `0` zero-imputations · `4/4` PASS | `100%` RFC-8259 JSON · `SHA256_MANIFEST.json` (`106` files) |

## 2. Live Open-Access Public Data Acquisition (`8` New Wave-5 Sealed Files)

1. **Ensembl REST API (GRCh38):** `404/405` (`99.8%`) Wave-5 genes resolved (`1` tracked strictly as `bot_MISS`).
2. **Open Targets Platform GraphQL (+ gnomAD LOEUF + SM/AB Tractability):** `403/405` (`99.5%`) genes resolved (`2` tracked strictly as `bot_MISS`).
3. **STRING v12.5 Human PPI Network:** `1,943` unique live protein–protein interaction edges across the 405-gene Wave-5 universe.
4. **ChEMBL v35:** `20/20` (`100%`) Wave-5 small-molecule drugs and biologics resolved (`naltrexone`, `valbenazine`, `semaglutide`, `rimegepant`, `erenumab`, `ocrelizumab`, `tolebrutinib`, `dasatinib`, `navitoclax`, `lecanemab`, `donanemab`, `nusinersen`, `tofersen`, etc.).
5. **AlphaFold DB v4:** `20/20` (`100%`) target 3D structural profiles resolved.
6. **ClinicalTrials.gov API v2:** `12/12` (`100%`) live translational query portfolios resolved (kappa-opioid anhedonia, `GLP-1` addiction, `suzetrigine` `Nav1.8`, `CGRP`, `tanezumab`, low-dose `IL-2`, `BTK` in MS, `D+Q` senolytics, `lecanemab` `ARIA`, CNS `ASO`s, `AAV9`, and `iPSC` cell therapies).
7. **RCSB PDB Search API:** `9/10` structural counts resolved (`1` preserved strictly as `bot_MISS`).
8. **OpenFDA FAERS:** `7/8` drug–event safety pairs resolved live (`1` preserved strictly as `bot_MISS`, zero imputation).

## 3. Track-by-Track Wave-5 Outcomes (`jMolPSY401`–`jMolPSY500`)

| Track | Studies | Tier `A+` | Tier `A` | Tier `B` | Tier `D` (Falsified) | Mean Rigor | Mean Priority |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Track 1 (T41): Substance Use, Endocannabinoids & Opioid-Reward Genomics** | `jMolPSY401`–`410` | 8 | 1 | 0 | 1 | 98.40 | 93.25 |
| **Track 2 (T42): Pain, Nociception, Migraine (CGRP) & Interoception** | `jMolPSY411`–`420` | 7 | 2 | 0 | 1 | 98.52 | 93.34 |
| **Track 3 (T43): Neurodevelopment, Cortical Organoids & Pediatric Epilepsy** | `jMolPSY421`–`430` | 9 | 0 | 0 | 1 | 98.82 | 93.95 |
| **Track 4 (T44): Sensory Systems (Auditory/Visual/Olfactory) & Dementia** | `jMolPSY431`–`440` | 7 | 2 | 0 | 1 | 98.51 | 93.47 |
| **Track 5 (T45): Adaptive Immunity (T/B Cells, HLA) & Autoimmune-Psychiatry** | `jMolPSY441`–`450` | 9 | 0 | 0 | 1 | 98.78 | 93.94 |
| **Track 6 (T46): Cellular Senescence (SASP), Telomeres & Neuro-Gerontology** | `jMolPSY451`–`460` | 9 | 0 | 0 | 1 | 98.74 | 94.03 |
| **Track 7 (T47): Lipidomics, Brain Cholesterol (CYP46A1), Ceramides & LDAM** | `jMolPSY461`–`470` | 9 | 0 | 0 | 1 | 98.23 | 93.92 |
| **Track 8 (T48): Environmental Toxicogenomics, Heavy Metals & GxE** | `jMolPSY471`–`480` | 7 | 2 | 0 | 1 | 98.67 | 93.41 |
| **Track 9 (T49): Biologics, mAbs, AAV, ASO/siRNA & BBB Shuttles** | `jMolPSY481`–`490` | 8 | 1 | 0 | 1 | 98.65 | 93.78 |
| **Track 10 (T50): Foundation Models, Drift Audits & 500-Study Grand Capstone** | `jMolPSY491`–`500` | 10 | 0 | 0 | 0 | 98.60 | 94.63 |

## 4. Quarantined Tier `D` Epistemic Firewalls (`Wave 5`)

| Study ID | Plan ID | Falsification / Firewall Verdict | Genes Audited |
| :--- | :--- | :--- | :--- |
| `jMolPSY409` | `ECW5_009` | `FALSIFIED_OPRM1_CANDIDATE_AND_ALCOHOL_COLLIDER_BIAS` | `OPRM1, ADH1B` |
| `jMolPSY419` | `ECW5_019` | `FALSIFIED_FAAH_BIA102474_OFFTARGET_PNPLA6_SAFETY_FIREWALL` | `FAAH, PNPLA6, ABHD6, ABHD11` |
| `jMolPSY429` | `ECW5_029` | `FALSIFIED_ORGANOID_GLYCOLYSIS_ERSTRESS_CULTURE_ARTIFACT` | `PGK1, LDHA, ENO1, ARCN1, GORASP2, VEGFA` |
| `jMolPSY439` | `ECW5_039` | `FALSIFIED_SENSORY_DEMENTIA_REVERSE_CAUSATION_FIREWALL` | `APOE` |
| `jMolPSY449` | `ECW5_049` | `FALSIFIED_MHC_LONG_RANGE_LD_CONFOUNDED_MR_FIREWALL` | `HLA-DRB1, IL2RA, BTK, OAS1` |
| `jMolPSY459` | `ECW5_059` | `FALSIFIED_LTL_TISSUE_MISMATCH_AND_BLOOD_CONFOUNDING` | `CDKN2A, TERT, GDF15, MTOR` |
| `jMolPSY469` | `ECW5_069` | `FALSIFIED_STATIN_COGNITIVE_OBSERVATIONAL_CONFOUNDING` | `HMGCR` |
| `jMolPSY479` | `ECW5_079` | `FALSIFIED_CTD_LITERATURE_CURATION_ASCERTAINMENT_BIAS` | `TP53, TNF, IL6, VEGFA` |
| `jMolPSY489` | `ECW5_089` | `FALSIFIED_AAV_DRG_HEPATOTOXICITY_AND_ARIA_EXCLUSION_GATE` | `C3, C5, APOE` |

## 5. Complete 100-Study Wave-5 Ledger (`jMolPSY401`–`jMolPSY500`)

| Study | Plan | Global Track | Tier | Rigor | Priority | Max OT | Min LOEUF | PPI | Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `jMolPSY401` | `ECW5_001` | T41 | **A+** | 98.9 | 93.73 | 0.7879 | 0.6779 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY402` | `ECW5_002` | T41 | **A+** | 98.9 | 93.71 | 0.7842 | 0.168 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY403` | `ECW5_003` | T41 | **A+** | 98.9 | 93.42 | 0.7371 | 0.7853 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY404` | `ECW5_004` | T41 | **A+** | 98.9 | 93.8 | 0.8 | 0.3537 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY405` | `ECW5_005` | T41 | **A+** | 98.1 | 93.49 | 0.749 | 0.3798 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY406` | `ECW5_006` | T41 | **A+** | 98.9 | 93.49 | 0.749 | 0.3798 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY407` | `ECW5_007` | T41 | **A+** | 97.7 | 93.61 | 0.7687 | 0.628 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY408` | `ECW5_008` | T41 | **A+** | 98.5 | 93.49 | 0.7482 | 0.3537 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY409` | `ECW5_009` | T41 | **D** | 97.2 | 92.16 | 0.6935 | 1.1435 | 0 | `FALSIFIED_OPRM1_CANDIDATE_AND_ALCOHOL_COLLIDER_BIAS` |
| `jMolPSY410` | `ECW5_010` | T41 | **A** | 98.0 | 91.61 | 0.7687 | 0.628 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY411` | `ECW5_011` | T42 | **A+** | 98.5 | 94.26 | 0.8773 | 0.1067 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY412` | `ECW5_012` | T42 | **A+** | 98.9 | 93.28 | 0.7138 | 0.1189 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY413` | `ECW5_013` | T42 | **A** | 98.0 | 91.8 | 0.8 | 0.3294 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY414` | `ECW5_014` | T42 | **A+** | 98.9 | 93.91 | 0.8185 | 0.4769 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY415` | `ECW5_015` | T42 | **A+** | 97.7 | 94.14 | 0.8568 | 0.7158 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY416` | `ECW5_016` | T42 | **A+** | 98.5 | 93.42 | 0.7375 | 0.3136 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY417` | `ECW5_017` | T42 | **A+** | 98.9 | 94.14 | 0.8571 | 0.4058 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY418` | `ECW5_018` | T42 | **A+** | 98.9 | 93.71 | 0.7858 | 0.166 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY419` | `ECW5_019` | T42 | **D** | 98.5 | 92.86 | 0.8106 | 0.8033 | 3 | `FALSIFIED_FAAH_BIA102474_OFFTARGET_PNPLA6_SAFETY_FIREWALL` |
| `jMolPSY420` | `ECW5_020` | T42 | **A** | 98.4 | 91.86 | 0.8106 | 0.6166 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY421` | `ECW5_021` | T43 | **A+** | 98.9 | 94.04 | 0.8396 | 0.0704 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY422` | `ECW5_022` | T43 | **A+** | 98.9 | 94.16 | 0.8604 | 0.2167 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY423` | `ECW5_023` | T43 | **A+** | 98.9 | 93.95 | 0.8256 | 0.2051 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY424` | `ECW5_024` | T43 | **A+** | 98.9 | 94.29 | 0.882 | 0.0987 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY425` | `ECW5_025` | T43 | **A+** | 98.5 | 94.26 | 0.8773 | 0.0944 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY426` | `ECW5_026` | T43 | **A+** | 98.9 | 93.72 | 0.787 | 0.2574 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY427` | `ECW5_027` | T43 | **A+** | 98.9 | 94.09 | 0.848 | 0.0944 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY428` | `ECW5_028` | T43 | **A+** | 98.9 | 93.79 | 0.7986 | 0.312 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY429` | `ECW5_029` | T43 | **D** | 98.9 | 92.94 | 0.8229 | 0.174 | 3 | `FALSIFIED_ORGANOID_GLYCOLYSIS_ERSTRESS_CULTURE_ARTIFACT` |
| `jMolPSY430` | `ECW5_030` | T43 | **A+** | 98.5 | 94.26 | 0.8773 | 0.0944 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY431` | `ECW5_031` | T44 | **A+** | 98.9 | 94.01 | 0.8357 | 0.4759 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY432` | `ECW5_032` | T44 | **A+** | 98.9 | 93.82 | 0.804 | 0.4522 | 8 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY433` | `ECW5_033` | T44 | **A+** | 98.9 | 94.09 | 0.8486 | 0.2006 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY434` | `ECW5_034` | T44 | **A** | 98.0 | 92.0 | 0.8334 | 0.3036 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY435` | `ECW5_035` | T44 | **A+** | 98.9 | 94.09 | 0.8483 | 0.6837 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY436` | `ECW5_036` | T44 | **A+** | 98.9 | 93.97 | 0.8281 | 0.3756 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY437` | `ECW5_037` | T44 | **A+** | 98.9 | 94.04 | 0.8397 | 0.6571 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY438` | `ECW5_038` | T44 | **A+** | 98.9 | 94.03 | 0.839 | 0.3287 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY439` | `ECW5_039` | T44 | **D** | 96.8 | 92.82 | 0.8035 | 1.2949 | 0 | `FALSIFIED_SENSORY_DEMENTIA_REVERSE_CAUSATION_FIREWALL` |
| `jMolPSY440` | `ECW5_040` | T44 | **A** | 98.0 | 91.88 | 0.8125 | 0.4522 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY441` | `ECW5_041` | T45 | **A+** | 98.9 | 93.89 | 0.8155 | 0.2565 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY442` | `ECW5_042` | T45 | **A+** | 98.9 | 93.8 | 0.7994 | 0.381 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY443` | `ECW5_043` | T45 | **A+** | 98.9 | 94.12 | 0.8529 | 0.3374 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY444` | `ECW5_044` | T45 | **A+** | 98.5 | 94.14 | 0.857 | 0.1831 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY445` | `ECW5_045` | T45 | **A+** | 98.9 | 94.0 | 0.8339 | 0.2238 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY446` | `ECW5_046` | T45 | **A+** | 98.9 | 94.14 | 0.857 | 0.1831 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY447` | `ECW5_047` | T45 | **A+** | 98.9 | 93.96 | 0.8274 | 0.7192 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY448` | `ECW5_048` | T45 | **A+** | 98.9 | 94.05 | 0.8411 | 0.302 | 12 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY449` | `ECW5_049` | T45 | **D** | 98.5 | 93.14 | 0.857 | 0.1831 | 1 | `FALSIFIED_MHC_LONG_RANGE_LD_CONFOUNDED_MR_FIREWALL` |
| `jMolPSY450` | `ECW5_050` | T45 | **A+** | 98.5 | 94.14 | 0.857 | 0.1831 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY451` | `ECW5_051` | T46 | **A+** | 98.9 | 94.26 | 0.8763 | 0.4184 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY452` | `ECW5_052` | T46 | **A+** | 98.9 | 94.15 | 0.8583 | 0.4484 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY453` | `ECW5_053` | T46 | **A+** | 98.9 | 94.33 | 0.8889 | 0.2365 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY454` | `ECW5_054` | T46 | **A+** | 98.9 | 94.16 | 0.8604 | 0.2238 | 8 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY455` | `ECW5_055` | T46 | **A+** | 98.1 | 94.16 | 0.86 | 0.2357 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY456` | `ECW5_056` | T46 | **A+** | 98.5 | 93.89 | 0.8155 | 0.1555 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY457` | `ECW5_057` | T46 | **A+** | 98.9 | 94.09 | 0.8486 | 0.0918 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY458` | `ECW5_058` | T46 | **A+** | 98.9 | 93.97 | 0.8288 | 0.178 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY459` | `ECW5_059` | T46 | **D** | 98.5 | 93.15 | 0.8583 | 0.267 | 1 | `FALSIFIED_LTL_TISSUE_MISMATCH_AND_BLOOD_CONFOUNDING` |
| `jMolPSY460` | `ECW5_060` | T46 | **A+** | 98.9 | 94.09 | 0.8487 | 0.1555 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY461` | `ECW5_061` | T47 | **A+** | 98.9 | 94.26 | 0.8769 | 0.1189 | 19 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY462` | `ECW5_062` | T47 | **A+** | 96.8 | 93.82 | 0.8035 | 1.2949 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY463` | `ECW5_063` | T47 | **A+** | 96.8 | 93.82 | 0.8035 | 1.2949 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY464` | `ECW5_064` | T47 | **A+** | 98.9 | 94.15 | 0.8582 | 0.681 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY465` | `ECW5_065` | T47 | **A+** | 98.9 | 94.28 | 0.88 | 0.2967 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY466` | `ECW5_066` | T47 | **A+** | 98.5 | 94.13 | 0.8557 | 0.433 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY467` | `ECW5_067` | T47 | **A+** | 98.9 | 94.18 | 0.8635 | 0.1829 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY468` | `ECW5_068` | T47 | **A+** | 98.9 | 93.94 | 0.823 | 0.5408 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY469` | `ECW5_069` | T47 | **D** | 96.8 | 92.49 | 0.7488 | 0.433 | 0 | `FALSIFIED_STATIN_COGNITIVE_OBSERVATIONAL_CONFOUNDING` |
| `jMolPSY470` | `ECW5_070` | T47 | **A+** | 98.9 | 94.15 | 0.8582 | 0.359 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY471` | `ECW5_071` | T48 | **A+** | 98.9 | 93.96 | 0.8263 | 0.3873 | 12 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY472` | `ECW5_072` | T48 | **A+** | 98.9 | 93.8 | 0.8 | 0.4993 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY473` | `ECW5_073` | T48 | **A+** | 98.9 | 94.02 | 0.8372 | 0.5177 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY474` | `ECW5_074` | T48 | **A+** | 98.9 | 94.17 | 0.861 | 0.2679 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY475` | `ECW5_075` | T48 | **A+** | 98.9 | 94.05 | 0.842 | 0.4993 | 23 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY476` | `ECW5_076` | T48 | **A** | 98.0 | 91.59 | 0.7657 | 0.5753 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY477` | `ECW5_077` | T48 | **A+** | 98.9 | 93.8 | 0.8 | 0.2855 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY478` | `ECW5_078` | T48 | **A+** | 98.9 | 93.66 | 0.7766 | 0.115 | 11 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY479` | `ECW5_079` | T48 | **D** | 98.0 | 93.26 | 0.8763 | 0.4184 | 0 | `FALSIFIED_CTD_LITERATURE_CURATION_ASCERTAINMENT_BIAS` |
| `jMolPSY480` | `ECW5_080` | T48 | **A** | 98.4 | 91.8 | 0.8 | 0.5719 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY481` | `ECW5_081` | T49 | **A+** | 98.9 | 94.26 | 0.8769 | 0.1189 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY482` | `ECW5_082` | T49 | **A+** | 98.9 | 94.08 | 0.8475 | 0.2404 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY483` | `ECW5_083` | T49 | **A+** | 98.9 | 94.3 | 0.8831 | 0.1067 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY484` | `ECW5_084` | T49 | **A+** | 98.9 | 94.26 | 0.8769 | 0.2739 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY485` | `ECW5_085` | T49 | **A+** | 98.1 | 93.14 | 0.6908 | 0.5899 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY486` | `ECW5_086` | T49 | **A+** | 98.9 | 94.3 | 0.8831 | 0.1067 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY487` | `ECW5_087` | T49 | **A+** | 98.9 | 94.11 | 0.8509 | 0.094 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY488` | `ECW5_088` | T49 | **A+** | 98.9 | 94.26 | 0.8769 | 0.1189 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY489` | `ECW5_089` | T49 | **D** | 98.1 | 92.82 | 0.8035 | 0.5524 | 2 | `FALSIFIED_AAV_DRG_HEPATOTOXICITY_AND_ARIA_EXCLUSION_GATE` |
| `jMolPSY490` | `ECW5_090` | T49 | **A** | 98.0 | 92.3 | 0.8831 | 0.5408 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY491` | `ECW5_091` | T50 | **A+** | 98.9 | 94.03 | 0.8376 | 0.1244 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY492` | `ECW5_092` | T50 | **A+** | 98.5 | 94.04 | 0.8396 | 0.154 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY493` | `ECW5_093` | T50 | **A+** | 98.5 | 94.04 | 0.8396 | 0.154 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY494` | `ECW5_094` | T50 | **A+** | 98.5 | 94.04 | 0.8396 | 0.154 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY495` | `ECW5_095` | T50 | **A+** | 98.5 | 94.04 | 0.8396 | 0.154 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY496` | `ECW5_096` | T50 | **A+** | 98.5 | 94.04 | 0.8396 | 0.154 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY497` | `ECW5_097` | T50 | **A+** | 98.5 | 94.04 | 0.8396 | 0.154 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY498` | `ECW5_098` | T50 | **A+** | 97.6 | 93.32 | 0.7193 | 0.4591 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY499` | `ECW5_099` | T50 | **A+** | 99.2 | 96.9 | 0.8396 | 0.154 | 1 | `SUPPORTED_5WAVE_LOWO_50TRACK_LOTO_CALIBRATED` |
| `jMolPSY500` | `ECW5_100` | T50 | **A+** | 99.3 | 97.8 | 0.8396 | 0.154 | 1 | `GRAND_CAPSTONE_500_STUDY_META_ATLAS_SEALED` |
