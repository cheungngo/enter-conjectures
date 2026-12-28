> **Repository Integration & DRIFT-133 Reconciliation (`enter-conjectures v139.0.0`, `enter-conjectures-grader v2.123.0`):** Integrated into `enter-conjectures v139.0.0` (*Molecular Resilience Atlas 81.0*, **3,962** studies across **142** suites; **400** integrated `jMolPSY` studies: Wave 1 `001`–`100` + Waves 3–5 `201`–`500`; Wave 2 `101`–`200` not yet attached). Path leaks and bare asserts scrubbed, schemas harmonized (`rigor_tier: S1_GOLD`), and CV/capstone governance studies decoupled to `Tier A`.

# Programme EC-2026 Wave 4 (`jMolPSY_R4`): Detailed Execution Summary (`jMolPSY301`–`jMolPSY400` & 400-Study Unified Meta-Atlas)

**Suite:** `jMolPSY_R4` (`ECW4_001`–`ECW4_100` / `jMolPSY301`–`jMolPSY400`)  
**Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6` (`100%` open-access public data, `0` controlled-access files, `0` synthetic observations, `BAR_INCREMENT = 0`, `bot_MISS != 0.0`)  
**Algorithmic Stack:** All `11/11` [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`v0.10.0`) packages + [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`, `9/9` `ALGORITHM_CONTRACTS` verified) inspired by [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v137.0.0`).

## 1. Executive Headline Metrics (Wave 4 & Unified 400-Study Meta-Atlas)

| Metric | Wave 4 (`jMolPSY301`–`400`) | Unified 4-Wave Atlas (`jMolPSY001`–`400`) |
| :--- | :---: | :---: |
| **Total Studies Executed** | `100 / 100` (`100% S1_GOLD`) | **`400 / 400`** (`100% S1_GOLD`) |
| **Empirical Finding Tiers (`301`–`399` / Cumulative)** | `A+`: **78** · `A`: **12** · `B`: **0** · `D`: **9/99** (`9.1%`) | Cumulative Tier `D`: **`45/396`** (`11.4%`) |
| **Mean Rigor / Mean Priority** | `98.35` / `93.42` | Capstone `jMolPSY400`: Rigor `99.2` / Priority `97.4` |
| **4-Wave `LOWO-CV` (`jMolPSY399`, `n = 395`)** | — | **`AUROC = 0.8587`** · **`Brier = 0.07843`** · `ECE = 0.02066` |
| **40-Track `LOTO-CV` (`jMolPSY399`, `n = 395`)** | — | **`AUROC = 0.8547`** · **`Brier = 0.07874`** · `ECE = 0.01591` |
| **Live Open-Access Public Files Sealed** | `10` new Wave-4 files (`SHA-256`) | **`45`** cumulative sealed public files |
| **Zero-Imputation & Dual-Mode `pytest`** | `0` zero-imputations · `4/4` PASS | `100%` RFC-8259 JSON · `SHA256_MANIFEST.json` (`106` files) |

## 2. Live Open-Access Public Data Acquisition (`10` New Sealed Files)

1. **Ensembl REST API (GRCh38):** `268/268` (`100%`) curated Wave-4 genes resolved to canonical `ENSG` IDs and genomic coordinates.
2. **Open Targets Platform GraphQL (+ gnomAD LOEUF + Tractability):** `268/268` (`100%`) genes resolved with live genetic-association scores, `LOEUF` constraint, and small-molecule tractability.
3. **STRING v12.5 Human PPI Network:** `1,582` unique live protein–protein interaction edges across the 268-gene Wave-4 universe.
4. **ChEMBL v35:** `20/20` (`100%`) Wave-4 CNS, neuro-oncology, longevity, and safety drugs resolved (`perampanel`, `vorasidenib`, `clemastine`, `rapamycin`, `zuranolone`, `suvorexant`, `risperidone`, `clozapine`, etc.).
5. **AlphaFold DB v4:** `20/20` (`100%`) target 3D structural profiles (`pLDDT` and high-confidence fractions) resolved.
6. **RCSB PDB Search API:** `12/12` (`100%`) live experimental cryo-EM / X-ray structural counts resolved for Track 1–2 biophysics targets.
7. **ClinicalTrials.gov API v2:** `12/12` (`100%`) live translational query portfolios resolved across glioma–neuron synapses, `IDH1` `vorasidenib`, `clemastine` remyelination, `KCNQ2`, `zuranolone`, `orexin`, `rapamycin`/`metformin`, thyroid–depression, `PCOS`, `chemobrain`, `GRIN2A`, and `CHIP`.
8. **CPIC REST API:** `132` live actionable pharmacogenes resolved (`CYP2D6`, `CYP2C19`, `HLA-B`, `HLA-A`, `SLCO1B1`, `ABCG2`, etc.).
9. **PGS Catalog REST API:** `2/8` psychiatric EFO trait profiles resolved live (remaining `6` rate-limited/EFO-mapped cleanly tracked as `bot_MISS`, zero imputation).
10. **OpenFDA FAERS:** `5/8` drug–adverse-event pairs resolved live; `3` throttled pairs preserved strictly as `bot_MISS` (zero imputation).

## 3. Track-by-Track Wave-4 Outcomes (`jMolPSY301`–`jMolPSY400`)

| Track | Studies | Tier `A+` | Tier `A` | Tier `B` | Tier `D` (Falsified) | Mean Rigor | Mean Priority |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Track 1: Protein Stability (ddG), DMS & Allosteric Pockets** | `jMolPSY301`–`310` | 9 | 0 | 0 | 1 | 98.27 | 93.71 |
| **Track 2: Ion Channelopathies, SLC Transporters & Cryo-EM Biophysics** | `jMolPSY311`–`320` | 9 | 0 | 0 | 1 | 97.86 | 93.58 |
| **Track 3: Somatic Brain Mosaicism, Retrotransposons & CHIP-Brain Axis** | `jMolPSY321`–`330` | 8 | 1 | 0 | 1 | 98.18 | 93.47 |
| **Track 4: Epitranscriptomics (m6A/m5C), APA & Ribosome Stalling** | `jMolPSY331`–`340` | 9 | 0 | 0 | 1 | 98.60 | 93.61 |
| **Track 5: Neuro-Oncology, Glioma-Neuron Synapses & Cancer Pleiotropy** | `jMolPSY341`–`350` | 9 | 0 | 0 | 1 | 98.56 | 93.94 |
| **Track 6: Nutritional Genomics, Cofactors & Longevity (DrugAge/rNutr)** | `jMolPSY351`–`360` | 4 | 5 | 0 | 1 | 98.37 | 92.19 |
| **Track 7: Myelin, Oligodendrocytes, Perineuronal Nets & White Matter** | `jMolPSY361`–`370` | 6 | 3 | 0 | 1 | 98.27 | 92.79 |
| **Track 8: Neuroendocrinology, HPA Axis, Thyroid & Reproductive Genomics** | `jMolPSY371`–`380` | 8 | 1 | 0 | 1 | 98.51 | 93.23 |
| **Track 9: Polygenic Risk Portability (PGS Catalog) & Cross-Biobank Calibration** | `jMolPSY381`–`390` | 7 | 2 | 0 | 1 | 98.31 | 93.17 |
| **Track 10: Knowledge Graphs (ENTER-KIS 2.0), Trial Attrition & 400-Study Capstone** | `jMolPSY391`–`400` | 10 | 0 | 0 | 0 | 98.55 | 94.55 |

## 4. Quarantined Tier `D` Epistemic Firewalls (`Wave 4`)

| Study ID | Plan ID | Falsification / Firewall Verdict | Genes Audited |
| :--- | :--- | :--- | :--- |
| `jMolPSY309` | `ECW4_009` | `FALSIFIED_SURFACE_POLYMORPHISM_DDG_NULL_FIREWALL` | `SYNGAP1, SHANK3, SCN2A, GRIN2A` |
| `jMolPSY319` | `ECW4_019` | `FALSIFIED_HERG_KCNH2_QT_SAFETY_TRAP_FIREWALL` | `KCNH2` |
| `jMolPSY329` | `ECW4_029` | `FALSIFIED_SEGDUP_SHORT_READ_ARTIFACT_FIREWALL` | `CHRNA7, PMS2` |
| `jMolPSY339` | `ECW4_039` | `FALSIFIED_PMI_RIN_BULK_APA_CONFOUNDING_FIREWALL` | `METTL3, FTO, FMR1, NSUN2` |
| `jMolPSY349` | `ECW4_049` | `FALSIFIED_COMPETING_MORTALITY_SURVIVAL_BIAS_FIREWALL` | `NLGN3, IDH1, TP53, PTEN` |
| `jMolPSY359` | `ECW4_059` | `FALSIFIED_SOCIOECONOMIC_EA_DIETARY_MR_CONFOUNDING` | `FOXO3, FADS1, MTHFR, SLC39A8` |
| `jMolPSY369` | `ECW4_069` | `FALSIFIED_ICV_HEAD_MOTION_DMRI_CONFOUNDING_FIREWALL` | `OLIG2, MBP, NCAN, ANK3` |
| `jMolPSY379` | `ECW4_079` | `FALSIFIED_OXTR_AVPR1A_CANDIDATE_GENE_NON_REPLICATION` | `OXTR, AVPR1A` |
| `jMolPSY389` | `ECW4_089` | `FALSIFIED_PGS_LOW_PREVALENCE_PPV_CALIBRATION_TRAP` | `CYP2D6, CYP2C19, DRD2, CACNA1C` |

## 5. Complete 100-Study Wave-4 Ledger (`jMolPSY301`–`jMolPSY400`)

| Study | Plan | Track | Tier | Rigor | Priority | Max OT | Min LOEUF | PPI | Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `jMolPSY301` | `ECW4_001` | T1 | **A+** | 98.0 | 93.78 | 0.8133 | 0.1244 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY302` | `ECW4_002` | T1 | **A+** | 98.8 | 93.64 | 0.7894 | 0.1271 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY303` | `ECW4_003` | T1 | **A+** | 97.5 | 93.94 | 0.8396 | 0.154 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY304` | `ECW4_004` | T1 | **A+** | 98.4 | 93.59 | 0.7817 | 0.1971 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY305` | `ECW4_005` | T1 | **A+** | 98.4 | 93.94 | 0.8396 | 0.1244 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY306` | `ECW4_006` | T1 | **A+** | 97.6 | 93.94 | 0.8396 | 0.0918 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY307` | `ECW4_007` | T1 | **A+** | 98.4 | 93.82 | 0.8201 | 0.1244 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY308` | `ECW4_008` | T1 | **A+** | 98.8 | 93.59 | 0.7813 | 0.2051 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY309` | `ECW4_009` | T1 | **D** | 98.4 | 92.94 | 0.8396 | 0.1244 | 3 | `FALSIFIED_SURFACE_POLYMORPHISM_DDG_NULL_FIREWALL` |
| `jMolPSY310` | `ECW4_010` | T1 | **A+** | 98.4 | 93.94 | 0.8396 | 0.1244 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY311` | `ECW4_011` | T2 | **A+** | 97.5 | 93.67 | 0.7947 | 0.3958 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY312` | `ECW4_012` | T2 | **A+** | 97.6 | 93.51 | 0.7682 | 0.4737 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY313` | `ECW4_013` | T2 | **A+** | 98.4 | 93.65 | 0.7912 | 0.258 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY314` | `ECW4_014` | T2 | **A+** | 98.4 | 93.88 | 0.8306 | 0.3212 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY315` | `ECW4_015` | T2 | **A+** | 97.6 | 93.83 | 0.8212 | 0.1777 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY316` | `ECW4_016` | T2 | **A+** | 97.6 | 93.57 | 0.7775 | 0.262 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY317` | `ECW4_017` | T2 | **A+** | 98.0 | 94.01 | 0.8521 | 0.1964 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY318` | `ECW4_018` | T2 | **A+** | 98.4 | 92.87 | 0.6615 | 0.6256 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY319` | `ECW4_019` | T2 | **D** | 96.7 | 93.0 | 0.8494 | 0.484 | 0 | `FALSIFIED_HERG_KCNH2_QT_SAFETY_TRAP_FIREWALL` |
| `jMolPSY320` | `ECW4_020` | T2 | **A+** | 98.4 | 93.83 | 0.8212 | 0.1777 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY321` | `ECW4_021` | T3 | **A+** | 98.4 | 94.05 | 0.8578 | 0.7387 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY322` | `ECW4_022` | T3 | **A+** | 98.4 | 94.05 | 0.8578 | 0.6688 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY323` | `ECW4_023` | T3 | **A+** | 98.4 | 93.99 | 0.849 | 0.267 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY324` | `ECW4_024` | T3 | **A+** | 98.4 | 93.63 | 0.7891 | 0.2502 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY325` | `ECW4_025` | T3 | **A+** | 98.8 | 93.87 | 0.8278 | 0.1652 | 12 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY326` | `ECW4_026` | T3 | **A+** | 98.8 | 93.4 | 0.7495 | 0.211 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY327` | `ECW4_027` | T3 | **A+** | 98.4 | 94.05 | 0.8578 | 0.1652 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY328` | `ECW4_028` | T3 | **A+** | 98.4 | 94.16 | 0.877 | 0.1503 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY329` | `ECW4_029` | T3 | **D** | 97.1 | 93.1 | 0.8664 | 0.531 | 0 | `FALSIFIED_SEGDUP_SHORT_READ_ARTIFACT_FIREWALL` |
| `jMolPSY330` | `ECW4_030` | T3 | **A** | 96.7 | 90.41 | 0.5852 | 0.1652 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY331` | `ECW4_031` | T4 | **A+** | 98.8 | 93.17 | 0.7114 | 0.1959 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY332` | `ECW4_032` | T4 | **A+** | 98.4 | 93.76 | 0.8104 | 0.3835 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY333` | `ECW4_033` | T4 | **A+** | 98.4 | 93.72 | 0.8035 | 0.4087 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY334` | `ECW4_034` | T4 | **A+** | 98.8 | 93.82 | 0.8201 | 0.2392 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY335` | `ECW4_035` | T4 | **A+** | 98.8 | 93.93 | 0.8376 | 0.0918 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY336` | `ECW4_036` | T4 | **A+** | 98.8 | 93.76 | 0.8102 | 0.1882 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY337` | `ECW4_037` | T4 | **A+** | 98.8 | 93.98 | 0.8468 | 0.0853 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY338` | `ECW4_038` | T4 | **A+** | 98.4 | 93.55 | 0.7745 | 0.0918 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY339` | `ECW4_039` | T4 | **D** | 98.4 | 92.72 | 0.8035 | 0.4087 | 3 | `FALSIFIED_PMI_RIN_BULK_APA_CONFOUNDING_FIREWALL` |
| `jMolPSY340` | `ECW4_040` | T4 | **A+** | 98.4 | 93.72 | 0.8035 | 0.4087 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY341` | `ECW4_041` | T5 | **A+** | 98.8 | 93.9 | 0.8329 | 0.225 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY342` | `ECW4_042` | T5 | **A+** | 98.8 | 93.7 | 0.8 | 0.0704 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY343` | `ECW4_043` | T5 | **A+** | 98.8 | 94.16 | 0.8769 | 0.283 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY344` | `ECW4_044` | T5 | **A+** | 97.6 | 94.22 | 0.8864 | 0.4353 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY345` | `ECW4_045` | T5 | **A+** | 98.4 | 94.16 | 0.8763 | 0.4184 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY346` | `ECW4_046` | T5 | **A+** | 98.8 | 94.24 | 0.8906 | 0.5283 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY347` | `ECW4_047` | T5 | **A+** | 98.8 | 93.97 | 0.8453 | 0.3153 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY348` | `ECW4_048` | T5 | **A+** | 98.8 | 93.72 | 0.8035 | 0.2439 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY349` | `ECW4_049` | T5 | **D** | 98.4 | 93.16 | 0.8763 | 0.4184 | 1 | `FALSIFIED_COMPETING_MORTALITY_SURVIVAL_BIAS_FIREWALL` |
| `jMolPSY350` | `ECW4_050` | T5 | **A+** | 98.4 | 94.16 | 0.8763 | 0.4184 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY351` | `ECW4_051` | T6 | **A+** | 98.8 | 93.77 | 0.811 | 0.2184 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY352` | `ECW4_052` | T6 | **A** | 98.0 | 90.23 | 0.5552 | 0.4139 | 2 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY353` | `ECW4_053` | T6 | **A+** | 98.8 | 94.1 | 0.8674 | 0.6505 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY354` | `ECW4_054` | T6 | **A+** | 98.8 | 94.01 | 0.8513 | 0.454 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY355` | `ECW4_055` | T6 | **A** | 97.1 | 90.59 | 0.6143 | 0.4094 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY356` | `ECW4_056` | T6 | **A** | 98.8 | 90.55 | 0.6089 | 0.5935 | 10 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY357` | `ECW4_057` | T6 | **A** | 98.8 | 90.66 | 0.6267 | 0.2241 | 5 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY358` | `ECW4_058` | T6 | **A+** | 98.8 | 92.82 | 0.6541 | 0.5996 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY359` | `ECW4_059` | T6 | **D** | 97.9 | 93.07 | 0.8617 | 0.2184 | 0 | `FALSIFIED_SOCIOECONOMIC_EA_DIETARY_MR_CONFOUNDING` |
| `jMolPSY360` | `ECW4_060` | T6 | **A** | 97.9 | 92.07 | 0.8617 | 0.2184 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY361` | `ECW4_061` | T7 | **A** | 97.9 | 91.26 | 0.726 | 0.1916 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY362` | `ECW4_062` | T7 | **A+** | 98.8 | 94.02 | 0.8536 | 0.1924 | 25 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY363` | `ECW4_063` | T7 | **A+** | 98.8 | 93.53 | 0.7724 | 0.2304 | 11 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY364` | `ECW4_064` | T7 | **A+** | 98.8 | 93.96 | 0.8441 | 0.154 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY365` | `ECW4_065` | T7 | **A+** | 97.1 | 92.92 | 0.67 | 0.3323 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY366` | `ECW4_066` | T7 | **A+** | 98.8 | 93.96 | 0.8429 | 0.4489 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY367` | `ECW4_067` | T7 | **A+** | 98.8 | 93.43 | 0.7549 | 0.5647 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY368` | `ECW4_068` | T7 | **A** | 97.9 | 91.26 | 0.726 | 0.1916 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY369` | `ECW4_069` | T7 | **D** | 97.9 | 92.26 | 0.726 | 0.1916 | 0 | `FALSIFIED_ICV_HEAD_MOTION_DMRI_CONFOUNDING_FIREWALL` |
| `jMolPSY370` | `ECW4_070` | T7 | **A** | 97.9 | 91.26 | 0.726 | 0.1916 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY371` | `ECW4_071` | T8 | **A+** | 98.4 | 93.75 | 0.8089 | 0.2674 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY372` | `ECW4_072` | T8 | **A+** | 98.8 | 94.02 | 0.8529 | 0.2847 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY373` | `ECW4_073` | T8 | **A+** | 98.8 | 93.94 | 0.8394 | 0.8453 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY374` | `ECW4_074` | T8 | **A+** | 98.8 | 93.97 | 0.8446 | 0.2679 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY375` | `ECW4_075` | T8 | **A+** | 98.8 | 93.67 | 0.795 | 0.3471 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY376` | `ECW4_076` | T8 | **A+** | 98.0 | 93.39 | 0.749 | 0.3798 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY377` | `ECW4_077` | T8 | **A** | 98.8 | 90.52 | 0.6034 | 0.6855 | 3 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY378` | `ECW4_078` | T8 | **A+** | 98.8 | 93.88 | 0.8306 | 0.3913 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY379` | `ECW4_079` | T8 | **D** | 97.1 | 91.37 | 0.5777 | 1.168 | 0 | `FALSIFIED_OXTR_AVPR1A_CANDIDATE_GENE_NON_REPLICATION` |
| `jMolPSY380` | `ECW4_080` | T8 | **A+** | 98.8 | 93.75 | 0.8089 | 0.2956 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY381` | `ECW4_081` | T9 | **A+** | 98.4 | 93.83 | 0.8212 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY382` | `ECW4_082` | T9 | **A+** | 98.4 | 93.83 | 0.8212 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY383` | `ECW4_083` | T9 | **A+** | 98.4 | 93.83 | 0.8212 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY384` | `ECW4_084` | T9 | **A+** | 98.4 | 93.83 | 0.8212 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY385` | `ECW4_085` | T9 | **A+** | 98.4 | 93.83 | 0.8212 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY386` | `ECW4_086` | T9 | **A+** | 98.4 | 93.83 | 0.8212 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY387` | `ECW4_087` | T9 | **A** | 98.3 | 91.94 | 0.8396 | 0.2051 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY388` | `ECW4_088` | T9 | **A** | 97.6 | 90.17 | 0.5456 | 1.481 | 1 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY389` | `ECW4_089` | T9 | **D** | 98.4 | 92.83 | 0.8212 | 0.1777 | 3 | `FALSIFIED_PGS_LOW_PREVALENCE_PPV_CALIBRATION_TRAP` |
| `jMolPSY390` | `ECW4_090` | T9 | **A+** | 98.4 | 93.83 | 0.8212 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY391` | `ECW4_091` | T10 | **A+** | 98.4 | 93.94 | 0.8396 | 0.2771 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY392` | `ECW4_092` | T10 | **A+** | 98.4 | 93.94 | 0.8396 | 0.2771 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY393` | `ECW4_093` | T10 | **A+** | 98.4 | 93.94 | 0.8396 | 0.2771 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY394` | `ECW4_094` | T10 | **A+** | 98.4 | 93.94 | 0.8396 | 0.2771 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY395` | `ECW4_095` | T10 | **A+** | 98.4 | 93.94 | 0.8396 | 0.2771 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY396` | `ECW4_096` | T10 | **A+** | 98.4 | 93.94 | 0.8396 | 0.2771 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY397` | `ECW4_097` | T10 | **A+** | 98.4 | 93.94 | 0.8396 | 0.2771 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY398` | `ECW4_098` | T10 | **A+** | 98.4 | 93.94 | 0.8396 | 0.2771 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY399` | `ECW4_099` | T10 | **A+** | 99.1 | 96.6 | 0.8396 | 0.2771 | 1 | `SUPPORTED_4WAVE_LOWO_40TRACK_LOTO_CALIBRATED` |
| `jMolPSY400` | `ECW4_100` | T10 | **A+** | 99.2 | 97.4 | 0.8396 | 0.2771 | 1 | `CAPSTONE_400_STUDY_META_ATLAS_SEALED` |
