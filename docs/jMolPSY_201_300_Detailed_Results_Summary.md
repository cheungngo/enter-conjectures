> **Repository Integration & DRIFT-133 Reconciliation (`enter-conjectures v139.0.0`, `enter-conjectures-grader v2.123.0`):** Integrated into `enter-conjectures v139.0.0` (*Molecular Resilience Atlas 81.0*, **3,962** studies across **142** suites; **400** integrated `jMolPSY` studies: Wave 1 `001`–`100` + Waves 3–5 `201`–`500`; Wave 2 `101`–`200` not yet attached). Path leaks and bare asserts scrubbed, schemas harmonized (`rigor_tier: S1_GOLD`), and CV/capstone governance studies decoupled to `Tier A`.

# Programme EC-2026 Wave 3 (`jMolPSY_R3`): Detailed Execution Summary (`ECW3_001`–`ECW3_100` / `jMolPSY201`–`jMolPSY300`)

**Execution Date:** December 28, 2026  
**Governance Standard:** `ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6` (`BAR_INCREMENT = 0`, `0` synthetic observations, `bot_MISS != 0.0`, RFC 8259 JSON, `ENTER-SHA256-MANIFEST/2.0`)  
**Algorithmic Stack:** All `11/11` [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`v0.10.0`) packages + [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`, `9/9` `ALGORITHM_CONTRACTS` verified) + [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v137.0.0`)  
**Dual-Mode Verification:** `4/4 PASS` under both `python3 -m pytest` and `python3 -O -m pytest`

## 1. Unified 300-Study Scorecard (Waves 1 + 2 + 3)

| Metric | Wave 1 (`001`–`100`) | Wave 2 (`101`–`200`) | Wave 3 (`201`–`300`) | Unified 300-Study Atlas |
| :--- | ---: | ---: | ---: | ---: |
| Total Studies (`S1_GOLD`) | 100 / 100 | 100 / 100 | 100 / 100 | **300 / 300** |
| Empirical Tier `A+` | 74 | 74 | 77 | 225 |
| Empirical Tier `A` | 11 | 12 | 9 | 32 |
| Empirical Tier `B` | 3 | 1 | 0 | 4 |
| Empirical Tier `D` Falsified | 11 (11.1%) | 12 (12.1%) | 13 (13.1%) | **36 (12.1%)** |
| Mean Rigor Score | 97.32 | 98.18 | 98.51 | 98.0 |
| Mean Priority Score | 90.73 | 93.65 | 93.87 | 92.75 |
| 3-Wave `LOWO-CV` (`n=296`) | — | — | AUROC `0.8468`, Brier `0.08871` | Out-of-Wave Verified |
| 30-Track `LOTO-CV` (`n=296`) | — | — | AUROC `0.8526`, Brier `0.0831` | Out-of-Track Verified |

## 2. Wave-3 Live Open-Access Public Data Haul (`35` Cumulative Sealed Public Files)

- **Ensembl REST & Open Targets (+ gnomAD LOEUF + Tractability):** `390/391` Wave-3 genes resolved (`1` tracked strictly as `bot_MISS`).
- **STRING v12.5 PPI Network:** `2,958` live high-confidence edges across the 391-gene Wave-3 universe.
- **GPCRdb Experimental Structures:** `260` live structures across 12 chronobiology, gut-metabolite, and vascular GPCRs (`ADRB2`: `135`, `ADRB1`: `6`, `OX2R`: `12`, `OX1R`: `14`, `MTNR1A/1B`: `13`).
- **ChEMBL v34/v35 & AlphaFold DB v4:** `20/20` Wave-3 CNS/chronobiology/phytochemical/cardiac-safety drugs + `20/20` Wave-3 target structures with `pLDDT` metrics.
- **ClinicalTrials.gov v2 (`12/12` live queries):** `orexin_dora=180`, `microbiome_psychiatry=637`, `lrrk2_parkinson=51`, `gba1_parkinson=125`, `progranulin_ftd=43`, `ketogenic_psychiatry=64`, `sglt2_dementia=18`, `cgrp_migraine=184`, `tofersen_aso_neuro=19`, `tfrc_brain_shuttle=474`, `protac_neuro=4`, `pharmacogenomics_psych=18`.
- **OpenFDA FAERS True-PS:** `2/12` pairs resolved live (throttled pairs retained strictly as `bot_MISS`, zero zero-imputation).

## 3. Wave-3 Tier `D` Falsifications & Boundary Firewalls (13/99 = 13.1%)

| Study ID | Wave-3 ID | EC Anchor | Verdict | Max OT | STRING Edges |
| :--- | :--- | :--- | :--- | ---: | ---: |
| `jMolPSY211` | `ECW3_011` | `rHMed_W2`, `BRIDGE-009`, `ECNEXT083`  | `FALSIFIED_MIBIOGEN_WEAK_IV_LCT_FIREWALL` | 0.8414 | 0 |
| `jMolPSY215` | `ECW3_015` | `GSE43292` (Wave 1/2), `rHMed_W2`, `BR | `FALSIFIED_TMAO_EGFR_CONFOUNDED_MR` | 0.9408 | 1 |
| `jMolPSY216` | `ECW3_016` | `rHerbs_R2` (`100` studies), `rSup` (` | `FALSIFIED_PAINS_POLYPHENOL_PROMISCUITY_BOUNDARY` | 0.6589 | 0 |
| `jMolPSY220` | `ECW3_020` | `rSup` (`48` studies), `097D`, `BRIDGE | `FALSIFIED_VITAMIN_D_B12_MR_NULL_FIREWALL` | 0.9496 | 6 |
| `jMolPSY222` | `ECW3_022` | `TENS-0018` (`LINC03112` `110BvA` vs.  | `FALSIFIED_LINC03112_NON_CAUSAL_LNCRNA` | 0.0784 | 0 |
| `jMolPSY232` | `ECW3_032` | `BRIDGE-008`, `110H`, `deCODE`/`UKB-PP | `FALSIFIED_NEFL_GFAP_DOWNSTREAM_REVERSE_MR_ONLY` | 0.9797 | 13 |
| `jMolPSY254` | `ECW3_054` | `REV002A`–`C`, `BRIDGE-008`, `deCODE`. | `FALSIFIED_ADIPOKINE_BMI_CONFOUNDED_MR_NULL` | 0.8322 | 2 |
| `jMolPSY256` | `ECW3_056` | `BRIDGE-010`, `083D`, `ClinicalTrials. | `FALSIFIED_PPARG_AD_GENETIC_PROXY_NULL` | 0.9506 | 3 |
| `jMolPSY259` | `ECW3_059` | `BRIDGE-009`, `CONN06B`. | `FALSIFIED_URATE_PD_SURE_PD3_MR_NULL` | 0.9635 | 0 |
| `jMolPSY269` | `ECW3_069` | `BRIDGE-002`, `MitoCarta 3.0`, `086`. | `FALSIFIED_MTDNA_CN_BLOOD_COUNT_CONFOUNDED` | 0.9756 | 8 |
| `jMolPSY282` | `ECW3_082` | `BRIDGE-009`, `SFARI`, `Keough/Pollard | `FALSIFIED_HAR_BACKGROUND_CONSERVATION_CONDITIONED_NULL` | 0.9639 | 0 |
| `jMolPSY284` | `ECW3_084` | `ECW3_061`, `SFARI`, `BrainSpan`. | `FALSIFIED_WEAK_GENETIC_AND_NETWORK_SUPPORT` | 0.0489 | 0 |
| `jMolPSY286` | `ECW3_086` | `SFARI`, `BRIDGE-004`, `Zoonomia`. | `FALSIFIED_DCDC2_KIAA0319_CANDIDATE_NON_REPLICATION` | 0.9064 | 6 |

## 4. Complete 100-Study Wave-3 Execution Ledger (`jMolPSY201`–`jMolPSY300`)

| Study ID | ECW3 ID | Track | Tier | Falsified | Rigor | Priority | Max OT | Min LOEUF | PPI | Verdict |
| :--- | :--- | :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `jMolPSY201` | `ECW3_001` | Track 1 | **A+** | No | 98.8 | 93.1 | 0.7335 | 0.303 | 16 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY202` | `ECW3_002` | Track 1 | **A** | No | 97.9 | 91.83 | 0.8542 | 0.2071 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY203` | `ECW3_003` | Track 1 | **A+** | No | 98.8 | 94.26 | 0.9273 | 0.1891 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY204` | `ECW3_004` | Track 1 | **A+** | No | 98.4 | 92.89 | 0.699 | 0.641 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY205` | `ECW3_005` | Track 1 | **A+** | No | 98.0 | 94.38 | 0.9473 | 1.0104 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY206` | `ECW3_006` | Track 1 | **A+** | No | 98.8 | 94.4 | 0.9507 | 0.2071 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY207` | `ECW3_007` | Track 1 | **A+** | No | 98.8 | 93.0 | 0.7167 | 0.2241 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY208` | `ECW3_008` | Track 1 | **A+** | No | 98.8 | 93.1 | 0.7335 | 0.4094 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY209` | `ECW3_009` | Track 1 | **A+** | No | 97.5 | 94.36 | 0.9432 | 0.2663 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY210` | `ECW3_010` | Track 1 | **A+** | No | 98.8 | 94.45 | 0.9581 | 0.3641 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY211` | `ECW3_011` | Track 2 | **D** | Yes | 96.7 | 92.75 | 0.8414 | 0.6199 | 0 | `FALSIFIED_MIBIOGEN_WEAK_IV_LCT_FIREWALL` |
| `jMolPSY212` | `ECW3_012` | Track 2 | **A+** | No | 98.8 | 93.52 | 0.8025 | 0.1534 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY213` | `ECW3_013` | Track 2 | **A+** | No | 98.8 | 93.74 | 0.8395 | 0.5839 | 17 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY214` | `ECW3_014` | Track 2 | **A+** | No | 98.8 | 94.37 | 0.9448 | 0.4591 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY215` | `ECW3_015` | Track 2 | **D** | Yes | 98.0 | 93.34 | 0.9408 | 0.5851 | 1 | `FALSIFIED_TMAO_EGFR_CONFOUNDED_MR` |
| `jMolPSY216` | `ECW3_016` | Track 2 | **D** | Yes | 96.7 | 91.65 | 0.6589 | 0.9686 | 0 | `FALSIFIED_PAINS_POLYPHENOL_PROMISCUITY_BOUNDARY` |
| `jMolPSY217` | `ECW3_017` | Track 2 | **A+** | No | 98.8 | 94.2 | 0.9173 | 0.4993 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY218` | `ECW3_018` | Track 2 | **A+** | No | 98.8 | 94.38 | 0.9461 | 0.2855 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY219` | `ECW3_019` | Track 2 | **A+** | No | 98.8 | 94.56 | 0.9765 | 0.2357 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY220` | `ECW3_020` | Track 2 | **D** | Yes | 98.8 | 93.4 | 0.9496 | 0.4139 | 6 | `FALSIFIED_VITAMIN_D_B12_MR_NULL_FIREWALL` |
| `jMolPSY221` | `ECW3_021` | Track 3 | **A+** | No | 98.4 | 94.58 | 0.98 | 0.1498 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY222` | `ECW3_022` | Track 3 | **D** | Yes | 97.9 | 88.17 | 0.0784 | None | 0 | `FALSIFIED_LINC03112_NON_CAUSAL_LNCRNA` |
| `jMolPSY223` | `ECW3_023` | Track 3 | **A+** | No | 98.4 | 94.58 | 0.98 | 0.1498 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY224` | `ECW3_024` | Track 3 | **A+** | No | 98.4 | 94.58 | 0.98 | 0.1498 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY225` | `ECW3_025` | Track 3 | **A+** | No | 98.8 | 94.12 | 0.904 | 0.0969 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY226` | `ECW3_026` | Track 3 | **A+** | No | 98.8 | 94.39 | 0.948 | 0.0704 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY227` | `ECW3_027` | Track 3 | **A+** | No | 98.4 | 94.58 | 0.98 | 0.1498 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY228` | `ECW3_028` | Track 3 | **A+** | No | 97.1 | 93.15 | 0.7423 | 0.2993 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY229` | `ECW3_029` | Track 3 | **A+** | No | 98.8 | 94.5 | 0.9675 | 0.139 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY230` | `ECW3_030` | Track 3 | **A+** | No | 98.8 | 94.58 | 0.98 | 0.1959 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY231` | `ECW3_031` | Track 4 | **A+** | No | 98.4 | 94.58 | 0.9797 | 0.2993 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY232` | `ECW3_032` | Track 4 | **D** | Yes | 98.8 | 93.58 | 0.9797 | 0.3154 | 13 | `FALSIFIED_NEFL_GFAP_DOWNSTREAM_REVERSE_MR_ONLY` |
| `jMolPSY233` | `ECW3_033` | Track 4 | **A+** | No | 98.8 | 94.39 | 0.949 | 0.2829 | 8 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY234` | `ECW3_034` | Track 4 | **A+** | No | 98.8 | 93.86 | 0.8598 | 0.2698 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY235` | `ECW3_035` | Track 4 | **A+** | No | 98.8 | 94.41 | 0.9512 | 0.0918 | 13 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY236` | `ECW3_036` | Track 4 | **A+** | No | 98.4 | 94.58 | 0.9797 | 0.2993 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY237` | `ECW3_037` | Track 4 | **A+** | No | 98.8 | 94.26 | 0.927 | 0.4314 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY238` | `ECW3_038` | Track 4 | **A+** | No | 98.8 | 94.42 | 0.9535 | 0.2439 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY239` | `ECW3_039` | Track 4 | **A+** | No | 98.8 | 94.08 | 0.8969 | 0.492 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY240` | `ECW3_040` | Track 4 | **A+** | No | 98.8 | 94.44 | 0.9573 | 0.4257 | 8 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY241` | `ECW3_041` | Track 5 | **A+** | No | 98.8 | 94.57 | 0.9788 | 0.5289 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY242` | `ECW3_042` | Track 5 | **A+** | No | 98.8 | 94.56 | 0.9764 | 0.3581 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY243` | `ECW3_043` | Track 5 | **A+** | No | 98.8 | 94.29 | 0.9311 | 0.178 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY244` | `ECW3_044` | Track 5 | **A+** | No | 98.8 | 94.33 | 0.9388 | 0.3083 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY245` | `ECW3_045` | Track 5 | **A+** | No | 98.8 | 94.39 | 0.9482 | 0.1382 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY246` | `ECW3_046` | Track 5 | **A+** | No | 98.8 | 94.61 | 0.9853 | 0.3808 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY247` | `ECW3_047` | Track 5 | **A+** | No | 98.8 | 94.14 | 0.9064 | 0.3641 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY248` | `ECW3_048` | Track 5 | **A+** | No | 98.8 | 94.2 | 0.9173 | 0.3843 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY249` | `ECW3_049` | Track 5 | **A+** | No | 98.4 | 94.06 | 0.8939 | 0.0686 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY250` | `ECW3_050` | Track 5 | **A+** | No | 98.8 | 94.51 | 0.9688 | 0.1271 | 11 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY251` | `ECW3_051` | Track 6 | **A+** | No | 98.8 | 94.4 | 0.9506 | 0.4184 | 17 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY252` | `ECW3_052` | Track 6 | **A+** | No | 98.8 | 94.35 | 0.9422 | 0.1964 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY253` | `ECW3_053` | Track 6 | **A+** | No | 98.8 | 94.49 | 0.9649 | 0.6491 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY254` | `ECW3_054` | Track 6 | **D** | Yes | 98.8 | 92.69 | 0.8322 | 0.2241 | 2 | `FALSIFIED_ADIPOKINE_BMI_CONFOUNDED_MR_NULL` |
| `jMolPSY255` | `ECW3_055` | Track 6 | **A+** | No | 98.8 | 94.55 | 0.9752 | 0.178 | 28 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY256` | `ECW3_056` | Track 6 | **D** | Yes | 98.8 | 93.4 | 0.9506 | 0.3938 | 3 | `FALSIFIED_PPARG_AD_GENETIC_PROXY_NULL` |
| `jMolPSY257` | `ECW3_057` | Track 6 | **A+** | No | 98.0 | 94.32 | 0.937 | 0.628 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY258` | `ECW3_058` | Track 6 | **A+** | No | 98.8 | 94.65 | 0.9914 | 0.1189 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY259` | `ECW3_059` | Track 6 | **D** | Yes | 97.1 | 93.48 | 0.9635 | 1.0074 | 0 | `FALSIFIED_URATE_PD_SURE_PD3_MR_NULL` |
| `jMolPSY260` | `ECW3_060` | Track 6 | **A+** | No | 98.8 | 94.57 | 0.9786 | 0.2847 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY261` | `ECW3_061` | Track 7 | **A+** | No | 98.8 | 94.12 | 0.9027 | 0.2788 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY262` | `ECW3_062` | Track 7 | **A** | No | 97.9 | 92.56 | 0.9763 | 0.1067 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY263` | `ECW3_063` | Track 7 | **A+** | No | 98.8 | 94.49 | 0.9656 | 0.2559 | 21 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY264` | `ECW3_064` | Track 7 | **A** | No | 97.9 | 92.56 | 0.9763 | 0.1067 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY265` | `ECW3_065` | Track 7 | **A+** | No | 98.8 | 94.21 | 0.9179 | 0.2788 | 13 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY266` | `ECW3_066` | Track 7 | **A+** | No | 98.8 | 94.61 | 0.9853 | 0.0987 | 22 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY267` | `ECW3_067` | Track 7 | **A+** | No | 98.8 | 94.39 | 0.9475 | 0.123 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY268` | `ECW3_068` | Track 7 | **A+** | No | 98.8 | 94.2 | 0.916 | 0.369 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY269` | `ECW3_069` | Track 7 | **D** | Yes | 98.8 | 93.55 | 0.9756 | 0.4794 | 8 | `FALSIFIED_MTDNA_CN_BLOOD_COUNT_CONFOUNDED` |
| `jMolPSY270` | `ECW3_070` | Track 7 | **A+** | No | 98.8 | 94.57 | 0.9788 | 0.6814 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY271` | `ECW3_071` | Track 8 | **A+** | No | 98.8 | 94.33 | 0.9385 | 0.2354 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY272` | `ECW3_072` | Track 8 | **A+** | No | 98.8 | 94.6 | 0.9841 | 0.2404 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY273` | `ECW3_073` | Track 8 | **A+** | No | 98.4 | 94.41 | 0.9512 | 0.2344 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY274` | `ECW3_074` | Track 8 | **A+** | No | 98.8 | 94.36 | 0.9432 | 0.514 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY275` | `ECW3_075` | Track 8 | **A+** | No | 98.8 | 94.36 | 0.9432 | 0.1777 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY276` | `ECW3_076` | Track 8 | **A+** | No | 98.8 | 93.31 | 0.7681 | 0.1189 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY277` | `ECW3_077` | Track 8 | **A** | No | 98.3 | 92.59 | 0.9821 | 0.4995 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY278` | `ECW3_078` | Track 8 | **A+** | No | 98.8 | 94.38 | 0.9461 | 0.3447 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY279` | `ECW3_079` | Track 8 | **A+** | No | 98.8 | 94.57 | 0.9781 | 0.5529 | 8 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY280` | `ECW3_080` | Track 8 | **A+** | No | 97.5 | 94.48 | 0.9639 | 0.4759 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY281` | `ECW3_081` | Track 9 | **A** | No | 97.9 | 92.48 | 0.9639 | 0.168 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY282` | `ECW3_082` | Track 9 | **D** | Yes | 97.9 | 93.48 | 0.9639 | 0.168 | 0 | `FALSIFIED_HAR_BACKGROUND_CONSERVATION_CONDITIONED_NULL` |
| `jMolPSY283` | `ECW3_083` | Track 9 | **A+** | No | 98.8 | 94.09 | 0.8988 | 0.2169 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY284` | `ECW3_084` | Track 9 | **D** | Yes | 96.7 | 87.99 | 0.0489 | None | 0 | `FALSIFIED_WEAK_GENETIC_AND_NETWORK_SUPPORT` |
| `jMolPSY285` | `ECW3_085` | Track 9 | **A** | No | 97.9 | 92.24 | 0.9234 | 0.4257 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY286` | `ECW3_086` | Track 9 | **D** | Yes | 98.8 | 93.14 | 0.9064 | 0.168 | 6 | `FALSIFIED_DCDC2_KIAA0319_CANDIDATE_NON_REPLICATION` |
| `jMolPSY287` | `ECW3_087` | Track 9 | **A** | No | 97.9 | 92.48 | 0.9639 | 0.168 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY288` | `ECW3_088` | Track 9 | **A** | No | 97.9 | 92.48 | 0.9639 | 0.168 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY289` | `ECW3_089` | Track 9 | **A+** | No | 98.4 | 94.48 | 0.9639 | 0.4093 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY290` | `ECW3_090` | Track 9 | **A+** | No | 98.8 | 94.35 | 0.9421 | 0.0646 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY291` | `ECW3_091` | Track 10 | **A+** | No | 98.8 | 94.45 | 0.9581 | 0.283 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY292` | `ECW3_092` | Track 10 | **A+** | No | 98.8 | 94.42 | 0.9541 | 0.225 | 17 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY293` | `ECW3_093` | Track 10 | **A+** | No | 98.8 | 94.55 | 0.9756 | 0.428 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY294` | `ECW3_094` | Track 10 | **A+** | No | 98.8 | 94.56 | 0.9763 | 0.1067 | 24 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY295` | `ECW3_095` | Track 10 | **A+** | No | 98.8 | 94.35 | 0.9422 | 0.1189 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY296` | `ECW3_096` | Track 10 | **A+** | No | 98.4 | 94.64 | 0.9908 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY297` | `ECW3_097` | Track 10 | **A+** | No | 98.8 | 94.55 | 0.9756 | 0.5854 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY298` | `ECW3_098` | Track 10 | **A** | No | 97.9 | 92.33 | 0.9375 | 0.3237 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY299` | `ECW3_099` | Track 10 | **A+** | No | 97.9 | 92.33 | 0.9375 | 0.3237 | 0 | `CALIBRATED_3WAVE_LOWO_AND_30TRACK_LOTO_CV` |
| `jMolPSY300` | `ECW3_100` | Track 10 | **A+** | No | 99.0 | 96.8 | 0.9375 | 0.3237 | 0 | `CAPSTONE_300_STUDY_UNIFIED_META_ATLAS` |
