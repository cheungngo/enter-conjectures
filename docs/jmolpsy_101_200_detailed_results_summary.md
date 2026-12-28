# Programme EC-2026 Wave 2 (`jMolPSY_R2`): Detailed Execution Summary (`ECNEXT001`–`ECNEXT100` / `jMolPSY101`–`jMolPSY200`)

**Execution Date:** December 28, 2026  
**Governance Standard:** `ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6` (`BAR_INCREMENT = 0`, `0` synthetic biological observations, `bot_MISS != 0.0`, strict RFC 8259 JSON, `ENTER-SHA256-MANIFEST/2.0`)  
**Algorithmic Stack:** All `11/11` [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`v0.10.0`) packages + [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`, `9/9` `ALGORITHM_CONTRACTS` verified) + [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v137.0.0`, *Molecular Resilience Atlas 79.0*)  
**Dual-Mode Verification:** `4/4 PASS` under both `python3 -m pytest` and `python3 -O -m pytest`

## 1. Executive Scorecard (Wave 2 & Unified 200-Study Capstone)

| Metric | Wave 1 (`jMolPSY001`–`100`) | Wave 2 (`jMolPSY101`–`200`) | Unified 200-Study Atlas |
| :--- | ---: | ---: | ---: |
| Total Studies Executed (`S1_GOLD`) | 100 / 100 | 100 / 100 | 200 / 200 |
| Empirical Tier `A+` (001–099 / 101–199) | 74 | 74 | 148 |
| Empirical Tier `A` | 11 | 12 | 23 |
| Empirical Tier `B` | 3 | 1 | 4 |
| Empirical Tier `D` Falsified / Quarantined | 11 (11.1%) | 12 (12.1%) | 23 (11.6%) |
| Mean Rigor Score | 97.32 | 98.18 | 97.75 |
| Mean Priority Score | 90.73 | 93.65 | 92.19 |
| 200-Study Leave-One-Track-Out CV (`LOTO-CV`) | — | AUROC `0.9175`, Brier `0.05628` | `n = 198` empirical studies |
| `BAR_INCREMENT` / Synthetic Observations / Zero-Imputations | `0` / `0` / `0` | `0` / `0` / `0` | `0` / `0` / `0` |

## 2. Live Open-Access Public Data Audits (Zero Controlled-Access Files)

Wave 2 expanded the 16 Wave-1 sealed public datasets with **11 newly fetched, SHA-256-sealed open-access data files** (`27` cumulative live public files across Waves 1–2):

- **Ensembl REST & Open Targets Platform (+ gnomAD LOEUF):** `280/280` Wave-2 target genes resolved with full genetic association, gnomAD LoF constraint, and small-molecule/antibody/PROTAC tractability.
- **STRING v12.5 PPI Network:** `1,697` live high-confidence edges across the 280-gene Wave-2 universe.
- **GPCRdb Experimental Conformational State-Space:** `349` live experimental PDB structures across 18 psychiatric & metabolic GPCRs (`GLP1R`: `60`, `HTR2A`: `39`, `OPRM1`: `34`, `DRD2`: `10`, `GRM5`: `25`).
- **ChEMBL v34/v35 & AlphaFold DB v4:** `20/20` Wave-2 CNS/longevity drugs + `20/20` Atlas v9 / Track 10 target structures with `pLDDT` metrics.
- **ClinicalTrials.gov v2 (`12/12` live queries):** `xanomeline_karxt=54`, `ulotaront_taar1=31`, `mglur_psychiatry=25`, `glp1r_addiction_mood=134`, `sarm1_neuro=0`, `tdp43_als_ftd=996`, `senolytic_aging_brain=37`, `nad_nmn_nr_cognition=62`, `bumetanide_asd=8`, `parp_inhibitor_neuro=19`, `cgas_sting_trials=311`, `faah_inhibitor_neuropsych=7`.
- **Live GEO Series Matrices (`enter_cell.donor_clustered_ols` CR2 & `paired_donor_contrast`):**
  - `GSE122063` (AD & Vascular Dementia cortex, `N=136`, `92` cases / `44` controls): `82/200` probes nominal `p < 0.05`, `ACAT p = 0.0`.
  - `GSE98793` (Whole-blood MDD, `N=192`, `128` cases / `64` controls): `7/200` probes nominal `p < 0.05`, `ACAT p = 0.533007` (confirms whole-blood confounding firewall).
  - `GSE53987` (SCZ/BIP/MDD bulk PFC/Hip/Str, `N=205`, `150` cases / `55` controls): `0/200` probes nominal `p < 0.05`, `ACAT p = 0.941313` (confirms bulk-tissue cell-composition masking).
  - `GSE43292` (Paired carotid atheroma, `N=64`, `32` donor pairs): `ACAT p = 0.001252`.

### Live OpenFDA FAERS Element-Wise True-PS Audit (Wave 2 Resolved Pairs)

| Drug | MedDRA Reaction | Naive Reports | True-PS Fraction | Naive Inflation Factor |
| :--- | :--- | ---: | ---: | ---: |
| `CLOZAPINE` | `AGRANULOCYTOSIS` | 1,861 | 98.0% | 1.02x |
| `LAMOTRIGINE` | `STEVENS-JOHNSON SYNDROME` | 1,407 | 94.0% | 1.064x |
| `ARIPIPRAZOLE` | `AKATHISIA` | 1,246 | 83.0% | 1.205x |
| `FLUVOXAMINE` | `SEROTONIN SYNDROME` | 234 | 68.0% | 1.471x |
| `SEMAGLUTIDE` | `DEPRESSION` | 210 | 64.0% | 1.562x |
| `CARIPRAZINE` | `AKATHISIA` | 99 | 69.7% | 1.435x |
| `TIRZEPATIDE` | `DEPRESSION` | 52 | 82.7% | 1.209x |
| `RILUZOLE` | `HEPATOTOXICITY` | 2 | 50.0% | 2.0x |
| `LUMATEPERONE` | `SOMNOLENCE` | 2 | 50.0% | 2.0x |

## 3. Wave-2 Tier `D` Falsifications & Boundary Quarantines (12/99 = 12.1%)

Consistent with `ENTER-SIS 4.4`, studies whose live evidence triggered pre-registered falsification boundaries were quarantined as Tier `D` rather than force-passed:

| Study ID | Wave-2 Alias | EC Anchor | Verdict | Max OT Score | STRING Edges |
| :--- | :--- | :--- | :--- | ---: | ---: |
| `jMolPSY104` | `ECNEXT004` | `jMolPSY020` (Tier `D`), `HYP-EC-0045` | `FALSIFIED_CORTICAL_NULL_ORGAN_BOUNDARY` | 0.9607 | 3 |
| `jMolPSY105` | `ECNEXT005` | `jMolPSY023` (Tier `D` whole-blood con | `FALSIFIED_CIS_PQTL_NULL_BLOOD_CONFOUNDING` | 0.8971 | 6 |
| `jMolPSY106` | `ECNEXT006` | `jMolPSY026` (Tier `D`), `REV002A`–`RE | `FALSIFIED_LEUKOCYTE_COMPOSITION_COLLAPSE` | 0.9531 | 1 |
| `jMolPSY107` | `ECNEXT007` | `jMolPSY052` (Tier `D`), `HYP-EC-0039` | `FALSIFIED_NO_NFKB1_FOXRED2_INTERACTION` | 0.9251 | 5 |
| `jMolPSY108` | `ECNEXT008` | `jMolPSY053` (Tier `D`), `HYP-EC-0043` | `FALSIFIED_PARALOG_COLLISION_FOXRED1_NOT_FOXRED2` | 0.9084 | 1 |
| `jMolPSY109` | `ECNEXT009` | `jMolPSY056` (Tier `D`), `BRIDGE-008`. | `FALSIFIED_PBMC_LINEAGE_CONFOUNDING_FIREWALL` | 0.9273 | 2 |
| `jMolPSY110` | `ECNEXT010` | `jMolPSY081` & `jMolPSY085` (Tier `D`) | `FALSIFIED_AHRR_SMOKING_LEUKOCYTE_CONFOUNDING` | 0.9808 | 3 |
| `jMolPSY159` | `ECNEXT059` | `BRIDGE-003`, `BRIDGE-005`. | `FALSIFIED_MDD_AUTOIMMUNE_X_BOUNDARY_NULL` | 0.9391 | 0 |
| `jMolPSY176` | `ECNEXT076` | `CONN05B` (`TENS-0035 TPE_OLD ISG15`), | `FALSIFIED_TPE_OLD_INTERFERON_CONFOUNDED` | 0.954 | 0 |
| `jMolPSY180` | `ECNEXT080` | `BRIDGE-007`, `BRIDGE-001`, `MolPsy` 2 | `FALSIFIED_HERV_ENHANCER_CONDITIONED_NULL` | 0.7726 | 0 |
| `jMolPSY183` | `ECNEXT083` | `CONN06B` (`HYP-EC-0009` prior-sensiti | `FALSIFIED_WEAK_IV_FIELLER_PLEIOTROPY_TRAP` | 0.9639 | 2 |
| `jMolPSY193` | `ECNEXT093` | `BRIDGE-010`, `jMolPSY092`, `TENS-0014 | `FALSIFIED_GLP1R_SUICIDALITY_NAIVE_COUNT_ARTIFACT` | 0.8942 | 1 |

## 4. Complete 100-Study Wave-2 Execution Ledger (`jMolPSY101`–`jMolPSY200`)

| Study ID | ECNEXT ID | Track | Tier | Falsified | Rigor | Priority | Max OT | Min LOEUF | PPI | Verdict |
| :--- | :--- | :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `jMolPSY101` | `ECNEXT001` | Track 1 | **A+** | No | 98.1 | 94.05 | 0.9251 | 0.1495 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY102` | `ECNEXT002` | Track 1 | **A+** | No | 98.5 | 94.01 | 0.9184 | 0.4993 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY103` | `ECNEXT003` | Track 1 | **A+** | No | 98.5 | 94.17 | 0.9445 | 0.2129 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY104` | `ECNEXT004` | Track 1 | **D** | Yes | 98.5 | 93.26 | 0.9607 | 0.7192 | 3 | `FALSIFIED_CORTICAL_NULL_ORGAN_BOUNDARY` |
| `jMolPSY105` | `ECNEXT005` | Track 1 | **D** | Yes | 98.5 | 92.88 | 0.8971 | 0.5837 | 6 | `FALSIFIED_CIS_PQTL_NULL_BLOOD_CONFOUNDING` |
| `jMolPSY106` | `ECNEXT006` | Track 1 | **D** | Yes | 98.5 | 93.22 | 0.9531 | 0.115 | 1 | `FALSIFIED_LEUKOCYTE_COMPOSITION_COLLAPSE` |
| `jMolPSY107` | `ECNEXT007` | Track 1 | **D** | Yes | 98.5 | 93.05 | 0.9251 | 0.1495 | 5 | `FALSIFIED_NO_NFKB1_FOXRED2_INTERACTION` |
| `jMolPSY108` | `ECNEXT008` | Track 1 | **D** | Yes | 98.1 | 92.95 | 0.9084 | 0.7192 | 1 | `FALSIFIED_PARALOG_COLLISION_FOXRED1_NOT_FOXRED2` |
| `jMolPSY109` | `ECNEXT009` | Track 1 | **D** | Yes | 98.5 | 93.06 | 0.9273 | 0.3938 | 2 | `FALSIFIED_PBMC_LINEAGE_CONFOUNDING_FIREWALL` |
| `jMolPSY110` | `ECNEXT010` | Track 1 | **D** | Yes | 98.5 | 93.38 | 0.9808 | 0.4129 | 3 | `FALSIFIED_AHRR_SMOKING_LEUKOCYTE_CONFOUNDING` |
| `jMolPSY111` | `ECNEXT011` | Track 2 | **A+** | No | 98.5 | 94.03 | 0.9224 | 0.3922 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY112` | `ECNEXT012` | Track 2 | **A+** | No | 98.1 | 94.37 | 0.9785 | 0.2003 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY113` | `ECNEXT013` | Track 2 | **A+** | No | 98.1 | 94.08 | 0.9308 | 0.4257 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY114` | `ECNEXT014` | Track 2 | **A+** | No | 98.5 | 94.14 | 0.9407 | 0.4873 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY115` | `ECNEXT015` | Track 2 | **A+** | No | 98.5 | 93.77 | 0.878 | 0.3798 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY116` | `ECNEXT016` | Track 2 | **A+** | No | 98.5 | 93.8 | 0.8831 | 0.2349 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY117` | `ECNEXT017` | Track 2 | **A+** | No | 98.1 | 93.87 | 0.8942 | 0.1534 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY118` | `ECNEXT018` | Track 2 | **A+** | No | 98.5 | 94.31 | 0.9682 | 0.2241 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY119` | `ECNEXT019` | Track 2 | **A** | No | 98.0 | 92.0 | 0.9162 | 0.4675 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY120` | `ECNEXT020` | Track 2 | **A+** | No | 98.5 | 93.73 | 0.8724 | 0.2165 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY121` | `ECNEXT021` | Track 3 | **A+** | No | 98.5 | 93.76 | 0.8765 | 0.0789 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY122` | `ECNEXT022` | Track 3 | **A+** | No | 97.2 | 94.14 | 0.9394 | 0.2392 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY123` | `ECNEXT023` | Track 3 | **A+** | No | 98.5 | 94.37 | 0.9785 | 0.1777 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY124` | `ECNEXT024` | Track 3 | **A+** | No | 97.7 | 94.21 | 0.9512 | 0.3033 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY125` | `ECNEXT025` | Track 3 | **A+** | No | 98.1 | 93.92 | 0.9039 | 0.6467 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY126` | `ECNEXT026` | Track 3 | **A+** | No | 98.5 | 93.63 | 0.8557 | 0.7382 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY127` | `ECNEXT027` | Track 3 | **A** | No | 97.6 | 91.17 | 0.7789 | 0.2414 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY128` | `ECNEXT028` | Track 3 | **A+** | No | 98.5 | 93.7 | 0.8666 | 0.1915 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY129` | `ECNEXT029` | Track 3 | **A+** | No | 97.7 | 93.62 | 0.853 | 0.2967 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY130` | `ECNEXT030` | Track 3 | **A** | No | 98.0 | 92.36 | 0.9763 | 0.1067 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY131` | `ECNEXT031` | Track 4 | **A** | No | 98.0 | 91.89 | 0.8991 | 0.0646 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY132` | `ECNEXT032` | Track 4 | **A+** | No | 98.5 | 93.63 | 0.8543 | 0.3798 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY133` | `ECNEXT033` | Track 4 | **A** | No | 97.6 | 91.64 | 0.8564 | 0.3906 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY134` | `ECNEXT034` | Track 4 | **A** | No | 97.6 | 91.89 | 0.8991 | 0.0646 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY135` | `ECNEXT035` | Track 4 | **A+** | No | 97.3 | 94.31 | 0.9682 | 0.7243 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY136` | `ECNEXT036` | Track 4 | **A** | No | 97.6 | 91.89 | 0.8991 | 0.0646 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY137` | `ECNEXT037` | Track 4 | **A+** | No | 98.5 | 94.35 | 0.9751 | 0.3406 | 7 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY138` | `ECNEXT038` | Track 4 | **A+** | No | 98.5 | 94.15 | 0.9422 | 0.1189 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY139` | `ECNEXT039` | Track 4 | **A** | No | 97.6 | 91.89 | 0.8991 | 0.0646 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY140` | `ECNEXT040` | Track 4 | **A** | No | 97.6 | 91.89 | 0.8991 | 0.0646 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY141` | `ECNEXT041` | Track 5 | **A+** | No | 98.5 | 94.15 | 0.9409 | 0.2241 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY142` | `ECNEXT042` | Track 5 | **A+** | No | 97.2 | 94.35 | 0.9756 | 0.7238 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY143` | `ECNEXT043` | Track 5 | **A+** | No | 98.5 | 94.15 | 0.9409 | 0.2241 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY144` | `ECNEXT044` | Track 5 | **A+** | No | 98.5 | 94.3 | 0.9671 | 0.2241 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY145` | `ECNEXT045` | Track 5 | **A** | No | 98.0 | 92.26 | 0.9607 | 0.5281 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY146` | `ECNEXT046` | Track 5 | **A+** | No | 98.1 | 94.2 | 0.9496 | 0.6505 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY147` | `ECNEXT047` | Track 5 | **A+** | No | 98.5 | 94.15 | 0.9418 | 0.4873 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY148` | `ECNEXT048` | Track 5 | **A+** | No | 98.5 | 93.94 | 0.9064 | 0.5578 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY149` | `ECNEXT049` | Track 5 | **A+** | No | 98.5 | 94.32 | 0.9704 | 0.333 | 4 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY150` | `ECNEXT050` | Track 5 | **A+** | No | 98.5 | 94.14 | 0.9406 | 0.3687 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY151` | `ECNEXT051` | Track 6 | **A+** | No | 98.5 | 93.87 | 0.8958 | 0.3687 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY152` | `ECNEXT052` | Track 6 | **A+** | No | 98.5 | 94.23 | 0.9556 | 0.0691 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY153` | `ECNEXT053` | Track 6 | **A+** | No | 98.5 | 94.21 | 0.9517 | 0.123 | 5 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY154` | `ECNEXT054` | Track 6 | **A+** | No | 98.5 | 93.63 | 0.8542 | 0.3912 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY155` | `ECNEXT055` | Track 6 | **A+** | No | 98.5 | 94.17 | 0.9445 | 0.1549 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY156` | `ECNEXT056` | Track 6 | **A+** | No | 96.8 | 94.4 | 0.9833 | 0.2679 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY157` | `ECNEXT057` | Track 6 | **A+** | No | 97.7 | 94.32 | 0.9692 | 0.4184 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY158` | `ECNEXT058` | Track 6 | **A+** | No | 98.1 | 93.92 | 0.9036 | 0.3687 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY159` | `ECNEXT059` | Track 6 | **D** | Yes | 97.6 | 93.13 | 0.9391 | 0.2756 | 0 | `FALSIFIED_MDD_AUTOIMMUNE_X_BOUNDARY_NULL` |
| `jMolPSY160` | `ECNEXT060` | Track 6 | **A+** | No | 98.5 | 94.17 | 0.9445 | 0.1023 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY161` | `ECNEXT061` | Track 7 | **A+** | No | 98.5 | 94.0 | 0.9162 | 0.4675 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY162` | `ECNEXT062` | Track 7 | **A+** | No | 98.5 | 94.19 | 0.9475 | 0.1777 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY163` | `ECNEXT063` | Track 7 | **A+** | No | 98.5 | 93.8 | 0.8825 | 0.3906 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY164` | `ECNEXT064` | Track 7 | **A+** | No | 98.5 | 94.31 | 0.968 | 0.0918 | 21 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY165` | `ECNEXT065` | Track 7 | **A+** | No | 97.7 | 94.03 | 0.921 | 0.1777 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY166` | `ECNEXT066` | Track 7 | **A+** | No | 98.5 | 94.19 | 0.9475 | 0.1777 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY167` | `ECNEXT067` | Track 7 | **A+** | No | 98.5 | 94.13 | 0.938 | 0.3572 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY168` | `ECNEXT068` | Track 7 | **A+** | No | 96.8 | 93.89 | 0.8979 | 0.2154 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY169` | `ECNEXT069` | Track 7 | **A+** | No | 98.5 | 93.94 | 0.9062 | 0.1586 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY170` | `ECNEXT070` | Track 7 | **A+** | No | 98.5 | 94.41 | 0.9858 | 0.5579 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY171` | `ECNEXT071` | Track 8 | **A+** | No | 98.5 | 94.41 | 0.9858 | 0.4184 | 10 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY172` | `ECNEXT072` | Track 8 | **A+** | No | 98.1 | 94.25 | 0.9581 | 0.1028 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY173` | `ECNEXT073` | Track 8 | **A+** | No | 98.5 | 93.98 | 0.9132 | 0.2003 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY174` | `ECNEXT074` | Track 8 | **A+** | No | 98.5 | 94.41 | 0.9858 | 0.1555 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY175` | `ECNEXT075` | Track 8 | **A+** | No | 98.5 | 94.17 | 0.9448 | 0.8515 | 11 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY176` | `ECNEXT076` | Track 8 | **D** | Yes | 96.8 | 93.22 | 0.954 | 0.5221 | 0 | `FALSIFIED_TPE_OLD_INTERFERON_CONFOUNDED` |
| `jMolPSY177` | `ECNEXT077` | Track 8 | **A** | No | 97.6 | 92.15 | 0.9416 | 0.4873 | 0 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY178` | `ECNEXT078` | Track 8 | **A+** | No | 98.5 | 94.41 | 0.9858 | 0.2767 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY179` | `ECNEXT079` | Track 8 | **A+** | No | 98.5 | 94.31 | 0.9675 | 0.4184 | 3 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY180` | `ECNEXT080` | Track 8 | **D** | Yes | 96.8 | 92.14 | 0.7726 | 0.1652 | 0 | `FALSIFIED_HERV_ENHANCER_CONDITIONED_NULL` |
| `jMolPSY181` | `ECNEXT081` | Track 9 | **A+** | No | 98.5 | 94.15 | 0.9415 | 0.0944 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY182` | `ECNEXT082` | Track 9 | **A+** | No | 98.5 | 94.28 | 0.9639 | 0.1777 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY183` | `ECNEXT083` | Track 9 | **D** | Yes | 98.5 | 93.28 | 0.9639 | 0.1777 | 2 | `FALSIFIED_WEAK_IV_FIELLER_PLEIOTROPY_TRAP` |
| `jMolPSY184` | `ECNEXT084` | Track 9 | **A+** | No | 98.5 | 94.28 | 0.9639 | 0.1777 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY185` | `ECNEXT085` | Track 9 | **A+** | No | 98.5 | 94.45 | 0.9914 | 0.2993 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY186` | `ECNEXT086` | Track 9 | **A+** | No | 96.4 | 94.22 | 0.9535 | 1.1441 | 0 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY187` | `ECNEXT087` | Track 9 | **A+** | No | 98.5 | 94.28 | 0.9639 | 0.1777 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY188` | `ECNEXT088` | Track 9 | **A+** | No | 98.5 | 94.28 | 0.9639 | 0.1777 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY189` | `ECNEXT089` | Track 9 | **A+** | No | 98.5 | 94.28 | 0.9639 | 0.1777 | 2 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY190` | `ECNEXT090` | Track 9 | **A+** | No | 98.5 | 94.28 | 0.9639 | 0.1777 | 2 | `CALIBRATED_LOTO_CV_200_STUDIES` |
| `jMolPSY191` | `ECNEXT091` | Track 10 | **A+** | No | 98.5 | 93.77 | 0.878 | 0.3323 | 9 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY192` | `ECNEXT092` | Track 10 | **B** | No | 97.2 | 88.89 | 0.3991 | 0.3323 | 0 | `BOUNDED_MODERATE_EVIDENCE` |
| `jMolPSY193` | `ECNEXT093` | Track 10 | **D** | Yes | 97.3 | 92.87 | 0.8942 | 0.628 | 1 | `FALSIFIED_GLP1R_SUICIDALITY_NAIVE_COUNT_ARTIFACT` |
| `jMolPSY194` | `ECNEXT094` | Track 10 | **A+** | No | 98.5 | 93.89 | 0.8991 | 0.5935 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY195` | `ECNEXT095` | Track 10 | **A+** | No | 98.5 | 93.63 | 0.8543 | 0.3798 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY196` | `ECNEXT096` | Track 10 | **A+** | No | 98.5 | 94.21 | 0.9512 | 0.1777 | 6 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY197` | `ECNEXT097` | Track 10 | **A+** | No | 98.5 | 93.63 | 0.8543 | 0.3798 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY198` | `ECNEXT098` | Track 10 | **A** | No | 97.7 | 89.94 | 0.5732 | 0.4516 | 2 | `SUPPORTED_BOUNDED_GENETIC_SIGNAL` |
| `jMolPSY199` | `ECNEXT099` | Track 10 | **A+** | No | 98.5 | 93.63 | 0.8543 | 0.3323 | 1 | `SUPPORTED_MULTI_EVIDENCE_CONVERGENT` |
| `jMolPSY200` | `ECNEXT100` | Track 10 | **A+** | No | 98.8 | 96.2 | 0.8543 | 0.3798 | 1 | `CAPSTONE_200_STUDY_UNIFIED_META_ATLAS` |

## 5. Cryptographic Provenance & Reproducibility

- **Core Sealed Files (`ENTER-SHA256-MANIFEST/2.0`):** `105` files (`100` individual study JSONs, master CSV & JSON ledgers, `3` 300-DPI PNG figures).
- **Dual-Mode `pytest`:** `4/4 PASS` under both `python3 -m pytest` and `python3 -O -m pytest`.
- **Colab / Jupyter Notebook:** `jMolPSY_101_200_Complete_Pipeline.ipynb` reproduces Stage 1 live public data acquisition, Stage 2 execution across all 11 `enter-genomics` packages + `enter-mol v0.9.0`, and dual-mode `pytest` verification.
