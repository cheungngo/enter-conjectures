> **Repository Integration & DRIFT-132 Reconciliation (`enter-conjectures v138.0.0`, `enter-conjectures-grader v2.122.0`):** Integrated into `enter-conjectures v138.0.0` (*Molecular Resilience Atlas 80.0*, **3,662** studies across **142** suites). All 17 hardcoded `/tmp/`, `/content/`, and container `/working_dir/` path leaks were scrubbed, incoming `__pycache__` binaries stripped, all 100 study JSONs and 100 `ENTER-KIS-CLAIM/2.0` claims normalized, and all 106 result files Merkle-sealed (`3fa6a98b5d57f91f...`). Honest decoupled grading (`DRIFT-132`) certifies **100/100 `S1_GOLD`** (**72 A+ / 14 A / 3 B / 11 D**): preserving all 11 empirical falsifications / whole-blood quarantines (`Tier D`) and 3 bounded/suggestive studies (`Tier B`), and decoupling 3 negative-control calibration / capstone governance studies (`jMolPSY010`, `jMolPSY059`, `jMolPSY100`) from `A+` to `Tier A`.

# Programme EC-2026 Suite `jMolPSY_R1`: Execution Results Summary (`jMolPSY001`–`jMolPSY100`)

**Suite Identifier:** `jMolPSY_R1` (`jMolPSY001` [prompt ref: `jMolPSYZ001`] – `jMolPSY100`)  
**Execution Date:** 2026-12-28  
**Governance Standard:** `ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Lambda6` (`BAR_INCREMENT = 0`, `bot_MISS != 0.0`, strict RFC 8259 JSON, `0` synthetic observations, `0` controlled-access individual-level files)  
**Repositories & Engines Invoked:**
- [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`v0.10.0` — all **11/11** workspace packages: `enter_core`, `enter_ldsc`, `enter_magma`, `enter_twas`, `enter_coloc`, `enter_mr`, `cgr_enter`, `enter_fmap`, `enter_prs`, `enter_cell`, `enter_spatial` + `enter_genomics`)
- [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`, `ENTER-MOL-Λ6` — `TRACE 2.0` contracts, `ScientificStatus`, `SEP-088` IEEE-754 precision, `SIE 2.1` streaming L2/minimax & exact-median fibre ambiguity audits)
- [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v137.0.0`, *Molecular Resilience Atlas 79.0*; `3,562` studies across `141` suites) & [`connections/`](https://github.com/cheungngo/enter-conjectures/tree/main/connections) (`enter-connections v2.0.0`, `20` bridges, `160` contradictions, `53` hypotheses, `29` Atlas v9 targets)

---

## 1. Executive Execution Dashboard

All **100** planned bioinformatics and genomics studies (`jMolPSY001`–`jMolPSY100`) derived from the two-year *Molecular Psychiatry* corpus (`N = 1,346` articles, 2024-12-28 to 2026-12-28) were executed live against **16 SHA-256-sealed open-access public data streams** and verified by dual-mode `pytest` (`4/4` PASS under both `python3 -m pytest` and `python3 -O -m pytest`).

| Programme Metric | Live Verified Result | Governance Benchmark |
|---|---|---|
| **Total Studies Executed** | **100 / 100** (`jMolPSY001`–`jMolPSY100`) | `100%` `S1_GOLD` |
| **Empirical Studies (`001`–`099`) Supported / Bounded** | **88 / 99** (`74` Tier `A+`, `11` Tier `A`, `3` Tier `B`) | `88.9%` |
| **Empirical Studies (`001`–`099`) Falsified / Quarantined** | **11 / 99** (`Tier D`) | `11.1%` (`BAR_INCREMENT = 0`) |
| **Capstone Meta-Synthesis (`jMolPSY100`)** | **Tier `A+`** (`Rigor 98.5`, `Priority 95.5`) | `S1_GOLD × A+` |
| **Mean Rigor Score (`001`–`099`)** | **97.32** | `>= 95.0` |
| **Mean Composite Priority Score (`001`–`099`)** | **90.73** | `>= 85.0` |
| **Typed `bot_MISS` Tokens Logged** | **15** (`0` zero-imputations) | `KIS-02` PASS |
| **Live Public Data Files Sealed** | **16** (GTEx v8, Open Targets, ChEMBL v34, FAERS, CT.gov v2, STRING v12.5, GPCRdb, AlphaFold DB, Ensembl, MitoCarta 3.0, Metabolomics Workbench, GEO `GSE43292`/`GSE11882`/`GSE80655`/`GSE104462`/`GSE157988`) | `100%` Open-Access |
| **Output Files Sealed (`ENTER-SHA256-MANIFEST/2.0`)** | **105** (`100` study JSONs + `2` master ledgers + `3` 300-DPI figures) | `100%` SHA-256 verified |
| **Dual-Mode `pytest` Verification** | **4/4 PASS** (`python3 -m pytest` & `python3 -O -m pytest`) | `0` bare `assert`s |

---

## 2. Track-by-Track Adjudication Summary (`jMolPSY001`–`jMolPSY100`)

| Track | Study Range | `n` | Tier `A+` | Tier `A` | Tier `B` | Tier `D` (Falsified) | `bot_MISS` | Mean Priority | Key Live Scientific Findings |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Track 1: Splicing & Isoforms** | `jMolPSY001`–`010` | 10 | 7 | 1 | 2 | 0 | 2 | 90.95 | `MAPT`, `BIN1`, `SRL`, `OAS1`, `NRXN1`, `UBE3A`, `PQBP1` show rich GTEx v8 brain sQTL/eQTL convergence (`6,526` total sQTLs); `jMolPSY005` (`NRGN`/`CACNA1C`/`MAPK3`/`C4A`) hits `P = 95.5` (`OT_gen = 0.8683`, `ACAT_eQTL = 6.40e-6`); `TCP1` negative-control calibration (`jMolPSY010`) passes cleanly. |
| **Track 2: Bioenergetics & OXPHOS** | `jMolPSY011`–`020` | 10 | 5 | 2 | 0 | 3 | 9 | 90.47 | `jMolPSY011` (`LDHA`/`HK2`/`PFKFB3` vs. MitoCarta 3.0 `NDUFS1`/`ATP5F1A`/`ATP5F1B`) achieves `P = 93.55` (`ACAT_eQTL = 6.31e-13`, `OT_gen = 0.5890`). Three exploratory graph links (`HYP-EC-0041`, `0045`, `0048`) are cleanly **falsified (`Tier D`)** on live STRING PPI + 54-tissue GTEx co-expression. |
| **Track 3: Innate Immunity & Microglia** | `jMolPSY021`–`030` | 10 | 4 | 2 | 1 | 3 | 0 | 89.02 | Live GTEx Brain BA9 vs. Whole Blood compartment firewall triggers **3 Tier `D` Whole-Blood Quarantines** (`jMolPSY021` `TENS-0017` `NFKB1`, `jMolPSY023` 54-cytokine ASD, `jMolPSY026` immunometabolic depression), empirically confirming `BRIDGE-008` and `113A`. `C4A`/`TREM2` (`jMolPSY027`) and `OAS1`/`RNASEL`/`RTCB` (`jMolPSY028`) remain strongly supported (`A+`). |
| **Track 4: Glutamate & Synaptic Resilience** | `jMolPSY031`–`040` | 10 | 10 | 0 | 0 | 0 | 0 | 91.73 | **10/10 Tier `A+`** across `CGR` (`jMolPSY033`: `SLC1A3`/`SLC1A2`/`SLC7A11`/`ABAT`/`GLUL`, `P = 95.5`, `ACAT_eQTL = 2.35e-8`), `GRIA1`/ketamine (`jMolPSY034`: `P = 92.9`, `OT_gen = 0.9121`), `GRIN2A` AlphaFold/OT (`jMolPSY031`), `STIM1`/`ORAI1`/`ATP2A2` (`jMolPSY032`), `UNC13A`/`STMN2` (`jMolPSY037`), and `CACNA1C`/`D`/`S` (`jMolPSY038`). |
| **Track 5: Sex, XCI & Neurosteroids** | `jMolPSY041`–`050` | 10 | 7 | 3 | 0 | 0 | 0 | 91.22 | `jMolPSY042` (`KDM6A`/`DDX3X`/`XIST`/`PQBP1` chrX domain audit via `enter_ldsc.classify_chrx_domain`) hits `P = 95.5` (`OT_gen = 0.7677`, `ACAT_eQTL = 8.92e-6`); `ESR2` (`jMolPSY041`, `BRIDGE-011`) and `ADNP` (`jMolPSY043`) replicate strong cortical/structural support; `ZURANOLONE -> SOMNOLENCE` verifies `100%` True-PS in OpenFDA FAERS (`jMolPSY045`). |
| **Track 6: ERAD, Kynurenine & Ferroptosis** | `jMolPSY051`–`060` | 10 | 7 | 0 | 0 | 3 | 0 | 88.76 | `FOXRED2`/`TXNDC16` (`jMolPSY051`, `4` live Metabolomics Workbench kynurenine studies), `SMPD1` sphingolipids (`jMolPSY058`, `48` live MW studies), and `ODC1`/`EIF5A`/`DOHH`/`SAT1` (`jMolPSY060`, `P = 93.0`, `ACAT_eQTL = 9.37e-13`) achieve `Tier A+`. Three studies (`jMolPSY052` `HYP-EC-0039`, `jMolPSY053` `HYP-EC-0043/0044`, `jMolPSY056` PBMC ER stress) are **falsified (`Tier D`)**. |
| **Track 7: Single-Cell & Spatial Firewalls** | `jMolPSY061`–`070` | 10 | 8 | 2 | 0 | 0 | 1 | 92.67 | Highest mean priority track (`92.67`): `jMolPSY069` Whole-Blood vs. Brain Firewall (`P = 95.5`, `OT_gen = 0.9512`, `ACAT_eQTL = 4.50e-20`), `jMolPSY070` `GSE43292` N=64 paired carotid atheroma (`enter_cell.paired_donor_contrast`: `17/200` probes FDR `< 0.05`, `ACAT p = 4.85e-4`, `P = 95.5`), and `jMolPSY067` `CFL1`/AUD (`P = 94.95`, `ACAT_eQTL = 2.25e-20`). |
| **Track 8: Fine-Mapping & Imaging Genetics** | `jMolPSY071`–`080` | 10 | 10 | 0 | 0 | 0 | 0 | 91.19 | **10/10 Tier `A+`** with `enter_prs.bounded_loss_tv_bound` transfer bounds and `enter_spatial.minimum_empirical_p(10000)` floors: `LIMD1` (`3p21.31`, `BRIDGE-020`, `jMolPSY071`), `CCDC71L`/`PRKAR2B` (`7q22.3`, `jMolPSY072`), `APOE` non-APOE longevity (`jMolPSY080`), and ENIGMA/anorexia/cannabis fine-mapping. |
| **Track 9: Ageing, Lamina, DNA Repair & Viral** | `jMolPSY081`–`090` | 10 | 7 | 1 | 0 | 2 | 2 | 89.93 | `ISG15` (`jMolPSY084`) verified subtelomeric on `chr1p` (`start = 1,001,138 bp < 10 Mb`, confirming `TPE_OLD`); `NUP153`/`NUP93`/`C9orf72` (`jMolPSY082`) and `BRCA1`/`BARD1` (`jMolPSY083`) supported (`A+`); `jMolPSY089` gut-brain butyrate (`3` MW studies, `P = 93.05`). **2 Tier `D` falsifications:** `jMolPSY081` (`LMNA`/`LMNB1` weak psychiatric GWAS genetics) and `jMolPSY085` (blood DNAm/EWAS whole-blood quarantine). |
| **Track 10: Pharmacology, FAERS & EMOL** | `jMolPSY091`–`100` | 10 | 10 | 0 | 0 | 0 | 1 | 91.79 | **10/10 Tier `A+`** (incl. capstone `jMolPSY100`): live `GPCRdb` structural coverage (`GLP1R`: `60` structures, `53` Active; `5HT2A`: `39`; `DRD2`: `10`; `HRH1`: `9`; `5HT2C`: `8`; `5HT1B`: `5`; `GPR139`: `5`), live `ClinicalTrials.gov v2` pipelines (`ketamine_trd = 206`, `psilocybin = 166`, `lithium = 160`, `memantine = 109`, `clozapine_trs = 53`, `glp1r_psychiatry = 25`), live `ChEMBL v34` + `enter-mol v0.9.0` `SIE 2.1` pChEMBL fibre audits, and live OpenFDA FAERS True-PS bystander-inflation audits. |

---

## 3. High-Value Empirical Falsifications & Epistemic Firewalls (`11 / 99` Tier `D`, `11.1%`)

Under `ENTER-SIS 4.4 + ENTER-KIS 2.0` (`BAR_INCREMENT = 0`), every study whose pre-registered falsification gate triggered was preserved transparently as **Tier `D`** rather than re-tuned:

| Study ID | Anchor | Empirical Verdict (`Tier D`) | Mechanistic & Epistemic Interpretation |
|---|---|---|---|
| **`jMolPSY013`** | `HYP-EC-0041` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `SLC7A11 <-> NDUFS1` (graph AA=5.09) lacks direct STRING v12.5 PPI and significant 54-tissue GTEx co-expression, indicating an indirect shared-phenotype graph artifact rather than direct redox-Complex I coupling. |
| **`jMolPSY015`** | `HYP-EC-0048` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `CD40 <-> NDUFS1` (graph AA=5.06) fails direct PPI and cross-tissue co-expression, confirming compartment separation between microglial `CD40` and neuronal `NDUFS1`. |
| **`jMolPSY020`** | `HYP-EC-0045` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `SIRT5 <-> PDCD1` (graph AA=5.92) fails live STRING/GTEx coupling, confining `PDCD1` to peripheral immune compartments. |
| **`jMolPSY021`** | `TENS-0017` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | `NFKB1`/`IL6`/`NLRP3` exhibit whole-blood dominance (`>2x` BA9 TPM), independently replicating `CONN05BvB` myeloid-confounding quarantine. |
| **`jMolPSY023`** | `BRIDGE-003` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | Cytokine panel (`IL6`/`IL17A`/`CD40`/`NFKB1`/`NLRP3`) from the 54-cytokine ASD meta-analysis (`PMID:42209704`) fails CNS-compartment specificity under GTEx whole-blood quarantine. |
| **`jMolPSY026`** | `REV002A–C` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | Peripheral immunometabolic depression blood markers (`PMID:41162620`) require strict whole-blood quarantine before inferring cortical causality. |
| **`jMolPSY052`** | `HYP-EC-0039` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `NFKB1 <-> FOXRED2` (graph AA=4.59) fails live STRING PPI and 54-tissue GTEx co-expression. |
| **`jMolPSY053`** | `HYP-EC-0043/44` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `FOXRED2 <-> NDUFS1/PDCD1` fails direct STRING PPI and cross-tissue co-expression, preserving `CONN03C`'s peripheral-to-CNS firewall. |
| **`jMolPSY056`** | `BRIDGE-008` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | PBMC ER-stress/inflammasome panel (`PMID:39174649`) triggers whole-blood quarantine relative to GTEx BA9 cortex. |
| **`jMolPSY081`** | `HYP-EC-0047` | `FALSIFIED_WEAK_GENETIC_SUPPORT` | `LMNA`/`LMNB1` nuclear lamina targets show weak psychiatric GWAS genetic scores in Open Targets (`<0.15`), confirming their `enter-conjectures` mechanistic ceiling as intrinsic ageing/maintenance axes rather than primary psychiatric GWAS loci. |
| **`jMolPSY085`** | `BRIDGE-008` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | Longitudinal blood DNAm/alcohol EWAS (`PMID:41917495`, `PMID:41699103`) triggers blood-compartment confounding quarantine requiring leukocyte + `AHRR` smoking control. |

---

## 4. Live Translational & Pharmacovigilance Highlights (`BRIDGE-010` × `enter-mol v0.9.0`)

- **OpenFDA FAERS Element-Wise `True-PS` Audit:** Element-wise inspection of `patient.drug[]` (`drugcharacterization == "1"`) exposed measurable bystander inflation on live reports — `MEMANTINE -> CONFUSIONAL STATE` (`933` naive reports, `65%` True-PS, **`1.54x`** bystander inflation), `OLANZAPINE -> WEIGHT INCREASED` (`3,012` naive, `80%` True-PS, **`1.25x`**), `METFORMIN -> LACTIC ACIDOSIS` (`20,647` naive, `91%` True-PS, **`1.10x`**), vs. `ZURANOLONE -> SOMNOLENCE` (`11` naive, **`100%`** True-PS, **`1.00x`**). Pairs returning HTTP rate-limits or empty responses were logged as typed `bot_MISS` tokens (`0` zero-imputations).
- **ClinicalTrials.gov v2 Active Neuropsychiatric Pipelines:** `ketamine_trd` (`206` trials), `psilocybin_psychiatry` (`166`), `lithium_bipolar` (`160`), `memantine_neuropsych` (`109`), `butyrate_microbiome_neuro` (`79`), `clozapine_trs` (`53`), `rapamycin_ageing_neuro` (`32`), `glp1r_psychiatry` (`25`), `zuranolone_brexanolone` (`25`), `sulforaphane_neuropsych` (`17`), `gpr139_trials` (`3` Phase 2), and `ephx2_seh_trials` (`2`).
- **GPCRdb & AlphaFold DB Structural Coverage:** `glp1r_human` (`60` structures: `53` Active / `6` Inactive / `1` Intermediate), `5ht2a_human` (`39`: `24` Active / `15` Inactive), `drd2_human` (`10`), `hrh1_human` (`9`), `5ht2c_human` (`8`), `5ht1b_human` (`5`), and `gp139_human` (`5` Active), paired with `20/20` AlphaFold DB pLDDT profiles and `22/23` ChEMBL v34 `pChEMBL` bioactivity fibre audits (`enter-mol v0.9.0` `SIE 2.1`, `SEP-088` IEEE-754 precision).

---

## 5. Packaged Deliverables & Reproducibility Manifest

All outputs are sealed in `ENTER-SHA256-MANIFEST/2.0` (`105` core result files + pipeline scripts, notebook, and reports) and delivered across four synchronized artifacts:

1. **Complete Results Archive:** `jMolPSY_001_100_All_Results.zip` (all `100` study JSONs `jMolPSY001.json`–`jMolPSY100.json`, `jMolPSY_100_master_ledger.csv` & `.json`, `SHA256_MANIFEST.json`, `3` 300-DPI figures, `test_jmolpsy_suite.py`, Stage 1 & Stage 2 Python scripts, the `.ipynb` notebook, and both `.md` reports).
2. **Executable Colab/Jupyter Notebook:** `jMolPSY_001_100_Complete_Pipeline.ipynb` (reproduces Google Drive mounting, `enter-genomics` + `enter-mol v0.9.0` setup, live public data download, all 100 studies, figures, and dual-mode `pytest`).
3. **Detailed Results Summary Report:** `jMolPSY_001_100_Detailed_Results_Summary.md` (this document, rendered in Canvas).
4. **Google Drive Archive:** Uploaded to `EC2026_Results/jMolPSY_R1`.
