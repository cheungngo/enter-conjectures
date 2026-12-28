# Programme EC-2026 Wave 3: 100 Open-Access Bioinformatics & Statistical Genomics Study Plans (`ECW3_001`–`ECW3_100` / `jMolPSY201`–`jMolPSY300`)

**Prepared:** December 28, 2026  
**Inspiration Corpus:** [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v137.0.0`, *Molecular Resilience Atlas 79.0*, `3,562` studies across `141` suites including `rHerbs_R2`, `rHMed_W2`, `rSup`, `rOnc`, `EMOL01`–`EMOL11`, `083D`, `086`, `097D`, `102A`–`105A`, `110H`, `111A`) + Completed Waves 1–2 (`jMolPSY001`–`jMolPSY200`: `200/200` `S1_GOLD`, `23/198` Tier `D` falsifications, `LOTO-CV` AUROC `0.9175` / Brier `0.05628`)  
**Algorithmic Stack:** [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`v0.10.0`, all 11 packages) & [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`, `ENTER-MOL-Λ6` & `SIE 2.1` under `SEP-088`)  
**Governance Standard:** `ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6` — 100% open-access public datasets, zero controlled-access individual-level files, zero synthetic biological observations, `bot_MISS != 0.0`, `BAR_INCREMENT = 0`, RFC 8259 JSON, `ENTER-SHA256-MANIFEST/2.0`, and dual-mode `pytest`

---

## 1. Strategic Architecture: 10 Untapped Multi-Omic Frontiers Beyond Waves 1–2

Whereas Wave 1 (`jMolPSY001`–`jMolPSY100`) mapped two years of *Molecular Psychiatry* (`1,346` articles) onto `enter-connections v2.0.0`, and Wave 2 (`jMolPSY101`–`jMolPSY200`) adjudicated Wave-1 Tier `D` falsifications, unresolved `TENS` contradictions, nuclear-pore/splicing, mitochondrial ageing, sex/XCI, ER Ca²⁺, oncology–brain inverse comorbidity, and GPCR/FAERS pharmacology, **Wave 3 (`ECW3_001`–`ECW3_100` / `jMolPSY201`–`jMolPSY300`)** opens **10 orthogonal open-access multi-omic axes** with zero overlap against Waves 1–2:

| Track | Study IDs | Wave-3 Alias | Core Multi-Omic Frontier | Primary EC-2026 Inspirations |
| :--- | :--- | :--- | :--- | :--- |
| **Track 1** | `ECW3_001`–`ECW3_010` | `jMolPSY201`–`jMolPSY210` | Circadian Clock, Sleep Architecture & Chronobiology Genomics | `BRIDGE-002`, `086`, `107B`, `rDrugN` |
| **Track 2** | `ECW3_011`–`ECW3_020` | `jMolPSY211`–`jMolPSY220` | Gut–Brain Axis, Microbial Metabolites & Phytochemical Genomics | `rHerbs_R2`, `rHMed_W2`, `rSup`, `BRIDGE-006` |
| **Track 3** | `ECW3_021`–`ECW3_030` | `jMolPSY221`–`jMolPSY230` | 3D Chromatin (`Hi-C`), `ABC` Enhancers & Non-Coding `lncRNA`/`miRNA` | `TENS-0018`, `PsychENCODE`, `BRIDGE-001` |
| **Track 4** | `ECW3_031`–`ECW3_040` | `jMolPSY231`–`jMolPSY240` | Proteomics (`pQTLs`), PTMs & CSF/Plasma Biomarker Firewalls | `BRIDGE-008`, `BRIDGE-009`, `110H` |
| **Track 5** | `ECW3_041`–`ECW3_050` | `jMolPSY241`–`jMolPSY250` | Autophagy, Lysosomal Storage (`GBA1`/`GRN`/`TMEM106B`) & Proteostasis | `110H`, `BRIDGE-006`, `TENS-0034` |
| **Track 6** | `ECW3_051`–`ECW3_060` | `jMolPSY251`–`jMolPSY260` | Metabolic–Psychiatric Interface: Insulin, Ketogenesis & Amino Acids | `083D`, `097D`, `REV002C` |
| **Track 7** | `ECW3_061`–`ECW3_070` | `jMolPSY261`–`jMolPSY270` | Rare CNVs, Tandem Repeats (`STRs`), Dosage Sensitivity & Polygenic Interplay | `BRIDGE-019`, `SFARI`, `gnomAD-SV` |
| **Track 8** | `ECW3_071`–`ECW3_080` | `jMolPSY271`–`jMolPSY280` | Neurovascular, Glymphatic (`AQP4`), Retinal-Brain & Vagal Heart–Brain Axis | `EC-001`, `GSE43292`, `BRIDGE-008` |
| **Track 9** | `ECW3_081`–`ECW3_090` | `jMolPSY281`–`jMolPSY290` | Evolutionary Genomics, `HARs`, Archaic Introgression & Zoonomia Constraint | `BRIDGE-001`, `BRIDGE-007`, `Zoonomia` |
| **Track 10** | `ECW3_091`–`ECW3_100` | `jMolPSY291`–`jMolPSY300` | Next-Gen Modalities (PROTACs, `ADAR` RNA Editing, `PharmGKB`/CPIC) & Capstone | `EMOL01`–`EMOL11`, `BRIDGE-010` |

---

## 2. Wave-3 Open-Access Public Dataset & Direct Download Registry

All datasets below are **100% publicly downloadable** via HTTPS, FTP, Zenodo, Figshare, or open REST/GraphQL API (supplementing Wave 1–2's `DS-01`–`DS-40` core registries).

| Dataset ID | Resource / Consortium | Data Type | Direct Download / API URL |
| :--- | :--- | :--- | :--- |
| **W3-01** | Sleep Disorder Knowledge Portal (SDKP / Broad) | Open sleep duration, insomnia, chronotype, OSA GWAS summary stats | https://sleep.hugeamp.org/downloads.html |
| **W3-02** | CircaDB / Circadian Expression Profiles | Mammalian/human circadian transcriptomic rhythmicity tables | http://circadb.hogeneschlab.org/ |
| **W3-03** | MiBioGen Consortium (Open Microbiome GWAS) | 211 gut-microbial taxa GWAS summary statistics (`N=18,340`) | https://mibiogen.gcc.rug.nl/ |
| **W3-04** | Human Metabolome Database (HMDB v5.0) | Open XML/SDF human & microbial metabolite structures & pathways | https://hmdb.ca/downloads |
| **W3-05** | FooDB & COCONUT Natural Products DB | Open phytochemical/dietary compound structures & bioactivities | https://coconut.naturalproducts.net/download |
| **W3-06** | ENCODE SCREEN (cCREs) & 3D Genome / Hi-C | Candidate cis-regulatory elements & tissue chromatin loops | https://screen.encodeproject.org/ |
| **W3-07** | Nasser et al. / Broad ABC Enhancer-Gene Maps | Activity-by-Contact (`ABC`) enhancer-to-gene predictions (131 cell types) | https://www.engreitzlab.org/resources |
| **W3-08** | FANTOM5 CAGE Enhancer & Promoter Atlas | Human brain/organ CAGE TSS & bidirectional enhancer expression | https://fantom.gsc.riken.jp/5/datafiles/latest/ |
| **W3-09** | miRBase v22 & TargetScanHuman v8.0 | Human microRNA annotations & conserved mRNA target predictions | https://www.targetscan.org/vert_80/vert_80_data_download/ |
| **W3-10** | deCODE SomaScan Plasma pQTLs (Ferkingstad 2021) | 4,907 plasma protein cis/trans-pQTL summary statistics (`N=35,559`) | https://www.decode.com/summarydata/ |
| **W3-11** | SCALLOP & UKB-PPP Open pQTL Summary Stats | Olink plasma pQTLs (via GWAS Catalog / Zenodo open mirrors) | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/ |
| **W3-12** | UniProtKB Human Proteome & PTM Annotations | Curated phosphorylation, ubiquitination, glycosylation, disulfide sites | https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/ |
| **W3-13** | PhosphoSitePlus Open Datasets (Academic/Public) | Human phosphorylation, acetylation & ubiquitination site tables | https://www.phosphosite.org/staticDownloads |
| **W3-14** | Human Autophagy Database (HADb) & Lysosome DB | Curated autophagy & lysosomal-proteostasis gene sets | http://www.autophagy.lu/ |
| **W3-15** | MAGIC Consortium (Glycemic Traits GWAS) | Open fasting glucose, fasting insulin, HbA1c, 2h-glucose GWAS | https://magicinvestigators.org/downloads/ |
| **W3-16** | GIANT Consortium (Anthropometric GWAS) | Open BMI, WHR, height summary statistics | https://portals.broadinstitute.org/collaboration/giant/index.php/GIANT_consortium_data_files |
| **W3-17** | gnomAD-SV v4.1 & ClinVar Open FTP | Structural variant allele frequencies & pathogenic CNV/SNV calls | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/ |
| **W3-18** | Collins et al. Dosage Sensitivity (`pHaplo`/`pTriplo`) | Genome-wide haploinsufficiency & triplosensitivity scores (Zenodo) | https://zenodo.org/records/6347673 |
| **W3-19** | WebSTR / EnsembleTR Tandem Repeat Catalog | Human polymorphic short tandem repeat (`STR`) reference & eSTRs | https://webstr.ucsd.edu/ |
| **W3-20** | MEGASTROKE / GIGASTROKE Open GWAS | Multi-ancestry ischemic & small-vessel stroke GWAS summary stats | https://www.megastroke.org/download.html |
| **W3-21** | Zoonomia 241-Mammal Constraint (`PhyloP`) | Base-level evolutionary conservation across 241 placental mammals | https://cglgenomics.ucsc.edu/data/cactus/ |
| **W3-22** | Human Accelerated Regions (`HARs`) & Archaic Introgression | Open HAR BEDs & Neandertal/Denisovan introgression maps | https://github.com/keoughkath/HARs |
| **W3-23** | REDIportal v2 (A-to-I RNA Editing Atlas) | Millions of human `ADAR1`/`ADAR2` RNA editing sites across GTEx | http://srv00.recas.ba.infn.it/atlas/download.html |
| **W3-24** | PharmGKB & CPIC Open Pharmacogenomics | Clinical drug–gene dosing guidelines & star-allele tables | https://www.pharmgkb.org/downloads |
| **W3-25** | PROTAC-DB / Ubiquitin E3 Ligase Expression Atlas | Open ternary-complex / E3-ligase (`CRBN`/`VHL`/`DCAF`) brain expression | http://cadd.zju.edu.cn/protacdb/downloads |
| **W3-26** | Core Wave 1–2 Open Registries (`DS-01`–`DS-40`) | PGC3, FinnGen R11/R12, BBJ, Pan-UKBB, GTEx v8/v10, eQTL Cat R8, SEA-AD, BrainSpan, Open Targets, STRING, ChEMBL, GPCRdb, AlphaFold DB, OpenFDA FAERS, CT.gov v2, GEO | https://pgc.unc.edu/for-researchers/download-results/ |

---

## 3. Track 1: Circadian Clock, Sleep Architecture & Chronobiology Genomics (`ECW3_001`–`ECW3_010`)

### `ECW3_001` (`jMolPSY201`) — Core Transcriptional–Translational Feedback Loop (`CLOCK`/`ARNTL`/`PER1–3`/`CRY1–2`) Pan-Psychiatric Colocalization
- **EC-2026 Anchor:** `BRIDGE-002`, `086` ageing suite, `SDKP`.
- **Target Genes / Pathways:** `CLOCK`, `ARNTL` (`BMAL1`), `PER1`, `PER2`, `PER3`, `CRY1`, `CRY2`, `NPAS2`, `CSNK1D`, `CSNK1E`.
- **Objective & Falsification Boundary:** Run `enter_coloc` and `enter_fmap` across `GTEx` 13 brain tissues and `SDKP` chronotype/insomnia vs. `PGC3` BIP, MDD, and SCZ GWAS to test whether core circadian oscillator genes directly colocalize with bipolar disorder (`PP.H4 >= 0.70`) vs. indirect sleep-duration mediation. Falsified if zero core TTFL genes reach `PP.H4 >= 0.60` with BIP or MDD.
- **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_mr` (bidirectional chronotype ↔ BIP/MDD).
- **Public Datasets & Links:** `W3-01` (https://sleep.hugeamp.org/downloads.html), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/), GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECW3_002` (`jMolPSY202`) — Bidirectional Mendelian Randomization of Chronotype, Insomnia & Sleep Duration on 7 Psychiatric & 3 Neurodegenerative Disorders
- **EC-2026 Anchor:** `BRIDGE-009`, `CONN06B` Fieller firewall.
- **Target Genes / Pathways:** Genome-wide `SDKP` instruments (`RGS16`, `PER2`, `MEIS1`, `PAX8`, `BTBD9`, `HCRTR2`).
- **Objective & Falsification Boundary:** Execute 2-sample bidirectional `enter_mr` (IVW, Weighted Median, Egger, Steiger, Fieller) between morningness/insomnia/short-sleep and SCZ, BIP, MDD, ADHD, ASD, AD, PD, ALS, adjusting for BMI and educational attainment via MVMR. Falsified if insomnia→MDD and morningness→MDD protective effects fail Steiger directionality or collapse under MVMR (`p > 0.05`).
- **Pipeline:** `enter_mr` (MVMR + Fieller) + `enter_ldsc`.
- **Public Datasets & Links:** `W3-01` (https://sleep.hugeamp.org/downloads.html), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/), OpenGWAS (https://gwas.mrcieu.ac.uk/).

### `ECW3_003` (`jMolPSY203`) — `NR1D1`/`NR1D2` (`REV-ERBα/β`) & `RORA`/`RORB` Nuclear-Receptor Circadian–Immune–Metabolic Bridge
- **EC-2026 Anchor:** `BRIDGE-002`, `BRIDGE-003`, `REV002C`.
- **Target Genes / Pathways:** `NR1D1`, `NR1D2`, `RORA`, `RORB`, `RORC`, `NFIL3`, `DBP`, `TEF`, `HLF`, `NLRP3`.
- **Objective & Falsification Boundary:** Test whether `NR1D1`/`RORA` link circadian phase directly to microglial `NLRP3` inflammasome suppression and hepatic/adipose lipid flux via `GTEx` co-expression, `ENCODE` ChIP-seq, and `Open Targets` tractability. Falsified if `NR1D1`–`NLRP3` negative correlation fails (`FDR >= 0.05`) in cortical and myeloid tissues.
- **Pipeline:** `enter_twas` + `enter_coloc` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-02` (http://circadb.hogeneschlab.org/), `W3-06` (https://screen.encodeproject.org/), `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECW3_004` (`jMolPSY204`) — Orexin (`HCRTR1`/`HCRTR2`/`HCRT`) Dual-Receptor Antagonist (`DORA`) Structural & Pharmacovigilance Audit
- **EC-2026 Anchor:** `BRIDGE-010`, `EMOL01`–`EMOL11`, `rDrugN`.
- **Target Genes / Pathways:** `HCRTR1`, `HCRTR2`, `HCRT`, `H1R`/`HRH1`, `GABRA1` (comparators: `suvorexant`, `lemborexant`, `daridorexant`, `zolpidem`, `doxepin`).
- **Objective & Falsification Boundary:** Contrast `GPCRdb` `HCRTR1`/`HCRTR2` structures, `ChEMBL` selectivity ratios, and live `OpenFDA FAERS` True-PS safety (somnolence, sleep paralysis, falls, complex sleep behaviors) between DORAs and Z-drugs/benzodiazepines. Falsified if DORAs show higher True-PS fall/amnesia disproportionality than `zolpidem`.
- **Pipeline:** `enter_mol` (`ALGORITHM_CONTRACTS`, `SIE 2.1`) + `enter_core`.
- **Public Datasets & Links:** `W3-26` GPCRdb (https://gpcrdb.org/services/), ChEMBL (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_005` (`jMolPSY205`) — Melatonin Receptor (`MTNR1A`/`MTNR1B`) Glycemic–Circadian Trade-Off (`T2D` vs. `Sleep`/`Mood`) Colocalization
- **EC-2026 Anchor:** `BRIDGE-009`, `083D`, `rSup`.
- **Target Genes / Pathways:** `MTNR1A`, `MTNR1B` (`rs10830963`), `AANAT`, `ASMT`, `GCK`, `SLC30A8`.
- **Objective & Falsification Boundary:** Test via `enter_coloc` and `enter_fmap` whether `MTNR1B rs10830963` (strong fasting-glucose/T2D risk allele in `MAGIC`/`FinnGen`) shares a causal variant with insomnia or MDD, quantifying the metabolic-vs-circadian pleiotropy boundary for exogenous melatonin supplementation. Falsified if `MTNR1B` colocalizes (`PP.H4 >= 0.70`) with MDD or insomnia.
- **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_mr`.
- **Public Datasets & Links:** `W3-15` (https://magicinvestigators.org/downloads/), `W3-01` (https://sleep.hugeamp.org/downloads.html), `W3-26` FinnGen (https://www.finngen.fi/en/access_results).

### `ECW3_006` (`jMolPSY206`) — `MEIS1`/`BTBD9`/`PTPRD` Restless-Legs & Insomnia Pleiotropy vs. Iron-Homeostasis MR Firewall
- **EC-2026 Anchor:** `BRIDGE-009`, `BRIDGE-002`.
- **Target Genes / Pathways:** `MEIS1`, `BTBD9`, `PTPRD`, `MAP2K5`, `SKOR1`, `HFE`, `TMPRSS6`, `TF`, `FTH1`.
- **Objective & Falsification Boundary:** Dissect whether insomnia GWAS hits (`MEIS1`, `BTBD9`) act via brain iron homeostasis (`Bell 2021` open serum iron/ferritin GWAS) vs. independent basal-ganglia developmental regulation (`BrainSpan` striatum). Falsified if ferritin→insomnia MR is significant (`IVW p < 0.05`) after excluding `HFE`/`TMPRSS6` pleiotropy.
- **Pipeline:** `enter_mr` + `enter_coloc` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-01` (https://sleep.hugeamp.org/downloads.html), `W3-26` BrainSpan (https://www.brainspan.org/static/download.html), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_007` (`jMolPSY207`) — Age-Dependent Dampening of Cortical Circadian Amplitude (`ARNTL`/`PER1`/`DBP`) in `GSE11882` & `GSE122063`
- **EC-2026 Anchor:** `BRIDGE-002`, `086` ageing suite.
- **Target Genes / Pathways:** `ARNTL`, `PER1`, `PER2`, `NR1D1`, `DBP`, `CIART`, `NPAS2`, `SIRT1`, `NAMPT`.
- **Objective & Falsification Boundary:** Measure circadian-module variance and `ARNTL`–`PER2` anti-phase coupling across young vs. aged cortex (`GSE11882`, ages 20–99) and AD/VaD (`GSE122063`) using `enter_cell.donor_clustered_ols`. Falsified if `ARNTL`–`PER2` anti-correlation does not weaken with age or AD diagnosis (`p > 0.05`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-26` GEO `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/) & `GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/).

### `ECW3_008` (`jMolPSY208`) — `GSK3B` & `CSNK1D/E` Lithium-Responsive Circadian Kinase Network Across Bipolar Disorder & `SigCom LINCS`
- **EC-2026 Anchor:** `REV002C` (lithium RCT), `BRIDGE-004`, `BRIDGE-010`.
- **Target Genes / Pathways:** `GSK3B`, `GSK3A`, `CSNK1D`, `CSNK1E`, `IMPA1`, `INPP1`, `NR1D1`, `ARNTL`, `PER2`.
- **Objective & Falsification Boundary:** Intersect `SigCom LINCS` lithium chloride transcriptional perturbation signatures with `CircaDB` rhythmic genes and `PGC3` Bipolar Disorder MAGMA scores to test whether lithium's transcriptional reversal is enriched specifically for `GSK3B`/`NR1D1` circadian targets. Falsified if circadian genes show no enrichment (`FDR >= 0.05`) among lithium-reversed BIP genes.
- **Pipeline:** `cgr_enter` + `enter_magma.acat_array` + `enter_coloc`.
- **Public Datasets & Links:** `W3-02` (http://circadb.hogeneschlab.org/), `W3-26` SigCom LINCS (https://maayanlab.cloud/sigcom-lincs/), PGC3 BIP (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_009` (`jMolPSY209`) — Short-Sleep (`DEC2`/`ADRB1`/`NPSR1`/`GRM1`) Rare Coding Constraint & `AlphaMissense` Functional Map
- **EC-2026 Anchor:** `BRIDGE-004`, `EMOL11`.
- **Target Genes / Pathways:** `BHLHE41` (`DEC2`), `ADRB1`, `NPSR1`, `GRM1`, `SIK3`, `PRNP`, `ADA`.
- **Objective & Falsification Boundary:** Profile `gnomAD v4.1` LoF/missense constraint, `AlphaMissense` scores, and `AlphaFold DB v4` domain geometry across familial natural short-sleep genes to test whether they cluster in conserved kinase/GPCR regulatory motifs vs. benign polymorphisms. Falsified if known short-sleep causal residues do not exceed gene-wide median `AlphaMissense` scores (`p > 0.05`).
- **Pipeline:** `enter_core` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-26` gnomAD v4.1 (https://gnomad.broadinstitute.org/downloads), AlphaMissense (https://zenodo.org/records/8208688), AlphaFold DB (https://alphafold.ebi.ac.uk/download).

### `ECW3_010` (`jMolPSY210`) — Obstructive Sleep Apnea (`OSA`) Hypoxia–Neurodegeneration Genetic Firewall (`FinnGen` × `MEGASTROKE` × `AD`/`MDD`)
- **EC-2026 Anchor:** `BRIDGE-009`, `083D`, `BRIDGE-020` (`HIF1A`/`LIMD1`).
- **Target Genes / Pathways:** `HIF1A`, `EPAS1`, `EGLN1`, `VHL`, `LIMD1`, `VEGFA`, `EPO` + genome-wide `FinnGen` OSA instruments.
- **Objective & Falsification Boundary:** Perform BMI-adjusted multivariable `enter_mr` of `FinnGen R11` OSA on AD, stroke, and MDD to separate true intermittent-hypoxia causality from BMI confounding. Falsified if OSA→AD and OSA→MDD MR effects vanish (`p > 0.05`) after BMI MVMR conditioning.
- **Pipeline:** `enter_mr` (MVMR + Steiger) + `enter_ldsc`.
- **Public Datasets & Links:** `W3-01` (https://sleep.hugeamp.org/downloads.html), `W3-16` (https://portals.broadinstitute.org/collaboration/giant/index.php/GIANT_consortium_data_files), `W3-20` (https://www.megastroke.org/download.html), `W3-26` FinnGen (https://www.finngen.fi/en/access_results).

---

## 4. Track 2: Gut–Brain Axis, Microbial Metabolites & Phytochemical Genomics (`ECW3_011`–`ECW3_020`)

Directly inspired by `rHerbs_R2` (`100` studies), `rHMed_W2` (`200` studies), `rSup` (`48` studies), and `BRIDGE-006`.

### `ECW3_011` (`jMolPSY211`) — `MiBioGen` 211-Taxa Gut Microbiome MR Firewall Against Psychiatric & Neurodegenerative GWAS
- **EC-2026 Anchor:** `rHMed_W2`, `BRIDGE-009`, `ECNEXT083` weak-IV firewall.
- **Target Genes / Pathways:** All 211 `MiBioGen` microbial taxa (`Bifidobacterium`, `Faecalibacterium`, `Akkermansia`, `Lactobacillus`, `Bacteroides`, etc.) using strict `F > 10` & `p < 5e-8` vs. relaxed `p < 1e-5` thresholds.
- **Objective & Falsification Boundary:** Audit the widespread literature claiming causal gut-microbiome MR effects on MDD/SCZ/AD/PD by enforcing strict genome-wide instruments (`p < 5e-8`), `LCT` lactase-locus exclusion, Fieller intervals, and BH-FDR across 211 taxa × 6 disorders. Falsified if zero non-`LCT` taxa survive strict `p < 5e-8` IVW + Steiger `FDR < 0.05`.
- **Pipeline:** `enter_mr` (Fieller + Steiger + leave-one-out) + `enter_core`.
- **Public Datasets & Links:** `W3-03` (https://mibiogen.gcc.rug.nl/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_012` (`jMolPSY212`) — Short-Chain Fatty Acid (`Butyrate`/`Propionate`) Receptor (`FFAR2`/`FFAR3`/`HCAR2`) & `HDAC` Inhibition Brain–Gut Axis
- **EC-2026 Anchor:** `rHMed_W2`, `jMolPSY097` (`butyrate_microbiome_neuro=79` CT.gov trials), `TENS-0016` (`HDAC1`).
- **Target Genes / Pathways:** `FFAR2` (`GPR43`), `FFAR3` (`GPR41`), `HCAR2` (`GPR109A`), `SLC16A1` (`MCT1`), `SLC5A8`, `HDAC1`, `HDAC2`, `HDAC3`.
- **Objective & Falsification Boundary:** Contrast intestinal/myeloid vs. CNS microglial expression (`GTEx` + `HPA` + `SEA-AD`) and cis-eQTL colocalization of SCFA receptors (`FFAR2/3`, `HCAR2`) across IBD (`FinnGen`), MDD, PD, and AD to determine whether butyrate acts peripherally (gut/vagal/monocyte) or centrally. Falsified if CNS neuronal/microglial `FFAR2/3` TPM `< 0.5` while IBD colocalization dominates (`PP.H4 >= 0.70`).
- **Pipeline:** `enter_coloc` + `enter_twas` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-04` (https://hmdb.ca/downloads), `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), HPA (https://www.proteinatlas.org/about/download), Metabolomics Workbench (https://www.metabolomicsworkbench.org/rest/).

### `ECW3_013` (`jMolPSY213`) — Microbial Tryptophan–Indole–`AHR` vs. Host Kynurenine (`IDO1`/`TDO2`/`KMO`) Pathway Competition Audit
- **EC-2026 Anchor:** `BRIDGE-006` (6-BrTrp), `rHMed_W2`, `jMolPSY051`–`060`.
- **Target Genes / Pathways:** `AHR`, `AHRR`, `ARNT`, `CYP1A1`, `CYP1B1`, `IDO1`, `IDO2`, `TDO2`, `KMO`, `KYNU`, `KYAT1`, `QPRT`, `TPH1`, `TPH2`.
- **Objective & Falsification Boundary:** Integrate `Metabolomics Workbench` tryptophan/kynurenine/indole studies with `GTEx` gut-vs-brain eQTLs and plasma kynurenine/tryptophan mQTL MR (`OpenGWAS`) against MDD, SCZ, and AD. Falsified if plasma kynurenine-to-tryptophan ratio MR is null (`IVW p > 0.05`) across all three disorders.
- **Pipeline:** `enter_mr` + `enter_coloc` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-04` (https://hmdb.ca/downloads), `W3-26` Metabolomics Workbench (https://www.metabolomicsworkbench.org/rest/), OpenGWAS (https://gwas.mrcieu.ac.uk/).

### `ECW3_014` (`jMolPSY214`) — Secondary Bile-Acid Receptors (`NR1H4`/`FXR`, `GPBAR1`/`TGR5`) in Alzheimer's, Parkinson's & Hepatic–Brain Encephalopathy
- **EC-2026 Anchor:** `rHMed_W2`, `BRIDGE-002`.
- **Target Genes / Pathways:** `NR1H4` (`FXR`), `GPBAR1` (`TGR5`), `CYP7A1`, `CYP27A1`, `CYP46A1` (brain cholesterol 24-hydroxylase), `ABCB11`, `SLC10A2`.
- **Objective & Falsification Boundary:** Contrast brain-specific cholesterol clearance (`CYP46A1`) against hepatic/microbial bile-acid signaling (`NR1H4`/`GPBAR1`/`CYP7A1`) via `enter_mr` (open plasma bile-acid mQTLs) and `GTEx` liver vs. brain eQTL colocalization against AD and PD. Falsified if `CYP46A1` shows stronger brain genetic support than all peripheral bile-acid receptors combined (`p < 0.05`).
- **Pipeline:** `enter_mr` + `enter_coloc` + `enter_twas`.
- **Public Datasets & Links:** `W3-04` (https://hmdb.ca/downloads), `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_015` (`jMolPSY215`) — `TMAO` (`FMO3`) Microbial–Vascular–Dementia Mendelian Randomization & Atheroma Audit (`GSE43292`)
- **EC-2026 Anchor:** `GSE43292` (Wave 1/2), `rHMed_W2`, `BRIDGE-008`.
- **Target Genes / Pathways:** `FMO3`, `FMO1`, `SLC22A2`, `SLC22A5` (`OCTN2`), `CD36`, `MSR1`, `ABCA1`.
- **Objective & Falsification Boundary:** Test via open plasma `TMAO`/choline/carnitine mQTLs (`OpenGWAS`) and `GSE43292` paired carotid atheroma whether `TMAO` is a causal driver of atherosclerosis/vascular dementia or confounded by renal filtration (`eGFR` MVMR). Falsified if `TMAO`→CAD/stroke/AD MR collapses (`p > 0.05`) upon conditioning on `eGFR`.
- **Pipeline:** `enter_mr` (MVMR with `eGFR`) + `enter_cell.paired_donor_contrast`.
- **Public Datasets & Links:** `W3-04` (https://hmdb.ca/downloads), `W3-26` OpenGWAS (https://gwas.mrcieu.ac.uk/), GEO `GSE43292` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/).

### `ECW3_016` (`jMolPSY216`) — `rHerbs_R2` Extension: BBB-Penetrant Phytochemicals (`COCONUT`/`ChEMBL`) × `enter-mol` Target-Selectivity & `FAERS` Audit
- **EC-2026 Anchor:** `rHerbs_R2` (`100` studies), `rSup` (`48` studies), `BRIDGE-010`.
- **Target Genes / Pathways:** 20 widely used neuroactive phytochemicals (`berberine`, `curcumin`, `resveratrol`, `apigenin`, `luteolin`, `sulforaphane`, `withaferin A`, `baicalein`, `epigallocatechin gallate`, `hyperforin`, `ginkgolide B`, `huperzine A`, `bacopaside`, `salidroside`, `crocin`, `saffron`, `l-theanine`, `honokiol`, `fisetin`, `quercetin`).
- **Objective & Falsification Boundary:** Score all 20 phytochemicals on `ChEMBL` MPO/BBB physicochemical filters (`MW <= 450`, `TPSA <= 90`, `HBD <= 3`), PAINS/assay-interference alerts (`curcumin`/`EGCG`), `SigCom LINCS` brain-signature reversal, and `OpenFDA FAERS` True-PS hepatotoxicity/DDI signals (`CYP3A4`/`CYP2C9`). Falsified if PAINS-flagged polyphenols (`curcumin`/`quercetin`) fail BBB-MPO and show non-specific promiscuity (`>20` unrelated ChEMBL targets).
- **Pipeline:** `enter_mol` (`SIE 2.1`, `ALGORITHM_CONTRACTS`) + `cgr_enter`.
- **Public Datasets & Links:** `W3-05` (https://coconut.naturalproducts.net/download), `W3-26` ChEMBL (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), SigCom LINCS (https://maayanlab.cloud/sigcom-lincs/), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_017` (`jMolPSY217`) — `NRF2` (`NFE2L2`)–`KEAP1` Electrophilic Activation (`Sulforaphane`/`DMF`) Across Neuroinflammation & Oxidative Stress
- **EC-2026 Anchor:** `rHerbs_R2`, `jMolPSY094` (`sulforaphane_neuropsych=17` CT.gov trials), `BRIDGE-002`.
- **Target Genes / Pathways:** `NFE2L2`, `KEAP1`, `NQO1`, `HMOX1`, `GCLM`, `GCLC`, `TXNRD1`, `SRXN1`, `SLC7A11`, `SQSTM1`.
- **Objective & Falsification Boundary:** Compare `SigCom LINCS` `dimethyl fumarate` (FDA-approved MS drug) and `sulforaphane` perturbations against `GSE122063` (AD/VaD) and `GSE53987` (SCZ/BIP/MDD) cortical signatures, paired with `NFE2L2`/`KEAP1` cis-eQTL colocalization. Falsified if `NFE2L2` target regulon (`NQO1`/`GCLM`/`TXNRD1`) shows zero reversal concordance (`p > 0.05`) in AD/VaD cortex.
- **Pipeline:** `cgr_enter` + `enter_coloc` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-26` SigCom LINCS (https://maayanlab.cloud/sigcom-lincs/), ClinicalTrials.gov v2 (https://clinicaltrials.gov/api/v2/studies), GEO `GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/).

### `ECW3_018` (`jMolPSY218`) — Gut-Barrier Tight-Junction (`OCLN`/`TJP1`/`CLDN1`/`MUC2`/`NOD2`/`ATG16L1`) IBD-to-Depression/PD Causal MR
- **EC-2026 Anchor:** `BRIDGE-003`, `BRIDGE-008`, `rHMed_W2`.
- **Target Genes / Pathways:** `NOD2`, `ATG16L1`, `IL23R`, `OCLN`, `TJP1`, `MUC2`, `LRRK2` (shared Crohn's–PD locus).
- **Objective & Falsification Boundary:** Run bidirectional `enter_mr` between `FinnGen`/IIBDGC IBD/Crohn's/UC GWAS and PD, AD, MDD, and SCZ, testing whether excluding the pleiotropic `LRRK2` (`12q12`) and `HLA` loci eliminates the IBD→PD genetic signal. Falsified if IBD→PD MR vanishes (`p > 0.05`) after `LRRK2`+`HLA` exclusion.
- **Pipeline:** `enter_mr` (locus-excluded sensitivity) + `enter_coloc`.
- **Public Datasets & Links:** `W3-26` FinnGen (https://www.finngen.fi/en/access_results), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_019` (`jMolPSY219`) — Enteric Nervous System (`RET`/`EDNRB`/`PHOX2B`/`SNCA`) Braak Gut-First Parkinson's Transcriptomic Audit
- **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-008`.
- **Target Genes / Pathways:** `SNCA`, `LRRK2`, `GBA1`, `RET`, `EDNRB`, `PHOX2B`, `VIP`, `NOS1`, `CHAT`.
- **Objective & Falsification Boundary:** Compare `GTEx` colon/esophagus muscularis vs. substantia nigra cis-eQTLs and `HPA` enteric-neuron expression of PD GWAS genes (`Nalls 2019`) to test whether gut-expressed PD risk variants colocalize independently in enteric vs. nigral tissues. Falsified if `<15%` of PD GWAS loci show active eQTLs in GI muscularis.
- **Pipeline:** `enter_coloc` + `enter_twas` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), HPA (https://www.proteinatlas.org/about/download), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_020` (`jMolPSY220`) — Micronutrient & Omega-3 (`FADS1/2`/`ELOVL2`/`GC`/`DHCR7`) Psychiatric MR Firewall
- **EC-2026 Anchor:** `rSup` (`48` studies), `097D`, `BRIDGE-009`.
- **Target Genes / Pathways:** `FADS1`, `FADS2`, `ELOVL2`, `GC`, `DHCR7`, `CYP2R1`, `SLC23A1`, `MTHFR`, `FUT2` (B12).
- **Objective & Falsification Boundary:** Test genetically predicted DHA/EPA (`FADS1/2`-split vs. genome-wide), 25(OH)D (`GC`/`CYP2R1`/`DHCR7`), vitamin B12 (`FUT2`), and magnesium against PGC3 MDD, SCZ, BIP, ASD, and AD via `enter_mr` with Fieller bounds and negative-control outcomes. Falsified if vitamin D and B12 MR are null (`p > 0.05`) across all 5 disorders while `FADS1/2` reflects horizontal lipid pleiotropy.
- **Pipeline:** `enter_mr` (MVMR + Fieller + Steiger) + `enter_coloc`.
- **Public Datasets & Links:** `W3-26` OpenGWAS (https://gwas.mrcieu.ac.uk/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

---

## 5. Track 3: 3D Chromatin Looping (`Hi-C`), `ABC` Enhancers & Non-Coding `lncRNA`/`miRNA` (`ECW3_021`–`ECW3_030`)

### `ECW3_021` (`jMolPSY221`) — `ABC` (Activity-by-Contact) Brain Enhancer-to-Gene Fine-Mapping of 150 Non-Coding `PGC3` SCZ & BIP Credible Sets
- **EC-2026 Anchor:** `BRIDGE-009`, `PsychENCODE` Capstone 2.
- **Target Genes / Pathways:** Non-coding `PGC3` SCZ/BIP fine-mapped variants (`PIP >= 0.10`) overlapping `Nasser/Broad ABC` brain/neuronal enhancers.
- **Objective & Falsification Boundary:** Measure how often the `ABC`-linked distal target gene differs from the nearest linear gene across 150 non-coding psychiatric GWAS loci, and validate target calls against `PsychENCODE` eQTLs and `gnomAD v4.1` LOEUF. Falsified if `ABC`-linked genes show no higher LOEUF constraint (`p > 0.05`) than nearest-gene baselines.
- **Pipeline:** `enter_fmap` + `enter_coloc` + `enter_core`.
- **Public Datasets & Links:** `W3-07` (https://www.engreitzlab.org/resources), `W3-06` (https://screen.encodeproject.org/), `W3-26` PsychENCODE (http://resource.psychencode.org/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_022` (`jMolPSY222`) — `TENS-0018` (`LINC03112`) & Brain-Enriched `lncRNA` (`MIAT`/`MALAT1`/`NEAT1`/`MEG3`) Psychiatric Regulatory Atlas
- **EC-2026 Anchor:** `TENS-0018` (`LINC03112` `110BvA` vs. `110AvA`), `CONN06B`.
- **Target Genes / Pathways:** `LINC03112`, `MIAT` (`GOMAFU`), `MALAT1`, `NEAT1`, `MEG3`, `TUG1`, `HOTAIR`, `BDNF-AS`, `BACE1-AS`.
- **Objective & Falsification Boundary:** Quantify `GTEx` brain-specificity, `ENCODE` chromatin state, `PsychENCODE` cis-eQTLs, and `PGC3`/AD/ALS colocalization for brain-enriched lncRNAs to separate functional cis-acting regulators (`MIAT`, `BACE1-AS`) from non-causal transcriptional noise (`LINC03112`). Falsified if `LINC03112` shows zero `PP.H4 >= 0.50` across brain eQTLs and open GWAS.
- **Pipeline:** `enter_coloc` + `enter_twas` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-06` (https://screen.encodeproject.org/), `W3-26` GENCODE (https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/), GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECW3_023` (`jMolPSY223`) — `MIR137`, `MIR124`, `MIR132` & `MIR219` Conserved Targetome Partitioned Heritability (`TargetScan v8`)
- **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-004`, `PGC3`.
- **Target Genes / Pathways:** `MIR137`, `MIR124-1/2/3`, `MIR132`, `MIR219A1/2`, `MIR9`, `MIR128` and their `TargetScan v8.0` conserved target genes (`CWCS < -0.2`).
- **Objective & Falsification Boundary:** Partition `PGC3` SCZ, BIP, MDD, ASD, and AD heritability (`enter_ldsc` + `enter_magma.acat_array`) onto conserved `TargetScan v8` targetomes vs. non-conserved 3'-UTR controls to test whether `MIR137` targetome enrichment is SCZ-specific or pan-psychiatric. Falsified if `MIR137` conserved targets show no enrichment over length/expression-matched 3'-UTR controls (`p > 0.05`).
- **Pipeline:** `enter_ldsc` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-09` (https://www.targetscan.org/vert_80/vert_80_data_download/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_024` (`jMolPSY224`) — `FANTOM5` CAGE Bidirectional Brain Enhancers × `PGC3` S-LDSC Partitioned Heritability
- **EC-2026 Anchor:** `BRIDGE-008`, `BRIDGE-009`.
- **Target Genes / Pathways:** Tissue-specific `FANTOM5` CAGE enhancers across fetal brain, adult cortex, cerebellum, heart, liver, and immune cells.
- **Objective & Falsification Boundary:** Run conditional `enter_ldsc` across `FANTOM5` organ enhancers for SCZ, BIP, MDD, AD, PD, and CAD to quantify the exact proportion of psychiatric heritability residing in fetal-brain vs. adult-brain vs. immune enhancers. Falsified if adult/fetal brain CAGE enhancers fail to out-enrich immune enhancers for SCZ and BIP (`p > 0.05`).
- **Pipeline:** `enter_ldsc` (conditional S-LDSC).
- **Public Datasets & Links:** `W3-08` (https://fantom.gsc.riken.jp/5/datafiles/latest/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_025` (`jMolPSY225`) — `CTCF` / Cohesin (`SMC1A`/`SMC3`/`RAD21`/`STAG2`) TAD-Boundary Disruption & Psychiatric Risk
- **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-012` (`NUP153` chromatin-pore tether).
- **Target Genes / Pathways:** `CTCF`, `RAD21`, `SMC1A`, `SMC3`, `STAG1`, `STAG2`, `NIPBL`, `WAPL`, `YY1` + `ENCODE` brain `CTCF` ChIP-seq peaks.
- **Objective & Falsification Boundary:** Test whether fine-mapped psychiatric/ASD variants disrupt `CTCF` and `YY1` binding motifs at `ENCODE` cortical TAD boundaries more frequently than flanking neutral DNA. Falsified if `CTCF`/`YY1` motif-disrupting variants show no excess `PIP` enrichment (`p > 0.05`).
- **Pipeline:** `enter_ldsc` + `enter_fmap` + `enter_core`.
- **Public Datasets & Links:** `W3-06` (https://screen.encodeproject.org/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/), gnomAD (https://gnomad.broadinstitute.org/downloads).

### `ECW3_026` (`jMolPSY226`) — Chromatin Remodelers (`CHD8`/`ARID1B`/`KMT2A`/`SETD1A`/`KDM6B`) Convergence Across ASD & SCZ
- **EC-2026 Anchor:** `SFARI`, `BRIDGE-001`, `BRIDGE-005` (`KDM6A`).
- **Target Genes / Pathways:** `CHD8`, `CHD2`, `ARID1B`, `KMT2A`, `KMT2D`, `SETD1A`, `KDM6B`, `ASH1L`, `ADNP`, `POGZ`, `MED13L`.
- **Objective & Falsification Boundary:** Integrate `gnomAD v4.1` LOEUF, `BrainSpan` mid-fetal expression, `STRING v12.5` chromatin-complex modules, and `PGC3` common-variant MAGMA scores to test whether rare LoF ASD/SCZ chromatin genes also carry common-variant polygenic burden. Falsified if common-variant MAGMA enrichment for high-constraint chromatin remodelers is null (`p > 0.05`) in SCZ.
- **Pipeline:** `enter_magma.acat_array` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-26` SFARI (https://gene.sfari.org/database/human-gene/), gnomAD (https://gnomad.broadinstitute.org/downloads), BrainSpan (https://www.brainspan.org/static/download.html), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_027` (`jMolPSY227`) — Super-Enhancer (`H3K27ac`) Cell-Type Partitioning of Alzheimer's (Microglia) vs. Schizophrenia (Excitatory Neurons)
- **EC-2026 Anchor:** `BRIDGE-008`, `ENCODE`.
- **Target Genes / Pathways:** Open `ENCODE`/`Roadmap` `H3K27ac` super-enhancers in human dorsolateral PFC, hippocampus, monocytes/macrophages, and T cells.
- **Objective & Falsification Boundary:** Quantify the exact divergence in `enter_ldsc` heritability enrichment between AD (`Bellenguez`), PD (`Nalls`), and SCZ/BIP/MDD (`PGC3`) across myeloid vs. neuronal `H3K27ac` super-enhancers. Falsified if AD does not peak in myeloid `H3K27ac` while SCZ peaks in neuronal `H3K27ac` (`p > 0.05`).
- **Pipeline:** `enter_ldsc` + `enter_fmap`.
- **Public Datasets & Links:** `W3-06` (https://screen.encodeproject.org/), `W3-26` GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_028` (`jMolPSY228`) — `3'-UTR` Alternative Polyadenylation (`aQTL` / `NUDT21`/`CPSF6`) Contribution to Psychiatric & Neurological GWAS
- **EC-2026 Anchor:** `BRIDGE-001`, `GTEx`.
- **Target Genes / Pathways:** `NUDT21` (`CFIm25`), `CPSF6`, `CSTF2`, `PABPN1`, `SYMPK` + open `GTEx` 3'-aQTL summary statistics (`APAatlas`/`Li 2021`).
- **Objective & Falsification Boundary:** Test how many `PGC3` SCZ/MDD/BIP and AD loci colocalize with brain 3'-UTR alternative polyadenylation QTLs (`aQTLs`) independently of total gene-level `eQTLs` (`PP.H4 >= 0.70` for aQTL with eQTL `PP.H4 < 0.20`). Falsified if `<3%` of psychiatric loci show eQTL-independent aQTL colocalization.
- **Pipeline:** `enter_coloc` + `enter_twas`.
- **Public Datasets & Links:** `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), eQTL Catalogue (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_029` (`jMolPSY229`) — `MECP2` & `DNMT3A`/`TET1–3` Cortical DNA-Hydroxymethylation (`5hmC`) Pathway Constraint & Brain Ageing Audit
- **EC-2026 Anchor:** `BRIDGE-005`, `086` ageing suite, `EWAS Catalog`.
- **Target Genes / Pathways:** `MECP2`, `MBD1`–`MBD4`, `DNMT1`, `DNMT3A`, `DNMT3B`, `TET1`, `TET2`, `TET3`, `TDG`.
- **Objective & Falsification Boundary:** Evaluate age-related `TET1–3`/`DNMT3A` expression drift in `GSE11882` and `GSE122063`, `gnomAD v4.1` constraint, and `EWAS Catalog` brain-ageing CpG overlap to separate active `5hmC` neuronal remodeling from passive methylation drift. Falsified if `TET1`/`TET2` show zero expression change across 80 years of human brain ageing (`p > 0.05`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-26` GEO `GSE11882`/`GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/), EWAS Catalog (https://www.ewascatalog.org/download/), gnomAD (https://gnomad.broadinstitute.org/downloads).

### `ECW3_030` (`jMolPSY230`) — `m6A` RNA Methylation (`METTL3`/`METTL14`/`FTO`/`ALKBH5`/`YTHDF1–3`) Epitranscriptomic Psychiatric & Obesity Pleiotropy
- **EC-2026 Anchor:** `BRIDGE-001`, `097D`, `GIANT`.
- **Target Genes / Pathways:** `METTL3`, `METTL14`, `WTAP`, `FTO`, `ALKBH5`, `YTHDF1`, `YTHDF2`, `YTHDF3`, `YTHDC1`, `YTHDC2`, `IRX3`, `IRX5`.
- **Objective & Falsification Boundary:** Dissect the `FTO` locus (`16q12.2`) using `ABC` enhancer maps (`W3-07`) and `enter_coloc` across `GIANT` BMI and `PGC3` MDD/SCZ to separate `FTO` `m6A`-demethylase enzymatic function from long-range `IRX3`/`IRX5` enhancer looping. Falsified if `FTO` MDD colocalization is independent of BMI (`PP.H3 >= 0.80`) and maps to `FTO` expression rather than `IRX3`.
- **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_mr` (MVMR).
- **Public Datasets & Links:** `W3-07` (https://www.engreitzlab.org/resources), `W3-16` (https://portals.broadinstitute.org/collaboration/giant/index.php/GIANT_consortium_data_files), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

---

## 6. Track 4: Proteomics (`pQTLs`), PTMs & CSF/Plasma Biomarker Firewalls (`ECW3_031`–`ECW3_040`)

### `ECW3_031` (`jMolPSY231`) — `deCODE` 4,907-Protein Plasma cis-pQTL MR Atlas Across 5 Psychiatric & 3 Neurodegenerative Disorders
- **EC-2026 Anchor:** `BRIDGE-009`, `BRIDGE-010`, `deCODE` SomaScan.
- **Target Genes / Pathways:** Genome-wide `deCODE` cis-pQTLs (`p < 5e-8`, ±500 kb) with `enter_coloc` verification (`PP.H4 >= 0.80`).
- **Objective & Falsification Boundary:** Screen all `deCODE` SomaScan cis-pQTLs against `PGC3` SCZ, BIP, MDD, ASD, ADHD and AD, PD, ALS via `enter_mr` + `enter_coloc` (excluding trans-pQTLs to prevent horizontal pleiotropy), publishing a Tier-1 causal plasma proteome. Falsified if `<10` cis-pQTL proteins pass both IVW `FDR < 0.05` and `PP.H4 >= 0.80` across all 8 disorders.
- **Pipeline:** `enter_mr` (cis-only + Steiger) + `enter_coloc`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_032` (`jMolPSY232`) — `NEFL` (NfL) & `GFAP` Bidirectional Proteomic MR Firewall: Causal Drivers vs. Downstream Damage Biomarkers
- **EC-2026 Anchor:** `BRIDGE-008`, `110H`, `deCODE`/`UKB-PPP`.
- **Target Genes / Pathways:** `NEFL`, `NEFM`, `NEFH`, `GFAP`, `UCHL1`, `S100B`, `MAPT`, `NRGN` (neurogranin).
- **Objective & Falsification Boundary:** Test via bidirectional `enter_mr` (cis-pQTL → disease vs. disease liability → plasma `NEFL`/`GFAP`) whether elevated plasma neurofilament light and `GFAP` are strictly downstream consequences of AD/ALS/MS/depression rather than causal drivers. Falsified if forward cis-pQTL MR on AD/ALS/MDD is significant (`FDR < 0.05`).
- **Pipeline:** `enter_mr` (bidirectional + Steiger) + `enter_coloc`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-11` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_033` (`jMolPSY233`) — `TREM2`, `GPNMB`, `CHI3L1` (`YKL-40`) & `MS4A4A` Microglial-Shedding CSF/Plasma pQTL Triangulation
- **EC-2026 Anchor:** `BRIDGE-003`, `BRIDGE-008`.
- **Target Genes / Pathways:** `TREM2`, `TYROBP` (`DAP12`), `ADAM10`, `ADAM17`, `MS4A4A`, `MS4A6A`, `GPNMB`, `CHI3L1`, `CD33`, `PLCG2`.
- **Objective & Falsification Boundary:** Colocalize `MS4A4A` trans-pQTL regulation of soluble `TREM2` (`sTREM2`) and `GPNMB` cis-pQTLs (`deCODE`/`UKB-PPP`) with AD (`Bellenguez`) and PD (`Nalls`) GWAS to confirm protective microglial shedding vs. deleterious `CD33` signaling. Falsified if `GPNMB` cis-pQTL fails `PP.H4 >= 0.80` with PD.
- **Pipeline:** `enter_coloc` + `enter_mr` + `enter_fmap`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-11` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `W3-26` Open Targets (https://api.platform.opentargets.org/api/v4/graphql).

### `ECW3_034` (`jMolPSY234`) — `NPTX2`, `VGF`, `SCG2` & `SYT1` Synaptic-Vesicle Secretome Loss Across AD, SCZ & MDD
- **EC-2026 Anchor:** `BRIDGE-004`, `SynGO`, `102BvD`.
- **Target Genes / Pathways:** `NPTX1`, `NPTX2`, `NPTXR`, `VGF`, `SCG2`, `CHGB`, `SYT1`, `SNAP25`, `GAP43`.
- **Objective & Falsification Boundary:** Integrate `SEA-AD` excitatory-neuron trajectories, `GSE122063` (AD/VaD), `GSE53987` (SCZ/BIP/MDD), and `deCODE` cis-pQTLs for synaptic-secretome biomarkers (`NPTX2`/`VGF`) to separate state-dependent synaptic loss from genetically causal drivers. Falsified if `NPTX2`/`VGF` fail to decline in `GSE122063` AD cortex (`FDR >= 0.05`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_mr` + `enter_coloc`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-26` GEO `GSE122063`/`GSE53987` (https://ftp.ncbi.nlm.nih.gov/geo/series/), SynGO (https://www.syngoportal.org/).

### `ECW3_035` (`jMolPSY235`) — `UniProt` & `PhosphoSitePlus` Kinase–Substrate Phosphosite Vulnerability in `MAPT`, `SNCA`, `TARDBP` & `GRIN2B`
- **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-004`, `EMOL11`.
- **Target Genes / Pathways:** `MAPT` (Thr181/Thr217/Ser202), `SNCA` (Ser129), `TARDBP` (Ser409/410), `GRIN2B` (Tyr1472), `GSK3B`, `CDK5`, `MARK2`, `FYN`, `CSNK1D`.
- **Objective & Falsification Boundary:** Overlay `PhosphoSitePlus`/`UniProt` curated phosphosites with `AlphaMissense` pathogenicity and `AlphaFold DB v4` disorder (`pLDDT`) to test whether disease-defining tau/synuclein/TDP-43 phosphosites reside inside low-pLDDT IDRs while regulatory kinase catalytic loops reside in high-pLDDT ordered pockets. Falsified if phosphosite residues show no `pLDDT` separation (`p > 0.05`) from kinase active sites.
- **Pipeline:** `enter_mol` (`SIE 2.1`, `ALGORITHM_CONTRACTS`) + `enter_core`.
- **Public Datasets & Links:** `W3-12` (https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/), `W3-13` (https://www.phosphosite.org/staticDownloads), `W3-26` AlphaFold DB (https://alphafold.ebi.ac.uk/download), AlphaMissense (https://zenodo.org/records/8208688).

### `ECW3_036` (`jMolPSY236`) — `SomaScan` vs. `Olink` Cross-Platform Epitope-Artifact Firewall (`deCODE` × `UKB-PPP` Concordance Audit)
- **EC-2026 Anchor:** `BRIDGE-009`, `ENTER-SIS 4.4` technical-artifact firewall.
- **Target Genes / Pathways:** Overlapping `1,500+` plasma proteins measured by both aptamer (`deCODE` SomaScan) and antibody (`UKB-PPP`/`SCALLOP` Olink) platforms.
- **Objective & Falsification Boundary:** Identify cis-pQTLs whose effect directions **invert** between SomaScan and Olink due to protein-altering variants (`PAVs` in `gnomAD v4.1`) disrupting aptamer/antibody binding epitopes, flagging false-positive pQTL MR instruments. Falsified if `<10%` of discordant SomaScan–Olink cis-pQTLs are tagged (`r^2 > 0.6`) by coding PAVs.
- **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_core`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-11` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `W3-26` gnomAD (https://gnomad.broadinstitute.org/downloads).

### `ECW3_037` (`jMolPSY237`) — `N-Glycosylation` (`MGAT5`/`ST6GAL1`/`B4GALT1`/`FUT8`) Plasma Glycoproteome & Neuropsychiatric MR
- **EC-2026 Anchor:** `BRIDGE-003`, `BRIDGE-006`.
- **Target Genes / Pathways:** `MGAT3`, `MGAT5`, `ST6GAL1`, `B4GALT1`, `FUT8`, `B3GAT1`, `SLC39A8` (`rs13107325` manganese/glycosylation pleiotropy).
- **Objective & Falsification Boundary:** Dissect `SLC39A8` (`rs13107325`, a top SCZ + brain-MRI + N-glycome pleiotropic missense variant) alongside `FUT8`/`B4GALT1` using open IgG/plasma N-glycome GWAS (`GWAS Catalog`) and `PGC3` SCZ to test whether altered Mn²⁺-dependent `B4GALT1` galactosylation mediates `SLC39A8` SCZ risk. Falsified if `SLC39A8` fails `PP.H4 >= 0.80` between N-glycome and SCZ.
- **Pipeline:** `enter_coloc` + `enter_mr` + `enter_fmap`.
- **Public Datasets & Links:** `W3-11` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_038` (`jMolPSY238`) — `FURIN`, `PCSK1–9` & `BACE1/2` Proprotein-Convertase & Sheddase Proteolytic Axis in Brain & Metabolic Disease
- **EC-2026 Anchor:** `097D`, `PGC3` (`FURIN` Tier-1 SCZ locus), `BRIDGE-009`.
- **Target Genes / Pathways:** `FURIN`, `PCSK1`, `PCSK2`, `PCSK5`, `PCSK6`, `PCSK9`, `BACE1`, `BACE2`, `ADAM10`, `BDNF` (pro-BDNF cleavage).
- **Objective & Falsification Boundary:** Contrast `FURIN` (`15q26.1` SCZ/hypertension/CAD colocalization) against `PCSK9` (LDL-C/neuropsychiatric safety) and `BACE1` (AD cognitive-worsening trial toxicity) across `GTEx`, `deCODE` pQTLs, and `OpenFDA FAERS`. Falsified if `FURIN` fails `PP.H4 >= 0.80` between cortical eQTL and PGC3 SCZ.
- **Pipeline:** `enter_coloc` + `enter_mr` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), PGC3 (https://pgc.unc.edu/for-researchers/download-results/), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_039` (`jMolPSY239`) — Matrix Metalloproteinases (`MMP2`/`MMP9`/`TIMP1–4`) Extracellular-Matrix Remodeling in Psychosis, Stroke & Atheroma
- **EC-2026 Anchor:** `GSE43292`, `BRIDGE-008`, `MEGASTROKE`.
- **Target Genes / Pathways:** `MMP2`, `MMP3`, `MMP9`, `MMP12`, `TIMP1`, `TIMP2`, `TIMP3`, `TIMP4`, `BCAN`, `NCAN` (perineuronal nets).
- **Objective & Falsification Boundary:** Contrast vascular `MMP9`/`MMP12` (`GSE43292` carotid atheroma + `MEGASTROKE`) against perineuronal-net proteoglycans (`NCAN` is a canonical `PGC3` BIP/SCZ locus!) via `deCODE` pQTLs and `enter_coloc`. Falsified if `NCAN` and `MMP9`/`MMP12` fail to segregate into CNS-psychiatric vs. vascular-stroke causal axes (`PP.H4`).
- **Pipeline:** `enter_coloc` + `enter_cell.paired_donor_contrast` + `enter_mr`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-20` (https://www.megastroke.org/download.html), `W3-26` GEO `GSE43292` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/).

### `ECW3_040` (`jMolPSY240`) — Complement-Cascade (`C1Q`/`C3`/`C4`/`C5`/`CFB`/`CFH`) Plasma pQTL vs. CNS Transcriptome Dissociation
- **EC-2026 Anchor:** `TENS-0008` (`C4A`), `BRIDGE-003`, `deCODE`.
- **Target Genes / Pathways:** `C1QA`, `C1QB`, `C1QC`, `C2`, `C3`, `C4A`, `C4B`, `C5`, `CFB`, `CFH`, `CFI`, `CLU`, `CR1`.
- **Objective & Falsification Boundary:** Test via `deCODE` plasma cis-pQTLs vs. `GTEx`/`Bryois` brain eQTLs whether peripheral plasma complement levels causally drive AMD (`CFH`/`C3`) while CNS-intrinsic complement (`C4A`/`CR1`/`CLU`) drives SCZ/AD independently of hepatic plasma complement. Falsified if plasma `CFH`/`C3` cis-pQTLs show `PP.H4 >= 0.70` with SCZ or AD.
- **Pipeline:** `enter_coloc` + `enter_mr` + `enter_twas`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-26` Bryois (https://zenodo.org/records/5543735), FinnGen (https://www.finngen.fi/en/access_results).

---

## 7. Track 5: Autophagy, Lysosomal Storage (`GBA1`/`GRN`/`TMEM106B`) & Proteostasis (`ECW3_041`–`ECW3_050`)

### `ECW3_041` (`jMolPSY241`) — `GBA1`, `SMPD1`, `ASAH1` & `GALC` Sphingolipid–Lysosomal Storage Burden Across PD, LBD, AD & Psychosis
- **EC-2026 Anchor:** `BRIDGE-006`, `110H`, `Metabolomics Workbench` (48 sphingolipid studies).
- **Target Genes / Pathways:** `GBA1`, `SMPD1`, `ASAH1`, `GALC`, `PSAP`, `SCARB2` (`LIMP-2`), `UGCG`, `CERS1`–`CERS6`.
- **Objective & Falsification Boundary:** Integrate `gnomAD v4.1` variant frequencies, `AlphaMissense`, `Open Targets`, and `Metabolomics Workbench` sphingolipid studies to map where lysosomal sphingolipid genes confer causal PD/LBD risk (`GBA1`/`SCARB2`) vs. null effects in SCZ/MDD. Falsified if `GBA1`/`SCARB2` show `PP.H4 >= 0.50` with PGC3 SCZ or MDD.
- **Pipeline:** `enter_coloc` + `enter_magma.acat_array` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-14` (http://www.autophagy.lu/), `W3-26` Metabolomics Workbench (https://www.metabolomicsworkbench.org/rest/), gnomAD (https://gnomad.broadinstitute.org/downloads), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_042` (`jMolPSY242`) — `GRN` (Progranulin) × `TMEM106B` × `SORT1` Epistatic Lysosomal-Modifier Colocalization Across FTD, AD & Brain Ageing
- **EC-2026 Anchor:** `110H`, `086` ageing suite, `BRIDGE-001`.
- **Target Genes / Pathways:** `GRN`, `TMEM106B` (`rs1990622`), `SORT1`, `PSAP`, `CTSD`, `CTSB`, `LAMP1`, `LAMP2`.
- **Objective & Falsification Boundary:** Colocalize `TMEM106B` brain eQTL/sQTLs (`GTEx`/`eQTL Catalogue R8`) and `deCODE` plasma `GRN` pQTLs across FTD, AD (`Bellenguez`), and `GSE11882` cortical ageing to quantify how `TMEM106B` modifies global brain-ageing resilience. Falsified if `TMEM106B` fails `PP.H4 >= 0.80` with AD/FTD or shows null ageing slope in `GSE11882`.
- **Pipeline:** `enter_coloc` + `enter_mr` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), GEO `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/).

### `ECW3_043` (`jMolPSY243`) — `TFEB`/`TFE3`/`MITF` CLEAR-Network Master Lysosomal Biogenesis Regulon in Neurodegeneration & Ageing
- **EC-2026 Anchor:** `BRIDGE-002`, `083D` (rapamycin/mTOR longevity), `HADb`.
- **Target Genes / Pathways:** `TFEB`, `TFE3`, `MITF`, `MTOR`, `RPTOR`, `RRAGA`–`RRAGD`, `PPP3CA` (calcineurin), `MCOLN1` (`TRPML1`), `ATP6V0A1`, `CTSD`.
- **Objective & Falsification Boundary:** Quantify `TFEB` CLEAR-network expression integrity across `GSE11882` ageing, `GSE122063` AD/VaD, and `SigCom LINCS` mTOR-inhibitor (`sirolimus`/`torin-1`/`everolimus`) perturbations via `cgr_enter`. Falsified if `sirolimus`/`torin-1` fail to upregulate CLEAR-network genes (`FDR >= 0.05`) in `SigCom LINCS`.
- **Pipeline:** `cgr_enter` + `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-14` (http://www.autophagy.lu/), `W3-26` SigCom LINCS (https://maayanlab.cloud/sigcom-lincs/), GEO `GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/).

### `ECW3_044` (`jMolPSY244`) — `LRRK2`–`RAB` GTPase (`RAB8A`/`RAB10`/`RAB12`/`RAB29`/`VPS35`) Vesicular-Trafficking Kinome Network Audit
- **EC-2026 Anchor:** `BRIDGE-003`, `EMOL11`, `ClinicalTrials.gov v2`.
- **Target Genes / Pathways:** `LRRK2`, `RAB8A`, `RAB10`, `RAB12`, `RAB29`, `VPS35`, `PPM1H` (phosphatase counter-regulator), `GAK`, `RIT2`.
- **Objective & Falsification Boundary:** Combine `STRING v12.5`, `GTEx` brain/monocyte eQTLs, `ChEMBL` `LRRK2` kinase inhibitors (`BIIB122`/`DNL201`), and `ClinicalTrials.gov v2` PD trials to compare `LRRK2` inhibition vs. `PPM1H` activation genetic grounding and lung/kidney safety flags (`Open Targets`). Falsified if `LRRK2` monocyte eQTLs do not exceed brain eQTL effect sizes (`p > 0.05`).
- **Pipeline:** `enter_coloc` + `enter_mol` `SIE 2.1` + `enter_core`.
- **Public Datasets & Links:** `W3-26` ChEMBL (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), ClinicalTrials.gov v2 (https://clinicaltrials.gov/api/v2/studies), eQTL Catalogue (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/).

### `ECW3_045` (`jMolPSY245`) — Ubiquitin–Proteasome System (`PSMB5`/`UCHL1`/`STUB1`/`BAG3`/`VCP`) vs. Autophagy Partitioning in Brain Ageing
- **EC-2026 Anchor:** `BRIDGE-006`, `TENS-0034` (`CCT_TRIC`), `086`.
- **Target Genes / Pathways:** `PSMA1`–`PSMA7`, `PSMB5`–`PSMB10` (immunoproteasome `PSMB8/9/10`), `VCP` (`p97`), `BAG3`, `HSPB8`, `STUB1` (`CHIP`), `SQSTM1`.
- **Objective & Falsification Boundary:** Test the classic proteostasis-switch hypothesis (constitutive proteasome decline + immunoproteasome `PSMB8/9/10` + `BAG3`/chaperone-assisted selective autophagy induction) in `GSE11882` (ages 20–99) and `GSE122063` (AD/VaD). Falsified if `PSMB8/9/10` and `BAG3` fail to rise while `PSMB5/6/7` decline in aged/AD cortex (`FDR >= 0.05`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-26` GEO `GSE11882`/`GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/), Reactome (https://reactome.org/download-data).

### `ECW3_046` (`jMolPSY246`) — `V-ATPase` Lysosomal Acidification Complex (`ATP6V0`/`ATP6V1` Subunits) & `PSEN1`–`APP` Endolysosomal Vulnerability
- **EC-2026 Anchor:** `BRIDGE-006`, `110H`, `HADb`.
- **Target Genes / Pathways:** `ATP6V0A1`, `ATP6V0C`, `ATP6V1A`, `ATP6V1B2`, `ATP6V1H`, `ATP6AP1`, `ATP6AP2`, `PSEN1`, `APP`, `SORL1`.
- **Objective & Falsification Boundary:** Evaluate `gnomAD v4.1` LOEUF constraint, `SEA-AD` neuronal downregulation, and `PGC3`/AD/epilepsy GWAS enrichment across all 23 V-ATPase subunits to test whether lysosomal de-acidification is a shared early vulnerability in AD and neurodevelopmental epilepsy. Falsified if V-ATPase subunits show no significant decline (`FDR >= 0.05`) in `GSE122063` AD cortex.
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-14` (http://www.autophagy.lu/), `W3-26` gnomAD (https://gnomad.broadinstitute.org/downloads), SEA-AD (https://portal.brain-map.org/explore/seattle-alzheimers-disease), GEO `GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/).

### `ECW3_047` (`jMolPSY247`) — Heat-Shock Chaperone (`HSPA1A`/`HSP90AA1`/`DNAJB6`/`HSF1`) & Unfolded Protein Response (`UPR`) Druggability Audit
- **EC-2026 Anchor:** `BRIDGE-006`, `TENS-0034`.
- **Target Genes / Pathways:** `HSF1`, `HSPA1A`, `HSPA8`, `HSP90AA1`, `HSP90AB1`, `DNAJB1`, `DNAJB6`, `CRYAB`, `EIF2AK3`, `ERN1`, `ATF6`.
- **Objective & Falsification Boundary:** Contrast `DepMap` CRISPR pan-essentiality (`HSP90AA1`/`HSPA8` toxicity hazards) against non-essential inducible co-chaperones (`DNAJB6`/`HSPB8`/`HSF1`) using `DepMap` Chronos + `Open Targets` safety + `ChEMBL` inhibitors (`arimoclomol`, `17-AAG`, `ISRIB`). Falsified if `HSP90AA1`/`HSPA8` do not show severe pan-essentiality (`Chronos < -1.0`) vs. `DNAJB6`/`CRYAB`.
- **Pipeline:** `enter_core` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-26` DepMap (https://depmap.org/portal/data_page/), Open Targets (https://api.platform.opentargets.org/api/v4/graphql), ChEMBL (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/).

### `ECW3_048` (`jMolPSY248`) — `ATG5`/`ATG7`/`BECN1`/`ULK1`/`WIPI2` Core Macroautophagy Genetic Constraint & Pan-Organ GWAS Audit
- **EC-2026 Anchor:** `HADb`, `083D`, `BRIDGE-002`.
- **Target Genes / Pathways:** `ULK1`, `ULK2`, `BECN1`, `PIK3C3`, `ATG5`, `ATG7`, `ATG12`, `ATG16L1`, `MAP1LC3B`, `GABARAP`, `WIPI2`, `WDR45`.
- **Objective & Falsification Boundary:** Partition `FinnGen R11`, `PGC3`, and AD/PD/ALS heritability onto core macroautophagy genes (`HADb`) vs. selective cargo receptors (`SQSTM1`/`OPTN`/`TAX1BP1`/`NBR1`) to test whether human disease genetics concentrates in **cargo selectivity** rather than core `ATG` machinery. Falsified if core `ATG` genes exceed cargo receptors in disease MAGMA enrichment (`p < 0.05`).
- **Pipeline:** `enter_magma.acat_array` + `enter_ldsc` + `enter_coloc`.
- **Public Datasets & Links:** `W3-14` (http://www.autophagy.lu/), `W3-26` FinnGen (https://www.finngen.fi/en/access_results), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_049` (`jMolPSY249`) — `COP9` Signalosome & `NEDD8` Cullin-RING Ligase (`CUL1`–`CUL5`/`RBX1`/`FBXW7`) Neurodevelopmental & Oncology Split
- **EC-2026 Anchor:** `rOnc`, `SFARI`, `BRIDGE-006`.
- **Target Genes / Pathways:** `CUL1`, `CUL2`, `CUL3` (high-confidence ASD gene), `CUL4B`, `CUL5`, `RBX1`, `FBXW7`, `NEDD8`, `COPS5`, `NAE1`.
- **Objective & Falsification Boundary:** Dissect why `CUL3` and `CUL4B` are major neurodevelopmental/ASD genes (`SFARI`, `LOEUF < 0.15`) while `FBXW7` and `CUL1` are tumor suppressors (`TCGA`/`DepMap`) using `BrainSpan` prenatal expression vs. `TCGA` somatic mutation frequency. Falsified if `CUL3`/`CUL4B` show no higher prenatal brain specificity than `FBXW7` (`p > 0.05`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_core`.
- **Public Datasets & Links:** `W3-26` SFARI (https://gene.sfari.org/database/human-gene/), BrainSpan (https://www.brainspan.org/static/download.html), TCGA (https://gdc.cancer.gov/about-data/publications/pancanatlas), DepMap (https://depmap.org/portal/data_page/).

### `ECW3_050` (`jMolPSY250`) — Liquid–Liquid Phase Separation (`LLPS`: `FUS`/`TARDBP`/`HNRNPA1`/`TIA1`/`G3BP1`) Stress-Granule Prion-Like Domain Audit
- **EC-2026 Anchor:** `110H`, `BRIDGE-001`.
- **Target Genes / Pathways:** `FUS`, `TARDBP`, `HNRNPA1`, `HNRNPA2B1`, `TIA1`, `G3BP1`, `G3BP2`, `EWSR1`, `TAF15`, `MATR3`, `ATXN2`.
- **Objective & Falsification Boundary:** Overlay `AlphaFold DB v4` low-complexity IDR (`pLDDT < 50`) boundaries with `AlphaMissense` and `ClinVar` ALS/FTD pathogenic missense clusters across 11 stress-granule RBPs to map exact phase-transition vulnerability hotspots. Falsified if `ClinVar` pathogenic missense mutations do not cluster inside low-pLDDT prion-like domains vs. RRM domains (`Fisher p > 0.05`).
- **Pipeline:** `enter_mol` `SIE 2.1` + `enter_core`.
- **Public Datasets & Links:** `W3-17` (https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/), `W3-26` AlphaFold DB (https://alphafold.ebi.ac.uk/download), AlphaMissense (https://zenodo.org/records/8208688).

---

## 8. Track 6: Metabolic–Psychiatric Interface: Insulin, Ketogenesis & Amino Acids (`ECW3_051`–`ECW3_060`)

### `ECW3_051` (`jMolPSY251`) — `MAGIC` Fasting Insulin / Glycemic Traits × `PGC3` Psychiatric Bidirectional Multivariable MR
- **EC-2026 Anchor:** `083D`, `097D`, `REV002C`.
- **Target Genes / Pathways:** `INSR`, `IRS1`, `IRS2`, `TCF7L2`, `PPARG`, `SLC30A8`, `GCKR`, `MTNR1B` + genome-wide `MAGIC` instruments.
- **Objective & Falsification Boundary:** Perform BMI-conditioned multivariable `enter_mr` of `MAGIC` fasting insulin, fasting glucose, and HbA1c on MDD, SCZ, BIP, AD, and PD to test whether insulin resistance causally drives MDD/AD independently of BMI (`GIANT`). Falsified if fasting insulin→MDD and fasting insulin→AD MR become null (`p > 0.05`) after BMI MVMR adjustment.
- **Pipeline:** `enter_mr` (MVMR + Steiger + Fieller) + `enter_ldsc`.
- **Public Datasets & Links:** `W3-15` (https://magicinvestigators.org/downloads/), `W3-16` (https://portals.broadinstitute.org/collaboration/giant/index.php/GIANT_consortium_data_files), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_052` (`jMolPSY252`) — Brain Ketolysis & Monocarboxylate Transport (`BDH1`/`OXCT1`/`SLC16A1`/`SLC16A7`) Ageing & Mood Rescue Audit
- **EC-2026 Anchor:** `BRIDGE-002`, `083D`, `GSE11882`.
- **Target Genes / Pathways:** `BDH1`, `OXCT1` (`SCOT`), `ACAT1`, `HMGCS2`, `SLC16A1` (`MCT1`), `SLC16A7` (`MCT2`), `SLC16A3` (`MCT4`), `SLC2A1` (`GLUT1`), `SLC2A3` (`GLUT3`).
- **Objective & Falsification Boundary:** Test the "brain glucose hypometabolism vs. preserved ketone utilization" hypothesis directly in `GSE11882` (ages 20–99) and `GSE122063` (AD/VaD) by contrasting age/AD slopes of glycolytic transporters (`SLC2A1`/`SLC2A3`/`HK1`/`PFKP`) against ketolytic enzymes (`BDH1`/`OXCT1`/`SLC16A1`). Falsified if ketolytic genes decline at the same or steeper slope than glycolytic genes (`p < 0.05`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-26` GEO `GSE11882`/`GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/), MitoCarta 3.0 (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls).

### `ECW3_053` (`jMolPSY253`) — Branched-Chain Amino Acid (`BCAA`: `BCAT1/2`/`BCKDHA`/`PPM1K`) & `LAT1` (`SLC7A5`) Neuro-Metabolic MR
- **EC-2026 Anchor:** `BRIDGE-002`, `097D`, `Metabolomics Workbench`.
- **Target Genes / Pathways:** `BCAT1`, `BCAT2`, `BCKDHA`, `BCKDHB`, `PPM1K`, `SLC7A5` (`LAT1`, BBB neutral amino-acid transporter), `SLC3A2`.
- **Objective & Falsification Boundary:** Run 2-sample `enter_mr` of open plasma leucine/isoleucine/valine mQTLs (`OpenGWAS` / `PPM1K` locus) on T2D, MDD, SCZ, ASD, and AD, testing whether elevated BCAAs causally impair T2D without directly causing MDD/SCZ (or via `SLC7A5` tryptophan competition). Falsified if BCAA→MDD/SCZ MR is null (`p > 0.05`) while BCAA→T2D is positive (`FDR < 0.05`).
- **Pipeline:** `enter_mr` (bidirectional + Steiger) + `enter_coloc`.
- **Public Datasets & Links:** `W3-26` OpenGWAS (https://gwas.mrcieu.ac.uk/), Metabolomics Workbench (https://www.metabolomicsworkbench.org/rest/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_054` (`jMolPSY254`) — Adipokine (`LEP`/`LEPR`/`ADIPOQ`/`ADIPOR1–2`/`RETN`) Cis-pQTL MR Firewall Against Depression & Dementia
- **EC-2026 Anchor:** `REV002A`–`C`, `BRIDGE-008`, `deCODE`.
- **Target Genes / Pathways:** `LEP`, `LEPR`, `ADIPOQ`, `ADIPOR1`, `ADIPOR2`, `RETN`, `RBP4`, `NAMPT`, `FABP4`.
- **Objective & Falsification Boundary:** Test whether genetically predicted plasma leptin (`LEP`) and adiponectin (`ADIPOQ`) cis-pQTLs (`deCODE`) causally modulate MDD, BIP, or AD after conditioning on BMI (`GIANT`), separating adipokine signaling from adiposity confounding. Falsified if `ADIPOQ` and `LEP` cis-pQTL MR are both null (`p > 0.05`) after BMI adjustment.
- **Pipeline:** `enter_mr` (cis-pQTL + MVMR) + `enter_coloc`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-16` (https://portals.broadinstitute.org/collaboration/giant/index.php/GIANT_consortium_data_files), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_055` (`jMolPSY255`) — `AMPK` (`PRKAA1/2`/`PRKAB1/2`/`STK11`) vs. `mTORC1` (`MTOR`/`RPTOR`/`TSC1/2`) Metabolic–Neurodevelopmental Axis
- **EC-2026 Anchor:** `083D`, `SFARI`, `BRIDGE-002`.
- **Target Genes / Pathways:** `PRKAA1`, `PRKAA2`, `PRKAB1`, `PRKAG2`, `STK11` (`LKB1`), `MTOR`, `RPTOR`, `RICTOR`, `TSC1`, `TSC2`, `PTEN`, `AKT1`.
- **Objective & Falsification Boundary:** Contrast `PTEN`/`TSC1`/`TSC2`/`MTOR` (mTORopathy ASD/epilepsy cluster) against `PRKAA1/2`/`STK11` (metformin/AMPK metabolic longevity axis) across `gnomAD v4.1`, `SFARI`, `PGC3`, and `OpenFDA FAERS` (`metformin` vs. `everolimus`). Falsified if `AMPK` subunits show equivalent ASD/epilepsy constraint and genetic enrichment to `TSC1/2`/`PTEN` (`p > 0.05`).
- **Pipeline:** `enter_magma.acat_array` + `enter_core` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-26` SFARI (https://gene.sfari.org/database/human-gene/), gnomAD (https://gnomad.broadinstitute.org/downloads), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_056` (`jMolPSY256`) — `PPARG`/`PPARA`/`PPARD` & `FGF21` Metabolic Nuclear-Receptor Repurposing Audit (Pioglitazone/Fenofibrate in Mood & AD)
- **EC-2026 Anchor:** `BRIDGE-010`, `083D`, `ClinicalTrials.gov v2`.
- **Target Genes / Pathways:** `PPARA`, `PPARD`, `PPARG`, `RXRA`, `PPARGC1A`, `FGF21`, `KLB` (beta-klotho).
- **Objective & Falsification Boundary:** Integrate `PPARG` cis-eQTL/T2D genetic-proxy MR (`enter_mr`) against AD/PD/MDD/stroke, `ClinicalTrials.gov v2` pioglitazone neuro-trial outcomes (e.g., TOMMORROW failure), and `OpenFDA FAERS` True-PS safety (edema, heart failure, fracture). Falsified if `PPARG` genetic-proxy MR shows protective AD effect (`p < 0.05`) despite Phase 3 failure.
- **Pipeline:** `enter_mr` (drug-target proxy) + `enter_coloc` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-15` (https://magicinvestigators.org/downloads/), `W3-26` ClinicalTrials.gov v2 (https://clinicaltrials.gov/api/v2/studies), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_057` (`jMolPSY257`) — `SGLT2` (`SLC5A2`) & `GIPR` Genetic-Proxy MR on Dementia, Depression & Cardiovascular Protection
- **EC-2026 Anchor:** `BRIDGE-010`, `083D`, `TENS-0014` (`GLP1R`).
- **Target Genes / Pathways:** `SLC5A2` (`SGLT2`), `SLC5A1` (`SGLT1`), `GIPR`, `GLP1R`, `GCGR`, `DPP4`.
- **Objective & Falsification Boundary:** Construct HbA1c-scaled `SLC5A2` and `GIPR` cis-genetic drug-target instruments (`MAGIC`/`FinnGen`) and test via `enter_mr` whether SGLT2 inhibition and GIPR agonism confer causal protection against AD, vascular dementia, stroke, and MDD. Falsified if `SLC5A2` proxy MR is null (`p > 0.05`) for both AD and vascular dementia.
- **Pipeline:** `enter_mr` (cis drug-target MR) + `enter_coloc`.
- **Public Datasets & Links:** `W3-15` (https://magicinvestigators.org/downloads/), `W3-26` FinnGen (https://www.finngen.fi/en/access_results), Open Targets (https://api.platform.opentargets.org/api/v4/graphql).

### `ECW3_058` (`jMolPSY258`) — Brain Cholesterol Biosynthesis & Efflux (`APOE`/`ABCA1`/`ABCG1`/`CYP46A1`/`HMGCR`/`DHCR24`) Across AD & Psychiatry
- **EC-2026 Anchor:** `097D`, `BRIDGE-009`.
- **Target Genes / Pathways:** `APOE`, `ABCA1`, `ABCG1`, `CYP46A1`, `HMGCR`, `DHCR24`, `SREBF2`, `LDLR`, `LRP1`, `CLU`.
- **Objective & Falsification Boundary:** Separate astrocytic CNS cholesterol efflux (`APOE`/`ABCA1`/`CYP46A1`, `Bryois` astrocyte eQTLs) from hepatic LDL-C (`HMGCR`/`PCSK9`/`LDLR`) across AD, SCZ, and MDD via `enter_mr` + `enter_coloc`, testing statin (`HMGCR` proxy) neuropsychiatric safety. Falsified if `HMGCR` cis-MR shows harmful cognitive/AD effect (`p < 0.05`).
- **Pipeline:** `enter_mr` + `enter_coloc` + `enter_twas`.
- **Public Datasets & Links:** `W3-26` Bryois (https://zenodo.org/records/5543735), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_059` (`jMolPSY259`) — `Uric Acid` (`SLC2A9`/`ABCG2`) Antioxidant Paradox in Parkinson's, AD & Bipolar Disorder (MR Firewall)
- **EC-2026 Anchor:** `BRIDGE-009`, `CONN06B`.
- **Target Genes / Pathways:** `SLC2A9`, `ABCG2`, `SLC22A12` (`URAT1`), `SLC17A1`, `GCKR`, `XDH` (xanthine oxidase).
- **Objective & Falsification Boundary:** Re-audit the famous urate-neuroprotection hypothesis (SURE-PD3 inosine trial failed!) using `SLC2A9`/`ABCG2` cis-only vs. genome-wide `enter_mr` against PD, AD, BIP, and gout (`FinnGen`/`CKDGen` open urate GWAS). Falsified as a causal PD therapy if `SLC2A9`/`ABCG2` urate MR is null (`IVW p > 0.05`) on PD (explaining SURE-PD3 failure).
- **Pipeline:** `enter_mr` (cis-only + Fieller + Steiger) + `enter_coloc`.
- **Public Datasets & Links:** `W3-26` GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), FinnGen (https://www.finngen.fi/en/access_results).

### `ECW3_060` (`jMolPSY260`) — Thyroid Hormone Axis (`DIO2`/`SLC16A2`/`THRA`/`THRB`/`TSHR`) Brain-Specific Deiodinase & Mood Disorder MR
- **EC-2026 Anchor:** `BRIDGE-005`, `BRIDGE-009`.
- **Target Genes / Pathways:** `DIO2` (`rs225014` Thr92Ala), `DIO1`, `DIO3`, `SLC16A2` (`MCT8`), `THRA`, `THRB`, `TSHR`, `FOXE1`, `TPO`.
- **Objective & Falsification Boundary:** Run `enter_mr` of open TSH and free-T4 GWAS (`Teumer`/`FinnGen`) plus `DIO2` cortical cis-eQTL colocalization against MDD, BIP, and cognitive performance to resolve whether brain-local `DIO2` T4→T3 conversion mediates antidepressant response independently of serum TSH. Falsified if neither serum TSH/FT4 MR nor `DIO2` brain eQTL colocalization reaches `p < 0.05` / `PP.H4 >= 0.50`.
- **Pipeline:** `enter_mr` + `enter_coloc` + `enter_twas`.
- **Public Datasets & Links:** `W3-26` FinnGen (https://www.finngen.fi/en/access_results), GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

---

## 9. Track 7: Rare CNVs, Tandem Repeats (`STRs`), Dosage Sensitivity & Polygenic Interplay (`ECW3_061`–`ECW3_070`)

### `ECW3_061` (`jMolPSY261`) — `pHaplo`/`pTriplo` Dosage-Sensitivity Dissection of 12 Recurrent Psychiatric CNVs (`22q11.2`, `16p11.2`, `15q13.3`, `1q21.1`, `3q29`)
- **EC-2026 Anchor:** `SFARI`, `BRIDGE-004`, `Collins 2022`.
- **Target Genes / Pathways:** All genes inside the 12 canonical psychiatric CNVs (`TBX1`, `COMT`, `DGCR8`, `PRODH`, `KCTD13`, `TAOK2`, `MAPK3`, `CHRNA7`, `OTUD7A`, `DLG1`, `PAK2`, `NRXN1`).
- **Objective & Falsification Boundary:** Rank candidate driver genes within each recurrent CNV by combining `Collins 2022` `pHaplo`/`pTriplo` (`W3-18`), `gnomAD v4.1` LOEUF, `BrainSpan` prenatal expression, and `PGC3` common-variant MAGMA Z-scores. Falsified if `pHaplo >= 0.86` genes do not significantly out-score non-dosage-sensitive CNV neighbors in `PGC3` SCZ/ASD MAGMA (`p > 0.05`).
- **Pipeline:** `enter_magma.acat_array` + `enter_core`.
- **Public Datasets & Links:** `W3-18` (https://zenodo.org/records/6347673), `W3-17` (https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/), `W3-26` gnomAD (https://gnomad.broadinstitute.org/downloads), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_062` (`jMolPSY262`) — `WebSTR` Expression-Modulating Short Tandem Repeats (`eSTRs`) Fine-Mapping Inside `PGC3` Psychiatric GWAS Loci
- **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-009`, `WebSTR`.
- **Target Genes / Pathways:** Published `GTEx` brain `eSTRs` (`Fotsing 2019` / `WebSTR`) overlapping `PGC3` SCZ, BIP, MDD, and ASD credible sets.
- **Objective & Falsification Boundary:** Intersect open `WebSTR` brain `eSTR` catalogs with `PGC3` fine-mapped loci (`enter_fmap`) to identify loci where a polymorphic tandem repeat (invisible to standard SNP arrays) explains a larger fraction of cortical expression variance than the lead SNP. Falsified if `<10` `PGC3` loci harbor high-confidence brain `eSTRs` (`CAVIAR >= 0.2`).
- **Pipeline:** `enter_fmap` + `enter_coloc` + `enter_core`.
- **Public Datasets & Links:** `W3-19` (https://webstr.ucsd.edu/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/), GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECW3_063` (`jMolPSY263`) — Repeat-Expansion Disorder Genes (`HTT`/`ATXN1–3`/`FMR1`/`C9orf72`/`DMPK`/`FXN`) Normal-Range Constraint & Psychiatric Overlap
- **EC-2026 Anchor:** `BRIDGE-019` (`C9orf72`), `110H`, `WebSTR`.
- **Target Genes / Pathways:** `HTT`, `ATXN1`, `ATXN2`, `ATXN3`, `ATXN7`, `CACNA1A`, `TBP`, `FMR1`, `C9orf72`, `DMPK`, `FXN`, `RFC1`, `NOTCH2NLC`.
- **Objective & Falsification Boundary:** Audit whether normal-range common-variant eQTLs/sQTLs at 13 repeat-expansion loci confer polygenic risk to SCZ, MDD, BIP, or AD (`PGC3`/`Bellenguez`), separating toxic repeat-expansion gain-of-function from common-variant regulatory risk. Falsified if `>3` repeat-expansion loci show common-variant `PP.H4 >= 0.70` with SCZ or MDD.
- **Pipeline:** `enter_coloc` + `enter_magma.acat_array` + `enter_core`.
- **Public Datasets & Links:** `W3-19` (https://webstr.ucsd.edu/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/), GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECW3_064` (`jMolPSY264`) — `gnomAD-SV v4.1` Mobile-Element Insertion (`Alu`/`LINE-1`/`SVA`) & Structural-Variant Purifying Selection in Brain Genes
- **EC-2026 Anchor:** `BRIDGE-007`, `ECNEXT080`, `gnomAD-SV`.
- **Target Genes / Pathways:** `SynGO` synaptic genes, `SFARI` ASD genes, and `MitoCarta 3.0` genes intersected with `gnomAD-SV v4.1` open SV allele frequencies.
- **Objective & Falsification Boundary:** Compare structural-variant (`DEL`/`DUP`/`INV`/`MEI`) depletion across `SynGO`, `SFARI`, `MitoCarta`, and olfactory-receptor negative-control gene sets to test whether synaptic/ASD genes undergo stronger SV purifying selection than metabolic/mitochondrial genes. Falsified if `SynGO`/`SFARI` SV depletion does not exceed `MitoCarta 3.0` (`Mann-Whitney p > 0.05`).
- **Pipeline:** `enter_core` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-17` (https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/), `W3-26` gnomAD (https://gnomad.broadinstitute.org/downloads), SynGO (https://www.syngoportal.org/), MitoCarta 3.0 (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls).

### `ECW3_065` (`jMolPSY265`) — `22q11.2` Mitochondrial Sub-Module (`MRPL40`/`PRODH`/`SLC25A1`/`TXNRD2`/`TANGO2`) vs. `DGCR8` miRNA-Biogenesis Dissection
- **EC-2026 Anchor:** `BRIDGE-002`, `MitoCarta 3.0`, `SFARI`.
- **Target Genes / Pathways:** `MRPL40`, `PRODH`, `SLC25A1`, `TXNRD2`, `TANGO2`, `ZDHHC8` (6 mitochondrial `22q11.2` genes) vs. `DGCR8`, `COMT`, `TBX1`, `RANBP1`.
- **Objective & Falsification Boundary:** Dissect the `22q11.2` psychosis deletion locus into its 6 `MitoCarta 3.0` mitochondrial genes vs. `DGCR8`/`COMT` using `GTEx` cortical co-expression, `SEA-AD` neuronal specificity, and `pHaplo` scores to quantify the mitochondrial contribution to `22q11.2` schizophrenia penetrance. Falsified if the 6 mitochondrial genes show lower `pHaplo` and cortical expression than non-mitochondrial `22q11.2` genes (`p > 0.05`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-18` (https://zenodo.org/records/6347673), `W3-26` MitoCarta 3.0 (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls), GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECW3_066` (`jMolPSY266`) — `ClinVar` VUS (Variants of Uncertain Significance) Reclassification Benchmark Using `AlphaMissense` + `SpliceAI` in Neurogenetics
- **EC-2026 Anchor:** `EMOL11`, `BRIDGE-001`, `ClinVar`.
- **Target Genes / Pathways:** `ClinVar` missense & splice-region VUS across 100 actionable neurodevelopmental/epilepsy/neurodegenerative genes (`SCN1A`, `SYNGAP1`, `STXBP1`, `KCNQ2`, `GRIN2A`, `APP`, `PSEN1`, `MAPT`, `SOD1`, `TARDBP`).
- **Objective & Falsification Boundary:** Calibrate `AlphaMissense` + `SpliceAI` joint likelihood ratios on `ClinVar` Benign vs. Pathogenic truth sets (`AUROC`/Brier) and quantify what fraction of neurogenetic VUS can be cleanly triaged under `enter-mol v0.9.0` `SIE 2.1` confidence bounds. Falsified if joint `AlphaMissense`+`SpliceAI` `AUROC < 0.90` on held-out `ClinVar` Pathogenic vs. Benign variants.
- **Pipeline:** `enter_mol` (`SIE 2.1`, `ALGORITHM_CONTRACTS`) + `enter_core`.
- **Public Datasets & Links:** `W3-17` (https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/), `W3-26` AlphaMissense (https://zenodo.org/records/8208688), SpliceAI (https://github.com/Illumina/SpliceAI).

### `ECW3_067` (`jMolPSY267`) — Monogenic–Polygenic Convergence: `SCHEMA` Ultra-Rare SCZ Genes (`SETD1A`/`CUL1`/`XPO7`/`TRIO`/`CACNA1G`/`SP4`/`GRIA3`/`GRIN2A`/`HERC1`/`RB1CC1`) vs. `PGC3` Common Variants
- **EC-2026 Anchor:** `BRIDGE-004`, `BRIDGE-009`, `SCHEMA`/`PGC3`.
- **Target Genes / Pathways:** All 10 exome-wide significant `SCHEMA` SCZ genes (`SETD1A`, `CUL1`, `XPO7`, `TRIO`, `CACNA1G`, `SP4`, `GRIA3`, `GRIN2A`, `HERC1`, `RB1CC1`) + 22 `FDR < 0.05` genes.
- **Objective & Falsification Boundary:** Test `SCHEMA` × `PGC3` convergence across `GTEx` eQTLs, `STRING v12.5` 1-hop PPI network, `SynGO`, and `SEA-AD` cell types to verify whether ultra-rare LoF SCZ genes and common-variant GWAS loci converge on the exact same excitatory-neuron synaptic/chromatin network. Falsified if `SCHEMA` 1-hop PPI neighbors show no `PGC3` MAGMA enrichment (`p > 0.05`).
- **Pipeline:** `enter_magma.acat_array` + `enter_coloc` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/), STRING v12.5 (https://string-db.org/cgi/download), SynGO (https://www.syngoportal.org/).

### `ECW3_068` (`jMolPSY268`) — `16p11.2` Mirror-Phenotype (`Macrocephaly`/`Obesity` Deletion vs. `Microcephaly`/`Schizophrenia` Duplication) Gene-Level Dosage Map
- **EC-2026 Anchor:** `097D`, `GIANT`, `SFARI`.
- **Target Genes / Pathways:** All 29 protein-coding genes in `16p11.2 BP4–BP5` (`KCTD13`, `TAOK2`, `MAPK3`, `SEZ6L2`, `DOC2A`, `PRRT2`, `ALDOA`, `SH2B1` flanking).
- **Objective & Falsification Boundary:** Partition `16p11.2` into metabolic (`SH2B1`/`ALDOA` — `GIANT` BMI) vs. neurodevelopmental (`TAOK2`/`MAPK3`/`KCTD13`/`PRRT2` — `PGC3` SCZ/ASD + `BrainSpan`) sub-modules via `pHaplo`/`pTriplo` and `enter_coloc`. Falsified if `SH2B1` fails `PP.H4 >= 0.80` with BMI or `TAOK2`/`MAPK3` fail cortical expression enrichment.
- **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_core`.
- **Public Datasets & Links:** `W3-18` (https://zenodo.org/records/6347673), `W3-16` (https://portals.broadinstitute.org/collaboration/giant/index.php/GIANT_consortium_data_files), `W3-26` BrainSpan (https://www.brainspan.org/static/download.html).

### `ECW3_069` (`jMolPSY269`) — Mitochondrial DNA (`mtDNA`) Heteroplasmy & Nuclear–Mitochondrial (`mito-nuclear`) Epistasis Proxy Atlas
- **EC-2026 Anchor:** `BRIDGE-002`, `MitoCarta 3.0`, `086`.
- **Target Genes / Pathways:** Nuclear-encoded mtDNA maintenance & replication machinery (`POLG`, `POLG2`, `TWNK`, `TFAM`, `SSBP1`, `MGME1`, `MPV17`, `SLC25A4`, `OPA1`, `MFN1`, `MFN2`).
- **Objective & Falsification Boundary:** Perform `enter_mr` of open `mtDNA` copy-number GWAS (`Longchamps`/`Chong` in GWAS Catalog) on AD, PD, SCZ, MDD, and longevity, separating true mitochondrial-biogenesis effects (`TFAM`/`TWNK` cis-loci) from platelet/leukocyte blood-count confounding (`MVMR` with platelet/WBC counts). Falsified if `mtDNA-CN`→AD/MDD MR collapses (`p > 0.05`) after blood-cell-count MVMR adjustment.
- **Pipeline:** `enter_mr` (MVMR with blood cell counts) + `enter_coloc`.
- **Public Datasets & Links:** `W3-26` GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), MitoCarta 3.0 (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls).

### `ECW3_070` (`jMolPSY270`) — Recessive Carrier Burden vs. Heterozygous Risk (`GBA1`/`TREM2`/`ABCA7`/`PRKN`/`PINK1`/`ATP7B`) Dominance-Model Audit
- **EC-2026 Anchor:** `BRIDGE-006`, `gnomAD v4.1`, `FinnGen`.
- **Target Genes / Pathways:** 30 classic autosomal-recessive neurological/metabolic disease genes (`GBA1`, `PRKN`, `PINK1`, `ATP7B`, `HEXA`, `NPC1`, `SMPD1`, `GALC`, `CLN3`, `TREM2`).
- **Objective & Falsification Boundary:** Contrast `FinnGen R11` additive vs. recessive GWAS models and `gnomAD v4.1` carrier frequencies across 30 recessive genes to identify which recessive genes exert true heterozygous adult-onset psychiatric/neurodegenerative penetrance (`GBA1`, `TREM2`) vs. pure recessive neutrality (`HEXA`, `ATP7B`). Falsified if `<3` classic recessive genes show replicated heterozygous adult risk (`FDR < 0.05`).
- **Pipeline:** `enter_core` + `enter_magma.acat_array` + `enter_coloc`.
- **Public Datasets & Links:** `W3-26` FinnGen (https://www.finngen.fi/en/access_results), gnomAD (https://gnomad.broadinstitute.org/downloads), ClinVar (https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/).

---

## 10. Track 8: Neurovascular, Glymphatic (`AQP4`), Retinal-Brain & Vagal Heart–Brain Axis (`ECW3_071`–`ECW3_080`)

### `ECW3_071` (`jMolPSY271`) — Glymphatic Astrocytic Endfoot Complex (`AQP4`/`SNTA1`/`DAG1`/`DTNA`/`DMD`) Polarization in AD, VaD & Sleep Deprivation
- **EC-2026 Anchor:** `BRIDGE-008`, `GSE122063`, `SDKP`.
- **Target Genes / Pathways:** `AQP4`, `SNTA1` (alpha-syntrophin), `DAG1` (dystroglycan), `DTNA`, `DMD`, `MLC1`, `GJA1` (`CX43`), `KCNJ10` (`KIR4.1`).
- **Objective & Falsification Boundary:** Quantify astrocytic endfoot dystrophin-associated complex (`AQP4`/`SNTA1`/`DAG1`) expression trajectories in `GSE122063` (AD/VaD) and `SEA-AD`, paired with `Bryois` astrocyte eQTL colocalization against `SDKP` sleep and AD/stroke GWAS. Falsified if `AQP4`–`SNTA1` stoichiometry shows zero disruption (`FDR >= 0.05`) in AD/VaD cortex and null genetic colocalization.
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_coloc` + `enter_spatial`.
- **Public Datasets & Links:** `W3-01` (https://sleep.hugeamp.org/downloads.html), `W3-26` GEO `GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/), Bryois (https://zenodo.org/records/5543735), SEA-AD (https://portal.brain-map.org/explore/seattle-alzheimers-disease).

### `ECW3_072` (`jMolPSY272`) — Cerebral Small-Vessel Disease (`NOTCH3`/`HTRA1`/`COL4A1`/`COL4A2`/`FOXF2`/`TRIM47`) Causal Bridge to Vascular Dementia & Late-Life MDD
- **EC-2026 Anchor:** `GSE43292`, `MEGASTROKE`, `BRIDGE-008`.
- **Target Genes / Pathways:** `NOTCH3` (CADASIL), `HTRA1` (CARASIL), `COL4A1`, `COL4A2`, `FOXF2`, `TRIM47`, `SH3PXD2A`, `ICA1L`, `WDR12`.
- **Objective & Falsification Boundary:** Perform `enter_mr` and `enter_coloc` of `MEGASTROKE`/`GIGASTROKE` small-vessel stroke and white-matter hyperintensity (`WMH`) GWAS against AD, vascular dementia (`FinnGen`), and `PGC3` MDD, checking `GSE43292` carotid atheroma expression. Falsified if `WMH`/SVD genetic liability fails to causally elevate vascular dementia (`IVW p > 0.05`) or shows null effect on MDD.
- **Pipeline:** `enter_mr` + `enter_coloc` + `enter_cell.paired_donor_contrast`.
- **Public Datasets & Links:** `W3-20` (https://www.megastroke.org/download.html), `W3-26` FinnGen (https://www.finngen.fi/en/access_results), GEO `GSE43292` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/).

### `ECW3_073` (`jMolPSY273`) — Retinal-Brain Window: Open UKBB Retinal OCT (`RNFL`/`GCC`/Vascular Fractal) Genetic Correlation with SCZ, AD & PD
- **EC-2026 Anchor:** `BRIDGE-008`, `BRIDGE-009`.
- **Target Genes / Pathways:** Open retinal thickness/vasculature GWAS loci (`MAPT`, `TMCO1`, `SIX6`, `ATOH7`, `LINC00461`, `MEF2C`).
- **Objective & Falsification Boundary:** Compute `enter_ldsc` genetic correlations and bidirectional `enter_mr` between open retinal nerve-fiber-layer (`RNFL`) / macular thickness GWAS (`GWAS Catalog` / `Pan-UKBB`) and SCZ, AD, PD, and glaucoma (`FinnGen`) to test whether retinal thinning is a genetically shared proxy for cortical degeneration. Falsified if `RNFL` shows null genetic correlation (`p > 0.05`) with SCZ, AD, and PD after glaucoma exclusion.
- **Pipeline:** `enter_ldsc` + `enter_mr` + `enter_coloc`.
- **Public Datasets & Links:** `W3-26` Pan-UKBB (https://pan.ukbb.broadinstitute.org/downloads), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), FinnGen (https://www.finngen.fi/en/access_results).

### `ECW3_074` (`jMolPSY274`) — Heart-Rate Variability (`HRV`) & Vagal Cholinergic Anti-Inflammatory Reflex (`CHRNA7`/`ACHE`/`ADRB1`/`HCN4`) in Depression & Anxiety
- **EC-2026 Anchor:** `EC-001` (`SRL`), `BRIDGE-003`, `BRIDGE-009`.
- **Target Genes / Pathways:** `HCN4`, `GNG11`, `RGS6`, `SYT10`, `CHRNA7`, `CHRM2`, `ACHE`, `BCHE`, `ADRB1`, `ADRB2`.
- **Objective & Falsification Boundary:** Perform bidirectional `enter_mr` between open `HRV` (`RMSSD`/`SDNN`, Nolte/UKBB in GWAS Catalog) and `PGC3` MDD, ANX, PTSD, and SCZ to test whether reduced vagal tone causally increases depression risk vs. being a downstream consequence of psychiatric stress/medications. Falsified if forward `HRV`→MDD MR is null (`p > 0.05`) while reverse MDD→`HRV` is significant.
- **Pipeline:** `enter_mr` (bidirectional + Steiger) + `enter_ldsc`.
- **Public Datasets & Links:** `W3-26` GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_075` (`jMolPSY275`) — Blood Pressure (`SBP`/`DBP`) & Pulse-Pressure Multivariable MR Firewall Across Stroke, AD & Depression
- **EC-2026 Anchor:** `BRIDGE-009`, `MEGASTROKE`, `083D`.
- **Target Genes / Pathways:** Antihypertensive drug-target cis-genes (`ACE`, `AGT`, `AGTR1`, `CACNA1C`, `SLC12A3`, `ADRB1`, `NR3C2`).
- **Objective & Falsification Boundary:** Compare cis drug-target `enter_mr` across 5 antihypertensive classes (`ACEi`, `ARB`, `CCB`/`CACNA1C`, `beta-blocker`, `thiazide`) on stroke, vascular dementia, AD, and MDD (`PGC3`/`FinnGen`) to resolve the observational blood-pressure–AD paradox and `CACNA1C` psychiatric safety. Falsified if `ACE` or `CACNA1C` cis-MR shows elevated AD or MDD risk (`FDR < 0.05`).
- **Pipeline:** `enter_mr` (cis drug-target MR) + `enter_coloc`.
- **Public Datasets & Links:** `W3-20` (https://www.megastroke.org/download.html), `W3-26` OpenGWAS (https://gwas.mrcieu.ac.uk/), FinnGen (https://www.finngen.fi/en/access_results).

### `ECW3_076` (`jMolPSY276`) — `CGRP` (`CALCA`/`CALCRL`/`RAMP1`) Migraine–Depression–Vascular Shared Genetic Architecture & Safety Audit
- **EC-2026 Anchor:** `BRIDGE-010`, `GPCRdb`, `OpenFDA FAERS`.
- **Target Genes / Pathways:** `CALCA`, `CALCB`, `CALCRL`, `RAMP1`, `HTR1B`, `HTR1D`, `HTR1F`, `LRP1`, `PRDM16`, `TRPM8`.
- **Objective & Falsification Boundary:** Colocalize migraine GWAS (`Hautakangas`/`FinnGen`) with `PGC3` MDD and `MEGASTROKE`, paired with `GPCRdb` `CALCRL`–`RAMP1` structures and `OpenFDA FAERS` True-PS safety for gepants/mAbs (`erenumab`, `rimegepant`, `ubrogepant`, `galcanezumab`). Falsified if migraine–MDD genetic correlation fails `enter_ldsc` (`p > 0.05`) or CGRP inhibitors show elevated True-PS cardiovascular ROR.
- **Pipeline:** `enter_ldsc` + `enter_coloc` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-26` FinnGen (https://www.finngen.fi/en/access_results), GPCRdb (https://gpcrdb.org/services/), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_077` (`jMolPSY277`) — Choroid Plexus & CSF-Secretion (`TTR`/`FOLR1`/`SLC4A5`/`AQP1`/`KL`) Brain-Ageing Barrier Atlas
- **EC-2026 Anchor:** `BRIDGE-008`, `086` ageing suite, `HPA`.
- **Target Genes / Pathways:** `TTR` (transthyretin), `FOLR1`, `AQP1`, `SLC4A5`, `KL` (`Klotho`, high choroid-plexus expression), `CLIC6`, `HTR2C`.
- **Objective & Falsification Boundary:** Integrate `HPA` choroid-plexus-enriched transcripts, `deCODE` plasma `KL`/`TTR` cis-pQTLs, and `GSE11882`/`GSE122063` ageing/AD cohorts to test whether `KL` (Klotho) and `TTR` act as protective CSF-barrier resilience factors. Falsified if `KL` cis-pQTL MR is null (`p > 0.05`) for both longevity and AD.
- **Pipeline:** `enter_mr` + `enter_coloc` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-26` HPA (https://www.proteinatlas.org/about/download), GEO `GSE11882`/`GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/).

### `ECW3_078` (`jMolPSY278`) — `VEGF`/`ANGPT`/`TIE2` (`VEGFA`/`KDR`/`FLT1`/`TEK`/`ANGPT2`) Neuro-Angiogenic Coupling in Stroke, AD & Glioblastoma
- **EC-2026 Anchor:** `rOnc`, `MEGASTROKE`, `BRIDGE-008`.
- **Target Genes / Pathways:** `VEGFA`, `VEGFB`, `KDR`, `FLT1`, `NRP1`, `ANGPT1`, `ANGPT2`, `TEK` (`TIE2`), `ENG`, `ACVRL1`.
- **Objective & Falsification Boundary:** Contrast `TCGA` glioblastoma angiogenesis (`VEGFA`/`ANGPT2` survival hazard) against `GSE122063` vascular dementia and `deCODE` `VEGFA` cis-pQTL MR (`enter_mr`) on stroke and AD to define the neurovascular–oncology trade-off boundary. Falsified if `VEGFA` cis-pQTL MR shows identical risk direction in glioblastoma and ischemic stroke (`p > 0.05`).
- **Pipeline:** `enter_mr` + `enter_coloc` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-20` (https://www.megastroke.org/download.html), `W3-26` TCGA (https://gdc.cancer.gov/about-data/publications/pancanatlas).

### `ECW3_079` (`jMolPSY279`) — Coagulation & Fibrinolysis (`F2`/`F5`/`F11`/`VWF`/`SERPINE1`/`PLAT`) Vascular-Cognitive MR Firewall
- **EC-2026 Anchor:** `GSE43292`, `MEGASTROKE`, `083D` (`SERPINE1`/PAI-1 senescence).
- **Target Genes / Pathways:** `F2`, `F5`, `F11`, `FGG`, `VWF`, `ADAMTS13`, `PLAT` (`tPA`), `SERPINE1` (`PAI-1`), `PROCR`.
- **Objective & Falsification Boundary:** Run `deCODE` cis-pQTL `enter_mr` of `F11`, `VWF`, `ADAMTS13`, and `SERPINE1` on `MEGASTROKE` cardioembolic/large-artery stroke vs. `AD` and `MDD` to separate thrombotic vascular dementia from amyloid-driven AD. Falsified if `F11`/`VWF` cis-pQTLs show `IVW p < 0.05` on amyloid AD after stroke adjustment.
- **Pipeline:** `enter_mr` (cis-pQTL + MVMR) + `enter_coloc`.
- **Public Datasets & Links:** `W3-10` (https://www.decode.com/summarydata/), `W3-20` (https://www.megastroke.org/download.html), `W3-26` GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECW3_080` (`jMolPSY280`) — Hearing-Loss (`GJB2`/`SLC26A4`/`EYA4`/`TRIOBP`) Sensory-Deprivation vs. Shared-Genetics Dementia MR Audit
- **EC-2026 Anchor:** `BRIDGE-009`, `086` ageing suite.
- **Target Genes / Pathways:** Age-related hearing-impairment (`ARHI`) GWAS loci (`TRIOBP`, `EYA4`, `ILDR1`, `SPTBN1`, `ARHGEF28`, `FSCN2`).
- **Objective & Falsification Boundary:** Test via bidirectional `enter_mr` (`FinnGen`/`UKBB` open hearing-loss GWAS ↔ AD/VaD/MDD) whether midlife hearing loss is a genetically causal driver of dementia or a non-genetic/vascular proxy. Falsified if hearing-loss→AD IVW MR is null (`p > 0.05`) after excluding pleiotropic `APOE`/vascular instruments.
- **Pipeline:** `enter_mr` (bidirectional + Steiger + Fieller) + `enter_ldsc`.
- **Public Datasets & Links:** `W3-26` FinnGen (https://www.finngen.fi/en/access_results), Pan-UKBB (https://pan.ukbb.broadinstitute.org/downloads), GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

---

## 11. Track 9: Evolutionary Genomics, `HARs`, Archaic Introgression & Zoonomia Constraint (`ECW3_081`–`ECW3_090`)

### `ECW3_081` (`jMolPSY281`) — `Zoonomia` 241-Mammal Base-Level Constraint (`PhyloP`) Partitioned Heritability Across 10 Psychiatric & Neurological Traits
- **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-009`, `Zoonomia`.
- **Target Genes / Pathways:** Top 5% `Zoonomia` evolutionarily constrained bases (`PhyloP >= 2.27`) vs. primate-specific constrained bases (`PhyloP_primates`).
- **Objective & Falsification Boundary:** Run conditional `enter_ldsc` on `PGC3` SCZ, BIP, MDD, ASD, ADHD, OCD, PTSD and AD, PD, ALS to quantify whether neuropsychiatric heritability is disproportionately enriched in mammalian-conserved non-coding enhancers vs. primate-specific regulatory elements. Falsified if `Zoonomia` conserved non-coding bases fail to show `>5x` heritability enrichment in SCZ/BIP (`p > 0.05`).
- **Pipeline:** `enter_ldsc` (conditional S-LDSC) + `enter_fmap`.
- **Public Datasets & Links:** `W3-21` (https://cglgenomics.ucsc.edu/data/cactus/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_082` (`jMolPSY282`) — Human Accelerated Regions (`HARs`) Enhancer Activity & `PGC3` SCZ/ASD/Cognition Heritability Firewall
- **EC-2026 Anchor:** `BRIDGE-009`, `SFARI`, `Keough/Pollard HARs`.
- **Target Genes / Pathways:** All `3,129` curated `HARs` (`W3-22`) linked to target genes via `Nasser/Broad ABC` brain enhancer maps (`W3-07`).
- **Objective & Falsification Boundary:** Test via conditional `enter_ldsc` (conditioning on `Zoonomia` background conservation + fetal-brain `H3K27ac`) whether `HARs` carry specific excess heritability for SCZ, ASD, or intelligence beyond general mammalian conservation. Falsified if `HAR` S-LDSC enrichment vanishes (`p > 0.05`) after conditioning on `Zoonomia PhyloP` + `ENCODE` brain enhancers.
- **Pipeline:** `enter_ldsc` (conditional S-LDSC) + `enter_magma.acat_array`.
- **Public Datasets & Links:** `W3-22` (https://github.com/keoughkath/HARs), `W3-07` (https://www.engreitzlab.org/resources), `W3-21` (https://cglgenomics.ucsc.edu/data/cactus/), `W3-26` PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_083` (`jMolPSY283`) — Neandertal Introgressed Alleles (`OAS1`, `HYAL2`, `BNC2`, `TLR1/6/10`) Across Innate Immunity, Chronotype & Mood
- **EC-2026 Anchor:** `EC-003` (`OAS1`), `BRIDGE-003`, `BRIDGE-007`.
- **Target Genes / Pathways:** Published Neandertal-introgressed tag SNPs across `OAS1–3`, `TLR1/6/10`, `BNC2`, `HYAL2`, `SLC16A11`, `STAT2`, `TNFAIP3`.
- **Objective & Falsification Boundary:** Audit Neandertal-introgressed allele enrichment across `SDKP` chronotype, `PGC3` MDD/SCZ, `FinnGen` viral/autoimmune traits, and `GTEx` eQTLs to test whether introgression selectively enriched **innate-immune and circadian/skin** traits while being depleted in **cortical neurodevelopmental** loci. Falsified if Neandertal introgression shows positive enrichment (`p < 0.05`) in SCZ or ASD.
- **Pipeline:** `enter_ldsc` + `enter_coloc` + `enter_core`.
- **Public Datasets & Links:** `W3-22` (https://github.com/keoughkath/HARs), `W3-01` (https://sleep.hugeamp.org/downloads.html), `W3-26` FinnGen (https://www.finngen.fi/en/access_results), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_084` (`jMolPSY284`) — Human-Specific Gene Duplications (`NOTCH2NL`, `SRGAP2C`, `ARHGAP11B`, `TBC1D3`, `BOLA2`) & `1q21.1`/`16p11.2` CNV Fragility
- **EC-2026 Anchor:** `ECW3_061`, `SFARI`, `BrainSpan`.
- **Target Genes / Pathways:** `NOTCH2NL` (`1q21.1`), `SRGAP2B/C`, `ARHGAP11B` (`15q13.3`), `BOLA2` (`16p11.2`), `CHRFAM7A` (`15q13.3`), `GOLGA8`.
- **Objective & Falsification Boundary:** Map `BrainSpan` prenatal cortical expression of human-specific segmental duplications (`HSDs`) against `ClinVar` recurrent CNV breakpoints (`1q21.1`, `15q13.3`, `16p11.2`) to quantify the evolutionary trade-off between cortical expansion and NAHR-mediated psychiatric CNV fragility. Falsified if HSD-flanked regions show no excess `ClinVar` pathogenic CNV density vs. non-HSD genomic blocks (`p > 0.05`).
- **Pipeline:** `enter_core` + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-17` (https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/), `W3-26` BrainSpan (https://www.brainspan.org/static/download.html), GENCODE (https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/).

### `ECW3_085` (`jMolPSY285`) — Balancing Selection (`HLA`, `C4A`, `APOL1`, `ERAP2`, `FUT2`) vs. Purifying Selection (`LOEUF`) Across Psychiatry & Autoimmunity
- **EC-2026 Anchor:** `BRIDGE-003`, `TENS-0008` (`C4A`), `gnomAD v4.1`.
- **Target Genes / Pathways:** Canonical balancing-selection loci (`HLA-DRB1`, `C4A`, `ERAP2`, `FUT2`, `ABO`, `APOL1`, `KIR`) vs. ultra-constrained synaptic genes (`LOEUF < 0.2`).
- **Objective & Falsification Boundary:** Contrast allele-frequency spectrum (`gnomAD v4.1` EUR/AFR/EAS `F_ST` & Tajima's D proxies) of autoimmune GWAS hits vs. psychiatric GWAS hits to show that autoimmune loci concentrate in balancing-selection regimes while psychiatric loci undergo strong negative selection (`S < 0`). Falsified if psychiatric and autoimmune GWAS loci show indistinguishable `LOEUF` and `F_ST` distributions (`p > 0.05`).
- **Pipeline:** `enter_core` + `enter_ldsc`.
- **Public Datasets & Links:** `W3-26` gnomAD v4.1 (https://gnomad.broadinstitute.org/downloads), 1000 Genomes (https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_086` (`jMolPSY286`) — `FOXP2`, `CNTNAP2`, `ROBO1` & `KIAA0319` Speech/Language-Evolution Network Audit in Dyslexia, ASD & SCZ
- **EC-2026 Anchor:** `SFARI`, `BRIDGE-004`, `Zoonomia`.
- **Target Genes / Pathways:** `FOXP2`, `FOXP1`, `CNTNAP2`, `ROBO1`, `ROBO2`, `DCDC2`, `KIAA0319`, `ATP2C2`, `CMIP`, `SRPX2`.
- **Objective & Falsification Boundary:** Re-evaluate classic candidate language-evolution genes (`FOXP2`/`CNTNAP2`/`DCDC2`/`KIAA0319`) against modern open `PGC3` ASD/SCZ/ADHD and `Doust 2022` dyslexia GWAS + `gnomAD v4.1` constraint to separate true modern GWAS/LoF anchors (`FOXP1`/`FOXP2`) from historically non-replicated candidate genes (`DCDC2`/`KIAA0319`). Falsified if `DCDC2`/`KIAA0319` reach `MAGMA FDR < 0.05` in modern dyslexia/ASD GWAS.
- **Pipeline:** `enter_magma.acat_array` + `enter_coloc`.
- **Public Datasets & Links:** `W3-26` GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), PGC3 (https://pgc.unc.edu/for-researchers/download-results/), gnomAD (https://gnomad.broadinstitute.org/downloads).

### `ECW3_087` (`jMolPSY287`) — Cross-Species Lifespan–Brain-Size Scaling (`AnAge`) × Human Cortical Ageing Gene Constraint (`GSE11882`)
- **EC-2026 Anchor:** `110C` (`AnAge`), `086` ageing suite, `Zoonomia`.
- **Target Genes / Pathways:** `AnAge` mammalian encephalization & maximum-lifespan table × `GSE11882` human cortical ageing DEGs × `Zoonomia PhyloP`.
- **Objective & Falsification Boundary:** Test whether genes that decline monotonically across human cortical ageing (`GSE11882`) exhibit significantly higher `Zoonomia` 241-mammal conservation (`PhyloP`) and `gnomAD` LOEUF constraint than age-upregulated glial/immune genes. Falsified if age-downregulated neuronal genes do not exceed age-upregulated glial genes in `PhyloP` constraint (`p > 0.05`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_core`.
- **Public Datasets & Links:** `W3-21` (https://cglgenomics.ucsc.edu/data/cactus/), `W3-26` AnAge (https://genomics.senescence.info/download.html), GEO `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/).

### `ECW3_088` (`jMolPSY288`) — Antagonistic Pleiotropy Audit: Early-Life Fertility (`AFB`/`NEB`) vs. Late-Life Alzheimer's, CAD & Longevity (`enter_ldsc` & `enter_mr`)
- **EC-2026 Anchor:** `083D`, `086` ageing suite, `BRIDGE-009`.
- **Target Genes / Pathways:** Open `SSGAC`/`Mills 2021` Age-at-First-Birth (`AFB`) & Number-Ever-Born (`NEB`) GWAS vs. parental longevity, CAD, T2D, AD, and MDD.
- **Objective & Falsification Boundary:** Test Williams' antagonistic-pleiotropy hypothesis directly using `enter_ldsc` and `enter_mr` between reproductive-timing GWAS and late-life healthspan/longevity/AD/MDD, conditioning on educational attainment (`EA4`) via MVMR. Falsified if `AFB`→longevity/AD MR loses significance (`p > 0.05`) after conditioning on `EA4`.
- **Pipeline:** `enter_ldsc` + `enter_mr` (MVMR with `EA4`).
- **Public Datasets & Links:** `W3-26` GWAS Catalog (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), OpenGWAS (https://gwas.mrcieu.ac.uk/).

### `ECW3_089` (`jMolPSY289`) — `APOE` ε2/ε3/ε4 Evolutionary & Trans-Ancestry (`EUR`/`EAS`/`AFR`) Attenuation Architecture
- **EC-2026 Anchor:** `BRIDGE-009`, `CONN06B`, `097D`.
- **Target Genes / Pathways:** `APOE`, `TOMM40`, `APOC1`, `NECTIN2`, `BCL3`, `RELB` (`19q13.32` LD block).
- **Objective & Falsification Boundary:** Quantify local ancestry-specific LD and cis-eQTL architecture around `APOE` across `1000 Genomes` (`EUR`/`EAS`/`AFR`), `Biobank Japan`, `Pan-UKBB`, and `FinnGen` to test whether regulatory modifiers (`APOC1`/`NECTIN2` eQTLs) explain the attenuated `APOE ε4` odds ratio in African ancestry. Falsified if `19q13.32` eQTL LD structure is invariant across EUR, EAS, and AFR (`r^2` difference `< 0.1`).
- **Pipeline:** `enter_fmap` + `enter_coloc` + `enter_prs.bounded_loss_tv_bound`.
- **Public Datasets & Links:** `W3-26` 1000 Genomes (https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/), BBJ (https://pheweb.jp/downloads), Pan-UKBB (https://pan.ukbb.broadinstitute.org/downloads).

### `ECW3_090` (`jMolPSY290`) — Ultra-Conserved Elements (`UCEs`: `Bejerano 481`) Non-Coding Enhancer Vulnerability in Neurodevelopment & Glioma
- **EC-2026 Anchor:** `rOnc`, `SFARI`, `Zoonomia`.
- **Target Genes / Pathways:** All 481 `Bejerano` ultra-conserved elements (`>=200 bp` 100% identical across human/mouse/rat) linked to developmental transcription factors (`ARX`, `SOX2`, `PAX6`, `BCL11A`, `MEF2C`, `SATB2`).
- **Objective & Falsification Boundary:** Intersect `UCEs` with `ClinVar`, `gnomAD v4.1` singleton density, and `PGC3` ASD/SCZ GWAS to quantify whether `UCE`-linked neurodevelopmental genes carry dual rare-variant ASD and somatic-glioma vulnerability. Falsified if `UCE`-linked genes show no elevated `SFARI` + `TCGA` glioma enrichment vs. expression-matched TFs (`p > 0.05`).
- **Pipeline:** `enter_magma.acat_array` + `enter_core`.
- **Public Datasets & Links:** `W3-21` (https://cglgenomics.ucsc.edu/data/cactus/), `W3-17` (https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/), `W3-26` SFARI (https://gene.sfari.org/database/human-gene/), TCGA (https://gdc.cancer.gov/about-data/publications/pancanatlas).

---

## 12. Track 10: Next-Gen Modalities (PROTACs, `ADAR` RNA Editing, `PharmGKB`/CPIC) & 300-Study Capstone (`ECW3_091`–`ECW3_100`)

### `ECW3_091` (`jMolPSY291`) — CNS E3 Ubiquitin Ligase (`CRBN`/`VHL`/`DCAF15`/`KEAP1`/`RNF114`/`TRIM9`) Brain-Cell Expression Atlas for CNS PROTAC Design
- **EC-2026 Anchor:** `EMOL01`–`EMOL11`, `BRIDGE-010`, `PROTAC-DB`.
- **Target Genes / Pathways:** `CRBN`, `VHL`, `MDM2`, `BIRC2` (`cIAP1`), `DCAF15`, `DCAF16`, `KEAP1`, `RNF4`, `RNF114`, `TRIM9` (brain-specific E3!), `RNF182` (brain-specific E3!).
- **Objective & Falsification Boundary:** Rank 30 human E3 ligases by `GTEx` brain-to-periphery expression ratio, `SEA-AD` neuronal vs. glial specificity, `DepMap` safety/essentiality, and `PROTAC-DB` ligandability to identify brain-selective E3 ligases (`TRIM9`, `RNF182`) that avoid systemic `CRBN`/`VHL` hematologic toxicity. Falsified if `TRIM9`/`RNF182` fail to exceed `CRBN`/`VHL` in brain-to-whole-blood expression specificity (`>10x`).
- **Pipeline:** `enter_mol` (`ALGORITHM_CONTRACTS`, `SIE 2.1`) + `enter_cell.donor_clustered_ols`.
- **Public Datasets & Links:** `W3-25` (http://cadd.zju.edu.cn/protacdb/downloads), `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), HPA (https://www.proteinatlas.org/about/download), DepMap (https://depmap.org/portal/data_page/).

### `ECW3_092` (`jMolPSY292`) — `ADAR1`/`ADAR2` (`ADARB1`) A-to-I RNA Editing (`REDIportal v2`) at `GRIA2 Q/R`, `HTR2C` & `GABRA3` in Psychiatry & ALS
- **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-004`, `110H`, `REDIportal v2`.
- **Target Genes / Pathways:** `ADAR` (`ADAR1`), `ADARB1` (`ADAR2`), `ADARB2` (`ADAR3`), `GRIA2` (`Q607R`), `HTR2C` (5-site editing), `GABRA3` (`I342M`), `GRIK2`, `KCNA1`, `CYFIP2`.
- **Objective & Falsification Boundary:** Cross-map `REDIportal v2` GTEx brain editing-QTLs (`edQTLs`) with `PGC3` SCZ/MDD/BIP and ALS GWAS via `enter_coloc` to identify loci where A-to-I RNA editing (rather than total mRNA abundance) mediates psychiatric/neurodegenerative risk. Falsified if zero `REDIportal` brain `edQTLs` achieve `PP.H4 >= 0.70` with SCZ, MDD, or ALS.
- **Pipeline:** `enter_coloc` + `enter_twas` + `enter_core`.
- **Public Datasets & Links:** `W3-23` (http://srv00.recas.ba.infn.it/atlas/download.html), `W3-26` GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), PGC3 (https://pgc.unc.edu/for-researchers/download-results/).

### `ECW3_093` (`jMolPSY293`) — `PharmGKB` / `CPIC` Psychiatric Pharmacogenomics (`CYP2D6`/`CYP2C19`/`HLA-B*15:02`/`HLA-A*31:01`) Multi-Ancestry Actionability Audit
- **EC-2026 Anchor:** `BRIDGE-010`, `CONN06B` multi-ancestry, `PharmGKB`/`CPIC`.
- **Target Genes / Pathways:** `CYP2D6`, `CYP2C19`, `CYP2B6`, `CYP3A4`, `CYP3A5`, `HLA-A`, `HLA-B`, `SLC6A4`, `HTR2A`, `POLG` (valproate hepatotoxicity).
- **Objective & Falsification Boundary:** Quantify multi-ancestry (`EUR`/`EAS`/`AFR`/`AMR`/`SAS` via `1000 Genomes` + `gnomAD v4.1`) carrier frequencies of `CPIC` Level-1A actionable psychiatric pharmacogenes (SSRIs, TCAs, carbamazepine, atomoxetine, haloperidol/risperidone) paired with `OpenFDA FAERS` True-PS Stevens–Johnson Syndrome & hepatotoxicity audits. Falsified if `HLA-B*15:02` / `CYP2C19` poor-metabolizer frequencies do not vary by `>3x` across continental ancestries.
- **Pipeline:** `enter_core` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-24` (https://www.pharmgkb.org/downloads), `W3-26` gnomAD v4.1 (https://gnomad.broadinstitute.org/downloads), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_094` (`jMolPSY294`) — Antisense Oligonucleotide (`ASO`) & siRNA Targetability Scorecard for Haploinsufficient vs. Toxic-Gain Neuropsychiatric Genes
- **EC-2026 Anchor:** `EMOL11`, `110H`, `ECNEXT030` (NMD poison exons).
- **Target Genes / Pathways:** Gain-of-function knockdown targets (`MAPT`, `SNCA`, `SOD1`, `C9orf72`, `ATXN2`, `HTT`, `LRRK2`) vs. TANGO poison-exon upregulation targets (`SCN1A`, `SYNGAP1`, `SHANK3`, `GRN`, `STMN2`).
- **Objective & Falsification Boundary:** Score 25 CNS ASO/siRNA targets across `GENCODE v46` isoform complexity, `gnomAD v4.1` constraint, `Open Targets` genetic causality, and `ClinicalTrials.gov v2` intrathecal ASO trial outcomes (`tofersen`, `tominersen`, `BIIB080`, `zorevunersen`) under `enter-mol v0.9.0` modality contracts. Falsified if `enter-mol` modality scoring fails to separate advancing (`tofersen`/`BIIB080`) from failed (`tominersen`) programs (`p > 0.05`).
- **Pipeline:** `enter_mol` (`ALGORITHM_CONTRACTS`, `SIE 2.1`) + `enter_core`.
- **Public Datasets & Links:** `W3-26` ClinicalTrials.gov v2 (https://clinicaltrials.gov/api/v2/studies), Open Targets (https://api.platform.opentargets.org/api/v4/graphql), GENCODE (https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/).

### `ECW3_095` (`jMolPSY295`) — BBB Receptor-Mediated Transcytosis (`TFRC`/`INSR`/`LRP1`/`SLC3A2`/`BSG`/`CA4`) Expression & Safety Atlas for Brain-Shuttle Biologics
- **EC-2026 Anchor:** `EMOL11`, `BRIDGE-008`, `ECNEXT038`.
- **Target Genes / Pathways:** `TFRC` (transferrin receptor 1, `trontinemab`), `INSR`, `LRP1`, `SLC3A2` (`CD98hc`), `BSG` (`CD147`), `CA4` (`LY6A`-analog), `SLC2A1`.
- **Objective & Falsification Boundary:** Compare `GTEx` brain-endothelial vs. reticulocyte/bone-marrow/liver expression (`HPA` + `Bryois` endothelial cells) and `DepMap` essentiality across 7 BBB-shuttle receptors to quantify anemia/metabolic on-target toxicity trade-offs (`TFRC` vs. `SLC3A2` vs. `CA4`). Falsified if `TFRC` does not exhibit higher hematopoietic/erythroid expression than `CA4` (`>5x`).
- **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-26` HPA (https://www.proteinatlas.org/about/download), GTEx (https://gtexportal.org/home/downloads/adult-gtex/overview), Bryois (https://zenodo.org/records/5543735), DepMap (https://depmap.org/portal/data_page/).

### `ECW3_096` (`jMolPSY296`) — `hERG` (`KCNH2`) & `SCN5A` Cardiac QT-Prolongation Safety-Margin Audit Across 40 Psychotropic Drugs (`ChEMBL` × `FAERS`)
- **EC-2026 Anchor:** `BRIDGE-010`, `EC-001` (cardiac QT/QRS), `rDrugN`.
- **Target Genes / Pathways:** `KCNH2` (`hERG`), `SCN5A`, `KCNQ1`, `CACNA1C` across 40 antipsychotics, antidepressants, and mood stabilizers (`ziprasidone`, `haloperidol`, `citalopram`, `escitalopram`, `quetiapine`, `clozapine`, `aripiprazole`, `lithium`, `amitriptyline`, `methadone`).
- **Objective & Falsification Boundary:** Regress `ChEMBL` `hERG` `pIC50` safety margins against live `OpenFDA FAERS` True-PS `ELECTROCARDIOGRAM QT PROLONGED` and `TORSADE DE POINTES` disproportionality under `enter-mol v0.9.0` `SIE 2.1`. Falsified if `ChEMBL` `hERG` affinity fails to correlate (`Spearman p > 0.05`) with FAERS True-PS QT-prolongation signals.
- **Pipeline:** `enter_mol` (`SIE 2.1`, `ALGORITHM_CONTRACTS`) + `enter_core`.
- **Public Datasets & Links:** `W3-26` ChEMBL (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_097` (`jMolPSY297`) — Drug-Induced Liver Injury (`DILI`) & Mitochondrial-Toxicity Firewall Across CNS & Longevity Pharmacopoeias
- **EC-2026 Anchor:** `BRIDGE-002`, `BRIDGE-010`, `rHerbs_R2`.
- **Target Genes / Pathways:** `ABCB11` (`BSEP`), `ABCC2`, `UGT1A1`, `CYP2E1`, `POLG`, `SOD2`, `NFE2L2` across 30 CNS/longevity drugs (`valproate`, `duloxetine`, `chlorpromazine`, `agomelatine`, `riluzole`, `nefazodone`, `kava`, `green tea extract`).
- **Objective & Falsification Boundary:** Combine `ChEMBL` `BSEP` inhibition + `OpenFDA FAERS` True-PS `DRUG-INDUCED LIVER INJURY` / `HEPATOTOXICITY` + `MitoCarta 3.0` hepatic toxicity genes to distinguish idiosyncratic HLA-mediated DILI from direct mitochondrial `POLG`/`BSEP` toxicity. Falsified if `BSEP`-inhibiting + `POLG`-risk drugs (`valproate`/`nefazodone`) fail to exceed non-DILI controls in FAERS True-PS (`p > 0.05`).
- **Pipeline:** `enter_mol` `SIE 2.1` + `enter_core`.
- **Public Datasets & Links:** `W3-26` ChEMBL (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), OpenFDA FAERS (https://api.fda.gov/drug/event.json), MitoCarta 3.0 (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls).

### `ECW3_098` (`jMolPSY298`) — Multi-Target Combination-Therapy Synergy & Backfire Screen (`cgr_enter` Pareto Frontier on `SigCom LINCS` + `DDInter`)
- **EC-2026 Anchor:** `102D` (`CGR`), `083D` (three-arm longevity), `108GvJ-entergeno`.
- **Target Genes / Pathways:** Pairwise combinations of 15 FDA-approved BBB-penetrant agents (`lithium`, `memantine`, `lamotrigine`, `riluzole`, `metformin`, `semaglutide`, `sirolimus`, `dimethyl fumarate`, `pioglitazone`, `verapamil`, `bumetanide`, `xanomeline`, `ketamine`, `NAC`, `citicoline`).
- **Objective & Falsification Boundary:** Evaluate all $\binom{15}{2} = 105$ drug pairs by combining `cgr_enter.score_dual_backfire_reversal` on `SigCom LINCS` brain disease signatures with `DDInter` major-DDI exclusion and `OpenFDA FAERS` co-reporting safety to emit a Pareto-optimal combination frontier. Falsified if zero non-DDI pairs outperform single-agent baselines on dual-backfire reversal (`FDR < 0.05`).
- **Pipeline:** `cgr_enter` (`score_dual_backfire_reversal`, `efficacy_gated_pareto_frontier`) + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** `W3-26` SigCom LINCS (https://maayanlab.cloud/sigcom-lincs/), DDInter (https://ddinter.scbdd.com/download/), OpenFDA FAERS (https://api.fda.gov/drug/event.json).

### `ECW3_099` (`jMolPSY299`) — `ENTER-KIS 2.0` 3-Wave Leave-One-Wave-Out (`LOWO-CV`) & 30-Track `LOTO-CV` Meta-Calibration Across 300 Studies
- **EC-2026 Anchor:** `ECNEXT090` (`jMolPSY190` `AUROC 0.9175` / `Brier 0.05628`), `rOnc_W5` (`LOWO-CV`), `rBH_ALL_R3`.
- **Target Genes / Pathways:** Complete 3-Wave epistemic graph (`jMolPSY001`–`jMolPSY299`, `n = 297` empirical studies across 30 tracks).
- **Objective & Falsification Boundary:** Benchmark strict out-of-wave (`LOWO-CV`) and out-of-track (`LOTO-CV`) prediction of `Tier A+` vs. `Tier D` falsification across all 3 waves to verify zero overfitting or calibration drift as study domains expand from psychiatry into chronobiology, microbiome, proteomics, and evolution. Falsified if 3-Wave `LOWO-CV` `AUROC < 0.80` or `Brier > 0.12`.
- **Pipeline:** `enter_core` + `enter_prs.bounded_loss_tv_bound` + `enter_mol` `SIE 2.1`.
- **Public Datasets & Links:** Wave 1–3 sealed ledgers + [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures/tree/main/connections).

### `ECW3_100` (`jMolPSY300`) — Wave-3 Capstone: Unified 300-Study Cross-Organ `EC-2026` Molecular Resilience, Multi-Omic & Therapeutic Meta-Atlas
- **EC-2026 Anchor:** Capstone unifying Wave 1 (`jMolPSY001`–`100`) + Wave 2 (`jMolPSY101`–`200`) + Wave 3 (`jMolPSY201`–`300`) + `cheungngo/enter-conjectures v137.0.0` (`3,562` studies).
- **Target Genes / Pathways:** All 300 studies, 30 tracks, 20 `BRIDGE` hubs, 53 `HYP-EC` hypotheses, 29 Atlas v9 targets, and top-ranked small-molecule / PROTAC / ASO / repurposed therapeutic candidates.
- **Objective & Falsification Boundary:** Synthesize all 300 studies into a single SHA-256-sealed RFC 8259 ledger (`ENTER-SHA256-MANIFEST/2.0`), verifying `BAR_INCREMENT = 0`, `0` synthetic observations, `0` zero-imputations, cumulative falsification rate transparency, and dual-mode `pytest` (`pytest` & `python3 -O -m pytest`). Falsified if any invariant or dual-mode test fails.
- **Pipeline:** All `11/11` `enter-genomics` packages + `enter-mol v0.9.0` (`ALGORITHM_CONTRACTS`, `SIE 2.1`).
- **Public Datasets & Links:** All Wave 1–3 open-access registries (`DS-01`–`DS-40` + `W3-01`–`W3-26`) + [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures), [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics), [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol).

---

## 13. Wave-3 Execution & Governance Readiness Checklist (`ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6`)

1. **Zero Overlap with Waves 1–2:** All 100 Wave-3 plans (`ECW3_001`–`ECW3_100` / `jMolPSY201`–`jMolPSY300`) target orthogonal multi-omic axes (chronobiology, microbiome/phytochemicals, 3D chromatin/ABC/miRNA, plasma pQTLs/PTMs, autophagy/lysosome, insulin/ketogenesis/BCAAs, CNVs/STRs/dosage, neurovascular/glymphatic/vagal, evolutionary/HARs/Zoonomia, and PROTACs/ADAR/PharmGKB).
2. **100% Open-Access Public Data:** All 25 newly indexed Wave-3 registries (`W3-01`–`W3-25`) plus the 40 core registries (`W3-26`) require zero controlled-access applications.
3. **Strict Anti-Fabrication & Missingness Invariants:** `BAR_INCREMENT = 0`, `0` synthetic biological observations, `bot_MISS != 0.0` (never zero-imputing missing API/dataset responses), RFC 8259 JSON, `ENTER-SHA256-MANIFEST/2.0`, and dual-mode `pytest` (`python3 -m pytest` and `python3 -O -m pytest`).
4. **Target Archive Path:** Ready for automated execution and archiving to Google Drive under `EC2026_Results/jMolPSY_R3`.
