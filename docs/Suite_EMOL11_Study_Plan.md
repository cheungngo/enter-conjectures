# Programme EC-2026 — Series EMOL11 Molecular & Drug Discovery Study Plan

**Suite Identifier:** `EMOL11` (`EMOL11v0`–`EMOL11vZ`, 27 Studies across Tracks `0` and `A`–`G`)  
**Programme Position:** Phase III Second Suite (advancing the cumulative Programme EC-2026 Molecular & Drug Discovery ledger from **268** completed studies across `EMOL01`–`EMOL10` to **295** studies)  
**Primary Analytical Engines:** [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) **v0.9.0 (`ENTER-MOL-Λ6`)** + [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (11/11 packages)  
**Conceptual & Empirical Inspiration:** [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (**v128.0.0**, 342 conjectures, 29 Molecular Resilience Atlas v9 targets)  
**Data Policy:** `PUBLIC_DATA_ONLY = true` · `CONTROLLED_ACCESS_DATA = false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = false` · `MISSING_AS_ZERO = false` · `BAR_INCREMENT = 0` · `automatic_resolution = false` · `clinical_use = "BLOCKED"`  
**Plan Date:** 2026-12-28

---

## 1. Executive Mission & Strict Non-Overlap Architecture

Across `EMOL01`–`EMOL10` (**268 completed studies**), Programme EC-2026 has audited core cheminformatics (`EMOL01`–`EMOL06`), genetic-to-pharmacological bridges (`EMOL07`), censored bioactivity, GPCR bias, PRISM/DrugComb synergy, and macrocycles (`EMOL08`), the `EMOL04`–`EMOL09` capstone covering AlphaFold DB, FDA Orange Book, OpenADMET, SPICE 2.0.1, OpenFF, GDSC, DILIrank 2.0, ClinicalTrials.gov v2, ADCs, and oligonucleotides (`EMOL09`), and Phase III's opening structural/single-cell/pharmacogenomics suite covering PLINDER `2026-09`, PoseBusters, PROTAC $DC_{50}$, Tahoe-100M, JUMP-CP, COVID Moonshot, ORD, gnomAD v4.1.1, ClinGen, ClinPGx/CPIC, CIViC, and SIDER 4.1 (`EMOL10`).

**Series EMOL11** extends Phase III into **seven completely distinct, 100% open-access public data domains** never previously used as primary substrates in `EMOL01`–`EMOL10`:

1. **Deep Mutational Scanning (DMS) & Mutant Binding Energetics (Track A):** Audits variant-level protein fitness, target stability, and $\Delta\Delta G$ mutation effects using **ProteinGym v1.3**, **MaveDB API v1 / CC0 Archive**, and **SKEMPI 2.0** (`7,085` mutant PPI/antibody–antigen energetics).
2. **Quantitative Ion-Channel/Receptor Pharmacology, Cardiac Proarrhythmia & BBB Transport (Track B):** Combines **IUPHAR/BPS Guide to PHARMACOLOGY (GtoPdb)**, **FDA CiPA** 7-channel cardiac safety ($q_{\text{net}}$ TdP thresholds), and **B3DB v1.1.1** (`7,982` BBB+/BBB- and `1,058` numerical $\log BB$ compounds).
3. **Aging, Lifespan Pharmacology & Cellular Senescence (Track C):** Directly operationalizes `enter-conjectures`'s longevity and senescence biology (`SenMayo_125`, `L1HS_TE`, and the 27 Atlas v9 targets) using **HAGR DrugAge**, **GenAge (Human & Model)**, **CellAge**, and **LongevityMap**, explicitly preserving `ND`/`NS` non-significant lifespan records.
4. **Taxonomically Grounded Natural Products & Dereplication (Track D):** Exercises `enter-mol`'s `audit_natural_product_record` and PAINS-vs-counterscreen separation rules across **LOTUS** (structure–organism–reference triplets) and **COCONUT** (open natural-product chemical space).
5. **Rare-Disease Ontologies, Refreshed 2026 Precision-Medicine Knowledge Graphs & Repurposing (Track E):** Quantifies 5-year temporal knowledge-graph drift by comparing **PrimeKG-Plus (July 2026, 7.68M edges)** against original **PrimeKG (June 2021)** alongside **Orphadata (July 2026)** and the **Broad Drug Repurposing Hub**.
6. **3D RNA–Small Molecule Druggability & Non-Protein Pocket Physics (Track F):** Audits RNA-targeting small molecules using **HARIBOSS** (curated RNA–small molecule PDB pockets separating true RNA binders from ribosomal/crystallographic artefacts) under `enter-mol`'s `rna` modality contract.
7. **295-Study Multi-Decade Meta-Calibration, Temporal KG Drift & `TRACE 2.0` Closure (Track G):** Unifies `EMOL01`–`EMOL11` (`295` studies), stress-tests `enter-mol` v0.9.0 `EMRL/2.0` and `SIE 2.1`, and seals the `EMOL11` cryptographic ledger.

---

## 2. Governance, `enter-mol` v0.9.0 Contracts & `enter-conjectures` Inspirations

### 2.1 Standing Execution Invariants

- **Strict Public-Data & Zero-Synthetic Lock:** `PUBLIC_DATA_ONLY = true`, `CONTROLLED_ACCESS_DATA = false`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = false`, `MISSING_AS_ZERO = false`, `BAR_INCREMENT = 0`, `automatic_resolution = false`, `clinical_use = "BLOCKED"`.
- **Cryptographic Provenance & Dual-Mode Testing:** Every ingested file is sealed into `ENTER-SHA256-MANIFEST/2.0` with a deterministic Merkle root; all production runners contain `0` bare `assert` statements (AST-verified), emit strict RFC 8259 JSON (preserving booleans, zero `NaN`/`Infinity`), and pass dual-mode `pytest` (`python3 -m pytest` AND `python3 -O -m pytest`).
- **Explicit `open_obstructions` Reporting:** Any upstream HTTP failure, rate limit, or maintenance window (e.g., Harvard Dataverse maintenance for original PrimeKG, where Zenodo `PrimeKG-Plus` includes `dataset/baseline/no_dup_kg.csv`) is logged transparently in `TRACE 2.0` `open_obstructions` without fabricating records.

### 2.2 `enter-mol` v0.9.0 (`ENTER-MOL-Λ6`) & `enter-genomics` (11/11) Integration

| Analytical Dimension | `enter-mol` v0.9.0 Registry Targets | `enter-genomics` Packages Applied | EMOL11 Tracks |
| :--- | :--- | :--- | :--- |
| **Variant Fitness & $\Delta\Delta G$ Physics** | `PROBLEM-002`, `PROBLEM-007`, `PROBLEM-008`, `CONTRACT-EMOC`, `RULE-SEP-001`–`025` | `enter_core`, `enter_fmap`, `cgr_enter` | Track A |
| **Safety Pharmacology, Ion Channels & CNS** | `PROBLEM-001`, `PROBLEM-015`, `CE-ALERT-NONTOXIC`, `CONTRACT-EMCD`, `RULE-SEP-026`–`045` | `enter_magma`, `enter_prs`, `enter_twas` | Track B |
| **Longevity, Senescence & Cross-Species Transport** | `PROBLEM-011`, `PROBLEM-014`, `CE-BULK-VS-SINGLECELL`, `CONTRACT-EMRL` (`EMRL/2.0`) | `enter_cell`, `enter_spatial`, `enter_mr`, `enter_coloc` | Track C |
| **Natural Product Provenance & Counterscreens** | `audit_natural_product_record(...)`, `PROBLEM-013`, `CE-SINGLETON-OVERFIT`, `RULE-SEP-046`–`065` | `enter_core`, `cgr_enter` | Track D |
| **Rare-Disease KGs & Repurposing Lineage** | `evaluate_genetic_pharmacological_bridge(...)`, `PROBLEM-005`, `PROBLEM-012`, `CE-SHARED-LINEAGE-25` | `enter_ldsc`, `enter_magma`, `enter_coloc`, `enter_mr` | Track E |
| **RNA–Small Molecule Modality Evidence** | `validate_modality_profile("rna", ...)`, `PROBLEM-009`, `PROBLEM-016`, `RULE-SEP-066`–`085` | `enter_core`, `enter_twas` | Track F |
| **295-Study Meta-Closure & Scale Audits** | `CONTRACT-TRACE`, `CONTRACT-SIE-STREAMING`, `CONTRACT-SIE-EXACT-MEDIAN`, `CE-PARETO-CONST-AXIS`, `RULE-SEP-086`–`100` | All 11/11 packages reconciled | Track G |

### 2.3 Direct Inspirations from `cheungngo/enter-conjectures` (v128.0.0)

1. **Direct Senescence & Lifespan Validation (`SenMayo_125`, `L1HS_TE`, Atlas v9):** Track C tests which of the `27` Atlas v9 coding targets and `SenMayo_125` senescence regulators appear in HAGR `GenAge`, `CellAge`, and `DrugAge`, auditing cross-species lifespan translation (*C. elegans* / *D. melanogaster* $\to$ *M. musculus* $\to$ human genetics) and explicitly flagging `ND`/`NS` non-significant lifespan claims.
2. **Variant-Level Directionality & Missense Vulnerability:** Track A combines ProteinGym/MaveDB experimental variant-effect scores and SKEMPI 2.0 $\Delta\Delta G$ with `enter-conjectures` target-directionality requirements (distinguishing loss-of-function from gain-of-function or dominant-negative modulation).
3. **Temporal Cutoff & Provenance Anti-Leakage:** Track E directly measures 5-year biomedical knowledge-graph drift (`PrimeKG` June 2021 vs `PrimeKG-Plus` July 2026) so downstream repurposing benchmarks cannot silently leak future clinical associations.
4. **Cardiotoxicity & CNS Permeability as Hard Safety Bounds:** Track B pairs FDA CiPA multi-channel cardiac safety ($q_{\text{net}}$) and B3DB BBB permeability with `enter-conjectures` CNS/neuro-resilience conjectures, separating peripheral-only scaffolds from true CNS-penetrant candidates.

---

## 3. Master Study Matrix — Series EMOL11 (`EMOL11v0`–`EMOL11vZ`, 27 Studies)

### Track 0 — Phase III Continuation, Lineage Lock & Registry Audit (`1` Study)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL11v0`** | **Series EMOL11 Continuation Lock, 268-to-295 Programme Reconciliation & `ENTER-SHA256-MANIFEST/2.0` Initialization** | `EMOL08`–`EMOL10` sealed manifests & `TRACE 2.0` snapshots; `enter-mol` v0.9.0; `enter-conjectures` v128.0.0 | `CONTRACT-TRACE`, `RULE-SEP-001`–`100`, `EMRL/2.0`, `enter_core` | Verifies cryptographic continuity from `EMOL10` (`Merkle 31bef8b4...`, `TRACE 2.0 ff35af73...`), locks all 100 separation rules and 11/11 `enter-genomics` packages, and initializes the `EMOL11` manifest. |

---

### Track A — Deep Mutational Scanning (DMS), Variant Fitness & Mutant Binding Energetics (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL11vA`** | **ProteinGym v1.3 Substitution & Indel Benchmark Bias Audit: UniProt-Grouped vs Arithmetic Aggregation** | ProteinGym v1.3 (`DMS_ProteinGym_substitutions.zip` metadata & reference sheets, `OATML-Markslab/ProteinGym`) | `PROBLEM-004`, `PROBLEM-006`, `CONTRACT-EMOC`, `enter_core` | Quantifies family/assay over-representation bias across ProteinGym's 217+ DMS assays and compares arithmetic vs UniProt- and function-grouped model rankings. |
| **`EMOL11vB`** | **MaveDB Multiplex Assays of Variant Effect (MAVE) Cross-Assay Calibration on Druggable & Atlas v9 Targets** | MaveDB API v1 (`api.mavedb.org/api/v1/score-sets/search` & `/scores` CSVs; CC0 Zenodo `11201736`) | `PROBLEM-013`, `PROBLEM-015`, `enter_fmap`, `cgr_enter` | Audits non-prescriptive score scales across MaveDB score sets (e.g., `TP53`, `BRCA1`, `PTEN`, `CYP2C9`, `VKORC1`), separating functional depletion from protein-abundance loss. |
| **`EMOL11vC`** | **SKEMPI 2.0 Experimental Mutant $\Delta\Delta G$ & Kinetic ($k_{\text{on}}/k_{\text{off}}$) Asymmetry Across PPI & Antibody Interfaces** | SKEMPI 2.0 (`skempi_v2.csv`, `7,085` mutations across solved PDB complexes) | `PROBLEM-002`, `PROBLEM-008`, `PROBLEM-009`, `CONTRACT-EMCE` | Audits thermodynamic ($\Delta\Delta G$) vs kinetic ($k_{\text{on}}/k_{\text{off}}$) mutation distributions, single- vs multi-mutant epistasis, and antibody–antigen vs general PPI affinity-maturation asymmetries. |
| **`EMOL11vD`** | **Experimental Variant-Effect Triangulation: MaveDB/SKEMPI 2.0 vs gnomAD v4.1.1 Missense Constraint on Drug Targets** | MaveDB + SKEMPI 2.0 cross-linked with sealed `EMOL10` gnomAD v4.1.1 canonical missense Z-scores | `PROBLEM-014`, `enter_fmap`, `enter_magma`, `M23` | Evaluates concordance between population-level missense depletion (gnomAD v4.1.1) and laboratory DMS/$\Delta\Delta G$ vulnerability across clinical drug targets and resistance hotspots. |

---

### Track B — Ion Channels, Quantitative Receptor Pharmacology, Cardiac Safety (CiPA) & BBB Transport (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL11vE`** | **IUPHAR/BPS Guide to PHARMACOLOGY (GtoPdb) Quantitative Target-Family & Endogenous-Peptide Evidence Audit** | GtoPdb open CSVs (`interactions.csv`, `targets_and_families.csv`, `ligands.csv`, `peptides.csv`) | `validate_modality_profile("peptide", ...)`, `M27`, `RULE-SEP-026`–`035` | Maps curated quantitative affinity ($pK_i$, $pIC_{50}$, $pEC_{50}$) across GPCRs, ion channels, NHRs, catalytic receptors, and transporters, contrasting primary vs secondary targets and endogenous peptides. |
| **`EMOL11vF`** | **B3DB v1.1.1 Blood–Brain Barrier Permeability ($\log BB$ Regression vs BBB+/BBB- Classification) & Uncertainty Audit** | B3DB v1.1.1 (`B3DB_classification.tsv`, `7,982` compounds; `B3DB_regression.tsv`, `1,058` compounds; CC0-1.0) | `PROBLEM-001`, `PROBLEM-013`, `CONTRACT-EMOC`, `enter_core` | Audits label-uncertainty groups (`A`–`D`), class imbalance, and physicochemical cliffs (TPSA, MW, HBD, LogP) between numerical $\log BB$ measurements and binary BBB+/BBB- thresholds. |
| **`EMOL11vG`** | **FDA CiPA 7-Channel Cardiac Ion-Channel Pharmacology & $q_{\text{net}}$ Proarrhythmia (TdP) Risk Boundary Audit** | FDA CiPA open validation repository (`github.com/FDA/CiPA`, `Model-Validation-2018` dose-response & TdP risk classes) | `PROBLEM-015`, `CE-ALERT-NONTOXIC`, `CONTRACT-EMCD`, `M31` | Audits multi-channel inhibition (`hERG/IKr`, `INaL`, `ICaL`, `IKs`, `IK1`, `Ito`) vs single-channel hERG heuristics, quantifying how balanced `ICaL`/`INaL` block rescues false-positive hERG flags under CiPA $q_{\text{net}}$ thresholds (`0.0521` / `0.0664 µC/µF`). |
| **`EMOL11vH`** | **CNS-vs-Cardiac Therapeutic Window Triangulation: B3DB BBB Permeability × GtoPdb CNS Targets × CiPA Risk** | Cross-linked InChIKey/name intersection of B3DB v1.1.1, GtoPdb CNS ion channels/GPCRs, and FDA CiPA drugs | `PROBLEM-014`, `PROBLEM-015`, `enter_magma`, `enter_prs` | Evaluates CNS drug-design trade-offs where lipophilicity/basicity driving BBB penetration simultaneously elevates cardiac ion-channel liability, grounding `enter-conjectures` neuro-resilience safety bounds. |

---

### Track C — Aging, Longevity Pharmacology & Cellular Senescence (`4` Studies — `enter-conjectures` Bridge)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL11vI`** | **HAGR DrugAge Lifespan-Extension Corpus Audit: Cross-Species Attrition & `ND`/`NS` Non-Significance Control** | HAGR DrugAge CSV (`genomics.senescence.info/drugs/`, *M. musculus*, *D. melanogaster*, *C. elegans*) | `PROBLEM-006`, `PROBLEM-011`, `MISSING_AS_ZERO = false`, `CONTRACT-EMRL` | Quantifies publication/species attrition from invertebrate (*C. elegans*/*D. melanogaster*) to mammalian (*M. musculus*) lifespan extension and audits `ND` (not analyzed) and `NS` (non-significant) records. |
| **`EMOL11vJ`** | **HAGR CellAge & GenAge Senescence-Inducer vs Senescence-Inhibitor Bridge to `enter-conjectures` Atlas v9** | HAGR CellAge CSV, GenAge Human & Model CSVs (`genomics.senescence.info/download.html`) + Atlas v9 / `SenMayo_125` | `enter_cell`, `enter_spatial`, `enter-conjectures` v128.0.0 (`29` targets) | Maps overlap and directional concordance (senescence induction vs inhibition) between HAGR `CellAge`/`GenAge` and `enter-conjectures` Atlas v9 targets (`TP53`, `CDKN2A`, `CDKN1A`, `MTOR`, `SIRT1`, `FOXO3`, `NFKB1`, `IL6`). |
| **`EMOL11vK`** | **LongevityMap Human Genetic Association Replication vs DrugAge Pharmacological Perturbation Bridge** | HAGR LongevityMap CSV + DrugAge + GtoPdb targets + `enter-genomics` `enter_mr` / `enter_coloc` | `evaluate_genetic_pharmacological_bridge(...)`, `M23`, `PROBLEM-015` | Evaluates how often human longevity-associated loci (`LongevityMap` significant vs non-significant populations) align with experimentally validated lifespan-modulating compounds in `DrugAge`. |
| **`EMOL11vL`** | **Senolytic & Geroprotector Translational Safety Audit: DrugAge Hits × SIDER 4.1 / FAERS × gnomAD v4.1.1 Constraint** | DrugAge compounds cross-linked with sealed `EMOL10` SIDER 4.1, OpenFDA FAERS, and gnomAD v4.1.1 constraint | `CE-ALERT-NONTOXIC`, `M31`, `enter_twas`, `clinical_use = "BLOCKED"` | Audits chronic-dosing safety barriers for geroprotector candidates (e.g., rapamycin/mTOR, metformin, dasatinib/quercetin, resveratrol) by pairing lifespan gains against human adverse-event phenomes and target constraint. |

---

### Track D — Taxonomically Grounded Natural Products & Dereplication (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL11vM`** | **LOTUS Natural-Product Chemical Space & Taxonomic Provenance (Structure–Organism–Reference) Completeness Audit** | LOTUS frozen metadata / Zenodo (`5794106` / `8175939`) & `lotus-processor` dataset catalog (`github.com/lotusnprod/lotus-processor`) | `audit_natural_product_record(...)`, `M28`, `RULE-SEP-046`–`055` | Audits taxonomic kingdom/family coverage (plant, fungal, marine, bacterial), scaffold stereochemical richness ($Fsp^3$, chiral centers), and reference-provenance completeness across open natural products. |
| **`EMOL11vN`** | **COCONUT Open Natural Products vs Synthetic Drug-Like Space: Beyond-Rule-of-5 & Dereplication Audit** | COCONUT open dataset (`zenodo.org/record/3778405`, CC BY 4.0) vs Broad Repurposing Hub synthetic drugs | `PROBLEM-001`, `PROBLEM-013`, `CE-SINGLETON-OVERFIT`, `enter_core` | Contrasts molecular weight, ring complexity, stereocenter density, and scaffold uniqueness between natural-product libraries and approved synthetic small molecules. |
| **`EMOL11vO`** | **Natural-Product PAINS / Redox-Alert False-Positive Rate vs Orthogonal Counterscreen Survival Audit** | LOTUS / COCONUT + DrugAge botanical/natural-product records + GtoPdb natural-product ligands | `audit_natural_product_record(...)`, `CE-ALERT-NONTOXIC`, `CONTRACT-EMCD` | Tests `enter-mol`'s natural-product separation contract (`has_pains_or_redox_alert` vs `orthogonal_counterscreen_passed`) on well-studied polyphenols, terpenoids, alkaloids, and clinical natural-product drugs. |
| **`EMOL11vP`** | **Natural-Product-to-Approved-Drug Lineage & Biosynthetic-Family Translational Yield Audit** | Taxonomic/NP-class overlap across LOTUS, GtoPdb, and Broad Repurposing Hub (`repurposing_drugs_20200324.txt`) | `PROBLEM-014`, `M28`, `M31`, `cgr_enter` | Quantifies clinical advancement and target-family enrichment across natural-product biosynthetic classes (polyketides, terpenoids, alkaloids, peptides) without conflating crude extracts with purified single entities. |

---

### Track E — Rare Diseases, Refreshed 2026 Precision-Medicine Knowledge Graphs & Repurposing (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL11vQ`** | **PrimeKG-Plus (July 2026, 7.68M Edges) vs Original PrimeKG (June 2021): 5-Year Temporal Knowledge-Graph Drift Audit** | PrimeKG-Plus (`github.com/DSDD-UCPH/PrimeKG-Plus`, Zenodo `20796545`: `primekg_plus.csv`, `baseline/no_dup_kg.csv`) | `PROBLEM-005`, `PROBLEM-012`, `PROBLEM-014`, `CONTRACT-MRD` | Measures node/edge growth, relation-type turnover, and temporal leakage between June 2021 and July 2026 precision-medicine knowledge graphs to establish leakage-safe temporal link-prediction splits. |
| **`EMOL11vR`** | **Orphadata (July 2026) Rare-Disease Gene–Phenotype–Prevalence Ontology & Druggability Gap Audit** | Orphadata (`sciences.orphadata.com/genes/`, `github.com/Orphanet/Orphadata_aggregated`: `en_product6.xml`, `en_product1.xml`, `en_product9_prev.xml`) | `M23`, `PROBLEM-015`, `enter_magma`, `enter_ldsc` | Maps rare-disease causative genes against GtoPdb druggable targets and ClinGen validity, quantifying the fraction of ultra-rare monogenic disorders with zero approved or clinical-stage pharmacological modulators. |
| **`EMOL11vS`** | **Broad Drug Repurposing Hub Clinical-Phase, MOA & Target-Redundancy Portfolio Audit** | Broad Repurposing Hub (`repurposing_drugs_20200324.txt` & `repurposing_samples_20200324.txt`, S3 `data.clue.io`) | `M25`, `CE-SHARED-LINEAGE-25`, `PROBLEM-014`, `enter_coloc` | Audits clinical-phase attrition (`Preclinical` $\to$ `Phase 1–3` $\to$ `Launched`), multi-target polypharmacology degree distributions, and MOA annotation completeness across `~6,000+` annotated drugs. |
| **`EMOL11vT`** | **Rare Neurological Disorder Repurposing Graph Audit (`PrimeKG-Plus-RD`: Canavan, Batten, NPC, Tay–Sachs) × BBB Gate** | `PrimeKG-Plus-RD` (`primekg_plus_rd.csv`) + B3DB v1.1.1 BBB filter + Broad Repurposing Hub | `evaluate_genetic_pharmacological_bridge(...)`, `M24`–`M25`, `enter_mr`, `enter_coloc` | Filters knowledge-graph repurposing hypotheses for four rare pediatric neuro-metabolic disorders through hard B3DB BBB-penetration and clinical-phase safety gates (`clinical_use = "BLOCKED"`). |

---

### Track F — 3D RNA–Small Molecule Druggability & Non-Protein Pocket Physics (`3` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL11vU`** | **HARIBOSS Curated RNA–Small Molecule 3D Pocket Audit: Drug-Like Binders vs Ribosomal & Crystallographic Artefacts** | HARIBOSS (`hariboss.pasteur.cloud`, `github.com/LinTzuTang/hariboss` cleaned CSV, Zenodo `591637`) | `validate_modality_profile("rna", ...)`, `PROBLEM-013`, `RULE-SEP-066`–`075` | Separates genuine riboswitch/viral/non-coding RNA small-molecule pockets from ribosomal RNA and crystallization buffer artefacts, auditing physicochemical shifts (higher HBD/HBA, aromaticity, basic charge) vs protein ligands. |
| **`EMOL11vV`** | **RNA-Targeted Small-Molecule Modality Evidence Space vs Protein-Targeted Oral Drugs (HARIBOSS × GtoPdb × B3DB)** | Cross-modality comparison of HARIBOSS RNA ligands vs GtoPdb small-molecule drugs & B3DB CNS drugs | `M27` (`MCES`), `PROBLEM-009`, `PROBLEM-016`, `enter_core` | Benchmarks RNA-binder chemical space against conventional protein-targeted small molecules across `enter-mol`'s 11-modality evidence framework, exposing selectivity and permeability bottlenecks. |
| **`EMOL11vW`** | **Structural RNA Pocket druggability & Cross-Modal Target Triangulation (`enter-conjectures` `L1HS_TE` / Non-Coding Axis)** | HARIBOSS + RCSB RNA–ligand live search + `enter-conjectures` v128.0.0 non-coding/retrotransposon annotations | `PROBLEM-015`, `enter_twas`, `enter_core`, `RULE-SEP-076`–`085` | Evaluates structural tractability of structured non-coding RNA motifs and translates `enter-conjectures` non-coding/retrotransposon hypotheses (`L1HS_TE`) into falsifiable RNA-modality assay requirements. |

---

### Track G — 11-Series (`EMOL01`–`EMOL11`, 295 Studies) Meta-Calibration & `TRACE 2.0` Closure (`3` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL11vX`** | **Cross-Modality Invariance & Aggregation Stability Audit (DMS × Pharmacology × Longevity × KG × RNA)** | Integrated metric tensors from `EMOL11` Tracks `A`–`F` | `PROBLEM-016`, `RULE-SEP-086`–`095`, `enter_core`, `cgr_enter` | Tests stability of ranking conclusions under UniProt-grouped vs arithmetic aggregation (ProteinGym), drug-vs-placebo normalization, and temporal KG splits (`PrimeKG` 2021 vs `PrimeKG-Plus` 2026). |
| **`EMOL11vY`** | **`SIE 2.1` Streaming vs Exact-Median Drift & Non-Degenerate Multi-Objective Pareto Frontier Closure Across `EMOL11`** | Full `EMOL11` quantitative distributions (SKEMPI $\Delta\Delta G$, GtoPdb $pK_i$, B3DB $\log BB$, DrugAge lifespan %) | `CONTRACT-SIE-STREAMING`, `CONTRACT-SIE-EXACT-MEDIAN`, `CE-PARETO-CONST-AXIS`, `RULE-SEP-096`–`100` | Audits $O(n)/O(k)$ streaming vs $O(n \log n)$ exact-median drift across heavy-tailed biological distributions and verifies non-degenerate multi-objective Pareto frontiers (potency × BBB × cardiac safety). |
| **`EMOL11vZ`** | **Series EMOL11 Phase III `TRACE 2.0` Cryptographic Closure, 295-Study Cumulative Ledger & `enter-conjectures` Feedback** | All `EMOL11v0`–`EMOL11vY` outputs + `EMOL01`–`EMOL10` lineage + `enter-conjectures` v128.0.0 | `CONTRACT-TRACE`, `TRACE 2.0` immutable snapshot, `EMRL/2.0`, `ENTER-SHA256-MANIFEST/2.0` | Seals the `EMOL11` Merkle root and immutable `TRACE 2.0` snapshot, updates the cumulative Programme EC-2026 ledger to **295 studies (`EMOL01`–`EMOL11`)**, and emits structured updates for `enter-conjectures`. |

---

## 4. Verified Open-Access Public Dataset & Download Catalog

Every resource below is **100% publicly available** with verified download endpoints, licenses, and operational notes.

### 4.1 Deep Mutational Scanning & Mutant Energetics (Track A)

| Dataset | Direct Download / API / Repository Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **ProteinGym v1.3** | Direct ZIP: `https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_substitutions.zip`<br>GitHub: `https://github.com/OATML-Markslab/ProteinGym`<br>Zenodo: `https://zenodo.org/records/13936340` | Reference CSVs (`DMS_substitutions.csv`, `DMS_indels.csv`), 217+ DMS assay CSVs, zero-shot leaderboard tables | MIT License (code) / open public DMS benchmark. Reference metadata & leaderboard CSVs can be fetched directly from GitHub without downloading the full multi-GB zip. |
| **MaveDB** | REST API v1: `https://api.mavedb.org/api/v1/`<br>Search: `POST https://api.mavedb.org/api/v1/score-sets/search`<br>Scores CSV: `GET https://api.mavedb.org/api/v1/score-sets/<urn>/scores`<br>CC0 Zenodo Bulk: `https://doi.org/10.5281/zenodo.11201736` | Per-URN score/count CSVs, mapped VRS/ClinVar/gnomAD annotations, `main.json` metadata | **CC0 Public Domain** (Zenodo bulk archive) / open unauthenticated read API. |
| **SKEMPI 2.0** | Portal & Downloads: `https://life.bsc.es/pid/skempi2/database/index`<br>Direct CSV: `https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv` | `skempi_v2.csv` (`7,085` mutant PPI & antibody–antigen $\Delta\Delta G$, $K_d$, $k_{\text{on}}$, $k_{\text{off}}$, temperature) | Open academic/research access (BSC / EMBL-EBI). |

### 4.2 Quantitative Pharmacology, Cardiac Safety & BBB Permeability (Track B)

| Dataset | Direct Download / API / Repository Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **IUPHAR/BPS Guide to PHARMACOLOGY (GtoPdb)** | Direct CSV Directory: `https://www.guidetopharmacology.org/DATA/`<br>Targets: `https://www.guidetopharmacology.org/DATA/targets_and_families.csv`<br>Interactions: `https://www.guidetopharmacology.org/DATA/interactions.csv`<br>Ligands: `https://www.guidetopharmacology.org/DATA/ligands.csv` | `interactions.csv`, `targets_and_families.csv`, `ligands.csv`, `peptides.csv` | **CC BY-SA 4.0** (IUPHAR/BPS). Direct `curl` CSV download; no authentication required. |
| **B3DB v1.1.1** | GitHub: `https://github.com/theochem/B3DB`<br>Classification TSV: `https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_classification.tsv`<br>Regression TSV: `https://raw.githubusercontent.com/theochem/B3DB/main/B3DB/B3DB_regression.tsv` | `B3DB_classification.tsv` (`7,982` BBB+/BBB- compounds), `B3DB_regression.tsv` (`1,058` numerical $\log BB$ compounds with uncertainty groups `A`–`D`) | **CC0-1.0 Public Domain** (`pip install qc-B3DB` or direct raw GitHub TSV). |
| **FDA CiPA (Cardiac Safety)** | GitHub: `https://github.com/FDA/CiPA`<br>Validation Branch: `https://github.com/FDA/CiPA/tree/Model-Validation-2018`<br>Data Portal: `https://cipaproject.org/data-resources/`<br>Protocol PDF: `https://www.fda.gov/media/131157/download` | 7-channel cardiac electrophysiology dose–response CSVs (`IC50`, Hill coefficients) & TdP risk classification tables (`High`, `Intermediate`, `Low`) | Public Domain / FDA Open Source. |

### 4.3 Aging, Longevity & Cellular Senescence (Track C)

| Dataset | Direct Download / API / Repository Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **HAGR (DrugAge, GenAge, CellAge, LongevityMap)** | Download Hub: `https://genomics.senescence.info/download.html`<br>DrugAge: `https://genomics.senescence.info/drugs/dataset.zip` (mirror: `https://hagr.ageing-map.org/drugs/index.php`)<br>GenAge Human: `https://genomics.senescence.info/genes/human_genes.zip`<br>CellAge: `https://genomics.senescence.info/cells/cellAge.zip`<br>LongevityMap: `https://genomics.senescence.info/longevity/longevity_genes.zip` | `drugage.csv` (species, strain, dosage, avg/max lifespan change, `Sig`/`NS`/`ND`), `genage_human.csv`, `cellage.csv`, `longevity.csv` | **CC BY 3.0** (Human Ageing Genomic Resources). Download once cleanly via `curl` without scraping individual pages. |

### 4.4 Open Natural Products & Taxonomic Provenance (Track D)

| Dataset | Direct Download / API / Repository Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **LOTUS Natural Products** | Frozen Tabular Zenodo: `https://doi.org/10.5281/zenodo.5794106`<br>LOTUS v9 SDF Zenodo: `https://zenodo.org/records/8175939`<br>Catalog: `https://github.com/lotusnprod/lotus-processor/blob/main/docs/dataset.csv`<br>Docs: `https://lotus.naturalproducts.net/documentation` | `220916_frozen_metadata.csv` / Zenodo tabular CSVs (structure–organism–reference triplets, InChIKey, NPClassifier pathways) | **CC0 1.0 Public Domain** (LOTUS / Wikidata). |
| **COCONUT Open Natural Products** | Zenodo Archive: `https://zenodo.org/record/3778405/files/COCONUT.sdf.zip?download=1`<br>Portal: `https://coconut.naturalproducts.net` | `COCONUT.sdf.zip` (open natural-product chemical space & descriptors) | **CC BY 4.0**. |

### 4.5 Rare Diseases, Precision-Medicine Knowledge Graphs & Repurposing (Track E)

| Dataset | Direct Download / API / Repository Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **PrimeKG-Plus (July 2026) & Baseline PrimeKG** | GitHub: `https://github.com/DSDD-UCPH/PrimeKG-Plus`<br>Zenodo Archive: `https://zenodo.org/records/20796545`<br>Original PrimeKG: `https://github.com/mims-harvard/PrimeKG` (Dataverse `doi:10.7910/DVN/IXA7BM`) | `primekg_plus.csv`, `primekg_plus_rd.csv` (`129,353` nodes, `7,683,756` directed edges), `dataset/baseline/no_dup_kg.csv` (June 2021 baseline) | Open access (MIT / CC BY 4.0). Prefer Zenodo `20796545` archive (avoids Harvard Dataverse maintenance windows). |
| **Orphadata / Orphanet (July 2026)** | Portal: `https://sciences.orphadata.com/genes/`<br>GitHub Archive: `https://github.com/Orphanet/Orphadata_aggregated`<br>JSON Index: `http://www.orphadata.org/cgi-bin/free_product6_genes.json` | `en_product6.xml` (genes associated with rare diseases), `en_product1.xml` (cross-alignments), `en_product9_prev.xml` (prevalence) | **CC BY 4.0** (INSERM / Orphanet). |
| **Broad Drug Repurposing Hub** | Direct TXT (S3): `https://s3.amazonaws.com/data.clue.io/repurposing/downloads/repurposing_drugs_20200324.txt`<br>Samples TXT: `https://s3.amazonaws.com/data.clue.io/repurposing/downloads/repurposing_samples_20200324.txt` | Tab-delimited drug clinical phase, MOA, target, disease area, indication, SMILES, and InChIKey | Open access (Broad Institute CLUE). Direct HTTPS download. |

### 4.6 RNA–Small Molecule 3D Pockets (Track F)

| Dataset | Direct Download / API / Repository Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **HARIBOSS** | Portal: `https://hariboss.pasteur.cloud/`<br>Cleaned GitHub CSV: `https://github.com/LinTzuTang/hariboss` (`hariboss_clean_20240621_error_revised_non_rnasm_removed_rrna_removed.csv`)<br>Zenodo: `https://doi.org/10.5281/zenodo.591637` | Curated RNA–small molecule PDB IDs, ligand CCD codes, pocket properties, and drug-likeness descriptors | Open academic access (Institut Pasteur). |

---

## 5. Execution Blueprint & Verification Protocol (For `EMOL11_R1`)

1. **Stage 1 — Live Public Ingestion & Manifest Sealing (`EMOL11v0`):** Fetch bounded, verifiable slices of all 14 open-access sources in Section 4 (using compliant `User-Agent` headers, streaming/selective extraction for multi-hundred-MB archives like PrimeKG-Plus and LOTUS so sealed archives stay compact), compute SHA-256 digests, and seal `ENTER-SHA256-MANIFEST/2.0` with a deterministic Merkle root. Log any transient upstream HTTP error in `TRACE 2.0` `open_obstructions`.
2. **Stage 2 — 27-Study Execution (`EMOL11v0`–`EMOL11vZ`):** Execute all 27 studies via a zero-bare-`assert`, RFC 8259-strict Python engine wired to `enter-mol` v0.9.0 (`ENTER-MOL-Λ6`) and all 11/11 `enter-genomics` packages, producing per-study JSON cards (`EMOL11v*.json`), summary CSVs, and 4 publication-grade (300 DPI) diagnostic figures.
3. **Stage 3 — Dual-Mode Verification & `TRACE 2.0` Closure:** Pass `pytest` in both `python3 -m pytest` and `python3 -O -m pytest` modes, verifying AST `0` bare `assert`s, boolean preservation, Merkle root integrity, non-degenerate Pareto frontiers, and the 295-study cumulative ledger.
4. **Stage 4 — Deliverables & Google Drive Archival:** Deliver `EMOL11_EnterMol_EnterGenomics_Suite_R1.zip`, `EMOL11v0_EMOL11vZ_EnterMol_EnterGenomics_Suite.ipynb` (fully executed with embedded outputs and figures), and `EMOL11_Detailed_Summary.md`, archived to Google Drive under `EC2026_Results/EMOL11_R1`.
