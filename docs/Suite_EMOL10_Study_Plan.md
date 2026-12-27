# Programme EC-2026 — Series EMOL10 Molecular & Drug Discovery Study Plan

**Suite Identifier:** `EMOL10` (`EMOL10v0`–`EMOL10vZ`, 27 Studies across Tracks `0` and `A`–`G`)  
**Programme Position:** Phase III Post-Capstone Opening Suite (advancing the cumulative Programme EC-2026 Molecular & Drug Discovery ledger from **241** completed studies across `EMOL01`–`EMOL09` to **268** studies)  
**Primary Analytical Engines:** [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) **v0.9.0 (`ENTER-MOL-Λ6`)** + [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (11/11 packages)  
**Conceptual & Empirical Inspiration:** [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (**v128.0.0**, 342 conjectures, 29 Molecular Resilience Atlas v9 targets)  
**Data Policy:** `PUBLIC_DATA_ONLY = true` · `CONTROLLED_ACCESS_DATA = false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = false` · `MISSING_AS_ZERO = false` · `BAR_INCREMENT = 0` · `automatic_resolution = false` · `clinical_use = "BLOCKED"`  
**Plan Date:** 2026-12-27

---

## 1. Executive Mission & Non-Overlap Architecture

Series `EMOL01`–`EMOL09` established and closed **241** open-data studies spanning core cheminformatics (`EMOL01`–`EMOL06`), genetic-to-pharmacological bridges and 11-modality evidence spaces (`EMOL07`), censored bioactivity, GPCR signaling bias, PRISM 24Q2/DrugComb synergy, cyclic peptides, and natural products (`EMOL08`), and the `EMOL04`–`EMOL09` capstone covering AlphaFold DB Atlas v9, FDA Orange Book, OpenADMET, SPICE 2.0.1, OpenFF, GDSC, FDA DILIrank 2.0, ClinicalTrials.gov v2, ADCs, and oligonucleotides (`EMOL09`).

**Series EMOL10** opens **Phase III (Next-Generation Translational & Structural Realism)** by targeting **12 genuinely new, 100% open-access public corpora** that were not primary substrates in `EMOL07`–`EMOL09`, while directly attacking the hardest unresolved scientific bottlenecks codified in `enter-mol` v0.9.0 (`PROBLEM-001`–`PROBLEM-016` and `CE-CLIFF-CHEMBL204` through `CE-PARETO-CONST-AXIS`) and `enter-conjectures` v128.0.0:

1. **Leakage-Free Structural Physics & Conformational Realism (Track A):** Moves beyond static PDB/AlphaFold snapshots to leakage-stratified protein–ligand splits (**PLINDER `2026-09`**), stereochemical and steric-clash physical validity audits (**PoseBusters**), biological-ligand vs crystallographic-artefact separation (**BioLiP2**), and atomistic molecular dynamics flexibility (**ATLAS MD**).
2. **Bifunctional Degraders & Single-Domain Biologics (Track B):** Operationalizes `entermol`'s `degrader`, `molecular_glue`, and `antibody` modality contracts using open experimental **PROTAC-DB 3.0**, **PROTACpedia**, **Thera-SAbDab**, and **SAbDab-nano** (VHH nanobodies).
3. **Giga-Scale Single-Cell Perturbation & High-Content Morphology (Track C):** Confronts bulk-vs-single-cell discordance (`CE-BULK-VS-SINGLECELL`) and composition confounding (`enter-conjectures` `COMPOSITION_CONFOUNDED`, 28 conjectures) using **Tahoe-100M** and **JUMP Cell Painting** (115,796 compounds + CRISPR/ORF controls).
4. **Open-Science Medicinal Chemistry & Real Experimental Synthesis (Track D):** Audits dual-assay reproducibility, racemate-vs-enantiopure non-identifiability, and real reaction yields/failure modes using **COVID Moonshot / ASAP Discovery** and the **Open Reaction Database (ORD)**.
5. **Updated 2026 Human Genetic Constraint, Pharmacogenomics & Somatic Oncology (Track E):** Integrates **gnomAD v4.1.1** (March 2026 release, 807,162 individuals, updated `LOEUF < 0.45` threshold), **ClinGen Gene-Disease Validity**, **ClinPGx & CPIC** (post-July 2026 PharmGKB-to-ClinPGx API migration), and **CIViC** somatic variant-drug evidence across all 11/11 `enter-genomics` packages.
6. **Antimicrobial Censoring Boundaries & Structured Side-Effect Phenomes (Track F):** Confronts the near-empty intersection between Gram-negative antibacterial screens and human ADMET (**Scigantic-ABX / CO-ADD**) alongside placebo-calibrated clinical side-effect matrices (**SIDER 4.1**).
7. **Representation Invariance, Exact-vs-Streaming `SIE 2.1` & Phase III `TRACE 2.0` Closure (Track G):** Executes formal cross-representation invariance tests (`PROBLEM-016`), non-degenerate Pareto frontier checks (`CE-PARETO-CONST-AXIS`), and seals the 268-study cumulative ledger.

---

## 2. Governance, Epistemic Contracts & `enter-mol` v0.9.0 Alignment

### 2.1 Standing Execution & Verification Invariants

Every study `EMOL10v0`–`EMOL10vZ` inherits the strict Programme EC-2026 scientific governance contract:

- **Zero Synthetic Biological Observations:** All biological, chemical, structural, phenotypic, genetic, and clinical records must be ingested live from open public endpoints and sealed into an `ENTER-SHA256-MANIFEST/2.0` cryptographic manifest with a deterministic Merkle root.
- **Zero Controlled-Access or Paywalled Data:** No dbGaP, UK Biobank individual-level, proprietary Reaxys/SciFinder, or commercial DrugBank dumps. Where a public repository contains license-encumbered columns (e.g., CO-ADD columns flagged in `scigantic-abx`), license boundaries are audited explicitly via `enter-mol` provenance rules.
- **No Missing-as-Zero Imputation (`MISSING_AS_ZERO = false`):** Censored values (`>32 ug/mL`, `<10 nM`), unmeasured axes, and missing clinical frequencies are preserved as explicit typed censoring/missingness states.
- **Production Safety & Dual-Mode Verification:** Zero bare `assert` statements in production runners (AST-verified so `python3 -O` never strips checks); strict RFC 8259 JSON serialization (no `NaN`/`Infinity`, booleans preserved prior to integer checks); dual-mode `pytest` PASS under both `python3 -m pytest` and `python3 -O -m pytest`.
- **Translational Safety Lock:** `BAR_INCREMENT = 0`, `automatic_resolution = false`, `clinical_use = "BLOCKED"`. All pharmacogenomic, oncology, and adverse-event findings are strictly research-grade analytical audits.

### 2.2 Mapping `enter-mol` v0.9.0 (`ENTER-MOL-Λ6`) Contracts, Counterexamples & Open Problems

`enter-mol` v0.9.0 exposes **100 executable separation rules** (`RULE-SEP-001`–`RULE-SEP-100`), **36 logical modules** (`M01`–`M36`), **32 formulas**, **9 typed algorithm contracts**, **7 registered counterexamples**, **16 open problems**, versioned resolution ladders (`EMRL/1.0` 7-rung vs `EMRL/2.0` 9-rung), immutable-snapshot **`TRACE 2.0`** (with `CoverageEvidence` and `open_obstructions`), and **`SIE 2.1`** (streaming vs exact-median).

| `enter-mol` v0.9.0 Asset | Exact Registry IDs Targeted in EMOL10 | Primary EMOL10 Studies |
| :--- | :--- | :--- |
| **Algorithm Contracts (`9/9`)** | `CONTRACT-TRACE`, `CONTRACT-EMOC`, `CONTRACT-MRD`, `CONTRACT-EMRL`, `CONTRACT-EMAB`, `CONTRACT-EMCE`, `CONTRACT-EMCD`, `CONTRACT-SIE-STREAMING`, `CONTRACT-SIE-EXACT-MEDIAN` | `EMOL10v0`, `EMOL10vB`, `EMOL10vR`, `EMOL10vT`, `EMOL10vV`, `EMOL10vY`, `EMOL10vZ` |
| **Registered Counterexamples (`7/7`)** | `CE-CLIFF-CHEMBL204`, `CE-SHIFT-EMOL03VQ`, `CE-SINGLETON-OVERFIT`, `CE-BULK-VS-SINGLECELL`, `CE-ALERT-NONTOXIC`, `CE-SHARED-LINEAGE-25`, `CE-PARETO-CONST-AXIS` | `EMOL10vF`, `EMOL10vI`, `EMOL10vL`, `EMOL10vN`, `EMOL10vV`, `EMOL10vY` |
| **Open Problems (`16/16`)** | `PROBLEM-001` through `PROBLEM-016` (scaffold generalization, confidence vs physical validity, ML potential transfer, therapeutic LM reliability, contamination, reproducibility, ensemble calibration, universal atomistic accuracy, binder/antibody comparability, RLVR chemical reasoning, virtual-cell transport, leakage-controlled ranking, representation non-identifiability, shared lineage, Context-of-Use sufficiency, representation invariance) | Distributed across Tracks `A`–`G` (100% coverage) |
| **Core Python APIs** | `evaluate_genetic_pharmacological_bridge(...)`, `validate_modality_profile(...)` (`degrader`, `molecular_glue`, `antibody`, `small_molecule`), `evaluate_combination_point(...)`, `audit_natural_product_record(...)` | `EMOL10vE`, `EMOL10vF`, `EMOL10vG`, `EMOL10vH`, `EMOL10vK`, `EMOL10vR`, `EMOL10vS` |

### 2.3 Inspirations from `cheungngo/enter-conjectures` (v128.0.0)

`enter-conjectures` v128.0.0 encodes **342 conjectures** (`A: 180`, `C: 83`, `B: 53`, `U: 10`, `M: 7`, `D: 5`, `X: 4`) and **29 Molecular Resilience Atlas v9 targets** (`27` protein-coding targets plus `SenMayo_125` and `L1HS_TE`), with explicit confounder audits (`PASS: 312`, `COMPOSITION_CONFOUNDED: 28`, `PROVENANCE_CONFOUNDED: 2`). Series EMOL10 translates six recurring `enter-conjectures` design principles directly into molecular drug discovery:

1. **Composition-Confounding Defense (`28` flagged conjectures):** Applied in Track C (`EMOL10vI`, `EMOL10vJ`) to separate cell-state / mitochondrial-stress shifts (`mean_pcnt_mito` in Tahoe-100M, echoing `HYP-EC-0005` OXPHOS biology) from genuine target-specific transcriptional perturbations.
2. **Provenance-Confounding Defense (`2` flagged conjectures):** Applied in Track A (`EMOL10vC`, BioLiP2 crystallographic buffers vs real ligands) and Track D (`EMOL10vP`, ORD USPTO-patent vs academic reaction yield bias).
3. **Atlas v9 27-Target Structural & Evolutionary Continuity:** Extended in Track A (`EMOL10vD`, ATLAS MD flexibility vs AlphaFold pLDDT) and Track E (`EMOL10vQ`–`EMOL10vR`, gnomAD v4.1.1 LOEUF < 0.45 constraint and ClinGen validity).
4. **Adversarial Counterexample & Negative-Control First Design:** Every track includes an explicit failure/negative-control axis (PoseBusters steric clashes, PROTAC hook-effect failure, SIDER placebo rate vs drug ADR rate, COVID Moonshot racemate ambiguity).
5. **Cross-Modal Triangulation (`enter-genomics` 11/11 packages):** Links `enter_cell`, `enter_coloc`, `enter_fmap`, `enter_mr`, `enter_magma`, `enter_ldsc`, `enter_prs`, `enter_twas`, `enter_spatial`, `cgr_enter`, and `enter_core` with molecular, morphological, and clinical-evidence layers.
6. **Epistemic Humility on Unresolved (`U: 10`) and Mixed (`M: 7`) Conjectures:** Studies explicitly record `open_obstructions` in `TRACE 2.0` rather than forcing binary claims where public evidence is sparse or censored.

---

## 3. Master Study Matrix — Series EMOL10 (`EMOL10v0`–`EMOL10vZ`, 27 Studies)

### Track 0 — Phase III Reconciliation, `ENTER-MOL-Λ6` Lock & Cryptographic Lineage (`1` Study)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL10v0`** | **Phase III Programme Reconciliation, `ENTER-MOL-Λ6` Registry Lock & Cross-Decade Cryptographic Lineage** | `EMOL07`–`EMOL09` manifests; `enter-mol` v0.9.0 registry; `enter-conjectures` v128.0.0 | `CONTRACT-TRACE`, `RULE-SEP-001`–`100`, `EMRL/2.0`, `enter_core` | Verifies 241-study `EMOL01`–`EMOL09` baseline continuity, locks all 100 separation rules, 9 contracts, 7 counterexamples, and 16 open problems, and initializes the `EMOL10` `ENTER-SHA256-MANIFEST/2.0` root. |

---

### Track A — Leakage-Free Structural Physics, Physical Validity & Conformational Ensembles (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL10vA`** | **PLINDER `2026-09` Leakage-Stratified Pocket/Ligand/Protein Splits & Apo-to-Holo Transport Audit** | PLINDER `2026-09` (`annotation`, `bindingdb_measurements`, `ligand_mmp_pairs`, cluster/split tables) | `PROBLEM-005`, `PROBLEM-012`, `CONTRACT-MRD`, `RULE-SEP-011`–`025` | Quantifies performance inflation between naive random PDB splits and PLINDER stratified splits (novel ligand, novel pocket, novel protein, apo-linked holo) and audits MMP activity cliffs within structural clusters. |
| **`EMOL10vB`** | **PoseBusters Physical Validity, Stereochemical Fidelity & Steric-Clash Audit vs RMSD Calibration** | PoseBusters Benchmark (`428` / `308` curated PDB complexes + `85` Astex Diverse cases, Zenodo `8278563`) | `PROBLEM-002`, `CONTRACT-EMOC`, `RULE-SEP-026`–`035`, `enter_core` | Measures decoupling between crystallographic RMSD (`< 2.0 Å`) and physical plausibility (bond lengths, aromatic planarity, tetrahedral chirality, protein–ligand clashes) across classical vs deep-learning docking outputs. |
| **`EMOL10vC`** | **BioLiP2 Biologically Relevant Ligands vs Crystallographic Buffer/Artefact Separation & Quaternary Affinity Audit** | BioLiP2 (`BioLiP_nr.txt.gz`, `PDB_affinity.tsv`, `EXP_quaternary.csv`, `BindingDB_quaternary.csv`) | `PROBLEM-013`, `RULE-SEP-036`–`045`, `enter-conjectures` provenance audit | Separates true biological/drug ligands from crystallization additives (ions, PEG, glycerol, buffers) and quantifies affinity-label drift between monomeric and quaternary protein–ligand assemblies. |
| **`EMOL10vD`** | **ATLAS Atomistic MD Conformational Flexibility (RMSF) vs AlphaFold pLDDT Calibration on Atlas v9 Targets** | ATLAS MD Database (`dsimb.inserm.fr/ATLAS`) + AlphaFold DB Atlas v9 predictions | `PROBLEM-007`, `PROBLEM-008`, `CONTRACT-EMCE`, `enter_core`, `cgr_enter` | Calibrates static AlphaFold pLDDT confidence against standardized atomistic molecular dynamics RMSF and cryptic-pocket exposure across `enter-conjectures` Atlas v9 protein-coding targets. |

---

### Track B — Targeted Protein Degradation (PROTACs / Molecular Glues) & Clinical Biologics / Nanobodies (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL10vE`** | **PROTAC-DB 3.0 Warhead–Linker–E3 Ligase (CRBN/VHL/IAP/MDM2) Ternary Degradation Modality Audit** | PROTAC-DB 3.0 (`PROTACs`, `warheads`, `linkers`, `E3 ligands` open CSV/SDF exports) | `validate_modality_profile("degrader", ...)`, `M27` (`MCES`), `PROBLEM-001`, `RULE-SEP-051`–`060` | Evaluates completeness of the `enter-mol` `degrader` evidence axes ($DC_{50}$, $D_{\max}$, ternary cooperativity $\alpha$, E3 ligase class, linker length/rigidity) and separates binary target binding from cellular degradation. |
| **`EMOL10vF`** | **PROTACpedia Curated Hook-Effect, Cell-Permeability & Bifunctional Degrader-vs-Inhibitor Separation Audit** | PROTACpedia curated CSV/SDF + matched ChEMBL parent warhead affinities | `validate_modality_profile("molecular_glue", ...)`, `CE-ALERT-NONTOXIC`, `CONTRACT-EMCD` | Quantifies beyond-Rule-of-5 permeability cliffs, non-monotonic hook-effect truncation, and false-negative PAINS/structural-alert rejections on active bifunctional degraders. |
| **`EMOL10vG`** | **Thera-SAbDab WHO INN Clinical Therapeutic Antibody Formats, Target-Class Attrition & PDB Structure Coverage** | Thera-SAbDab (`All` WHO-recognized immunotherapeutics summary + sequence-matched PDB links) | `validate_modality_profile("antibody", ...)`, `PROBLEM-004`, `PROBLEM-009`, `M27` | Audits clinical-stage format evolution (IgG1/IgG2/IgG4, bispecifics, ADCs, Fab/scFv), Fv sequence-identity clustering (biosimilar/me-too leakage), and structural PDB coverage across clinical phases. |
| **`EMOL10vH`** | **SAbDab-nano Single-Domain Nanobody (VHH) CDR3 Paratope Geometry vs Conventional Fab Epitope Accessibility** | SAbDab & SAbDab-nano (`summary/all` TSV + nanobody structural metadata) | `PROBLEM-009`, `PROBLEM-016`, `CONTRACT-EMAB`, `enter_core` | Compares VHH CDR3 loop length, buried surface area, and concave/cryptic-pocket reach against conventional VH/VL Fabs, establishing comparability baselines for generative binder benchmarks. |

---

### Track C — Giga-Scale Single-Cell Perturbation & High-Content Cell Painting Morphology (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL10vI`** | **Tahoe-100M Dose-Stratified Single-Cell Drug Perturbation Atlas vs Bulk Expression Discordance Audit** | Tahoe-100M (`drug_metadata`, `gene_metadata`, `sample_metadata`, `cell_line_metadata`, streamed single-cell shards) | `PROBLEM-011`, `CE-BULK-VS-SINGLECELL`, `M25`, `enter_cell`, `enter_twas` | Tests whether compound-induced transcriptional signatures generalize across cell lines and doses (`drugname_drugconc`), explicitly auditing single-cell heterogeneity masked by pseudo-bulk averaging. |
| **`EMOL10vJ`** | **Tahoe-100M Mitochondrial Stress (`mean_pcnt_mito`) & Composition-Confounded Perturbation Control on Atlas v9** | Tahoe-100M (`sample_metadata` `mean_pcnt_mito` + Atlas v9 / `SenMayo_125` / OXPHOS gene panels) | `enter-conjectures` `COMPOSITION_CONFOUNDED` (`28` conjectures) & `HYP-EC-0005`, `enter_cell`, `enter_spatial` | Separates nonspecific cytotoxicity/mitochondrial stress (`mean_pcnt_mito` inflation) from true mechanism-of-action modulation across the 29 `enter-conjectures` Atlas v9 targets. |
| **`EMOL10vK`** | **JUMP Cell Painting 115,796-Compound vs CRISPR/ORF Genetic-to-Morphological Phenocopy Bridge Audit** | JUMP Cell Painting (`plate.csv`, `well.csv`, `compound.csv`, `crispr.csv`, `orf.csv`, `PERTURBATION_CONTROL` & 2026 published summary tables) | `evaluate_genetic_pharmacological_bridge(...)`, `M23`, `M25`, `enter_cell`, `enter_coloc` | Evaluates how often small-molecule morphological profiles phenocopy CRISPR knockout or ORF overexpression of their annotated genetic targets, controlling for DMSO/poscon plate-layout batch effects. |
| **`EMOL10vL`** | **Cross-Modal Perturbation Transportability: JUMP-CP Morphological Space vs Tahoe-100M Transcriptional Space** | Linked InChIKey/PubChem CID intersection of JUMP-CP + Tahoe-100M + ChEMBL MOA annotations | `PROBLEM-011`, `PROBLEM-014`, `CE-SHARED-LINEAGE-25`, `CONTRACT-EMOC` | Measures cross-modal concordance between phenotypic morphology and single-cell transcriptomics on shared compounds and audits shared-lineage non-independence (LLM-curated MOA labels vs primary assay annotations). |

---

### Track D — Open-Science Medicinal Chemistry Campaigns & Experimental Reaction Synthesis (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL10vM`** | **COVID Moonshot Dual-Assay (RapidFire MS vs Fluorescence) Hill-Slope, Curve-$R^2$ & Orthogonal Concordance Audit** | COVID Moonshot (`covid_submissions_all_info.csv`: `r_avg_IC50`, `r_hill_slope`, `r_R2`, `f_avg_pIC50`, `f_curve_IC50`) | `PROBLEM-006`, `CONTRACT-EMOC`, `RULE-SEP-061`–`070` | Quantifies systematic offset, Hill-slope anomalies (aggregation/covalent flags), and replicate variance between orthogonal RapidFire mass spectrometry and fluorescence dose-response assays across a real med-chem campaign. |
| **`EMOL10vN`** | **COVID Moonshot Racemate vs Enantiopure Stereochemical Non-Identifiability & Chronological Scaffold-Split Audit** | ASAP Discovery clean releases (`cdd_noncovalent_dates_2023_10_18_filt.csv` vs `cdd_achiral_enantiopure_dates_2023_10_18_filt.csv`) | `PROBLEM-001`, `PROBLEM-013`, `CE-CLIFF-CHEMBL204`, `CE-SINGLETON-OVERFIT` | Measures QSAR/ML potency error introduced by mixing racemic and enantiopure measurements (`suspected_SMILES`), and benchmarks strict chronological sprint splits vs random splits across chemical series. |
| **`EMOL10vO`** | **Open Reaction Database (ORD) Experimental Yield Distributions, Catalyst/Solvent Completeness & Failure-Mode Audit** | Open Reaction Database (`ord-data` HuggingFace mirror / Parquet shards, CC-BY-SA-4.0) | `PROBLEM-010`, `M29` (Synthetic Route Completeness), `RULE-SEP-071`–`080` | Audits real-world experimental yield distributions, zero-yield/failed-reaction under-reporting, reagent/solvent stoichiometry completeness, and reaction-condition missingness across curated ORD datasets. |
| **`EMOL10vP`** | **ORD Patent-Provenance (`uspto-grants`) vs Academic-Literature Yield Reporting Bias & License-Boundary Audit** | ORD `uspto-grants` yearly shards vs high-throughput experimentation (HTE) & academic ORD datasets | `PROBLEM-005`, `PROBLEM-014`, `enter-conjectures` provenance audit, `CONTRACT-MRD` | Contrasts patent-mined reaction yields (survivorship/truncation bias) against systematic HTE plates (including negative/low-yield outcomes) to bound out-of-distribution retrosynthesis & yield-prediction claims. |

---

### Track E — Human Genetic Constraint, Clinical Pharmacogenomics & Somatic Precision Oncology (`4` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL10vQ`** | **gnomAD v4.1.1 Constraint Calibration (`LOEUF < 0.45` vs Legacy `< 0.35`) & Target-Modulation Safety Bounds on Atlas v9** | gnomAD v4.1.1 Constraint Metrics (`807,162` individuals; `LOEUF`, `pLI`, missense Z-score) + Atlas v9 targets | `enter_magma`, `enter_ldsc`, `enter_prs`, `cgr_enter`, `M23`, `RULE-SEP-081`–`085` | Evaluates how the March 2026 gnomAD v4.1.1 `LOEUF < 0.45` recalibration reclassifies loss-of-function intolerance and predicted on-target pharmacological safety risk across all 27 Atlas v9 protein-coding targets and approved drug targets. |
| **`EMOL10vR`** | **ClinGen Gene-Disease Validity vs `enter-mol` Genetic-Pharmacological Bridge Tiering Across Atlas v9** | ClinGen Gene-Disease Validity CSV (`search.clinicalgenome.org/kb/gene-validity/download`) + `enter-conjectures` v128.0.0 | `evaluate_genetic_pharmacological_bridge(...)`, `CONTRACT-EMRL` (`EMRL/2.0`), `PROBLEM-015`, `enter_mr`, `enter_coloc` | Cross-validates ClinGen clinical validity classifications (`Definitive`, `Strong`, `Moderate`, `Limited`, `Refuted`) against `enter-mol` `EMRL/2.0` rungs and Mendelian randomization / colocalization directional consistency. |
| **`EMOL10vS`** | **ClinPGx & CPIC Actionable Pharmacogenomic Dosing Guidelines, Allele-Frequency Stratification & Translation Gap Audit** | ClinPGx API v1 (`api.clinpgx.org/v1`) + CPIC API v1 (`api.cpicpgx.org/v1/`) + `cpicpgx/cpic-data` GitHub releases | `PROBLEM-015`, `M31` (Clinical Translation), `enter_prs`, `enter_fmap`, `RULE-SEP-086`–`090` | Maps CPIC Level A/B drug–gene pairs (`CYP2C19`, `CYP2D6`, `DPYD`, `SLCO1B1`, `TPMT`, `NUDT15`, `HLA-*`), audits population allele-frequency gaps, and quantifies divergence between genetic evidence and clinical label actionability (`clinical_use = "BLOCKED"`). |
| **`EMOL10vT`** | **CIViC Somatic Variant-to-Drug Sensitivity vs Resistance Evidence Audit & Biomarker Transportability** | CIViC Nightly (`nightly-ClinicalEvidenceSummaries.tsv`, `nightly-AssertionSummaries.tsv`) | `CONTRACT-EMAB`, `PROBLEM-015`, `enter_fmap`, `enter_coloc`, `M23`–`M24` | Separates somatic predictive sensitivity from acquired resistance variants across Evidence Levels A–E, auditing cross-tumor-type biomarker transportability (e.g., `BRAF V600E`, `KRAS G12C`, `EGFR`, `ERBB2`). |

---

### Track F — Antimicrobial Censoring Boundaries & Post-Marketing Side-Effect Phenomes (`3` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL10vU`** | **Gram-Negative Antimicrobial Activity vs Human ADMET Intersection Sparsity, MIC Censoring & License-Boundary Audit** | `Scigantic/scigantic-abx` open Gram-negative dataset + CO-ADD / AutoMolDesigner Zenodo (`10097899`) | `PROBLEM-001`, `RULE-SEP-091`–`095`, `MISSING_AS_ZERO = false`, `CONTRACT-EMOC` | Quantifies the severe InChIKey intersection sparsity between Gram-negative antibacterial MIC screens and human ADMET endpoints, preserves screening-concentration censoring modifiers (`>`/`<`), and enforces license-safe export boundaries. |
| **`EMOL10vV`** | **SIDER 4.1 MedDRA Side-Effect Frequency vs Placebo-Controlled Rate Calibration & Indication-Confounding Separation** | SIDER 4.1 (`meddra_all_se.tsv.gz`, `meddra_freq.tsv.gz`, `meddra_all_indications.tsv.gz`) | `CE-ALERT-NONTOXIC`, `CONTRACT-EMCD`, `RULE-SEP-096`–`098`, `M31` | Separates true drug-attributable adverse events from background placebo rates (`placebo` column in `meddra_freq.tsv.gz`) and removes indication-as-side-effect lexical leakage using `meddra_all_indications.tsv.gz`. |
| **`EMOL10vW`** | **Cross-Database Adverse-Event Concordance: SIDER 4.1 Label Phenome vs OpenFDA FAERS True-PS & gnomAD Constraint** | SIDER 4.1 + OpenFDA FAERS True-PS (`EMOL08`–`EMOL09` sealed panels) + gnomAD v4.1.1 constraint | `PROBLEM-014`, `PROBLEM-015`, `enter_magma`, `enter_twas`, `M31`–`M32` | Triangulates structured FDA/EMA label frequencies (SIDER 4.1), post-marketing real-world disproportionality (FAERS True-PS), and target genetic constraint (gnomAD v4.1.1) to detect under-labeled vs over-reported safety signals. |

---

### Track G — Representation Invariance, Exact-vs-Streaming `SIE 2.1` & Phase III `TRACE 2.0` Closure (`3` Studies)

| Study ID | Study Title | Primary Public Datasets | `enter-mol` v0.9.0 & `enter-genomics` Components | Key Epistemic Objective & Output |
| :--- | :--- | :--- | :--- | :--- |
| **`EMOL10vX`** | **Representation-Invariance Stress Test (SMILES vs InChIKey vs 3D Pose vs Morphology vs Transcriptome)** | Cross-linked compound sets from `EMOL10` Tracks `A`, `C`, `D`, and `F` | `PROBLEM-013`, `PROBLEM-016`, `RULE-SEP-099`, `enter_core`, `cgr_enter` | Tests whether scientific conclusions (scaffold enrichment, cliff rankings, MOA clustering) remain invariant across 1D SMILES, 2D Morgan/ECFP fingerprints, 3D PoseBusters/PLINDER geometry, JUMP-CP morphology, and Tahoe-100M gene expression. |
| **`EMOL10vY`** | **Streaming vs Exact-Median `SIE 2.1` Scale Audit & Non-Degenerate Multi-Objective Pareto Frontier Closure** | Full `EMOL10` Track `A`–`F` metric tensors (potency, physical validity, permeability, safety, genetic support) | `CONTRACT-SIE-STREAMING`, `CONTRACT-SIE-EXACT-MEDIAN`, `CE-PARETO-CONST-AXIS`, `RULE-SEP-100` | Audits approximation drift between $O(n)/O(k)$ streaming `SIE 2.1` and $O(n \log n)/O(n)$ exact-median `SIE 2.1` on large `EMOL10` matrices, and enforces non-degenerate Pareto frontier checks against constant-axis collapse. |
| **`EMOL10vZ`** | **Series EMOL10 Phase III `TRACE 2.0` Cryptographic Closure, 268-Study Cumulative Ledger & `enter-conjectures` Synthesis** | All `EMOL10v0`–`EMOL10vY` outputs + `EMOL01`–`EMOL09` lineage + `enter-conjectures` v128.0.0 | `CONTRACT-TRACE`, `TRACE 2.0` immutable snapshot, `EMRL/2.0`, `ENTER-SHA256-MANIFEST/2.0` | Seals the `EMOL10` Merkle root and immutable `TRACE 2.0` snapshot (with explicit `CoverageEvidence` and `open_obstructions`), updates the 268-study cumulative programme ledger, and synthesizes candidate updates for `enter-conjectures`. |

---

## 4. Verified Open-Access Public Dataset & Download Catalog

All resources below are **100% publicly available** without controlled-access DUA barriers. Direct download URLs, API endpoints, licenses, and operational caveats have been verified against live public documentation.

### 4.1 Structural Biology, Leakage-Free Splits & Conformational Dynamics (Track A)

| Dataset | Direct Download / Repository / API Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **PLINDER (`2026-09` Release)** | Portal: `https://cameo3d.org/plinder/PLINDER-2026-09/`<br>GitHub: `https://github.com/plinder-org/plinder`<br>Docs: `https://plinder-org.github.io/plinder/dataset.html` | `annotation`, `bindingdb_measurements`, `ligand_mmp_pairs`, `interface_annotations`, split/cluster Parquet tables (`pip install plinder` or direct HTTP from `cameo3d.org`) | Apache-2.0 (PLINDER curated); CC BY 4.0 (BindingDB subset); CC BY-SA 4.0 (ChEMBL imports). Supports selective table queries without downloading full mmCIFs. |
| **PoseBusters Benchmark** | Zenodo: `https://zenodo.org/records/8278563`<br>GitHub: `https://github.com/maabuu/posebusters` | `posebusters_paper_data.zip` (53.7 MB, 428/308 PDB + 85 Astex Diverse complexes), `posebusters_paper_results.csv` | Open access (Zenodo + BSD-3-Clause code). Direct download via Zenodo record files API. |
| **BioLiP2** | Download Index: `https://zhanggroup.org/BioLiP/download.html`<br>Weekly Updates: `https://zhanggroup.org/BioLiP/weekly.html` | `BioLiP.txt.gz` (~816k interactions), `BioLiP_nr.txt.gz` (non-redundant), `PDB_affinity.tsv`, `EXP_quaternary.csv`, `BindingDB_quaternary.csv` | Open academic/research download; no login required. |
| **ATLAS Molecular Dynamics DB** | Portal & Downloads: `https://www.dsimb.inserm.fr/ATLAS/` | Standardized MD trajectory summaries, per-residue RMSF, pLDDT, and conformational ensemble metrics | Open access (INSERM / Université Paris Cité). |

### 4.2 Targeted Protein Degraders & Therapeutic Antibodies / Nanobodies (Track B)

| Dataset | Direct Download / Repository / API Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **PROTAC-DB 3.0** | Portal: `http://cadd.zju.edu.cn/protacdb/`<br>Community loader reference: `https://github.com/ycu-iil/PROTAC-TS` | `PROTACs` CSV, `linkers` CSV, `warheads` / `E3 ligands` SDF & activity tables ($DC_{50}$, $D_{\max}$) | Open access (Nucleic Acids Research database). Check HTTP availability and log in `open_obstructions` if upstream server throttles. |
| **PROTACpedia** | Portal: `https://protacpedia.weizmann.ac.il/` | Manually curated PROTAC CSV/SDF dataset (binary vs ternary degradation annotations) | Free open access (Weizmann Institute); web search/browsing open; bulk CSV export requires free academic registration (if registration blocks automated fetch, use public web-indexed entries or log in `open_obstructions`). |
| **Thera-SAbDab** | All Therapeutics Search/Download: `https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/search/?all=true`<br>About: `https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/about` | WHO-recognized therapeutic antibody INN metadata, heavy/light chain sequences, formats, targets, clinical status, sequence-matched PDB IDs | Open access (Oxford Protein Informatics Group — OPIG). |
| **SAbDab & SAbDab-nano** | Summary TSV: `https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/sabdab/summary/all/` | Live weekly-updated TSV of all antibody and single-domain nanobody (VHH) PDB structures, resolutions, antigens, and species | Open access (OPIG). Direct `curl` TSV download. |

### 4.3 Single-Cell Perturbation & High-Content Cell Painting (Track C)

| Dataset | Direct Download / Repository / API Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **Tahoe-100M** | HuggingFace: `https://huggingface.co/datasets/tahoebio/Tahoe-100M`<br>README: `https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/README.md` | `drug_metadata`, `gene_metadata`, `sample_metadata` (includes `mean_pcnt_mito`, `drugname_drugconc`), `cell_line_metadata`, plus streaming Parquet single-cell shards | Open access on HuggingFace (`datasets.load_dataset("tahoebio/Tahoe-100M", ..., streaming=True)`). Streaming mode prevents disk exhaustion. |
| **JUMP Cell Painting (JUMP-CP)** | Metadata Repo: `https://github.com/jump-cellpainting/datasets`<br>2026 Chemical Map Repo: `https://github.com/jump-cellpainting/2026_Chandrasekaran_Seal_Submitted` | `metadata/compound.csv`, `metadata/crispr.csv`, `metadata/orf.csv`, `metadata/plate.csv`, `metadata/well.csv`, `PERTURBATION_CONTROL`, plus Cell Painting Gallery summary tables (115,796 compounds) | Open access (CC0 / MIT / BSD; no AWS account required for GitHub metadata and public Cell Painting Gallery HTTPS/S3 anonymous reads). |

### 4.4 Open Medicinal Chemistry & Experimental Synthesis (Track D)

| Dataset | Direct Download / Repository / API Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **COVID Moonshot (Raw Submissions & Dual-Assay Curves)** | GitHub: `https://github.com/postera-ai/COVID_moonshot_submissions` | `covid_submissions_all_info.csv` (RapidFire MS & Fluorescence `IC50`, `pIC50`, `hill_slope`, `R2`, Fragalysis structure IDs, chemical series) | Open-science public release (PostEra / Moonshot Consortium). |
| **ASAP Discovery Clean COVID Moonshot** | GitHub: `https://github.com/asapdiscovery/COVID_moonshot_data_clean` | `cdd_noncovalent_dates_2023_10_18_filt.csv` (includes racemates), `cdd_achiral_enantiopure_dates_2023_10_18_filt.csv` (achiral + enantiopure subset) | Open-science ML-ready curated release. |
| **Open Reaction Database (ORD)** | GitHub: `https://github.com/open-reaction-database/ord-data`<br>HuggingFace Mirror: `https://huggingface.co/datasets/open-reaction-database/ord-data`<br>Docs: `https://docs.open-reaction-database.org/en/latest/data.html` | Individual Parquet / `.pb.gz` reaction datasets (`ord_dataset-*`), `uspto-grants` yearly shards, HTE reaction plates, `retired_datasets.csv` | **CC-BY-SA-4.0** (data), Apache-2.0 (schema/scripts). Fetch targeted datasets via HuggingFace mirror (`ord-schema[huggingface]`) rather than full repo clone. |

### 4.5 Human Genetic Constraint, Pharmacogenomics & Somatic Oncology (Track E)

| Dataset | Direct Download / Repository / API Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **gnomAD v4.1.1 Constraint Metrics** | UCSC / GCS Open Public Data: `https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv`<br>Track Docs: `https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=gnomadPLI` | `gnomad.v4.1.constraint_metrics.tsv` (~95 MB; 807,162 individuals; `LOEUF`, `pLI`, `mis_z`, `oe_lof_upper`; note v4.1.1 updated `LOEUF < 0.45` guidance) | Open access (ODbL / CC0-style gnomAD public terms). |
| **ClinGen Gene-Disease Validity** | Direct CSV: `https://search.clinicalgenome.org/kb/gene-validity/download` | Gene-disease clinical validity curations (~1 MB CSV: `Definitive`, `Strong`, `Moderate`, `Limited`, `Disputed`, `Refuted`) | Open public domain (NIH/NHGRI ClinGen). |
| **ClinPGx & CPIC** | ClinPGx API v1: `https://api.clinpgx.org/v1`<br>CPIC API v1: `https://api.cpicpgx.org/v1/`<br>CPIC Data Releases: `https://github.com/cpicpgx/cpic-data/releases` | Guideline annotations (`source=cpic`), drug–gene–diplotype tables, allele frequency & clinical recommendation strength | Open access (CC BY-SA 4.0 / CC0). **2026 Operational Note:** Legacy `api.pharmgkb.org` retired July 20, 2026; use `api.clinpgx.org/v1` (respect 2 req/s rate limit) and `api.cpicpgx.org/v1/`. |
| **CIViC (Clinical Interpretation of Variants in Cancer)** | Nightly TSVs: `https://civicdb.org/downloads/nightly/nightly-ClinicalEvidenceSummaries.tsv`<br>`https://civicdb.org/downloads/nightly/nightly-AssertionSummaries.tsv` | Somatic variant–therapy sensitivity/resistance evidence items (Levels A–E), disease ontology, PubMed provenance | **CC0 1.0 Public Domain** (Washington University / CIViC). |

### 4.6 Antimicrobial Censoring & Structured Drug Side-Effect Phenomes (Track F)

| Dataset | Direct Download / Repository / API Link | Key Files / Tables | License & Access Notes |
| :--- | :--- | :--- | :--- |
| **Scigantic-ABX / CO-ADD & Gram-Negative Corpus** | GitHub: `https://github.com/Scigantic/scigantic-abx`<br>AutoMolDesigner Zenodo: `https://zenodo.org/record/10097899` | `public_gram_negative_wide_df.csv.gz` (~789,000 compounds with Gram-negative activity + value/modifier censoring columns), Richter *E. coli* accumulation set | Open source; explicitly separates license-encumbered CO-ADD columns (`include_encumbered=False` for redistribution; `export_safe(df)` audit). |
| **SIDER 4.1** | Base Download Directory: `http://sideeffects.embl.de/media/download/` | `meddra_all_se.tsv.gz`, `meddra_freq.tsv.gz` (with `placebo`, `lower`, `upper` frequency bounds), `meddra_all_indications.tsv.gz`, `drug_names.tsv` | **CC BY-NC-SA 4.0** (EMBL Heidelberg). Direct HTTP `curl` download. |

---

## 5. Execution Blueprint & Reproducibility Protocol (For `EMOL10_R1`)

When executing Series `EMOL10` (`EMOL10_R1`), follow this four-stage reproducible engineering pipeline:

1. **Stage 1 — Live Public Ingestion & Manifest Sealing (`EMOL10v0`):**
   - Download bounded, targeted slices of all 16 public sources in Section 4 (using streaming mode for Tahoe-100M, selective Parquet queries for PLINDER `2026-09` and ORD, and `curl -sL` with standard compliant `User-Agent` headers for HTTP archives like SIDER 4.1, BioLiP2, CIViC, ClinGen, and gnomAD v4.1.1).
   - Compute SHA-256 checksums for every downloaded file, build `ENTER-SHA256-MANIFEST/2.0`, and compute the `EMOL10_R1` Merkle root. Log any transient upstream HTTP errors or rate limits explicitly in `TRACE 2.0` `open_obstructions`—never synthesize substitute biological records.
2. **Stage 2 — Track Execution (`EMOL10vA`–`EMOL10vY`):**
   - Execute all 26 analytical studies via modular Python runners (zero bare `assert`s; strict RFC 8259 JSON; `MISSING_AS_ZERO = false`), invoking `enter-mol` v0.9.0 (`ENTER-MOL-Λ6`) APIs and all 11/11 `enter-genomics` packages (`enter_core`, `cgr_enter`, `enter_cell`, `enter_coloc`, `enter_fmap`, `enter_ldsc`, `enter_magma`, `enter_mr`, `enter_prs`, `enter_spatial`, `enter_twas`).
   - Emit per-study structured JSON result cards (`EMOL10v*.json`), summary CSV tables, and high-resolution matplotlib diagnostic figures derived strictly from live computed numbers.
3. **Stage 3 — Dual-Mode Verification & `TRACE 2.0` Closure (`EMOL10vZ`):**
   - Run automated AST inspection (`0` bare `assert`s), RFC 8259 JSON strict-parse validation, boolean-integrity checks, `ENTER-SHA256-MANIFEST/2.0` Merkle verification, and dual-mode `pytest` (`python3 -m pytest` AND `python3 -O -m pytest`).
   - Seal the immutable `TRACE 2.0` Phase III snapshot and append `EMOL10` to the cumulative 268-study (`EMOL01`–`EMOL10`) ledger.
4. **Stage 4 — Archival Deliverables:**
   - Package and deliver: (a) `EMOL10_EnterMol_EnterGenomics_Suite_R1.zip` (all raw manifests, runners, JSON/CSV outputs, figures, and test logs), (b) `EMOL10v0_EMOL10vZ_EnterMol_EnterGenomics_Suite.ipynb` (fully executed reproducible notebook), and (c) `EMOL10_Detailed_Summary.md` (comprehensive findings report), archived to Google Drive under `EC2026_Results/EMOL10_R1`.
