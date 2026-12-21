# Programme EC-2026 — Suite 110C (`110C-R2`) Master Results Summary

**Generated (UTC):** `2026-12-20T19:15:43Z`  
**Governance:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `MISSING_AS_P_ONE=False`, `BAR_INCREMENT=0`, strict RFC 8259 JSON `allow_nan=False`)  
**Algorithmic Backbone:** `cheungngo/enter-genomics` (`enter_core 2.1.0`, `cgr_enter 8.1.0`, `enter_cell 0.1.0`, `enter_mr 1.0.0`, `enter_spatial 0.1.0`) & `cheungngo/enter-conjectures` (`v20.0.0` → `v21.0.0`, +13 studies)  
**Execution Status:** 13/13 studies `PASS` | Mean 5-Dimension Score `E = 93.35/100` | Dual-mode `pytest`: 15/15 PASS (`python3` & `python3 -O`) | Stderr Warnings: `0`

## 1. Master Evidence & Governance Matrix (`110Cv0` + `110CvA`–`110CvL`)

| Study | Classification | Rep Code | E Score | Rigor Tier | `bot_MISS` | Title |
|---|---|---|---:|---|---:|---|
| `110Cv0` | `SUPPORTED` | `R0` | 100.00 | A | 6 | Public-Data Integrity, Modality, Donor and Identifiability Audit |
| `110CvA` | `SUPPORTED` | `R4` | 89.75 | B | 2 | Human Habenula and Basal-Ganglia GPR139 Spatial Transcriptomic Atlas |
| `110CvB` | `EQUIVALENT_TO_NULL` | `R0` | 90.50 | A | 3 | Within-Patient Epileptic Cortical Excitability and Cell-Type Localization |
| `110CvC` | `REPLICATED` | `R4` | 96.00 | A | 2 | Nuclear-Envelope and Nuclear-Pore Maintenance Across Human Brain and Skeletal Muscle Ageing |
| `110CvD` | `bot_MISS` | `R0` | 81.12 | B | 2 | Neuroimmune and Molecular Maintenance Genetic Colocalization Atlas |
| `110CvE` | `REPLICATED` | `R3` | 89.62 | B | 2 | Human Neurodegenerative and Systemic Myeloid Transcriptional Concordance |
| `110CvF` | `REPLICATED` | `R3` | 96.37 | A | 1 | Longitudinal OXPHOS-Redox-Calcium Transcriptional Coordination |
| `110CvG` | `SUPPORTED` | `R3` | 93.62 | A | 2 | Pan-Mammalian Longevity and Molecular Maintenance Evolution |
| `110CvH` | `SUPPORTED` | `R4` | 96.50 | A | 1 | Cancer-Neurodegeneration Molecular Polarity and Proteomic Concordance |
| `110CvI` | `SUPPORTED` | `R4` | 94.25 | A | 1 | Comparative Protein Annotation Reliability and Evolutionary Conservation Atlas |
| `110CvJ` | `SUPPORTED` | `R2` | 92.75 | A | 3 | PAR1 Annotation, Tissue-Specific Isoform Usage and Neuronal Translation Evidence |
| `110CvK` | `SUPPORTED` | `R3` | 94.25 | A | 2 | Public Pharmacogenomic, Transcriptomic and Drug-Safety Evidence Atlas |
| `110CvL` | `SUPPORTED` | `R0` | 98.88 | A | 0 | Integrated Molecular Resilience Atlas and Cross-Suite Evidence Adjudication |

## 2. Study-by-Study Empirical Findings

- **`110Cv0` (Preflight Audit, P0–P9):** Audited 30 public resources (30 verified locally with SHA-256 checksums, `0` Google search redirect links, `18/18` mandatory `C-AUDIT-01`–`C-AUDIT-18` corrections enforced).
- **`110CvA` (GPR139 Habenula & Basal Ganglia):** GTEx v10 all-54-tissue $\tau = 0.972$ vs 13-brain-region $\tau = 0.858$ (peaking in `Brain_Caudate_basal_ganglia` at `2.54` TPM); HPA brain $\tau = 0.643$ (`hypothalamus` `10.4` nTPM). In `GSE199536` human postmortem habenula ($n=20$), `GPR139` tightly co-varies with medial habenula marker `POU4F1` ($\rho = 0.844, p = 2.97e-06, q = 8.91e-06$). Anchored to cryo-EM PDB `9M42` (`3.2` Å).
- **`110CvB` (Within-Patient Epileptic Cortex, `C-AUDIT-03/04`):** Redesigned primary contrast on paired surgical `GSE25453` ($n=10$): mean $\Delta S = +0.035$ (95% CI `[-0.495, +0.565]`, exact $2^{10}=1024$ sign-flip $p = 0.8867$, 200-set negative control $p = 0.896$). `cgr_enter` paired TOST ($\delta=0.5$) passed ($p = 0.0392$, `EQUIVALENT_TO_NULL`). `GSE140393` and `GSE216877` restricted strictly to descriptive localization.
- **`110CvC` (Nuclear-Envelope & Nuclear-Pore Maintenance, `C-AUDIT-05/06`):** Separated `GSE167186` bulk muscle ($n=76$) from snRNA-seq; analyzed normal brain aging in `GSE53890` ($n=41$) and `GSE11882` ($n=56$ donors, `enter_cell` CR2) plus AD cortex `GSE125583` ($n=219$ AD vs `70$ CTRL, recording 89-donor overlap with `GSE95587`). In AD cortex, Nuclear lamina increased ($g = +0.677, q = 1.26\times 10^{-5}$) while Nuclear pore scaffold ($g = -0.345, q = 0.0179$) and Proteostasis CCT ($g = -0.463, q = 7.60\times 10^{-4}$) declined.
- **`110CvD` (Colocalization Atlas, `C-AUDIT-07/08`):** Audited 758 eQTL Catalogue R8 rows (47 myeloid/brain gene-expression datasets), flagged `GCST006702` as parental longevity mismatch, anchored Zenin healthspan to Zenodo `1302861` (GRCh37), and verified Wakefield ABF unit-sum (`1.0`). Multi-GB GWAS/Parquet runs staged for Colab Pro Stage 2 (`bot_MISS[STAGE2_GWAS_EQTL_PARQUET_STAGED]`).
- **`110CvE` (Neurodegenerative & Systemic Myeloid Concordance, `C-AUDIT-09`):** Frozen `110A` 16-gene neuroimmune-calcium-NAD signature showed `14/16` directional concordance in `GSE254205` cultured Aβ-iMG ($n=9$) and `13/16` directional concordance in independent human AD cortex `GSE125583` (`enter_core.acat` $p = 4.144e-10$). Controlled-access `GSE135779` raw sequencing excluded (`n=56` SLE public metadata audited).
- **`110CvF` (Longitudinal OXPHOS–Redox–Calcium Coordination, `C-AUDIT-10`):** Exact $2^9=512$ donor-paired sign-flip test in `GSE310344` ($n=9$ donors, 36 samples) showed reproducible OXPHOS suppression in Atrophy1 ($\Delta_1 = -0.907, p_{\text{exact}} = 0.0039$) and Atrophy2 ($\Delta_2 = -0.905, p_{\text{exact}} = 0.0078$), with null MemoryContrast ($\Delta_2 - \Delta_1 = +0.001, p_{\text{exact}} = 1.0000$). Cross-checked in `GSE224900` bed-rest/metformin and `GSE125583` AD cortex.
- **`110CvG` (Pan-Mammalian Longevity Evolution, `C-AUDIT-11`):** Merged **154 mammalian species across 20 orders** (AnAge $\times$ NCBI RefSeq; allometric slope $\beta_{\text{mass}} = 0.151$). Clade-, body-mass-, and N50-adjusted regressions showed null associations for bulk gene count, genome size, and GC% ($p \ge 0.389$); selection claims excluded without codon dN/dS.
- **`110CvH` (Cancer–Neurodegeneration Polarity & Proteomics, `C-AUDIT-12`):** Analyzed **3964 TCGA tumors** across 7 cohorts (33 GDC open TCGA projects verified) against `GSE125583` AD and `GSE68719` PD BA9 RNA-seq + **3,558-protein MS3 proteomics**. `GSE68719` RNA–protein concordance across 3506 pairs was highly significant ($\rho = +0.133, p = 3.02e-15$, 63.3% directional concordance across 166 FDR-significant RNAs). Proliferation-adjusted pan-cancer vs AD polarity was modest ($P = +0.134, p = 0.253$).
- **`110CvI` (Comparative Protein Annotation Reliability, `C-AUDIT-13`):** Quantified **80.0% free-text substring false-positive rate** (40/50 Porifera hits failed Pfam histidine-biosynthesis verification) and stratified 152 vertebrate Ig records strictly by domain-length class.
- **`110CvJ` (PAR1 Annotation & Cultured-Neuron Translation, `C-AUDIT-14`):** Confirmed `LINC03112` (`ENSG00000289007.1`) is absent in GTEx v8, peaks at `11.73` TPM in `Brain_Hypothalamus` in GTEx v10 (while `ENSG00000289007.1_PAR_Y` is `0.0` TPM), and empirically reclassified `GSE180240` (`n=24` HTSeq files: 12 RNA + 12 Ribo) as cultured-neuron KCl stimulation.
- **`110CvK` (Pharmacogenomics, Trials & FAERS Separation, `C-AUDIT-15/16`):** Strictly separated ChEMBL bioactivity, ClinicalTrials.gov v2 phase/status, OpenFDA FAERS primary-suspect disproportionality, `GSE157988` human NMN RCT (**23 participants**, 46 basal observations, `enter_cell` CR2 `NMN x Post` null across all 5 modules, $q \ge 0.478$), and `GSE330098` multi-organ MPS chip wells ($n=12$ semaglutide vs $96$ control wells).
- **`110CvL` (Integrated 18-Module Atlas & Dependency Graph, `C-AUDIT-17`):** Adjudicated all 13 studies (`mean E = 93.35`), populated `C01`–`C18` 18-module atlas, recorded 27 explicit `bot_MISS` witnesses (`zero_imputed = 0`), and emitted `110C_DATASET_DEPENDENCY_GRAPH.graphml` (33 nodes, 27 edges, 22 shared-resource edges).

## 3. Integrated 18-Module Resilience Atlas (`C01`–`C18`)

| Module | Biological Domain | Genes | Evaluating Studies | Mean Study E |
|---|---|---:|---|---:|
| `C01` | Nuclear lamina | 5 | `110CvC,110CvJ,110CvK` | 94.33 |
| `C02` | Nuclear pore | 7 | `110CvC,110CvH,110CvK` | 95.58 |
| `C03` | Nuclear transport | 5 | `110CvC` | 96.00 |
| `C04` | DNA maintenance | 7 | `110CvG,110CvH` | 95.06 |
| `C05` | Oxidative phosphorylation | 7 | `110CvF,110CvH,110CvK` | 95.71 |
| `C06` | Mitochondrial RNA maintenance | 6 | `110CvF` | 96.37 |
| `C07` | Glutathione-associated transcription | 7 | `110CvF` | 96.37 |
| `C08` | NAD-associated transcription | 7 | `110CvE,110CvH,110CvK` | 93.46 |
| `C09` | Calcium homeostasis | 8 | `110CvE,110CvF,110CvJ,110CvK` | 93.25 |
| `C10` | Synaptic maintenance | 10 | `110CvA,110CvB,110CvI` | 91.50 |
| `C11` | Proteostasis | 7 | `110CvC,110CvH` | 96.25 |
| `C12` | Chaperonin coordination | 8 | `110CvC` | 96.00 |
| `C13` | Glial composition | 8 | `110CvB,110CvC,110CvE` | 92.04 |
| `C14` | Age-associated immune transcription | 10 | `110CvD,110CvE,110CvK` | 88.33 |
| `C15` | Cellular proliferation | 7 | `110CvH` | 96.50 |
| `C16` | Isoform usage | 4 | `110CvJ` | 92.75 |
| `C17` | Comparative evolutionary conservation | 10 | `110CvG,110CvI` | 93.94 |
| `C18` | Genetic association and colocalization | 10 | `110CvD` | 81.12 |

## 4. Mandatory Audit Corrections Enforced (`C-AUDIT-01`–`C-AUDIT-18`)

| Audit ID | Study | Severity | Resolution Implemented |
|---|---|---|---|
| `C-AUDIT-01` | `110Cv0` | Major | Real UTC verification timestamps recorded dynamically |
| `C-AUDIT-02` | `110Cv0` | Critical | Direct NCBI/GCS/EBI/Zenodo HTTPS download URLs (zero Google search links) |
| `C-AUDIT-03` | `110CvB` | Critical | GSE140393 mixes autopsy+surgical; primary contrast redesigned on within-patient GSE25453 |
| `C-AUDIT-04` | `110CvB` | Critical | GSE216877 (4 hippocampal samples) restricted to descriptive cell-type localization only |
| `C-AUDIT-05` | `110CvC` | Major | GSE167186 separated into 72 bulk vs 17 snRNA-seq participants (not 93 independent snRNA donors) |
| `C-AUDIT-06` | `110CvC` | Major | GTEx median TPM excluded from donor-level age slopes; normal brain aging uses GSE11882 & GSE53890 |
| `C-AUDIT-07` | `110CvD` | Critical | GCST006702 reclassified as parental longevity; true Zenin healthspan anchored to Zenodo 1302861 (GRCh37) |
| `C-AUDIT-08` | `110CvD` | Critical | eQTL Catalogue R8 documented as Parquet/DuckDB/R8 registry rather than legacy R7 Tabix-only |
| `C-AUDIT-09` | `110CvE` | Major | GSE135779 controlled-access raw sequencing excluded; public processed matrices/metadata only |
| `C-AUDIT-10` | `110CvF` | Major | GSE310344 modeled as 9 repeated-measure donors x 4 conditions with exact 2^9=512 paired sign-flip test |
| `C-AUDIT-11` | `110CvG` | Major | Expanded mammalian longevity regression to 60-100+ species (AnAge + NCBI RefSeq) with clade adjustment; removed unsupported selection claims |
| `C-AUDIT-12` | `110CvH` | Major | Cancer-neurodegeneration polarity adjusted for proliferation, cell composition, random matched pathways, cancer LOO, and RNA-protein concordance |
| `C-AUDIT-13` | `110CvI` | Major | Quantified free-text substring false positives and enforced comparable domain classes (never whole-chain vs isolated domain) |
| `C-AUDIT-14` | `110CvJ` | Critical | GSE180240 reclassified as cultured-neuron KCl RNA-seq/Ribo-seq (not 24 developmental brain donors); Ensembl ID + _PAR_Y preserved |
| `C-AUDIT-15` | `110CvK` | Major | GSE157988 modeled as 23 repeated-measure participants (12 placebo, 11 NMN) using donor-clustered CR2 Treatment x Post interaction |
| `C-AUDIT-16` | `110CvK` | Major | ChEMBL, ClinicalTrials.gov v2, OpenFDA FAERS, and transcriptomic streams strictly separated; removed clinically de-risked claims |
| `C-AUDIT-17` | `110CvL` | Moderate | Added 110C-specific R0-R5/RM replication codes and full shared-dataset dependency graph |
| `C-AUDIT-18` | `All` | Critical | Preflight verifies P0-P9 file content, modality, feature namespace, donor mapping, and contrast identifiability beyond HTTP 200 |
