# Programme EC-2026 Suite CONN01 (Revision CONN01-R1): Master Empirical Summary

**Target Axis (`enter-connections` LINK-19):** Polyamine -> eIF5A Hypusination (`ODC1`/`DHPS`/`DOHH`/`EIF5A`) -> Store-Operated $\text{Ca}^{2+}$ Entry (`ORAI1`/`STIM1`) & Nuclear Pore Integrity (`NUP93`/`NUP153`) -> $\text{NAD}^+$/SARM1 Bioenergetic Resilience  
**Governance Specification:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY=True`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-mode `pytest` `-O` safety, dual-schema `ENTER-SHA256-MANIFEST/2.0`)  
**Algorithmic Engine:** `cheungngo/enter-genomics` (`enter_core==2.1.0`, `enter_coloc==3.1.0`, `enter_mr==1.0.0`, `enter_cell==0.1.0`)  
**CGR-v2 Integration:** Cross-checked against `cgr-v2.grok.me` (`MITOCARTA_OXPHOS` and `CGR01_NMDA_AMPA` backfire/resilience screens)

---

## 1. Executive Synthesis & Suite Scorecard

Across **9 live public-data studies (`CONN01v0` + `CONN01vA`–`CONN01vH`)**, Suite `CONN01` rigorously tested the `LINK-19` causal chain from ribosome-profiling translation efficiency ($\Delta\text{TE}$) through 54-tissue GTEx v2 covariance firewalls, exact cross-tissue ABF colocalization and Fieller Mendelian randomization, donor-clustered CR2 human neurodegeneration cohorts (PD BA9 and NYGC ALS cortex), a paired human skeletal muscle NMN randomized trial, and Open Targets / ClinicalTrials.gov translational tractability.

- **Overall Verdict Distribution:** **7 `SUPPORTED`** (`CONN01v0`, `CONN01vA`, `CONN01vC`, `CONN01vD`, `CONN01vE`, `CONN01vG`, `CONN01vH`) and **2 `REFUTED`** (`CONN01vB`, `CONN01vF`) — **6 `SUPPORTED` / 2 `REFUTED`** across empirical studies `v0`–`vG`, plus `vH` synthesis seal.
- **Typed Missingness Discipline (`MISSING_AS_ZERO=False`):** **23 typed `bot_MISS[...]` tokens** preserved verbatim across low-expression Ribo-seq transcripts (9), underpowered GTEx cross-tissue eQTL pairs (13), and a species-mismatched rat dataset (`GSE255551`, 1), plus 1 transient OpenFDA `IncompleteRead` witness in `CONN01vG`. Zero silent zero-imputations.
- **Verification & Packaging:** **6/6 `pytest` checks PASSED** in both standard (`python3 -m pytest -q`) and optimized (`python3 -O -m pytest -q`) modes; **12 dual-format 300-DPI figures** (6 PNG + 6 SVG); **80-node / 75-edge GraphML knowledge graph**; **28 files sealed** in `SHA256_MANIFEST_CONN01.json`.

### Master Study Matrix

| Study | Scope & Live Public Datasets | `enter-genomics` Algorithm | Primary Quantitative Finding | `bot_MISS` | Verdict |
| :--- | :--- | :--- | :--- | :---: | :---: |
| **CONN01v0** | Frozen 63-gene / 9-module panel (`CONN01-POLY24`), Ensembl GRCh38, MitoCarta 3.0 | Registry lock + CDS `PP`/`PPP` audit | 63/63 GRCh38 mapped; 47 canonical proteins locked; 169 MitoCarta 3.0 OXPHOS genes locked | 0 | **SUPPORTED** |
| **CONN01vA** | `GSE132007` (RPF) + `GSE132008` (RNA-seq) under `EIF5A` & `DOHH` KO (`8,640` tx / `5,492` genes) | $\Delta\text{TE}$ concordance + 1,000-perm null | `EIF5A` vs `DOHH` KO $\Delta\text{TE}$ $r = 0.8068$, $\rho = 0.8004$ ($p = 0.0$); `ODC1` $\Delta\text{TE} = +0.5505$ (80.06th pct); **`MITOCARTA_OXPHOS` collapses $\Delta\text{TE} = -0.5387$ ($z = -7.015$, $p_{\text{perm}} = 0.001$)** | 9 | **SUPPORTED** |
| **CONN01vB** | `GSE227766` (27 STAR RNA/Ribo-seq libraries: Cycling, Quiescent, IR-Sen, Etop-Sen; `2,525` shared non-prolif genes) | `enter_core.steiger_dependent_r_test` | Senescence-minus-Quiescence $\Delta\text{TE}$ vs `EIF5A`/`DOHH` KO $\rho = 0.0043$ ($p = 0.8298$); **Steiger $p = 0.3355$** — refutes senescence-specific stalling beyond generic quiescence arrest | 0 | **REFUTED** |
| **CONN01vC** | GTEx Portal API v2 (54 tissues, 44 queried genes) + HPA subcellular audit | `enter_core.gavish_donoho_effective_rank` + OXPHOS partial-$\rho$ firewall | Effective rank $= 2$; **5/8 `LINK-19` pairs survive OXPHOS firewall**, led by `NUP93↔NUP153` ($\rho_{\text{partial}} = 0.7501, p = 6.64\times 10^{-11}$) and `EIF5A↔ORAI1` ($\rho_{\text{partial}} = 0.6912, p = 7.23\times 10^{-9}$) | 0 | **SUPPORTED** |
| **CONN01vD** | GTEx v2 `singleTissueEqtl` & `singleTissueSqtl` across 5 tissues (BA9, SN, Whole Blood, Aorta, Muscle) | `enter_coloc` exact cancellation-free ABF + `enter_mr.classical.fieller_confidence_set` | **5/5 testable cross-tissue pairs reach `PP.H4 >= 0.92` (`prior_sensitive=False`) & `BOUNDED` Fieller CI**, including `EIF5A` Blood↔BA9 (`PP.H4 = 0.9946`, $\beta_{\text{Wald}} = 3.1393$) | 13 | **SUPPORTED** |
| **CONN01vE** | Human PD BA9 (`GSE68719`, $N = 73$: 29 PD / 44 Ctrl) & NYGC ALS Cortex (`GSE124439`, $N = 162$: 145 ALS / 17 Ctrl) | `enter_cell.donor_clustered_ols` (CR2) + 4-lineage composition control | **PD BA9:** 4 intrinsic CR2 hits (`M1_POLYAMINE` $\beta_{\text{adj}} = +0.2416, p = 0.00996$, 1.37% comp; `M2_HYPUSINATION` $+0.2996, p = 0.0368$; `M4_NUCLEAR_PORE` $-0.2679, p = 0.0209$; `M5_SARM1_NAD` $-0.2104, p = 0.00721$). **ALS:** `M1_POLYAMINE` 67.35% compositional ($p = 0.808$) | 0 | **SUPPORTED** |
| **CONN01vF** | Human Skeletal Muscle NMN RCT (`GSE157988`, $N = 23$ paired Basal donors) + `GSE255551` quarantine | `enter_cell.paired_donor_contrast` + TOST ($\pm 0.5$ SD) + top-1 driver removal | **TOST null-equivalent** for `M1_POLYAMINE` ($p_{\text{TOST}} = 0.0467$), `M2_HYPUSINATION` ($p_{\text{TOST}} = 0.0330$), `M6_CCT` ($p_{\text{TOST}} = 0.0277$); `M3_SOCE` collapses without `ORAI2` ($p = 0.150$). Pos-ctrl `M7_ECM_COLLAGEN` rises ($d_z = +0.8251, p = 0.00067$) | 1 | **REFUTED** |
| **CONN01vG** | Open Targets Platform v4 GraphQL + ClinicalTrials.gov v2 + OpenFDA FAERS | Target tractability + clinical pipeline + CGR-v2 backfire audit | **5/10 SM-clinically tractable targets** (`ODC1`, `DHPS`, `ORAI1`, `STIM1`, `SARM1`); 55 DFMO trials, 45 spermidine trials, 8 zegocractin (`ORAI1`) trials, 0 `SARM1` trials; FAERS preserved as `bot_MISS[FAERS_ERR:IncompleteRead]` | 0 | **SUPPORTED** |
| **CONN01vH** | Integrated Causal Knowledge Graph + Claims Ledger + Dual-Schema Manifest | GraphML + JSONL + `ENTER-SHA256-MANIFEST/2.0` | 80 nodes, 75 edges, 12 dual-format figures, 23 typed `bot_MISS` tokens, 28 SHA-256 sealed files | 0 | **SUPPORTED** |

---

## 2. Key Mechanistic Findings & Hard Falsifications

### 2.1 High-Confidence Supported Mechanisms

1. **Hypusination Ablation Triggers a Severe Mitochondrial OXPHOS Translational Collapse (Critical CGR-v2 Backfire Signal — `CONN01vA` & `CONN01vG`):**
   In live `GSE132007`/`GSE132008` Ribo-seq + RNA-seq data (`8,640` expressed transcripts, `5,492` unique genes), `EIF5A` KO and `DOHH` KO produce tightly concordant genome-wide $\Delta\text{TE}$ shifts ($r = 0.8068$, $\rho = 0.8004$, $p = 0.0$). While `ODC1` exhibits a strong compensatory translational surge ($\Delta\text{TE}_{\text{mean}} = +0.5505$, 80.06th genome percentile) despite flat mRNA ($\Delta\text{RNA} = +0.0637$), **MitoCarta 3.0 OXPHOS ($n = 73$ observed genes) suffers a massive translational collapse** ($\Delta\text{TE}_{\text{mean}} = -0.5387$; `EIF5A` KO $-0.5005$, `DOHH` KO $-0.5768$, $z = -7.015$, $p_{\text{perm}} = 0.001$). Meanwhile, `M4_NUCLEAR_PORE` (`LMNA`, `NUP107`, `NUP153`, `NUP205`, `NUP93`) increases in $\Delta\text{TE}_{\text{mean}} = +0.7442$ ($z = 2.541, p_{\text{perm}} = 0.01199$), driven by `NUP153` ($\Delta\text{TE} = +1.4365$, 97.78th percentile) and `NUP93` ($\Delta\text{TE} = +0.4204$, 74.56th percentile). Any therapeutic strategy targeting `ODC1`/`DHPS`/`DOHH` (e.g., DFMO) must therefore monitor mitochondrial bioenergetic backfire.

2. **5 of 8 `LINK-19` Co-Expression Edges Survive the 54-Tissue GTEx v2 OXPHOS Covariance Firewall (`CONN01vC`):**
   Using `enter_core.gavish_donoho_effective_rank` (effective rank $= 2$ across 54 GTEx tissues) and partial Spearman correlation controlling for MitoCarta OXPHOS background:
   - **Surviving edges (5/8):** `NUP93↔NUP153` ($\rho_{\text{raw}} = 0.8097 \to \rho_{\text{partial}} = 0.7501, p = 6.64\times 10^{-11}$), `EIF5A↔ORAI1` ($\rho_{\text{raw}} = 0.6456 \to \rho_{\text{partial}} = 0.6912, p = 7.23\times 10^{-9}$), `EIF5A↔ODC1` ($\rho_{\text{raw}} = 0.6036 \to \rho_{\text{partial}} = 0.5459, p = 1.96\times 10^{-5}$), `DOHH↔NUP93` ($\rho_{\text{partial}} = 0.4416, p = 8.30\times 10^{-4}$), and `DOHH↔ORAI1` ($\rho_{\text{partial}} = -0.3115, p = 0.0218$).
   - **Failing edges (3/8):** `DOHH↔ODC1` ($\rho_{\text{partial}} = -0.0924, p = 0.506$), `ORAI1↔SARM1` ($\rho_{\text{partial}} = 0.0261, p = 0.851$), and `EIF5A↔DOHH` ($\rho_{\text{partial}} = -0.1553, p = 0.262$).
   - **Tissue-specificity firewall:** `DOHH` (brain/peripheral ratio `1.533`, $\tau = 0.7180$) and `NMNAT2` (ratio `19.759`, $\tau = 0.9382$) are flagged `BRAIN_ENRICHED`; all other core `LINK-19` genes are `MODERATE_SHARED`.

3. **Exact Cross-Tissue cis-eQTL Colocalization (`PP.H4 > 0.92`) and Bounded Fieller MR (`CONN01vD`):**
   Every testable cross-tissue eQTL pair (`>= 3` shared variants in GTEx v2) passed both `enter_coloc` cancellation-free exact ABF (`prior_sensitive = False`) and `enter_mr.classical.fieller_confidence_set` (`ConfidenceSetKind.BOUNDED`):

| Gene | Tissue Pair | Shared eQTLs | `PP.H3` | `PP.H4` | Lead Variant (GRCh38) | $\beta_{\text{Wald}}$ | Fieller 95% CI (`BOUNDED`) |
| :--- | :--- | :---: | :---: | :---: | :--- | :---: | :--- |
| `EIF5A` | Whole Blood ↔ Artery Aorta | 57 | 0.0050 | **0.9950** | `chr17_7304645_A_C_b38` | 2.1652 | `[1.611, 3.070]` |
| `EIF5A` | Whole Blood ↔ Brain BA9 | 48 | 0.0054 | **0.9946** | `chr17_7304645_A_C_b38` | 3.1393 | `[2.145, 4.643]` |
| `SARM1` | Whole Blood ↔ Artery Aorta | 32 | 0.0217 | **0.9783** | `chr17_28349109_C_T_b38` | 1.8895 | `BOUNDED` |
| `DHPS` | Whole Blood ↔ Artery Aorta | 36 | 0.0306 | **0.9429** | `chr19_12677648_A_T_b38` | 1.3743 | `[0.774, 2.290]` |
| `ORAI1` | Whole Blood ↔ Artery Aorta | 33 | 0.0763 | **0.9233** | `chr12_121703175_C_T_b38` | 0.8009 | `[0.454, 1.298]` |

4. **Intrinsic Polyamine/Hypusination Activation & Nuclear-Pore/SARM1 Collapse in Human PD BA9 Cortex — Contrasted Against Composition-Confounded ALS (`CONN01vE`):**
   Applying `enter_cell.donor_clustered_ols` (CR2 variance estimator) with 4-lineage cell-composition adjustment separates true cell-intrinsic biology from neuronal-loss artifacts:
   - **PD BA9 (`GSE68719`, $N = 73$):**
     - `M1_POLYAMINE`: $\beta_{\text{unadj}} = +0.2449$ ($p = 0.00156$) $\to$ $\beta_{\text{comp-adj}} = +0.2416$ ($p = 0.00996$), compositional share **1.37%** (robust intrinsic upregulation).
     - `M2_HYPUSINATION`: $\beta_{\text{unadj}} = +0.1566$ ($p = 0.221$) $\to$ $\beta_{\text{comp-adj}} = +0.2996$ ($p = 0.0368$) (unmasked after controlling for cell composition).
     - `M4_NUCLEAR_PORE`: $\beta_{\text{unadj}} = -0.1263$ ($p = 0.376$) $\to$ $\beta_{\text{comp-adj}} = -0.2679$ ($p = 0.0209$) (intrinsic nuclear-pore depletion).
     - `M5_SARM1_NAD`: $\beta_{\text{unadj}} = -0.2828$ ($p = 0.00693$) $\to$ $\beta_{\text{comp-adj}} = -0.2104$ ($p = 0.00721$), compositional share 25.6%.
     - `M8_CGR01_NMDA_AMPA`: **73.93% compositional** ($\beta_{\text{unadj}} = -0.4071, p = 0.0515 \to \beta_{\text{comp-adj}} = -0.1061, p = 0.131$).
   - **NYGC ALS Cortex (`GSE124439`, $N = 162$):** `M1_POLYAMINE` is **67.35% compositional** ($\beta_{\text{comp-adj}} = +0.0503, p = 0.808$, `composition_confounded = 1`), and `M2_HYPUSINATION` is null ($\beta_{\text{comp-adj}} = -0.0754, p = 0.734$). Only `M4_NUCLEAR_PORE` shows a consistent downward trend ($\beta_{\text{comp-adj}} = -0.4280, p = 0.081$).

---

### 2.2 Explicit Falsifications (Negative Results Preserved)

1. **`CONN01vB` (`REFUTED`): Senescence-Specific Hypusination Stalling Refuted Beyond Generic Quiescence Arrest.**
   Across `2,525` shared non-proliferation genes in `GSE227766` (Cycling, Quiescent, IR-Senescent, Etoposide-Senescent), the `EIF5A`/`DOHH` KO $\Delta\text{TE}$ signature correlates weakly with both Senescence ($\rho = 0.0962, p = 1.27\times 10^{-6}$) and Quiescence ($\rho = 0.0785, p = 7.78\times 10^{-5}$), but collapses completely on the **Senescence-minus-Quiescence contrast** ($\rho = 0.0043, p = 0.8298$; `enter_core.steiger_dependent_r_test` $p = 0.3355$). Module-level `M2_HYPUSINATION` shows modest divergence (`Sen_vs_Qui = -0.4805`), but transcriptome-wide senescence stalling is not specific to hypusination beyond cell-cycle exit.

2. **`CONN01vF` (`REFUTED`): Oral NMN Supplementation in Human Skeletal Muscle (`GSE157988`) Does Not Remodel the Polyamine-Hypusination Axis.**
   Across $N = 23$ paired Basal NMN donors using `enter_cell.paired_donor_contrast` + TOST ($\pm 0.5$ SD):
   - **Statistically null-equivalent (TOST $p < 0.05$):** `M1_POLYAMINE` ($d_z = +0.1344, p = 0.5258$, **TOST $p = 0.0467$**, collapses to `+0.0018` after removing `SAT1`), `M2_HYPUSINATION` ($d_z = -0.0967, p = 0.6475$, **TOST $p = 0.0330$**), and negative control `M6_CCT_NEGCTRL` ($d_z = -0.0784, p = 0.7106$, **TOST $p = 0.0277$**).
   - **Single-driver fragility:** `M3_SOCE_CA2` reaches nominal $p = 0.0481$ ($d_z = +0.4364$), but fails top-1 driver removal (`ORAI2` removed: $p = 0.150$).
   - **Positive control validation:** `M7_ECM_COLLAGEN_POSCTRL` robustly increases ($d_z = +0.8251, p = 0.00067$) and survives `COL1A1` removal ($p = 0.00086$), proving the assay is well-powered.
   - **Species-mismatch quarantine:** `GSE255551_rawcounts_protein_coding.txt.gz` was detected as *Rattus norvegicus* (`ENSRNOG00000046319`) and quarantined verbatim as `bot_MISS[SPECIES_MISMATCH_RAT_ENSRNOG_QUARANTINED]`.

---

## 3. Translational Tractability & Clinical Pipeline (`CONN01vG`)

- **Open Targets Platform v4 (Small-Molecule Tractable Targets — 5/10):**
  - `ODC1` (`ENSG00000115758`): **Approved Drug** (eflornithine/DFMO), Structure with Ligand, High-Quality Ligand/Pocket, Druggable Family; 506 associated diseases (top: neurodevelopmental disorder with alopecia and brain abnormalities, score `0.7395`).
  - `DHPS` (`ENSG00000095059`): Structure with Ligand, High-Quality Ligand; 172 diseases (top: neurodevelopmental disorder with seizures/speech/walking impairment, `0.6167`).
  - `ORAI1` (`ENSG00000276045`): High-Quality Ligand + 4 antibody tractability flags; 1,224 diseases (top: tubular aggregate myopathy 2, `0.7514`; combined immunodeficiency, `0.7500`).
  - `STIM1` (`ENSG00000167323`): High-Quality Ligand + 3 antibody flags; 2,326 diseases (top: tubular aggregate myopathy 1, `0.7926`).
  - `SARM1` (`ENSG00000004139`): Structure with Ligand, High-Quality Ligand; 230 diseases.
- **ClinicalTrials.gov v2 Pipeline:** `eflornithine/DFMO` (**55 trials**, Phases 1–3, e.g., `NCT04091022`, `NCT00330148`), `spermidine` (**45 trials**, e.g., `NCT04530006`, `NCT04091022`), `zegocractin/CM4620` (`ORAI1` inhibitor, **8 Phase 1/2 trials**, e.g., `NCT06374797`, `NCT04195347`), and `SARM1` (**0 trials**).
- **Pharmacovigilance Witness:** OpenFDA FAERS returned a transient HTTP `IncompleteRead` during live execution and was sealed as `bot_MISS[FAERS_ERR:IncompleteRead]` without zero-imputation.

---

## 4. Public Dataset Provenance & Verification Links

| Dataset / API | Role in CONN01 | Direct Public Access URL |
| :--- | :--- | :--- |
| **GEO `GSE132007`** | `EIF5A` / `DOHH` KO Ribo-seq (`CONN01vA`) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132007 |
| **GEO `GSE132008`** | Matched `EIF5A` / `DOHH` KO RNA-seq (`CONN01vA`) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132008 |
| **GEO `GSE227766`** | Senescence vs. Quiescence Ribo-seq + RNA-seq (`CONN01vB`) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227766 |
| **GTEx Portal API v2** | 54-tissue median TPM & 5-tissue cis-eQTL/sQTL (`CONN01vC`, `CONN01vD`) | https://gtexportal.org/api/v2/ |
| **GEO `GSE68719`** | Human PD BA9 Frontal Cortex RNA-seq (`CONN01vE`) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68719 |
| **GEO `GSE124439`** | NYGC ALS Frontal/Motor Cortex RNA-seq (`CONN01vE`) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124439 |
| **GEO `GSE157988`** | Human Skeletal Muscle NMN RCT (`CONN01vF`) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157988 |
| **Open Targets v4 GraphQL** | Target tractability & genetic disease links (`CONN01vG`) | https://api.platform.opentargets.org/api/v4/graphql |
| **ClinicalTrials.gov v2 API** | Active & completed interventional trials (`CONN01vG`) | https://clinicaltrials.gov/api/v2/studies |
| **Ensembl REST GRCh38** | Canonical transcript & poly-proline CDS lock (`CONN01v0`) | https://rest.ensembl.org/ |
| **Broad MitoCarta 3.0** | 169 OXPHOS gene firewall & backfire screen (`CONN01v0`, `CONN01vA`, `CONN01vC`) | https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways |
| **`enter-genomics` Repo** | Core statistical & genomic algorithms | https://github.com/cheungngo/enter-genomics |
| **`enter-conjectures` Repo** | `ENTER-SIS 4.4`, `ENTER-KIS 1.1`, `enter-connections` | https://github.com/cheungngo/enter-conjectures |

---

## 5. Packaged Contents & Reproducibility

All outputs are bundled in `CONN01_R1_Results.zip` and synchronized to Google Drive (`EC2026_Results`):
- **Study JSONs (`studies/CONN01v0.json` – `CONN01vH.json`):** 9 strict RFC-8259 JSON result records (no `NaN`/`Infinity`).
- **Tables (`tables/`):** `CONN01v0_gene_registry.csv`, `CONN01vA_dTE_gene_table.csv`, `CONN01vB_senescence_dTE.csv`, `CONN01vC_gtex54_median_tpm.csv`, `CONN01vD_coloc_abf.csv`.
- **Dual-Format 300-DPI Figures (`figures/`):** `fig01_CONN01vA_dTE_concordance.{png,svg}` through `fig06_CONN01vF_nmn_tost.{png,svg}` (12 files).
- **Knowledge Graph & Claims:** `CONN01_knowledge_graph.graphml` (80 nodes, 75 edges) and `CONN01_enter_connections_claims.jsonl`.
- **Integrity & Tests:** `SHA256_MANIFEST_CONN01.json` (28 files), `test_suite_conn01.py`, `pytest_normal.log` (6/6 PASS), `pytest_opt.log` (6/6 PASS).
- **Executable Notebook:** `Programme_CONN01_9Studies.ipynb` (AST-verified, Google Colab Drive mount + `EC2026_Cache` & `EC2026_Results` sync).
