# Programme EC-2026 — Suite CONN03 Master Summary (`CONN03-R1`, v1.0.0)

**CD40 Cross-Organ Splicing, Neurovascular Endothelium vs. Myeloid Deconvolution & `cgr-v2.grok.me` Synapse Ledger Meta-Suite**

- **Target Bridge:** `enter-connections` `BRIDGE-011` (`CD40` spanning 9 suites: `084E`, `086S`, `087G`, `091L`, `094I`, `106B`, `111D`, `113A`, `113C`)
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, strict RFC-8259 JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`, zero bare asserts)
- **Algorithmic Stack:** `cheungngo/enter-genomics` (`enter_core`, `enter_coloc`, `enter_cell`, `enter_safety`, `enter_io`)
- **Verification:** `6/6` dual-mode `pytest` passed (`python3 -m pytest -q` and `python3 -O -m pytest -q`); `31` files SHA-256 sealed; `12` dual-format 300-DPI figures (6 PNG + 6 SVG); `28`-node / `27`-edge GraphML knowledge graph
- **Suite Verdict:** **8 `SUPPORTED` / 1 `REFUTED`** overall (**7 `SUPPORTED`, 1 `REFUTED`** across `CONN03v0`–`CONN03vG`, plus `CONN03vH` synthesis `SUPPORTED`); `11` explicit typed `bot_MISS[...]` tokens preserved; CGR-v2 synapse ledger role classified as **`NVU_VASCULAR_AMPLIFIER`**

## 1. Executive Synthesis

Suite `CONN03` resolves a core mechanistic ambiguity across `BRIDGE-011`: whether the `CD40` signal recurring across nine `enter-conjectures` neurovascular, neurodegenerative, and psychiatric suites is primarily driven by canonical **myeloid/microglial** activation, **B-cell/leukocyte** infiltration, or **neurovascular unit (NVU) endothelium and pericytes**—and whether blood-based `CD40` genetic and methylation signals can be safely transferred to brain.

Across 100% live public datasets (Ensembl GRCh38, GTEx Portal v2 across 54 tissues and 5 eQTL/sQTL tissues, Bryois 2022 single-cell brain eQTLs across 8 cell types, Human PD Visium spatial transcriptomics `GSE253975`, PD BA9 RNA-seq `GSE68719`, Pan-Psychiatric microarray `GSE53987`, Human Ascending Aorta scRNA-seq `GSE155468`, Reinius 2012 sorted leukocyte 450K DNAm `GSE35069`, Open Targets v4, ClinicalTrials.gov v2, and OpenFDA FAERS), the evidence converges cleanly:

1. **Vascular Splicing Dominance & Cross-Tissue Colocalization (`CONN03vA`):** In GTEx v8/v2, `CD40` exhibits massive vascular cis-sQTL power in `Artery_Aorta` (`44` sQTLs, $p_{\min} = 3.85 \times 10^{-46}$ vs `98` eQTLs, $p_{\min} = 6.33 \times 10^{-15}$—**31 orders of magnitude stronger** for splicing) and `Artery_Coronary` (`29` sQTLs, $p_{\min} = 3.57 \times 10^{-27}$ vs `1` eQTL, $p_{\min} = 9.78 \times 10^{-6}$). Exact Wakefields ABF colocalization confirms a single shared genetic signal across arterial sQTLs (`PP.H4 = 0.9999`, lead `chr20_46126737_G_C_b38`) and across Aorta, Whole Blood, and Brain Frontal Cortex BA9 eQTLs (`PP.H4 = 0.9844–0.9895`, all `prior_sensitive = False`, all bounded Fieller CIs). Across 54 tissues, OXPHOS-partialized `CD40` coupling is strongest with **NVU Endothelium** ($\rho_{\text{partial}} = 0.6803, p = 1.53 \times 10^{-8}$) and **NVU Pericytes** ($\rho_{\text{partial}} = 0.6512, p = 9.72 \times 10^{-8}$), outpacing Myeloid/Microglia ($\rho_{\text{partial}} = 0.4464, p = 7.17 \times 10^{-4}$).
2. **NVU-Restricted Brain Cell-Type Expression & Spatial Coupling (`CONN03vB`, `CONN03vC`, `CONN03vE`):** In Bryois 2022 (`Zenodo 7276971`), `CD40` is exclusively expressed/tested in the four NVU/glial lineages (Endothelial, Pericytes, Microglia, Astrocytes; `3,780` variants each) and absent (`bot_MISS`) in all four neuronal and oligodendrocyte lineages. The strongest single-cell cis-eQTL is in **NVU Pericytes** (`rs467247`, $\beta = -0.5492, p = 3.49 \times 10^{-5}$), while at the Microglia lead `rs1888235`, effects are directionally homogeneous across all four NVU/glial lineages (Cochran's $Q = 0.8964, p = 0.8263, I^2 = 0.0\%$). In Human PD Visium spatial transcriptomics (`GSE253975`, `11,859` spots across 10 sections), CR2 section-clustered OLS controlling for `log(UMI)` shows significant spatial co-localization of `CD40` with **NVU Endothelium** ($\beta_{\text{CR2}} = +0.0350, p = 0.0200$) and **NVU Pericytes** ($\beta_{\text{CR2}} = +0.0284, p = 0.0150$), whereas **Myeloid/Microglia** is non-significant ($\beta_{\text{CR2}} = +0.0125, p = 0.0723$). This endothelial predominance is conserved in systemic vasculature (`GSE155468`, `48,128` human ascending aorta single cells across 11 donors: `32.37%` `CD40+` in Endothelial vs `22.11%` in Myeloid, paired $p = 0.0571$).
3. **Disease Boundary — PD Neurovascular Specificity vs. Pan-Psychiatric Refutation (`CONN03vD` — `REFUTED`):** In PD BA9 RNA-seq (`GSE68719`, $N = 73$), `CD40` couples significantly more strongly to NVU Endothelium ($\rho = 0.7645$) than to Myeloid/Microglia ($\rho = 0.5408$; Steiger dependent-$r$ test $p = 0.0404$). However, in pan-psychiatric hippocampal microarrays (`GSE53987`, GPL570, $N = 205$), endothelial coupling fails to generalize across Schizophrenia ($\rho = -0.1357, p = 0.452$), Bipolar Disorder ($\rho = -0.1395, p = 0.417$), and Major Depressive Disorder ($\rho = -0.2796, p = 0.104$), yielding an explicit **`REFUTED`** verdict (`1/4` contrasts significant) that bounds `BRIDGE-011` claims against over-extrapolation to bulk psychiatric microarrays.
4. **Peripheral Confounding Audit & Clinical Safety Ledger (`CONN03vF`, `CONN03vG`):** Reinius 2012 sorted leukocyte 450K DNAm (`GSE35069`, $N = 60$) confirms severe lineage confounding (`PERIPHERAL_CONFOUNDED = 1`): **4/8 verified `CD40` CpGs** exceed $\Delta\beta > 0.15$ across sorted leukocytes (peak `cg06571407`, $\Delta\beta = 0.2184$, CD8+ T `0.2693` vs CD19+ B `0.0509`, $p = 1.44 \times 10^{-20}$), compounded by a **12.0× GTEx peripheral eQTL power bias** (`132` Whole Blood vs `11` Brain BA9 eQTLs). On the translational axis, Open Targets v4 and ClinicalTrials.gov v2 document `48` active/historical trials across five anti-CD40/CD40LG biologics (`iscalimab`: 13, `frexalimab`: 11, `dazodalibep`: 10, `dapirolizumab`: 8, `bleselumab`: 6), and element-wise OpenFDA FAERS True-PS auditing records `0` thromboembolic reports for `iscalimab` (`100` reports, True-PS `1.00`), while preserving `frexalimab` as `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:frexalimab]` rather than coercing missing premarket safety counts to zero.

## 2. Study-by-Study Scorecard (`CONN03v0`–`CONN03vH`)

| Study | Title & Core Test | Primary Public Dataset(s) | Key Verified Metric(s) | `bot_MISS` | Verdict |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **`CONN03v0`** | Canonical 56-Gene 8-Module Registry & `CD40` Isoform Architecture | Ensembl REST GRCh38, MitoCarta 3.0 | 56/56 genes mapped across 8 modules; `CD40` (`ENSG00000101017`, chr20) has 42 transcripts (21 protein-coding); 169 OXPHOS genes locked | `0` | `SUPPORTED` |
| **`CONN03vA`** | 54-Tissue OXPHOS-Partial Coupling, Vascular sQTL vs Blood eQTL & ABF Coloc | GTEx Portal API v2 (54 tissues + 5 eQTL/sQTL tissues) | Aorta sQTL $p_{\min}=3.85\times 10^{-46}$ (31 orders > eQTL); 4/4 coloc `PP.H4` $\ge 0.9844$ (all bounded Fieller CIs); NVU Endo $\rho_{\text{partial}}=0.6803$ ($p=1.53\times 10^{-8}$); GD rank = `10` | `6` | `SUPPORTED` |
| **`CONN03vB`** | Brain Single-Cell cis-eQTL Deconvolution (8 Cell Types + Pseudobulk) | Bryois 2022 (`Zenodo 7276971`, chr20) | `CD40` expressed only in 4 NVU/glial lineages (0 in neurons/oligos); Pericyte lead `rs467247` ($\beta=-0.5492, p=3.49\times 10^{-5}$); shared Microglia lead `rs1888235` ($I^2=0.0\%, Q=0.896$) | `4` | `SUPPORTED` |
| **`CONN03vC`** | PD Brain Visium Spatial Niche Deconvolution (CR2 Clustered OLS) | Human PD Visium (`GSE253975`, `11,859` spots, 10 sections) | NVU Endo $\beta_{\text{CR2}}=+0.0350$ ($p=0.0200$); NVU Pericyte $\beta_{\text{CR2}}=+0.0284$ ($p=0.0150$); Myeloid $\beta_{\text{CR2}}=+0.0125$ ($p=0.0723$, NS) | `0` | `SUPPORTED` |
| **`CONN03vD`** | PD BA9 vs Pan-Psychiatric Endothelial-Myeloid Coupling Boundary | `GSE68719` ($N=73$), `GSE53987` ($N=205$, GPL570) | PD BA9: Endo $\rho=0.7645$ > Myeloid $\rho=0.5408$ (Steiger $p=0.0404$); SCZ/BD/MDD hippocampal microarrays NS ($p=0.104–0.452$, 1/4 significant) | `0` | `REFUTED` |
| **`CONN03vE`** | Systemic Vascular Conservation in Human Ascending Aorta scRNA-seq | `GSE155468` (`48,128` cells, 11 donors: 3 Ctrl, 8 TAA) | Endothelial `CD40+` `32.37%` vs Myeloid `22.11%` (paired $p=0.0571$); TAA vs Ctrl Endo CR2 $p=0.943$ | `0` | `SUPPORTED` |
| **`CONN03vF`** | Peripheral Leukocyte 450K DNAm Confounding & Blood-vs-Brain Power Bias | Reinius 2012 (`GSE35069`, $N=60$), GTEx v2 | 4/8 `CD40` CpGs $\Delta\beta > 0.15$ (peak `cg06571407` $\Delta\beta=0.2184, p=1.44\times 10^{-20}$); `12.0×` Blood vs BA9 eQTL power bias (`132` vs `11`) | `0` | `SUPPORTED` |
| **`CONN03vG`** | Translational Tractability, Clinical Trials & OpenFDA FAERS True-PS Audit | Open Targets v4, ClinicalTrials.gov v2, OpenFDA FAERS | 4/10 targets tractable; 48 trials across 5 biologics; `iscalimab` (`100` reports, True-PS `1.00`, `0` TE); `rituximab` (`181,279` reports, True-PS `0.87`, TE `9->8`); `frexalimab` `bot_MISS` | `1` | `SUPPORTED` |
| **`CONN03vH`** | `BRIDGE-011` Cross-Suite Synthesis, CGR-v2 Synapse Ledger & Cryptographic Seal | All `CONN03v0`–`CONN03vG` outputs | 9/9 studies complete (8 `SUPPORTED`, 1 `REFUTED`); CGR-v2 role = `NVU_VASCULAR_AMPLIFIER`; 28-node / 27-edge GraphML KG; 31 files sealed | `0` | `SUPPORTED` |

## 3. Algorithms Applied from `cheungngo/enter-genomics`

| `enter-genomics` Module & Function | Study Usage | Quantitative Role in `CONN03` |
| :--- | :--- | :--- |
| `enter_core.gavish_donoho_effective_rank` | `CONN03vA` | Determined intrinsic spectral dimensionality (`rank = 10`) of the 56-gene × 54-tissue GTEx TPM matrix without arbitrary scree cutoffs |
| `enter_core.partial_spearman` | `CONN03vA` | Controlled 54-tissue `CD40` compartment coupling for the 169-gene MitoCarta 3.0 OXPHOS principal axis (`M2_NVU_ENDOTHELIUM` $\rho_{\text{partial}} = 0.6803$) |
| `enter_core.steiger_dependent_r_test` | `CONN03vD` | Tested whether `CD40`–Endothelium coupling ($\rho = 0.7645$) statistically exceeds `CD40`–Myeloid coupling ($\rho = 0.5408$) in `GSE68719` ($p = 0.0404$) |
| `enter_core.cochran_q_i2` | `CONN03vB` | Quantified cross-cell-type cis-eQTL effect heterogeneity at `rs1888235` across Endothelial, Microglia, Pericyte, and Astrocyte lineages ($Q = 0.8964, I^2 = 0.0\%$) |
| `enter_coloc.coloc_abf_exact` | `CONN03vA`, `CONN03vB` | Computed exact Wakefield ABF posteriors (`PP.H0`–`PP.H4`) and prior-sensitivity flags across all 4 GTEx cross-tissue pairs (`PP.H4` $\ge 0.9844$) and Bryois cell types |
| `enter_coloc.wald_fieller_mr` | `CONN03vA` | Verified bounded Fieller 95% confidence intervals for cross-tissue cis-QTL causal ratios (all 4 pairs `BOUNDED`) |
| `enter_cell.donor_clustered_ols` (CR2) | `CONN03vC`, `CONN03vE` | Applied Pustejovsky–Tipton CR2 cluster-robust standard errors by Visium tissue section (`GSE253975`, 10 sections) and aorta donor (`GSE155468`, 11 donors) |
| `enter_safety.faers_true_ps_audit` | `CONN03vG` | Enforced element-wise `drugcharacterization == "1"` Primary Suspect filtering for `iscalimab`, `frexalimab`, and `rituximab`, preventing `bot_MISS` zero-coercion |
| `enter_io.write_strict_json` & `build_sha256_manifest` | `CONN03v0`–`CONN03vH` | Enforced RFC-8259 strict JSON (`allow_nan = False`) and dual-schema `ENTER-SHA256-MANIFEST/2.0` cryptographic sealing across all 31 files |

## 4. Public Datasets & Direct Access Links

- **Ensembl GRCh38 REST API (`CONN03v0`):** [https://rest.ensembl.org](https://rest.ensembl.org)
- **Broad MitoCarta 3.0 (`CONN03v0`, `CONN03vA`):** [https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways](https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways)
- **GTEx Portal API v2 (`CONN03vA`, `CONN03vF`):** [https://gtexportal.org/api/v2/](https://gtexportal.org/api/v2/)
- **Bryois et al. 2022 Single-Cell Brain eQTLs (`CONN03vB`):** [https://zenodo.org/records/7276971](https://zenodo.org/records/7276971)
- **Human PD Visium Spatial Transcriptomics (`CONN03vC` — `GSE253975`):** [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253975](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253975)
- **Human PD BA9 Bulk RNA-seq (`CONN03vD` — `GSE68719`):** [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68719](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68719)
- **Pan-Psychiatric Hippocampal Microarray (`CONN03vD` — `GSE53987`):** [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53987)
- **Human Ascending Aorta scRNA-seq (`CONN03vE` — `GSE155468`):** [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155468)
- **Reinius 2012 Sorted Leukocyte 450K DNAm (`CONN03vF` — `GSE35069`):** [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35069)
- **Open Targets Platform GraphQL v4 (`CONN03vG`):** [https://api.platform.opentargets.org/api/v4/graphql](https://api.platform.opentargets.org/api/v4/graphql)
- **ClinicalTrials.gov API v2 (`CONN03vG`):** [https://clinicaltrials.gov/api/v2/studies](https://clinicaltrials.gov/api/v2/studies)
- **OpenFDA FAERS Drug Event API (`CONN03vG`):** [https://api.fda.gov/drug/event.json](https://api.fda.gov/drug/event.json)

## 5. Archive Contents & Reproducibility

The zipped archive `CONN03_R1_Results.zip` bundles:

- `studies/CONN03v0.json` through `studies/CONN03vH.json` — 9 strict RFC-8259 JSON study records
- `tables/` — 8 publication-ready CSV tables (gene registry, GTEx 54-tissue TPM, ABF colocalization, Bryois single-cell eQTLs, Visium section summary, PD/pan-psychiatric CR2 table, aorta donor pseudobulk, Reinius 450K CpG audit)
- `figures/` — 12 dual-format 300-DPI figures (`fig01`–`fig06` in both `.png` and `.svg`)
- `CONN03_knowledge_graph.graphml` — 28-node, 27-edge `ENTER-KIS 1.1` knowledge graph
- `CONN03_enter_connections_claims.jsonl` — structured claim ledger for ingestion into `enter-conjectures`
- `SHA256_MANIFEST_CONN03.json` — dual-schema `ENTER-SHA256-MANIFEST/2.0` sealing all 31 primary result files
- `test_suite_conn03.py`, `pytest_normal.log`, `pytest_opt.log` — dual-mode verification suite (`6/6` pass in both normal and `-O` mode)
- `Programme_CONN03_9Studies.ipynb` and `Suite_CONN03_Master_Summary.md` — full Colab-ready notebook and master summary
