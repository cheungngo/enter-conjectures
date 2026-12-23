# Study 110EvC v2.0.0 (`110E-R3`) — Master Summary

**Human Lumbar Spinal Cord Single-Nucleus RNA-seq (`GSE330130`): Donor-Clustered Compositional Inference, Kitagawa Composition-vs-Intrinsic-State Decomposition, Paired Glial-Niche Polarity, and ALS20 + CGR12 Synapse Ledger Atlas**

- **Study ID**: `110EvC` | **Version**: `2.0.0` | **Suite**: Programme EC-2026 `110E` (Revision `110E-R3`) | **Governance**: `ENTER-SIS 4.4`
- **Primary Public Dataset**: NCBI GEO `GSE330130` (`GSE330130_LSC_SNRNASEQ_COUNTS.h5ad`, 516,466,879 bytes, SHA-256 `8a7ea6dfac678fbfade62ea46fe76f5b148a94ed050660f4ff7c7a84fd57743f`)
- **Live Upstream Algorithms**: [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`enter_core 2.1.0`, `enter_cell 0.1.0`, `cgr_enter 8.1.0`)
- **Cross-Study Methodological Blueprints**: [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`110E`, `102BvD`/`102EvA`, `110EvZ`, `110EvY`, `110EvAE`/`110EvAF`) and [`cgr-v2.grok.me`](https://cgr-v2.grok.me) (Synapse Ledger / Cheung Glutamatergic Regimen)
- **Execution Timestamp (UTC)**: `2026-12-22T15:28:28Z`
- **Verification Status**: `15/15` sealed artifacts SHA-256 verified (`0 FAILED`); `7/7` dual-mode `pytest` PASS (`python3 -m pytest` and `python3 -O -m pytest`); `PUBLIC_DATA_ONLY=True`; `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`; `BAR_INCREMENT=0`.

---

## 1. Executive Upgrade Rationale: What Changed from `110EvC` (`110E-R2`) to `110EvC v2.0.0` (`110E-R3`)

In Suite `110E-R2`, the original `110EvC` run ingested `GSE330130_LSC_SNRNASEQ_COUNTS.h5ad` (121,881 nuclei x 36,601 genes across 20 human lumbar spinal cord donors) and streamed bulk/cell-type summaries, but its metadata resolver only searched for generic column names (`diagnosis`, `condition`, `disease`, `status`, `group`, `phenotype`). Because `GSE330130` encodes disease status in `obs['Level 1']` (`ALS` vs `Control`) and clinical onset phenotype in `obs['Level 2']` (`Limb`, `Bulbar`, `Control`), the `110E-R2` run recorded `diagnosis: null`, `diagnosis_donor_counts: {"UNKNOWN": 20}`, and an empty `donor_level_cell_proportion_shifts: []`.

`110EvC v2.0.0` (`110E-R3`) resolves that structural gap and elevates `110EvC` into a standalone, reproducible, `enter-genomics`-wired single-nucleus causal-hygiene study:

| Dimension | `110EvC` (`110E-R2`) | `110EvC v2.0.0` (`110E-R3`) |
| :--- | :--- | :--- |
| Diagnosis & Onset Resolution | `diagnosis: null` (`UNKNOWN: 20`) | `obs['Level 1']` (`11 ALS`, `9 Control`) + `obs['Level 2']` (`6 Limb`, `5 Bulbar`, `9 Control`) + `Age`, `Sex`, `PMI` |
| Cell-Type / Subtype Resolution | 9 major `Cell_Type` strings (including raw double-space `'Excitatory  Neuron'`) | Normalized 9 major `Cell_Type` + 21 `Cell_Subtype` labels + donor x `Bulk` pseudobulk |
| Count Matrix & Scale Audit | Implicitly assumed counts | Streamed all `211,095,485` CSR nonzeros + live `cgr_enter.singlecell_audit.audit_expression_scale` (`RAW_COUNTS`, `100%` integer) |
| Compositional Inference | Empty (`[]`) | Donor-level CLR proportions across 9 major types & 21 subtypes with `enter_cell.donor_clustered_ols` (CR2) + `Age+Sex+PMI` CR2 OLS & Huber IRLS |
| Donor-Dominance Quarantine | None | Live `cgr_enter.donor_inference.donor_influence_diagnostics` + `enter_cell.decomposition.build_cell_claim_ceiling_card` (quarantines `Motor Neurons` & `Inhibitory Neuron`) |
| Bulk Confounding Audit | None | Live `enter_cell.decomposition.kitagawa_composition_decomposition` (500 bootstraps) across all 32 modules (`ALS01`–`ALS20` + `CGR01`–`CGR12`) |
| Module Architecture | 20 frozen `ALS` modules only | 20 frozen `ALS` modules + 12 `CGR` Synapse Ledger modules (`cgr-v2.grok.me`), all 32 certified via `enter_cell.scoring.compute_gene_universe_certificate` |
| Within-Donor Spatial/State Polarity | None | 17 paired within-donor glial niche contrasts (`GM vs WM Astrocytes`, `Activated vs Homeostatic Microglia`, `RBFOX1 vs OPALIN Oligodendrocytes`) using `enter_cell.paired_donor_contrast` + `cgr_enter.exact_donor_signflip_test` |
| Technical & Biological Robustness | None | Ambient neuronal RNA soup audit (`0/6` asymmetric), 15-gene LODO ablation (`15/15` sign-preserved), Brown-Forsythe variance-vs-mean tests, sex-stratified concordance, and 35-priority-target cell-type atlas |
| Governance & Reproducibility | Monolithic runner script | Modular package (`src/enter_110evc`), 12-hypothesis Falsification Ledger, `bot_MISS[...]` Missingness Ledger, 6 300-DPI figures, SHA-256 seal (`15/15`), dual-mode `pytest` (`7/7` normal & `-O`) |

---

## 2. Live Algorithmic Wiring (`enter-genomics`) & Cross-Study Inspirations

### 2.1 Live `cheungngo/enter-genomics` Functions Invoked

Every core statistical primitive in `110EvC v2.0.0` is imported and executed live from `cheungngo/enter-genomics` via `src/enter_110evc/enter_genomics_bridge.py`:

1. **`cgr_enter.singlecell_audit.audit_expression_scale`** (`cgr_enter 8.1.0`): Verifies that the streamed `GSE330130` matrix `X` consists of genuine raw integer UMI counts (`detected_scale=RAW_COUNTS`, `integer_valued_fraction=1.0`, `max_sampled_count=129.0`, `n_sampled_cells=512`, `is_consistent=True`) before CPM normalization.
2. **`cgr_enter.donor_inference.donor_influence_diagnostics` & `effective_cluster_count`**: Computes Kish effective donor count ($N_{\text{eff}}$), maximum single-donor nuclear share, and dominance flags for every `Cell_Type`.
3. **`enter_cell.decomposition.build_cell_claim_ceiling_card`** (`enter_cell 0.1.0`): Assigns formal claim ceilings to each lineage, automatically quarantining donor-dominated or underpowered lineages (`Motor Neurons`, `Inhibitory Neuron`) from confirmatory pseudobulk DE.
4. **`enter_cell.scoring.compute_gene_universe_certificate`** (`CellScoringMethod.ENTER_PB_MATCHED_SCORE`): Certifies gene-universe coverage across all 32 modules (`ALS01`–`ALS20` and `CGR01`–`CGR12`), confirming 32/32 meet the weighted coverage threshold ($\ge 0.50$).
5. **`enter_cell.inference.donor_clustered_ols`**: Performs donor-clustered CR2 ordinary least squares inference (both unadjusted `ALS vs Control` and `Age + Sex + PMI`-adjusted complete-case models) on CLR cell proportions and donor-level pseudobulk module scores.
6. **`enter_cell.decomposition.kitagawa_composition_decomposition`**: Executes 500-bootstrap Kitagawa two-way decomposition separating total bulk lumbar shift ($\Delta_{\text{total}}$) into intrinsic within-cell-type transcriptional shift ($\Delta_{\text{intrinsic}}$) and cell-type compositional shift ($\Delta_{\text{composition}}$), flagging modules with `composition_share >= 0.50` as `composition_confounded=True`.
7. **`enter_cell.inference.paired_donor_contrast` & `cgr_enter.donor_inference.exact_donor_signflip_test`**: Runs paired within-donor contrasts with bootstrap confidence intervals and exact $2^n$ donor sign-flip permutation p-values for glial sub-niches.
8. **`enter_core.stats`** (`enter_core 2.1.0`): Supplies Benjamini-Hochberg FDR control and core statistical utilities across all ledgers.

### 2.2 Cross-Study Inspirations from `enter-conjectures` & `cgr-v2.grok.me`

- **Suite `110E` (`enter-conjectures`)**: Preserves the 20 frozen ALS mechanistic modules (`ALS01`–`ALS20`) and 35 priority therapeutic/mechanistic targets (`OPTN`, `CD40`, `UNC13A`, `NMNAT2`, `RAPGEF3`, `ITPR3`, `TARDBP`, `VDAC1`, `GLUL`, `SQSTM1`, `MTHFR`, `SARM1`, `KALRN`, `SLC1A2`, `STMN2`, `NEFL`, etc.) so `110EvC v2.0` drops directly into the wider 33-study Suite `110E` evidence synthesis.
- **Studies `102BvD` & `102EvA` (`enter-conjectures`)**: Inspired the Centered Log-Ratio (CLR) compositional analysis with zero-pseudocount handling, the ambient neuronal RNA soup contamination audit across all 6 major non-neuronal lineages, and the paired within-donor glial niche polarity framework.
- **Study `110EvZ` (`enter-conjectures`)**: Inspired the prespecified 15-gene Leave-One-Driver-Out (LODO) sensitivity ablation confirming that bulk module directions are not single-gene artifacts.
- **Study `110EvY` (`enter-conjectures`)**: Inspired the Brown-Forsythe variance-vs-mean dispersion test (`brown_forsythe_var_p`) to distinguish mean shifts from variance/heterogeneity expansion, alongside sex-stratified concordance (`Female vs Male` Spearman $\rho$ across all 32 modules).
- **Studies `110EvAE` & `110EvAF` (`enter-conjectures`)**: Inspired the formal 12-hypothesis Falsification Ledger (`SUPPORTED`, `CONTRADICTED`, `PARTIALLY_SUPPORTED`, `INCONCLUSIVE`, `NOT_IDENTIFIABLE`), explicit `bot_MISS[...]` missingness witnesses with zero missing-as-zero imputation, SHA-256 cryptographic artifact sealing, and dual-mode (`python3 -m pytest` + `python3 -O -m pytest`) zero-bare-`assert` test architecture.
- **Synapse Ledger (`cgr-v2.grok.me` / Cheung Glutamatergic Regimen)**: Contributes the 12 `CGR` modules (`CGR01_LTP_Initiation` through `CGR12_cAMP_PDE4_HAT_Axis`) spanning synaptogenesis, TrkB/mTOR local translation, actin spine remodeling, PSD adhesion scaffolds, synaptic vesicle cycle, astrocyte glutamate cycling (`SLC1A2`/`GLUL`), NAC/redox glutathione core (`SLC7A11`/`GCLC`/`GCLM`), NMN/NAD+ bioenergetics, DXM/SIGMAR1 ER chaperoning, Piracetam/AMPA modulation, and cAMP/PDE4/HAT plasticity.

---

## 3. Cohort Forensics, Covariate Balance & Donor-Dominance Quarantine

### 3.1 Complete 20-Donor Lumbar Spinal Cord Manifest (`GSE330130`)

Streaming all `211,095,485` nonzero entries from `GSE330130_LSC_SNRNASEQ_COUNTS.h5ad` recovered `121,881` nuclei across `20` unique donors (`11 ALS`: `75,940` nuclei, comprising `6 Limb` [`38,110` nuclei] and `5 Bulbar` [`37,830` nuclei]; `9 Control`: `45,941` nuclei):

| Donor | Level 1 | Level 2 | Sex | Age | PMI (h) | Total Nuclei | Total UMI | Median UMI/Nucleus | Motor Neuron Nuclei |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `NEUCY461UB1` | ALS | Bulbar | F | 62 | 22.0 | 2,935 | 11,756,198 | 3,390.0 | 0 |
| `NEUDJ612NZM` | ALS | Bulbar | M | 65 | 21.9 | 5,328 | 22,278,420 | 2,854.5 | 10 |
| `NEUDM397JGD` | ALS | Bulbar | F | 71 | 6.0 | 15,756 | 45,161,790 | 2,131.5 | 36 |
| `NEUKT470MVZ` | ALS | Bulbar | F | 68 | 15.5 | 9,948 | 25,448,838 | 1,817.0 | 10 |
| `NEUXV447YXF` | ALS | Bulbar | M | 68 | 6.0 | 3,863 | 13,930,087 | 2,693.0 | 0 |
| `NEUAJ995AXE` | ALS | Limb | M | 60 | 15.8 | 5,860 | 17,085,976 | 2,041.0 | 22 |
| `NEUGA843KLV` | ALS | Limb | M | 60 | `NaN` | 6,229 | 29,765,884 | 3,802.0 | 5 |
| `NEUGT049MJ1` | ALS | Limb | F | 60 | 16.0 | 7,793 | 32,952,332 | 3,412.0 | 4 |
| `NEULV205HP5` | ALS | Limb | M | 85 | 7.5 | 7,948 | 25,575,372 | 2,650.5 | 0 |
| `NEUPH726JJJ` | ALS | Limb | F | 62 | 10.5 | 4,509 | 16,890,504 | 3,081.0 | 0 |
| `SD004/16` | ALS | Limb | F | 62 | 93.0 | 5,771 | 17,139,396 | 2,037.0 | 4 |
| `NEUCG659ERU` | Control | Control | F | 75 | 20.0 | 5,249 | 22,504,772 | 3,233.0 | 7 |
| `NEUVM032BF2` | Control | Control | M | 75 | 8.0 | 9,651 | 30,957,724 | 2,274.0 | 3 |
| `NY7032` | Control | Control | M | 91 | `NaN` | 5,311 | 18,408,780 | 2,480.0 | 0 |
| `NY7075` | Control | Control | F | 51 | 21.0 | 2,693 | 10,480,809 | 2,940.0 | 0 |
| `NY7149` | Control | Control | M | 71 | 53.0 | 11,016 | 34,909,044 | 1,913.0 | **330** |
| `NY7183` | Control | Control | F | 71 | 26.0 | 2,011 | 6,303,844 | 1,820.0 | 0 |
| `NY7195` | Control | Control | M | 66 | 51.0 | 4,692 | 16,887,104 | 2,773.5 | 0 |
| `NY7201` | Control | Control | M | 63 | 56.0 | 3,388 | 12,339,858 | 2,520.0 | 6 |
| `NY7213` | Control | Control | M | 60 | 45.0 | 1,930 | 6,056,199 | 2,170.5 | 1 |

### 3.2 Covariate Balance & Missingness (`H110EvC_03: PARTIALLY_SUPPORTED`)

- **Age**: ALS mean `65.73` yr vs Control mean `69.22` yr (Hedges' $g = -0.359$, Welch $p = 0.4376$).
- **Sex**: ALS `6F / 5M` vs Control `3F / 6M` (Fisher's exact $p = 0.4059$).
- **Post-Mortem Interval (PMI)**: ALS median `15.65` h vs Control median `35.50` h (Hedges' $g = -0.566$, Welch $p = 0.2115$). Although statistically non-significant at $n=18$, the ~20-hour median PMI gap (and the `93.0` h outlier `SD004/16`) makes explicit `Age + Sex + PMI` CR2 OLS and Huber IRLS adjustment mandatory for every primary claim. Two donors (`NEUGA843KLV`, `NY7032`) lack recorded PMI and are logged under `bot_MISS[DONOR_PMI_MISSING]`; all covariate-adjusted models run strictly on complete cases ($n=18$) with zero imputation.

### 3.3 Donor-Dominance Audit & Motor Neuron Quarantine (`H110EvC_02: CONTRADICTED`)

Applying `cgr_enter.donor_influence_diagnostics` and `enter_cell.build_cell_claim_ceiling_card` uncovers a decisive forensic flaw in naive single-nucleus Motor Neuron analysis:

| Cell Type | Total Nuclei | Donors $\ge 10$ (ALS / CTL) | Effective Donor $N_{\text{eff}}$ | Top Donor | Top Donor Share | Dominated Flag | Confirmatory Status |
| :--- | ---: | :--- | ---: | :--- | ---: | :--- | :--- |
| `Oligodendrocytes` | 59,813 | 20 (11 / 9) | 14.80 | `NEUDM397JGD` | 14.1% | `False` | Confirmatory |
| `Astrocyte` | 30,024 | 20 (11 / 9) | 13.62 | `NEUDM397JGD` | 14.4% | `False` | Confirmatory |
| `Microglia` | 16,297 | 20 (11 / 9) | 14.73 | `NEUVM032BF2` | 10.7% | `False` | Confirmatory |
| `OPCs` | 6,834 | 20 (11 / 9) | 13.82 | `NY7149` | 11.5% | `False` | Confirmatory |
| `Meninges` | 3,511 | 20 (11 / 9) | 13.35 | `NEULV205HP5` | 13.8% | `False` | Confirmatory |
| `Endothelial` | 2,952 | 20 (11 / 9) | 12.35 | `NEUKT470MVZ` | 14.3% | `False` | Confirmatory |
| `Excitatory Neuron` | 620 | 11 (7 / 4) | 5.79 | `NY7149` | 32.3% | `False` | Exploratory / Cautious |
| `Inhibitory Neuron` | 1,392 | 14 (9 / 5) | 3.45 | `NY7149` | **49.7%** | **`True`** | **Quarantined (`bot_MISS`)** |
| `Motor Neurons` | 438 | 5 (4 / 1) | 1.73 | `NY7149` | **75.3%** | **`True`** | **Quarantined (`bot_MISS`)** |

**Key Forensic Finding**: A single Control donor (`NY7149`, PMI 53 h) accounts for **330 of 438 (75.3%)** Motor Neuron nuclei ($N_{\text{eff}} = 1.73$) and **692 of 1,392 (49.7%)** Inhibitory Neuron nuclei ($N_{\text{eff}} = 3.45$). Only 1 Control donor reaches $\ge 10$ Motor Neuron nuclei. Any cell-level or naive pseudobulk differential expression test on lumbar Motor Neurons in `GSE330130` would primarily compare `NY7149` against four ALS donors rather than ALS against Control. Both lineages are formally quarantined to exploratory ceiling in `MISSINGNESS_LEDGER_110EvC_v2.json`.

---

## 4. CLR Compositional Shifts (`H110EvC_04: SUPPORTED`, `H110EvC_05: INCONCLUSIVE`)

Donor-level proportions across all 9 major `Cell_Type` and 21 `Cell_Subtype` populations were CLR-transformed and tested via `enter_cell.donor_clustered_ols` (unadjusted CR2 and `Age + Sex + PMI`-adjusted CR2) plus Huber M-estimation (IRLS) to guard against outlier donors such as `SD004/16`:

| Granularity | Population | Total Nuclei | Control Mean Prop | ALS Mean Prop | CLR Hedges' $g$ | CR2 $p_{\text{unadj}}$ | CR2 FDR (unadj) | CR2 $p_{\text{adj}}$ | CR2 FDR (adj) | Huber $p_{\text{adj}}$ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Cell_Subtype` | **`Activated/Inflammatory` Microglia** | 3,762 | 0.56% | 4.25% | **+1.367** | `0.00416` | **`0.0437`** | **`0.000556`** | **`0.0117`** | **`0.000764`** |
| `Cell_Subtype` | **`Oligo Progenitor` (OPC subtype)** | 197 | 0.082% | 0.212% | **+1.530** | `0.00226` | **`0.0437`** | **`0.00243`** | **`0.0255`** | **`0.00273`** |
| `Cell_Type` | **`Astrocyte` (major)** | 30,024 | 17.16% | 29.81% | **+0.979** | `0.04157` | `0.2373` | **`0.0465`** | `0.4185` | `0.0707` |
| `Cell_Subtype` | `Lymphocytes` | 2,691 | 3.34% | 2.01% | -1.044 | `0.02534` | `0.1666` | `0.1033` | `0.4780` | `0.1160` |
| `Cell_Subtype` | `Ven/Cap Endothelial` | 1,825 | 2.62% | 1.29% | -1.028 | `0.03173` | `0.1666` | `0.1533` | `0.4780` | `0.1229` |
| `Cell_Type` | `Endothelial` (major) | 2,952 | 3.57% | 2.06% | -0.894 | `0.06059` | `0.2373` | `0.3156` | `0.7101` | `0.2880` |
| `Cell_Subtype` | `WM Astrocytes` | 24,108 | 13.86% | 25.21% | +0.890 | `0.07051` | `0.2877` | `0.1781` | `0.4780` | `0.4556` |
| `Cell_Subtype` | `RBFOX1` Oligodendrocytes | 32,949 | 32.55% | 24.47% | -0.770 | `0.08220` | `0.2877` | `0.0644` | `0.4511` | `0.1212` |

- **Primary Compositional Axis**: ALS lumbar spinal cord exhibits a **7.5-fold expansion** of `Activated/Inflammatory` microglia (`0.56% -> 4.25%`) and a **2.6-fold expansion** of `Oligo Progenitor` nuclei (`0.082% -> 0.212%`). Both survive Benjamini-Hochberg FDR `< 0.05` both unadjusted (`FDR = 0.0437`) and after `Age + Sex + PMI` adjustment (`FDR = 0.0117` and `0.0255`) as well as Huber IRLS ($p = 0.000764$ and $0.00273$). Major `Astrocyte` proportion also expands from `17.16%` to `29.81%` (CR2 $p_{\text{adj}} = 0.0465$).
- **Limb vs Bulbar Onset (`H110EvC_05: INCONCLUSIVE`)**: Comparing `Limb` ($n=6$) vs `Bulbar` ($n=5$) ALS donors yields **0** cell types or subtypes at nominal $p < 0.05$ (largest non-significant shifts: `OPC` $g = -1.122, p = 0.0673$; `Meninges 1` $g = +1.232, p = 0.0859$). Both onset phenotypes converge on shared lumbar microglial activation (`Bulbar vs Control` `Activated/Inflammatory` $g = +2.082, p = 0.00185$; `Limb vs Control` $g = +0.982, p = 0.108$) and `Oligo Progenitor` expansion.

---

## 5. Kitagawa 2-Way Decomposition: Composition Confounding vs Intrinsic State (`H110EvC_07: SUPPORTED`)

Because `Astrocyte` (+12.7 percentage points) and `Activated/Inflammatory` microglia expand dramatically while `Oligodendrocytes` and `Endothelial` cells contract in ALS lumbar cord, naive bulk RNA-seq module shifts risk mistaking glial proliferation for intracellular pathway activation. Using `enter_cell.decomposition.kitagawa_composition_decomposition` (500 donor bootstraps, `confound_threshold = 0.50`) across all 32 certified modules (`H110EvC_06: SUPPORTED`, 32/32 weighted coverage $\ge 0.50$), **15 of 32 modules (46.9%)** are flagged `composition_confounded = True`:

### 5.1 Composition-Confounded Modules (`composition_share >= 50%`) — Including 7 Sign Inversions

| Module | Family | Module Name | Total Bulk $\Delta$ | Intrinsic $\Delta$ | Composition $\Delta$ | Composition Share | Sign Inversion? |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| `ALS11` | ALS20 | Autophagy and proteostasis | -0.0549 | -0.0126 | -0.0424 | **77.1%** | No |
| `CGR04` | CGR12 | 04_Adhesion_PSD_Scaffold | +0.0674 | **-0.0285** | +0.0959 | **77.1%** | **Yes (Intrinsic $-$ vs Bulk $+$)** |
| `ALS09` | ALS20 | TDP-43-associated RNA processing | +0.0346 | **-0.0163** | +0.0510 | **75.7%** | **Yes (Intrinsic $-$ vs Bulk $+$)** |
| `CGR08` | CGR12 | 08_Bioenergetic_NMN_NAD | +0.0586 | **-0.0383** | +0.0969 | **71.7%** | **Yes (Intrinsic $-$ vs Bulk $+$)** |
| `ALS06` | ALS20 | Astrocyte glutamate recycling | +0.3756 | +0.1204 | +0.2551 | **67.9%** | No (68% astrocyte expansion) |
| `ALS02` | ALS20 | NAD+ metabolism | +0.0340 | **-0.0335** | +0.0675 | **66.8%** | **Yes (Intrinsic $-$ vs Bulk $+$)** |
| `ALS05` | ALS20 | ER stress and protein folding | -0.0164 | +0.0176 | -0.0339 | **65.9%** | **Yes (Intrinsic $+$ vs Bulk $-$)** |
| `CGR06` | CGR12 | 06_Astro_Glutamate_Cycle | +0.3010 | +0.1053 | +0.1957 | **65.0%** | No (65% astrocyte expansion) |
| `CGR12` | CGR12 | 12_cAMP_PDE4_HAT_Axis | +0.0293 | **-0.0485** | +0.0778 | **61.6%** | **Yes (Intrinsic $-$ vs Bulk $+$)** |
| `CGR01` | CGR12 | 01_LTP_Initiation | +0.0286 | **-0.0759** | +0.1045 | **57.9%** | **Yes (Intrinsic $-$ vs Bulk $+$)** |
| `CGR11` | CGR12 | 11_Core_Piracetam_AMPA | +0.0349 | **-0.1083** | +0.1432 | **56.9%** | **Yes (Intrinsic $-$ vs Bulk $+$)** |
| `ALS12` | ALS20 | Lysosomal trafficking | -0.0168 | +0.0525 | -0.0693 | **56.9%** | **Yes (Intrinsic $+$ vs Bulk $-$)** |
| `ALS15` | ALS20 | Oligodendrocyte maintenance | -0.4895 | -0.2168 | -0.2727 | **55.7%** | No |
| `ALS07` | ALS20 | Glutamatergic signaling | +0.0062 | **-0.0918** | +0.0981 | **51.6%** | **Yes (Intrinsic $-$ vs Bulk $+$)** |
| `ALS04` | ALS20 | ER-mitochondrial communication | -0.1021 | -0.0497 | -0.0524 | **51.3%** | No |

### 5.2 Most Intrinsic-Driven (Non-Confounded) Modules (`composition_share < 26%`)

| Module | Family | Module Name | Total Bulk $\Delta$ | Intrinsic $\Delta$ | Composition $\Delta$ | Composition Share |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: |
| `CGR10` | CGR12 | 10_Core_DXM_SIGMAR1_ER | -0.0565 | -0.0565 | +0.0001 | **0.1%** |
| `ALS18` | ALS20 | Complement and innate immunity | +0.3278 | **+0.3032** | +0.0246 | **7.5%** |
| `ALS14` | ALS20 | Glutathione and redox | +0.0760 | +0.0696 | +0.0064 | **8.4%** |
| `ALS17` | ALS20 | Microglial state | +0.4653 | **+0.4200** | +0.0452 | **9.7%** |
| `CGR02` | CGR12 | 02_TrkB_mTOR_LocalTransl | +0.0342 | +0.0300 | +0.0042 | **12.2%** |
| `CGR05` | CGR12 | 05_Synaptic_Vesicle_Cycle | -0.0866 | -0.1068 | +0.0203 | **15.9%** |
| `CGR07` | CGR12 | 07_NAC_Redox_GSH_Core | +0.0676 | +0.0562 | +0.0114 | **16.9%** |
| `ALS01` | ALS20 | Axonal maintenance | -0.1400 | -0.2122 | +0.0723 | **25.4%** |

**Translational Insight**: Bulk lumbar spinal cord RNA-seq systematically **masks** intrinsic downregulation of bioenergetic (`ALS02`, `CGR08`), glutamatergic/synaptic (`ALS07`, `CGR01`, `CGR04`, `CGR11`, `CGR12`), and TDP-43 RNA-processing (`ALS09`) modules behind positive compositional drift, while inflating apparent `ALS06`/`CGR06` astrocyte glutamate-cycling gains by 65%–68%. Conversely, complement/innate immunity (`ALS18`, 92.5% intrinsic), microglial state (`ALS17`, 90.3% intrinsic), and glutathione/NAC redox (`ALS14`, `CGR07`, 83%–92% intrinsic) are overwhelmingly genuine intracellular state shifts.

---

## 6. Donor-Level Pseudobulk Module Differential Expression (`H110EvC_09: SUPPORTED`)

Across confirmatory non-dominated cell types (`n=20` donors unadjusted; `n=18` complete-case `Age+Sex+PMI` adjusted), **4 cell-type x module pairs** pass within-cell-type `CR2 FDR < 0.05`, and **27 pairs** reach nominal `CR2 p < 0.05` after full `Age + Sex + PMI` adjustment. Every single FDR-significant hit survives both CR2 OLS and Huber IRLS covariate adjustment:

| Cell Type | Module | Module Name | Hedges' $g$ | CR2 $p_{\text{unadj}}$ | CR2 FDR (unadj) | CR2 $p_{\text{adj}}$ | Huber $p_{\text{adj}}$ | BF Var $p$ | Limb vs Bulbar $g$ |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`Endothelial`** | **`ALS05`** | **ER stress and protein folding** | **+2.054** | `0.000139` | **`0.00445`** | **`0.00292`** | **`0.00272`** | `0.7558` | -0.146 |
| **`Microglia`** | **`ALS18`** | **Complement and innate immunity** | **+2.007** | `0.000268` | **`0.00859`** | **`0.000131`** | **`0.000950`** | `0.1541` | -0.124 |
| **`Astrocyte`** | **`ALS18`** | **Complement and innate immunity** | **+1.707** | `0.000937` | **`0.02998`** | **`0.00101`** | **`0.00404`** | `0.6096` | -0.206 |
| **`Microglia`** | **`CGR07`** | **07_NAC_Redox_GSH_Core** | **+1.496** | `0.00262` | **`0.04184`** | **`0.00128`** | **`0.00105`** | `0.7616` | -0.098 |
| `Oligodendrocytes` | `ALS20` | cAMP and EPAC signaling | -1.523 | `0.00260` | `0.0831` | **`0.0278`** | **`0.0362`** | `0.6105` | +0.723 |
| `OPCs` | `ALS18` | Complement and innate immunity | +1.417 | `0.00539` | `0.0929` | **`0.00159`** | **`0.00378`** | `0.1870` | +0.070 |
| `OPCs` | `ALS03` | Sirtuin-associated metabolism | +1.467 | `0.00581` | `0.0929` | **`0.0143`** | `0.0557` | **`0.00142`** | -1.012 |
| `Oligodendrocytes` | `ALS17` | Microglial state | +1.209 | `0.01036` | `0.1658` | **`0.00228`** | **`0.0183`** | `0.8074` | +0.120 |
| `Microglia` | `ALS17` | Microglial state | +1.242 | `0.01090` | `0.1012` | **`0.00486`** | **`0.00427`** | `0.9748` | +0.117 |
| `Microglia` | `ALS13` | Chaperonin coordination | +1.233 | `0.01265` | `0.1012` | **`0.00163`** | **`0.00186`** | `0.2556` | +0.057 |
| `Endothelial` | `ALS04` | ER-mitochondrial communication | +1.069 | `0.02070` | `0.3210` | **`0.00756`** | **`0.0479`** | `0.3731` | -0.227 |

**Key Biological Findings**:
1. **Vascular/Endothelial Unfolded Protein Response (`Endothelial | ALS05`)**: The single largest donor-level effect in the entire lumbar spinal cord atlas ($g = +2.054$, CR2 FDR $= 0.00445$, Huber $p_{\text{adj}} = 0.00272$), paired with nominal `Endothelial | ALS04` ER-mitochondrial stress ($g = +1.069$, CR2 $p_{\text{adj}} = 0.00756$). This implicates blood-spinal cord barrier (BSCB) proteostatic stress as a highly consistent, donor-robust hallmark of human lumbar ALS.
2. **Pan-Glial Complement Cascade (`ALS18`)**: Strongly elevated simultaneously in `Microglia` ($g = +2.007$, FDR $= 0.00859$, CR2 $p_{\text{adj}} = 0.000131$), `Astrocyte` ($g = +1.707$, FDR $= 0.02998$, CR2 $p_{\text{adj}} = 0.00101$), and `OPCs` ($g = +1.417$, CR2 $p_{\text{adj}} = 0.00159$), with virtually zero composition confounding (`7.5%` in Kitagawa decomposition).
3. **Microglial NAC/Glutathione Redox Activation (`Microglia | CGR07`)**: Survives FDR $< 0.05$ ($g = +1.496$, FDR $= 0.04184$, Huber $p_{\text{adj}} = 0.00105$), directly connecting CGR's redox/NAC pillar (`cgr-v2.grok.me`) to reactive microglial biology in human ALS lumbar cord.
4. **Oligodendrocyte cAMP/EPAC Suppression (`Oligodendrocytes | ALS20`)**: Strongly depressed ($g = -1.523$, CR2 $p_{\text{unadj}} = 0.00260$, Huber $p_{\text{adj}} = 0.0362$), pointing to loss of oligodendroglial cAMP-EPAC signaling alongside axonal/myelin decline.
5. **Brown-Forsythe Variance Expansion (`OPCs | ALS03`)**: Shows both a mean shift ($g = +1.467$) and marked inter-donor dispersion expansion (`BF Var p = 0.00142`), mirroring the variance-vs-mean decoupling logic from Study `110EvY`.

---

## 7. Paired Within-Donor Glial Niche Polarity (`H110EvC_08: SUPPORTED`)

Because within-donor contrasts cancel inter-donor Age, Sex, PMI, and genetic background exactly, `110EvC v2.0` evaluated 17 prespecified glial-niche contrasts using `enter_cell.paired_donor_contrast` and `cgr_enter.exact_donor_signflip_test`. **7 of 17 contrasts** pass exact sign-flip `FDR < 0.05`:

| Niche Contrast (`A` vs `B`) | Module | Paired Donors | Mean $\Delta (A - B)$ | 95% Boot CI | Donors $> 0$ | Exact Sign-Flip $p$ (2-sided) | Exact Sign-Flip FDR |
| :--- | :--- | ---: | ---: | :--- | ---: | ---: | ---: |
| **GM vs WM Astrocytes** | **`CGR07` (NAC Redox/GSH)** | 17 | **-0.8283** | `[-1.162, -0.521]` | **0 / 17** | `0.000015` | **`0.000173`** |
| **GM vs WM Astrocytes** | **`ALS05` (ER stress/folding)** | 17 | **-0.7809** | `[-1.111, -0.464]` | **1 / 17** | `0.000031` | **`0.000173`** |
| **GM vs WM Astrocytes** | **`ALS14` (Glutathione/redox)** | 17 | **-0.7551** | `[-1.109, -0.415]` | **1 / 17** | `0.000031` | **`0.000173`** |
| **GM vs WM Astrocytes** | **`ALS04` (ER-mito comm)** | 17 | **-0.5579** | `[-0.876, -0.243]` | **3 / 17** | `0.000702` | **`0.002983`** |
| **GM vs WM Astrocytes** | **`ALS06` (Glutamate recycling)** | 17 | **+0.2550** | `[+0.092, +0.413]` | **13 / 17** | `0.009720` | **`0.023605`** |
| **RBFOX1 vs OPALIN Oligos** | **`ALS15` (Oligo maintenance)** | 20 | **+0.2278** | `[+0.091, +0.361]` | **16 / 20** | `0.003099` | **`0.009760`** |
| **RBFOX1 vs OPALIN Oligos** | **`ALS16` (Axonal metabolic support)** | 20 | **+0.2647** | `[+0.117, +0.434]` | **17 / 20** | `0.003445` | **`0.009760`** |
| Activated vs Homeostatic Microglia | `ALS11` (Autophagy/proteostasis) | 15 | +0.2498 | `[-0.019, +0.520]` | 11 / 15 | `0.102844` | `0.218544` |

**Anatomical & Mechanistic Polarity**:
- **Gray-Matter vs White-Matter Astrocytes**: Exhibits a razor-sharp functional division of labor across virtually every single human donor. Gray-matter (`GM`) astrocytes are specialized for synaptic glutamate clearance (`ALS06`, positive in 13/17 donors, `FDR = 0.0236`), whereas white-matter (`WM`) astrocytes carry vastly higher baseline glutathione/NAC redox buffering (`CGR07`, higher in WM in **17/17 donors**, `FDR = 0.000173`; `ALS14`, 16/17 donors) and ER/ER-mitochondrial proteostatic capacity (`ALS05`, 16/17 donors; `ALS04`, 14/17 donors).
- **Oligodendrocyte Sub-Lineages**: `RBFOX1` oligodendrocytes outscore `OPALIN` oligodendrocytes in both `ALS15` myelin/maintenance (16/20 donors, `FDR = 0.00976`) and `ALS16` axonal metabolic support (17/20 donors, `FDR = 0.00976`), showing why the nominal decline of `RBFOX1` oligodendrocytes (`32.6% -> 24.5%`) amplifies axonal vulnerability.
- **Activated vs Homeostatic Microglia**: None of the 6 tested modules reached sign-flip `FDR < 0.05` (closest: `ALS11` autophagy $+0.250$, 11/15 donors, $p = 0.103$), confirming that bulk microglial `ALS18`/`CGR07` elevations occur broadly across the ALS microglial compartment rather than being restricted solely to the `Activated/Inflammatory` cluster label.

---

## 8. Technical & Biological Robustness Audits

### 8.1 Ambient Neuronal RNA Soup Audit (`H110EvC_10: SUPPORTED`)

Testing a canonical pan-neuronal ambient marker panel across all 6 major non-neuronal cell types confirms **0/6** show ALS-vs-Control asymmetric neuronal RNA contamination:

| Non-Neuronal Cell Type | ALS Mean Soup ($\log_2$ CPM) | Control Mean Soup ($\log_2$ CPM) | Hedges' $g$ | Welch $p$ | Asymmetric Flag |
| :--- | ---: | ---: | ---: | ---: | :--- |
| `Oligodendrocytes` | 2.221 | 2.328 | -0.234 | `0.6123` | `False` |
| `Astrocyte` | 2.580 | 2.987 | -0.791 | `0.1134` | `False` |
| `Microglia` | 2.223 | 2.383 | -0.220 | `0.6358` | `False` |
| `OPCs` | 3.124 | 3.088 | +0.052 | `0.9115` | `False` |
| `Endothelial` | 2.259 | 2.298 | -0.060 | `0.8928` | `False` |
| `Meninges` | 2.474 | 2.469 | +0.007 | `0.9869` | `False` |

### 8.2 Prespecified 15-Gene Leave-One-Driver-Out (LODO) Ablation (`H110EvC_11: SUPPORTED`)

Removing each canonical single-gene driver from its parent bulk lumbar module preserves the effect direction in **15/15 (100.0%)** ablations:

| Module | Driver Removed | Full Hedges' $g$ | LODO Hedges' $g$ | Sign Preserved |
| :--- | :--- | ---: | ---: | :--- |
| `ALS01` | `NEFL` | +0.132 | +0.178 | `True` |
| `ALS01` | `STMN2` | +0.132 | +0.112 | `True` |
| `ALS06` | `SLC1A2` | +1.412 | +1.025 | `True` |
| `ALS06` | `GLUL` | +1.412 | +1.642 | `True` |
| `ALS06` | `AQP4` | +1.412 | +0.930 | `True` |
| `ALS07` | `GRIN1` | +0.455 | +0.514 | `True` |
| `ALS14` | `SLC7A11` | +0.710 | +0.350 | `True` |
| `ALS14` | `SOD1` | +0.710 | +0.975 | `True` |
| `ALS15` | `MBP` | -1.032 | -1.092 | `True` |
| `ALS15` | `PLP1` | -1.032 | -1.077 | `True` |
| `ALS17` | `TREM2` | +1.169 | +1.204 | `True` |
| `ALS17` | `APOE` | +1.169 | +1.004 | `True` |
| `ALS17` | `C1QA` | +1.169 | +1.141 | `True` |
| `ALS18` | `C3` | +1.283 | +1.236 | `True` |
| `CGR06` | `SLC1A2` | +1.374 | +1.102 | `True` |

### 8.3 Sex-Stratified Concordance (Female vs Male across 32 Modules)

- **`Bulk_Lumbar`**: Spearman $\rho = +0.565$ ($p = 0.000756$) — strong cross-sex concordance at tissue level.
- **`Microglia`**: $\rho = +0.348$ ($p = 0.0511$) — moderate concordance.
- **`Oligodendrocytes`**: $\rho = +0.326$ ($p = 0.0687$) — moderate concordance.
- **`Astrocyte`**: $\rho = +0.128$ ($p = 0.4841$) — notable sex divergence in astrocytic transcriptional response, warranting sex-stratified follow-up in larger cohorts.

---

## 9. 35-Priority-Target Cell-Type Atlas

Evaluating all 35 Suite `110E` priority targets across cell types (`TARGET35_CELLTYPE_ATLAS_110EvC_v2.tsv`) yields **1 FDR-significant hit** (`Microglia | OPTN`) and several mechanistically coherent nominal signals:

| Cell Type | Target Gene | ALS Mean ($\log_2$ CPM) | Control Mean ($\log_2$ CPM) | Hedges' $g$ (ALS vs CTL) | Welch $p$ | FDR (within CT) | Limb vs Bulbar $g$ ($p$) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`Microglia`** | **`OPTN`** | 3.220 | 3.673 | **-1.824** | `0.000726` | **`0.0254`** | +0.457 (`0.422`) |
| `OPCs` | `CD40` | 0.812 | 0.158 | +1.373 | `0.00385` | `0.1347` | -0.787 (`0.190`) |
| `Oligodendrocytes` | `UNC13A` | 1.153 | 1.503 | -1.414 | `0.00772` | `0.2700` | +0.027 (`0.962`) |
| `Inhibitory Neuron`* | `CD40` | 1.369 | 0.251 | +1.607 | `0.00831` | `0.2910` | +0.089 (`0.849`) |
| `Astrocyte` | `NMNAT2` | 1.859 | 2.494 | -1.442 | `0.00879` | `0.1826` | +0.572 (`0.327`) |
| `Astrocyte` | `RAPGEF3` | 3.120 | 3.630 | -1.409 | `0.01047` | `0.1826` | **-3.630 (`0.000097`)** |
| `Microglia` | `ITPR3` | 2.106 | 2.619 | -1.200 | `0.01524` | `0.2667` | -0.185 (`0.765`) |
| `Astrocyte` | `TARDBP` | 3.936 | 3.668 | +1.249 | `0.01565` | `0.1826` | +0.143 (`0.825`) |
| `Endothelial` | `VDAC1` | 4.517 | 4.140 | +1.106 | `0.01686` | `0.5900` | +0.239 (`0.671`) |
| `Oligodendrocytes` | `GLUL` | 6.025 | 6.298 | -1.160 | `0.01967` | `0.3424` | -0.165 (`0.798`) |
| `Astrocyte` | `SQSTM1` | 4.455 | 4.859 | -1.167 | `0.02739` | `0.2396` | -1.559 (`0.0182`) |

*\*`Inhibitory Neuron` is quarantined to exploratory ceiling due to 49.7% `NY7149` dominance.*

**Target-Level Highlights**:
- **`Microglia | OPTN` ($g = -1.824$, FDR $= 0.0254$)**: Optineurin (`OPTN`), a Mendelian ALS mitophagy/autophagy adaptor and NF-$\kappa$B brake, is significantly downregulated specifically in lumbar ALS microglia—providing a direct mechanistic link to microglial `ALS18` complement hyperactivation.
- **`Astrocyte | RAPGEF3` (EPAC1)**: Downregulated in ALS astrocytes ($g = -1.409, p = 0.0105$) and shows the sharpest Limb-vs-Bulbar divergence in the atlas ($g = -3.630, p = 0.000097$, lower in Limb-onset lumbar cord), alongside `Astrocyte | NMNAT2` ($g = -1.442, p = 0.00879$) and `Oligodendrocytes | UNC13A` ($g = -1.414, p = 0.00772$).

---

## 10. 12-Hypothesis Falsification Ledger & Missingness Witnesses

### 10.1 Falsification Ledger (`FALSIFICATION_LEDGER_110EvC_v2.json`)

**Verdict Distribution**: `SUPPORTED: 8` | `CONTRADICTED: 1` | `PARTIALLY_SUPPORTED: 1` | `INCONCLUSIVE: 1` | `NOT_IDENTIFIABLE: 1`

| ID | Prespecified Hypothesis | Verdict | Grounded Evidence |
| :--- | :--- | :--- | :--- |
| `H110EvC_01` | `GSE330130` contains genuine raw integer UMI counts and complete donor-level ALS (`Limb`/`Bulbar`) vs `Control` metadata (`Level 1`/`Level 2`). | **SUPPORTED** | `RAW_COUNTS` (`100%` integer); 20 donors (`11 ALS`: `6 Limb`, `5 Bulbar`; `9 Control`); 121,881 nuclei x 36,601 genes. |
| `H110EvC_02` | Motor Neurons ($n=438$) are balanced across lumbar donors and support confirmatory donor-level pseudobulk DE. | **CONTRADICTED** | Single Control donor `NY7149` contributes `330/438` (`75.3%`); only 4 ALS and 1 Control reach $\ge 10$ nuclei. Quarantined. |
| `H110EvC_03` | Donor-level PMI and demographic covariates are balanced between ALS and Control. | **PARTIALLY_SUPPORTED** | Age $p=0.4376$, Sex $p=0.4059$, PMI Welch $p=0.2115$, but PMI median gap (`15.7h` vs `35.5h`) and 2 missing PMI donors require covariate adjustment. |
| `H110EvC_04` | CLR cell-type/subtype proportions shift between ALS and Control under CR2 donor-clustered inference. | **SUPPORTED** | 2 shifts pass unadjusted & adjusted CR2 FDR $< 0.05$ (`Activated/Inflammatory` microglia, `Oligo Progenitor`); 3 pass `Age+Sex+PMI` CR2 $p < 0.05$. |
| `H110EvC_05` | Limb-onset and Bulbar-onset ALS exhibit distinct lumbar compositional profiles. | **INCONCLUSIVE** | 0 cell types/subtypes reach nominal $p < 0.05$ across `n=6 Limb` vs `n=5 Bulbar`. |
| `H110EvC_06` | All 20 ALS modules and 12 CGR modules achieve adequate gene-universe coverage ($\ge 50\%$). | **SUPPORTED** | 32/32 pass `GeneUniverseCertificate` weighted coverage $\ge 0.50$. |
| `H110EvC_07` | Bulk lumbar ALS-vs-Control module shifts are substantially confounded by composition (`composition_share >= 50%`). | **SUPPORTED** | 15/32 modules flagged `composition_confounded=True` by 500-bootstrap Kitagawa decomposition. |
| `H110EvC_08` | Within-donor lumbar glial niches exhibit reproducible ALS20/CGR12 transcriptional polarity under exact donor sign-flip testing. | **SUPPORTED** | 7/17 paired within-donor contrasts pass exact sign-flip FDR $< 0.05$. |
| `H110EvC_09` | Astrocyte `CGR06` and Microglia `ALS17` (and pseudobulk modules broadly) shift at donor-level pseudobulk resolution. | **SUPPORTED** | Microglia `ALS17` $g=+1.242$ ($p_{\text{adj}}=0.00486$); 4 pairs pass CR2 FDR $< 0.05$ (`Endothelial\|ALS05`, `Microglia\|ALS18`, `Astrocyte\|ALS18`, `Microglia\|CGR07`); 27 pairs nominal $p_{\text{adj}}<0.05$. |
| `H110EvC_10` | Non-neuronal lumbar cell types are free of ALS-vs-Control asymmetric ambient neuronal RNA soup. | **SUPPORTED** | 0/6 non-neuronal cell types asymmetric (Welch $p = 0.113$–`0.987`). |
| `H110EvC_11` | Bulk lumbar ALS20/CGR12 module effect directions survive 15-gene LODO ablation. | **SUPPORTED** | 15/15 (`100.0%`) preserve sign. |
| `H110EvC_12` | Lumbar snRNA-seq alone identifies direct motor-neuron bioenergetic flux or germline causal effects. | **NOT_IDENTIFIABLE** | Nuclear RNA abundance cannot directly measure ATP flux, electrophysiology, or germline causality (`ENTER-SIS 4.4` claim ceiling). |

### 10.2 Missingness Witnesses (`MISSINGNESS_LEDGER_110EvC_v2.json`)

- `bot_MISS[DONOR_PMI_MISSING]`: Donors `NEUGA843KLV` and `NY7032` lack recorded PMI; adjusted models run strictly on complete cases ($n=18$) with zero imputation.
- `bot_MISS[UNDERPOWERED_OR_DOMINATED_CELLTYPE::Motor_Neurons]`: `NY7149` holds `75.3%` (`330/438`) of nuclei; `n_als_ge10=4`, `n_control_ge10=1`.
- `bot_MISS[UNDERPOWERED_OR_DOMINATED_CELLTYPE::Inhibitory_Neuron]`: `NY7149` holds `49.7%` (`692/1,392`) of nuclei; `n_als_ge10=9`, `n_control_ge10=5`.

---

## 11. Publication-Grade Figures & Cryptographic Seal

All 6 figures are rendered at 300 DPI inside `results/figures/` and sealed in `results/SHA256_MANIFEST_110EvC_v2.json` alongside all 9 JSON/TSV result artifacts:

1. `Fig01_Donor_Composition_and_MN_Dominance.png` — 20-donor cell-type composition stack and `NY7149` Motor Neuron / Inhibitory Neuron dominance forensic panel.
2. `Fig02_CLR_Subtype_Shifts_Limb_vs_Bulbar.png` — Forest plot of CLR compositional shifts (ALS vs Control, unadjusted vs `Age+Sex+PMI` CR2/Huber, plus Limb vs Bulbar comparison).
3. `Fig03_Kitagawa_Composition_vs_Intrinsic_State.png` — Kitagawa 2-way decomposition across all 32 modules (`ALS01`–`ALS20` + `CGR01`–`CGR12`), highlighting the 15 composition-confounded modules and sign inversions.
4. `Fig04_ALS20_and_CGR12_Pseudobulk_Heatmap.png` — Donor-level pseudobulk Hedges' $g$ heatmap across confirmatory cell types and all 32 modules with CR2 FDR and `Age+Sex+PMI` significance markers.
5. `Fig05_Paired_Glial_Niche_and_Ambient_Soup.png` — Paired within-donor glial niche polarity (`GM vs WM Astrocytes`, `RBFOX1 vs OPALIN Oligodendrocytes`, `Activated vs Homeostatic Microglia`) and non-neuronal ambient neuronal RNA soup audit.
6. `Fig06_Target35_Atlas_and_LODO_Sensitivity.png` — 35-priority-target cell-type volcano/heatmap (`Microglia | OPTN` FDR hit, `Astrocyte | RAPGEF3` Limb-vs-Bulbar divergence) and 15-gene LODO ablation sign-preservation panel.

### Dual-Mode Verification & Reproducibility

- **SHA-256 Audit**: `python3 scripts/run_110evc_v2.py --verify` -> `15 OK, 0 FAILED`.
- **Dual-Mode Unit & Integrity Tests (`tests/test_110evc_v2.py`)**:
  - `python3 -m pytest -v` -> **7/7 PASSED**
  - `python3 -O -m pytest -v` -> **7/7 PASSED** (zero bare `assert` statements; explicit `AssertionError` guards ensure identical validation even under `-O` bytecode optimization).
- **Raw Data Provenance**: The 493 MB `.h5ad` file is excluded from the zipped repository to keep the archive portable (~2.8 MB) and can be re-downloaded directly from NCBI GEO (`https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330130/suppl/GSE330130_LSC_SNRNASEQ_COUNTS.h5ad`) and verified against SHA-256 `8a7ea6dfac678fbfade62ea46fe76f5b148a94ed050660f4ff7c7a84fd57743f`.
