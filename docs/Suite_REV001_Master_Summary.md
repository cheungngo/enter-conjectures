# Multilevel Toxicogenomics Audit of N-Nitroso Compounds (NOCs): 6-Dataset Cross-Platform, Pathway-Decomposition, Bioactivation & Multi-Dose tPOD Study

**Governance Framework:** ENTER-SIS 4.4 (`cheungngo/enter-genomics`, `enter_core==2.1.0`) & Programme EC-2026 Falsification-First Protocol (`cheungngo/enter-conjectures`)  
**Originating Benchmark:** Pengbo Zhao & Huixia Lu (Dali University), *"From gene-level agreement to pathway-level uncertainty: context-dependent transcriptional responses to N-nitroso compounds"* (`LDCT-2026-1391_Proof_hi.pdf`)  
**Data Provenance:** 100% live open-access public datasets (GEO, Open TG-GATEs, HGNC, NCBI Gene Orthologs, MSigDB Hallmark, Bioconductor probe annotations); zero synthetic biological observations.  
**Verification Status:** 8/8 dual-mode `pytest` checks **PASS** (`python3 -m pytest` and `python3 -O -m pytest`); strict RFC 8259 JSON (`allow_nan=False`); 23-file SHA-256 integrity manifest verified.

---

## Executive Synthesis

Expanding the original 3-dataset manuscript (`GSE118797`, `GSE20993`, `GSE14284`) into a 6-dataset, 4-pillar architecture incorporating `GSE118798` (3′DGE RNA-seq), `GSE118799` (Affymetrix HuGene 2.0 ST), and Open TG-GATEs primary human and rat hepatocyte multi-dose series (`PHH NDEA`, `PHH MNU`, `PRH NDEA`) yields **8 SUPPORTED**, **3 FALSIFIED**, and **1 PARTIAL_OR_FALSIFIED** verdicts across 12 preregistered hypotheses (`NOC-H01`–`NOC-H12`):

1. **Pillar 1 (AALE Triad — Technology-Switching Vulnerability):** While `GSE118797` (SFL RNA-seq) preserves 100.0% (`360/360`) leave-one-background-out (LOBO) directional sign concordance for the 12 original NNK interaction candidates (`NOC-H01`: **SUPPORTED**), switching the exact same biological experiment to 3′DGE RNA-seq (`GSE118798`) collapses `DDIT4` LOBO dual-method retention from **5/6 rounds (SFL)** to **0/6 rounds (3′DGE)**, with only 1 genome-wide dual-significant NNK omnibus gene in 3′DGE (`NOC-H02`: **FALSIFIED**). Across the 3-platform shared universe (`13,537` genes), Affymetrix `GSE118799` profiles only `HCRED` and `NRF2` under `DMSO`, `BaP`, and `CSC` (`NNK` is strictly audited as `bot_MISS [NOT_PROFILED]`), yielding moderate vector-control agreement for `SFL vs Affy` (`BaP r = 0.345`, `CSC r = 0.344`) but near-zero cross-platform interaction agreement (`NRF2 × BaP r = 0.046`, `NOC-H03`: **PARTIAL_OR_FALSIFIED**).
2. **Pillar 2 (Caco-2 Pair — Solving the 0/343 Pathway Bottleneck):** Live reanalysis reproduces both the strong TREAT $\log_2(1.5)$ contraction (`NDMA` 24 h: **2,616 → 144** genes, a 94.5% reduction; `NOC-H04`: **SUPPORTED**) and the high shared-provenance nitrosamine gene-level concordance (`r = 0.773–0.844` across `10,980` shared genes; `NOC-H05`: **SUPPORTED**). Decomposing all **350** Hallmark pathway–contrast pairs (`7 contrasts × 50 Hallmarks`) proves that the original `0/343` dual-method collapse is driven primarily by inter-gene correlation variance inflation (`median ρ̂ = 0.0208` in `GSE20993`, `0.0203` in `GSE14284`) and small-$n$ competitive testing rather than biological discordance: cross-dataset consensus rises monotonically from **4/350** (`GSEA + CAMERA est. ρ̂`) → **5/350** (`CAMERA ρ=0.05`) → **28/350** (`CAMERA ρ=0.01`, **7.0× recovery**) → **77/350** (`GSEA + FRY rotation`, **19.3× recovery**; `NOC-H06`: **SUPPORTED**).
3. **Pillar 3 (Open TG-GATEs — Bioactivation Divergence & Multi-Dose tPOD):** Independent metabolically competent Human Primary Hepatocytes (`PHH NDEA`, 24 h) show **no** positive transcriptional transfer from Caco-2 NDEA (`GSE20993` gene `r = −0.039`, Hallmark NES `r = −0.174`; `GSE14284` gene `r = 0.037`, NES `r = −0.139`; `NOC-H07`: **FALSIFIED**). By contrast, direct-acting `MNU` (`0–10 mM`) triggers **9,336** high-dose FDR < 0.05 genes (`1,087` TREAT; `6,624` strict BMD genes) in Human PHH versus **130** (`0` TREAT; `42` relaxed BMD genes) for bioactivation-dependent `NDEA` (`NOC-H08`: **SUPPORTED**). Cross-species hepatocyte NDEA responses (`Human PHH` vs `Rat PRH`, `12,280` strict 1:1 NCBI orthologs) show positive pathway-level conservation (`Hallmark NES r = 0.285`, 62% sign agreement; `NOC-H09`: **SUPPORTED**). Multi-dose `BMD1SD` transcriptomic points of departure (tPOD) shift substantially with statistical stringency (`PHH MNU` 10th-percentile gene BMD: `625.9 µM` strict vs `425.6 µM` relaxed; `PRH NDEA`: `146.9 µM` strict vs `85.0 µM` relaxed; `NOC-H10`: **SUPPORTED**), directly operationalizing Bruns et al. (2026).
4. **Pillar 4 (4-Tier Evidence Ledger & Governance):** Zero of the 12 originally nominated AALE NNK candidates pass all three cross-system/multi-dose tiers (`0/12`; `NOC-H11`: **FALSIFIED**). Seven genes (`MYC`, `DDIT4`, `TXNIP`, `NFE2L2`, `DUSP1`, `PHGDH`, `LDLR`) reach `2/3` (Effect + Multi-Dose tPOD) while failing cross-platform 3′DGE discovery. All ENTER-SIS 4.4 invariants hold strictly (`BAR_INCREMENT = 0`, `bot_MISS != 0.0`, zero synthetic data; `NOC-H12`: **SUPPORTED**).

---

## 1. Live Data Provenance & Governance Boundaries

All matrices were downloaded live from public archives, harmonized to frozen HGNC symbols (`44,634` Entrez→HGNC mappings), and mapped cross-species strictly at the summary-statistic level via `16,897` 1:1 NCBI Rat→Human orthologs (`gene_orthologs.gz`) without pooling raw expression matrices.

| Dataset / Resource | Biological System & Platform | Live Verified Dimensions | Role in Study | Provenance Status |
| :--- | :--- | :--- | :--- | :--- |
| **GSE118797** | AALE bronchial epithelial cells; SFL RNA-seq | 27,978 raw → 20,656 filtered × 95 samples | Pillar 1 primary RNA-seq | Live GEO |
| **GSE118798** | AALE bronchial epithelial cells; 3′DGE RNA-seq | 23,895 raw → 16,294 filtered × 95 samples | Pillar 1 RNA-seq platform switch | Live GEO |
| **GSE118799** | AALE (`HCRED`, `NRF2` × `DMSO, BaP, CSC`); Affymetrix HuGene 2.0 ST (`GPL25381`) | 25,912 HGNC genes × 18 samples | Pillar 1 3-platform triad (`13,537` shared); `NNK` = `bot_MISS` | Live GEO |
| **GSE20993** | Caco-2 colon cells; Agilent `GPL4133` (`6 NOCs × 1, 6, 24 h`, $n=2$) | 12,269 complete genes × 36 samples | Pillar 2 temporal, TREAT & pathway bottleneck | Live GEO |
| **GSE14284** | Caco-2 colon cells; Agilent `GPL6480` (`6 NOCs at 24 h`, $n=4$) | 14,183 complete genes × 24 samples (`10,980` shared) | Pillar 2 shared-provenance 24 h benchmark | Live GEO |
| **Open TG-GATEs PHH NDEA** | Human Primary Hepatocytes (`0, 2000, 10000 µM × 8, 24 h`); Affy `GPL570` | 22,880 HGNC genes × 12 XDA CELs | Pillar 3 external human bioactivation & tPOD | Live NBDC |
| **Open TG-GATEs PHH MNU** | Human Primary Hepatocytes (`0, 1200, 6000, 10000 µM × 8, 24 h`); Affy `GPL570` | 22,880 HGNC genes × 16 Calvin CELs | Pillar 3 direct-acting human comparator & tPOD | Live NBDC |
| **Open TG-GATEs PRH NDEA** | Rat Primary Hepatocytes (`0, 400, 2000, 10000 µM × 2, 8, 24 h`); Affy `GPL1355` | 13,414 1:1 human-ortholog genes × 24 CELs | Pillar 3 cross-species hepatocyte bridge & tPOD | Live NBDC |
| **Open TG-GATEs Rat Liver *in vivo*** | `E-MTAB-799` / `E-MTAB-800` / NBDC Rat *in vivo* NDEA | Upstream EBI HTTP 503 / NBDC archive timeout | Explicitly quarantined as `bot_MISS [PENDING_EXTERNAL]` | `bot_MISS` (never coerced to 0) |

---

## 2. Pillar 1: True Cross-Platform Genetic Interaction Audit (AALE Triad)

### 2.1 SFL (`GSE118797`) vs 3′DGE (`GSE118798`) NNK Omnibus & LOBO Stability

Fitting the matched-vector 6-df NNK interaction omnibus model (`limma-voom` precision-weighted + unweighted OLS dual-method consensus) and running 6-round leave-one-background-out (LOBO) perturbation independently in each RNA-seq platform reveals that **platform measurement variance dominates sample-composition variance**:

- **GSE118797 (SFL):** `36` voom-significant and `4` dual-method significant NNK omnibus genes; **360/360 (100.0%)** LOBO directional sign concordance across the 12 original candidates (`max |Δlog2FC| = 0.0`). `DDIT4` survives **5/6** LOBO rounds (dropping only when `CDKN2A` is removed), `DUSP4` survives **4/6**, and `TFAP2A` survives **1/6**.
- **GSE118798 (3′DGE):** Despite `1,812` voom-significant omnibus genes, only **1** gene passes dual-method significance genome-wide, and **0/12** original NNK candidates survive any LOBO round (`0/6` for `DDIT4`, `DUSP4`, and all others). Cross-platform SFL vs 3′DGE NNK interaction Pearson correlations across `14,633` shared genes hover near zero across all 6 backgrounds (`CDKN2A r = −0.065`, `FAT1 r = 0.012`, `FGFR1 r = −0.015`, `NRF2 r = 0.026`, `NRG1 r = 0.044`, `PIK3CA r = −0.003`).

| Original 12 Gene | SFL NNK FDR (voom) | SFL NNK FDR (OLS) | SFL LOBO (of 6) | 3′DGE NNK FDR (voom) | 3′DGE NNK FDR (OLS) | 3′DGE LOBO (of 6) | Affy `GSE118799` NNK Status |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **DUSP4** | 0.000004 | 0.004957 | 4 | 0.120947 | 0.760087 | 0 | `bot_MISS (NOT_PROFILED)` |
| **MYC** | 0.000490 | 0.136032 | 0 | 0.164926 | 0.760087 | 0 | `bot_MISS (NOT_PROFILED)` |
| **DDIT4** | 0.001265 | 0.007289 | 5 | 0.134726 | 0.744411 | 0 | `bot_MISS (NOT_PROFILED)` |
| **TXNIP** | 0.054796 | 0.280527 | 0 | 0.123057 | 0.693161 | 0 | `bot_MISS (NOT_PROFILED)` |
| **DEK** | 0.257682 | 0.771178 | 0 | 0.172589 | 0.744411 | 0 | `bot_MISS (NOT_PROFILED)` |
| **TFAP2A** | 0.012278 | 0.127863 | 1 | 0.964586 | 0.990969 | 0 | `bot_MISS (NOT_PROFILED)` |
| **NFE2L2** | 0.094058 | 0.472117 | 0 | 0.744463 | 0.945813 | 0 | `bot_MISS (NOT_PROFILED)` |
| **DUSP1** | 0.067468 | 0.520144 | 0 | 0.276615 | 0.779445 | 0 | `bot_MISS (NOT_PROFILED)` |
| **PHGDH** | 0.108210 | 0.567270 | 0 | 0.309646 | 0.773954 | 0 | `bot_MISS (NOT_PROFILED)` |
| **SPINT1** | 0.112386 | 0.308603 | 0 | 0.339191 | 0.773954 | 0 | `bot_MISS (NOT_PROFILED)` |
| **LDLR** | 0.268125 | 0.853492 | 0 | 0.357619 | 0.796153 | 0 | `bot_MISS (NOT_PROFILED)` |
| **TSPAN7** | 0.009472 | 0.136032 | 0 | 0.520812 | 0.891572 | 0 | `bot_MISS (NOT_PROFILED)` |

### 2.2 3-Platform Triad Concordance (`13,537` Shared Genes)

On the overlapping `HCRED` and `NRF2` × (`BaP`, `CSC`) design assayed across all three technologies (`GSE118797`, `GSE118798`, `GSE118799`), main exposure effects correlate most strongly between full-length RNA-seq and Affymetrix (`SFL vs Affy`: `BaP r = 0.345`, `CSC r = 0.344`), whereas 3′DGE shows weaker concordance (`r = 0.077–0.188`) and second-order `NRF2 × Exposure` interaction terms collapse near zero across every platform pair (`r = −0.023 to 0.096`).

| Contrast | SFL vs 3′DGE ($r$ / Sign %) | SFL vs Affy ($r$ / Sign %) | 3′DGE vs Affy ($r$ / Sign %) |
| :--- | ---: | ---: | ---: |
| `HCRED_BaP_vs_DMSO` | 0.111 / 54.7% | **0.345 / 63.8%** | 0.152 / 55.1% |
| `HCRED_CSC_vs_DMSO` | 0.077 / 50.8% | **0.344 / 60.7%** | 0.188 / 54.7% |
| `NRF2_x_BaP_interaction` | 0.021 / 51.5% | 0.046 / 53.5% | 0.021 / 51.0% |
| `NRF2_x_CSC_interaction` | −0.023 / 48.6% | 0.096 / 55.3% | 0.009 / 50.2% |

---

## 3. Pillar 2: Caco-2 Temporal Dynamics, TREAT & Decomposing the 0/343 Pathway Bottleneck

### 3.1 Temporal Expansion & TREAT Minimum-Effect Contraction (`GSE20993`)

Dialkyl/cyclic nitrosamines (`NDEA`, `NDMA`, `NPIP`, `NPYR`) mount massive transcriptional programs by 6–24 h, whereas nitrosamides (`MNNG`, `MNU`) are modest at 24 h. Imposing the `TREAT` $\log_2(1.5)$ minimum-effect threshold removes small-magnitude statistical discoveries sharply across all nitrosamines (e.g., `NDMA` 24 h drops 94.5% from **2,616 → 144** genes; `NDEA` 24 h drops 68.7% from **6,987 → 2,186** genes).

### 3.2 Shared-Provenance Cross-Dataset Concordance (`10,980` Shared Genes at 24 h)

Between `GSE20993` ($n=2$) and `GSE14284` ($n=4$), all four nitrosamines and the class contrast achieve high gene-level agreement (`NPYR r = 0.844`, `NDMA r = 0.819`, `Class_contrast r = 0.801`, `NDEA r = 0.797`, `NPIP r = 0.773`; sign agreement `78.0%–80.8%`), whereas `MNU` is moderate (`r = 0.396`, 62.3% sign) and `MNNG` is discordant (`r = −0.062`, 45.6% sign).

### 3.3 Decomposing the CAMERA Pathway Bottleneck (`350` Hallmark × Contrast Pairs)

Across all `7 contrasts × 50 MSigDB Hallmarks = 350` pathway–contrast pairs, estimated inter-gene correlation $\hat{\rho}$ is virtually identical across both Caco-2 cohorts (`median ρ̂ = 0.0208` in `GSE20993`, `0.0203` in `GSE14284`). Sweeping the competitive variance-inflation parameter and adding self-contained rotation testing (`FRY`) isolates the exact mechanism of the original `0/343` bottleneck:

| Enrichment Consensus Layer | Passing Pairs (of 350) | Recovery vs CAMERA ($\hat{\rho}$) | Diagnostic Interpretation |
| :--- | ---: | ---: | :--- |
| Hallmark NES Sign Concordance | **301** (86.0%) | — | Strong shared biological directionality |
| `GSEA` FDR < 0.05 in Both Datasets | **87** (24.9%) | 21.8× | High rank-based concordance |
| `GSEA + FRY` (Self-Contained Rotation) Both | **77** (22.0%) | **19.3×** | Confirms genuine shared pathway shifts in small-$n$ designs |
| `GSEA + CAMERA` (Fixed $\rho = 0.01$) Both | **28** (8.0%) | **7.0×** | Competitive test recovers strongly when VIF is controlled |
| `GSEA + CAMERA` (Fixed $\rho = 0.05$) Both | **5** (1.4%) | 1.3× | High fixed VIF suppresses competitive power |
| `GSEA + CAMERA` (Estimated $\hat{\rho}$) Both | **4** (1.1%) | 1.0× | Reproduces the stringent competitive bottleneck |

---

## 4. Pillar 3: Open TG-GATEs Metabolically Competent External Replication & Multi-Dose tPOD

### 4.1 External Human & Cross-Species Concordance

Testing Caco-2 NDEA and MNU signatures against independent Open TG-GATEs primary hepatocytes (`PHH NDEA`, `PHH MNU`, `PRH NDEA`) demonstrates that **Caco-2 colon cells do not predict metabolically competent human hepatocyte NOC responses**, whereas **hepatocyte-to-hepatocyte responses conserve pathway direction across both compounds and species**:

| Comparison | Shared Genes | Gene Pearson $r$ | Gene Spearman $\rho$ | Gene Sign % | Hallmark NES $r$ (50) | Hallmark Sign % |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `Caco-2 (GSE20993) NDEA` vs `Human PHH NDEA` | 10,173 | −0.039 | −0.057 | 47.7% | −0.174 | 32.0% |
| `Caco-2 (GSE14284) NDEA` vs `Human PHH NDEA` | 10,173 | 0.037 | 0.020 | 50.2% | −0.139 | 36.0% |
| `Caco-2 (GSE20993) MNU` vs `Human PHH MNU` | 10,173 | 0.018 | 0.017 | 50.6% | −0.298 | 52.0% |
| **`Human PHH NDEA` vs `Rat PRH NDEA` (1:1 Orthologs)** | 12,280 | **0.143** | **0.118** | **54.0%** | **0.285** | **62.0%** |
| **`Human PHH NDEA` vs `Human PHH MNU` (Same Tissue)** | 22,880 | **0.170** | **0.169** | **57.6%** | **0.410** | **74.0%** |

### 4.2 Multi-Dose Bioactivation Potency & tPOD Stringency Sensitivity (Bruns et al., 2026 Bridge)

Fitting multi-dose linear/log-linear `BMD1SD` models across 24 h concentration series quantifies both metabolic potency differences (`MNU` vs `NDEA` in PHH; `PRH` vs `PHH` for NDEA) and the sensitivity of gene-level and Hallmark pathway-level tPODs to statistical filtering stringency (`Strict`: trend FDR < 0.05 vs `Relaxed`: trend $P < 0.05$ and $|\log_2\text{FC}_{\text{high}}| \ge 0.5$):

| Series (24 h) | Doses (µM) | High-Dose FDR < 0.05 | High-Dose TREAT | Strict BMD Genes / 10th-Pct (µM) | Relaxed BMD Genes / 10th-Pct (µM) | Strict Pathway tPODs / Min (µM) | Relaxed Pathway tPODs / Min (µM) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **PHH NDEA** | `[0, 2000, 10000]` | 130 | 0 | 0 / `bot_MISS` | 42 / **377.8 µM** | 0 / `bot_MISS` | 3 / **1,522.3 µM** |
| **PHH MNU** | `[0, 1200, 6000, 10000]` | 9,336 | 1,087 | 6,624 / **625.9 µM** | 2,910 / **425.6 µM** | 50 / **856.0 µM** | 49 / **735.0 µM** |
| **PRH NDEA** | `[0, 400, 2000, 10000]` | 2,717 | 98 | 2,363 / **146.9 µM** | 565 / **85.0 µM** | 50 / **188.6 µM** | 45 / **96.7 µM** |

Notably, Rat PRH exhibits a substantially stronger and lower-tPOD transcriptional response to NDEA (`2,717` high-dose DE genes; 10th-pct gene BMD `85.0–146.9 µM`) than Human PHH (`130` DE genes; `377.8 µM` relaxed), consistent with higher retained CYP2E1 metabolic bioactivation capacity in fresh rat hepatocytes compared to plated human hepatocytes, while direct-acting `MNU` bypasses CYP bioactivation to drive massive human PHH perturbation (`9,336` DE genes; min pathway tPOD `735.0–856.0 µM`).

---

## 5. Pillar 4: Unified 4-Tier Gene Evidence Ledger & 12-Hypothesis Falsification Scorecard

### 5.1 4-Tier Multilevel Evidence Ledger for the 12 Nominated Candidates

| Gene | AALE LOBO (SFL / 3′DGE) | Caco-2 NDEA $\log_2\text{FC}$ (20993 / 14284) | PHH NDEA / MNU $\log_2\text{FC}$ | PRH NDEA $\log_2\text{FC}$ | Best BMD1SD (µM: PHH NDEA / PHH MNU / PRH NDEA) | Tier 1 (Effect) | Tier 2 (Cross-Plat) | Tier 4 (tPOD) | Score (of 3) |
| :--- | :---: | :---: | :---: | :---: | :--- | :---: | :---: | :---: | :---: |
| **DDIT4** | 5/6 \| 0/6 | +2.42 / +2.71 | +0.13 / −0.90 | +0.67 | 9,497 / `MISS` / **110.1** | PASS | FAIL | PASS | **2/3** |
| **MYC** | 0/6 \| 0/6 | −2.25 / −1.37 | −0.13 / −0.82 | −0.28 | 9,776 / 5,441 / 5,217 | PASS | FAIL | PASS | **2/3** |
| **DUSP1** | 0/6 \| 0/6 | +1.60 / +1.43 | +0.22 / −1.08 | −0.32 | 6,730 / 6,465 / **514.8** | PASS | FAIL | PASS | **2/3** |
| **TXNIP** | 0/6 \| 0/6 | +0.90 / +0.46 | +0.24 / +0.42 | +0.10 | 6,403 / 3,227 / `MISS` | PASS | FAIL | PASS | **2/3** |
| **NFE2L2** | 0/6 \| 0/6 | +0.31 / +0.74 | +0.02 / +0.29 | +0.33 | `MISS` / 3,872 / **416.9** | PASS | FAIL | PASS | **2/3** |
| **PHGDH** | 0/6 \| 0/6 | +0.89 / +0.95 | +0.13 / +0.05 | −0.94 | `MISS` / `MISS` / **73.6** | PASS | FAIL | PASS | **2/3** |
| **LDLR** | 0/6 \| 0/6 | −0.47 / −0.77 | +0.01 / +0.18 | −0.17 | `MISS` / 5,966 / 4,523 | PASS | FAIL | PASS | **2/3** |
| **DUSP4** | 4/6 \| 0/6 | +0.08 / +0.37 | −0.03 / +0.12 | −0.03 | `MISS` / `MISS` / `MISS` | PASS | FAIL | FAIL | **1/3** |
| **TFAP2A** | 1/6 \| 0/6 | `MISS` / `MISS` | −0.01 / +0.11 | −0.04 | `MISS` / `MISS` / `MISS` | PASS | FAIL | FAIL | **1/3** |
| **SPINT1** | 0/6 \| 0/6 | −0.44 / −0.08 | −0.06 / +0.04 | +0.05 | `MISS` / `MISS` / `MISS` | PASS | FAIL | FAIL | **1/3** |
| **DEK** | 0/6 \| 0/6 | +0.96 / −0.22 | −0.20 / −0.63 | −0.13 | 7,894 / 2,372 / `MISS` | FAIL | FAIL | PASS | **1/3** |
| **TSPAN7** | 0/6 \| 0/6 | `MISS` / `MISS` | −0.13 / −0.18 | −0.62 | `MISS` / 7,781 / 2,556 | FAIL | FAIL | PASS | **1/3** |

### 5.2 Complete 12-Hypothesis EC-2026 Falsification-First Scorecard

| ID | Pillar | Preregistered Claim | Live Empirical Observation | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| **NOC-H01** | Pillar 1 | `GSE118797` SFL exhibits $\ge 95\%$ LOBO directional stability for the 12 NNK candidates. | Sign match = `360/360 (100.0%)`, `max |Δlog2FC| = 0.0` | **SUPPORTED** |
| **NOC-H02** | Pillar 1 | `DDIT4` retains 6/6 LOBO dual-method significance when switching SFL → 3′DGE (`GSE118798`). | `DDIT4` LOBO: SFL = `5/6`, 3′DGE = `0/6`; 3′DGE NNK dual-sig = `1` | **FALSIFIED** |
| **NOC-H03** | Pillar 1 | AALE 3-platform triad preserves `r >= 0.50` for BaP/CSC while auditing Affy NNK as `bot_MISS`. | SFL vs Affy: `HCRED BaP r = 0.345`, `CSC r = 0.344`, `NRF2×BaP r = 0.046`; Affy NNK = `bot_MISS` | **PARTIAL_OR_FALSIFIED** |
| **NOC-H04** | Pillar 2 | In Caco-2 (`GSE20993`), `TREAT log2(1.5)` reduces NDMA 24 h discoveries by $\ge 80\%$. | NDMA 24 h: `2,616 → 144` (−94.5%) | **SUPPORTED** |
| **NOC-H05** | Pillar 2 | Caco-2 nitrosamine gene concordance $r \ge 0.75$ while `GSEA + CAMERA(est)` collapses near zero. | Nitrosamine `r = 0.773–0.844`; `GSEA both = 87/350`; `GSEA+CAMERA(est) = 4/350` | **SUPPORTED** |
| **NOC-H06** | Pillar 2 | Relaxing `CAMERA` $\hat{\rho} \to 0.01$ or `FRY` rotation recovers $>5\times$ consensus pathways. | `CAMERA(est)=4` vs `CAMERA(0.01)=28` (7.0×) vs `FRY=77` (19.3×) | **SUPPORTED** |
| **NOC-H07** | Pillar 3 | Independent Human PHH NDEA shows strong gene concordance ($r \ge 0.30$) with Caco-2 NDEA. | `Caco-2 (20993)` vs `PHH NDEA`: gene `r = −0.039`, Hallmark NES `r = −0.174` | **FALSIFIED** |
| **NOC-H08** | Pillar 3 | Direct-acting MNU elicits stronger DE & BMD response in Human PHH (up to 10 mM) than NDEA. | `PHH MNU` FDR<0.05 = `9,336` (`2,910` BMD) vs `PHH NDEA` = `130` (`42` BMD) | **SUPPORTED** |
| **NOC-H09** | Pillar 3 | Cross-species `PHH NDEA` vs `PRH NDEA` (1:1 orthologs) shows Hallmark NES $r \ge 0.25$. | `PHH` vs `PRH NDEA`: gene `r = 0.143`, Hallmark NES `r = 0.285` | **SUPPORTED** |
| **NOC-H10** | Pillar 3 | Multi-dose tPOD estimates are sensitive to strict vs relaxed statistical stringency. | `PHH MNU` BMD genes: `6,624` strict vs `2,910` relaxed; `PRH NDEA`: `2,363` vs `565` | **SUPPORTED** |
| **NOC-H11** | Pillar 4 | $\ge 1$ of the 12 AALE NNK candidates passes all 3 cross-system/multi-dose tiers. | Genes scoring `3/3`: `[]`; max score = `2/3` | **FALSIFIED** |
| **NOC-H12** | Governance | ENTER-SIS 4.4 invariants (`BAR_INCREMENT=0`, `bot_MISS`, RFC 8259 JSON) hold strictly. | `BAR_INCREMENT=0`, `affy_nnk=bot_MISS`, `rat_invivo=bot_MISS`, 8/8 dual-mode pytest PASS | **SUPPORTED** |

---

## 6. Explicit Limitations, `bot_MISS` Boundaries & Package Contents

- **Assay & Upstream `bot_MISS` Boundaries:**
  1. `GSE118799` (Affymetrix HuGene 2.0 ST) did not assay `NNK` or the other 6 AALE genetic backgrounds (`CDKN2A`, `FAT1`, `FGFR1`, `NRG1`, `PIK3CA`, `CRISPR_CTL`), so Affymetrix NNK coverage is explicitly encoded as `bot_MISS [NOT_PROFILED]`.
  2. Open TG-GATEs Rat Liver *in vivo* raw archives (`E-MTAB-799` / `E-MTAB-800` on EBI FTP and `nitrosodiethylamine.Rat.in_vivo.Liver.Single.zip` on NBDC) experienced upstream HTTP 503 / archive transfer timeouts during live acquisition and are explicitly quarantined as `bot_MISS [PENDING_EXTERNAL]` rather than substituted or coerced to zero.
- **Included Deliverables (in ZIP archive & Google Drive):**
  - `NOC_6Dataset_Multilevel_Toxicogenomics_Summary.md` — this detailed scientific summary.
  - `NOC_6Dataset_Multilevel_Toxicogenomics_ENTER_SIS44.ipynb` — unified, Colab-ready Jupyter notebook implementing all 4 pillars and Drive caching.
  - `results/tables/` — all 17 live CSV tables covering Pillars 1–4.
  - `results/figures/` — all 5 publication-grade 300-DPI PNG figures (`fig1`–`fig5`).
  - `results/master_results_enter_sis44.json` & `results/sha256_manifest.json` — strict RFC 8259 master ledger and SHA-256 checksums.
  - `scripts/` — `step1_parsers.py`, `step2_stats_engine.py`, `step3_run_all_pillars.py`, and `test_noc_suite.py` (8/8 dual-mode pytest PASS).
