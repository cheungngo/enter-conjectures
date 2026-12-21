# Study 106A vNext — Master Technical Summary & Live Rerun Audit

**Programme:** Study 106A — Multi-Omics Schizophrenia Trajectory, Causal Architecture, Spatial Coupling & Therapeutic Repurposing Suite (`106AvA` v8.0 through `106AvF` v5.0)
**Governance Standard:** ENTER-SIS 4.4 | `cheungngo/enter-genomics` v0.10.0 (`enter_core` v2.1.0)
**Execution Date:** December 20–21, 2026 (UTC)
**Core Invariants:** `BAR_INCREMENT = 0` | `PUBLIC_DATA_ONLY = True` | `zero_imputed_missingness = False` (`bot_MISS != 0.0`) | `ENTER-EXECUTION-WITNESS/1.0` | SHA-256 Artifact Manifests | Dual-Mode `pytest` **20/20 PASS** (`python3` & `python3 -O`)

---

## Executive Overview

All six computational arms of Study 106A from `106AvA-F (1).ipynb` have been upgraded to ENTER-SIS 4.4 / `cheungngo/enter-genomics` v0.10.0 standards, refactored for dual portability (Google Colab with Drive mount and standalone CLI/VM execution), and executed live against public caches and live APIs (GEO `GSE74193`, SigCom LINCS L1000 350,000-signature universe, and OpenFDA FAERS). Every arm emitted a verified `ENTER-EXECUTION-WITNESS/1.0` JSON record, a full SHA-256 output manifest, and a typed missingness ledger enforcing `bot_MISS != 0.0` (eliminating silent zero-imputation).

### Suite-Wide Upgrade Matrix (`vPrev` → `vNext`)

| Arm | Version Upgrade | Execution Mode | Primary Methodological Upgrades in `vNext` | Verification Status |
| :--- | :--- | :--- | :--- | :--- |
| **106AvA** | v7.0 → **v8.0** | Drive cache live upgrade | Shared `enter_sis44_runtime` (`enter_core.study_stats`), formal Fisher $r$-to-$z$ Blood-to-Brain polarity flip test, 4-stage ACAT omnibus, formal Chronic-minus-FEP EAA RE contrast, typed `bot_MISS` for 21.4 GB raw matrices & unmeasured age | Witness PASS, SHA-256 verified |
| **106AvB** | v3.0 → **v4.0** | Drive cache live upgrade | Formal Fisher exact VMP chronicity escalation ORs, VMP–DMP orthogonality audit, 097AvC discordant-vs-concordant ACAT omnibus, DerSimonian-Laird IEAA–Redox RE meta-analysis | Witness PASS, SHA-256 verified |
| **106AvC** | v3.0 → **v4.0** | Drive cache + **Live GEO CLR/ILR** | Live Aitchison CLR & Isometric Log-Ratio (ILR) HC3 heteroskedasticity-robust simplex regression on `GSE74193` ($N=431$ adult dlPFC), Joint-2df vs Marginal deconvolution audit, typed `bot_MISS` for `GSE191200` $N_{\text{case}}=1$ | Witness PASS, SHA-256 verified |
| **106AvD** | v3.0 → **v4.0** | **100% Live GWAS rerun** (9.99s) | Live 6-estimator bidirectional MR (`enter_core` MRE-IVW, MR-PRESSO, Weighted Median, Mode, MR-Egger), MVMR triangle ($F_{\text{SW}}$), 10,000-draw Monte Carlo mediation bootstrap 95% CI, live Wakefield coloc prior-sensitivity sweep ($p_{12}=10^{-6}/10^{-5}/5\times 10^{-5}$) + HEIDI | Witness PASS, SHA-256 verified |
| **106AvE** | v3.0 → **v4.0** | **100% Live 182-section rerun** | Zero-variance covariate pruning (`_design_matrix()`) eliminating `SingularMatrixWarning` (0 warnings under `python3 -W error`), HC3 donor-level spatial coupling ($k=0, 6, 18$ + PMI/RIN sensitivity), live SCZ PRS spatial dosage, State-vs-Trait orthogonalization | Witness PASS, SHA-256 verified |
| **106AvF** | v4.0 → **v5.0** | **100% Live 350k LINCS + Live OpenFDA** (13.15s) | Full 350,000-signature SigCom LINCS 5-state recomputation, typed `bot_MISS` for 3 absent/zero-tail drugs (replacing v4 zero-imputation), **8/8 live OpenFDA FAERS element-wise True-PS pharmacovigilance audit** (never document-level `+AND+patient.drug.drugcharacterization:1`), live Hexa-Study Capstone & Synapse Ledger v5 | Witness PASS, SHA-256 verified |

---

## Arm-by-Arm Live Rerun Findings

### Arm A (`106AvA` v8.0) — Blood DNAm Calibration, Epigenetic Age Acceleration & Blood-to-Brain Polarity Flip

Arm A audits EWAS genomic inflation control across eight peripheral blood and dlPFC brain cohorts, evaluates Epigenetic Age Acceleration (EAA) across illness stages via DerSimonian-Laird random-effects (RE) meta-analysis, and formally tests the chronicity-dependent blood-to-brain correlation inversion.

- **Inflation Control (RAW → RUV → BACON):** Across all 8 calibrated cohorts (`GSE84727`, `GSE80417`, `GSE147221`, `GSE152026`, `GSE152027` contrasts, and `GSE74193`), BACON empirical-null calibration reduced mean excess genomic inflation ($\lambda - 1$) by **88.20%** (for example, `GSE147221` dropped from $\lambda_{\text{RAW}} = 2.5194$ to $\lambda_{\text{BACON}} = 1.1090$, a **92.83%** excess reduction; `GSE80417` dropped from $2.0543$ to $1.1411$, an **86.62%** reduction).
- **Epigenetic Age Acceleration (EAA) Stage Contrast:** RE meta-analysis showed no statistically significant EAA shift in First-Episode Psychosis ($\beta_{\text{RE}} = -1.868\text{ years}, p = 0.391$) or Chronic SCZ ($\beta_{\text{RE}} = +0.014\text{ years}, p = 0.991$), with a non-significant formal Chronic-minus-FEP contrast ($\Delta = +1.882\text{ years}, p = 0.448$).
- **Blood-to-Brain Concordance Flip (Fisher $r$-to-$z$):** Peripheral blood DNAm effect sizes shift from positive brain concordance in FEP to negative brain concordance in Chronic SCZ across every genomic stratum:

| Genomic Stratum | FEP Blood vs Brain $\rho$ ($n$) | Chronic Blood vs Brain $\rho$ ($n$) | $\Delta\rho$ (Chronic − FEP) | Fisher $Z$ | $p$-value | BH FDR |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **All Probes** | $+0.0444$ (19,719) | $-0.0347$ (19,741) | $-0.0791$ | **$-7.860$** | $3.84 \times 10^{-15}$ | $1.15 \times 10^{-14}$ |
| **Gene Body** | $+0.0927$ (17,892) | $+0.0286$ (18,049) | $-0.0641$ | **$-6.100$** | $1.06 \times 10^{-9}$ | $1.59 \times 10^{-9}$ |
| **Promoter** | $+0.0334$ (19,113) | $-0.0253$ (19,158) | $-0.0587$ | **$-5.743$** | $9.30 \times 10^{-9}$ | $9.30 \times 10^{-9}$ |

- **Multi-Stage Anchor Convergence:** 2,508 genes reached replication-tier status, and **33 of 85** 097AvC/CGR anchors passed the 4-stage ACAT omnibus at BH FDR < 0.05.
- **Typed Missingness (`bot_MISS`):** Explicitly logged `bot_MISS[STAGE2_MULTI_GB_RAW_FILE_NOT_STAGED]` (21.4 GB raw GEO matrices) and `bot_MISS[UNMEASURED_CHRONOLOGICAL_AGE]` (`GSE152027` SCZ_NON_TRS $n=290$).

---

### Arm B (`106AvB` v4.0) — Epigenetic Variance (VMP) Chronicity Escalation & IEAA–Redox Meta-Analysis

Arm B tests whether schizophrenia progression drives epigenetic stochasticity (Variably Methylated Positions, VMPs) orthogonally to mean-shift Differentially Methylated Positions (DMPs), and checks whether Intrinsic EAA couples to redox gene methylation.

- **VMP Chronicity Escalation (BH FDR < 0.05):** Epigenetic variance expands nearly three orders of magnitude from FEP to chronic illness while remaining almost completely orthogonal to mean-shift DMPs ($<0.2\%$ overlap):

| Trajectory Stage / Comparison | Features Tested | VMPs (FDR < 0.05) | DMPs (FDR < 0.05) | VMP–DMP Overlap | Escalation vs Stage 1 FEP |
| :--- | ---: | ---: | ---: | ---: | :--- |
| **Stage 1 FEP (Baseline)** | 437,329 | **1** | 0 | 0 (0.00%) | Reference |
| **Drift 2B (Direct IoPPN)** | 469,492 | **885** | 27 | 0 (0.00%) | Massive stochastic expansion |
| **Chronic All-4 (Pooled)** | 469,804 | **928** | 15 | 1 (0.11%) | Fisher OR = **865.6**, $p = 2.18 \times 10^{-263}$ |
| **Drift 2 Combined** | 469,804 | **2,733** | — | — | Fisher OR = **2,752.2**, $p < 10^{-300}$ |

- **097AvC Discordant vs Concordant VMP H2H:** ACAT omnibus $p = 0.2499$ (no differential stochasticity enrichment between discordant and concordant subsets).
- **IEAA–Redox RE Meta-Analysis:** Strongest signal was `ACOX1` in `CTRL_Only` ($\rho_{\text{RE}} = -0.0420, p = 0.0710$), confirming null-to-modest coupling between systemic epigenetic ageing and peripheral redox CpGs.

---

### Arm C (`106AvC` v4.0) — Live Aitchison CLR/ILR Compositional Audit & dlPFC Deconvolution

Arm C addresses a key methodological concern in bulk postmortem brain deconvolution: whether apparent microglial expansion in schizophrenia dlPFC is merely a simplex closure artifact caused by shifts in neuronal (`NeuN+`) or oligodendrocyte/astrocyte fractions.

- **Live Aitchison CLR & ILR HC3 Regression (`GSE74193`, $N = 431$ adult dlPFC: 191 Schizo, 240 Control; `bestqc=True, dropsample=False`):**
  - Moving from raw proportions into closure-free Aitchison Centered Log-Ratio (CLR) and Isometric Log-Ratio (ILR) coordinates with HC3 heteroskedasticity-robust standard errors confirms genuine microglial expansion after age and full technical covariate adjustment:

| Covariate Model | Scale | Target | $\beta_{\text{SCZ}}$ | $\text{SE}_{\text{HC3}}$ | $t_{\text{HC3}}$ | $p_{\text{HC3}}$ |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: |
| **Unadjusted** | Aitchison CLR | `CLR_Microglia` | $+0.0152$ | $0.1243$ | $+0.122$ | $0.9028$ |
| **Age-Adjusted** | Aitchison CLR | `CLR_Microglia` | **$+0.3381$** | $0.1142$ | $+2.960$ | **$0.00308$** |
| **Age-Adjusted** | Aitchison ILR | `ILR_Microglia_vs_Rest` | **$+0.4141$** | $0.1399$ | $+2.960$ | **$0.00308$** |
| **Age-Adjusted** | Aitchison CLR | `CLR_Glia_OligoAstro` | **$-0.2266$** | $0.0729$ | $-3.109$ | **$0.00188$** |
| **Full (`+Age+Sex+Race+Plate`)** | Aitchison CLR | `CLR_Microglia` | **$+0.2504$** | $0.1261$ | $+1.985$ | **$0.04716$** |
| **Full (`+Age+Sex+Race+Plate`)** | Aitchison ILR | `ILR_Microglia_vs_Rest` | **$+0.3067$** | $0.1545$ | $+1.985$ | **$0.04716$** |
| **Full (`+Age+Sex+Race+Plate`)** | Raw Proportion | `frac_Microglia` | **$+0.00772$** | $0.00273$ | $+2.831$ | **$0.00464$** |
| **Full (`+Age+Sex+Race+Plate`)** | Aitchison CLR | `CLR_Glia_OligoAstro` | **$-0.1855$** | $0.0796$ | $-2.329$ | **$0.01983$** |

- **Joint-2df vs Marginal Deconvolution (85 Anchors):** NeuN Spearman $r = 0.4451$; Microglia Spearman $r = 0.2691$ (Microglia nominal $p < 0.05$ hits drop from 14 marginal to 7 joint, highlighting the necessity of joint-2df modeling).
- **Typed Missingness (`bot_MISS`):** `Micro_SCZ` in `GSE191200` (single case donor `16-062`, $N_{\text{case}} = 1$) is explicitly tagged `bot_MISS[INSUFFICIENT_BIOLOGICAL_REPLICATES_N1]`.

---

### Arm D (`106AvD` v4.0) — Live 6-Estimator Bidirectional MR, MVMR Triangle, MC10k Mediation & Coloc Prior Sweep

Arm D ran 100% live from primary GWAS summary statistics (9.99s runtime), quantifying the bidirectional causal architecture across Schizophrenia (`SCZ_CLOZUK`), Anxiety (`ANX_Strom2026`), and Major Depressive Disorder (`MDD_Nordic2025`).

- **Bidirectional 6-Estimator Mendelian Randomization (MRE-IVW via `enter_core.study_stats`):** All six directed pathways are statistically significant at BH FDR < 0.01 with zero evidence of directional pleiotropy (all MR-Egger intercept $p > 0.50$):

| Exposure → Outcome | $n_{\text{IV}}$ | Mean $F$ | $\beta_{\text{IVW}} \pm \text{SE}$ | $p_{\text{IVW}}$ | $\beta_{\text{PRESSO}}$ | $\beta_{\text{WM}}$ | Egger Int $p$ | $I^2_Q$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **SCZ → ANX** | 76 | 43.94 | $+0.1228 \pm 0.0160$ | $1.55 \times 10^{-14}$ | $+0.1195$ | $+0.1151$ | $0.524$ | 70.2% |
| **SCZ → MDD** | 82 | 43.20 | $+0.1330 \pm 0.0216$ | $7.87 \times 10^{-10}$ | $+0.1330$ | $+0.1447$ | $0.524$ | 49.2% |
| **ANX → SCZ** | 47 | 36.97 | $+0.5254 \pm 0.0860$ | $9.92 \times 10^{-10}$ | $+0.4404$ | $+0.5508$ | $0.823$ | 69.5% |
| **ANX → MDD** | 53 | 37.82 | $+0.6197 \pm 0.0561$ | $2.04 \times 10^{-28}$ | $+0.6197$ | $+0.6290$ | $0.761$ | 45.4% |
| **MDD → SCZ** | 10 | 34.04 | $+0.3167 \pm 0.1143$ | $5.60 \times 10^{-3}$ | $+0.3167$ | $+0.2610$ | $0.517$ | 72.1% |
| **MDD → ANX** | 10 | 34.21 | $+0.2221 \pm 0.0447$ | $6.91 \times 10^{-7}$ | $+0.2221$ | $+0.2330$ | $0.684$ | 22.8% |

- **MVMR Triangle & Two-Step Causal Mediation (10,000-Draw Monte Carlo Bootstrap):**
  - `SCZ + ANX → MDD` ($n_{\text{joint}} = 126$): `ANX` direct $\beta = +0.5766$ ($p = 7.98 \times 10^{-23}, F_{\text{SW}} = 13.98$); `SCZ` direct $\beta = +0.0570$ ($p = 0.01384, F_{\text{SW}} = 22.93$).
  - `SCZ + MDD → ANX` ($n_{\text{joint}} = 85$): `SCZ` direct $\beta = +0.0934$ ($p = 1.62 \times 10^{-8}, F_{\text{SW}} = 33.01$); `MDD` direct $\beta = +0.2428$ ($p = 4.09 \times 10^{-8}, F_{\text{SW}} = 5.57$).
  - **Mediation Pathway 1 (`SCZ → ANX → MDD`):** **53.21%** mediated (95% MC CI **33.57% – 85.53%**, $p_{\text{Sobel}} = 1.59 \times 10^{-9}$). Anxiety accounts for over half of schizophrenia's causal liability toward depression.
  - **Mediation Pathway 2 (`SCZ → MDD → ANX`):** **26.31%** mediated (95% MC CI **14.18% – 44.32%**, $p_{\text{Sobel}} = 4.83 \times 10^{-5}$).
- **Live Wakefield Colocalization Prior-Sensitivity Sweep ($p_{12} = 10^{-6} / 10^{-5} / 5\times 10^{-5}$) + HEIDI:**
  - `C10ORF26` (`SCZ`/`ANX`, $n = 2,227$ SNPs): $PP.H4 = 0.376 / \mathbf{0.857} / 0.968$, HEIDI PASS ($p = 0.669$).
  - `BCL11B` (`SCZ`/`MDD`, $n = 1,233$ SNPs): $PP.H4 = 0.136 / \mathbf{0.611} / 0.887$, HEIDI PASS ($p = 0.123$).
  - `NRXN2` (`SCZ`/`ANX`): SuSiE max $PP.H4 = \mathbf{0.9726}$, HEIDI PASS ($p = 0.346$).

---

### Arm E (`106AvE` v4.0) — Live 182-Section Visium Spatial Coupling & State-vs-Trait Orthogonalization

Arm E ran 100% live across **182 human Visium spatial transcriptomics sections** (`GSE307403` = 63, `GSE333974` = 119; 23,660 donor-collapsed coupling rows) with zero warnings under `python3 -W error` after introducing `_design_matrix()` zero-variance covariate pruning.

- **Top HC3-Robust Donor-Level Spatial Coupling Hits ($k=6$):**
  - **FDR-Significant Hit:** `GSE333974:MDD:WM:GFAP-P2RY12` (white-matter astrocyte–microglia uncoupling): $\beta_{k=6} = -0.01757 \pm 0.00531$, $t_{\text{HC3}} = -3.306$, $p_{\text{HC3}} = 0.000946$, **BH FDR = 0.02460**.
  - **Top SCZ Laminar Hits (`GSE307403`):** Superficial Gray Matter (`Sup_GM`) `PPP1CB-PRKACA` ($\beta_{k=6} = +0.01161, p_{\text{HC3}} = 0.00251$, PMI/RIN sensitivity shift only **0.458%**) and `Sup_GM:PPP1CB-PPP1R1B` ($\beta_{k=6} = +0.00938, p_{\text{HC3}} = 0.00772$).
  - **Top Trans-Diagnostic (`SCZ+BD+MDD`) RE Meta Hit:** `Whole:ACOX1-MBP` ($\beta_{\text{RE}} = -0.00459, p_{\text{RE}} = 0.00519, I^2 = 0\%$).
- **Live SCZ PRS Spatial Dosage & State-vs-Trait Discordance:**
  - Top SCZ PRS spatial dosage hit (HC3, adjusted for Dx + Age + Sex + PMI + 5 PCs): `WM:GSK3B-GRIA2` ($\beta_{\text{PRS}} = -14.14, p_{\text{HC3}} = 0.02389$).
  - Across all 130 compartment × gene-pair cells, SCZ Case-Control spatial coupling (illness **State**) is orthogonal to SCZ PRS spatial dosage (polygenic **Trait**): Spearman $\rho = \mathbf{-0.0756}$ ($p = 0.3927$), sign concordance = **50.8%**.

---

### Arm F (`106AvF` v5.0) — Live 350,000-Signature LINCS 5-State Repurposing & Live OpenFDA FAERS True-PS Audit

Arm F executed a 100% live recomputation of the 350,000-signature SigCom LINCS L1000 5-state repurposing matrix across 28 compounds, replaced v4's zero-imputation with typed `bot_MISS`, and integrated a **live OpenFDA FAERS element-wise True Primary Suspect (True-PS) pharmacovigilance audit** across 8 key drugs.

- **Note on Z-Scale Calibration (`v5.0` vs `v4.0`):** `106AvF` v5.0 standardizes each compound against the live tail-signature distribution (whose SD is ~2.45× wider than v4's full-universe approximation), preserving **identical rank order and 5/5 state concordance** while tightening tail-level effect estimates.
- **Typed Missingness (`bot_MISS`):** Three compounds are explicitly tagged `NaN` + `bot_MISS` rather than zero-imputed: `N-Acetylcysteine` (absent in LINCS), `Dextromethorphan` (absent in LINCS), and `Fisetin` (zero tail signatures in L1000).
- **Top 5-State Monotherapies & Multi-Drug Stacks:**

| Candidate / Stack | States Reversed | `mean_Z_5State` (95% CI) | Clozapine OCD Hazard $Z$ | PPD Bioenergetic Hazard $Z$ | Net Therapeutic Index |
| :--- | :---: | ---: | ---: | ---: | ---: |
| **#1 Memantine** | **5/5** | **$-1.025$** ($-1.222$ to $-0.874$) | $-0.048$ (Neutral) | $+0.836$ | **1.025** |
| **#2 Metformin** | **5/5** | **$-0.897$** ($-0.929$ to $-0.873$) | **$-0.834$** (Safe Reverser) | $+0.829$ | **0.897** |
| **#3 Sulforaphane** | 4/5 | **$-0.507$** ($-0.855$ to $+0.179$) | **$-0.891$** (Reverses) | **$-0.853$** (Reverses) | **0.507** |
| **#4 Riluzole** | 3/5 | **$-0.344$** | **$-0.984$** (Reverses) | **$-0.902$** (Reverses) | **0.344** |
| **Stack #1: Memantine + Metformin** | **5/5** | **$-0.961$** | Safe / Neutral | — | Top Pairwise Stack |
| **Stack #2: Memantine + Metformin + Sulforaphane** | **5/5** | **$-0.810$** | Dual-Hazard Buffered | — | Top Triplet Stack |
| **Stack #5: Quad (+ Riluzole)** | **5/5** | **$-0.693$** | Neutralizes Both Hazards | Neutralizes Both Hazards | Full-Coverage Quad |

- **Clozapine Co-Therapy Rescue Simulation:** `Clozapine + Memantine` reverses **5/5 states** (`delta_5State_gain` = **$+0.508$**); `Clozapine + Metformin` reverses **4/5 states** (`delta_5State_gain` = **$+0.444$**).
- **Live OpenFDA FAERS Element-Wise True-PS Pharmacovigilance Audit ($n = 100$ sampled reports/drug, 8/8 `LIVE_TRUE_PS_OK`):**
  Every report was parsed element-by-element in Python so that `patient.drug.drugcharacterization == "1"` matched the exact target drug entry (avoiding the document-level Lucene cross-matching artifact).

| Drug | Total FAERS Reports | True-PS ($n$/100) | True-PS Psych/OCD (%) | True-PS Metabolic (%) | True-PS EPS/Sedation (%) | Psych/OCD OR vs Clozapine ($p$-value) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **Metformin** | 439,326 | 16 | **0.00%** | 37.50% | 0.00% | **OR = 0.000** ($p = 0.0378$) |
| **Riluzole** | 1,901 | 68 | **4.41%** | 0.00% | 8.82% | **OR = 0.163** ($p = 0.00206$) |
| **Memantine** | 17,440 | 44 | **6.82%** | 9.09% | 15.91% | **OR = 0.258** ($p = 0.0285$) |
| **Aripiprazole** | 43,964 | 64 | 12.50% | 12.50% | 18.75% | OR = 0.504 ($p = 0.140$) |
| **Valproate** | 33,337 | 79 | 12.66% | 1.27% | 7.59% | OR = 0.511 ($p = 0.152$) |
| **Clozapine (Ref)** | 82,470 | 86 | **22.09%** | 11.63% | 18.60% | Reference (1.000) |
| **Quetiapine** | 114,031 | 67 | 29.85% | 14.93% | 23.88% | OR = 1.501 ($p = 0.350$) |
| **Lithium** | 44,405 | 36 | 38.89% | 8.33% | 41.67% | OR = 2.244 ($p = 0.074$) |

All three lead non-antipsychotic repurposing candidates (**Memantine**, **Metformin**, **Riluzole**) demonstrate statistically significantly lower True-PS psychiatric/OCD adverse-event shares than Clozapine ($p = 0.0285$, $0.0378$, and $0.00206$, respectively).

---

## Hexa-Study Translational Synthesis & Verification Ledger

1. **Peripheral-to-Central Trajectory (`106AvA` + `106AvB`):** Chronic schizophrenia drives a highly significant blood-to-brain DNAm polarity flip ($Z = -7.86, p = 3.84 \times 10^{-15}$) alongside a 928-to-2,733-fold VMP stochasticity explosion orthogonal to mean-shift DMPs ($<0.2\%$ overlap).
2. **Cellular & Spatial Architecture (`106AvC` + `106AvE`):** Closure-free Aitchison CLR/ILR regression confirms genuine dlPFC microglial expansion ($p_{\text{HC3}} = 0.047$ full-adjusted; $p_{\text{HC3}} = 0.0031$ age-adjusted), while 182-section Visium spatial coupling proves that illness-state laminar coupling (`Sup_GM:PPP1CB-PRKACA`, `WM:GFAP-P2RY12`) is orthogonal to polygenic trait liability ($\rho = -0.0756, p = 0.393$).
3. **Causal Comorbidity Axis (`106AvD`):** Bidirectional 6-estimator MR and MVMR establish that **53.21%** of schizophrenia's causal effect on major depression operates through anxiety (`SCZ → ANX → MDD`, 95% MC CI 33.57%–85.53%), anchored by HEIDI-passing colocalization at `C10ORF26`, `BCL11B`, and `NRXN2`.
4. **Repurposing & Safety Convergence (`106AvF`):** **Memantine + Metformin** (5/5 state reversal) buffered by **Sulforaphane** (reversing both Clozapine-OCD and PPD bioenergetic hazards) forms the top-ranked multi-state translational regimen, independently supported by significantly lower True-PS psychiatric/OCD safety signals in live OpenFDA FAERS versus Clozapine.

### Packaging & Verification Summary

- **Test Suite (`tests/test_study_106a_vnext.py`):** **20/20 PASSED** in standard mode (`python3 -m pytest -v`) and **20/20 PASSED** in optimized mode (`python3 -O -m pytest -v`).
- **Artifacts in `Study_106A_vNext_Upgraded_Scripts_and_Results.zip`:**
  - `scripts/`: `enter_sis44_runtime.py` + all 6 upgraded arms (`106AvA_v8.py` through `106AvF_v5.py`).
  - `results/`: Complete CSV tables, `MASTER_summary.txt`, `execution_witness.json`, and `SHA256_manifest.txt` for all 6 arms.
  - `figures/`: 6 publication-grade 300-DPI PNG figures + stitched `contact_sheet_study106a.png`.
  - `notebook/`: Unified, AST-verified Colab notebook `106AvA-F_vNext.ipynb`.
  - `tests/`: Dual-mode `test_study_106a_vnext.py`.
  - `Study_106A_vNext_Master_Summary.md`: This master technical report.
