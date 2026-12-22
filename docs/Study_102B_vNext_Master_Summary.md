# Study 102B vNext (ENTER-SIS 4.4) — Master Summary

**Programme**: Cheung Glutamatergic Regimen (CGR) & Synapse Ledger (`cgr.grok.me`) — Five-Arm Multi-Omics Suite  
**Upgraded Suite**: `102BvB v3.0` · `102BvBp2 v2.0` · `102BvC v6.0` · `102BvD v8.0` · `102BvE v8.0`  
**Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `SILENT_IMPUTATION=False`, `BAR_INCREMENT=0`, `STRICT_RFC8259_JSON=True`, `SEED=20261222`)  
**Verification**: **5/5 arms PASS** · **6/6 dual-mode `pytest` PASS** (identical under `pytest` and `python3 -O -m pytest`) · **5 publication-quality 300-DPI PNG figures** · **All-in-one AST-verified Colab notebook (`102B_vNext_All_Scripts.ipynb`)** · **SHA-256 integrity manifest**

---

## 1. Executive Synthesis & Five-Arm Convergence Ledger

Study 102B vNext upgrades all five arms (`102BvB`, `102BvBp2`, `102BvC`, `102BvD`, `102BvE`) to **ENTER-SIS 4.4** and executes every arm live against open-access public datasets (GTEx v10 eQTL Catalogue R8 SuSiE credible sets, Open Targets v4 GraphQL, ChEMBL REST, STRING v12, Gandal 2018, PsychENCODE DER-13, GEO `GSE53987` & `GSE12649`, and LINCS L1000 Consensus Signatures). Across the **159-gene, 7-module CGR anchor backbone**, the five arms converge on three high-signal translational conclusions:

1. **Single-Variant SuSiE Causal Anchors Inside Core Synaptic Modules (`102BvB v3.0` & `102BvBp2 v2.0`)**: Live genome-wide GTEx v10 brain SuSiE fine-mapping resolves **61 credible sets across 25 CGR genes** (57 strong IVs with $F \ge 10$, 15 variants with $\text{PIP} \ge 0.50$, and **9 single-variant `cs_size=1` causal loci**), led by **`GRIA3` `rs113256877`** ($\text{PIP} = 1.000$ in both ACC BA24 ge and BA9 PFC sQTL), **`SLC1A3` `rs56256473`** ($\text{PIP} = 1.000, F = 113.57$), and **`SV2A` `rs577935`** ($\text{PIP} = 0.9999, F = 112.77$).
2. **Polygenic, Cutoff-Invariant Network Architecture & 3-to-4 Component CGR-Lite Elbow (`102BvC v6.0`)**: Live STRING v12 (`>=700` & `>=400`) + ChEMBL + Open Targets network pruning passes **ENTER M2+M7+M8** (`POLYGENIC_PASS` $\eta_1 = 0.190 < 0.25$; cutoff-invariant $\text{RVW} = 0.111 \le 0.15, \rho = 0.853$). Only **`Core_Piracetam`** ($Z = +4.14, q_{\text{BH}} = 0.036$) and **`Core_DXM`** ($Z = +2.26, q_{\text{BH}} = 0.036$) pass 1,000-permutation degree-matched FDR < 0.05, and a **4-component CGR-Lite stack (`Core_DXM + Core_CYP2D6i + Core_Piracetam + cAMP_Sceletium`) retains 94.24% of full 12-component coverage** (3-component core retains 92.47%).
3. **Presynaptic Vesicle Convergence & Non-SSRI CYP2D6i Superiority (`102BvD v8.0` & `102BvE v8.0`)**: Across 3 independent cortical cohorts (Gandal 2018, PsychENCODE DER-13 signed hypergeometric, and `GSE53987` CAMERA-VIF), **`05_Vesicles` is the #1 pan-psychiatric downregulated CGR module (3/3 cohorts negative, Stouffer $Z = -2.116, p = 0.0343$)**. On live LINCS L1000 3-cohort cortical reversal (`Gandal` + `GSE53987` + `GSE12649`), FDA benchmarks **`Aripiprazole`** ($Z = +2.86, q = 0.036$), **`Ketamine`** ($Z = +2.39, p = 0.0085$), and **`Roflumilast`** ($Z = +1.91, p = 0.0284$) lead globally, while among CYP2D6 inhibitors **`Quinidine` ($Z = +1.74$, 3/3 positive)** and **`Bupropion` (2/3 positive)** strongly outperform SSRI/SNRI CYP2D6 inhibitors (`Fluoxetine`, `Duloxetine`, `Paroxetine` — all 0/3 positive).

| Arm | Upgraded Version | Live Public Datasets | Flagship Empirical Result | Status |
| :--- | :--- | :--- | :--- | :--- |
| **102BvB** | `v3.0` (from v2) | GTEx v10 SuSiE (`QTD000176`/`180`/`181`/`146`/`147`) + Open Targets v4 (`MDD`/`BIP`/`SCZ`/`OCD`) | **159/159 CGR genes** mapped; **61 brain SuSiE credible sets** across 25 genes (**57 strong IVs $F \ge 10$**); highest causal density in `03_Actin_spine` (29.2%) & `06_Astro_Glu_Redox` (23.5%) | **PASS** |
| **102BvBp2** | `v2.0` (from v1) | GTEx v10 5-Dataset Brain SuSiE Fine-Mapping (1,379 variants scanned) | **9 single-variant (`cs_size=1`) causal loci** (`GRIA3`, `SLC1A3`, `SV2A`, `ACTB`, `PLD2`, `RAC1`, `ACTG1`); **179 cross-region replicated variants** across 6 genes (`CYP2D6` in 4 datasets) | **PASS** |
| **102BvC** | `v6.0` (from v5-enter) | ChEMBL (34 mols, 107 targets) + Open Targets v4 + STRING v12 (`>=700`: 1,389 edges; `>=400`: 3,476 edges) | **ENTER M2+M7+M8 `POLYGENIC_PASS`** ($\eta_1 = 0.190$) & **cutoff-invariant** ($\text{RVW} = 0.111, \rho = 0.853$); `Core_Piracetam` ($Z = +4.14, q = 0.036$) & `Core_DXM` ($Z = +2.26, q = 0.036$); **CGR-Lite k=4 retains 94.24%** | **PASS** |
| **102BvD** | `v8.0` (from v7.1) | Gandal 2018 ($26,523$ genes) + PsychENCODE DER-13 ($7,551$ DEX rows) + `GSE53987` ($n=205$, CAMERA-VIF) | **`05_Vesicles` downregulated in 3/3 independent cohorts** (Stouffer $Z = -2.116, p = 0.0343$; Gandal SCZ $-4.86$, BD $-4.92$; GSE53987 BA46 SCZ $-2.50$, Hipp $-1.52$) | **PASS** |
| **102BvE** | `v8.0` (from v7.1) | LINCS L1000 Consensus Sigs vs Gandal 2018 + `GSE53987` BA46 + `GSE12649` BA46 ($n=102$) | 500-compound competitive null: **`Aripiprazole`** ($Z = +2.86, q = 0.036$), **`Ketamine`** ($Z = +2.39$), **`Roflumilast`** ($Z = +1.91$), **`Quinidine`** ($Z = +1.74$) top 3/3 positive; SSRI/SNRI CYP2D6is 0/3 positive | **PASS** |

---

## 2. Arm-by-Arm Technical Results

### 2.1 Arms `102BvB v3.0` & `102BvBp2 v2.0` — Live GTEx v10 SuSiE Fine-Mapping & Open Targets v4
- **Upgrades**: Replaced static summary caches with live genome-wide **eQTL Catalogue R8 (GTEx v10) SuSiE credible sets** across five brain datasets (`QTD000176` BA9 PFC ge $n=268$, `QTD000180` BA9 PFC LeafCutter sQTL $n=268$, `QTD000181` Hippocampus ge $n=254$, `QTD000146` Amygdala ge $n=180$, `QTD000147` ACC BA24 ge $n=213$) intersected against all **159/159 Ensembl GRCh38 CGR anchor genes** and live Open Targets v4 4-disorder (`MDD`, `BIP`, `SCZ`, `OCD`) scores. Multi-GB Stage-2 BrainMeta/PGC SMR and Bryois/1KG-LD archives are explicitly gated with `bot_MISS[STAGE2_DRIVE_*]` sentinels.
- **Top Single-Variant (`cs_size = 1`) Fine-Mapped Causal eQTL/sQTLs**:

| Brain Dataset | Gene | CGR Module | Lead rsID | CS Size | SuSiE PIP | $p$-value | $F$-stat |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| `ACC_BA24_ge` (`QTD000147`) | **`GRIA3`** | `01_LTP_init` | `rs113256877` | 1 | **1.0000** | $9.47 \times 10^{-10}$ | 49.03 |
| `BA9_PFC_sQTL` (`QTD000180`) | **`SLC1A3`** | `06_Astro_Glu_Redox` | `rs56256473` | 1 | **1.0000** | $1.78 \times 10^{-19}$ | 113.57 |
| `BA9_PFC_sQTL` (`QTD000180`) | **`GRIA3`** | `01_LTP_init` | `rs113256877` | 1 | **1.0000** | $1.15 \times 10^{-8}$ | 40.28 |
| `ACC_BA24_ge` (`QTD000147`) | **`ACTB`** | `03_Actin_spine` | `rs852526` | 1 | **1.0000** | $8.46 \times 10^{-15}$ | 88.44 |
| `BA9_PFC_sQTL` (`QTD000180`) | **`SV2A`** | `05_Vesicles` | `rs577935` | 1 | **0.9999** | $2.75 \times 10^{-19}$ | 112.77 |
| `BA9_PFC_sQTL` (`QTD000180`) | **`PLD2`** | `01_LTP_init` | `rs3764897` | 1 | **0.9998** | $8.18 \times 10^{-10}$ | 46.63 |
| `ACC_BA24_ge` (`QTD000147`) | **`RAC1`** | `03_Actin_spine` | `rs836550` | 1 | **0.9963** | $1.31 \times 10^{-13}$ | 78.81 |
| `ACC_BA24_ge` (`QTD000147`) | **`ACTG1`** | `03_Actin_spine` | `rs11871781` | 1 | **0.9839** | $1.75 \times 10^{-13}$ | 78.53 |

- **Cross-Region Replication**: 179 fine-mapped variants replicate across $\ge 2$ brain datasets (6 CGR genes), led by `CYP2D6` (`rs133352`/`rs133353` across 4 datasets: Amygdala, BA9 ge, BA9 sQTL, Hippocampus; $p = 3.64 \times 10^{-12}$) and `GRIA3` `rs113256877` (ACC BA24 ge + BA9 sQTL, both $\text{PIP} = 1.000$).

### 2.2 Arm `102BvC v6.0` — Live ChEMBL + Open Targets + STRING v12 Network Pruning & ENTER M2+M7+M8
- **Upgrades from v5-enter**: Executed 100% live on ChEMBL (34 molecules $\to$ 107 unique human targets), Open Targets v4 (`MDD`/`BIP`/`SCZ`/`OCD`), and STRING v12 (`score >= 700`: 1,389 edges; `score >= 400`: 3,476 edges), preserving the `string400_pk` PK-gate fix and fixed-denominator hop monotonicity (`d=0 <= d<=1 <= Full Graph`), and running **ENTER M2+M7+M8** live on the empirical STRING graphs.
- **ENTER M2+M7+M8 Structural Audit**:
  - **Spectral Paving**: 4 balanced blocks, max block normalized Laplacian operator norm $= 2.000$.
  - **W+/- Jordan Hub Leverage**: $\eta_1 = 0.1901 < 0.25 \implies$ **`POLYGENIC_PASS`** (not single-hub dominated).
  - **Cutoff Sensitivity (STRING 700 vs 400)**: **$\text{RVW} = 0.1111 \le 0.15$**, **Spearman $\rho = 0.8531$** $\implies$ **cutoff-invariant**.
- **1,000-Permutation Degree-Matched Irreplaceability (PK-Gated)**:
  - **FDR < 0.05**: **`Core_Piracetam`** ($Z = +4.14, p = 0.0050, q_{\text{BH}} = 0.0360, \Delta = +0.0241$) and **`Core_DXM`** ($Z = +2.26, p = 0.0060, q_{\text{BH}} = 0.0360, \Delta = +0.0587$).
  - **Nominal / PK-Gated Support**: `cAMP_Sceletium` ($Z = +2.60, p = 0.0210, q = 0.0839$), `Core_CYP2D6i` ($Z = +2.46, \Delta_{\text{PK}} = +0.0378$), `NAC` ($Z = +1.82, p = 0.0559$).
  - **Citicoline Dual-Axis**: Full 8-gene CDP-choline axis $\Delta = +0.00469$ vs Kennedy-only 4-gene $\Delta = +0.00078$ (6.0× larger with `CHRNA7`/`P2RY2`/`SLC5A7`).
- **Greedy Backward CGR-Lite Trajectory (`k = 12 -> 1`)**:
  - Full 12-component coverage = **`0.8499`** (100.0%).
  - **k = 6** (`Core_DXM, Core_CYP2D6i, Core_Piracetam, cAMP_Sceletium, L_Glutamine, cAMP_Forskolin`): **`0.8223` (96.75%)**.
  - **k = 4** (`Core_DXM, Core_CYP2D6i, Core_Piracetam, cAMP_Sceletium`): **`0.8010` (94.24%)**.
  - **k = 3** (`Core_DXM, Core_CYP2D6i, Core_Piracetam`): **`0.7859` (92.47%)**.
  - **k = 1** (`Core_DXM` alone, PK-attenuated): **`0.6268` (73.75%)**.
- **CYP2D6i Swap & FDA Phase-4 Single-Molecule Benchmark**:
  - **CYP2D6i Network Swap**: `paroxetine` (solo `0.6932`, stack `0.8612`) and `duloxetine` (solo `0.6421`, stack `0.8627`) yield the highest direct PPI coverage, whereas `bupropion` (`0.4135` solo) and `quinidine` (`0.4347` solo) contribute primarily via the DXM PK gate ($\Delta_{\text{PK}} = +0.0378$).
  - **Top FDA Phase-4 Single-Molecule Benchmarks**: **`KETAMINE`** (`0.6964`, 6 anchors: `CACNA1C, GRIN1, GRIN2A–D`), **`ROFLUMILAST`** (`0.6924`, `PDE4A–D`), **`MEMANTINE`** (`0.6884`, `GRIN1, GRIN2A–D`), **`FLUVOXAMINE`** (`0.6824`, `SIGMAR1, SLC6A4`) — all significantly below the CGR-Lite k=3/k=4 stack (`0.7859`–`0.8010`).

### 2.3 Arm `102BvD v8.0` — Live Pan-Brain Psychiatric CGR Synapse Ledger
- **Upgrades from v7.1**: Live integration of **Gandal 2018** ($26,523$ genes), **PsychENCODE DER-13** ($7,551$ categorical Disorder DEX rows scored via exact signed hypergeometric Z `z_up - z_down`), and **`GSE53987`** ($n=205$, BA46 PFC & Hippocampus scored via CAMERA-style inter-gene correlation VIF-adjusted Z-scores). Multi-GB SEA-AD 10-region S3 h5ad files are explicitly gated via `bot_MISS[STAGE2_SEAAD_10REGION_S3_H5AD]`.
- **3-Cohort CGR 6-Module Synapse Ledger**:
  - **`05_Vesicles`** (**#1, 3/3 cohorts downregulated**, Stouffer $Z = -2.116, p = 0.0343$): Gandal pan-Z $= -1.63$ (SCZ $-4.86$, BD $-4.92$, ASD $-3.54$), PsychENCODE DER-13 pan-Z $= -0.57$ (ASD $-1.71$), `GSE53987` BA46 CAMERA-Z $= -1.46$ (SCZ $-2.50$, BD $-1.88$) and Hippocampus $= -1.52$.
  - **`04_Adhesion_PSD`** (2/3 downregulated, Stouffer $Z = -0.622$): Gandal pan-Z $= -2.14$ (BD $-3.53$, SCZ $-3.04$, ASD $-2.89$, MDD $-2.03$).
  - **`01_LTP_init`** (2/3 downregulated, Stouffer $Z = -0.409$): Gandal pan-Z $= -1.09$ (BD $-2.77$, SCZ $-1.88$); DER-13 SCZ $-0.96$, ASD $-0.99$.
  - **`02_TrkB_mTOR`** (2/3 downregulated): Gandal MDD $Z = -3.72$, `GSE53987` BA46 MDD CAMERA-Z $= -0.94$.

### 2.4 Arm `102BvE v8.0` — Live LINCS L1000 3-Cohort Cortical Reversal Benchmark
- **Upgrades from v7.1**: Live execution across **3 independent cortical cohorts** (`Gandal 2018` pan-psychiatric + `GSE53987` BA46 PFC + `GSE12649` BA46 PFC $n=102$) using live **LINCS L1000 Chemical Perturbation Consensus Signatures** calibrated against a **500-compound empirical competitive null** (`p_comp`, Stouffer 3-cohort Z, BH & BY FDR, and exact LOO-3 driver ablation). Agents absent from the LINCS Consensus GMT (`dextromethorphan`, `acetylcysteine`, `citicoline` GSE299277) are explicitly flagged via `bot_MISS[...]`.
- **Top 3-Cohort Reversal Leaderboard & CYP2D6i Head-to-Head**:
  - **Top 4 Overall (all 3/3 cohorts positive)**: **`Aripiprazole`** ($Z = +2.86, q_{\text{BH}} = 0.0360$, Gandal rev $+0.569$, LOO-3 $+0.479$), **`Ketamine`** ($Z = +2.39, p = 0.0085$, GSE53987 $+0.482$), **`Roflumilast`** ($Z = +1.91, p = 0.0284$, Gandal $+0.350$), and **`Quinidine`** ($Z = +1.74, p = 0.0410$, GSE53987 $+0.408$).
  - **CYP2D6i Transcriptomic Reversal vs Network Coverage Trade-Off**: Whereas `paroxetine` and `duloxetine` scored highest on static PPI proximity in `102BvC`, their live LINCS L1000 transcriptional signatures fail to reverse cortical psychiatric pathology across all 3 cohorts (`Paroxetine`: 0/3 positive, $Z = -6.69$; `Duloxetine`: 0/3 positive, $Z = -2.18$; `Fluoxetine`: 0/3 positive, $Z = -1.23$). In contrast, **`Quinidine` (3/3 positive, $Z = +1.74$)** and **`Bupropion` (2/3 positive, Gandal $+0.284$)** avoid transcriptional backfire—directly validating CGR's selection of **bupropion (or quinidine)** over SSRI/SNRI CYP2D6 inhibitors.

---

## 3. Packaged Deliverables & Verification Inventory

All scripts, live outputs, 300-DPI figures, dual-mode tests, and the unified all-in-one Colab notebook are archived in **`Study_102B_vNext_Scripts_and_Results.zip`** and synced to Google Drive under `102_synapse/102B_vNext_results`:

- `notebooks/102B_vNext_All_Scripts.ipynb` — Single AST-verified Colab notebook containing all upgraded 102B scripts, live hydrator, orchestrator, and dual-mode tests
- `src/enter_102b/{governance.py, arms_b_bp2.py, arm_c.py, arms_d_e.py, figures.py}` — Modular ENTER-SIS 4.4 package
- `scripts/run_102b_vnext.py` — End-to-end deterministic runner (completed in **72.71 s**)
- `tests/test_102b_vnext.py` — **6/6 PASS** under both `pytest -q` and `python3 -O -m pytest -q`
- `results/*.json` & `results/*.csv` — Strict RFC 8259 JSON summaries, full tabular outputs, and `SHA256_MANIFEST.json`
- `results/figures/fig1_102BvB_susie_opentargets.png` through `fig5_102BvE_lincs_reversal.png` — 5 publication-quality 300-DPI PNG figures
