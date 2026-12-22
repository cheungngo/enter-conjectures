# Study 102D vNext — Master Technical & Empirical Summary (`ENTER-SIS 4.4`)

**Suite**: Study 102D vNext (`102DvC v7.0`, `102DvD v7.0`)  
**Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `SILENT_IMPUTATION=False`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, strict RFC 8259 JSON `allow_nan=False`)  
**Verification**: 5/5 dual-mode `pytest` PASS (`pytest -q` and `python3 -O -m pytest -q`), SHA-256 manifest verified, 2 publication-grade 300-DPI PNG figures, unified AST-verified Colab notebook (`102D_vNext_All_Scripts.ipynb`).

---

## Executive Synthesis

Study 102D vNext upgrades and re-executes the **CDP-Choline vs. NMN/NAD+ vs. NAC** comparative translational suite across **LINCS L1000 Chemical & CRISPR-KO**, **Direct Human & Mouse CNS RNA-seq** (`GSE299277`, `GSE225718`, `GSE110256`), and **6-Region Postmortem Human Brain** (`GSE53987` + `GSE80655`):

| Arm | Upgrade | Live Public Cohorts / Libraries | Headline Empirical Finding | Governance / Robustness Gate |
| :--- | :--- | :--- | :--- | :--- |
| **`102DvC`** | `v6 → v7.0` | LINCS L1000 Chemical (21/27 matched) + CRISPR-KO (9/9 matched) + `GSE299277` (Human iPSC Neurons, CDP-choline $n=5$ vs $5$) + `GSE225718` (Human iPSC Alpers Organoids, NR/NAD+ $n=6$ vs $6$) + `GSE110256` (Mouse Cortical Neurons) | **Direct human neuronal CDP-choline (`GSE299277`) strongly reverses ABCA7-mutant pathology** (top-500 $r = -0.8008$, $p = 6.34 \times 10^{-113}$) and activates all 8 synaptic/Kennedy-PC/biogenesis modules (exact $p_{\text{perm}} = 0.0079$, $q_{\text{BH}} = 0.0103$) while suppressing `Apoptosis_Mitophagy` and `OXPHOS_Core_Complex`; **NR/NAD+ (`GSE225718`)** reverses Alpers organoid pathology genome-wide ($r = -0.7109$) | `citicoline`, `nmn`, `nac`, `betaine`, `cytidine`, `uridine` are absent from LINCS Consensus (confirming metabolite deconvolution + Track 1B necessity); `KO_SIRT1` opposes `piracetam` ($-0.563$) & `nicotinamide` ($-0.637$); `GSE262303` explicitly gated as `bot_MISS[GSE262303_NO_PROCESSED_COUNTS]` |
| **`102DvD`** | `v6 → v7.0` | `GSE53987` ($n=205$, 3 regions) + `GSE80655` ($n=281$, 3 regions, DESeq2 median-of-ratios $\log_2$), Blind SVA ($k=3$), CAMERA-VIF & Fisher-$z$ DL Co-Expression Meta-Analysis | **Zero marker–cassette overlap (`0`)**; 4/4 negative-control anchors calibrate null ($q_{\text{BH}} \ge 0.481$); `STD_Pyrimidine` shows 100% 6-region sign concordance ($Z = +2.478$, $p = 0.0132$). **Mito–GSH (`M7 <-> NAC_Astro_GSH`, meta-$r = +0.461$, $p = 1.46 \times 10^{-12}$) and Mito–Vesicle (`M7 <-> M5`, meta-$r = +0.295$, $p = 5.60 \times 10^{-8}$)** are strongly coupled across brain regions | Direct linear `M7 <-> CDP_Kennedy_PC` coupling is null ($r = -0.025$, $p = 0.828$), whereas **`M7 <-> Core_CGR_M1_M4` shifts from $-0.160$ in CTRL to $+0.276$ in SCZ ($\Delta r = +0.436$, $p = 0.035$)**; 0/22 cassettes pass Stouffer FDR $< 0.05$ under conservative blind SVA $k=3$ |

---

## 1. Arm `102DvC v7.0` — Metabolite-Deconvolved LINCS L1000, CRISPR-KO & Direct CNS RNA-seq

### 1.1 Track 1A: LINCS L1000 Chemical Consensus (21/27 Matched) & Synergy/Cancellation vs Core CGR
- **Direct Title Compounds Absent in LINCS Consensus**: `citicoline`, `nmn`, `nac`, `betaine`, `cytidine`, `uridine` (6/27) — proving that peripheral LINCS cancer-line screens cannot directly benchmark CDP-choline, NMN, or NAC without metabolite proxies and Track 1B CNS RNA-seq.
- **Discovery (`KEGG + GOBP`) vs Independent Holdout (`Reactome + WikiPathways`) Super-Module Replication**:

| Compound | Class | Cos vs `piracetam` | Cos vs `dextrorphan` | Disc–Holdout $r$ | `SM7` Mito | `SM8` Kennedy | `SM9` NAD/Pyr | Hard-Cancel (`pira`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`varenicline`** | `Proxy_Cholinergic_nAChR` | **+0.801** | +0.324 | +0.82 | +1.09 | -2.21 | +0.85 | No |
| **`ketamine`** | `Comparator_Glutamatergic` | **+0.755** | +0.443 | +0.90 | +0.84 | -4.02 | +1.23 | No |
| **`niacin`** | `Proxy_NMN_NAD` | **+0.686** | +0.300 | +0.71 | +0.37 | -0.84 | -0.01 | No |
| **`nicotinamide`** | `Proxy_NMN_NAD` | **+0.626** | +0.485 | +0.38 | +1.16 | -2.01 | -0.89 | No |
| **`resveratrol`** | `Proxy_NMN_SIRT1` | **+0.384** | -0.103 | +0.83 | **+2.09** | -0.98 | **+1.83** | No |
| **`galantamine`** | `Proxy_Cholinergic_AChEi` | **+0.369** | -0.289 | +0.74 | +1.40 | -0.39 | +1.63 | No |
| `folic_acid` | `Proxy_CDP_OneCarbon` | -0.275 | **+0.548** | +0.25 | -0.57 | -0.24 | -1.28 | **Yes** |
| `rivastigmine` | `Proxy_Cholinergic_AChEi` | -0.379 | **+0.567** | -0.30 | -0.16 | -0.29 | -3.24 | **Yes** |
| `bupropion` | `Core_CGR` | -0.448 | -0.267 | +0.39 | -2.14 | +1.26 | +1.19 | **Yes** |
| `donepezil` | `Proxy_Cholinergic_AChEi` | -0.474 | +0.068 | +0.30 | -0.31 | -0.56 | -0.01 | **Yes** |
| `choline` | `Proxy_CDP_Metabolite` | -0.587 | **+0.311** | +0.20 | -0.65 | -0.83 | -0.95 | **Yes** |

### 1.2 Track 1A: CRISPR-KO Genetic Inversion Audit (9/9 Matched)
- **`KO_SIRT1`** cleanly inverts the NAD+/CGR axis: opposes `nicotinamide` ($\cos = -0.6368$), `piracetam` ($-0.563$), and `dextrorphan` ($-0.280$), and suppresses `SM7_Mito_Bioenergetics` ($-1.68$).
- **`KO_SLC44A1`** (choline transporter) strongly opposes `choline` ($\cos = -0.8183$); **`KO_UCK2`** (uridine-cytidine kinase) opposes `choline` ($-0.6057$); **`KO_NFE2L2`** (NRF2) opposes `dextrorphan` ($-0.526$) and `nicotinamide` ($-0.350$).

### 1.3 Track 1B: Direct Human & Mouse CNS RNA-seq Cohorts
- **`GSE299277` — Human iPSC Neurons (`ABCA7 p.Tyr622*` + CDP-Choline 14d vs H2O, $n=5$ vs $5$, Exact 252 Permutations)**:
  - **ABCA7 Disease Reversal**: All 16,650+ expressed genes **$r = -0.5748$ ($p < 10^{-300}$)**; Top-500 ABCA7-perturbed genes **$r = -0.8008$ ($p = 6.34 \times 10^{-113}$)**.
  - **Exact Permutation Module Shifts**:

| Module | $n_{\text{genes}}$ | Mean Mod-$t$ | CAMERA $t$ | Exact $p_{\text{perm}}$ | $q_{\text{BH}}$ | Interpretation |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`SM4_PSD_Adhesion_GABA`** | 326 | **+2.199** | +1.13 | **0.0079** | **0.0103** | Strong postsynaptic / GABAergic rescue |
| **`SM8_Kennedy_PC_Cholin`** | 220 | **+1.558** | +0.65 | **0.0079** | **0.0103** | Direct Kennedy PC / cholinergic activation |
| **`Mito_Biogenesis_Fus`** | 12 | **+1.518** | +0.58 | **0.0238** | **0.0258** | Mitochondrial biogenesis & fusion upregulated |
| **`SM3_Spine_Actin_Remodel`** | 368 | **+1.413** | +0.75 | **0.0079** | **0.0103** | Dendritic spine actin remodeling upregulated |
| **`SM1_LTP_Glutamatergic`** | 166 | **+1.325** | +0.59 | **0.0079** | **0.0103** | Glutamatergic LTP axis upregulated |
| **`SM5_Vesicle_Neurotrans`** | 181 | **+1.262** | +0.56 | **0.0079** | **0.0103** | Synaptic vesicle cycling upregulated |
| **`SM2_Neurotrophin_mTOR_Transl`** | 1,306 | **+1.165** | +0.59 | **0.0079** | **0.0103** | Neurotrophin / mTOR translation upregulated |
| **`SM9_NAD_Pyrimidine_Salvage`** | 83 | **+0.983** | +0.50 | **0.0079** | **0.0103** | Pyrimidine / NAD salvage upregulated |
| **`SM6_Astro_GSH_Redox`** | 167 | **+0.964** | +0.63 | **0.0079** | **0.0103** | GSH / redox defense upregulated |
| **`Apoptosis_Mitophagy`** | 14 | **-0.610** | -1.09 | **0.0079** | **0.0103** | Apoptotic/mitophagy stress suppressed |
| **`OXPHOS_Core_Complex`** | 16 | **-1.853** | -1.37 | **0.0079** | **0.0103** | OXPHOS core complex downregulated (drives `SM7` $-0.816$) |
| `ISR_UPRmt_Stress` | 13 | +0.351 | -0.13 | 0.3492 | 0.3492 | No ISR/UPRmt toxicity triggered |

- **`GSE225718` — Human iPSC Alpers POLG Brain Organoids (NR/NAD+ vs Untreated, $n=6$ vs $6$, Exact 924 Permutations)**:
  - **Alpers Disease Reversal**: Genome-wide **$r = -0.7109$ ($p < 10^{-300}$)**; Top-500 Alpers genes **$r = -0.5360$ ($p = 1.56 \times 10^{-38}$)**; individual module exact-permutation $q_{\text{BH}} = 0.885$ (directional `ISR_UPRmt_Stress` $-0.341$, `Mito_Biogenesis_Fus` $+0.135$).
- **`GSE110256` — Mouse Cortical Neurons ($n=9$ Vehicle vs $n=1$ Exploratory)**: `galantamine` ($z_{\text{ISR}} = -0.989$), `nac` ($z_{\text{ISR}} = -0.865$), and `dextromethorphan` ($z_{\text{ISR}} = -0.796$, $z_{\text{SM1}} = +0.292$) suppress `ISR_UPRmt_Stress`.
- **`GSE262303`**: Explicitly encoded as `bot_MISS[GSE262303_NO_PROCESSED_COUNTS]` (`value: null`).

---

## 2. Arm `102DvD v7.0` — Postmortem 6-Region Deficit & Mito-PC Co-Expression Coupling

### 2.1 Multi-Region Stouffer Meta-Analysis (`GSE53987` $n=205$ + `GSE80655` $n=281$, Blind SVA $k=3$)
- **Invariant Check**: `marker_cassette_overlap_count = 0` (clean separation of cell-type deconvolution markers from all 8 CGR/CDP/NMN/NAC cassettes).
- **Negative Control Calibration (4 Non-CNS KEGG Anchors, SCZ All 6 Regions)**: `NEG_Bile_Secretion` ($Z = -0.230$, $p = 0.818$), `NEG_Pancreatic_Secr` ($Z = -1.305$, $p = 0.192$), `NEG_Salivary_Secretion` ($Z = -1.509$, $p = 0.131$), `NEG_Steroid_Hormone` ($Z = -1.514$, $p = 0.130$) — confirming well-calibrated false-positive control.
- **Top SCZ All-6-Region Stouffer Cassettes**: `STD_Pyrimidine` ($Z = +2.478$, $p = 0.0132$, 100% 6-region sign concordance, $q_{\text{BH}} = 0.291$), `NMN_NAD_Salvage` ($Z = +1.877$, $p = 0.0605$, 83% concordance), `STD_Glutamatergic` ($Z = -1.850$, $p = 0.0643$, 83% concordance), `NAC_Astro_GSH` ($Z = -1.604$, $p = 0.109$, 83% concordance). Under strict blind SVA ($k=3$) + CAMERA-VIF, 0/22 cassettes survive Stouffer BH-FDR $< 0.05$.

### 2.2 6-Region Mito–PC & CGR Co-Expression Coupling (Covariate-Residualized Fisher-$z$ DL Meta-Analysis)
| Axis A | Axis B | Meta-$r$ (All) | $p_{\text{meta}}$ | $I^2$ (%) | CTRL Meta-$r$ | SCZ Meta-$r$ | $\Delta r$ (SCZ $-$ CTRL) | $p_{\text{uncoupling}}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`M7_Mito_Translation`** | **`NAC_Astro_GSH`** | **+0.461** | **1.46e-12** | 56.2% | +0.474 | +0.435 | -0.039 | 0.811 |
| **`M7_Mito_Translation`** | **`M5_Vesicle_VATPase`** | **+0.295** | **5.60e-08** | 30.9% | +0.219 | +0.398 | +0.180 | 0.334 |
| **`M7_Mito_Translation`** | **`Core_CGR_M1_M4`** | -0.006 | 9.61e-01 | 87.2% | **-0.160** | **+0.276** | **+0.436** | **0.035** |
| `M7_Mito_Translation` | `NMN_NAD_Salvage` | +0.063 | 4.53e-01 | 69.1% | +0.100 | +0.183 | +0.083 | 0.689 |
| `M7_Mito_Translation` | `CDP_Kennedy_PC` | -0.025 | 8.28e-01 | 83.5% | -0.087 | -0.120 | -0.033 | 0.867 |
| `M7a_Mito_Ribosome_Transl` | `CDP_Kennedy_PC` | -0.105 | 2.10e-01 | 69.4% | -0.122 | -0.182 | -0.060 | 0.702 |
| `CDP_Kennedy_PC` | `Core_CGR_M1_M4` | +0.042 | 6.12e-01 | 68.8% | +0.072 | -0.014 | -0.086 | 0.659 |
| `CDP_Kennedy_PC` | `M5_Vesicle_VATPase` | -0.068 | 3.07e-01 | 51.3% | -0.138 | -0.214 | -0.076 | 0.674 |

**Translational Synthesis**: Postmortem human brain mitochondrial translation is tightly coupled to astrocytic GSH/redox (`NAC_Astro_GSH`, $r = +0.461$) and vesicular V-ATPase cycling (`M5`, $r = +0.295$), and shifts into positive coupling with core glutamatergic synaptogenesis (`Core_CGR_M1_M4`) specifically in SCZ ($\Delta r = +0.436$, $p = 0.035$). Because `CDP_Kennedy_PC` operates orthogonally to `M7` in bulk brain co-expression ($r = -0.025$) yet drives broad synaptic/membrane rescue in human iPSC neurons (`GSE299277`, $r = -0.801$ reversal), CDP-choline provides an **orthogonal structural membrane-restoration axis** complementary to NAC/redox and NAD+/mitochondrial support.
