# Programme EC-2026 — Suite `087G` (v2.0) Master Summary

**Cross-NCD Heart–Vascular–Neurodegenerative–Psychiatric Molecular Resilience Atlas**  
**Governance Standard:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `bot_MISS != 0.0`, `BAR_INCREMENT=0`)  
**Execution Status:** **13/13 Studies PASS (`087Gv0` + `087GvA`–`087GvL`)** · **8/8 Dual-Mode `pytest` PASS** (`pytest` & `python3 -O -m pytest`) · **8 Publication-Quality 300-DPI Figures** · **69 SHA-256-Verified Files**

---

## 1. Executive Overview & Key Empirical Breakthroughs

Suite `087G` (v2.0) upgrades and executes the complete 13-study cross-NCD molecular resilience programme using **100% open-access public data** hydrated live from NCBI GEO, Broad MitoCarta 3.0, Reactome, GTEx v8, eQTL Catalogue Release 8 (GTEx v10 Tabix), AnAge, GWAS Catalog v2, Figshare (PGC MDD 2025 & Manzoni 2024 FTD), OpenFDA FAERS, ChEMBL, and ClinicalTrials.gov v2. Heavy multi-GB archives (full genome-wide GWAS summary-stat tarballs, 1.5 GB GTEx sample-level TPM, Bryois per-chromosome archives, snRNA-seq TARs, and LINCS GCTX) are explicitly gated as `bot_MISS[STAGE2_HEAVY_ARCHIVE_GATED]` in sandbox execution and supported via `ENABLE_STAGE2_HEAVY_ARCHIVES = True` in the accompanying Google Colab notebook (`Programme_087G_13Studies.ipynb`).

### Headline Live Findings
1. **Cross-Dementia Molecular Concordance Survives Dominant-Locus Removal (`087GvA`, `087GvG`, `087GvH`)**: Across the frozen 42-module pathway backbone (`087G-M42`, 4,189 unique genes), human postmortem **AD vs FTLD-U** ($r = +0.8034$, 95% CI $[+0.6576, +0.8846]$, $p_{\text{emp,10k}} = 0.0001$, FDR $q = 0.0002$), **AD vs VaD** ($r = +0.7350$, $q = 0.0002$, sign concordance 95.24%), and **VaD vs FTLD-U** ($r = +0.4657$, $q = 0.00315$) are strongly concordant after strict donor-level technical-replicate collapse (`GSE122063`: 136 raw samples → 31 unique donors) and remain virtually unchanged after removing all 10 mandatory dominant loci (`APOE/TOMM40`, `MAPT`, `MOBP`, `CR1`, `MHC/HLA`, `TBK1`, `SNCA`, `GBA1`, `BIN1`, `TMEM175`; $|\Delta r| \le 0.0191$ across all 6 contrasts).
2. **Atrial Cohort Heterogeneity Exposes a Critical Cardiac Caveat (`087GvA`, `087GvG`)**: While paired left-vs-right atrial chambers within `GSE79768` are strongly concordant ($r = +0.6344$, $p = 6.44 \times 10^{-6}$), **independent AF cohorts `GSE2240` (permanent AF RAA) vs `GSE79768` (persistent AF valvular LA/RA) are negatively correlated across `087G-M42`** ($r = -0.5762$, $q = 0.0002$, sign concordance 23.81%). This directly validates the v2.0 mechanistic ceiling against inferring a universal heart-to-brain transcriptional cascade from single cross-sectional atrial cohorts.
3. **Widespread Tissue-Dependent Splicing vs. Expression Divergence (`087GvD`, `087GvE`)**: Live Tabix queries against **eQTL Catalogue Release 8 (GTEx v10)** across Brain Frontal Cortex ($n=268$), Heart Atrial Appendage ($n=459$), and Artery Aorta ($n=472$) uncovered **9 `SPLICING_DOMINANT`** and **13 `EXPRESSION_DOMINANT`** gene-tissue pairs across 14 flagship loci — including striking cross-tissue regulatory switches:
   - **`MAPT`**: `SPLICING_DOMINANT` in Brain Frontal Cortex ($-\log_{10} p_{\text{sQTL}} = 9.80$ vs eQTL $3.06$), flipping to `EXPRESSION_DOMINANT` in Heart Atrial Appendage ($-\log_{10} p_{\text{eQTL}} = 24.11$ vs sQTL $0.00$) and Artery Aorta ($11.74$ vs $0.00$).
   - **`CD40`**: `EXPRESSION_DOMINANT` in Brain Frontal Cortex ($4.55$ vs $0.00$), flipping to `SPLICING_DOMINANT` in Heart Atrial Appendage ($13.68$ vs $3.54$) and Artery Aorta ($16.08$ vs $8.33$).
   - **`SRL` (Sarcalumenin)**: Strongly `SPLICING_DOMINANT` in Heart Atrial Appendage ($-\log_{10} p_{\text{sQTL}} = 34.17$ vs eQTL $6.66$).
   - **`NDUFS2`**: `SPLICING_DOMINANT` in both Heart Atrial Appendage ($15.03$ vs $3.24$) and Artery Aorta ($15.79$ vs $2.59$).
   - **`MOBP` ($10.52$ vs $2.57$) and `YPEL3` ($9.37$ vs $1.68$)**: `SPLICING_DOMINANT` in Brain Frontal Cortex.
4. **OXPHOS Abundance Confounds Between-Tissue MitoRNA Maintenance (`087GvI`)**: Across 54 GTEx v8 tissues, OXPHOS (`M13`) explains **$R^2 = 0.3928$** ($r = 0.6267, p = 3.99 \times 10^{-7}$) of between-tissue MitoRNA (`M11`) variance, while CCT/TRiC 8-subunit mRNA co-expression reaches mean $r = 0.9168$ and AnAge mammalian allometry across $n = 1,023$ species yields $r = 0.7058$ ($p = 4.67 \times 10^{-155}$).
5. **Opposing Cross-Tissue Perturbation Polarity ("Dual-Backfire", `087GvJ`)**: Live **Semaglutide multi-tissue organ-chip (`GSE330098`)** is classified **`MIXED_DIRECTION`** — `Pancreatic_Islet` reverses AD ($R_{\text{rev}} = +0.0663, p = 1.15 \times 10^{-13}$) and VaD ($R_{\text{rev}} = +0.0749, p = 4.98 \times 10^{-17}$), whereas `Gut_Epithelium` ($R_{\text{rev,AD}} = -0.0457$) and `Skeletal_Myoblast` ($R_{\text{rev,AF}} = -0.0610, R_{\text{rev,AD}} = -0.0421$) show disease-aligned shifts. Live **human NMN RCT (`GSE157988`)** modestly reverses `AF_GSE79768` ($R_{\text{rev}} = +0.0546, p = 3.91 \times 10^{-9}$) but aligns with AD/VaD/FTLD-U signatures ($R_{\text{rev}} = -0.1166$ to $-0.0893$).
6. **Severe Primary-Suspect Inflation in OpenFDA FAERS & 16.8× Trial Coverage Gap (`087GvK`)**: Across **21,054,159 FAERS reports**, element-wise `patient.drug[]` inspection proves naive document-level `AND drugcharacterization:1` inflates primary-suspect counts by **1.41× (`empagliflozin`) to 7.68× (`niacin`, only 13% true PS vs 99.9% doc-level)**. Live ClinicalTrials.gov v2 exposes a **16.8× trial gap** between AD (4,374), AF (4,263), and MDD (3,902) versus LBD (260), FTD (470), and VaD (473).
7. **Anti-Hype Predictive Benchmark Discipline (`087GvL`)**: Under strictly leakage-free nested donor-grouped CV (zero donor overlap, training-only `StandardScaler`), the 46-gene flagship panel achieves high raw AUROC in `ML04` AF (`GSE2240`: **0.9900**), `ML03` FTLD-U (`GSE13162`: **0.8431**), and `ML01` VaD vs AD (`GSE122063`: **0.7396**), **yet fails to beat 500 size-matched random gene panels at $p < 0.05$** (`ML04` $p = 0.0719$, `ML01` $p = 0.2096$, `ML03` $p = 0.7046$) because transcriptome-wide disease remodeling elevates random 41-gene baselines to mean AUROC 0.866–0.921. Zero-shot external AF transport (`ML05`: `GSE2240` → `GSE79768`) yields AUROC **0.7857** with poor threshold calibration (balanced accuracy 0.4167, MCC −0.3118). Accordingly, `087G-H23` is honestly adjudicated **`STATISTICALLY_NULL`**.

---

## 2. Study-by-Study Empirical Ledger (`087Gv0` + `087GvA`–`087GvL`)

### Preflight — `087Gv0`: Public Data Manifest & Metadata Reconciliation
- **Local Public Files Verified**: 18/18 `ELIGIBLE` (all `.gz` archives verified via `gzip`, SHA-256 recorded in `087Gv0_PUBLIC_DATA_MANIFEST.tsv`).
- **Frozen Pathway Backbone (`087G_M42.gmt`)**: 42 modules, **4,189 unique HGNC genes**, constructed live from Broad `Human.MitoPathways3.0.gmx` and `ReactomePathways.gmt.zip` + canonical anchors. Pairwise Jaccard overlap saved to `087G_M42_JACCARD_OVERLAP.csv`.
- **GWAS Sample-Size Reconciliation (Live GWAS Catalog v2 + Figshare)**:
  - `AF` (`GCST006414`): 60,620 EUR cases / 970,216 EUR controls ($N_{\text{eff}} = 228,236$).
  - `AD` (`GCST90027158`): 39,106 clinical + 46,828 proxy EUR cases / 401,577 controls ($N_{\text{eff,clin}} = 142,543$).
  - `VaD` (`GCST90473240`): 2,074 NFE cases / 456,366 controls ($N_{\text{eff}} = 8,258$; replaces restricted MEGAVCID).
  - `FTD` (Manzoni 2024, UCL RDR `25600692`): 4,685 cases / 15,308 controls ($N_{\text{eff}} = 14,347$; resolves legacy 3,756 vs 3,526 vs 4,685 drift).
  - `ALS` (`GCST90027164` EUR): 27,205 EUR cases / 110,881 controls ($N_{\text{eff}} = 87,367$; cleanly separated from cross-ancestry `GCST90027163`).
  - `LBD` (`GCST90001390`): 2,591 EUR cases / 4,027 controls ($N_{\text{eff}} = 6,306$).
  - `MDD` (PGC MDD 2025, Figshare `27061255`): 35 public files verified (`Clin`, `EHR`, `Quest`, `no23andMe`, `top10k_eur` live hydrated).
- **eQTL Catalogue Release 8 Discovery**: `QTS000015` has upgraded live to **GTEx v10** (14 matched `ge` + `leafcutter` tracks resolved across brain, heart, artery, and blood; 7 tracks queried via live remote Tabix).

---

### Track I — Cross-NCD Genetic Architecture & Robustness

#### `087GvA` — Retroactive Robustness, 10,000-Permutation Null & 10-Locus LOLO Audit
| Contrast | Spearman $r$ | 95% Boot CI | $p_{\text{emp,10k}}$ | BH-FDR $q$ | $r_{\text{LOLO}}$ | $\Delta r_{\text{LOLO}}$ | LOLO Preserved |
|---|---:|---|---:|---:|---:|---:|---|
| `C01` AF (`GSE2240`) vs AD (`GSE122063`) | −0.3848 | [−0.6248, −0.0873] | 0.0120 | 0.0144 | −0.3809 | +0.0039 | Yes |
| `C02` AD (`GSE122063`) vs VaD (`GSE122063`) | +0.7350 | [+0.5244, +0.8692] | 0.0001 | 0.0002 | +0.7444 | +0.0094 | Yes |
| `C03` AD (`GSE122063`) vs FTLD-U (`GSE13162`) | +0.8034 | [+0.6576, +0.8846] | 0.0001 | 0.0002 | +0.8015 | −0.0019 | Yes |
| `C04` AF (`GSE2240`) vs AF (`GSE79768`) | −0.5762 | [−0.7907, −0.2995] | 0.0001 | 0.0002 | −0.5705 | +0.0057 | Yes |
| `C05` VaD (`GSE122063`) vs FTLD-U (`GSE13162`) | +0.4657 | [+0.1505, +0.6861] | 0.0021 | 0.0032 | +0.4848 | +0.0191 | Yes |
| `C06` AF (`GSE79768`) vs VaD (`GSE122063`) | −0.1988 | [−0.4833, +0.1263] | 0.2089 | 0.2089 | −0.2064 | −0.0076 | Yes |

#### `087GvB` — AD vs LBD Shared & Divergent Architecture (Closes Legacy `087E`)
- **Power Asymmetry Quantified**: $N_{\text{eff,AD-clin}} = 142,543.0$ vs $N_{\text{eff,LBD}} = 6,306.4$ (**22.6× ratio**), proving naive significance asymmetry cannot establish biological divergence without formal between-trait heterogeneity testing.
- **Live AD Cortex Axes (`GSE122063`, 31 unique donors)**: Severe suppression of `M13` OXPHOS ($Z = -11.46, p = 2.15 \times 10^{-30}$), `M22` Synaptic LTP ($Z = -7.09, p = 1.36 \times 10^{-12}$), `M31` Calcium Handling ($Z = -5.37$), `M14` Mitophagy ($Z = -4.60$), `M30` Cholinergic ($Z = -4.11$), `M18` Autophagy ($Z = -3.76$), and `M21` Proteostasis ($Z = -3.40$), paired with activation of `M34` Microglial ($Z = +4.38$) and `M33` Complement ($Z = +4.24$). Full LBD GWAS (`GCST90001390`) heterogeneity is gated to Stage 2 (`bot_MISS[STAGE2_HEAVY_ARCHIVE_GATED]`).

#### `087GvC` — FTD–MDD Architecture, LTP Triad & Seven-Trait Precision Gate (Closes Legacy `087FpII`)
- **PGC MDD 2025 Strata Verified**: All 35 public Figshare files confirmed (`Clin`, `EHR`, `Quest`, `no23andMe`, `top10k_eur` live hydrated with 9,999 variants).
- **LTP Triad Decomposition in Live FTLD-U (`GSE13162`)**: Coordinated downregulation of `M24` Postsynaptic NMDA ($Z = -3.22, p = 0.0013$), `M25` AMPA Trafficking ($Z = -2.87, p = 0.0041$), `M22` Intracellular LTP ($Z = -3.03, p = 0.0025$), `M23` LTD ($Z = -3.34, p = 0.0009$), and `M26` Astrocytic Glutamate Clearance ($Z = -2.91, p = 0.0037$), contrasted with **upregulation of `M39` Oligodendrocyte/Myelin ($Z = +4.09, p = 4.4 \times 10^{-5}$)** and null `M27` Glutamate–Glutamine Cycling ($Z = +0.20$) and `M41` RNA Splicing ($Z = -0.09$).
- **Seven-Trait GenomicSEM Gate**: `AF`, `AD`, `MDD`, and `ALS` pass as `ELIGIBLE_HIGH_PRECISION`; `FTD` is `BORDERLINE_LOW_H2_PRECISION`; **`VaD` ($N_{\text{eff}} = 8,258$) and `LBD` ($N_{\text{eff}} = 6,306$) trigger the preregistered downgrade** to a 4-trait confirmatory core plus sensitivity additions.

---

### Track II — Causal-Evidence Triangulation, Splicing & Cell Types

#### `087GvD` & `087GvE` — Live GTEx v10 (eQTL Catalogue R8) Multi-Tissue Cis-eQTL & LeafCutter sQTL
- **56 gene-tissue pairs tested via live Tabix** across Brain Frontal Cortex (`QTD000176`/`QTD000180`, $n=268$), Brain Hippocampus (`QTD000181`, $n=254$), Heart Atrial Appendage (`QTD000251`/`QTD000255`, $n=459$), and Artery Aorta (`QTD000131`/`QTD000135`, $n=472$).
- **15 Strong cis-eQTL Instruments ($p < 10^{-5}, F \ge 10$)** including:
  - `SIRT3` in Heart Atrial Appendage (`rs12785308`, $p = 2.59 \times 10^{-48}$, $F = 292.42$, $\log\text{ABF} = 137.02$)
  - `MAPT` in Heart Atrial Appendage (`rs242557`, $p = 7.84 \times 10^{-25}$, $F = 123.45$, $\log\text{ABF} = 55.93$) and Artery Aorta ($p = 1.83 \times 10^{-12}$, $F = 53.19$)
  - `MAPK3` in Brain Frontal Cortex (`rs28529403`, $p = 1.48 \times 10^{-9}$, $F = 41.22$)
  - `CR1` in Brain Hippocampus (`rs679515`, $p = 1.31 \times 10^{-9}$, $F = 41.86$) and Frontal Cortex ($p = 4.47 \times 10^{-8}$, $F = 33.03$)
  - `CD40` in Artery Aorta (`rs1883832`, $p = 4.64 \times 10^{-9}$, $F = 36.02$) and Hippocampus ($p = 1.70 \times 10^{-6}$, $F = 24.84$)
- **eQTL vs LeafCutter sQTL Classification (`087GvE`)**: **9 `SPLICING_DOMINANT`** (`MAPT`, `MOBP`, `SIRT3`, `YPEL3` in Brain Frontal Cortex; `CD40`, `NDUFS2`, `SRL` in Heart Atrial Appendage; `CD40`, `NDUFS2` in Artery Aorta), **13 `EXPRESSION_DOMINANT`**, **17 `WEAK_OR_UNRESOLVED`**, **3 `INSUFFICIENT_COVERAGE`**.

#### `087GvF` — Cell-Type Localization & Weak-IV-Robust Cis-MR Guard
- **GTEx v10 Cis-IV Audit**: 30/53 tested instruments achieve $F \ge 10$ (median $F = 20.77$); 23 have $F < 10$ and are flagged for weak-IV Fieller bounds.
- **Bryois 8-Cell-Type Guard**: Aggregate `pb` pseudobulk explicitly excluded from the 8 cell types; SE reconstruction from Bryois beta + nominal p-value documented as mandatory gate before confirmatory MR (`bot_MISS[STAGE2_HEAVY_ARCHIVE_GATED]`).

---

### Track III — Human Tissue, Neurovascular Biology & Molecular Ageing

#### `087GvG` & `087GvH` — Measured Heart–Brain & Postmortem Donor-Level Atlases
- **Strict Donor Collapse (`GSE122063`)**: 136 raw array samples (including `TechRep1..4`) collapsed via explicit `subject id` to **61 donor×region units and 31 unique donors** (12 AD, 11 CTRL, 8 VaD). Frontal vs Temporal cortical concordance is remarkably strong in both AD ($r = +0.9605, p = 8.01 \times 10^{-24}$) and VaD ($r = +0.8494, p = 1.15 \times 10^{-12}$).
- **FTLD-U Postmortem (`GSE13162`)**: 56 samples collapsed to **27 unique donors** (16 FTLD-U, 11 CTRL). Regional stratification reveals **marked regional divergence between Cerebellum and Frontal Cortex** ($r = -0.3015, p = 0.0523$), supporting `087G-H16` (`COMPOSITION_SENSITIVE`).
- **Focus 12-Gene Postmortem Concordance**: `UGT8` ($t_{\text{FTLD}} = +4.79, t_{\text{AD}} = +3.00$), `VASH1` ($+3.61, +2.52$), `RIPK1` ($+0.69, +2.64$), `NDUFS2` ($-0.71, -2.49$), and `SLC12A5` ($-2.63, -2.13$) are directionally concordant between AD and FTLD-U, whereas `SLC1A2` flips direction ($t_{\text{FTLD}} = +0.54$ vs $t_{\text{AD}} = -1.23, t_{\text{VaD}} = -2.40$).

#### `087GvI` — Cross-Tissue Bioenergetics, NAD Balance & AnAge
- **Between-Tissue Coupling (54 GTEx v8 tissues)**: `OXPHOS (M13)` vs `MitoRNA (M11)` $r = 0.6267, R^2 = 0.3928, p = 3.99 \times 10^{-7}$; `OXPHOS` vs `Redox (M16)` $r = 0.2473, p = 0.0714$; `CCT/TRiC` 8-subunit mean $r = 0.9168$.
- **Focus Tissue Profiles**: Heart (`Atrial Appendage` `SRL` = 7.18 log2TPM, `Left Ventricle` = 7.41, `Skeletal Muscle` = 7.89) contrasts sharply with Brain (`BA9` `SRL` = 0.61) and exhibits negative `MitoRNA_OXPHOS_resid` (−0.74 to −0.82) and negative `NAD_balance_Z` (−1.20 in Atrial Appendage, −1.72 in Skeletal Muscle).
- **AnAge Comparative Longevity**: 4,645 total species; across $n = 1,023$ mammals, $\log_{10}(\text{adult mass})$ vs $\log_{10}(\text{MLS})$ yields $r = 0.7058$ ($p = 4.67 \times 10^{-155}$); human MLS = 122.5 yrs.

---

### Track IV — Perturbation, Pharmacovigilance, Clinical Trials & Leakage-Free ML

#### `087GvJ` — Human Perturbation Reversal & Dual-Backfire Audit
- **`GSE157988` (Human NMN 250 mg/d 10-wk RCT, 12,816 genes)**: Modest AF reversal in `GSE79768` ($R_{\text{rev}} = +0.0546, p = 3.91 \times 10^{-9}$), disease-aligned shifts vs AD ($R_{\text{rev}} = -0.1166$), VaD ($-0.0893$), and FTLD-U ($-0.0955$); top downregulated module `M13` OXPHOS ($Z = -13.29$), top upregulated `M34` Microglial/Innate ($Z = +6.71$).
- **`GSE330098` (Semaglutide 130 ng/mL MOTIVE-6 Organ-Chip, 15,174 genes, 108 samples, balanced EX2/EX3)**: Classified **`MIXED_DIRECTION`** — `Pancreatic_Islet` reverses AD ($R_{\text{rev}} = +0.0663, p = 1.15 \times 10^{-13}$) and VaD ($+0.0749, p = 4.98 \times 10^{-17}$), whereas `Gut_Epithelium` ($R_{\text{rev,AD}} = -0.0457$) and `Skeletal_Myoblast` ($R_{\text{rev,AF}} = -0.0610, R_{\text{rev,AD}} = -0.0421$) exhibit opposing shifts.

#### `087GvK` — OpenFDA FAERS True-PS Audit, ChEMBL Tractability & ClinicalTrials.gov v2
- **OpenFDA FAERS (21,054,159 reports)**: Element-wise `patient.drug[]` verification reveals massive naive doc-level PS inflation: `niacin` **7.68×** (13% true PS), `edaravone` **3.85×** (26%), `amiodarone` **3.19×** (31%), `donepezil` **2.31×** (43%), `memantine` **2.26×** (44%), `semaglutide` **1.63×** (60%), `sirolimus` **1.53×** (65%), `apixaban` **1.50×** (66%), `riluzole` **1.47×** (68%), `empagliflozin` **1.41×** (70%).
- **ChEMBL 10-Target Tractability**: Highest total bioactivity and approved/clinical mechanisms at `GLP1R` (113,886 activities; 17 mechanisms), `MTOR` (17,668; 20 mechanisms), `RIPK1` (17,123; 1 mechanism), `TBK1` (13,123; 0 mechanisms), `MAPK3` (6,194; 3 mechanisms), `SIRT1` (3,684; 2 mechanisms), `SIRT3` (1,620; 0 mechanisms), `SLC1A2` (633; 0), `GRIN1` (216; 0), `CD40` (9 small-molecule activities; 11 biologic mechanisms).
- **ClinicalTrials.gov v2 (7 Diseases)**: `AD` (4,374), `AF` (4,263), `MDD` (3,902), `ALS` (1,030), `VaD` (473), `FTD` (470), `LBD` (260). Mechanism cross-audit shows **0 GLP-1 trials** in VaD, FTD, or LBD and **0 RIPK1/senolytic trials** outside AD (6).

#### `087GvL` — Leakage-Free Nested Donor-Grouped CV (`ML01`–`ML05`) & 24-Hypothesis Adjudication
| Task | Cohort | Donors (Folds) | Features | Obs AUROC | Null-500 Mean ± SD | $p_{\text{obs > null}}$ | Beats Null ($p<0.05$) |
|---|---|---|---:|---:|---:|---:|---|
| `ML01` VaD vs AD | `GSE122063` | 20 (5-fold) | 44 | 0.7396 | 0.6338 ± 0.1127 | 0.2096 | No |
| `ML02` VaD/AD/CTRL | `GSE122063` | 31 (5-fold) | 44 | 0.7258 | 0.7106 ± 0.0753 | 0.4351 | No |
| `ML03` FTLD-U vs CTRL | `GSE13162` | 27 (5-fold, grouped) | 41 | 0.8431 | 0.8662 ± 0.0579 | 0.7046 | No |
| `ML04` AF vs SR | `GSE2240` | 30 (5-fold) | 41 | 0.9900 | 0.9211 ± 0.0556 | 0.0719 | No |
| `ML05` External AF | `GSE2240` → `GSE79768` | 30 → 13 | 41 | 0.7857 | — (external) | — | BalAcc 0.417, MCC −0.312 |

---

## 3. Integrated 24-Hypothesis Adjudication Summary (`087G-H01`–`H24`)

| Adjudication Category | Count | Hypotheses |
|---|---:|---|
| `REPLICATED_ASSOCIATION` | 6 | `H01`, `H15`, `H17`, `H21`, `H22`, `H24` |
| `PARTIALLY_SUPPORTED` | 5 | `H03`, `H05`, `H07`, `H13`, `H18` |
| `CONTEXT_DEPENDENT` | 4 | `H06`, `H10`, `H19`, `H20` |
| `ROBUST_SINGLE_COHORT_ASSOCIATION` | 2 | `H02`, `H14` |
| `bot_MISS` (Stage-2 Heavy Archive Gated) | 2 | `H04`, `H11` |
| `SHARED_GENETIC_SIGNAL_SUPPORTED` | 1 | `H09` |
| `CAUSAL_EVIDENCE_CONDITIONAL` | 1 | `H12` |
| `COMPOSITION_SENSITIVE` | 1 | `H16` |
| `EXPLORATORY_ONLY` | 1 | `H08` |
| `STATISTICALLY_NULL` | 1 | `H23` |

Full per-hypothesis evidence records are saved in `results/087G_24_CLAIM_LEDGER.csv` and `results/087G_EVIDENCE_MATRIX.csv`.

---

## 4. Packaged Deliverables & Verification

- **`Programme_087G_v2_Scripts_and_Results.zip`** (1.32 MB): Complete `087G_cross_ncd_atlas/` repository with all upgraded Python modules (`src/enter_087g/`), CLI runner (`studies/087G_run_suite.py`), frozen configs (`config/governance_087G.yaml`, `087G_M42.gmt`, `gene_anchors.tsv`, `locus_exclusions.bed`, `hypotheses_087G.yaml`, `random_seeds.json`), dual-mode tests (`tests/test_087g_suite.py`, 8/8 PASS under `pytest` and `python3 -O -m pytest`), AST-verified Google Colab notebook (`notebooks/Programme_087G_13Studies.ipynb`), all 13 study JSON/CSV outputs, GraphML dependency graph (`087G_DATASET_DEPENDENCY_GRAPH.graphml`), `087G_BOT_MISS_LEDGER.json`, 8 publication-quality 300-DPI PNG figures (+ underlying CSV/JSON), and `SHA256_MANIFEST_087G.json` (69 files).
- **`087G_MASTER_SUMMARY.md`**: This complete empirical master summary.
- **Google Drive Sync**: Uploaded to `087_NCDs/087G_v2_results/` for direct Colab mounting and archival.
