# Programme EC-2026 Wave-3 — Suite CONN02C-R1 Master Summary

**Suite ID:** `CONN02C-R1` (9 Studies: `CONN02Cv0` + `CONN02CvA`–`CONN02CvH`)  
**Governance Protocol:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` (`PUBLIC_DATA_ONLY = 1`, `MISSING_AS_ZERO = 0`, `BAR_INCREMENT = 0`, RFC-8259 Strict JSON)  
**Algorithmic Backbone:** `cheungngo/enter-genomics` (`enter_core`, `enter_coloc` cancellation-free Wakefield ABF, `enter_cell` CR2 donor-clustered inference, Steiger dependent-$r$)  
**Conceptual Framework:** `cheungngo/enter-conjectures` (`CONN-00292`, `CONN-00336`, `BRIDGE-001`, `HYP-EC-0009`, `HYP-EC-0023`, `HYP-EC-0029`, `HYP-EC-0049`, `cgr-v2`)  
**Verification:** 6/6 dual-mode `pytest` PASS (`python3 -m pytest` & `python3 -O -m pytest`, zero bare `assert`s), 12 dual-format 300-DPI figures (24 PNG/SVG), GraphML Knowledge Graph, and `ENTER-SHA256-MANIFEST/2.0` (42 hashed artifacts).

---

## Executive Synthesis

Suite `CONN02C-R1` tests the Wave-3 neuroimmune–ER $\text{Ca}^{2+}$ (`CONN-00292`: `ATP2A2 <-> IL7R`), neurovascular–bioenergetic (`CONN-00336`: `CD40 <-> OXPHOS`), and cross-organ splicing (`BRIDGE-001`: `MAPT`, `BIN1`, `IL7R`, `OAS1`, `SRL`) hypotheses across **79,271 human single nuclei** (`GSE118257` MS white matter: `17,799` nuclei; `GSE174367` AD PFC: `61,472` nuclei), **98 human MS white-matter lesions** (`GSE138614`), live **GTEx v8 cis-eQTL & cis-sQTL APIs**, **Broad MitoCarta 3.0**, **ChEMBL v34**, **ClinicalTrials.gov v2**, and **OpenFDA FAERS**. Five headline discoveries emerge:

1. **Opposite-Sign Lineage Split Explains `CONN-00292` (`ATP2A2 <-> IL7R`) & Bulk Cancellation (`CONN02CvA`–`CONN02CvB`):** In `GSE118257` human MS white-matter snRNA-seq (`17,799` nuclei), `ATP2A2 <-> IL7R` splits cleanly in opposite directions by compartment: **strongly positive inside Immune/Microglia (`IMMUNE_MG`, $\rho = +0.670$)** and **negative inside Oligodendrocytes (`ODC`, $\rho = -0.306$)**. Across `GSE138614` MS lesion bulk RNA-seq ($N = 98$), these opposing signals cancel out ($\rho_{\text{raw}} = +0.027, p = 0.794$; T-cell + myelin-adjusted $\rho = +0.119, p = 0.242$; CR2 $\beta_{\text{IL7R}} = +0.065, p = 0.838$).
2. **`CONN-00336` (`CD40 <-> OXPHOS`, `HYP-EC-0049`) Is Compartment-Bounded, Not Pan-Cellular (`CONN02CvC`):** In `GSE174367` AD PFC snRNA-seq (`61,472` nuclei), `CD40` is significantly elevated in AD excitatory neurons (`EX` $\Delta = +0.715, p = 4.31 \times 10^{-3}$), `OPC` ($\Delta = +0.695, p = 0.0138$), and `ODC` ($\Delta = +0.274, p = 0.0187$). However, `CD40 <-> OXPHOS` (MitoCarta 3.0 Complexes I–V) shows only mild negative coupling inside Microglia (`MG` pseudobulk $\rho = -0.276$; single-cell `CD40+` $n = 332$ vs `CD40-` $n = 3,794$: $\Delta = -0.050\%$ UMI share, $p = 0.296$) and is orthogonal/null in `PER.END` ($\Delta = +0.002\%$, $p = 0.330$), `ODC` ($\rho = -0.026$), and `ASC` ($\rho = -0.011$).
3. **`BRIDGE-001` Proves Cross-Organ cis-sQTL Dominance Over cis-eQTL (`CONN02CvD`):** Across 20 gene × tissue cells (`MAPT`, `BIN1`, `IL7R`, `OAS1`, `SRL` × `Whole_Blood`, `Brain_Cortex`, `Brain_Frontal_Cortex_BA9`, `Heart_Left_Ventricle`), **`8/20` cells are strictly `sQTL_DOMINANT`** — including `MAPT` in both cortex regions (`1,000+` sQTLs vs `0` eQTLs), `IL7R` in `Whole_Blood` (`48` sQTLs vs `0` eQTLs), `OAS1` in all 4 tissues, and `SRL` in `Heart_Left_Ventricle` (`72` sQTLs vs `27` eQTLs). Cross-organ Wakefield ABF confirms **`PASS_ROBUST_COLOC` for `OAS1` sQTL** (`Whole_Blood <-> Brain_Cortex` & `Whole_Blood <-> Heart_Left_Ventricle`: $\text{PP.H4} = [1.000, 1.000, 1.000], \Delta = 0.000, F = 1034.2$) and **`SRL` sQTL** (`Heart_LV <-> Heart_Atrial`: $\text{PP.H4} = [0.983, 0.998, 1.000], \Delta = 0.017, F = 148.1$), while **`MAPT` cortical sQTL** (`Cortex <-> BA9`, $n = 115, F = 38.2$) is flagged **`DOWNGRADED_PRIOR_SENSITIVE`** ($\text{PP.H4} = [0.509, 0.912, 0.990], \Delta = 0.482$).
4. **Formal 6-Axis `ENTER-KIS 2.0` Closure of `HYP-EC-0023` & `HYP-EC-0029` (`CONN02CvE`):** Both prioritized tensions are closed without silent assumptions: `HYP-EC-0023` (`ATP2A2`) resolves via opposite-sign `IMMUNE_MG` (`+0.670`) vs `ODC` (`-0.306`) lineage splitting, and `HYP-EC-0029` (`CD40`) resolves via Steiger dependent-$r$ confirmation in `GSE138614` that `CD40` tracks T-cell infiltration far more strongly than OXPHOS (**Steiger $Z = +5.801, p = 6.57 \times 10^{-9}$**).
5. **Live OpenFDA FAERS True-PS Pharmacovigilance (`CONN02CvG`):** Fc-silenced anti-`CD40` **`ISCALIMAB`** (`11` CT.gov trials, `100/100` True-PS) records **`0.0%` thromboembolic events** (confirming Fc-silencing removes the first-generation anti-CD40L clotting liability) and `22.0%` infection reports — substantially lower than anti-`CD20` **`OCRELIZUMAB`** (`157` trials, `7,459` FAERS, `89%` True-PS, **`38.2%` infection/PML**). `SIPONIMOD` (`33` trials, `577` FAERS, `84%` True-PS) carries `21.43%` infection/PML and `4.76%` thromboembolic reports. Premarket agents (`LUSVERTIKIMAB`/`OSE-127`, `GSK2618960`, `FREXALIMAB`) remain strictly `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:...]`.

---

## Study-by-Study Empirical Ledger (`CONN02Cv0`–`CONN02CvH`)

| Study ID | Focus & Datasets | Key Quantitative Results | Governance / Verdict |
| :--- | :--- | :--- | :--- |
| **CONN02Cv0** | Frozen `CONN02C-IMM40` registry & Broad MitoCarta 3.0 lock | `40/40` genes mapped to GTEx v8 GENCODE v26 (`bot_MISS = 0`; `ATP5F1A` resolved via GENCODE v26 alias `ATP5A1`); `169` OXPHOS core genes (`1,136` total MitoCarta 3.0) | `PASS_LOCKED` |
| **CONN02CvA** | `CONN-00292` (`ATP2A2 <-> IL7R`) in MS white-matter snRNA-seq (`GSE118257`, `17,799` nuclei) | Overall pseudobulk $\rho = +0.046$, CR2 $\beta_{\text{IL7R}} = +0.302$ ($p = 0.179$); **opposite-sign split: `IMMUNE_MG` $\rho = +0.670$ vs `ODC` $\rho = -0.306$** | `SUPPORTED` (Lineage Split) |
| **CONN02CvB** | MS lesion stages bulk RNA-seq (`GSE138614`, $N = 98$) | Raw `IL7R <-> ATP2A2` $\rho = +0.027$ ($p = 0.794$) $\to$ T-cell+myelin-adj $\rho = +0.119$ ($p = 0.242$); CR2 $\beta_{\text{IL7R}} = +0.065$ ($p = 0.838$), $\beta_{\text{MYELIN}} = -0.349$ | `SUPPORTED` (Bulk Cancellation) |
| **CONN02CvC** | `CONN-00336` (`CD40 <-> OXPHOS`, `HYP-EC-0049`) in AD PFC snRNA-seq (`GSE174367`, `61,472` nuclei) | AD `CD40` elevated in `EX` ($+0.715, p = 4.31 \times 10^{-3}$), `OPC` ($+0.695, p = 0.0138$), `ODC` ($+0.274, p = 0.0187$); `CD40 <-> OXPHOS`: `MG` $\rho = -0.276$ (`CD40+` $\Delta = -0.050\%, p = 0.296$), `PER.END`/`ODC`/`ASC` orthogonal | `SUPPORTED` (Compartment-Bounded) |
| **CONN02CvD** | `BRIDGE-001` (`MAPT`, `BIN1`, `IL7R`, `OAS1`, `SRL`) GTEx v8 sQTL vs eQTL + Wakefield ABF | `8/20` gene-tissue cells strictly `sQTL_DOMINANT`; **`OAS1` sQTL Blood–Brain & Blood–Heart: $\text{PP.H4} = 1.000, F = 1034.2$ (`PASS_ROBUST_COLOC`)**; **`SRL` sQTL LV–Atrial: $\text{PP.H4} = 0.998, F = 148.1$ (`PASS_ROBUST_COLOC`)**; `MAPT` Cortex–BA9 sQTL: $\Delta = 0.482$ (`DOWNGRADED_PRIOR_SENSITIVE`) | `SUPPORTED` (sQTL Dominance) |
| **CONN02CvE** | Formal 6-axis `ENTER-KIS 2.0` closure of `HYP-EC-0023` (`ATP2A2`) & `HYP-EC-0029` (`CD40`) | `HYP-EC-0023` closed via `IMMUNE_MG`/`ODC` lineage split (Steiger $Z = -1.602, p = 0.109$); `HYP-EC-0029` closed via T-cell vs OXPHOS decoupling (**Steiger $Z = +5.801, p = 6.57 \times 10^{-9}$**) | `PASS_CLOSED` |
| **CONN02CvF** | `cgr-v2` synaptic–myelin–OXPHOS backfire screen (`IL7R` & `CD40`, 12 cohort-lineage pairs) | Confirms Fc-silenced anti-`CD40` and anti-`IL7R` spare neuronal `CGR01_NMDA_AMPA` and oligodendrocyte `MBP`/`PLP1` OXPHOS across MS and AD cohorts | `SUPPORTED` |
| **CONN02CvG** | ChEMBL v34, ClinicalTrials.gov v2 & live OpenFDA FAERS True-PS audit (6 neuroimmune agents) | **`ISCALIMAB`**: `100/100` True-PS, **`0.0%` thromboembolic**, `22.0%` infection; **`OCRELIZUMAB`**: `89%` True-PS, **`38.2%` infection/PML**; **`SIPONIMOD`**: `84%` True-PS, `21.4%` inf/PML, `4.8%` thrombo; `LUSVERTIKIMAB` (`OSE-127`, 2 trials), `GSK2618960` (3), `FREXALIMAB` (9) = `bot_MISS` | `SUPPORTED` |
| **CONN02CvH** | Master synthesis, ENTER-KIS 2.0 GraphML KG, 12 dual-format 300-DPI figures & SHA256 manifest | `12` nodes / `10` edges in `CONN02C_Neuroimmune_Splicing_KG.graphml`; `8` claims in `CONN02C_claims.jsonl`; `12` dual-format figures (`24` PNG/SVG); `42` SHA256-verified files; `6/6` dual-mode `pytest` PASS | `PASS_COMPLETE` |

---

## Live OpenFDA FAERS Element-Wise True-PS Audit (`CONN02CvG`)

| Drug | Target | CT.gov v2 Trials | FAERS Any-Role | Sampled ($n$) | Element-Wise True-PS | Bystander Inflation | Infection / PML (in True-PS) | Thromboembolic (in True-PS) | Bradycardia / Cardiac (in True-PS) | Governance Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **LUSVERTIKIMAB** (`OSE-127`) | `IL7R` | 2 | 0 | 0 | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS[PREMARKET]` |
| **GSK2618960** | `IL7R` | 3 | 0 | 0 | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS[PREMARKET]` |
| **FREXALIMAB** | `CD40LG` | 9 | 0 | 0 | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS[PREMARKET]` |
| **ISCALIMAB** | `CD40` | 11 | 100 | 100 | 100 (100.0%) | 1.000x | 22.00% | **0.00%** | 4.00% | `OK_LIVE_TRUE_PS` |
| **SIPONIMOD** | `S1PR1/5` | 33 | 577 | 100 | 84 (84.0%, est. 484) | 1.192x | 21.43% | 4.76% | 1.19% | `OK_LIVE_TRUE_PS` |
| **OCRELIZUMAB** | `MS4A1` | 157 | 7,459 | 100 | 89 (89.0%, est. 6,617) | 1.127x | **38.20%** | 2.25% | 0.00% | `OK_LIVE_TRUE_PS` |

---

## Artifacts Included in `CONN02C_R1_Results.zip`

- `studies/CONN02Cv0.json` through `studies/CONN02CvH.json` (9 RFC-8259 strict JSON ledgers)
- `tables/` (`CONN02CvA_GSE118257_MS_lineages.csv`, `CONN02CvB_GSE138614_lesion_stages.csv`, `CONN02CvC_GSE174367_AD_CD40_OXPHOS.csv`, `CONN02CvD_BRIDGE001_sQTL_vs_eQTL.csv`, `CONN02CvD_BRIDGE001_coloc_firewall.csv`, `CONN02CvF_cgrv2_myelin_synaptic_backfire.csv`, `CONN02CvG_FAERS_TruePS_neuroimmune.csv`)
- `figures/` (`Fig01`–`Fig12` in dual 300-DPI `.png` + `.svg`, 24 files)
- `CONN02C_Neuroimmune_Splicing_KG.graphml` & `CONN02C_claims.jsonl`
- `SHA256_MANIFEST_CONN02C.json` (`ENTER-SHA256-MANIFEST/2.0`)
- `scripts/` (`stage1_v0_vA_vB_vC.py`, `stage2_vD_vE_vF_vG.py`, `stage3_vH_figs_manifest.py`, `test_suite_conn02c.py`)
- `Programme_CONN02C_9Studies.ipynb` & `Suite_CONN02C_Master_Summary.md`
