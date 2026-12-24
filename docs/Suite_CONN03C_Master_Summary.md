# Programme EC-2026 Wave-3 — Suite CONN03C-R1 Master Summary

**Suite ID:** `CONN03C-R1` (9 Studies: `CONN03Cv0` + `CONN03CvA`–`CONN03CvH`)  
**Governance Protocol:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` (`PUBLIC_DATA_ONLY = 1`, `MISSING_AS_ZERO = 0`, `BAR_INCREMENT = 0`, RFC-8259 Strict JSON)  
**Algorithmic Backbone:** `cheungngo/enter-genomics` (`enter_core` Steiger dependent-$r$, `enter_coloc` cancellation-free Wakefield ABF, partial Spearman composition adjustment)  
**Conceptual Framework:** `cheungngo/enter-conjectures` (`BRIDGE-006`, `HYP-EC-0006`, `HYP-EC-0009`, `EC-002`, `cgr-v2`)  
**Verification:** 6/6 dual-mode `pytest` PASS (`python3 -m pytest` & `python3 -O -m pytest`, zero bare `assert`s), 12 dual-format 300-DPI figures (24 PNG/SVG), GraphML Knowledge Graph, and `ENTER-SHA256-MANIFEST/2.0` (41 hashed artifacts).

---

## Executive Synthesis

Suite `CONN03C-R1` executes the first full empirical audit of **`BRIDGE-006` / `HYP-EC-0006`** (ER Protein Quality Control `FOXRED2`/`TXNDC16` ERAD & `6-BrTrp`/Kynurenine Metabolic Stress) across **643 human post-mortem brain samples** (`GSE125583` AD fusiform gyrus $N = 289$, `GSE80655` SCZ/BD/MDD/CTL 3-region brain $N = 281$, `GSE68719` PD BA9 cortex $N = 73$), **61,472 AD PFC single nuclei** (`GSE174367`), **acute Erastin + Ferrostatin-1 perturbation** (`GSE104462`), **GTEx v8 54-tissue expression & cis-eQTL/sQTL APIs**, **Human Protein Atlas**, **ChEMBL v34**, **ClinicalTrials.gov v2**, and **OpenFDA FAERS**. Five headline discoveries emerge:

1. **Stark Paralog Divergence — `TXNDC16` Survives Neuronal Control While `FOXRED2` Collapses (`CONN03CvA`):** In AD fusiform cortex (`GSE125583`, $N = 289$), `FOXRED2 <-> CGR01_SYNAPTIC_CA2` drops from raw $\rho = +0.556$ ($p = 8.30 \times 10^{-25}$) to **null ($\rho_{\text{adj}} = -0.023, p = 0.701$)** after controlling for neuronal (`RBFOX3`), astrocyte (`AQP4`), microglial (`C1QA`), and AD diagnosis — revealing pure neuronal-abundance confounding — while `FOXRED2 <-> ERAD` and `FOXRED2 <-> SIRT5/CCT` turn strongly negative ($\rho_{\text{adj}} = -0.337$ and $-0.480$). By contrast, **`TXNDC16` strengthens after adjustment** (`TXNDC16 <-> CGR01`: $+0.325 \to +0.489, p = 8.91 \times 10^{-19}$; `TXNDC16 <-> ERAD`: $+0.490 \to +0.380, p = 2.28 \times 10^{-11}$).
2. **3/3 Cross-Disorder Steiger Replication Confirms `TXNDC16` Is ERAD-Dominant Over Kynurenine (`CONN03CvB`):** Across AD (`GSE125583`, $N = 289$), SCZ/BD/MDD (`GSE80655`, $N = 281$), and PD (`GSE68719`, $N = 73$), `TXNDC16` couples far more strongly to core ERAD (`SEL1L`/`SYVN1`/`VCP`) than to kynurenine enzymes (`IDO1`/`KMO`/`KYNU`): **AD Steiger $Z = +3.60$ ($p = 3.12 \times 10^{-4}$), Psych $Z = +7.95$ ($p = 1.93 \times 10^{-15}$), PD $Z = +3.42$ ($p = 6.32 \times 10^{-4}$)**.
3. **Acute ER Stress / Ferroptosis Perturbation Validates `TXNDC16` Induction & Ferrostatin-1 Rescue (`CONN03CvC`):** In `GSE104462`, Erastin dynamically induces **`TXNDC16` ($\log_2\text{FC} = +0.608, p = 0.0343$, Ferrostatin-1 reversal = `134.7%`)** alongside `SEL1L` ($+1.000, p = 4.81 \times 10^{-3}$), `SYVN1` ($+0.525$), `DDIT3` ($+2.208, p = 5.83 \times 10^{-6}$), and `ATF4` ($+1.321$). `FOXRED2` is not induced ($\log_2\text{FC} = -0.171, p = 0.0728$), and `KMO`/`IDO1` remain unresponsive while `KYNU` drops ($-0.872, p = 2.71 \times 10^{-3}$).
4. **100% Clean Separation on the `BRIDGE-006` Peripheral-to-CNS Firewall (`CONN03CvE`) & `HYP-EC-0009` Coloc Audit (`CONN03CvD`):** Across GTEx v8, **8/8 ERAD genes are `CNS_INTRINSIC_BALANCED`** (`FOXRED2` `0.19x`, `TXNDC16` `0.29x` peripheral-to-CNS TPM ratio), whereas **8/8 Kynurenine enzymes are `PERIPHERAL_POWER_BIAS_RISK`** (`TDO2` `251.7x`, `KYNU` `75.5x`, `IDO1` `37.6x`, `KMO` `21.0x`). In Wakefield ABF colocalization, `FOXRED2` passes **`PASS_ROBUST_COLOC`** across `Whole_Blood <-> Brain_Cortex` & `Whole_Blood <-> Artery_Aorta` ($\text{PP.H4} = 1.000$), `TXNDC16` passes `Whole_Blood <-> Artery_Aorta` ($\text{PP.H4} = 0.980$), and `TXNDC16` brain-to-periphery pairs (`Whole_Blood <-> Brain_Cortex` $\Delta = 0.384$; `Brain_Cortex <-> Artery_Aorta` $\Delta = 0.327$) are downgraded to **`DOWNGRADED_PRIOR_SENSITIVE`**.
5. **3/3 Universal `cgr-v2` Adaptive ERAD vs Maladaptive UPR Balance (`CONN03CvF`) & FAERS Safety (`CONN03CvG`):** Across AD ($\rho = +0.505, p = 4.21 \times 10^{-20}$), Psych ($\rho = +0.437, p = 1.47 \times 10^{-14}$), and PD ($\rho = +0.526, p = 1.78 \times 10^{-6}$), the **Adaptive ERAD − Maladaptive UPR balance** universally predicts `CGR01_NMDA_AMPA` synaptic preservation, whereas maladaptive UPR (`DDIT3`/`ATF4`/`ERN1`) tracks synaptic collapse ($\rho = -0.592$ in AD, $-0.479$ in PD). In OpenFDA FAERS True-PS, **`URSODIOL`** exhibits **50.3x bystander inflation** (`2.0%` True-PS, `0.0%` toxicity), **`SODIUM PHENYLBUTYRATE`** (`4-PBA`) shows `50.0%` True-PS (`16.0%` hepatic/GI, `6.0%` neuro/ocular), **`EPACADOSTAT`** (`IDO1`) shows `81.0%` True-PS (`21.3%` hepatic/GI), and premarket **`CB-5083`** (`VCP`) and **`RO 61-8048`** (`KMO`) remain strictly `bot_MISS`.

---

## Study-by-Study Empirical Ledger (`CONN03Cv0`–`CONN03CvH`)

| Study ID | Focus & Datasets | Key Quantitative Results | Governance / Verdict |
| :--- | :--- | :--- | :--- |
| **CONN03Cv0** | Frozen `CONN03C-ERAD40` registry & HPA subcellular lock | `40/40` genes mapped to GTEx v8 GENCODE v26 (`bot_MISS = 0`; `KYAT1` resolved to `ENSG00000171097.13`); `9` core ERAD/kynurenine enzymes locked to HPA JSON | `PASS_LOCKED` |
| **CONN03CvA** | `FOXRED2`/`TXNDC16` in AD fusiform (`GSE125583`, $N = 289$) & AD PFC snRNA (`GSE174367`, `61,472` nuclei) | **`TXNDC16 <-> CGR01`: raw $+0.325 \to$ cell+AD-adj $+0.489$ ($p = 8.91 \times 10^{-19}$)**; **`FOXRED2 <-> CGR01`: raw $+0.556 \to$ adj $-0.023$ ($p = 0.701$, collapsed)** | `SUPPORTED` (Paralog Split) |
| **CONN03CvB** | Cross-disorder Steiger replication (`GSE80655` $N = 281$, `GSE68719` $N = 73$, `GSE125583` $N = 289$) | **`TXNDC16` ERAD > KYN in 3/3 disorders:** AD $Z = +3.60$ ($p = 3.12 \times 10^{-4}$), Psych $Z = +7.95$ ($p = 1.93 \times 10^{-15}$), PD $Z = +3.42$ ($p = 6.32 \times 10^{-4}$) | `SUPPORTED` (3/3 Replication) |
| **CONN03CvC** | Acute ER stress / ferroptosis (`GSE104462` Erastin + Ferrostatin-1) | **`TXNDC16` induced $+0.608$ ($p = 0.0343$, Fer-1 rev `134.7%`)** & `SEL1L` $+1.000$ ($p = 4.81 \times 10^{-3}$); `FOXRED2` unresponsive ($-0.171, p = 0.0728$); `KYNU` suppressed ($-0.872$) | `SUPPORTED` |
| **CONN03CvD** | GTEx v8 Wakefield ABF + `HYP-EC-0009` prior firewall (9 pairs) | `FOXRED2` Blood–Brain & Blood–Aorta (`PP.H4 = 1.000`) + `TXNDC16` Blood–Aorta (`0.980`): `PASS_ROBUST_COLOC`; `TXNDC16` Blood–Brain ($\Delta = 0.384$) & Brain–Aorta ($\Delta = 0.327$): `DOWNGRADED_PRIOR_SENSITIVE` | `SUPPORTED` (Firewall Active) |
| **CONN03CvE** | `BRIDGE-006` Peripheral-to-CNS TPM firewall (GTEx v8 54-tissue) | **100% split:** `8/8` ERAD genes `CNS_INTRINSIC_BALANCED` (`FOXRED2` `0.19x`, `TXNDC16` `0.29x`) vs `8/8` Kynurenine enzymes `PERIPHERAL_POWER_BIAS_RISK` (`TDO2` `251.7x`, `KYNU` `75.5x`, `IDO1` `37.6x`, `KMO` `21.0x`) | `SUPPORTED` (100% Split) |
| **CONN03CvF** | `cgr-v2` Adaptive ERAD − Maladaptive UPR balance across AD, Psych & PD | Balance $\leftrightarrow$ `CGR01`: **AD $+0.505$ ($p = 4.21 \times 10^{-20}$), Psych $+0.437$ ($p = 1.47 \times 10^{-14}$), PD $+0.526$ ($p = 1.78 \times 10^{-6}$)**; UPR $\leftrightarrow$ `CGR01` negative in 3/3 (`-0.592`, `-0.239`, `-0.479`) | `SUPPORTED` (3/3 Universal) |
| **CONN03CvG** | ChEMBL v34, ClinicalTrials.gov v2 & live OpenFDA FAERS True-PS audit | `URSODIOL` `50.3x` bystander (`2%` True-PS, `0%` tox); `4-PBA` `50%` True-PS (`16%` hep/GI); `EPACADOSTAT` `81%` True-PS (`21.3%` hep/GI); `CB-5083` & `RO 61-8048` = `bot_MISS` | `SUPPORTED` |
| **CONN03CvH** | Master synthesis, ENTER-KIS 2.0 GraphML KG, 12 dual-format 300-DPI figures & SHA256 manifest | `10` nodes / `10` edges in `CONN03C_BRIDGE006_ERAD_Kynurenine_KG.graphml`; `8` claims in `CONN03C_claims.jsonl`; `12` dual-format figures (`24` PNG/SVG); `41` SHA256-verified files; `6/6` dual-mode `pytest` PASS | `PASS_COMPLETE` |

---

## Live OpenFDA FAERS Element-Wise True-PS Audit (`CONN03CvG`)

| Drug | Target | CT.gov v2 Trials | FAERS Any-Role | Sampled ($n$) | Element-Wise True-PS | Bystander Inflation | Hepatic / GI (in True-PS) | Neuro / Ocular (in True-PS) | Governance Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **EPACADOSTAT** | `IDO1` | 61 | 58 | 58 | 47 (81.0%) | 1.234x | **21.28%** | 8.51% | `OK_LIVE_TRUE_PS` |
| **SODIUM PHENYLBUTYRATE** | `4-PBA` Chaperone | 75 | 208 | 100 | 50 (50.0%, est. 104) | 2.000x | 16.00% | 6.00% | `OK_LIVE_TRUE_PS` |
| **URSODIOL** | `UDCA/TUDCA` | 222 | 20,365 | 100 | 2 (2.0%, est. 405) | **50.284x** | 0.00% | 0.00% | `OK_LIVE_TRUE_PS` |
| **CB-5083** | `VCP` | 2 | 0 | 0 | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS[PREMARKET]` |
| **RO 61-8048** | `KMO` | 0 | 0 | 0 | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS[PREMARKET]` |

---

## Artifacts Included in `CONN03C_R1_Results.zip`

- `studies/CONN03Cv0.json` through `studies/CONN03CvH.json` (9 RFC-8259 strict JSON ledgers)
- `tables/` (`CONN03CvA_GSE174367_ERAD_snRNA.csv`, `CONN03CvC_GSE104462_Erastin_Fer1.csv`, `CONN03CvD_GTEx_ERAD_KYN_coloc.csv`, `CONN03CvE_BRIDGE006_Peripheral_Firewall.csv`, `CONN03CvF_cgrv2_ERAD_UPR_balance.csv`, `CONN03CvG_FAERS_TruePS_ERAD_KYN.csv`)
- `figures/` (`Fig01`–`Fig12` in dual 300-DPI `.png` + `.svg`, 24 files)
- `CONN03C_BRIDGE006_ERAD_Kynurenine_KG.graphml` & `CONN03C_claims.jsonl`
- `SHA256_MANIFEST_CONN03C.json` (`ENTER-SHA256-MANIFEST/2.0`)
- `scripts/` (`stage1_v0_vA_vB_vC.py`, `stage2_vD_vE_vF_vG.py`, `stage3_vH_figs_manifest.py`, `test_suite_conn03c.py`)
- `Programme_CONN03C_9Studies.ipynb` & `Suite_CONN03C_Master_Summary.md`
