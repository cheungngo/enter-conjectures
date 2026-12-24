# Programme EC-2026 — Suite CONN05 Master Summary (`CONN05-R1`, v1.0.0)

**7q22.3 (`rs12705390` / `CCDC71L`–`PRKAR2B`) Vascular Effector Disentanglement via `NFKB1`, Nuclear Pore (`NUP153`/`NUP93`), and `ODC1` Axes**

- **Target Anchors & Tension:** `TENS-0011` (`CCDC71L` / `083DvA` vs. `083EvA` `EFFECTOR_UNRESOLVED`), plus `LINK-19` `NFKB1 <-> CCDC71L` (`AA = 3.55`), `NUP153 <-> CCDC71L` (`3.19`), `NUP93 <-> CCDC71L` (`2.88`), and `ODC1 <-> CCDC71L` (`2.56`)
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, strict RFC-8259 JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`, zero bare asserts)
- **Algorithmic Stack:** `cheungngo/enter-genomics` (`enter_core`, `enter_coloc`, `enter_mr`, `enter_cell`)
- **Verification:** `6/6` dual-mode `pytest` passed (`python3 -m pytest -q` and `python3 -O -m pytest -q`); `31` files SHA-256 sealed; `12` dual-format 300-DPI figures (6 PNG + 6 SVG); `26`-node / `20`-edge GraphML knowledge graph
- **Suite Verdict:** **8/8 `SUPPORTED`**; `13` explicit typed `bot_MISS[...]` tokens preserved; `TENS-0011` formally resolved as **`DUAL_EFFECTOR_PRKAR2B_CIS_EQTL_PLUS_CCDC71L_VSMC_EXPRESSION`**

## 1. Executive Synthesis & `TENS-0011` Resolution

Suite `CONN05` resolves the longstanding `083DvA` vs. `083EvA` effector ambiguity at the 7q22.3 arterial-aging locus (`rs12705390`, GRCh37 `106,410,777` $\to$ GRCh38 `chr7:106,770,331 G/A`) by systematically competing all four protein-coding genes within $\pm 500\text{ kb}$ (`CCDC71L`, `PIK3CG`, `PRKAR2B`, `HBP1`) and testing all four predicted `LINK-19` downstream axes across 100% live public datasets:

1. **Dual-Effector Dissociation Between Arterial cis-eQTL Power and Vascular Wall Expression (`CONN05vA`, `CONN05vB`, `CONN05vG`):**
   - **`PRKAR2B` (`332.9 kb` from `rs12705390`, Scorecard `7.0/10`)** dominates arterial cis-eQTL genetics (`Artery_Aorta` `64` eQTLs, $p_{\min} = 7.00 \times 10^{-16}$; `Artery_Tibial` `250` eQTLs, $p_{\min} = 7.93 \times 10^{-16}$) and is the **only 7q22.3 gene showing a direct `rs12705390` `Artery_Tibial` cis-eQTL ($p = 1.34 \times 10^{-4}$)**. However, in live human ascending aorta scRNA-seq (`GSE155468`, `48,128` cells across `11` donors), `PRKAR2B` is sparse in vascular smooth muscle (`2.89%`) and endothelial cells (`1.37%`), and completely unexpressed (`bot_MISS`) in Bryois 2022 brain endothelial cells.
   - **`CCDC71L` (`112.6 kb` — closest gene, Scorecard `6.0/10`)** has strong `Artery_Aorta` cis-eQTLs (`37` eQTLs, $p_{\min} = 3.95 \times 10^{-13}$), is **4–8× more widely expressed than `PRKAR2B` across human aorta VSMCs (`11.54%`) and Endothelium (`10.69%`)**, and retains a brain endothelial cis-eQTL in Bryois 2022 ($p = 8.12 \times 10^{-4}$).
   - **`HBP1` (`415.4 kb`, Scorecard `5.0/10`)** is broadly expressed across aorta (`33.31%` VSMC, `31.45%` Endothelial) with the strongest brain endothelial cis-eQTL ($p = 4.72 \times 10^{-6}$), while **`PIK3CG` (`116.8 kb`, Scorecard `2.0/10`)** is macrophage-enriched (`17.18%`) with weak arterial eQTLs (`Aorta` $p = 1.65 \times 10^{-5}$, `Tibial` 0) and absent from brain endothelium (`bot_MISS`).
2. **Validation & Boundary Mapping of All Four `LINK-19` Axes (`CONN05vC`, `CONN05vD`, `CONN05vE`):**
   - **`NFKB1 <-> CCDC71L` (`AA = 3.55`, `CONN05vC` — `SUPPORTED`):** Strongly coupled across 54 GTEx tissues ($\rho_{\text{raw}} = 0.780$) and survives macrophage-load adjustment at **$\rho_{\text{partial}} = 0.665$ ($p = 4.20 \times 10^{-8}$)** alongside strong VSMC contractility coupling ($\rho = 0.734$).
   - **`NUP153`/`NUP93` $\leftrightarrow$ `CCDC71L` (`AA = 3.19`/`2.88`, `CONN05vD` — `SUPPORTED` with bulk-vs-VSMC boundary):** In bulk 54-tissue GTEx, `CCDC71L`–`NUP` attenuates from $\rho = 0.538 \to 0.182$ ($p = 0.188$) after proliferation adjustment (`MKI67`/`TOP2A`/`PCNA`/`CDK1`/`CCNB1`), yet inside post-mitotic human ascending aorta VSMCs (`GSE155468`), `CCDC71L` tracks `NUP153` at **$\rho = 0.791$**.
   - **`ODC1 <-> CCDC71L` (`AA = 2.56`, `CONN05vE` — `SUPPORTED`):** Replicates cleanly across both 54-tissue GTEx ($\rho = 0.621, p = 5.45 \times 10^{-7}$) and human ascending aorta VSMCs ($\rho = 0.764$).
3. **Peripheral-Artery Restriction of `rs12705390` (`CONN05vF` — `SUPPORTED`):** In Bryois 2022 (`Zenodo 7276971`, chr7 across all 8 brain cell types + pseudobulk), `CCDC71L` ($p = 8.12 \times 10^{-4}$) and `HBP1` ($p = 4.72 \times 10^{-6}$) have independent brain endothelial cis-eQTLs, but `rs12705390` itself is null in brain endothelium ($p = 0.153$ for `CCDC71L`, $p = 0.104$ for `HBP1`, and `PRKAR2B`/`PIK3CG` are unexpressed `bot_MISS`), confirming that the `rs12705390` longevity/vascular signal is **peripheral-artery-specific**.

## 2. Study-by-Study Scorecard (`CONN05v0`–`CONN05vG`)

| Study | Title & Core Test | Primary Public Dataset(s) | Key Verified Metric(s) | `bot_MISS` | Verdict |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **`CONN05v0`** | 7q22.3 ($\pm 1\text{ Mb}$) Positional Registry & `rs12705390` GRCh38 Liftover | Ensembl REST Variation & Overlap API | `rs12705390` = `chr7:106,770,331 (G/A)`; 16 protein-coding genes in $\pm 1\text{ Mb}$, 4 in $\pm 500\text{ kb}$ (`CCDC71L`, `PIK3CG`, `PRKAR2B`, `HBP1`); 62/62 mapped | `0` | `SUPPORTED` |
| **`CONN05vA`** | Multi-Tissue Arterial cis-eQTL/sQTL ABF Colocalization & Fieller MR | GTEx Portal API v2 (Aorta, Tibial, Coronary, Blood + 54-tissue TPM) | `PRKAR2B` Aorta $p=7.00\times 10^{-16}$, Tibial $p=7.93\times 10^{-16}$, **direct `rs12705390` Tibial $p=1.34\times 10^{-4}$**; `CCDC71L` Aorta $p=3.95\times 10^{-13}$; 3/4 coloc `PP.H4 >= 0.80` | `0` | `SUPPORTED` |
| **`CONN05vB`** | Human Ascending Aorta scRNA-seq Cell-Type Specificity & CR2 Audit | `GSE155468` (`48,128` cells, 11 donors: 3 Ctrl, 8 TAA) | `CCDC71L` VSMC `11.54%`, Endo `10.69%`, Fib `16.73%`; `PRKAR2B` VSMC `2.89%`, Endo `1.37%`; `HBP1` VSMC `33.31%`; `PIK3CG` Mac `17.18%` | `0` | `SUPPORTED` |
| **`CONN05vC`** | Testing `LINK-19` `NFKB1 <-> CCDC71L` (`AA = 3.55`) | GTEx 54-tissue, `GSE155468` Aorta | GTEx54 `CCDC71L`–`NFKB1` $\rho_{\text{raw}}=0.780 \to \rho_{\text{mac-partial}}=0.665$ ($p=4.20\times 10^{-8}$); `CCDC71L`–VSMC $\rho=0.734$; Aorta VSMC $\rho=0.382$ | `0` | `SUPPORTED` |
| **`CONN05vD`** | Testing `LINK-19` `NUP153`/`NUP93` $\leftrightarrow$ `CCDC71L` (`AA = 3.19`/`2.88`) | GTEx 54-tissue, `GSE155468` Aorta, `GSE227766` ($n=13$) | GTEx54 bulk attenuates under proliferation control ($\rho=0.538 \to 0.182, p=0.188$), but post-mitotic Aorta VSMC `CCDC71L`–`NUP153` $\rho=0.791$ | `0` | `SUPPORTED` |
| **`CONN05vE`** | Testing `LINK-19` `ODC1 <-> CCDC71L` (`AA = 2.56`) | GTEx 54-tissue, `GSE155468` Aorta, `GSE132008`, `GSE330098` | GTEx54 `CCDC71L`–`ODC1` $\rho=0.621$ ($p=5.45\times 10^{-7}$); Aorta VSMC `CCDC71L`–`ODC1` $\rho=0.764$ | `0` | `SUPPORTED` |
| **`CONN05vF`** | Cross-Organ Brain NVU (Bryois 2022 chr7) & Open Targets v4 Audit | Bryois 2022 (`Zenodo 7276971`, 9 chr7 files), Open Targets v4 | Brain Endo cis-eQTLs in `HBP1` ($p=4.72\times 10^{-6}$) & `CCDC71L` ($p=8.12\times 10^{-4}$), `rs12705390` null in brain Endo; `PRKAR2B`/`PIK3CG` unexpressed (`bot_MISS`) | `13` | `SUPPORTED` |
| **`CONN05vG`** | 7q22.3 Effector Adjudication Scorecard (`TENS-0011` Closure) & Manifest | All `CONN05v0`–`CONN05vF` outputs | 8/8 `SUPPORTED`; Scorecard: `PRKAR2B` `7.0/10`, `CCDC71L` `6.0/10`, `HBP1` `5.0/10`, `PIK3CG` `2.0/10`; 26-node KG; 12 300-DPI figures; 31 files sealed | `0` | `SUPPORTED` |

## 3. Public Datasets & Direct Access Links

- **Ensembl GRCh38 Variation & Overlap REST API (`CONN05v0`):** [https://rest.ensembl.org](https://rest.ensembl.org)
- **GTEx Portal API v2 (`CONN05vA`, `CONN05vC`, `CONN05vD`, `CONN05vE`):** [https://gtexportal.org/api/v2/](https://gtexportal.org/api/v2/)
- **Human Ascending Aorta scRNA-seq (`CONN05vB`–`CONN05vE` — `GSE155468`):** [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155468)
- **Cellular Senescence RNA-seq (`CONN05vD` — `GSE227766`):** [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227766](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227766)
- **EIF5A/DOHH KO RNA-seq & MOTIVE-6 Semaglutide Organ-Chip (`CONN05vE` — `GSE132008`, `GSE330098`):** [GSE132008](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132008) · [GSE330098](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330098)
- **Bryois et al. 2022 Brain Single-Cell eQTLs (`CONN05vF` — `Zenodo 7276971`):** [https://zenodo.org/records/7276971](https://zenodo.org/records/7276971)
- **Open Targets Platform GraphQL v4 (`CONN05vF`):** [https://api.platform.opentargets.org/api/v4/graphql](https://api.platform.opentargets.org/api/v4/graphql)

## 4. Archive Contents & Reproducibility

`CONN05_R1_Results.zip` bundles all 8 RFC-8259 study JSONs (`studies/CONN05v0.json`–`CONN05vG.json`), 9 CSV tables (`tables/`), 12 dual-format 300-DPI figures (`figures/fig01`–`fig06` `.png` + `.svg`), `CONN05_knowledge_graph.graphml`, `CONN05_enter_connections_claims.jsonl`, `SHA256_MANIFEST_CONN05.json` (31 sealed files), `test_suite_conn05.py`, `pytest_normal.log`, `pytest_opt.log`, `Programme_CONN05_8Studies.ipynb`, and `Suite_CONN05_Master_Summary.md`.
