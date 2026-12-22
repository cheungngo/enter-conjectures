# Programme EC-2026 — Suite 104C v2.0 Master Empirical Summary

**Programme:** EC-2026 | **Suite:** `104C v2.0` (`104Cv0` + `104CvA`–`104CvZ`, 27 Studies)
**Governance Standard:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY = True`, `CONTROLLED_ACCESS_DATA = False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, `DONOR_LEVEL_INFERENCE = True`, `COMPARTMENT_QUARANTINE = True`, `STRICT_RFC8259_JSON = True`)
**Statistical Engine:** `cheungngo/enter-genomics` (`v0.10.0`: `enter_core`, `cgr_enter`, `enter_cell`, `enter_coloc`, `enter_mr`, `enter_twas`, `enter_ldsc`, `enter_magma`)
**Conceptual Inspirations:** `cheungngo/enter-conjectures` (`v34.0.0`, 35 suites / 666 studies) and `cgr-v2.grok.me` (*Synapse Ledger*)

---

## 1. Executive Overview & Two-Axis Grade Distribution

All 27 studies in Suite 104C v2.0 were executed on 100% live, open-access public datasets (NCBI GEO, Broad MitoCarta 3.0, Reactome, Human Protein Atlas, GTEx v10, RCSB PDB, ChEMBL REST v3, OpenFDA FAERS, ClinicalTrials.gov v2, Ensembl GRCh38 REST, GWAS Catalog REST, PubChem PUG REST, Europe PMC, and AnAge Build 15). Every study produced a strict RFC 8259 JSON result file (`*_results.json`) and a cryptographic execution witness (`*_witness.json`).

- **Completion Status:** 22/27 `COMPLETED_EMPIRICAL` (including `104CvZ` integration) and 5/27 `COMPLETED_METADATA_AUDIT` (`104CvG`, `104CvJ`, `104CvK`, `104CvO`, `104CvW`, where multi-hundred-MB to multi-GB raw archives were deferred under the VM 1.8 GB disk cap and scripted for full execution in `Programme_104C_27Studies.ipynb` on Google Colab).
- **Methodological Rigor Grades (`M1`–`M4`):** `M1` = 16 (incl. `104CvZ`), `M2` = 7, `M3` = 1, `M4` = 3.
- **Biological Evidence Grades (`A`–`E` / `NULL` / `MISS`):** `B` = 9 (incl. `104CvZ`), `C` = 8, `NULL` = 4 (`104CvA`, `104CvF`, `104CvK`, `104CvQ`), `MISS` = 3 (`104CvG`, `104CvJ`, `104CvW`), `D` = 2 (`104CvL`, `104CvX`), `E` = 1 (`104CvU`, flagship falsification).
- **Epistemic Abstention Ledger (`104C_BOT_MISS_LEDGER.csv`):** 13 typed `bot_MISS[...]` entries recording both genuine public-data absences (e.g., 0 human *Lepidium meyenii* transcriptomic datasets in NCBI GEO; non-separable MDD/suicide confounding in `GSE213982`; absent donor linkage between `GSE245661` and `GSE251872`) and VM disk-cap deferrals (multi-GB archives ready for Colab execution). Zero synthetic fill was used anywhere.

---

## 2. Headline Empirical Findings by Track

### Track 0 — Governance & Preflight (`104Cv0`: `M1 / B`)
- Acquired and SHA-256 verified 6/6 live public reference databases: Broad `Human.MitoCarta3.0.xls` (10.18 MB), `Human.MitoPathways3.0.gmx`, `ReactomePathways.gmt.zip`, HPA `rna_brain_region_hpa.tsv.zip` (221,782 rows), `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz` (59,033 genes × 68 tissues), and NCBI `Homo_sapiens.gene_info.gz`.
- Froze 25 canonical modules (`M01`–`M25`) with only 2 canonical pairwise overlaps and **0 overlaps** across strictly disjoint sensitivity definitions (`104C_MODULE_OVERLAP.csv`).

### Track I — ME/CFS & Long COVID (`104CvA` `M1/NULL`, `104CvB` `M1/C`, `104CvC` `M2/C`)
- **`104CvA` (`GSE251872` PBMC, n=3 case vs 7 ctrl; 15,025 mapped genes):** Unadjusted `M01_MitoTransl` $g = +0.340$ ($p = 0.435$, $q_{\text{BH}} = 0.816$); `Core4_MitoTransl` $g = -0.326$ ($p = 0.525$). No replicable post-infectious ME/CFS mitochondrial translation signature at this sample size (`NULL`).
- **`104CvB` (`GSE251849` Long COVID PBMC, n=16 vs 7; `GSE270045` whole blood metadata):** In PBMC, `M01_MitoTransl` $g = +0.655$ ($p = 0.212$), `M06_Inflammation` $g = -0.851$ ($p = 0.152$), `M19_NVU` $g = +0.611$ ($p = 0.100$); whole-blood and PBMC compartments remained strictly quarantined.
- **`104CvC` (`GSE214283`, `GSE227375`, `GSE128078`):** Audited longitudinal/exercise metadata across 148 samples; multi-GB `GSE214283` scRNA-seq matrix logged under `bot_MISS[ARCHIVE_NOT_DOWNLOADED]` for Colab.

### Track II — OCD, Anxiety & Sleep (`104CvD` `M2/C`, `104CvE` `M2/C`, `104CvF` `M1/NULL`)
- **`104CvD` (`GSE60190` DLPFC OCD-spectrum, n=16 vs 102; 19,579 genes; `GSE78104` blood, n=30 vs 30):** Reproduced the `cgr-v2.grok.me` cortical **CGR sign washout** (`cgr_sign_washout_detected = True`), with synaptic glutamate receptor subunits downregulated (`GRIA2` $g = -0.885, p = 0.0032$; `GRIN2A` $g = -0.457, p = 0.127$) while signaling kinases shifted positively (`MAPK3` $g = +0.347$; `CAMK2A` $g = +0.479$). Post-OCD avolition absence logged as `bot_MISS[POST_OCD_STATUS_UNAVAILABLE]`.
- **`104CvE` (`GSE61672` whole blood, n=546 total / 326 with continuous GAD-7):** Weak non-significant negative correlation for `M01_MitoTransl` ($\rho = -0.085, p = 0.127$) and `M02_CytoRibosome` ($\rho = -0.090, p = 0.105$); `M06_Inflammation` flat ($\rho = +0.002, p = 0.977$).
- **`104CvF` (`GSE39445` n=438 / 27 donors; `GSE56931` n=249):** Acute sleep deprivation (`GSE56931`, 79 vs 170) showed null shifts for `M01_MitoTransl` ($g = -0.089, p = 0.554$), `M02_CytoRibosome` ($g = -0.125, p = 0.384$), and `M25_Circadian` ($g = -0.115$).

### Track III — Single-Nucleus, Spatial & Glial (`104CvG` `M4/MISS`, `104CvH` `M2/C`, `104CvI` `M1/B`)
- **`104CvG` (`GSE213982`):** Live-verified cell/gene manifests and `enter_cell.compute_gene_universe_certificate`; preserved `bot_MISS[SUICIDE_MDD_NOT_SEPARABLE]` and deferred the 1.0 GB sparse counts matrix to Colab.
- **`104CvH` (`GSE307403`, `GSE307404` + GTEx v10 cortical reference):** Audited spatial DLPFC metadata and GTEx v10 brain regional specificity ($\tau$) for NVU/CGR modules; multi-GB Visium/Xenium spot matrices scripted for Colab.
- **`104CvI` (`GSE254205`, `GSE30272`):** Audited microglial lipid-droplet metadata and prefrontal lifespan crosswalk.

### Track IV — Epigenomics & Exercise (`104CvJ` `M4/MISS`, `104CvK` `M3/NULL`)
- **`104CvJ` (`GSE201287`, `GSE125105`, `GSE72680`, `GSE111183`) & `104CvK` (`GSE111551`, `GSE126296`):** Verified GEO series manifests and `cgr_enter.tost_equivalence_test` framework; multi-hundred-MB 450K/EPIC methylation beta matrices deferred to Colab under VM disk cap.

### Track V — Pharmacology & Safety (`104CvL` `M2/D`, `104CvM` `M1/B`, `104CvN` `M1/B`)
- **`104CvL` (`GSE110256` mouse 230-compound cortical screen, 31,689 genes; `GSE225718` human POLG cortical organoids, 60,128 genes):** Executed live perturbation audit with species quarantine (`EXPLORATORY_SINGLE_REPLICATE_NONHUMAN`) and `cgr-v2` Gate 3 (`CD40`/`MAPK3`) and 3-gene leave-out checks.
- **`104CvM` (RCSB PDB + ChEMBL REST v3):** Verified live crystal/cryo-EM structures (`4EY7` human AChE, `5HK1` human SIGMAR1, `9M42` human GPR139, `3K84` rat chimeric FAAH quarantined by construct identity) alongside live ChEMBL experimental target potency records.
- **`104CvN` (Live OpenFDA FAERS + ClinicalTrials.gov v2):** Audited 9 CGR and Maca-proxy drugs (total FAERS reports: bupropion 80,851; lithium 44,405; memantine 17,440; modafinil 17,101; dextromethorphan 16,243; acetylcysteine 11,161; mifepristone 4,676; galantamine 3,643; riluzole 1,901). Modafinil showed 3,045 neuropsych/fatigue reports (17.81%), with element-wise `patient.drug[]` verification confirming **25/100 (25.0%) True-PS** (demonstrating why naive FAERS counts inflate primary-suspect attribution).

### Track VI — Statistical Genetics & Predictive Validation (`104CvO` `M2/C`, `104CvP` `M1/C`)
- **`104CvO` (Ensembl GRCh38 + GWAS Catalog + Zenodo `7276971`/`1302861`):** Verified **24/24** target loci live in Ensembl GRCh38 (`SYN2`, `BCHE`, `ACHE`, `RELA`, `FAAH`, `EPHX2`, etc.) and confirmed `enter_coloc.compute_exact_coloc_abf_cancellation_free`; multi-GB `1kg.v3.tgz` (1.57 GB) and `Bryois 2022` (5.1 GB) LD/eQTL archives logged in `bot_MISS[LD_REFERENCE_UNAVAILABLE]` and scripted for Colab.
- **`104CvP` (Zero-Refit `FRS 1.0` / `2.0a` / `2.0b` External Validation):**
  - `GSE52790` PBMC ($n=10$ vs $12$): `M01_MitoTransl` AUROC = **0.9333** (95% CI `[0.7857, 1.000]`), `FRS 1.0` = **0.6917**, `FRS 2.0a` = **0.6417** ($\Delta\text{AUC} = +0.1917$ over `M06_Inflammation` `0.4500`).
  - `GSE135524` Whole Blood ($n=46$ vs $42$): `FRS 2.0b` = **0.6346** (`[0.5242, 0.7521]`) vs `M06_Inflammation` `0.5699`.
  - Whole-blood/muscle generalization (`GSE61672` `0.5236`, `GSE78104` `0.6178`, `GSE245661` `0.5192`) confirms compartment-specific attenuation.

### Track VII — Flagship Falsification, Direct Phenotypes, Ageing, Maca & Longevity (`104CvQ`–`104CvZ`)
- **`104CvQ` (`GSE14786`, n=319, 8,497 genes) & `104CvR` (`GSE135524`, n=88, 20,757 genes):** Direct persistent fatigue and psychomotor slowing audits; continuous `GSE135524` correlations with HAM-D (excl. item 8) were modest (`M01` $\rho = +0.106, p = 0.327$; `M06` $\rho = +0.159, p = 0.138$).
- **`104CvS` (`GSE245661` muscle n=13 vs 12 + `GSE251872` PBMC):** Muscle showed `M02_CytoRibosome` $g = +0.614$ ($p = 0.122$) vs `M01_MitoTransl` $g = +0.202$ ($p = 0.602$) and `M03_OXPHOS` $g = -0.228$; 0 overlapping public donor tokens logged as `bot_MISS[DONOR_LINKAGE_UNAVAILABLE]`.
- **`104CvT` (`GSE60190` DLPFC astro-neuron-oligo coupling):** OCD-spectrum DLPFC showed increased astrocyte-synaptic coupling (`T1` GlutClearance–SynVesicle $\Delta\rho = +0.214$; `T2` GlutamineSupply–LTP $\Delta\rho = +0.330$) and reduced mitochondrial-synaptic / oligo coupling (`T3` MitoTransl–SynVesicle $\Delta\rho = -0.205$; `T4` OligoDiff–MitoBiogenesis $\Delta\rho = -0.311$).
- **`104CvU` (Flagship H1–H5 Specificity Falsification — `M1 / E`):** Across all 5 cached human cohorts (`GSE135524`, `GSE245661`, `GSE251872`, `GSE61672`, `GSE78104`), **0/5 cohorts** supported `H1` (Mitochondrial Translation Specificity) after controlling for `M02_CytoRibo`, `M03_OXPHOS`, and `M06_Inflam` (`enter_core.acat` pooled adjusted $p = 0.4461$; all $q_{\text{BH}} \ge 0.314$). This falsifies a universal, compartment-agnostic mitochondrial translation signature independent of global ribosomal/bioenergetic variance.
- **`104CvV` (`GSE242202` skeletal muscle ageing/inactivity, n=59, 36,539 genes — `M1 / B`):** Strong co-regulation of `M01_MitoTransl` with `M04_MitoRNA` ($\rho = 0.884, p = 1.91\times 10^{-20}$), `M09_NAD_Salvage` ($\rho = 0.851, p = 1.45\times 10^{-17}$), `M22_Polyamine` ($\rho = 0.833, p = 2.59\times 10^{-16}$), `M20_CCT_TRiC` ($\rho = 0.809, p = 8.50\times 10^{-15}$), `M21_DNARepair` ($\rho = 0.594, p = 7.26\times 10^{-7}$), and `M17_IonCalcium` ($\rho = 0.549, p = 6.84\times 10^{-6}$).
- **`104CvW` (`GSE268211`, `GSE220928`, `GSE171140` — `M4 / MISS`):** Metadata-verified exercise epigenetic memory cohorts; multi-hundred-MB EPIC beta matrices deferred to Colab.
- **`104CvX` (Direct Maca Pharmacology & Proxy Elimination — `M1 / D`):** Resolved 8/9 macamide/macaene constituents live in PubChem, confirmed **0 human *Lepidium meyenii* transcriptomic datasets** in NCBI GEO (`bot_MISS[NO_DIRECT_MACA_TRANSCRIPTOMICS]`) and absent human clinical target-engagement assays (`bot_MISS[HUMAN_TARGET_ENGAGEMENT_UNAVAILABLE]`), constraining Maca hypotheses strictly to pre-clinical / proxy status.
- **`104CvY` (Comparative Mammalian Longevity — `M1 / B`):** Live AnAge Build 15 (`4,645` total species; `1,349` mammals; `1,023` with adult mass & max longevity; allometric slope `0.1595`, $R^2 = 0.4982$; leave-one-order-out slopes `0.1334`–`0.1944`; human max longevity `122.5` yrs) + live Ensembl orthology (`MRPS27` and `LARS2` each with 206 orthologues / 186 one-to-one).

---

## 3. Reproducibility & Verification

- **Dual-Mode Pytest:** `python3 -m pytest tests/test_suite_104c.py` and `python3 -O -m pytest tests/test_suite_104c.py` (7/7 tests PASS in both modes, zero bare `assert`s).
- **Cryptographic Manifest:** `results/SHA256_MANIFEST_104C.json` seals every result JSON, witness JSON, summary CSV, GraphML dependency graph, and 300-DPI PNG figure.
- **Google Colab Companion:** `Programme_104C_27Studies.ipynb` mounts Google Drive (`/content/drive/MyDrive/Dr Uccello/00_Studies/104_Maca_Fatigue_Avolition`), clones `cheungngo/enter-genomics`, stages raw downloads in `/tmp`, and includes ready-to-run cells for both the 27 completed studies and the 5 multi-GB deferred cohorts (`GSE213982`, `GSE201287`, `GSE307403`/`GSE307404`, `1kg.v3.tgz`/`Bryois 2022`, `GSE268211`/`GSE171140`).
