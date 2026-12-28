# Programme EC-2026 Wave 2: 100 Open-Access Bioinformatics & Statistical Genomics Study Plans (`ECNEXT001`–`ECNEXT100` / `jMolPSY101`–`jMolPSY200`)

**Prepared:** December 28, 2026

**Inspiration Corpus:** [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v137.0.0`, *Molecular Resilience Atlas 79.0*, `3,562` studies across `141` suites; `enter-connections v2.0.0` with `20` bridges `BRIDGE-001`–`BRIDGE-020`, `53` hypotheses `HYP-EC-0001`–`HYP-EC-0053`, `160` contradictions across 4 KIS 2.0 axes, and `29` Atlas v9 targets) + Completed Wave-1 Suite `jMolPSY_R1` (`jMolPSY001`–`jMolPSY100`: `88/99` supported/bounded, `11/99` Tier `D` falsified/quarantined)

**Algorithmic Stack:** [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`v0.10.0`, all 11 packages: `enter_core`, `enter_ldsc`, `enter_magma`, `enter_twas`, `enter_coloc`, `enter_mr`, `cgr_enter`, `enter_fmap`, `enter_prs`, `enter_cell`, `enter_spatial`) & [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`, `ENTER-MOL-Λ6` & `SIE 2.1` under `SEP-088`)

**Governance Standard:** `ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6` — 100% open-access public datasets, zero controlled-access individual-level files, zero synthetic biological observations, strict `bot_MISS != 0.0` (zero imputation forbidden), `BAR_INCREMENT = 0`, RFC 8259 JSON, `ENTER-SHA256-MANIFEST/2.0`, and dual-mode `pytest` (`python3 -m pytest` & `python3 -O -m pytest`)

## 1. Strategic Architecture & How Wave 2 Extends `enter-conjectures`

Across `3,562` completed studies in `cheungngo/enter-conjectures` (`v137.0.0`) and the `100` executed studies of `jMolPSY_R1` (`jMolPSY001`–`jMolPSY100`), five high-leverage scientific frontiers remain open for open-access computational resolution:

1. **Turning Wave-1 Tier `D` Falsifications into Mechanistic Boundary Theorems (Track 1):** Eleven studies in `jMolPSY_R1` were falsified/quarantined (`11.1%` rate) due to whole-blood leukocyte confounding (`TENS-0017 NFKB1`, 54-cytokine ASD, PBMC ER stress, blood DNAm/alcohol EWAS) or absence of direct bulk PPI/co-expression bridges (`HYP-EC-0039/41/43/44/45/47/48`). Track 1 tests whether these signals vanish completely after cell-type purification or re-emerge in purified glia, metabolic intermediates, or specific stress states.

2. **Adjudicating Unresolved Biological Contradictions (`TENS-0004`–`TENS-0038`, Track 2):** `enter-connections v2.0.0` logs `157` biological tensions (`CONTEXT_DEPENDENCE`, `ORTHOGONAL_AXIS_TENSION`, `INSUFFICIENT_POWER`) across anchor genes (`ABAT`, `ATP2A2`, `C4A`, `C9orf72`, `CCDC71L`, `EIF5A`, `ESR1`, `GLP1R`, `GPR139`, `HDAC1`, `IL7R`, `NAMPT`, `NUP93`, `ODC1`, `ORAI1`, `SARM1`, `STMN2`, `UNC13A`). Track 2 resolves each contradiction via tissue-matched eQTL/sQTL, multi-ancestry GWAS, and negative-control triangulation.

3. **Expanding Cross-Organ Bridges Beyond Psychiatry (Tracks 3–8):** Inspired by `rOnc` (`101` oncology studies), `110H` (`36` ALS/MND studies), `111A` (sex/XCI), `083D`/`086` (ageing/longevity), `102B`–`105A` (Cheung Glutamatergic Regimen & SEA-AD spatial), and `BRIDGE-011`–`BRIDGE-020` (`ESR2`, `NUP153`, `BARD1`, `BRCA1`, `STIM1`, `C9orf72`, `LIMD1`), Tracks 3–8 unify nuclear-pore/splicing, spatial/single-cell firewalls, mitochondrial longevity, sex/XCI dosage, ER-Ca²⁺/synaptic resilience, and oncology–neurodegeneration inverse comorbidity.

4. **Multi-Ancestry Fine-Mapping & Structural Drug Discovery (Tracks 9–10):** Extending `CONN06B` (EUR/EAS/AFR LD portability), `rDrugN` (pharmacological triangulation), and `EMOL01`–`EMOL11` (`295` molecular drug-discovery studies), Tracks 9–10 deploy trans-ancestry SuSiE fine-mapping, GPCR active/inactive structural ensembles, AlphaMissense pathogenicity, LINCS L1000 dual-backfire reversal, and OpenFDA FAERS True-PS + DDInter safety audits.

### Track Overview (10 Tracks × 10 Studies = 100 Plans)

| Track | Study IDs | Wave-2 Alias | Core Focus | Primary EC-2026 Anchors | 
| ----- | ----- | ----- | ----- | ----- | 
| **Track 1** | `ECNEXT001`–`ECNEXT010` | `jMolPSY101`–`jMolPSY110` | Wave-1 Tier `D` Falsification Adjudication & Cell-Type Rescue | `HYP-EC-0039/41/43–48`, `TENS-0017`, `BRIDGE-003/008` | 
| **Track 2** | `ECNEXT011`–`ECNEXT020` | `jMolPSY111`–`jMolPSY120` | Unresolved Biological Contradictions (`CONTEXT_DEPENDENCE` / `ORTHOGONAL_AXIS`) | `TENS-0004`–`TENS-0038` | 
| **Track 3** | `ECNEXT021`–`ECNEXT030` | `jMolPSY121`–`jMolPSY130` | Nuclear Pore (`NUP153`/`NUP93`), Cryptic Exons & Cross-Organ Splicing | `BRIDGE-001`, `012`–`014`, `019`, `110H` | 
| **Track 4** | `ECNEXT031`–`ECNEXT040` | `jMolPSY131`–`jMolPSY140` | Single-Cell, Spatial Transcriptomics & Deconvolution Firewalls | `BRIDGE-008`, `102BvD`, `105A`, `REV002C` | 
| **Track 5** | `ECNEXT041`–`ECNEXT050` | `jMolPSY141`–`jMolPSY150` | Mitochondrial Translation, Bioenergetics, NAD+/Polyamine & Longevity | `BRIDGE-002`, `082A`, `083D`, `086` | 
| **Track 6** | `ECNEXT051`–`ECNEXT060` | `jMolPSY151`–`jMolPSY160` | Sex-Biased Bioenergetics, XCI Escapees & Neurosteroid Architecture | `BRIDGE-005`, `011`, `111A`, `107B` | 
| **Track 7** | `ECNEXT061`–`ECNEXT070` | `jMolPSY161`–`jMolPSY170` | ER Ca²⁺ (`STIM1`/`ORAI1`/`ATP2A2`), Glutamate & Synaptic Resilience | `BRIDGE-004`, `017`, `018`, `CGR` | 
| **Track 8** | `ECNEXT071`–`ECNEXT080` | `jMolPSY171`–`jMolPSY180` | DNA Repair (`BRCA1`/`BARD1`), Cancer–Brain Inverse Comorbidity & Viral Axes | `BRIDGE-007`, `015`, `016`, `020`, `rOnc` | 
| **Track 9** | `ECNEXT081`–`ECNEXT090` | `jMolPSY181`–`jMolPSY190` | Multi-Ancestry Fine-Mapping, LD Portability & Pleiotropy Firewalls | `BRIDGE-009`, `CONN06B`, `097D` | 
| **Track 10** | `ECNEXT091`–`ECNEXT100` | `jMolPSY191`–`jMolPSY200` | Structural Pharmacology (`enter-mol`), GPCR State-Space & FAERS True-PS | `BRIDGE-010`, `EMOL01`–`EMOL11`, `rDrugN` | 

## 2. Master Open-Access Public Dataset & Direct Download Registry

Every dataset below is **100% open access** (zero dbGaP/EGA/UKB restricted application required) and programmatically downloadable via HTTPS, FTP, S3, or public REST/GraphQL API.

| Dataset ID | Resource / Consortium | Data Type | Direct Download / API URL | 
| ----- | ----- | ----- | ----- | 
| **DS-01** | PGC3 / PGC Public Summary Statistics | Psychiatric GWAS (SCZ, BIP, MDD, ASD, ADHD, OCD, PTSD, ANX) | https://pgc.unc.edu/for-researchers/download-results/ | 
| **DS-02** | NHGRI-EBI GWAS Catalog (FTP) | Harmonized GWAS summary stats & associations | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/ | 
| **DS-03** | FinnGen Public Release (R11 / R12) | 2,400+ Finnish endpoint GWAS summary stats | https://www.finngen.fi/en/access_results | 
| **DS-04** | Biobank Japan (BBJ / PheWeb.jp) | East Asian GWAS summary statistics (220+ traits) | https://pheweb.jp/downloads | 
| **DS-05** | Pan-UK Biobank (Broad AWS S3) | Multi-ancestry (EUR/AFR/EAS/CSA/AMR) GWAS manifest | https://pan.ukbb.broadinstitute.org/downloads | 
| **DS-06** | IEU OpenGWAS API | Curated GWAS summary stats & MR instruments | https://gwas.mrcieu.ac.uk/ | 
| **DS-07** | GTEx Portal (v8 / v10 Open Bulk) | 54-tissue median TPM, eQTLs, sQTLs, sex-biased eQTLs | https://gtexportal.org/home/downloads/adult-gtex/overview | 
| **DS-08** | EBI eQTL Catalogue (R7 / R8 FTP) | Uniformly processed eQTL/sQTL/txQTL across 100+ cell/tissue datasets | https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/ | 
| **DS-09** | OneK1K sc-eQTL (Yazar et al.) | 14-immune-cell-type single-cell eQTL summary stats | https://onek1k.org/ | 
| **DS-10** | Bryois et al. Brain Cell-Type eQTL | 8 CNS cell-type eQTLs (microglia, astrocytes, OPCs, neurons) | https://zenodo.org/records/5543735 | 
| **DS-11** | PsychENCODE Capstone 1 & 2 (Open Resource) | Adult/developmental brain eQTLs, sQTLs, cQTLs, GRNs | http://resource.psychencode.org/ | 
| **DS-12** | BrainSpan Developmental Transcriptome | Spatiotemporal human brain RNA-seq (8 pcw–40 yrs) | https://www.brainspan.org/static/download.html | 
| **DS-13** | SEA-AD (Seattle Alzheimer's Disease Brain Cell Atlas) | Open AWS S3 snRNA-seq & MERFISH spatial brain atlas | https://portal.brain-map.org/explore/seattle-alzheimers-disease | 
| **DS-14** | Allen Brain Cell (ABC) Atlas | Whole-brain spatial MERFISH & scRNA-seq open data | https://portal.brain-map.org/atlases-and-data/bkp/abc-atlas | 
| **DS-15** | Broad MitoCarta 3.0 | 1,136 human mitochondrial genes & 149 MitoPathways | https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls | 
| **DS-16** | Human Protein Atlas (HPA v23/24) | Tissue, brain-region, single-cell & subcellular protein/RNA TSVs | https://www.proteinatlas.org/about/download | 
| **DS-17** | SynGO (Synaptic Gene Ontologies) | Curated pre-/post-synaptic compartment annotations | https://www.syngoportal.org/ | 
| **DS-18** | SFARI Gene | Curated ASD risk-gene scores & syndromic annotations | https://gene.sfari.org/database/human-gene/ | 
| **DS-19** | Open Targets Platform (GraphQL & FTP) | Target–disease genetic/tractability/safety evidence | https://api.platform.opentargets.org/api/v4/graphql | 
| **DS-20** | STRING v12.5 PPI Database | Protein–protein interaction networks & functional enrichment | https://string-db.org/cgi/download | 
| **DS-21** | Reactome Pathway Database | Curated human molecular pathways & gene sets | https://reactome.org/download-data | 
| **DS-22** | Ensembl REST & BioMart / GENCODE v46 | Gene coordinates, biotypes, transcript/exon annotations | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/ | 
| **DS-23** | gnomAD v4.1 (Open Public) | pLI, LOEUF constraint metrics & multi-ancestry allele frequencies | https://gnomad.broadinstitute.org/downloads | 
| **DS-24** | AlphaMissense Precomputed Predictions | Genome-wide missense pathogenicity scores (Zenodo/GCS) | https://zenodo.org/records/8208688 | 
| **DS-25** | SpliceAI Precomputed & Pangolin | Genome-wide splicing delta scores (Illumina BaseSpace / open) | https://github.com/Illumina/SpliceAI | 
| **DS-26** | AlphaFold Protein Structure DB (v4) | Human proteome 3D structures & pLDDT/PAE | https://alphafold.ebi.ac.uk/download | 
| **DS-27** | RCSB PDB & GPCRdb REST API | Experimental structures & GPCR active/inactive state annotations | https://gpcrdb.org/services/ | 
| **DS-28** | ChEMBL v34 / v35 & BindingDB | Bioactivity (IC50/Ki/EC50), target selectivity, ligand structures | https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/ | 
| **DS-29** | SigCom LINCS / CLUE L1000 Open Signatures | Chemical & genetic perturbation transcriptomic signatures | https://maayanlab.cloud/sigcom-lincs/ | 
| **DS-30** | Broad DepMap Public Releases | Pan-cancer CRISPR/RNAi gene dependencies & expression | https://depmap.org/portal/data_page/ | 
| **DS-31** | GDC / TCGA Pan-Cancer Atlas (Open-Access) | Open-access expression, clinical survival & somatic summaries | https://gdc.cancer.gov/about-data/publications/pancanatlas | 
| **DS-32** | OpenFDA FAERS Drug Event API | Real-world pharmacovigilance adverse-event counts & True-PS | https://api.fda.gov/drug/event.json | 
| **DS-33** | ClinicalTrials.gov v2 REST API | Trial phases, endpoints, statuses & sponsor metadata | https://clinicaltrials.gov/api/v2/studies | 
| **DS-34** | DDInter Drug–Drug Interaction DB | Curated DDI severity & mechanism tables | https://ddinter.scbdd.com/download/ | 
| **DS-35** | Metabolomics Workbench REST API | Public human/brain/blood metabolomics studies (kynurenine, lipids, SCFAs) | https://www.metabolomicsworkbench.org/rest/ | 
| **DS-36** | EWAS Catalog & EWAS Atlas | Open epigenome-wide DNAm summary stats (smoking, alcohol, ageing, psych) | https://www.ewascatalog.org/download/ | 
| **DS-37** | HAGR AnAge & GenAge Databases | Comparative vertebrate lifespan & ageing-gene curated tables | https://genomics.senescence.info/download.html | 
| **DS-38** | ENCODE & Roadmap Epigenomics Portal | Tissue/cell-type ATAC-seq, ChIP-seq (ESR1/ESR2/H3K27ac) & Hi-C loops | https://www.encodeproject.org/ | 
| **DS-39** | 1000 Genomes Phase 3 (EUR/EAS/AFR/AMR/SAS) | Open LD reference panels for LDSC, SuSiE & multi-ancestry fine-mapping | https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ | 
| **DS-40** | NCBI GEO Verified Open Series (FTP) | Direct series matrices: `GSE43292`, `GSE11882`, `GSE80655`, `GSE104462`, `GSE157988`, `GSE122063`, `GSE53987`, `GSE21138`, `GSE102556`, `GSE174367`, `GSE15222`, `GSE125050`, `GSE98793`, `GSE18123` | https://ftp.ncbi.nlm.nih.gov/geo/series/ | 

## 3. Track 1: Wave-1 Tier `D` Falsification Adjudication & Cell-Type Rescue (`ECNEXT001`–`ECNEXT010`)

Every study in Track 1 directly revisits one of the 11 Wave-1 `jMolPSY_R1` Tier `D` falsifications to distinguish **true biological nulls** from **bulk-tissue masking** or **indirect metabolic mediation**.

### `ECNEXT001` (`jMolPSY101`) — Cell-Type-Purified Microglial vs. Whole-Blood `NFKB1` Adjudication (`TENS-0017`)

* **EC-2026 Anchor:** `jMolPSY021` (Tier `D` whole-blood quarantine), `TENS-0017` (`NFKB1` positive in `109FvJ`, refuted in blood/bulk).

* **Target Genes / Pathways:** `NFKB1`, `NFKBIA`, `RELA`, `TNFAIP3`, `RELB`.

* **Objective & Falsification Boundary:** Test whether `NFKB1` psychiatric/neurodegenerative cis-eQTL colocalization is strictly restricted to purified CNS microglia (`Bryois 2022`) and disappears in whole-blood (`OneK1K` neutrophil/monocyte-adjusted) and carotid atheroma (`GSE43292`). Falsified if microglial `PP.H4 < 0.50` across SCZ/MDD/AD.

* **Pipeline:** `enter_coloc` (ABF + SuSiE) + `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-10` (https://zenodo.org/records/5543735), `DS-09` (https://onek1k.org/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-40` `GSE43292` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/).

### `ECNEXT002` (`jMolPSY102`) — Metabolite-Mediated Rescue Test of `HYP-EC-0041` (`SLC7A11`–`NDUFS1` via Glutathione/Cystine)

* **EC-2026 Anchor:** `jMolPSY013` (Tier `D` no direct PPI/co-expression), `HYP-EC-0041` (Adamic-Adar `5.0`).

* **Target Genes / Pathways:** `SLC7A11`, `NDUFS1`, `GCLC`, `GCLM`, `GPX4`, `GSS` (glutathione–Complex I axis).

* **Objective & Falsification Boundary:** Because Wave 1 falsified direct `SLC7A11`–`NDUFS1` PPI/bulk co-expression, test whether a 2-step **metabolite-mediated** bridge via blood/brain glutathione (`GSH`/`GSSG`) and cystine mQTLs links `SLC7A11` to `NDUFS1` expression in `GSE11882` and `Metabolomics Workbench`. Falsified if mediation indirect effect `p > 0.05` after BH-FDR.

* **Pipeline:** `enter_mr` (2-step multivariable MR) + `enter_twas` + `enter_core` strict `bot_MISS` audit.

* **Public Datasets & Links:** `DS-35` (https://www.metabolomicsworkbench.org/rest/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/).

### `ECNEXT003` (`jMolPSY103`) — Myeloid-Only `CD40` × `NDUFS1` Single-Cell Co-Expression & Ligand–Receptor Audit (`HYP-EC-0048`)

* **EC-2026 Anchor:** `jMolPSY015` (Tier `D`), `HYP-EC-0048`, `TENS-0011` (`CD40`), `TENS-0021` (`NDUFS1`).

* **Target Genes / Pathways:** `CD40`, `CD40LG`, `NDUFS1`, `TRAF2`, `TRAF6`, `SDHA`.

* **Objective & Falsification Boundary:** Evaluate whether `CD40`–`NDUFS1` coupling is masked in bulk cortex (`jMolPSY015`) but active specifically within SEA-AD activated microglia (`Micro-PVM`) or `OneK1K` CD14+ monocytes. Falsified if donor-clustered partial correlation `|r| < 0.15` or `FDR >= 0.05` inside purified myeloid cells.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_cell.paired_donor_contrast` + `enter_coloc`.

* **Public Datasets & Links:** `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-09` (https://onek1k.org/), `DS-10` (https://zenodo.org/records/5543735).

### `ECNEXT004` (`jMolPSY104`) — T-Cell Exhaustion vs. Brain Ageing Audit of `HYP-EC-0045` (`SIRT5`–`PDCD1`)

* **EC-2026 Anchor:** `jMolPSY020` (Tier `D`), `HYP-EC-0045`, `TENS-0026` (`PDCD1`), `TENS-0028` (`SIRT5`).

* **Target Genes / Pathways:** `SIRT5`, `PDCD1`, `LAG3`, `HAVCR2`, `TOX`, `CPS1`, `GLUD1`.

* **Objective & Falsification Boundary:** Test whether `SIRT5`–`PDCD1` coupling is a **tumor-infiltrating T-cell / peripheral CD8+ T-cell** phenomenon (TCGA Pan-Cancer + `OneK1K` CD8+ T cells) that is genuinely absent in non-infiltrated human cortex (`GSE11882`), thereby establishing an organ-boundary theorem. Falsified if TCGA CD8+ T-cell-adjusted correlation is also null.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_twas` + `enter_mol` `SIE 2.1` L2/minimax fibre audit.

* **Public Datasets & Links:** `DS-31` (https://gdc.cancer.gov/about-data/publications/pancanatlas), `DS-09` (https://onek1k.org/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/).

### `ECNEXT005` (`jMolPSY105`) — Two-Sample Cis-pQTL Mendelian Randomization Firewall for the 54-Cytokine ASD Meta-Analysis

* **EC-2026 Anchor:** `jMolPSY023` (Tier `D` whole-blood confounding quarantine), `BRIDGE-003`.

* **Target Genes / Pathways:** 54 ASD-reported cytokines (`IL6`, `IL1B`, `TNF`, `IFNG`, `CCL2`, `CXCL8`, `IL17A`, `TGFB1`, etc.).

* **Objective & Falsification Boundary:** Replace bulk-blood observational ASD cytokine correlations with strict **cis-pQTL-only** (UKB-PPP / SCALLOP open summary stats in GWAS Catalog/OpenGWAS) 2-sample MR against PGC3 ASD, enforcing Steiger directionality and reverse-MR (ASD liability → cytokines). Falsified if zero cytokines pass cis-pQTL IVW `FDR < 0.05` + MR-Egger intercept `p > 0.05`.

* **Pipeline:** `enter_mr` (IVW, Weighted Median, MR-Egger, Steiger) + `enter_coloc` + `enter_fmap`.

* **Public Datasets & Links:** `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-06` (https://gwas.mrcieu.ac.uk/).

### `ECNEXT006` (`jMolPSY106`) — Leukocyte-Deconvolved Immunometabolic MDD Biotype Replication (`REV002A–C` vs. `GSE98793`/`GSE102556`)

* **EC-2026 Anchor:** `jMolPSY026` (Tier `D`), `REV002A`–`REV002C`, `BRIDGE-008`.

* **Target Genes / Pathways:** Immunometabolic MDD signature (`CRP`, `IL6R`, `LEP`, `ADIPOQ`, `STAT3`, `SLC2A1`, `HK2`).

* **Objective & Falsification Boundary:** Deconvolve blood MDD (`GSE98793`, `N=192`) and 6-region post-mortem brain MDD (`GSE102556`, `N=260`) using LM22/CNS reference signatures to test whether the immunometabolic MDD biotype survives complete neutrophil/monocyte/microglia proportion regression. Falsified if biotype separation AUC drops `< 0.55` post-deconvolution.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_prs.bounded_loss_tv_bound` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-40` `GSE98793` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98793/matrix/), `DS-40` `GSE102556` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102556/matrix/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT007` (`jMolPSY107`) — Endoplasmic Reticulum Stress Perturbation Audit of `HYP-EC-0039` (`NFKB1`–`FOXRED2`) in LINCS L1000

* **EC-2026 Anchor:** `jMolPSY052` (Tier `D`), `HYP-EC-0039`, `BRIDGE-006`.

* **Target Genes / Pathways:** `NFKB1`, `FOXRED2`, `TXNDC16`, `HSPA5`, `DDIT3`, `ERN1`, `XBP1`.

* **Objective & Falsification Boundary:** Test whether `NFKB1`–`FOXRED2` coupling is **conditionally induced** only under pharmacological ER stress (tunicamycin/thapsigargin) or NF-κB inhibition in SigCom LINCS L1000 & DepMap co-essentiality, despite being null at baseline in GTEx/STRING. Falsified if neither ER-stress perturbation concordance nor DepMap Chronos co-dependency reaches `FDR < 0.05`.

* **Pipeline:** `cgr_enter` perturbation concordance + `enter_twas` + `enter_core`.

* **Public Datasets & Links:** `DS-29` (https://maayanlab.cloud/sigcom-lincs/), `DS-30` (https://depmap.org/portal/data_page/), `DS-20` (https://string-db.org/cgi/download).

### `ECNEXT008` (`jMolPSY108`) — DepMap Co-Essentiality & Mitochondrial Complex I Rescue Audit of `HYP-EC-0043/0044` (`FOXRED2` × `NDUFS1`/`PDCD1`)

* **EC-2026 Anchor:** `jMolPSY053` (Tier `D`), `HYP-EC-0043`, `HYP-EC-0044`.

* **Target Genes / Pathways:** `FOXRED2`, `FOXRED1` (positive control Complex I assembly factor), `NDUFS1`, `PDCD1`, `ERLEC1`.

* **Objective & Falsification Boundary:** Use `FOXRED1` as a positive control in Broad DepMap CRISPR Chronos scores (`>1,100` cell lines) to test whether `HYP-EC-0043` (`FOXRED2`–`NDUFS1`) is a **paralog-name collision artifact** (`FOXRED2` ERAD vs. `FOXRED1` Complex I assembly). Falsified as a genuine `FOXRED2`–`NDUFS1` bridge if `FOXRED1`–`NDUFS1` `r > 0.50` while `FOXRED2`–`NDUFS1` `|r| < 0.10`.

* **Pipeline:** `enter_core` + `enter_cell.paired_donor_contrast` + `enter_mol` `verify_algorithm_contracts`.

* **Public Datasets & Links:** `DS-30` (https://depmap.org/portal/data_page/), `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls), `DS-20` (https://string-db.org/cgi/download).

### `ECNEXT009` (`jMolPSY109`) — Purified Monocyte vs. Whole-PBMC ER Stress & Inflammasome Firewall (`BRIDGE-008`)

* **EC-2026 Anchor:** `jMolPSY056` (Tier `D`), `BRIDGE-008`.

* **Target Genes / Pathways:** `XBP1`, `ATF4`, `ATF6`, `NLRP3`, `CASP1`, `PPARGC1A`, `TFAM`.

* **Objective & Falsification Boundary:** Quantify cell-composition inflation of PBMC ER-stress/inflammasome signatures (`GSE18123` / `OneK1K` sorted lineages) by comparing unadjusted PBMC differential expression against `OneK1K` purified CD14+ monocytes, CD4+ T, and NK cells. Falsified if >75% of PBMC ER-stress signals collapse after lineage adjustment.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array` + `enter_coloc`.

* **Public Datasets & Links:** `DS-09` (https://onek1k.org/), `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-40` `GSE18123` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE18nnn/GSE18123/matrix/).

### `ECNEXT010` (`jMolPSY110`) — Smoking/Leukocyte-Adjusted Epigenetic MR of `LMNA` Ageing & Alcohol DNAm EWAS

* **EC-2026 Anchor:** `jMolPSY081` & `jMolPSY085` (Tier `D`), `HYP-EC-0047`, `TENS-0019` (`LMNA`).

* **Target Genes / Pathways:** `LMNA`, `LMNB1`, `AHRR` (smoking positive control), `SLC7A11`, `PHGDH` (alcohol EWAS CpGs).

* **Objective & Falsification Boundary:** Using EWAS Catalog open summary stats + GoDMC/eQTL Catalogue mQTLs, separate true alcohol/ageing CpGs from `AHRR`-linked smoking and leukocyte-proportion confounders, and test whether `LMNA` cis-mQTLs (rather than weak GWAS SNPs) drive brain ageing in `GSE11882`/`GSE122063`. Falsified if mQTL-MR IVW `FDR >= 0.05` after `AHRR` exclusion.

* **Pipeline:** `enter_mr` + `enter_coloc` + `enter_ldsc`.

* **Public Datasets & Links:** `DS-36` (https://www.ewascatalog.org/download/), `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-40` `GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/).

## 4. Track 2: Resolving Unresolved `enter-conjectures` Biological Contradictions (`ECNEXT011`–`ECNEXT020`)

Track 2 directly targets the highest-priority unresolved `CONTEXT_DEPENDENCE`, `ORTHOGONAL_AXIS_TENSION`, and `INSUFFICIENT_POWER` tensions in `enter-connections v2.0.0`.

### `ECNEXT011` (`jMolPSY111`) — `TENS-0004` (`ABAT`) GABA-Catabolism vs. Mitochondrial dNTP-Salvage Context Split

* **EC-2026 Anchor:** `TENS-0004` (`ABAT` A+ in `107AvA`, Tier `D` in `107BvX`).

* **Target Genes / Pathways:** `ABAT`, `ALDH5A1`, `GAD1`, `GAD2`, `SUCLA2`, `DGUOK` (mitochondrial nucleoside salvage).

* **Objective & Falsification Boundary:** Resolve why `ABAT` passes in synaptic GABAergic analyses (`107AvA`) yet fails in neurosteroid withdrawal (`107BvX`) by partitioning `ABAT` brain eQTL/sQTLs and GTEx co-expression into GABA-shunt vs. mitochondrial dNTP-salvage modules across 13 GTEx brain regions. Falsified if no region-specific isoform/co-expression split (`p < 0.01`) exists.

* **Pipeline:** `enter_twas` + `enter_coloc` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls), `DS-11` (http://resource.psychencode.org/).

### `ECNEXT012` (`jMolPSY112`) — `TENS-0005` (`ATP2A2` / SERCA2) Isoform-Specific Cardiac vs. Cortical Colocalization

* **EC-2026 Anchor:** `TENS-0005` (`ATP2A2` A+ in `084DvT`, Tier `D` in `CONN02vD`), `TENS-0033` (`CALCIUM_HANDLING`).

* **Target Genes / Pathways:** `ATP2A2` (`SERCA2a` cardiac vs. `SERCA2b` neuronal/ubiquitous), `PLN`, `SLN`, `RYR2`, `ITPR1`.

* **Objective & Falsification Boundary:** Test whether `TENS-0005` arises from `ATP2A2` alternative 3'-end splicing (`SERCA2a` vs. `SERCA2b`) yielding discordant colocalization between PGC3 SCZ/BIP and FinnGen heart failure / arrhythmia. Falsified if both isoforms share a single causal variant (`PP.H4 >= 0.80`) with concordant sign.

* **Pipeline:** `enter_coloc` (multi-trait HyPrColoc/ABF) + `enter_fmap` + `enter_twas`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-03` (https://www.finngen.fi/en/access_results).

### `ECNEXT013` (`jMolPSY113`) — `TENS-0008` (`C4A`) MHC Structural Haplotype vs. Peripheral Complement Contradiction

* **EC-2026 Anchor:** `TENS-0008` (`C4A` A+ in `074DvE`, Tier `D` in `110EvS`).

* **Target Genes / Pathways:** `C4A`, `C4B`, `CSMD1`, `CR1`, `C1QA`, `C3` (synaptic pruning vs. peripheral autoimmunity).

* **Objective & Falsification Boundary:** Disentangle `C4A` cortical expression-driven SCZ risk from non-MHC complement (`CSMD1`, `C1QA`) and ALS/autoimmune nulls (`110EvS`) using BrainSpan developmental trajectories, Bryois microglial eQTLs, and Open Targets genetic evidence outside the extended MHC (`chr6:25-34Mb`). Falsified if non-MHC complement genes replicate `C4A` SCZ enrichment (`FDR < 0.05`) in ALS/MND.

* **Pipeline:** `enter_ldsc` (MHC-excluded partitioned heritability) + `enter_magma.acat_array` + `enter_coloc`.

* **Public Datasets & Links:** `DS-12` (https://www.brainspan.org/static/download.html), `DS-10` (https://zenodo.org/records/5543735), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-19` (https://api.platform.opentargets.org/api/v4/graphql).

### `ECNEXT014` (`jMolPSY114`) — `TENS-0009` (`C9orf72`) Orthogonal-Axis Resolution: ALS/FTD Haploinsufficiency vs. Psychiatric Null

* **EC-2026 Anchor:** `TENS-0009` (`C9orf72` A+ in `110EvAA`, Tier `D` in `110EvG`), `BRIDGE-019`.

* **Target Genes / Pathways:** `C9orf72`, `SMCR8`, `WDR41`, `TBK1`, `OPTN`, `SQSTM1` (autophagy–lysosome).

* **Objective & Falsification Boundary:** Test whether `C9orf72` cis-eQTLs and `SMCR8`/`WDR41` complex partners colocalize selectively with ALS/FTD (van Rheenen 2021 open GWAS) while remaining strictly orthogonal (`PP.H3 >= 0.80` or `PP.H4 < 0.10`) to SCZ/BIP/MDD. Falsified if `C9orf72` brain eQTL colocalizes (`PP.H4 >= 0.70`) with PGC3 SCZ or BIP.

* **Pipeline:** `enter_coloc` + `enter_mr` + `enter_ldsc` (local genetic correlation).

* **Public Datasets & Links:** `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT015` (`jMolPSY115`) — `TENS-0010` (`CCDC71L`) & `TENS-0015` (`GPR139`) Power-Bound Multi-Ancestry Rescue

* **EC-2026 Anchor:** `TENS-0010` (`CCDC71L` 083EvA vs. 083DvA), `TENS-0015` (`GPR139` 110AvH vs. 110BvB).

* **Target Genes / Pathways:** `CCDC71L`, `GPR139` (habenular orphan GPCR), `DRD2`, `OPRM1`, `CHRNA5`.

* **Objective & Falsification Boundary:** Combine EUR (`FinnGen R11` + `PGC3`), EAS (`Biobank Japan`), and `Pan-UKBB` meta-analytic power to resolve whether `CCDC71L` (metabolic/lipids) and `GPR139` (habenular negative-affect/anhedonia) are underpowered true signals or EUR-only LD artifacts. Falsified if trans-ancestry meta-Z `< 3.0` and GPCRdb/ChEMBL target tractability fails `SIE 2.1`.

* **Pipeline:** `enter_fmap` (multi-ancestry SuSiE) + `enter_mr` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-03` (https://www.finngen.fi/en/access_results), `DS-04` (https://pheweb.jp/downloads), `DS-05` (https://pan.ukbb.broadinstitute.org/downloads), `DS-27` (https://gpcrdb.org/services/).

### `ECNEXT016` (`jMolPSY116`) — `TENS-0012` (`EIF5A`) Hypusination Axis (`DHPS`/`DOHH`) vs. Bulk Ageing Contradiction

* **EC-2026 Anchor:** `TENS-0012` (`EIF5A` A+ in `083FvD`, Tier `D` in cross-check), `HYP-EC-0042` (`SIRT5`–`EIF5A`).

* **Target Genes / Pathways:** `EIF5A`, `EIF5A2`, `DHPS`, `DOHH`, `ODC1`, `SRM`, `SMS` (spermidine–hypusination–autophagy).

* **Objective & Falsification Boundary:** Test whether spermidine-dependent `EIF5A` hypusination (`DHPS`/`DOHH`) mediates cortical mitochondrial/autophagy preservation (`TFEB`, `BECN1`) across `GSE11882` (ages 20–99) and `HAGR GenAge`, resolving `TENS-0012` by distinguishing `EIF5A` mRNA from `DHPS`/`DOHH` enzymatic-pathway activity. Falsified if `DHPS`/`DOHH` age-trajectory slope `p > 0.05` across all 4 `GSE11882` brain regions.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array` + `enter_twas`.

* **Public Datasets & Links:** `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/), `DS-37` (https://genomics.senescence.info/download.html), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT017` (`jMolPSY117`) — `TENS-0014` (`GLP1R`) & `TENS-0016` (`HDAC1`) Tissue-Specific Epigenetic & Incretin Boundaries

* **EC-2026 Anchor:** `TENS-0014` (`GLP1R`), `TENS-0016` (`HDAC1` orthogonal axis in `107BvV`).

* **Target Genes / Pathways:** `GLP1R`, `GIPR`, `HDAC1`, `HDAC2`, `SIN3A`, `KDM1A`.

* **Objective & Falsification Boundary:** Resolve `TENS-0014` (`GLP1R` positive in cardiometabolic/addiction `CONN02BvD`, null in bulk cortex) by auditing hypothalamic/brainstem vs. cortical `GLP1R` expression (`GTEx` + `HPA` + `ABC Atlas`), and resolve `TENS-0016` (`HDAC1`) by contrasting class-I HDAC chromatin accessibility in `ENCODE` brain vs. blood. Falsified if cortical `GLP1R` TPM exceeds hypothalamic/pancreatic levels or if `HDAC1` brain/blood eQTLs share `PP.H4 >= 0.80`.

* **Pipeline:** `enter_coloc` + `enter_twas` + `enter_spatial`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-16` (https://www.proteinatlas.org/about/download), `DS-14` (https://portal.brain-map.org/atlases-and-data/bkp/abc-atlas), `DS-38` (https://www.encodeproject.org/).

### `ECNEXT018` (`jMolPSY118`) — `TENS-0017` (`IL7R`) & `TENS-0020` (`NAMPT`) Immune-vs-Metabolic Axis Disentanglement

* **EC-2026 Anchor:** `TENS-0017` (`IL7R` `109FvE` vs. refuted), `TENS-0020` (`NAMPT` `082AvD` vs. refuted), `HYP-EC-0049`.

* **Target Genes / Pathways:** `IL7R`, `JAK3`, `STAT5A`, `NAMPT`, `NMNAT1`, `NMNAT2`, `PARP1`.

* **Objective & Falsification Boundary:** Adjudicate `IL7R` (exon-6 splicing `rs6897932` in MS/autoimmunity vs. psychiatric nulls) and `NAMPT` (intracellular NAD⁺ salvage `iNAMPT` vs. extracellular pro-inflammatory `eNAMPT`/visfatin) via `eQTL Catalogue R8` sQTLs and `FinnGen R11` autoimmune vs. neuropsychiatric GWAS. Falsified if `IL7R` sQTL colocalizes with MDD/SCZ (`PP.H4 >= 0.50`) or `NAMPT` fails to split into immune vs. neuronal modules.

* **Pipeline:** `enter_coloc` + `enter_mr` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT019` (`jMolPSY119`) — `TENS-0024` (`ODC1`) & `TENS-0025` (`ORAI1`) Orthogonal-Axis Polyamine–SOCE Stress Audit

* **EC-2026 Anchor:** `TENS-0024` (`ODC1`), `TENS-0025` (`ORAI1`), `HYP-EC-0040` (`SLC7A11`–`ODC1`), `HYP-EC-0052` (`ODC1`–`DNA_REPAIR`).

* **Target Genes / Pathways:** `ODC1`, `AZIN1`, `SAT1`, `ORAI1`, `STIM1`, `SLC7A11`.

* **Objective & Falsification Boundary:** Test why `ODC1` and `ORAI1` show orthogonal sign inversions across proliferative/oncology (`DepMap`/`TCGA`) vs. post-mitotic cortical (`GTEx`/`SEA-AD`) contexts. Falsified if `ODC1`/`ORAI1` expression–survival slopes have identical sign in TCGA gliomas and SEA-AD cortical neurons.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_twas` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-30` (https://depmap.org/portal/data_page/), `DS-31` (https://gdc.cancer.gov/about-data/publications/pancanatlas), `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease).

### `ECNEXT020` (`jMolPSY120`) — `TENS-0027` (`SARM1`) & `TENS-0034` (`CCT_TRIC`) Axonal Degeneration vs. Chaperonin Resilience Audit

* **EC-2026 Anchor:** `TENS-0027` (`SARM1`), `TENS-0034` (`CCT_TRIC` chaperonin complex `TCP1`/`CCT2`–`CCT8`).

* **Target Genes / Pathways:** `SARM1`, `NMNAT2`, `MAP3K12` (`DLK`), `TCP1`, `CCT2`, `CCT3`, `CCT4`, `CCT5`, `CCT6A`, `CCT7`, `CCT8`.

* **Objective & Falsification Boundary:** Resolve `SARM1` (Wallerian NADase degeneration) and `CCT/TRiC` (proteostasis chaperonin) context dependence across ALS (`van Rheenen`), AD (`Bellenguez`), PD (`Nalls`), and SCZ (`PGC3`) using `gnomAD v4.1` LOEUF constraint, `AlphaMissense` missense burden, and `GTEx` brain eQTLs. Falsified if `SARM1` and `CCT/TRiC` show no divergent constraint or disease-class enrichment (`p > 0.05`).

* **Pipeline:** `enter_magma.acat_array` + `enter_coloc` + `enter_core`.

* **Public Datasets & Links:** `DS-23` (https://gnomad.broadinstitute.org/downloads), `DS-24` (https://zenodo.org/records/8208688), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

## 5. Track 3: Nuclear Pore (`NUP153`/`NUP93`), Cryptic Exons & Cross-Organ Splicing (`ECNEXT021`–`ECNEXT030`)

Anchored in `BRIDGE-001` (splicing), `BRIDGE-012`/`013`/`014` (`NUP153`), `BRIDGE-019` (`C9orf72`), `TENS-0023` (`NUP93`), `TENS-0030` (`SRL`), `TENS-0031` (`STMN2`), and `TENS-0032` (`UNC13A`).

### `ECNEXT021` (`jMolPSY121`) — `BRIDGE-012/013/014` Triangulation: `NUP153` & `NUP93` Nuclear-Pore Basket Integrity in Brain Ageing & Psychosis

* **EC-2026 Anchor:** `BRIDGE-012`, `BRIDGE-013`, `BRIDGE-014` (`NUP153`), `TENS-0023` (`NUP93`).

* **Target Genes / Pathways:** `NUP153`, `NUP93`, `NUP107`, `TPR`, `RANBP2`, `XPO1`, `KPNA2`.

* **Objective & Falsification Boundary:** Triangulate genetic-causal (`GTEx`/`PsychENCODE` eQTL + PGC3/AD/ALS GWAS) and observational (`GSE11882` ageing + `SEA-AD`) evidence for the `NUP153`/`NUP93` nucleoporin scaffold to upgrade Atlas v9 `NUP153` from `UNKNOWN` to a calibrated evidence tier. Falsified if neither cis-eQTL colocalization (`PP.H4 >= 0.60`) nor cortical ageing decline (`FDR < 0.05`) holds.

* **Pipeline:** `enter_coloc` + `enter_twas` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-11` (http://resource.psychencode.org/), `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/).

### `ECNEXT022` (`jMolPSY122`) — `TENS-0031/0032` Cryptic-Exon Splicing Atlas: `STMN2` & `UNC13A` Beyond ALS into Psychiatric/AD Cohorts

* **EC-2026 Anchor:** `TENS-0031` (`STMN2`), `TENS-0032` (`UNC13A`), `110H` ALS suite.

* **Target Genes / Pathways:** `STMN2`, `UNC13A`, `TARDBP` (TDP-43), `KALRN`, `INSR`, `ELAVL3`.

* **Objective & Falsification Boundary:** Quantify `SpliceAI` cryptic-acceptor/donor scores and `GTEx`/`eQTL Catalogue R8` brain sQTLs at `UNC13A` (`rs12608932` / `rs12973192`) and `STMN2` across ALS, FTD, AD (`Bellenguez`), and SCZ (`PGC3`) to map the exact disease boundary of TDP-43 cryptic-exon pathology. Falsified if `UNC13A` sQTL colocalizes with SCZ (`PP.H4 >= 0.50`).

* **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-25` (https://github.com/Illumina/SpliceAI), `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT023` (`jMolPSY123`) — `TENS-0030` (`SRL`) Sarcalumenin Cardiac-Isoform vs. Brain Null Cross-Organ Firewall

* **EC-2026 Anchor:** `EC-001` (`#281 SRL`), `BRIDGE-001`, `TENS-0030`.

* **Target Genes / Pathways:** `SRL`, `CASQ2`, `RYR2`, `CACNA1C`, `ATP2A2`.

* **Objective & Falsification Boundary:** Verify via `GTEx v8/v10` 54-tissue sQTLs and `FinnGen R11` HCM/QRS/HF vs. `PGC3` SCZ/BIP that `SRL` isoform switching is strictly cardiac/skeletal-muscle-causal (`PP.H4 >= 0.80` in left ventricle) while `CACNA1C` mediates the shared heart–brain Ca²⁺ axis. Falsified if `SRL` shows brain sQTL `PP.H4 >= 0.50` for any psychiatric trait.

* **Pipeline:** `enter_coloc` + `enter_twas` + `enter_ldsc`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-03` (https://www.finngen.fi/en/access_results), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT024` (`jMolPSY124`) — `17q21.31` Inversion-Aware Fine-Mapping of `MAPT`, `KANSL1` & `CRHR1` Across Psychiatry, PD & AD

* **EC-2026 Anchor:** `BRIDGE-001`, `jMolPSY001` (Tier `A+`).

* **Target Genes / Pathways:** `MAPT`, `KANSL1`, `CRHR1`, `NSF`, `WNT3`, `PLEKHM1`.

* **Objective & Falsification Boundary:** Partition `17q21.31` H1/H2 inversion-linked splicing (`MAPT` exon 2/3/10) vs. chromatin-remodeling (`KANSL1`) and stress-axis (`CRHR1`) eQTLs across PD, AD, neuroticism, MDD, and SCZ using `enter_fmap` credible-set conditioning. Falsified if a single credible set explains both neurodegenerative (`MAPT`) and psychiatric (`CRHR1`) signals.

* **Pipeline:** `enter_fmap` (SuSiE `L=10`) + `enter_coloc` + `enter_twas`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-11` (http://resource.psychencode.org/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-39` (https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/).

### `ECNEXT025` (`jMolPSY125`) — `BIN1` Microglia-vs-Oligodendrocyte Isoform Colocalization Across AD, MDD & White-Matter Tracts

* **EC-2026 Anchor:** `BRIDGE-001`, `jMolPSY001`.

* **Target Genes / Pathways:** `BIN1` (neuronal clathrin-binding vs. microglial/oligodendrocyte isoforms), `PICALM`, `CD2AP`, `CLU`.

* **Objective & Falsification Boundary:** Map cell-type-specific `BIN1` eQTLs (`Bryois 2022`) and `GTEx` cortical sQTLs against AD GWAS and UKBB open brain-MRI white-matter microstructure GWAS (`BIG40` open summary stats) to distinguish endocytic vs. myelination isoforms. Falsified if microglial and oligodendrocyte `BIN1` eQTLs share the identical lead variant (`r^2 > 0.8`).

* **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-10` (https://zenodo.org/records/5543735), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT026` (`jMolPSY126`) — `OAS1` Neandertal Splice Isoform (`rs10774671` p46/p42) Across AD, Severe Viral Illness & Psychosis

* **EC-2026 Anchor:** `EC-003` (`OAS-RNase L-RTCB`), `BRIDGE-001`, `BRIDGE-003`.

* **Target Genes / Pathways:** `OAS1`, `OAS2`, `OAS3`, `RNASEL`, `RTCB`, `IFNAR2`.

* **Objective & Falsification Boundary:** Quantify `rs10774671` splice-acceptor (`p46` prenylated vs. `p42`) colocalization across COVID-19 HGI open GWAS, FinnGen viral encephalitis, AD (`Bellenguez`), and PGC3 SCZ/MDD using `eQTL Catalogue R8` macrophage/microglia sQTLs. Falsified if `OAS1` p46 sQTL shows `PP.H4 < 0.70` in AD or `PP.H4 >= 0.50` in SCZ.

* **Pipeline:** `enter_coloc` + `enter_mr` + `enter_fmap`.

* **Public Datasets & Links:** `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT027` (`jMolPSY127`) — `RBFOX1`/`RBFOX3`/`PTBP1` Neuronal Splicing-Factor Regulon Enrichment in Psychiatric GWAS

* **EC-2026 Anchor:** `BRIDGE-001`, `PsychENCODE` splicing network.

* **Target Genes / Pathways:** `RBFOX1`, `RBFOX2`, `RBFOX3`, `PTBP1`, `PTBP2`, `SRRM4`, `NOVA1`, `NOVA2`.

* **Objective & Falsification Boundary:** Partition PGC3 SCZ, BIP, MDD, ASD, and ADHD heritability (`enter_ldsc`) onto `ENCODE` eCLIP binding sites of `RBFOX1/2` and `PTBP1/2` vs. non-neuronal RBP negative controls (`U2AF2`, `HNRNPC`). Falsified if neuronal RBP eCLIP enrichment is not significantly greater than housekeeping RBP controls (`p > 0.05`).

* **Pipeline:** `enter_ldsc` (S-LDSC partitioned heritability) + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-38` (https://www.encodeproject.org/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-39` (https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/).

### `ECNEXT028` (`jMolPSY128`) — `3p21.31` Dense Multi-Gene Isoform & Splicing Colocalization (`NEK4`, `GNL3`, `PBRM1`, `ITIH1/3/4`, `GLT8D1`)

* **EC-2026 Anchor:** `REV002C` `3p21.31` dense colocalization, `BRIDGE-009`.

* **Target Genes / Pathways:** `NEK4`, `GNL3`, `PBRM1`, `GLT8D1`, `ITIH1`, `ITIH3`, `ITIH4`, `SFMBT1`, `STAB1`.

* **Objective & Falsification Boundary:** Dissect the notorious `3p21.31` pleiotropic LD block across SCZ, BIP, MDD, and cognitive performance using `GTEx` sQTLs + `PsychENCODE` txQTLs + multi-ancestry (`BBJ` + `PGC3`) LD thinning. Falsified if credible-set size cannot be reduced below `>50` variants even after EUR+EAS joint SuSiE fine-mapping.

* **Pipeline:** `enter_fmap` + `enter_coloc` + `enter_twas`.

* **Public Datasets & Links:** `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-04` (https://pheweb.jp/downloads), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-11` (http://resource.psychencode.org/).

### `ECNEXT029` (`jMolPSY129`) — `NRXN1` & `NLGN1/2/3` Synaptic Alternative-Splicing Constraint & AlphaMissense Audit

* **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-004`, `SFARI` / `SynGO`.

* **Target Genes / Pathways:** `NRXN1`, `NRXN2`, `NRXN3`, `NLGN1`, `NLGN2`, `NLGN3`, `NLGN4X`, `CASK`.

* **Objective & Falsification Boundary:** Map `gnomAD v4.1` regional missense constraint, `AlphaMissense` pathogenicity, and `SpliceAI` exon-skipping vulnerability across `NRXN1` SS1–SS6 splice sites to pinpoint autism/schizophrenia hotspot exons. Falsified if `AlphaMissense` scores at SS1–SS6 do not exceed constitutive `NRXN1` exons (`Mann-Whitney p > 0.05`).

* **Pipeline:** `enter_core` + `enter_magma.acat_array` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-23` (https://gnomad.broadinstitute.org/downloads), `DS-24` (https://zenodo.org/records/8208688), `DS-25` (https://github.com/Illumina/SpliceAI), `DS-17` (https://www.syngoportal.org/), `DS-18` (https://gene.sfari.org/database/human-gene/).

### `ECNEXT030` (`jMolPSY130`) — `NMD` (Nonsense-Mediated Decay) Poison-Exon Catalogue Across Psychiatric & Neurodegenerative Risk Genes

* **EC-2026 Anchor:** `BRIDGE-001`, `110H`, `jMolPSY001`–`010`.

* **Target Genes / Pathways:** `UPF1`, `UPF2`, `UPF3B`, `SMG1`, `SCN1A`, `SYNGAP1`, `SHANK3`, `GRIN2A` (poison-exon targets).

* **Objective & Falsification Boundary:** Intersect `GENCODE v46` NMD-annotated transcripts with `GTEx v8/v10` brain sQTLs and `PsychENCODE` developmental splicing to identify druggable poison exons (ASO-targetable) in haploinsufficient neurodevelopmental/psychiatric genes (`LOEUF < 0.35`). Falsified if `<5` high-constraint (`LOEUF < 0.35`) genes harbor reproducible brain NMD-sQTLs.

* **Pipeline:** `enter_coloc` + `enter_twas` + `enter_mol` `verify_algorithm_contracts`.

* **Public Datasets & Links:** `DS-22` (https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/), `DS-23` (https://gnomad.broadinstitute.org/downloads), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-11` (http://resource.psychencode.org/).

## 6. Track 4: Single-Cell, Spatial Transcriptomics & Deconvolution Firewalls (`ECNEXT031`–`ECNEXT040`)

Anchored in `BRIDGE-008`, `102BvD` (SEA-AD 10-region snRNA-seq/MERFISH), `105A` (spatial program), and `REV002C` (2D spatial transcriptomics).

### `ECNEXT031` (`jMolPSY131`) — SEA-AD 10-Region Cortical Layer Spatial Autocorrelation Audit of Psychiatric Risk Genes

* **EC-2026 Anchor:** `102BvD`, `105A`, `BRIDGE-008`.

* **Target Genes / Pathways:** PGC3 SCZ/BIP/MDD Tier-1 fine-mapped genes across cortical layers L1–L6 (`SATB2`, `RORB`, `FEZF2`, `PVALB`, `SST`, `VIP`).

* **Objective & Falsification Boundary:** Apply `enter_spatial` Moran's I / donor-stratified spatial autocorrelation across SEA-AD MERFISH open AWS S3 slices to test whether psychiatric risk genes cluster preferentially in L2/3 IT intratelencephalic neurons vs. L5/6 projection neurons. Falsified if L2/3 IT spatial enrichment does not exceed random expression-matched gene sets (`permutation p > 0.05`).

* **Pipeline:** `enter_spatial` + `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT032` (`jMolPSY132`) — Allen Brain Cell (ABC) Atlas Whole-Brain MERFISH Mapping of Monoaminergic & Habenular Circuits

* **EC-2026 Anchor:** `BRIDGE-004`, `110A` (`GPR139`), `rDrugN`.

* **Target Genes / Pathways:** `GPR139`, `HTR2A`, `HTR2C`, `DRD2`, `SLC6A4`, `SLC6A3`, `TPH2`, `TH`, `CHRNA3/5`.

* **Objective & Falsification Boundary:** Quantify spatial co-localization of psychiatric drug targets across dorsal raphe, VTA, habenula, and prefrontal cortex in the open Allen Brain Cell (ABC) Atlas to identify anatomical off-target overlap driving drug side effects. Falsified if target-pair spatial correlation fails to predict FAERS adverse-event clustering (`Spearman p > 0.05`).

* **Pipeline:** `enter_spatial` + `enter_cell` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-14` (https://portal.brain-map.org/atlases-and-data/bkp/abc-atlas), `DS-32` (https://api.fda.gov/drug/event.json).

### `ECNEXT033` (`jMolPSY133`) — Bulk-vs-Single-Nucleus Confounding Audit of Post-Mortem SCZ & BIP Cortex (`GSE53987`, `GSE21138`, `GSE80655`)

* **EC-2026 Anchor:** `BRIDGE-008`, `jMolPSY061`–`070`.

* **Target Genes / Pathways:** Pan-cortical DEG signatures across PFC, hippocampus, and striatum (`PVALB`, `GAD1`, `SLC17A7`, `AQP4`, `C1QA`).

* **Objective & Falsification Boundary:** Re-analyze three classic open GEO bulk psychiatric brain datasets (`GSE53987`, `GSE21138`, `GSE80655`) before and after SEA-AD-derived cell-type proportion regression to publish a calibrated false-discovery rate curve for bulk psychiatric DEGs. Falsified if `<30%` of bulk DEGs are attributable to cell-type composition shifts.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_cell.paired_donor_contrast` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-40` `GSE53987` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/), `DS-40` `GSE21138` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE21nnn/GSE21138/matrix/), `DS-40` `GSE80655` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE80nnn/GSE80655/matrix/), `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease).

### `ECNEXT034` (`jMolPSY134`) — `Bryois 2022` 8-CNS-Cell-Type eQTL × PGC3/AD/PD Colocalization Atlas

* **EC-2026 Anchor:** `BRIDGE-008`, `BRIDGE-009`.

* **Target Genes / Pathways:** Genome-wide cis-eQTLs across astrocytes, microglia, OPCs, oligodendrocytes, excitatory/inhibitory neurons, endothelial cells, and pericytes.

* **Objective & Falsification Boundary:** Systematically run `enter_coloc` across all 8 CNS cell types against SCZ, BIP, MDD, AD, and PD GWAS to separate neuronal-causal loci from microglial/oligodendrocyte/vascular-causal loci. Falsified if bulk GTEx cortex captures `>85%` of cell-type-specific `PP.H4 >= 0.80` colocalizations.

* **Pipeline:** `enter_coloc` + `enter_twas` + `enter_fmap`.

* **Public Datasets & Links:** `DS-10` (https://zenodo.org/records/5543735), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT035` (`jMolPSY135`) — `OneK1K` 14-Immune-Cell sc-eQTL Audit of Neuroimmune Cross-Talk (SCZ, MDD, MS, RA, SLE)

* **EC-2026 Anchor:** `BRIDGE-003`, `BRIDGE-008`, `REV002C`.

* **Target Genes / Pathways:** Autoimmune vs. psychiatric immune loci (`IL2RA`, `IL7R`, `CD40`, `TYK2`, `STAT4`, `CTLA4`, `IRF5`, `TNFSF13B`).

* **Objective & Falsification Boundary:** Contrast `OneK1K` CD4+/CD8+ T, B, NK, and monocyte sc-eQTL colocalization between autoimmune diseases (MS/RA/SLE in FinnGen) and psychiatric disorders (PGC3 SCZ/MDD/BIP) to establish a quantitative peripheral-immune causality firewall. Falsified if psychiatric disorders share `>20%` of autoimmune T/B-cell `PP.H4 >= 0.80` loci outside the MHC.

* **Pipeline:** `enter_coloc` + `enter_ldsc` + `enter_mr`.

* **Public Datasets & Links:** `DS-09` (https://onek1k.org/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT036` (`jMolPSY136`) — BrainSpan Fetal-to-Adult Spatiotemporal Trajectory Mapping of `SFARI` & `PGC3` Risk Genes

* **EC-2026 Anchor:** `BRIDGE-001`, `BRIDGE-004`, `SFARI`.

* **Target Genes / Pathways:** `SFARI` Tier-1 ASD genes vs. `PGC3` SCZ, BIP, MDD, and AD genes across 16 BrainSpan regions (8 pcw–40 yrs).

* **Objective & Falsification Boundary:** Quantify prenatal-to-postnatal expression inflection points (`donor-clustered` spline regression) to separate mid-fetal neurodevelopmental vulnerability (ASD/SCZ) from late-adolescent synaptic pruning (SCZ/BIP) and late-life glial/vascular decline (AD). Falsified if ASD and AD risk genes show indistinguishable prenatal/postnatal trajectory slopes (`FDR >= 0.05`).

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-12` (https://www.brainspan.org/static/download.html), `DS-18` (https://gene.sfari.org/database/human-gene/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT037` (`jMolPSY137`) — Oligodendrocyte & Myelin Plasticity (`MBP`/`PLP1`/`OLIG2`/`MAG`) Spatial Vulnerability in Mood & Psychosis

* **EC-2026 Anchor:** `BRIDGE-008`, `102BvD`, `GSE174367`.

* **Target Genes / Pathways:** `MBP`, `PLP1`, `MOG`, `MAG`, `CNP`, `OLIG1`, `OLIG2`, `SOX10`, `QKI`, `ERBB4`.

* **Objective & Falsification Boundary:** Test whether oligodendrocyte lineage genes show conserved white-matter spatial downregulation in AD (`GSE174367` / `SEA-AD`) vs. genetic causality (`Bryois` oligodendrocyte eQTLs) in SCZ/BIP/MDD. Falsified if oligodendrocyte eQTLs show zero `PP.H4 >= 0.70` colocalizations across SCZ/BIP/MDD.

* **Pipeline:** `enter_coloc` + `enter_spatial` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-10` (https://zenodo.org/records/5543735), `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-40` `GSE174367` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174367/matrix/).

### `ECNEXT038` (`jMolPSY138`) — Blood–Brain Barrier Endothelial & Pericyte (`CLDN5`/`ABCB1`/`PDGFRB`/`MFSD2A`) Genetic Resilience Atlas

* **EC-2026 Anchor:** `BRIDGE-008`, `GSE43292` vascular-brain bridge.

* **Target Genes / Pathways:** `CLDN5`, `OCLN`, `TJP1`, `ABCB1`, `ABCG2`, `MFSD2A`, `PDGFRB`, `SLC2A1`, `LRP1`.

* **Objective & Falsification Boundary:** Integrate `Bryois` endothelial/pericyte eQTLs, `GSE43292` paired carotid atheroma, and `FinnGen` stroke/small-vessel disease vs. `PGC3` MDD/AD GWAS to test whether vascular BBB integrity causally mediates late-life depression and dementia. Falsified if vascular eQTLs show null MR effect (`IVW p > 0.05`) on both AD and late-life MDD.

* **Pipeline:** `enter_mr` + `enter_coloc` + `enter_cell.paired_donor_contrast`.

* **Public Datasets & Links:** `DS-10` (https://zenodo.org/records/5543735), `DS-40` `GSE43292` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/), `DS-03` (https://www.finngen.fi/en/access_results).

### `ECNEXT039` (`jMolPSY139`) — Pseudobulk vs. Single-Cell Differential Expression Inflation Benchmark (`enter_cell` Calibration)

* **EC-2026 Anchor:** `BRIDGE-008`, `ENTER-SIS 4.4` statistical firewall.

* **Target Genes / Pathways:** Genome-wide null permutation benchmark across SEA-AD cortical snRNA-seq (`>100` donors).

* **Objective & Falsification Boundary:** Benchmark cell-level Wilcoxon/MAST tests (ignoring donor correlation) against `enter_cell.donor_clustered_ols` and donor-level pseudobulk under label permutations on real SEA-AD counts to quantify Type-I error inflation by cell-type abundance. Falsified if cell-level tests maintain calibrated `FPR <= 0.05` under donor permutation.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_core` strict invariant suite.

* **Public Datasets & Links:** `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-14` (https://portal.brain-map.org/atlases-and-data/bkp/abc-atlas).

### `ECNEXT040` (`jMolPSY140`) — Human Protein Atlas (`HPA`) Subcellular-Compartment Enrichment of Psychiatric & Neurodegenerative Risk Genes

* **EC-2026 Anchor:** `BRIDGE-002`, `BRIDGE-004`, `BRIDGE-006`, `110C`/`111A`.

* **Target Genes / Pathways:** Subcellular-localized proteomes (`mitochondria`, `ER`, `Golgi`, `nuclear membrane`, `vesicles`, `plasma membrane`, `cytosol`).

* **Objective & Falsification Boundary:** Cross-map `HPA v23/24` validated subcellular location tables with `PGC3` (SCZ/BIP/MDD/ASD) and AD/PD/ALS MAGMA gene-level Z-scores to test whether each disorder maps to a distinct organelle footprint. Falsified if organelle enrichment profiles do not separate neurodevelopmental/synaptic from neurodegenerative/lysosomal disorders (`chi-square p > 0.05`).

* **Pipeline:** `enter_magma.acat_array` + `enter_core`.

* **Public Datasets & Links:** `DS-16` (https://www.proteinatlas.org/about/download), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

## 7. Track 5: Mitochondrial Translation, Bioenergetics, NAD+/Polyamine & Longevity (`ECNEXT041`–`ECNEXT050`)

Anchored in `BRIDGE-002`, `082A`, `083D`, `086` (pan-psychiatric ageing TWAS), `MitoCarta 3.0`, and `GSE11882`.

### `ECNEXT041` (`jMolPSY141`) — Broad MitoCarta 3.0 149-MitoPathway Pan-Psychiatric & Neurodegenerative Partitioned Heritability Atlas

* **EC-2026 Anchor:** `BRIDGE-002`, `086` pan-psychiatric ageing suite.

* **Target Genes / Pathways:** All `1,136` human mitochondrial genes partitioned into all `149` `MitoCarta 3.0` MitoPathways (OXPHOS I–V, mt-translation, mitophagy, Fe-S cluster, cardiolipin, one-carbon).

* **Objective & Falsification Boundary:** Run `enter_ldsc` and `enter_magma.acat_array` across all 149 MitoPathways for SCZ, BIP, MDD, ASD, AD, PD, ALS, and healthspan/longevity GWAS to pinpoint which exact mitochondrial sub-pathways carry genuine polygenic heritability vs. secondary neurodegeneration. Falsified if zero MitoPathways survive BH-FDR `< 0.05` after conditioning on total neuronal expression.

* **Pipeline:** `enter_ldsc` + `enter_magma.acat_array` + `enter_twas`.

* **Public Datasets & Links:** `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT042` (`jMolPSY142`) — Mitochondrial Ribosome (`MRPL`/`MRPS`) & Translation Elongation (`TUFM`/`GFM1`) Resilience in `GSE11882` Cortical Ageing

* **EC-2026 Anchor:** `BRIDGE-002`, `082A`/`086`.

* **Target Genes / Pathways:** `MRPL1`–`MRPL58`, `MRPS2`–`MRPS36`, `TUFM`, `GFM1`, `TSFM`, `MTIF2`, `POLG`, `TWNK`.

* **Objective & Falsification Boundary:** Model non-linear age trajectories (ages 20–99 across 4 cortical regions in `GSE11882`, `N=173`) of mitochondrial translation vs. nuclear-encoded OXPHOS complexes I–V, adjusting for neuronal/glial markers (`ENO2`, `GFAP`, `AIF1`). Falsified if mt-ribosomal decline disappears (`p > 0.05`) after neuronal-proportion adjustment.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/), `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls).

### `ECNEXT043` (`jMolPSY143`) — Comparative Vertebrate Longevity (`AnAge`) × Human Brain Bioenergetic Constraint (`gnomAD v4.1`)

* **EC-2026 Anchor:** `110C` (`AnAge`), `BRIDGE-002`, `083D`.

* **Target Genes / Pathways:** `HAGR GenAge` (`307` human ageing genes) + `MitoCarta 3.0` + `AnAge` maximum-lifespan orthologs.

* **Objective & Falsification Boundary:** Cross-link `AnAge`/`GenAge` longevity genes with `gnomAD v4.1` LOEUF constraint and `GTEx` brain-vs-heart expression stoichiometry to identify conserved bioenergetic resilience hubs under purifying selection. Falsified if `GenAge`+`MitoCarta` overlap shows no elevated LOEUF constraint vs. background (`p > 0.05`).

* **Pipeline:** `enter_core` + `enter_magma.acat_array` + `enter_twas`.

* **Public Datasets & Links:** `DS-37` (https://genomics.senescence.info/download.html), `DS-23` (https://gnomad.broadinstitute.org/downloads), `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT044` (`jMolPSY144`) — NAD⁺ Salvage (`NAMPT`/`NMNAT1–3`/`NMRK1–2`) vs. NAD⁺ Consumption (`CD38`/`PARP1`/`SARM1`) Stoichiometry in Brain Ageing & AD

* **EC-2026 Anchor:** `102DvA–vF` (NMN/NAC vs. CDP-choline), `TENS-0020` (`NAMPT`), `TENS-0027` (`SARM1`).

* **Target Genes / Pathways:** `NAMPT`, `NMNAT1`, `NMNAT2`, `NMNAT3`, `NMRK1`, `NMRK2`, `NAPRT`, `CD38`, `PARP1`, `PARP2`, `SARM1`, `SIRT1`–`SIRT7`.

* **Objective & Falsification Boundary:** Test whether the `CD38`+`PARP1` / `NMNAT2` ratio (NAD⁺ consumption-to-salvage ratio) rises monotonically with age in `GSE11882` and AD Braak stage in `GSE122063`/`GSE15222`, and whether cis-eQTLs in NAD⁺ salvage genes causally lower AD/PD risk via `enter_mr`. Falsified if the ratio fails to correlate with Braak stage (`FDR >= 0.05`) and all NAD⁺ MR estimates are null.

* **Pipeline:** `enter_mr` + `enter_coloc` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/), `DS-40` `GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122063/matrix/), `DS-40` `GSE15222` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15222/matrix/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT045` (`jMolPSY145`) — `SIRT3`/`SIRT4`/`SIRT5` Mitochondrial Sirtuin Acylation-Axis Genetic & Transcriptomic Audit

* **EC-2026 Anchor:** `TENS-0028` (`SIRT5`), `HYP-EC-0042`, `HYP-EC-0045`.

* **Target Genes / Pathways:** `SIRT3`, `SIRT4`, `SIRT5`, `SOD2`, `IDH2`, `GLUD1`, `CPS1`, `HMGCS2`, `PDHA1`.

* **Objective & Falsification Boundary:** Separate the three mitochondrial sirtuins (`SIRT3` deacetylase, `SIRT4` lipoamidase, `SIRT5` desuccinylase/demalonylase) across `GTEx` 54 tissues, `Open Targets`, and `GSE11882` ageing to establish which sirtuin (and substrate module) has genuine brain vs. hepatic/cardiac genetic support. Falsified if all three sirtuins show identical tissue eQTL/ageing profiles (`p > 0.05`).

* **Pipeline:** `enter_twas` + `enter_coloc` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-19` (https://api.platform.opentargets.org/api/v4/graphql), `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/).

### `ECNEXT046` (`jMolPSY146`) — One-Carbon Metabolism (`MTHFR`/`MTR`/`SHMT2`/`MTHFD2`) & Methyl-Donor Psychiatric MR Audit

* **EC-2026 Anchor:** `BRIDGE-002`, `rSup` (48-study supplement suite).

* **Target Genes / Pathways:** `MTHFR`, `MTR`, `MTRR`, `SHMT1`, `SHMT2`, `MTHFD1`, `MTHFD2`, `CBS`, `BHMT`, `MAT1A`, `MAT2A`.

* **Objective & Falsification Boundary:** Partition cytosolic vs. mitochondrial one-carbon (`SHMT2`/`MTHFD2`) cis-eQTLs and plasma homocysteine/folate mQTLs in `enter_mr` against PGC3 SCZ, MDD, BIP, and AD to test whether `MTHFR C677T` acts strictly via homocysteine or via mitochondrial formate flux. Falsified if multivariable MR shows neither homocysteine nor mitochondrial one-carbon eQTLs survive Steiger + Egger filtering.

* **Pipeline:** `enter_mr` (MVMR) + `enter_coloc` + `enter_fmap`.

* **Public Datasets & Links:** `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-06` (https://gwas.mrcieu.ac.uk/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls).

### `ECNEXT047` (`jMolPSY147`) — Mitophagy (`PINK1`/`PRKN`/`BNIP3`/`FUNDC1`/`OPTN`) Pan-Organ Colocalization Across PD, AD, HF & MDD

* **EC-2026 Anchor:** `BRIDGE-002`, `110H`, `083D`.

* **Target Genes / Pathways:** `PINK1`, `PRKN`, `BNIP3`, `BNIP3L` (`NIX`), `FUNDC1`, `OPTN`, `CALCOCO2`, `TBK1`, `ULK1`.

* **Objective & Falsification Boundary:** Test whether ubiquitin-dependent (`PINK1`/`PRKN`) vs. receptor-mediated (`BNIP3`/`FUNDC1`) mitophagy genes segregate cleanly between neurodegenerative (PD/ALS/AD) and cardiometabolic/psychiatric (HF/MDD/SCZ) genetic risk. Falsified if `PINK1`/`PRKN` and `BNIP3`/`FUNDC1` show no divergent disease-class MAGMA enrichment.

* **Pipeline:** `enter_magma.acat_array` + `enter_coloc` + `enter_ldsc`.

* **Public Datasets & Links:** `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls).

### `ECNEXT048` (`jMolPSY148`) — Integrated Stress Response (`ATF4`/`FGF21`/`GDF15`/`EIF2AK1–4`) Mitochondrial-to-Nuclear Retrograde Signaling Audit

* **EC-2026 Anchor:** `BRIDGE-002`, `BRIDGE-006`, `083D`.

* **Target Genes / Pathways:** `ATF4`, `DDIT3`, `FGF21`, `GDF15`, `EIF2AK1` (`HRI`), `EIF2AK2` (`PKR`), `EIF2AK3` (`PERK`), `EIF2AK4` (`GCN2`), `DELE1`, `OMA1`.

* **Objective & Falsification Boundary:** Audit the `OMA1`–`DELE1`–`HRI`–`ATF4`–`GDF15`/`FGF21` mitochondrial ISR cascade via cis-pQTL MR (open plasma `GDF15`/`FGF21` pQTLs) against ageing, frailty, MDD, and cardiometabolic disease, testing whether `GDF15` is a causal driver or strictly a downstream biomarker (reverse MR). Falsified if forward MR is null while reverse MR (disease → `GDF15`) is significant (`FDR < 0.05`).

* **Pipeline:** `enter_mr` (bidirectional + Steiger) + `enter_coloc` + `enter_twas`.

* **Public Datasets & Links:** `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-06` (https://gwas.mrcieu.ac.uk/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT049` (`jMolPSY149`) — `HYP-EC-0051` (`SENESCENCE` × `SLC7A11`) & `HYP-EC-0053` (`SENESCENCE` × `CD40`) Senolytic Target Firewall

* **EC-2026 Anchor:** `HYP-EC-0051`, `HYP-EC-0053`, `083D` three-arm longevity suite.

* **Target Genes / Pathways:** `CDKN2A`, `CDKN1A`, `BCL2`, `BCL2L1`, `SLC7A11`, `CD40`, `SERPINE1`, `MMP3` (SASP core).

* **Objective & Falsification Boundary:** Evaluate `HYP-EC-0051` and `HYP-EC-0053` across `GTEx` ageing tissues, `GSE11882`, and `SigCom LINCS` senolytic perturbations (dasatinib, quercetin, fisetin, navitoclax) to test whether `SLC7A11` ferroptosis defense and `CD40` SASP signaling are causally coupled to `CDKN2A`/`CDKN1A` cellular senescence in human brain vs. periphery. Falsified if `CDKN2A`–`SLC7A11`/`CD40` partial correlation is null in brain after glia adjustment.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `cgr_enter` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-29` (https://maayanlab.cloud/sigcom-lincs/), `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/).

### `ECNEXT050` (`jMolPSY150`) — Cardiolipin Remodeling (`TAFAZZIN`/`CRLS1`/`PLA2G6`) & Brain–Heart Bioenergetic Coupling

* **EC-2026 Anchor:** `BRIDGE-002`, `083F`, `MitoCarta 3.0`.

* **Target Genes / Pathways:** `TAFAZZIN` (`TAZ`, X-linked), `CRLS1`, `PGS1`, `PTPMT1`, `LCLAT1`, `PLA2G6`, `HADHA`.

* **Objective & Falsification Boundary:** Combine `GTEx` left-ventricle and cortex eQTLs, `gnomAD v4.1` X-linked constraint (`TAFAZZIN`), and `Metabolomics Workbench` lipidomics to test whether cardiolipin remodeling bridges cardiomyopathy (`FinnGen`) and neurodegeneration (`PLA2G6`/PD/AD). Falsified if cardiolipin-pathway genes show no shared heart–brain eQTL or lipidomic enrichment (`p > 0.05`).

* **Pipeline:** `enter_coloc` + `enter_magma.acat_array` + `enter_core`.

* **Public Datasets & Links:** `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-35` (https://www.metabolomicsworkbench.org/rest/), `DS-03` (https://www.finngen.fi/en/access_results).

## 8. Track 6: Sex-Biased Bioenergetics, XCI Escapees & Neurosteroid Architecture (`ECNEXT051`–`ECNEXT060`)

Anchored in `BRIDGE-005`, `BRIDGE-011` (`ESR2`), `TENS-0013` (`ESR1`), `TENS-0037` (`NEUROSTEROID_WITHDRAWAL`), `HYP-EC-0005`, and Suite `111A`.

### `ECNEXT051` (`jMolPSY151`) — `BRIDGE-011` (`ESR2`) vs. `TENS-0013` (`ESR1`) Estrogen-Receptor Brain–Periphery Regulatory Divergence

* **EC-2026 Anchor:** `BRIDGE-011` (`ESR2` across 4 suites), `TENS-0013` (`ESR1` `111CvD` vs. refuted).

* **Target Genes / Pathways:** `ESR1`, `ESR2`, `GPER1`, `NCOA1`, `NCOA2`, `CYP19A1` (aromatase), `SHBG`.

* **Objective & Falsification Boundary:** Contrast `ENCODE` `ESR1`/`ESR2` ChIP-seq binding motifs, `GTEx` sex-biased eQTLs (`sb-eQTLs`), and `PGC3` SCZ/MDD/BIP GWAS to test why `ESR2` converges robustly across suites (`BRIDGE-011`) while `ESR1` exhibits context dependence (`TENS-0013`). Falsified if `ESR1` and `ESR2` target regulons show identical brain sex-biased eQTL enrichment (`p > 0.05`).

* **Pipeline:** `enter_ldsc` + `enter_coloc` + `enter_twas`.

* **Public Datasets & Links:** `DS-38` (https://www.encodeproject.org/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT052` (`jMolPSY152`) — X-Chromosome Inactivation (XCI) Escapee Dosage Atlas Across Male vs. Female Human Brain Ageing (`GSE11882` & `SEA-AD`)

* **EC-2026 Anchor:** `HYP-EC-0005`, `CONN05B` (7/7 PFC snRNA XCI escapee elevation), `111A`.

* **Target Genes / Pathways:** Canonical XCI escapees (`KDM6A`, `KDM5C`, `DDX3X`, `USP9X`, `EIF1AX`, `ZFX`, `TXLNG`, `XIST`, `JPX`).

* **Objective & Falsification Boundary:** Quantify female-vs-male XCI escapee expression dosage and age × sex interaction slopes across `GSE11882` (`82` F / `91` M) and `SEA-AD` cortical cell types to test whether higher female `KDM6A`/`DDX3X` dosage buffers cortical OXPHOS decline. Falsified if female XCI escapee elevation shows zero positive partial correlation with neuronal OXPHOS (`FDR >= 0.05`).

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_cell.paired_donor_contrast`.

* **Public Datasets & Links:** `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/), `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls).

### `ECNEXT053` (`jMolPSY153`) — PGC3 & FinnGen X-Chromosome (`chrX`) Psychiatric & Neurodegenerative Meta-Colocalization

* **EC-2026 Anchor:** `111A` (PGC3 chrX), `BRIDGE-005`.

* **Target Genes / Pathways:** X-linked synaptic & bioenergetic genes (`MAOA`, `MAOB`, `GABRA3`, `GRIA3`, `NLGN3`, `NLGN4X`, `MECP2`, `NDUFA1`, `NDUFB11`, `PDHA1`).

* **Objective & Falsification Boundary:** Audit X-chromosome open GWAS summary statistics (PGC3 SCZ chrX, FinnGen R11 chrX, Pan-UKBB chrX) against GTEx chrX eQTLs and `gnomAD v4.1` X-linked LOEUF to identify under-studied X-linked causal loci excluded from standard autosomal pipelines. Falsified if zero chrX loci reach `PP.H4 >= 0.70` across psychiatric/neurodegenerative traits.

* **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-05` (https://pan.ukbb.broadinstitute.org/downloads), `DS-23` (https://gnomad.broadinstitute.org/downloads).

### `ECNEXT054` (`jMolPSY154`) — `TENS-0037` Neurosteroid Biosynthesis & `GABRA4`/`GABRD` Extrasynaptic Withdrawal Axis

* **EC-2026 Anchor:** `TENS-0037` (`NEUROSTEROID_WITHDRAWAL` `107BvM` vs. refuted), `jMolPSY041`–`050`.

* **Target Genes / Pathways:** `SRD5A1`, `SRD5A2`, `AKR1C1`, `AKR1C2`, `AKR1C3`, `AKR1C4`, `TSPO`, `GABRA4`, `GABRD`, `GABRB2`, `GABRG2`.

* **Objective & Falsification Boundary:** Test whether neurosteroid-synthesizing enzymes (`SRD5A1`/`AKR1C2`) and extrasynaptic `GABA_A` subunits (`GABRA4`/`GABRD`) show sex-biased brain eQTLs (`GTEx sb-eQTLs`) and colocalize with postpartum/perimenopausal depression proxies (`FinnGen` + `PGC3 MDD`) vs. null findings in non-stratified MDD. Falsified if sex-stratified/perinatal MDD enrichment does not exceed sex-combined MDD (`p > 0.05`).

* **Pipeline:** `enter_coloc` + `enter_twas` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-03` (https://www.finngen.fi/en/access_results), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT055` (`jMolPSY155`) — Sex-Stratified `GTEx v8/v10` Brain `sb-eQTL` & `sb-sQTL` Atlas Across 13 Brain Regions

* **EC-2026 Anchor:** `BRIDGE-005`, `111A`.

* **Target Genes / Pathways:** Genome-wide sex-biased eQTLs (`sb-eQTLs`) and sex-biased expression (`sb-DEGs`) across all 13 GTEx brain tissues.

* **Objective & Falsification Boundary:** Quantify how many psychiatric GWAS loci (`PGC3` SCZ/MDD/BIP/ASD/ADHD) harbor a sex-biased eQTL in cortex, hippocampus, amygdala, or hypothalamus, and test whether MDD/ASD exhibit higher sex-biased regulatory architecture than SCZ. Falsified if `sb-eQTL` overlap with MDD/ASD is no greater than LD-matched null SNPs (`permutation p > 0.05`).

* **Pipeline:** `enter_coloc` + `enter_ldsc` + `enter_core`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT056` (`jMolPSY156`) — Androgen Receptor (`AR`) & Testosterone Bioavailable-MR Firewall in ASD, ADHD & Depression

* **EC-2026 Anchor:** `BRIDGE-005`, `BRIDGE-009`.

* **Target Genes / Pathways:** `AR`, `SHBG`, `CYP17A1`, `HSD17B3`, `SRD5A2`, `LHB`, `FSHB`.

* **Objective & Falsification Boundary:** Perform sex-stratified 2-sample multivariable MR of bioavailable testosterone and `SHBG` (Ruth et al. open UKBB summary stats in GWAS Catalog) on PGC3 ASD, ADHD, MDD, and SCZ, separating direct androgen signaling from `SHBG`/BMI pleiotropy. Falsified if bioavailable testosterone MR loses significance (`p > 0.05`) after conditioning on `SHBG` and BMI.

* **Pipeline:** `enter_mr` (MVMR + Steiger + Fieller) + `enter_ldsc`.

* **Public Datasets & Links:** `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-06` (https://gwas.mrcieu.ac.uk/).

### `ECNEXT057` (`jMolPSY157`) — Y-Chromosome Mosaic Loss (`mLOY`) Proxy-GWAS Genetic Correlation with Psychiatric & Neurodegenerative Risk

* **EC-2026 Anchor:** `BRIDGE-005`, `086` ageing suite.

* **Target Genes / Pathways:** Genome-wide `mLOY` autosomal susceptibility loci (`TCL1A`, `TP53`, `ATM`, `CHEK2`, `MAD1L1`, `CENPU`).

* **Objective & Falsification Boundary:** Compute bivariate `enter_ldsc` genetic correlation and bidirectional `enter_mr` between published open `mLOY` GWAS summary stats (Thompson et al. / GWAS Catalog) and AD, PD, SCZ, MDD, and smoking (negative-control confounder via MVMR). Falsified if `mLOY` → AD/SCZ MR collapses (`p > 0.05`) after smoking MVMR adjustment.

* **Pipeline:** `enter_ldsc` + `enter_mr` (MVMR) + `enter_coloc`.

* **Public Datasets & Links:** `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-06` (https://gwas.mrcieu.ac.uk/).

### `ECNEXT058` (`jMolPSY158`) — Sex-Divergent Cortical Transcriptomics in Major Depression (`GSE102556` 6-Region Audit)

* **EC-2026 Anchor:** `BRIDGE-005`, `BRIDGE-008`, `REV002A`–`C`.

* **Target Genes / Pathways:** Sex-specific MDD transcriptional hubs (`DUSP6`, `EMX1`, `ESR1`, `NDUFS1`, `SLC17A7`, `GAD1`).

* **Objective & Falsification Boundary:** Re-audit Labonté et al. (`GSE102556`, 6 brain regions, male & female MDD) using `enter_cell.donor_clustered_ols` with explicit CNS cell-type proportion covariates to test how much of the reported male-vs-female transcriptional divergence in MDD survives cell-type deconvolution. Falsified if male–female DEG concordance rises above `r > 0.50` after deconvolution.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-40` `GSE102556` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102556/matrix/), `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease).

### `ECNEXT059` (`jMolPSY159`) — `XIST` & Female-Biased Autoimmune–Neuropsychiatric Boundary Audit (`SLE`/`MS` vs. `MDD`/`SCZ`)

* **EC-2026 Anchor:** `BRIDGE-003`, `BRIDGE-005`.

* **Target Genes / Pathways:** `XIST`, `TLR7`, `TLR8`, `CXORF21` (`TASL`), `BTK`, `CD40LG`, `IRAK1`.

* **Objective & Falsification Boundary:** Test whether X-linked innate-immune escapees (`TLR7`, `TASL`, `CD40LG`, `IRAK1`) drive female-biased autoimmune risk (`FinnGen` SLE/Sjögren's/MS) without conferring causal risk to female-biased MDD (`PGC3`/`FinnGen`), establishing a clean sex-immune boundary. Falsified if `TLR7`/`TASL` show `PP.H4 >= 0.70` with MDD.

* **Pipeline:** `enter_coloc` + `enter_mr` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-03` (https://www.finngen.fi/en/access_results), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-09` (https://onek1k.org/).

### `ECNEXT060` (`jMolPSY160`) — Placental & Fetal-Sex Transcriptomic Mediation of Early-Life Psychiatric Liability (`BrainSpan` × `GTEx` × `PGC3`)

* **EC-2026 Anchor:** `BRIDGE-005`, `111A`.

* **Target Genes / Pathways:** Sex-biased prenatal neurodevelopmental regulators (`OGT`, `KDM6A`, `UTY`, `NLGN4Y`, `SRY`, `NR3C1`, `HSD11B2`).

* **Objective & Falsification Boundary:** Intersect `BrainSpan` prenatal male-vs-female DEGs with `PGC3` SCZ and ASD MAGMA gene scores to test whether male-biased early-onset neurodevelopmental risk (ASD/early SCZ) maps specifically to prenatal `OGT`/`KDM6A` metabolic-epigenetic pathways. Falsified if prenatal sex-DEGs show no enrichment (`FDR >= 0.05`) for ASD or SCZ heritability.

* **Pipeline:** `enter_magma.acat_array` + `enter_ldsc` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-12` (https://www.brainspan.org/static/download.html), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-18` (https://gene.sfari.org/database/human-gene/).

## 9. Track 7: ER Calcium (`STIM1`/`ORAI1`/`ATP2A2`), Glutamate & Synaptic Resilience (`ECNEXT061`–`ECNEXT070`)

Anchored in `BRIDGE-004`, `BRIDGE-017`/`018` (`STIM1`), `TENS-0005` (`ATP2A2`), `TENS-0025` (`ORAI1`), `TENS-0036` (`GLUTAMATE_CYCLE`), and the Cheung Glutamatergic Regimen (`CGR`, `102A`–`105A`).

### `ECNEXT061` (`jMolPSY161`) — `BRIDGE-017/018` Atlas v9 Upgrade: `STIM1`/`STIM2`–`ORAI1–3` SOCE Complex Triangulation

* **EC-2026 Anchor:** `BRIDGE-017`, `BRIDGE-018` (`STIM1` Atlas v9 `UNKNOWN` tier), `TENS-0025` (`ORAI1`).

* **Target Genes / Pathways:** `STIM1`, `STIM2`, `ORAI1`, `ORAI2`, `ORAI3`, `SARAF`, `CRACR2A`, `TRPC1`.

* **Objective & Falsification Boundary:** Triangulate `GTEx`/`PsychENCODE` brain eQTLs/sQTLs, `Open Targets` genetic scores, `gnomAD v4.1` constraint, and `SEA-AD` excitatory/inhibitory neuron trajectories for `STIM1`/`STIM2`/`ORAI1–3` to assign a calibrated `ENTER-SIS 4.4` tier to Atlas v9 `STIM1`. Falsified if `STIM1` fails both brain eQTL colocalization (`PP.H4 < 0.50`) and neuronal expression preservation (`p > 0.05`).

* **Pipeline:** `enter_coloc` + `enter_twas` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-11` (http://resource.psychencode.org/), `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-19` (https://api.platform.opentargets.org/api/v4/graphql).

### `ECNEXT062` (`jMolPSY162`) — `SynGO` Pre- vs. Post-Synaptic Compartment Partitioned Heritability Across 8 Psychiatric & Neurological Disorders

* **EC-2026 Anchor:** `BRIDGE-004`, `CGR` Synapse Ledger.

* **Target Genes / Pathways:** All `1,235+` curated `SynGO` genes partitioned into presynaptic active zone, synaptic vesicle cycle, postsynaptic density (`PSD`), and trans-synaptic signaling.

* **Objective & Falsification Boundary:** Run `enter_ldsc` and `enter_magma.acat_array` across all `SynGO` sub-compartments for SCZ, BIP, MDD, ASD, ADHD, OCD, AD, and PD to construct a quantitative synaptic-compartment fingerprint distinguishing excitatory PSD (SCZ/ASD) from presynaptic vesicle trafficking (PD/BIP). Falsified if `SynGO` sub-compartments fail to separate psychiatric from neurodegenerative disorders (`p > 0.05`).

* **Pipeline:** `enter_ldsc` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-17` (https://www.syngoportal.org/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT063` (`jMolPSY163`) — `TENS-0036` Astrocytic Glutamate-Glutamine Cycle (`SLC1A2`/`SLC1A3`/`GLUL`/`GLS`) Multi-Cohort Resilience Audit

* **EC-2026 Anchor:** `TENS-0036` (`GLUTAMATE_CYCLE` `102EvA` vs. refuted), `BRIDGE-004`.

* **Target Genes / Pathways:** `SLC1A2` (`EAAT2`), `SLC1A3` (`EAAT1`), `GLUL` (glutamine synthetase), `GLS`, `GLS2`, `SLC38A1`, `SLC38A2`, `SLC17A7` (`VGLUT1`).

* **Objective & Falsification Boundary:** Resolve `TENS-0036` by separating astrocytic clearance (`SLC1A2`/`SLC1A3`/`GLUL`, `Bryois` astrocyte eQTLs) from neuronal vesicular loading (`SLC17A7`/`GLS`, neuronal eQTLs) across SCZ, MDD, ALS, and AD (`SEA-AD` + `GSE80655`). Falsified if astrocyte-specific `SLC1A2`/`GLUL` downregulation is absent in both AD and MDD (`FDR >= 0.05`).

* **Pipeline:** `enter_coloc` + `enter_cell.donor_clustered_ols` + `enter_twas`.

* **Public Datasets & Links:** `DS-10` (https://zenodo.org/records/5543735), `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-40` `GSE80655` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE80nnn/GSE80655/matrix/).

### `ECNEXT064` (`jMolPSY164`) — NMDA/AMPA/Kainate Receptor Stoichiometry (`GRIN2A`/`GRIN2B`/`GRIA1–4`) & `AlphaMissense` Pore-Domain Constraint

* **EC-2026 Anchor:** `BRIDGE-004`, `102A`–`102B` (`CGR`).

* **Target Genes / Pathways:** `GRIN1`, `GRIN2A`, `GRIN2B`, `GRIN2C`, `GRIN2D`, `GRIA1`, `GRIA2`, `GRIA3`, `GRIA4`, `GRIK1`–`GRIK5`, `DLG4` (`PSD95`).

* **Objective & Falsification Boundary:** Map `AlphaMissense` pathogenicity, `AlphaFold DB v4` pLDDT/domain topology, and `gnomAD v4.1` regional missense constraint across M1–M4 transmembrane pore domains vs. N-terminal/C-terminal domains of ionotropic glutamate receptors to rank druggable allosteric sites. Falsified if transmembrane pore domains show no elevated `AlphaMissense` burden over C-terminal tails (`p > 0.05`).

* **Pipeline:** `enter_core` + `enter_mol` `SIE 2.1` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-24` (https://zenodo.org/records/8208688), `DS-26` (https://alphafold.ebi.ac.uk/download), `DS-23` (https://gnomad.broadinstitute.org/downloads), `DS-17` (https://www.syngoportal.org/).

### `ECNEXT065` (`jMolPSY165`) — Voltage-Gated Calcium Channel (`CACNA1C`/`CACNA1I`/`CACNB2`) Pan-Psychiatric & Cardiac Pleiotropy Map

* **EC-2026 Anchor:** `BRIDGE-004`, `BRIDGE-009`, `EC-001`.

* **Target Genes / Pathways:** `CACNA1C`, `CACNA1D`, `CACNA1I`, `CACNA1A`, `CACNB2`, `CACNA2D1`, `CACNA2D2`.

* **Objective & Falsification Boundary:** Perform multi-trait colocalization (`enter_coloc`) and `enter_fmap` credible-set mapping of `CACNA1C` and `CACNB2` across `PGC3` SCZ/BIP/MDD and `FinnGen` arrhythmia/hypertension/QT-interval to determine whether L-type Ca²⁺ channel blockers (verapamil/nimodipine/isradipine) target the same causal variant in brain and heart. Falsified if brain and cardiac signals are completely independent (`PP.H3 >= 0.80`).

* **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_mr`.

* **Public Datasets & Links:** `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT066` (`jMolPSY166`) — `cgr_enter` Dual-Backfire Reversal & Pareto Frontier Audit of Glutamatergic Modulators in `SigCom LINCS`

* **EC-2026 Anchor:** `102BvE` (LINCS L1000), `108GvJ-entergeno` (`cgr_enter.score_dual_backfire_reversal`, `efficacy_gated_pareto_frontier`).

* **Target Genes / Pathways:** CGR & glutamatergic pharmacopoeia (`memantine`, `riluzole`, `lamotrigine`, `ketamine`, `N-acetylcysteine`, `citicoline`, `lithium`, `D-serine`, `sarcosine`).

* **Objective & Falsification Boundary:** Score all available CGR and glutamatergic compound perturbation signatures in `SigCom LINCS L1000` against 3-cohort psychiatric cortical disease signatures (`GSE53987`, `GSE80655`, `GSE102556`) using `cgr_enter.score_dual_backfire_reversal` to identify non-backfiring Pareto-optimal singlets and pairs. Falsified if zero compounds clear both efficacy and dual-backfire gates (`FDR < 0.05`).

* **Pipeline:** `cgr_enter` + `enter_cell.donor_clustered_ols` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-29` (https://maayanlab.cloud/sigcom-lincs/), `DS-40` `GSE53987`/`GSE80655`/`GSE102556` (https://ftp.ncbi.nlm.nih.gov/geo/series/).

### `ECNEXT067` (`jMolPSY167`) — ER–Mitochondria Contact Sites (`MAMs`: `ITPR1–3`/`VDAC1`/`HSPA9`/`MFN2`/`SIGMAR1`) in Synaptic Resilience

* **EC-2026 Anchor:** `BRIDGE-002`, `BRIDGE-004`, `BRIDGE-006`.

* **Target Genes / Pathways:** `ITPR1`, `ITPR2`, `ITPR3`, `VDAC1`, `HSPA9` (`GRP75`), `MFN2`, `VAPB`, `RMDN3` (`PTPIP51`), `SIGMAR1`.

* **Objective & Falsification Boundary:** Test whether MAM Ca²⁺-transfer tether genes (`VAPB`–`PTPIP51`, `ITPR1`–`GRP75`–`VDAC1`, `SIGMAR1`) bridge ER Ca²⁺ homeostasis (`BRIDGE-004`) and OXPHOS bioenergetics (`BRIDGE-002`) via `STRING v12.5`, `GTEx` brain co-expression, and `PGC3`/AD/ALS MAGMA enrichment. Falsified if MAM tether genes show no stronger brain co-expression or GWAS enrichment than random ER/mitochondrial pairs (`p > 0.05`).

* **Pipeline:** `enter_magma.acat_array` + `enter_twas` + `enter_coloc`.

* **Public Datasets & Links:** `DS-20` (https://string-db.org/cgi/download), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-15` (https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT068` (`jMolPSY168`) — `KCC2` (`SLC12A5`) / `NKCC1` (`SLC12A2`) Chloride-Gradient Developmental Switch Across `BrainSpan` & `PGC3`

* **EC-2026 Anchor:** `BRIDGE-004`, `107A`/`107B`.

* **Target Genes / Pathways:** `SLC12A5` (`KCC2`), `SLC12A2` (`NKCC1`), `WNK1`, `WNK3`, `OXSR1`, `STK39` (`SPAK`), `GABRA1`–`GABRA5`.

* **Objective & Falsification Boundary:** Track the developmental `SLC12A5`/`SLC12A2` ratio in `BrainSpan`, its perturbation in `GSE53987`/`GSE80655`/`SEA-AD`, and cis-eQTL colocalization with epilepsy (`ILAE` open GWAS), ASD, and SCZ to evaluate bumetanide/KCC2-activator genetic grounding. Falsified if `SLC12A5` shows null eQTL colocalization (`PP.H4 < 0.30`) across epilepsy, ASD, and SCZ.

* **Pipeline:** `enter_coloc` + `enter_cell.donor_clustered_ols` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-12` (https://www.brainspan.org/static/download.html), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT069` (`jMolPSY169`) — `mGluR` (`GRM1`–`GRM8`) Structural State-Space & Genetic Colocalization Across Psychosis, Mood & Pain

* **EC-2026 Anchor:** `BRIDGE-004`, `BRIDGE-010`, `EMOL01`–`EMOL11`.

* **Target Genes / Pathways:** `GRM1`, `GRM2`, `GRM3`, `GRM4`, `GRM5`, `GRM6`, `GRM7`, `GRM8`, `HOMER1`, `SHANK3`.

* **Objective & Falsification Boundary:** Integrate `GPCRdb` Class-C GPCR structures (`GRM2`, `GRM3`, `GRM5`), `ChEMBL v34/v35` PAM/NAM bioactivity, `ClinicalTrials.gov v2` mGluR trial attrition (`pomaglumetad`, `basimglurant`, `mavoglurant`), and `PGC3` SCZ/MDD/ASD GWAS (`GRM3` is a canonical SCZ locus) to quantify why genetic support at `GRM3` has not yet yielded Phase-3 success. Falsified if `GRM3` brain eQTL/sQTL fails `PP.H4 >= 0.70` with PGC3 SCZ.

* **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-27` (https://gpcrdb.org/services/), `DS-28` (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), `DS-33` (https://clinicaltrials.gov/api/v2/studies), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT070` (`jMolPSY170`) — `HYP-EC-0046` (`SLC7A11`–`CD40`) & `HYP-EC-0040` (`SLC7A11`–`ODC1`) Ferroptosis–Synaptic Boundary Audit

* **EC-2026 Anchor:** `HYP-EC-0040`, `HYP-EC-0046` (Adamic-Adar `6.54`), `TENS-0029` (`SLC7A11`).

* **Target Genes / Pathways:** `SLC7A11`, `GPX4`, `ACSL4`, `LPCAT3`, `FSP1` (`AIFM2`), `CD40`, `ODC1`, `NFE2L2` (`NRF2`).

* **Objective & Falsification Boundary:** Test whether `SLC7A11` ferroptosis defense couples to `CD40` (`HYP-EC-0046`) or `ODC1` (`HYP-EC-0040`) specifically inside `NFE2L2`-activated astrocytes (`SEA-AD`) or macrophages (`GSE43292`) rather than whole cortex. Falsified if `SLC7A11`–`CD40` and `SLC7A11`–`ODC1` partial correlations remain `< 0.15` (`FDR >= 0.05`) inside purified astrocytes and plaque macrophages.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_cell.paired_donor_contrast` + `enter_coloc`.

* **Public Datasets & Links:** `DS-13` (https://portal.brain-map.org/explore/seattle-alzheimers-disease), `DS-40` `GSE43292` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

## 10. Track 8: DNA Repair (`BRCA1`/`BARD1`), Cancer–Brain Inverse Comorbidity & Viral Axes (`ECNEXT071`–`ECNEXT080`)

Anchored in `BRIDGE-007`, `BRIDGE-015` (`BARD1`), `BRIDGE-016` (`BRCA1`), `BRIDGE-020` (`LIMD1`), `TENS-0006/0007/0035`, `HYP-EC-0049/0050/0052`, and the `101`-study `rOnc` oncology programme.

### `ECNEXT071` (`jMolPSY171`) — `BRIDGE-015/016` & `TENS-0006/0007`: `BRCA1`/`BARD1` Cancer–Neurodegeneration Inverse Comorbidity Audit

* **EC-2026 Anchor:** `BRIDGE-015` (`BARD1`), `BRIDGE-016` (`BRCA1`), `TENS-0006`, `TENS-0007`, `rOnc`.

* **Target Genes / Pathways:** `BRCA1`, `BARD1`, `BRCA2`, `PALB2`, `RAD51`, `ATM`, `CHEK2`, `TP53` (homologous recombination).

* **Objective & Falsification Boundary:** Test the inverse-comorbidity hypothesis between cancer (`FinnGen`/`TCGA` breast, ovarian, glioma) and neurodegeneration/psychiatry (`AD`, `PD`, `SCZ`) across `BRCA1`/`BARD1` cis-eQTLs, `DepMap` essentiality, and `enter_ldsc` local genetic correlation. Falsified if `BRCA1`/`BARD1` local genetic correlation between cancer and AD/PD is non-negative (`r_g >= 0`, `p > 0.05`).

* **Pipeline:** `enter_ldsc` + `enter_coloc` + `enter_mr`.

* **Public Datasets & Links:** `DS-30` (https://depmap.org/portal/data_page/), `DS-31` (https://gdc.cancer.gov/about-data/publications/pancanatlas), `DS-03` (https://www.finngen.fi/en/access_results), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT072` (`jMolPSY172`) — `BRIDGE-020` (`LIMD1`) Hypoxia–miRNA–Tumor-Suppressor Cross-Organ Convergence

* **EC-2026 Anchor:** `BRIDGE-020` (`LIMD1` across 4 suites), `3p21.31` / `rOnc`.

* **Target Genes / Pathways:** `LIMD1`, `VHL`, `HIF1A`, `EGLN1` (`PHD2`), `AGO2`, `TNRC6A`, `LATS1`, `YAP1`.

* **Objective & Falsification Boundary:** Evaluate `LIMD1` (scaffold linking `PHD2`/`VHL` hypoxia degradation and `AGO2` miRNA silencing at `3p21.31`) across `TCGA` solid tumors, `DepMap`, `GTEx` brain/lung, and `PGC3` SCZ/MDD to determine whether `LIMD1` is a genuine cross-organ hypoxia–resilience hub or a `3p21.31` LD bystander. Falsified if `LIMD1` fails conditional fine-mapping (`PIP < 0.10`) in both cancer and brain traits.

* **Pipeline:** `enter_fmap` + `enter_coloc` + `enter_twas`.

* **Public Datasets & Links:** `DS-31` (https://gdc.cancer.gov/about-data/publications/pancanatlas), `DS-30` (https://depmap.org/portal/data_page/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT073` (`jMolPSY173`) — `HYP-EC-0049` (`NAMPT`–`DNA_REPAIR`) & `HYP-EC-0050` (`ATP2A2`–`DNA_REPAIR`) PARP1–NAD⁺–Ca²⁺ Axis Test

* **EC-2026 Anchor:** `HYP-EC-0049`, `HYP-EC-0050`, `TENS-0035` (`DNA_REPAIR`).

* **Target Genes / Pathways:** `NAMPT`, `ATP2A2`, `PARP1`, `XRCC1`, `APEX1`, `OGG1`, `MUTYH`, `LIG3` (base excision repair).

* **Objective & Falsification Boundary:** Test whether `PARP1`-driven NAD⁺ depletion (`NAMPT`) and ER Ca²⁺ stress (`ATP2A2`) co-vary with Base Excision Repair (`OGG1`/`APEX1`/`XRCC1`) in human brain ageing (`GSE11882`) and `DepMap` PARP-inhibitor sensitivity (`olaparib`/`talazoparib`). Falsified if BER–`NAMPT`/`ATP2A2` partial correlation is null in both `GSE11882` and `DepMap` (`FDR >= 0.05`).

* **Pipeline:** `enter_cell.donor_clustered_ols` + `cgr_enter` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-40` `GSE11882` (https://ftp.ncbi.nlm.nih.gov/geo/series/GSE11nnn/GSE11882/matrix/), `DS-30` (https://depmap.org/portal/data_page/), `DS-21` (https://reactome.org/download-data).

### `ECNEXT074` (`jMolPSY174`) — `HYP-EC-0052` (`ODC1`–`DNA_REPAIR`) Polyamine Chromatin-Repair Coupling in Glioma vs. Healthy Cortex

* **EC-2026 Anchor:** `HYP-EC-0052` (Adamic-Adar `5.0+`), `TENS-0024` (`ODC1`), `rOnc`.

* **Target Genes / Pathways:** `ODC1`, `SRM`, `SMS`, `RAD51`, `BRCA1`, `MRE11`, `NBN`, `MYC`.

* **Objective & Falsification Boundary:** Test whether `ODC1`-driven polyamine synthesis promotes homologous recombination (`RAD51` strand exchange) selectively in `MYC`-high proliferating tumors (`TCGA`/`DepMap`) vs. post-mitotic cortex (`GTEx`/`SEA-AD`), resolving `HYP-EC-0052` via mitotic-index stratification. Falsified if `ODC1`–`RAD51` correlation is unchanged after regressing `MKI67` proliferation index in `TCGA`.

* **Pipeline:** `enter_cell.donor_clustered_ols` + `enter_twas` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-31` (https://gdc.cancer.gov/about-data/publications/pancanatlas), `DS-30` (https://depmap.org/portal/data_page/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT075` (`jMolPSY175`) — `BRIDGE-007` Host Viral-Restriction (`APOBEC3`/`TRIM5`/`SAMHD1`/`BST2`/`MX1`) Across HIV, Cancer & Neuroinflammation

* **EC-2026 Anchor:** `BRIDGE-007`, `EC-003`.

* **Target Genes / Pathways:** `APOBEC3A`–`APOBEC3H`, `TRIM5`, `SAMHD1`, `BST2`, `MX1`, `ISG15`, `TREX1`, `CGAS`, `STING1`.

* **Objective & Falsification Boundary:** Map cis-eQTL/sQTL colocalization of viral-restriction factors (`eQTL Catalogue R8` monocyte/macrophage/microglia) across viral-susceptibility GWAS (COVID-19 HGI, FinnGen herpes/HIV/encephalitis), cancer (`TCGA` APOBEC mutational signature), and neuropsychiatric/AD GWAS. Falsified if viral-restriction eQTLs show zero `PP.H4 >= 0.70` cross-trait bridges outside `OAS1`.

* **Pipeline:** `enter_coloc` + `enter_mr` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-31` (https://gdc.cancer.gov/about-data/publications/pancanatlas), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT076` (`jMolPSY176`) — `TPE-OLD` (`ISG15`/`DSP`/`C1S`) Telomere-Position-Effect Re-Audit with `ENCODE` Hi-C & Ageing Transcriptomes

* **EC-2026 Anchor:** `CONN05B` (`TENS-0035 TPE_OLD ISG15`), `108EvM` (Tier `D` TPE-OLD negative finding).

* **Target Genes / Pathways:** Subtelomeric `1p36`/`6p24` TPE-OLD candidates (`ISG15`, `DSP`, `C1S`, `TERT`, `TERC`, `TRF2`/`TERF2`, `POT1`).

* **Objective & Falsification Boundary:** Integrate open leukocyte telomere-length GWAS (`Codd 2021` in GWAS Catalog/OpenGWAS), `ENCODE` Hi-C looping distance, and `GTEx` age-stratified subtelomeric expression to separate genuine telomere-length-causal MR effects from `ISG15` interferon-confounded expression. Falsified if telomere-length MR on subtelomeric `ISG15` expression is null (`p > 0.05`) after interferon-signature adjustment.

* **Pipeline:** `enter_mr` + `enter_coloc` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-38` (https://www.encodeproject.org/), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT077` (`jMolPSY177`) — `cGAS`–`STING1`–`TREX1` Cytosolic-DNA Sensing Across Ageing Cortex, Atheroma & Neurodegeneration

* **EC-2026 Anchor:** `BRIDGE-003`, `BRIDGE-007`, `GSE43292`, `GSE11882`.

* **Target Genes / Pathways:** `CGAS` (`MB21D1`), `STING1` (`TMEM173`), `TBK1`, `IRF3`, `TREX1`, `DNASE2`, `IFI16`, `AIM2`.

* **Objective & Falsification Boundary:** Test whether `cGAS`–`STING1` activation rises concordantly in carotid atheroma (`GSE43292` paired plaque vs. intact), ageing cortex (`GSE11882`), and AD (`GSE122063`/`SEA-AD`), and whether `STING1`/`TREX1` cis-eQTLs causally modulate AD/vascular dementia in `FinnGen`/`Bellenguez`. Falsified if `STING1` pathway fails both paired atheroma elevation (`FDR >= 0.05`) and genetic colocalization (`PP.H4 < 0.50`).

* **Pipeline:** `enter_cell.paired_donor_contrast` + `enter_coloc` + `enter_mr`.

* **Public Datasets & Links:** `DS-40` `GSE43292`/`GSE11882`/`GSE122063` (https://ftp.ncbi.nlm.nih.gov/geo/series/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview).

### `ECNEXT078` (`jMolPSY178`) — `DepMap` Synthetic-Lethality & Gene-Dependency Map of `enter-conjectures` 29 Atlas v9 Targets

* **EC-2026 Anchor:** `Atlas v9` 29 targets (`NUP153`, `STIM1`, `ESR2`, `BARD1`, `BRCA1`, `LIMD1`, `C9orf72`, `SRL`, `FOXRED2`, etc.), `rOnc`.

* **Target Genes / Pathways:** All `29` Atlas v9 target genes across `>1,100` `DepMap` cell lines (CNS/glioma vs. hematopoietic vs. epithelial lineages).

* **Objective & Falsification Boundary:** Profile CRISPR Chronos essentiality, lineage selectivity, and co-dependency neighborhoods of all 29 Atlas v9 targets to classify them into pan-essential housekeeping hazards (safety-flagged for systemic inhibition) vs. lineage-selective druggable targets. Falsified if Chronos pan-essentiality fails to separate known safety-flagged targets (`NUP153`/`BRCA1`) from tolerable targets (`GLP1R`/`GPR139`) (`AUROC < 0.75`).

* **Pipeline:** `enter_core` + `enter_mol` `SIE 2.1` + `enter_magma.acat_array`.

* **Public Datasets & Links:** `DS-30` (https://depmap.org/portal/data_page/), `DS-19` (https://api.platform.opentargets.org/api/v4/graphql).

### `ECNEXT079` (`jMolPSY179`) — Somatic Clonal Hematopoiesis (`CHIP`: `DNMT3A`/`TET2`/`ASXL1`) Genetic-Liability MR on AD, Stroke & Late-Life MDD

* **EC-2026 Anchor:** `BRIDGE-003`, `BRIDGE-007`, `086` ageing suite.

* **Target Genes / Pathways:** `DNMT3A`, `TET2`, `ASXL1`, `JAK2`, `PPM1D`, `TP53`, `IL1B`, `IL6R` (CHIP GWAS loci).

* **Objective & Falsification Boundary:** Perform bidirectional `enter_mr` between open CHIP GWAS summary statistics (Kessler et al. / GWAS Catalog) and AD, ischemic stroke, coronary artery disease, and MDD/SCZ (`PGC3`/`FinnGen`) to test the paradoxical protective CHIP→AD vs. harmful CHIP→CAD genetic dissociation. Falsified if CHIP→AD and CHIP→CAD MR effects have concordant sign (`p > 0.05` heterogeneity).

* **Pipeline:** `enter_mr` (bidirectional + IVW/Egger/Steiger) + `enter_ldsc`.

* **Public Datasets & Links:** `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT080` (`jMolPSY180`) — `HERV` (Human Endogenous Retrovirus) & Retrotransposon (`LINE-1`) Locus-Level Psychiatric GWAS Enrichment

* **EC-2026 Anchor:** `BRIDGE-007`, `BRIDGE-001`, `MolPsy` 2025–2026 viral-psychiatric literature.

* **Target Genes / Pathways:** Open `GENCODE`/`RepeatMasker` `HERV-K`/`HERV-W` (`ERVW-1`), `TRIM28` (`KAP1`), `SETDB1`, `MPP8` (HUSH complex).

* **Objective & Falsification Boundary:** Partition `PGC3` SCZ, BIP, and MDD heritability onto open `HERV` genomic intervals and HUSH-complex (`TASOR`/`MPHOSPH8`/`PPHLN1`) ChIP-seq peaks (`ENCODE`) after conditioning on flanking coding exons and enhancers. Falsified if `HERV` S-LDSC enrichment vanishes (`p > 0.05`) once baseline `ENCODE` enhancer annotations are conditioned.

* **Pipeline:** `enter_ldsc` (conditional S-LDSC) + `enter_fmap`.

* **Public Datasets & Links:** `DS-38` (https://www.encodeproject.org/), `DS-22` (https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

## 11. Track 9: Multi-Ancestry Fine-Mapping, LD Portability & Pleiotropy Firewalls (`ECNEXT081`–`ECNEXT090`)

Anchored in `BRIDGE-009`, `CONN06B` (prior-sensitivity/Fieller firewall & 3-ancestry EUR/EAS/AFR LD portability), and `097D` (SCZ-lipid trans-ancestry geometry).

### `ECNEXT081` (`jMolPSY181`) — EUR (`PGC3`/`FinnGen`) × EAS (`Biobank Japan`) × AFR (`Pan-UKBB`) Trans-Ancestry SuSiE Fine-Mapping of 50 Psychiatric Loci

* **EC-2026 Anchor:** `BRIDGE-009`, `CONN06B`, `097DvBxB`.

* **Target Genes / Pathways:** Top 50 genome-wide significant pleiotropic loci across SCZ, BIP, and MDD (including `CACNA1C`, `DRD2`, `GRM3`, `FURIN`, `VRK2`, `TCF4`, `SORCS3`, `NEGR1`).

* **Objective & Falsification Boundary:** Compare single-ancestry EUR `enter_fmap` credible-set sizes against joint EUR+EAS+AFR multi-ancestry fine-mapping using `1000 Genomes Phase 3` ancestry-matched LD panels. Falsified if multi-ancestry fine-mapping fails to shrink median 95% credible-set size by `>=25%`.

* **Pipeline:** `enter_fmap` (multi-ancestry SuSiE) + `enter_core`.

* **Public Datasets & Links:** `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-04` (https://pheweb.jp/downloads), `DS-05` (https://pan.ukbb.broadinstitute.org/downloads), `DS-39` (https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/).

### `ECNEXT082` (`jMolPSY182`) — `enter_prs.bounded_loss_tv_bound` Cross-Ancestry Polygenic Risk Score Portability Audit (EUR → EAS / AFR / AMR)

* **EC-2026 Anchor:** `097DvBxB`, `CONN06B`, `BRIDGE-009`.

* **Target Genes / Pathways:** Genome-wide PRS models for SCZ, MDD, CAD, T2D, and LDL-C across `Pan-UKBB` and `BBJ`.

* **Objective & Falsification Boundary:** Compute empirical total-variation (`TV`) allele-frequency/LD divergence across `1000 Genomes` super-populations and test whether `enter_prs.bounded_loss_tv_bound` upper bounds accurately predict observed EUR→EAS and EUR→AFR PRS $R^2$ attenuation. Falsified if empirical PRS attenuation violates the theoretical TV bound in `>5%` of traits.

* **Pipeline:** `enter_prs.bounded_loss_tv_bound` + `enter_ldsc` + `enter_core`.

* **Public Datasets & Links:** `DS-05` (https://pan.ukbb.broadinstitute.org/downloads), `DS-04` (https://pheweb.jp/downloads), `DS-39` (https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/).

### `ECNEXT083` (`jMolPSY183`) — `CONN06B` Fieller-Interval & Weak-Instrument Firewall Across 30 Published Psychiatric MR Claims

* **EC-2026 Anchor:** `CONN06B` (`HYP-EC-0009` prior-sensitivity/Fieller firewall), `BRIDGE-009`.

* **Target Genes / Pathways:** 30 widely cited psychiatric MR exposures (CRP, IL-6, vitamin D, omega-3, BMI, sleep duration, gut-microbiome taxa, educational attainment, cannabis, smoking).

* **Objective & Falsification Boundary:** Re-run all 30 exposure→SCZ/MDD/BIP/AD MR pairs using `enter_mr` with weak-instrument Fieller confidence intervals, Steiger filtering, `MR-PRESSO`/outlier pruning, and negative-control outcomes (hair color/height) to separate robust causal exposures from weak-IV/pleiotropic artifacts. Falsified if `>=80%` of published microbiome/micronutrient MR claims survive Fieller + negative-control gates.

* **Pipeline:** `enter_mr` (IVW, Fieller, Egger, Weighted Median, Steiger) + `enter_core`.

* **Public Datasets & Links:** `DS-06` (https://gwas.mrcieu.ac.uk/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT084` (`jMolPSY184`) — `coloc` Prior-Sensitivity (`p12` Sweep `1e-6` to `1e-4`) Robustness Audit of `enter-conjectures` Top 100 Loci

* **EC-2026 Anchor:** `HYP-EC-0009`, `BRIDGE-009`, `097DvBxD`.

* **Target Genes / Pathways:** Top 100 `PP.H4 >= 0.80` eQTL/sQTL colocalization claims across `jMolPSY_R1` and `enter-conjectures`.

* **Objective & Falsification Boundary:** Sweep `coloc` prior $p_{12} \in \{10^{-6}, 5\times 10^{-6}, 10^{-5}, 5\times 10^{-5}, 10^{-4}\}$ and contrast single-causal-variant ABF against multi-signal `SuSiE-coloc` (`enter_coloc` + `enter_fmap`) to flag fragile colocalizations that collapse under conservative $p_{12} = 10^{-6}$. Falsified if `<10%` of ABF-only claims are sensitive to $p_{12}$ or multi-signal LD.

* **Pipeline:** `enter_coloc` + `enter_fmap` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-07` (https://gtexportal.org/home/downloads/adult-gtex/overview), `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/).

### `ECNEXT085` (`jMolPSY185`) — `097DvBxA–D` Extension: SCZ–Lipid–Cardiometabolic Shared Polygenic Geometry Across EUR & EAS (`BBJ`)

* **EC-2026 Anchor:** `097DvBxA`–`097DvBxD`, `BRIDGE-009`.

* **Target Genes / Pathways:** Shared SCZ–lipid loci (`APOE`, `PCSK9`, `HMGCR`, `LDLR`, `CETP`, `FADS1/2`, `FURIN`, `SORT1`, `TRIB1`).

* **Objective & Falsification Boundary:** Replicate the `097D` SCZ–lipid polygenic retention and dense colocalization geometry in East Asians (`Biobank Japan` lipids + `PGC3` EAS SCZ) to separate concordant metabolic mechanisms from European-specific antipsychotic/BMI confounding. Falsified if `HMGCR`/`PCSK9`/`FADS1` cis-MR directions invert between EUR and EAS (`heterogeneity p < 0.01`).

* **Pipeline:** `enter_mr` + `enter_coloc` + `enter_ldsc`.

* **Public Datasets & Links:** `DS-04` (https://pheweb.jp/downloads), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/).

### `ECNEXT086` (`jMolPSY186`) — `FinnGen R11/R12` Bottleneck-Enriched Rare/Low-Frequency Protective Variants in Neuropsychiatric & Neurodegenerative Disease

* **EC-2026 Anchor:** `BRIDGE-009`, `BRIDGE-010`, `gnomAD v4.1`.

* **Target Genes / Pathways:** Finnish-enriched coding/LoF variants (`MAF 0.1%–5%`) with protective `OR < 0.70` across AD, PD, SCZ, BIP, MDD, and stroke.

* **Objective & Falsification Boundary:** Mine open `FinnGen R11/R12` summary statistics intersected with `gnomAD v4.1` Finnish enrichment ratios and `AlphaMissense`/`VEP` LoF annotations to catalog human genetic "knockout" protective drug targets (analogous to `PCSK9`/`APP A673T`). Falsified if zero Finnish-enriched coding variants achieve `p < 5e-8` with `OR < 0.80` across psychiatric/neurological endpoints.

* **Pipeline:** `enter_fmap` + `enter_core` + `enter_mol` `verify_algorithm_contracts`.

* **Public Datasets & Links:** `DS-03` (https://www.finngen.fi/en/access_results), `DS-23` (https://gnomad.broadinstitute.org/downloads), `DS-24` (https://zenodo.org/records/8208688).

### `ECNEXT087` (`jMolPSY187`) — Cross-Disorder Genomic SEM / `enter_ldsc` Factor Structure of 14 Psychiatric, Neurological & Cardiometabolic Traits

* **EC-2026 Anchor:** `BRIDGE-001`–`BRIDGE-010`, `jMolPSY071`–`080`.

* **Target Genes / Pathways:** Genome-wide genetic covariance matrix across SCZ, BIP, MDD, ASD, ADHD, OCD, PTSD, ANX, AD, PD, ALS, CAD, T2D, and Longevity.

* **Objective & Falsification Boundary:** Construct a 14×14 `enter_ldsc` genetic correlation matrix and test whether neurodegenerative traits (AD/PD/ALS) form a statistically orthogonal factor from neuropsychiatric (SCZ/BIP/MDD) and cardiometabolic (CAD/T2D) factors, quantifying exact cross-factor bridges. Falsified if a single general-pathology factor fits with `CFI >= 0.95` and `SRMR <= 0.05`.

* **Pipeline:** `enter_ldsc` + `enter_core`.

* **Public Datasets & Links:** `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-03` (https://www.finngen.fi/en/access_results).

### `ECNEXT088` (`jMolPSY188`) — Local Genetic Correlation (`LAVA`-Style `enter_ldsc`) Hotspot Map Between Brain MRI (`BIG40`) & Psychiatry

* **EC-2026 Anchor:** `jMolPSY071`–`080`, `BRIDGE-009`.

* **Target Genes / Pathways:** 2,495 semi-independent LD blocks tested across cortical thickness, surface area, hippocampal volume, white-matter FA (`BIG40` open GWAS), and `PGC3` SCZ/BIP/MDD/AD.

* **Objective & Falsification Boundary:** Identify local LD blocks where brain-imaging and psychiatric traits share strong opposite- or same-sign local $r_g$ that cancels out in genome-wide LDSC (e.g., `17q21.31`, `3p21.31`, `6p22`, `10q24`). Falsified if `<5` LD blocks show significant local $r_g$ (`FDR < 0.05`) despite null global $r_g$.

* **Pipeline:** `enter_ldsc` + `enter_coloc` + `enter_fmap`.

* **Public Datasets & Links:** `DS-02` (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/), `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-39` (https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/).

### `ECNEXT089` (`jMolPSY189`) — `eQTL Catalogue R8` 100-Dataset Tissue-Specificity & Pleiotropy Index for Psychiatric GWAS Genes

* **EC-2026 Anchor:** `BRIDGE-008`, `BRIDGE-009`, `110C`.

* **Target Genes / Pathways:** All `PGC3` fine-mapped target genes evaluated across `100+` uniformly processed `eQTL Catalogue R8` studies (brain, immune, metabolic, vascular, epithelial).

* **Objective & Falsification Boundary:** Compute a tissue-specificity entropy score and cross-tissue `PP.H4` profile for every PGC3 gene to distinguish brain-restricted therapeutic targets (lower peripheral toxicity risk) from ubiquitous housekeeping genes. Falsified if brain-restricted targets do not exhibit lower Open Targets/FAERS organ-toxicity flags than ubiquitous targets (`p > 0.05`).

* **Pipeline:** `enter_coloc` + `enter_twas` + `enter_core`.

* **Public Datasets & Links:** `DS-08` (https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/), `DS-19` (https://api.platform.opentargets.org/api/v4/graphql), `DS-32` (https://api.fda.gov/drug/event.json).

### `ECNEXT090` (`jMolPSY190`) — `ENTER-KIS 2.0` Prospective Calibration & Leave-One-Track-Out (`LOTO-CV`) Benchmark Across Wave 1 + Wave 2

* **EC-2026 Anchor:** `CONN06B` (LINK-19 AUROC), `rOnc_W5` (LOTO-CV Brier `0.000964`), `rBH_ALL_R3` (`Brier 0.00071`).

* **Target Genes / Pathways:** Meta-epistemic graph of all `200` `jMolPSY001`–`jMolPSY200` studies (`Wave 1 + Wave 2`) integrated with `enter-connections v2.0.0`.

* **Objective & Falsification Boundary:** Train an out-of-fold `LOTO-CV` calibration model predicting `Tier A+` vs. `Tier D` falsification strictly from pre-execution structural features (tissue match, `bot_MISS` rate, LD block complexity, whole-blood confounding indicator, genetic constraint). Falsified if LOTO-CV `AUROC < 0.80` or `Brier > 0.15`.

* **Pipeline:** `enter_core` + `enter_prs.bounded_loss_tv_bound` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `enter-conjectures` (`connections/knowledge/`, https://github.com/cheungngo/enter-conjectures/tree/main/connections) + Wave-1/Wave-2 sealed ledgers.

## 12. Track 10: Structural Pharmacology (`enter-mol v0.9.0`), GPCR State-Space & FAERS True-PS (`ECNEXT091`–`ECNEXT100`)

Anchored in `BRIDGE-010`, `EMOL01`–`EMOL11` (`295` molecular drug-discovery studies), `rDrugN_R1`–`W3` (`41` pharmacological studies), and `cheungngo/enter-mol v0.9.0` (`ENTER-MOL-Λ6`).

### `ECNEXT091` (`jMolPSY191`) — `GPCRdb` Active-vs-Inactive Conformational State-Space Audit of 15 Psychiatric & Metabolic GPCRs

* **EC-2026 Anchor:** `EMOL01`–`EMOL11`, `jMolPSY091`–`100`, `GPCRdb`.

* **Target Genes / Pathways:** `GLP1R` (60 structures), `HTR2A` (39), `DRD2` (10), `HRH1` (9), `HTR2C` (8), `HTR1B` (5), `GPR139` (5), `OPRM1`, `OPRK1`, `CB1`/`CNR1`, `ADRA2A`, `CHRM1`, `CHRM4`, `TAAR1`, `OX1R`/`HCRTR1`.

* **Objective & Falsification Boundary:** Quantify active/inactive/intermediate structural coverage, G-protein vs. $\beta$-arrestin transducer bias, and orthosteric vs. allosteric pocket druggability across `GPCRdb` and `RCSB PDB` under `enter-mol v0.9.0` `SIE 2.1` contracts. Falsified if structural active-state resolution fails to correlate with `ChEMBL` biased-agonist availability (`Spearman p > 0.05`).

* **Pipeline:** `enter_mol` (`ALGORITHM_CONTRACTS`, `SIE 2.1`) + `enter_core`.

* **Public Datasets & Links:** `DS-27` (https://gpcrdb.org/services/), `DS-28` (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/).

### `ECNEXT092` (`jMolPSY192`) — `ChEMBL v34/v35` + `BindingDB` Polypharmacology Off-Target Matrix for Atypical Antipsychotics & Rapid Antidepressants

* **EC-2026 Anchor:** `rDrugN_R1`–`W3`, `EMOL11`, `BRIDGE-010`.

* **Target Genes / Pathways:** 25 CNS drugs (`clozapine`, `olanzapine`, `risperidone`, `aripiprazole`, `cariprazine`, `lumateperone`, `xanomeline`, `ketamine`, `esketamine`, `psilocin`, `zuranolone`, `lithium`, `memantine`, `semaglutide`, etc.) × 40 CNS/metabolic targets.

* **Objective & Falsification Boundary:** Build an audited `pChEMBL` (`Ki`/`IC50`/`EC50`) selectivity matrix and regress `HRH1`/`HTR2C`/`CHRM1`/`ADRA1A` off-target affinity against live `OpenFDA FAERS` True-PS disproportionality (weight gain, sedation, agranulocytosis, QT prolongation). Falsified if `HRH1`+`HTR2C` affinity fails to predict FAERS weight-gain True-PS (`R^2 < 0.30`).

* **Pipeline:** `enter_mol` `SIE 2.1` + `cgr_enter` + `enter_core`.

* **Public Datasets & Links:** `DS-28` (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), `DS-32` (https://api.fda.gov/drug/event.json).

### `ECNEXT093` (`jMolPSY193`) — `OpenFDA FAERS` Element-Wise True-PS Audit of GLP-1R Agonists (`semaglutide`/`tirzepatide`/`liraglutide`) Neuropsychiatric Safety

* **EC-2026 Anchor:** `BRIDGE-010`, `jMolPSY092`, `TENS-0014` (`GLP1R`).

* **Target Genes / Pathways:** `GLP1R`, `GIPR`, `GCG` agonist class vs. DPP-4i/SGLT2i active comparators across suicidal ideation, depression, anxiety, and substance-use reduction signals.

* **Objective & Falsification Boundary:** Apply element-wise `True-PS` (Primary Suspect filtering + active-comparator ROR/PRR + indication stratification) on live `OpenFDA FAERS` reports to test whether apparent neuropsychiatric signals for GLP-1RAs are naive-count confounding artifacts (`naive/True-PS` inflation) vs. genuine disproportionality. Falsified if `True-PS` active-comparator `ROR` lower 95% CI exceeds `1.5` for suicidal ideation.

* **Pipeline:** `enter_mol` (`SIE 2.1` minimax/L2 fibre audit) + `enter_core`.

* **Public Datasets & Links:** `DS-32` (https://api.fda.gov/drug/event.json), `DS-33` (https://clinicaltrials.gov/api/v2/studies).

### `ECNEXT094` (`jMolPSY194`) — `DDInter` + `ChEMBL` CYP450/P-gp Drug–Drug Interaction (`DDI`) Safety Matrix for Multi-Agent Regimens (`CGR` + Longevity + Psychiatry)

* **EC-2026 Anchor:** `083DvG` (FAERS/CAERS/DDInter), `102D` (`CGR`), `BRIDGE-010`.

* **Target Genes / Pathways:** `CYP2D6`, `CYP2C19`, `CYP3A4`, `CYP1A2`, `ABCB1` (`P-gp`), `UGT1A4` across 30 psychiatric, longevity (`rapamycin`, `metformin`, `acarbose`, `semaglutide`), and `CGR` (`memantine`, `NAC`, `CDP-choline`, `lithium`) agents.

* **Objective & Falsification Boundary:** Cross-reference `DDInter` major/moderate DDI tables with `ChEMBL` CYP inhibition profiles and `OpenFDA FAERS` co-reported adverse events to flag hidden polypharmacy traps (e.g., `fluvoxamine`–`clozapine`/`melatonin`, `rapamycin`–`CYP3A4` inhibitors, `lithium`–`NSAIDs`/`SGLT2i`). Falsified if `DDInter` major-severity pairs show no elevated FAERS co-reporting ROR (`p > 0.05`).

* **Pipeline:** `enter_core` + `enter_mol` `verify_algorithm_contracts`.

* **Public Datasets & Links:** `DS-34` (https://ddinter.scbdd.com/download/), `DS-28` (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), `DS-32` (https://api.fda.gov/drug/event.json).

### `ECNEXT095` (`jMolPSY195`) — `ClinicalTrials.gov v2` Phase-Transition Attrition & Genetic-Evidence Enrichment Audit in Psychiatry (2015–2026)

* **EC-2026 Anchor:** `BRIDGE-010`, `jMolPSY095`, `Open Targets`.

* **Target Genes / Pathways:** All psychiatric/neurodegenerative clinical trials (`Phase 1` → `Phase 2` → `Phase 3` → `Approved`) mapped to `Open Targets` human genetic support scores.

* **Objective & Falsification Boundary:** Quantify whether psychiatric drug-target pairs backed by `PP.H4 >= 0.80` genetic colocalization or `L3_GENETIC_CAUSAL` evidence advance from Phase 2 to Phase 3/Approval at `>=2x` the rate of genetically unsupported targets (extending Nelson/Minikel to psychiatry via live `ClinicalTrials.gov v2`). Falsified if genetic support odds ratio for Phase 2→3 transition spans `1.0` (`p > 0.05`).

* **Pipeline:** `enter_core` + `enter_mol` `SIE 2.1` + `enter_coloc`.

* **Public Datasets & Links:** `DS-33` (https://clinicaltrials.gov/api/v2/studies), `DS-19` (https://api.platform.opentargets.org/api/v4/graphql).

### `ECNEXT096` (`jMolPSY196`) — `AlphaFold DB v4` + `AlphaMissense` Druggable-Pocket & Allosteric-Site Atlas of 50 `enter-conjectures` Tier-1 Targets

* **EC-2026 Anchor:** `EMOL01`–`EMOL11`, `Atlas v9`, `jMolPSY096`.

* **Target Genes / Pathways:** 50 Tier-1 genetically supported targets (`MAPT`, `BIN1`, `OAS1`, `STIM1`, `ORAI1`, `ATP2A2`, `GLP1R`, `GPR139`, `ESR2`, `NUP153`, `SARM1`, `EPHX2`, `NAMPT`, `SIRT5`, `SLC7A11`, `GRM3`, `CACNA1C`, `TAAR1`, `CHRM4`, etc.).

* **Objective & Falsification Boundary:** Combine `AlphaFold DB v4` per-residue `pLDDT`/disorder profiles, `AlphaMissense` pathogenic surface clusters, and `Open Targets` small-molecule/antibody/PROTAC tractability buckets to classify every target into immediate small-molecule, cryptic-pocket, ASO/siRNA, or undruggable classes. Falsified if `pLDDT` ordered-domain fraction fails to predict `Open Targets` small-molecule tractability (`AUROC < 0.70`).

* **Pipeline:** `enter_mol` (`ALGORITHM_CONTRACTS`, `SIE 2.1`) + `enter_core`.

* **Public Datasets & Links:** `DS-26` (https://alphafold.ebi.ac.uk/download), `DS-24` (https://zenodo.org/records/8208688), `DS-19` (https://api.platform.opentargets.org/api/v4/graphql).

### `ECNEXT097` (`jMolPSY197`) — `SigCom LINCS` Transcriptomic Reversal & Drug-Repurposing Screen for Treatment-Resistant Depression & Psychosis

* **EC-2026 Anchor:** `102BvE`, `091J` psychedelic suite, `rDrugN`.

* **Target Genes / Pathways:** Consensus disease signatures from `GSE53987` (SCZ/BIP/MDD), `GSE80655` (SCZ/BIP/MDD), and `GSE102556` (MDD) queried against `>5,000` FDA-approved & experimental `SigCom LINCS` compounds.

* **Objective & Falsification Boundary:** Rank candidate repurposed compounds by cross-cohort reversal consistency (`cgr_enter.score_dual_backfire_reversal`), BBB-permeability heuristics (`ChEMBL` logP/TPSA/MW), and absence of severe `OpenFDA FAERS` black-box flags, retaining only Pareto-dominant candidates. Falsified if zero FDA-approved BBB-penetrant compounds achieve `FDR < 0.05` reversal across all 3 independent brain cohorts.

* **Pipeline:** `cgr_enter` + `enter_mol` `SIE 2.1` + `enter_cell.donor_clustered_ols`.

* **Public Datasets & Links:** `DS-29` (https://maayanlab.cloud/sigcom-lincs/), `DS-28` (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), `DS-32` (https://api.fda.gov/drug/event.json), `DS-40` `GSE53987`/`GSE80655`/`GSE102556` (https://ftp.ncbi.nlm.nih.gov/geo/series/).

### `ECNEXT098` (`jMolPSY198`) — `EPHX2` (sEH) & `FAAH` Lipid-Signaling Pharmacogenetic & Structural Repurposing Audit in Mood & Neuroinflammation

* **EC-2026 Anchor:** `jMolPSY098` (`ephx2_seh_trials=2`), `BRIDGE-003`, `EMOL10`–`EMOL11`.

* **Target Genes / Pathways:** `EPHX2` (soluble epoxide hydrolase), `FAAH`, `MGLL`, `CYP2J2`, `PTGS2`, `ALOX5`.

* **Objective & Falsification Boundary:** Triangulate `EPHX2` (`rs751141` Arg287Gln) & `FAAH` (`rs324420` Pro129Thr) cis-eQTL/pQTL MR against `PGC3` MDD/ANX/PTSD and `FinnGen` neuropathic pain/stroke, paired with `RCSB PDB`/`ChEMBL` urea-inhibitor SAR (`EC5026`, `GSK2256294`) and `Metabolomics Workbench` EET/DHET lipidomics. Falsified if neither `EPHX2` nor `FAAH` shows genetic-causal support (`IVW p > 0.05` and `PP.H4 < 0.50`).

* **Pipeline:** `enter_mr` + `enter_coloc` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-01` (https://pgc.unc.edu/for-researchers/download-results/), `DS-03` (https://www.finngen.fi/en/access_results), `DS-28` (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), `DS-35` (https://www.metabolomicsworkbench.org/rest/).

### `ECNEXT099` (`jMolPSY199`) — Muscarinic (`CHRM1`/`CHRM4`) & `TAAR1` Non-Dopaminergic Antipsychotic Genetic-vs-Clinical Audit

* **EC-2026 Anchor:** `BRIDGE-010`, `rDrugN`, `EMOL11`.

* **Target Genes / Pathways:** `CHRM1`, `CHRM4`, `CHRM2`, `CHRM3`, `CHRM5`, `TAAR1`, `DRD2`, `DRD3`, `HTR2A`.

* **Objective & Falsification Boundary:** Contrast the newly FDA-approved muscarinic agonist (`xanomeline-trospium` / `CHRM1`/`CHRM4`) against `TAAR1` agonists (`ulotaront`, Phase 3 failures) across `PGC3` SCZ GWAS/eQTLs, `SEA-AD`/`ABC Atlas` striatal/cortical expression, `GPCRdb` structures, `ChEMBL` selectivity, and `OpenFDA FAERS` early post-marketing safety. Falsified if `CHRM1`/`CHRM4` and `TAAR1` show indistinguishable cortical expression, selectivity, and genetic-support profiles.

* **Pipeline:** `enter_coloc` + `enter_spatial` + `enter_mol` `SIE 2.1`.

* **Public Datasets & Links:** `DS-27` (https://gpcrdb.org/services/), `DS-28` (https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/), `DS-32` (https://api.fda.gov/drug/event.json), `DS-33` (https://clinicaltrials.gov/api/v2/studies), `DS-14` (https://portal.brain-map.org/atlases-and-data/bkp/abc-atlas).

### `ECNEXT100` (`jMolPSY200`) — Wave-2 Capstone: Unified `EC-2026` 200-Study Cross-Organ Molecular Resilience & Drug-Discovery Meta-Atlas

* **EC-2026 Anchor:** Capstone integrating `jMolPSY001`–`jMolPSY100` (Wave 1) + `ECNEXT001`–`ECNEXT099` (`jMolPSY101`–`jMolPSY199`, Wave 2) + `cheungngo/enter-conjectures v137.0.0` (`3,562` studies) + `enter-connections v2.0.0`.

* **Target Genes / Pathways:** All `20` `BRIDGE-001`–`BRIDGE-020` hubs, `53` `HYP-EC` hypotheses, `29` Atlas v9 targets, and all resolved `TENS` contradictions.

* **Objective & Falsification Boundary:** Synthesize all 200 studies into a single SHA-256-sealed RFC 8259 knowledge graph (`ENTER-SHA256-MANIFEST/2.0`), re-grading every Atlas v9 target, closing resolved contradictions, quantifying cumulative falsification rate across Tracks 1–10, and emitting ranked Tier-1 druggable targets with dual-mode `pytest` verification. Falsified if cumulative `BAR_INCREMENT > 0`, any `bot_MISS` is zero-imputed, or dual-mode `pytest` fails.

* **Pipeline:** All 11/11 `enter-genomics` packages + `enter-mol v0.9.0` (`ALGORITHM_CONTRACTS` + `SIE 2.1`) + `enter-conjectures-grader`.

* **Public Datasets & Links:** All 40 open-access registries (`DS-01`–`DS-40`) + [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures), [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics), [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol).

## 13. Execution & Governance Readiness Checklist (`ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6`)

1. **Zero Controlled-Access Data:** All 40 data sources (`DS-01`–`DS-40`) are open-access public HTTPS/FTP/S3/REST endpoints requiring zero dbGaP/EGA/UKB individual-level applications.

2. **Strict Missingness & Integrity:** Every study enforces `bot_MISS != 0.0` (never imputing missing API/dataset entries as `0.0`), `BAR_INCREMENT = 0`, zero synthetic biological observations, strict RFC 8259 JSON (no `NaN`/`Infinity`), and SHA-256 manifest sealing (`ENTER-SHA256-MANIFEST/2.0`).

3. **Dual-Mode Automated Verification:** Every executed study batch must pass both `python3 -m pytest` and `python3 -O -m pytest` before grading or archiving to Google Drive (`EC2026_Results/jMolPSY_R2`).

4. **Staged Execution Order:** Recommended batch order — **Stage A** (Tracks 1–2: falsification rescue & contradiction closure, `ECNEXT001`–`020`), **Stage B** (Tracks 3–6: splicing, single-cell/spatial, mitochondrial ageing, sex/XCI, `ECNEXT021`–`060`), **Stage C** (Tracks 7–10: ER Ca²⁺/synaptic, DNA repair/oncology/viral, multi-ancestry fine-mapping, structural pharmacology & capstone, `ECNEXT061`–`100`).