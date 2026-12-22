# Programme 084D v2.0 (`084D-R2`) — Master Empirical Atlas Summary

- **Governance**: ENTER-SIS 4.4 (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `RANDOM_SEED=8404`)
- **Studies Completed**: **40 / 40** (36 strict live + 4 with explicit typed `bot_MISS[...]`)
- **Figures**: **14** publication-grade 300-DPI PNGs
- **enter-genomics**: `{"enter_core": "2.1.0", "enter_coloc": "3.1.0", "enter_twas": "3.1.0", "enter_cell": "0.1.0", "enter_spatial": "0.1.0", "enter_mr": "1.0.0", "cgr_enter": "8.1.0"}`

## Prespecified Falsification Matrix (H01–H20)

| ID | Studies | Verdict | Empirical Evidence |
|---|---|---|---|
| H01 | 084DvA | **FALSIFIED** | M02 breast eQTL enrichment p(with SIRT5)=0.248, p(no SIRT5)=0.215. |
| H02 | 084DvC | **TYPED_MISSING** | eQTL Catalogue R8 FTP returned HTTP 503 for QTD000212-215; recorded as bot_MISS[EBI_FTP_503_UNAVAILABLE]. |
| H03 | 084DvD | **FALSIFIED** | 0/133 (0.0%) true same-variant sign flips across 7 GTEx v8 tissues; legacy MCL1/BAX/ITPR1 flips=0. |
| H04 | 084DvF | **SUPPORTED** | Somatic |pooled d| vs germline breast eQTL rho=0.138 (p=0.521); orthogonal. |
| H05 | 084DvL+084DvG | **SUPPORTED** | Tri-cohort pooled d=+1.5095 (N=6,335) AND Wu scRNA isolated malignant epithelial TNBC vs ER+ d=1.186 (p=0.0196). |
| H06 | 084DvL | **SUPPORTED** | M20 pooled d=+1.5095 unchanged after PAM50+Proliferation gene removal; SCAN-B proliferation-adjusted beta=+0.2428. |
| H07 | 084DvP+084DvS | **SUPPORTED** | CCT3 CN->Expr rho=+0.469 (TCGA), +0.424 (METABRIC), 0.610 (DepMap); CPTAC protein stoichiometry mean rho=0.876. |
| H08 | 084DvU | **PARTIALLY_FALSIFIED** | M20 (CCT/TRiC) is strongly pan-essential (pan-cancer Chronos=-1.664); 4/24 modules pan-essential. |
| H09 | 084DvT | **SUPPORTED** | DepMap 24Q4 Breast (n=50): ESR1-low vs high ATP2A2 Chronos d=-0.722 (p=0.0137). |
| H10 | 084DvG+084DvK | **FALSIFIED_IN_MALIGNANT** | Wu scRNA M11-M22 within malignant rho=0.236 vs immune rho=-0.657; Visium raw spot median rho=0.137. |
| H11 | 084DvN | **SUPPORTED** | 5/24 modules show pooled Age x Basal interaction FDR<0.05 across N=6,335 primary tumors (top: M12). |
| H12 | 084DvV+084DvW | **SUPPORTED** | Repaired GSE113957: 24/24 finite (n=133 healthy), 16/24 FDR<0.05 sex+prolif adj (M20 rho=-0.429); HGPS vs old cross-module rho=0.526 (p=0.0083). |
| H13 | 084DvAL | **PARTIAL_SUBTYPE_YES_SURVIVAL_MODEST** | 3-way LOCO Basal-vs-LumA AUROC=0.995; M20 OS C-index modest (0.553). |
| H14 | 084DvZ+084DvAB | **FALSIFIED** | I-SPY2 nested CV: B1 clinical=0.6866 vs B5(+Maint)=0.6643 (delta=-0.0223); locked GSE25066 Maint=0.5066 vs Prolif=0.6228. |
| H15 | 084DvAA+084DvR | **SUPPORTED** | Matched I-SPY2 (n=735): B6(+RPPA)=0.7107 vs B5=0.6884 (delta=+0.0223). |
| H16 | 084DvAD | **INCONCLUSIVE_QUARANTINED** | NeoPalAna n=118 clinical biopsies quarantined from T47D cell-line resistance (GSE150997 n=6). |
| H17 | 084DvAE | **SUPPORTED_FOR_SELECT_ANCHORS** | 21/26 P1 compounds across 33 breast models; 4 flagged broadly cytotoxic. |
| H18 | 084DvAH | **TYPED_MISSING_QUARANTINED** | NCI ALMANAC combination matrix not staged (bot_MISS); zero monotherapy extrapolation performed. |
| H19 | 084DvAJ | **FALSIFIED_MOSTLY_IMMUNE_STROMAL** | Wu scRNA Synapse Ledger (21 genes): only 4 epithelial-dominant vs 8 immune and 7 stromal. |
| H20 | 084DvAI+084DvAK | **SUPPORTED_FOR_PARETO_FRONTIER** | 21/26 drugs have Breast Phase 3 trials; 53/96 FAERS True-PS signals audited; Pareto frontier=['tamoxifen', 'elacestrant', 'paclitaxel', 'luminespib']. |

## 40-Study Evidence Ledger

| Study | Track | Status | Exec | Bio | Title |
|---|---|---|---|---|---|
| `084Dv0` | Track 0 | COMPLETED | A | A- | Public-data preflight, predecessor regression & methods inventory |
| `084DvA` | Track I | COMPLETED | A | B+ | Public TWAS reconstruction & NAD+ (SIRT5) covariance correction |
| `084DvB` | Track I | COMPLETED | A- | B | Dense breast-specific gene-expression colocalization |
| `084DvC` | Track I | COMPLETED_WITH_TYPED_MISSINGNESS | B+ | bot_MISS[EBI_FTP_503_UNAVAILABLE] | Exon, transcript & splice-junction colocalization (QTD000212-215) |
| `084DvD` | Track I | COMPLETED | A+ | A | Repaired same-variant cross-tissue sign-flip audit |
| `084DvE` | Track I | COMPLETED | A+ | A | Cross-ancestry (EUR vs EAS BBJ) & receptor-subtype transferability |
| `084DvF` | Track I | COMPLETED | A+ | A | Germline risk vs somatic tumor-state separation firewall |
| `084DvG` | Track II | COMPLETED | A+ | A+ | Wu et al. 2021 breast cancer single-cell maintenance atlas |
| `084DvH` | Track II | COMPLETED_WITH_TYPED_MISSINGNESS | B+ | bot_MISS[GSE161529_RAW_TAR_2_2GB_EXCEEDS_VM_SCRATCH_BUDGET] | Independent Pal single-cell replication inventory (GSE161529) |
| `084DvI` | Track II | COMPLETED | A | A- | Normal-epithelial vs malignant-epithelial progression |
| `084DvJ` | Track II | COMPLETED | A- | B+ | Xenium spatial panel coverage & targeted-panel audit |
| `084DvK` | Track II | COMPLETED | A+ | A | Wu Visium spatial mixture falsification (6 slides, 15,611 spots) |
| `084DvL` | Track III | COMPLETED | A | A- | Tri-cohort replication of 24-module architecture (N=6,335) |
| `084DvM` | Track III | COMPLETED | A | A- | 7-model nested OXPHOS-adjusted M02 divergence resolution |
| `084DvN` | Track III | COMPLETED | A | A- | Age-at-diagnosis & onset-polarity interaction analysis |
| `084DvO` | Track III | COMPLETED | A | A- | Variance-versus-mean & tumor purity dispersion analysis |
| `084DvP` | Track III | COMPLETED | A | A- | CNA, promoter methylation & transcriptional dosage control |
| `084DvQ` | Track IV | COMPLETED | A+ | A | CPTAC-BRCA RNA-protein-phosphosite paradox atlas (n=122) |
| `084DvR` | Track IV | COMPLETED | A | A- | I-SPY2 matched-patient RNA-RPPA concordance (n=735) |
| `084DvS` | Track IV | COMPLETED | A+ | A | CCT/TRiC stoichiometry & chromosome 1q22 (CCT3) dosage |
| `084DvT` | Track IV | COMPLETED | A+ | A | ATP2A2/SERCA2 & ER calcium homeostasis dependency specificity |
| `084DvU` | Track IV | COMPLETED | A+ | A+ | Specific maintenance vulnerability vs pan-essentiality control |
| `084DvV` | Track V | COMPLETED | A+ | A | Repaired GSE113957 fibroblast chronological-ageing benchmark |
| `084DvW` | Track V | COMPLETED | A+ | A- | Healthy chronological ageing vs HGPS progeria (n=10 HGPS) |
| `084DvX` | Track V | COMPLETED | A | B+ | Comparative mammalian longevity allometry (AnAge, n=1,023) |
| `084DvY` | Track V | COMPLETED | A | A- | Immune ageing & longitudinal SASP/checkpoint remodeling |
| `084DvZ` | Track VI | COMPLETED | A+ | A | I-SPY2 multi-arm mRNA pCR prediction (nested 5-fold CV) |
| `084DvAA` | Track VI | COMPLETED | A+ | A | Incremental RPPA & phosphosignaling pCR prediction (n=735) |
| `084DvAB` | Track VI | COMPLETED | A+ | A | Locked external chemotherapy pCR transfer (I-SPY2 -> GSE25066) |
| `084DvAC` | Track VI | COMPLETED | A | A- | Immunotherapy & DNA-repair treatment-specificity interaction |
| `084DvAD` | Track VI | COMPLETED | A | A- | Clinical CDK4/6i biopsies (NeoPalAna) vs T47D resistance |
| `084DvAE` | Track VII | COMPLETED | A+ | A | DepMap 24Q4 x PRISM 24Q2 direct-compound sensitivity |
| `084DvAF` | Track VII | COMPLETED_WITH_TYPED_MISSINGNESS | B+ | bot_MISS[GDSC2_DOSE_RESPONSE_BULK_EXCEL_NOT_STAGED] | Independent GDSC & dose-response validation audit |
| `084DvAG` | Track VII | COMPLETED | A+ | A | ChEMBL biochemical target potency & perturbation separation |
| `084DvAH` | Track VII | COMPLETED_WITH_TYPED_MISSINGNESS | A- | bot_MISS[NCI_ALMANAC_COMBINATION_MATRIX_NOT_STAGED] | Directly measured combination rescue quarantine (NCI ALMANAC) |
| `084DvAI` | Track VIII | COMPLETED | A+ | A+ | Live OpenFDA FAERS True-PS oncology/neuropsych safety atlas |
| `084DvAJ` | Track VIII | COMPLETED | A+ | A+ | Synapse Ledger neuropsychiatric & tumor-compartment crosswalk |
| `084DvAK` | Track VIII | COMPLETED | A+ | A+ | ClinicalTrials.gov v2 & efficacy-gated Pareto frontier |
| `084DvAL` | Track IX | COMPLETED | A+ | A+ | 3-way locked external validation & H01-H20 falsification matrix |
| `084DvAM` | Track IX | COMPLETED | A+ | A+ | Unified 40-study Evidence Atlas, missingness ledger & SHA-256 manifest |
