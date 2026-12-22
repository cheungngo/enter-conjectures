# Programme EC-2026 — Suite 108J-R2 Master Summary

**Suite:** `108J` (Revision `108J-R2`) | **Governance:** `ENTER-SIS 4.4`  
**Algorithms:** `cheungngo/enter-genomics` (`enter_core 2.1.0`, `cgr_enter 8.1.0`, `enter_coloc 3.1.0`, `enter_mr 1.0.0`, `enter_cell 0.1.0`, `enter_spatial 0.1.0`, `enter_fmap 0.1.0`, `enter_prs 0.1.0`, `enter_twas 3.1.0`)  
**Data Policy:** `PUBLIC_DATA_ONLY = True`, `CONTROLLED_ACCESS_DATA = False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False`, `MISSING_AS_ZERO = False`, `MISSING_AS_P_ONE = False`, `BAR_INCREMENT = 0`.

## Scope & Architecture
Suite 108J-R2 executes **33 studies** (`108Jv0` + `108JvA` through `108JvAF`) across 8 research tracks auditing all six cardiovascular-linked Claude Conjectures (`#281`, `#292`, `#144`, `#252`, `#112`, `#233`), a 24-module cardiovascular remodeling backbone across **543 mapped human left-ventricular samples** (`GSE57338` n=313, `GSE5406` n=210, `GSE180313` n=20), a 48-target × 20-dimension **CardioLedger** (`960` cells), translational druggability/pharmacovigilance, and a live 12-participant **PhysioNet BIDMC 1.0.0** physiological phase-locking benchmark.

## Key Empirical Highlights
1. **Track I & II — Conjecture #281 (`SRL` Sarcalumenin, `108JvA`–`108JvJ`):**
   - Live eQTL Catalogue R8 GTEx v10 confirms cardiac splicing/transcript credible sets (`QTD000260` LV LeafCutter: 13 CS; `QTD000258` LV tx: 2 CS; `QTD000253` AA tx: 5 CS; `QTD000255` AA LeafCutter: 4 CS) with zero gene-level eQTL CS (`QTD000256`, `QTD000251`).
   - Across human failing LV cohorts (`GSE57338`, `GSE5406`), `SRL` is consistently downregulated (mean Hedges' *g* = `-0.50`, `GSE57338` DCM vs NF *g* = `-0.503`, *p* = `3.28e-4`).
   - `GSE297707` (n=64 mouse HCM HIIT) is strictly quarantined (`human_replication = False`), and `GSE36961` (`GPL15389` lacking HGNC `SYMBOL`) is logged as `bot_MISS` rather than fabricated.
2. **Track III — Conjecture #292 (`FOXRED2` / `TXNDC16` Cardio-Renal Axis, `108JvK`–`108JvN`):**
   - Extends `EC-002` with live eQTL Catalogue R8 Kidney Cortex (`QTD000261`) and Liver (`QTD000266`) plus GTEx v2 sQTL audit (`0` FOXRED2 sQTLs, confirming eQTL-driven architecture).
   - Live Europe PMC audit confirms `0` published papers linking `FOXRED2` to bromotryptophan, verifying Conjecture #292 as an untested hypothesis; formal 6-BrTrp mediation is marked `NOT_IDENTIFIABLE` without external metabolomics GWAS summary statistics.
3. **Track IV — Conjecture #144 (`HSP70` Hematology, `108JvO`–`108JvR`):**
   - Live GEO header inspection proved `GSE144413` (n=121) is a malaria cohort (`EXCLUDED_PHENOTYPE_MISMATCH_NOT_SCD`), replaced by `GSE139912` (n=33 paired SCD whole blood) and `GSE254951` (n=50 SCD hydroxycarbamide).
   - `GSE117221` (4 DESeq2 contrasts) is quarantined to erythroid progenitors; `GSE38528` (n=27) is quarantined as a microarray (`supports_junction_analysis = False`).
4. **Track V — Conjectures #252 (`PDCD1`) & #112 (Microbial Myosin Mimicry, `108JvS`–`108JvW`):**
   - Live NCBI RefSeq audit revealed **protein-coding `PDCD1` (`GeneID 118970805`)** in Sunda pangolin `Manis javanica` (`GCF_040802235.1`, BUSCO `97.5%`), contradicting a blanket loss claim (`CONFLICTING_ANNOTATIONS`), while `Jaculus jaculus` (`GCF_020740685.1`) lacks RefSeq `PDCD1` annotation (`ANNOTATION_INCOMPLETE`).
   - Conjecture #112 (`108JvW`) performs a strictly published-evidence Europe PMC audit (`126` hits) without generating any novel microbial mimicry sequences.
5. **Track VI — CardioLedger 24-Module Backbone (`108JvX`–`108JvZ`):**
   - Across 543 human LV samples, top pooled REML effects are `CV22_Erythroid_Heme` (*g* = `+1.14`), `CV18_Myocardial_Fibrosis` (*g* = `+1.10`), and `CV24_Cardiac_Remodeling` (*g* = `+0.74`), contrasted with downregulation in `CV07_Cytoskeletal_Integrity` (*g* = `-1.13`) and `CV15_Glutathione_Redox` (*g* = `-0.83`). Conservative HKSJ (`k=3`, `df=2`) keeps pooled BH-FDR >= 0.05 despite strong single-cohort effects.
   - `GSE57338` dispersion audit (`108JvY`) identifies `3/24` modules with Levene variance-shift FDR < 0.05 (led by `CV16_ER_Stress_Quality`, *q* = `2.03e-5`), with `87.5%` sex-direction and `79.2%` age-direction concordance.
   - `GSE157988` NMN RCT is strictly quarantined as skeletal muscle (`direct_cardiac_evidence = False`).
   - `enter_core.leave_one_gene_out_jackknife` (`108JvZ`) preserves sign in `15/24` modules and records 5 structured paradoxes in `PARADOX_LEDGER_108J.tsv`.
6. **Track VII — Translation & Pharmacovigilance (`108JvAA`–`108JvAD`):**
   - ChEMBL mapped `15/25` human single-protein targets (`10` logged as `bot_MISS[UNMAPPED_IN_CHEMBL]`, led by `KCNH2` with `41,078` activities).
   - Open Targets mapped `48/48` targets (`34` SM-tractable, `5` SM-clinical, `39` AB-tractable, `38` PROTAC-tractable).
   - ClinicalTrials.gov v2 indexed `12,417` trials across 8 indications with a mean sampled results-posting rate of `10.7%`.
   - OpenFDA FAERS (`N = 21,054,159` reports) confirmed strong element-wise True-PS myocarditis disproportionality across all 4 immune checkpoint inhibitors (e.g., nivolumab True-PS ROR = `29.86`, 95% CI `27.97–31.88`, `98%` True-PS fraction).
7. **Track VIII — Conjecture #233 Physiological Benchmark & Adjudication (`108JvAE`–`108JvAF`):**
   - Live PhysioNet BIDMC 1.0.0 (`12` participants, `192` non-overlapping 30s windows at `125 Hz`) demonstrates strong ECG–PPG cardiac-band phase locking (mean PLV `0.871` vs time-reversed surrogate `0.760`, exact participant-level sign-flip *p* = `0.001465`) while proving that pooled-window testing inflates effective *n* by `16.0×` (pooled *p* = `2.77e-14` vs participant *p* = `0.00380`).
   - All **36 hypotheses (`H01`–`H36`)** are adjudicated in `FALSIFICATION_LEDGER_108J.json` alongside the `48 × 20` `CARDIOLEDGER_48_TARGETS.tsv`, `108J_DEPENDENCY_GRAPH.graphml`, `MISSINGNESS_LEDGER_108J.json`, `18` 300-DPI figures, and `SHA256_MANIFEST_108J.json`.
