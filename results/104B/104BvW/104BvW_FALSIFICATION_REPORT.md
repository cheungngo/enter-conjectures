# 104BvW — Falsification, Negative Controls & External Validation Report

## Matched Random Gene-Set Null Tests (1,000 Expression-Matched Draws)

| Cohort | Compartment | Observed Core4 g | Null Mean g | Null 95% Interval | Empirical Two-Sided p | Survives Null |
|---|---|---:|---:|---|---:|---|
| GSE98793 | WHOLE_BLOOD | -0.015 | 0.037 | [-0.333, 0.373] | 0.9411 | False |
| GSE39653 | PBMC | -0.155 | -0.008 | [-0.678, 0.655] | 0.6384 | False |
| GSE19738 | WHOLE_BLOOD | -0.147 | 0.008 | [-0.448, 0.441] | 0.4825 | False |

## Key Falsification Verdicts
- **Core 4-gene specificity vs broad MitoCarta translation**: In whole-blood MDD cohorts, the frozen 4-gene core (`MRPL34`, `MRPS27`, `MRPL15`, `LARS2`) does not outperform expression-matched 4-gene random nulls on its own, whereas the broader 155-gene MitoCarta mitochondrial translation module shows consistent whole-blood suppression (`I² = 0%`).
- **Compartment quarantine**: PBMC and Whole Blood exhibit opposite/heterogeneous directions (`I² = 86.6%` in PBMC), falsifying any unstratified peripheral blood pooling.
- **Pharmacological proxy removal (`104BvR`)**: Removing indirect analogies (resveratrol, riluzole, galantamine, mifepristone, OEA, NMN) leaves zero direct human Maca transcriptomic datasets (`bot_MISS[DIRECT_HUMAN_MACA_TRANSCRIPTOMICS_NOT_IDENTIFIED]`).
