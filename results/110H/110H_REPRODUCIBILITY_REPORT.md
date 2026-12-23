# Suite 110H (110H-R1) Reproducibility & Provenance Report

- **Programme**: EC-2026
- **Governance**: ENTER-SIS-4.4 (`BAR_INCREMENT = 0`)
- **Completed Studies**: 36 / 36
- **Mean Axis A (Execution Rigor)**: 93.69 / 100
- **Evidence Atlas**: 50 targets × 28 dimensions = 1400 typed cells (171 observed, 1229 explicitly typed missing, 0 missing-as-zero)
- **Strict RFC-8259 JSON**: Enforced via `allow_nan=False` across all study envelopes and ledgers.
- **Dual-Mode Invariants**: All invariants enforced via runtime `require()` (active under `python3 -O`).
- **Colab Heavy Staging**: Multi-GB Tier 2–4 archives (`GSE219280_RAW.tar`, `GSE219279_RAW.tar`, Ruf Zenodo, `GSE288365`, `GSE239901`, `GSE244263`, `GSE268995`, eQTL R8 dense SNP tracks) staged cleanly in `/tmp/110h_heavy` in the accompanying Colab notebook with non-destructive timestamped Google Drive sync.
