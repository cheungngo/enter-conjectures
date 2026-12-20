# Programme EC-2026 — Suite `CROSSWALK_ENTERGENO` Audit Report (`v9.0.0`)

## Scope & Provenance
- **Repository**: `cheungngo/enter-conjectures` `v9.0.0` (Molecular Resilience Atlas 9.0)
- **Engine**: `cheungngo/enter-genomics` `v0.6.0` (`ALG-01`–`ALG-10`, `ALG-11` / `ALG-mvldsc-cfa-residual`, `ALG-12` / `ALG-lincs-dual-backfire`)
- **Governance**: `ENTER-SIS 4.2` | `BAR_INCREMENT = 0` | `MISS != 0.0` | `PUBLIC_DATA_ONLY = true` | `CONTROLLED_ACCESS_DATA = false` | strict RFC 8259 JSON (`allow_nan=False`)
- **Non-Destructive Guarantee**: All **146 legacy studies** and all **34 v8 `-entergeno` studies** (`180` prior studies total) remain completely untouched. Suite `CROSSWALK_ENTERGENO` adds **59 new `-entergeno` studies** (37 newly upgraded existing studies + 22 new `EGC-S01`–`EGC-S22` crosswalk studies), bringing the repository total to **239 studies across 10 suites**.

## README Architecture-Table Discrepancies Fixed in `v9.0.0`
1. **Suite `108B`**: Corrected printed count from `15` to **`12`** (`108BvA`–`108BvL`).
2. **Suite `108Cv`**: Corrected printed range/count from `108CvA–108CvN` (`14`) to **`108CvA`–`108CvT` (`20`)**.
3. **Suite `108Dv`**: Corrected printed range/count from `108DvA–108DvW` (`23`) to **`108DvA`–`108DvT` (`20`)** (exact sum: `12 + 20 + 20 + 20 + 20 + 26 + 20 + 8 = 146` legacy studies).

## Algorithm Coverage (`enter-genomics v0.6.0`)
- `ALG-01` (`TabixHttpRangeSlicer`): BGZF+TBI range merging, SHA-256 hashing, typed failure codes, zero fabricated rows.
- `ALG-02` (`BotMissLiftedBridge`): Bidirectional `bot_MISS[...]` <-> `LiftedMissing` conversion forbidding zero-imputation.
- `ALG-03` (`AgeingModuleAnnotationBuilder`): Versioned LDSC `.annot` & MAGMA `.gmt` builder with mandatory `CCT` negative control.
- `ALG-04` (`WakefieldColocDisagreementClassifier`): Wakefield ABF vs `enter-coloc` concordance/tension classifier.
- `ALG-05` (`DonorSafePseudobulkScorer`): `GeneUniverseCertificate`, strict donor pseudobulk (refusing GSM/library fallback), exact sign-flip floor $p_\min = 2/2^n$.
- `ALG-06` (`AtlasEightAxisAdjudicator`): Fail-closed 8-axis adjudication preserving cross-modal tensions (`BAR_INCREMENT = 0`).
- `ALG-07` (`ClockTransportChallengeHarness`): Leakage-free nested-CV + frozen zero-shot external transport evaluator.
- `ALG-08` (`InterventionEquivalenceBattery`): Paired pre/post TOST equivalence battery enforcing `nonsignificance != stability`.
- `ALG-09` (`CrossModalConcordanceMeta`): Shared-feature RNA–protein–DNAm concordance meta-analyzer with BH-FDR and `Lifted` handling.
- `ALG-10` (`PublicOnlyAcquisitionGuard`): Enforces `PUBLIC_DATA_ONLY=true` and blocks dbGaP/controlled/synthetic paths.
- `ALG-11` (`MvLDSCCholeskyCFADecomposer` / `ALG-mvldsc-cfa-residual`): 4-trait standardized-$R_g$ CFA + over-subtraction-guarded Cholesky GWAS-by-Subtraction (`Prop_DP` vs `Prop_DI`, `CFI`, `SRMR`).
- `ALG-12` (`LincsDualBackfireNNLS` / `ALG-lincs-dual-backfire`): Lifted LINCS L1000 BING dual-backfire audit + sign-aware NNLS synergy scorer (`COMPUTATIONAL_SIGNATURE_ONLY`).
