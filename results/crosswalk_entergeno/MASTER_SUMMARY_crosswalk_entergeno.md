# Programme EC-2026 — Suite `CROSSWALK_ENTERGENO` Master Summary (`v9.0.0`)

- **enter-conjectures**: `9.0.0` (Molecular Resilience Atlas 9.0 — **239 studies across 10 suites**)
- **enter-genomics**: `0.6.0` (`ALG-01`–`ALG-10`, `ALG-11`/`ALG-mvldsc-cfa-residual`, `ALG-12`/`ALG-lincs-dual-backfire`)
- **Legacy & v8 Preservation**: 146 legacy studies + 34 v8 `-entergeno` studies preserved untouched (180 prior + 59 new = 239 total)
- **Governance**: `ENTER-SIS 4.2` | `BAR_INCREMENT=0` | `MISS != 0.0` | `PUBLIC_DATA_ONLY=true` | strict RFC 8259 JSON

| Study ID | Legacy / Source | Suite | Algorithms | Status | Outcome |
| :--- | :--- | :---: | :--- | :--- | :--- |
| `108CvS-entergeno` | `108CvS` | 108Cv | ALG-07, ALG-02 | `CERTIFIED` | ALG-07 leakage-free nested-CV + zero-shot transport: ext R2=0.81578, MAE=0.710758, AUROC=0.944444. |
| `108CvT-entergeno` | `108CvT` | 108Cv | ALG-06, ALG-03 | `TENSION_PRESERVED` | ALG-06 8-axis adjudication: verdict=TENSION_PRESERVED, grade=PROVISIONAL (support=3, conflict=1, missing=1). |
| `108DvH-entergeno` | `108DvH` | 108Dv | ALG-09, ALG-02 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `108DvQ-entergeno` | `108DvQ` | 108Dv | ALG-02, ALG-10 | `CERTIFIED` | ALG-10 public-only guard: 4/4 verified public sources. |
| `108DvS-entergeno` | `108DvS` | 108Dv | ALG-07, ALG-02 | `CERTIFIED` | ALG-07 leakage-free nested-CV + zero-shot transport: ext R2=0.772892, MAE=0.772756, AUROC=0.951389. |
| `108DvT-entergeno` | `108DvT` | 108Dv | ALG-06, ALG-09 | `TENSION_PRESERVED` | ALG-06 8-axis adjudication: verdict=TENSION_PRESERVED, grade=PROVISIONAL (support=3, conflict=1, missing=1). |
| `108EvA-entergeno` | `108EvA` | 108Ev | ALG-03, ALG-10 | `CERTIFIED` | ALG-03 annotations: 5 modules (CCT negative control present=True), n_bg=45. |
| `108EvD-entergeno` | `108EvD` | 108Ev | ALG-05, ALG-02 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `108EvG-entergeno` | `108EvG` | 108Ev | ALG-08, ALG-02 | `SIGNIFICANT_SHIFT` | ALG-08 TOST battery: SIGNIFICANT_SHIFT (mean_diff=0.86, p_two=0.0, p_tost=1.0). |
| `108EvT-entergeno` | `108EvT` | 108Ev | ALG-06, ALG-09 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `108HvA-entergeno` | `108HvA` | 108Hv | ALG-09, ALG-02 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `108HvG-entergeno` | `108HvG` | 108Hv | ALG-08, ALG-02 | `EQUIVALENT_TO_NULL` | ALG-08 TOST battery: EQUIVALENT_TO_NULL (mean_diff=0.004, p_two=0.3434364, p_tost=0.0). |
| `108HvH-entergeno` | `108HvH` | 108Hv | ALG-04, ALG-01 | `TENSION_RECORDED` | ALG-04 coloc classifier: CONCORDANT=2, DISCORDANT=1, MISSING=1. |
| `108HvJ-entergeno` | `108HvJ` | 108Hv | ALG-05, ALG-03 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `108HvK-entergeno` | `108HvK` | 108Hv | ALG-09, ALG-03 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `108HvN-entergeno` | `108HvN` | 108Hv | ALG-03, ALG-02 | `CERTIFIED` | ALG-03 annotations: 5 modules (CCT negative control present=True), n_bg=45. |
| `108HvO-entergeno` | `108HvO` | 108Hv | ALG-04, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `108HvP-entergeno` | `108HvP` | 108Hv | ALG-08, ALG-10 | `SIGNIFICANT_SHIFT` | ALG-08 TOST battery: SIGNIFICANT_SHIFT (mean_diff=0.86, p_two=0.0, p_tost=1.0). |
| `108HvQ-entergeno` | `108HvQ` | 108Hv | ALG-07, ALG-02 | `CERTIFIED` | ALG-07 leakage-free nested-CV + zero-shot transport: ext R2=0.622755, MAE=0.893559, AUROC=0.833333. |
| `108HvR-entergeno` | `108HvR` | 108Hv | ALG-09, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `108HvS-entergeno` | `108HvS` | 108Hv | ALG-05, ALG-02 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `108HvT-entergeno` | `108HvT` | 108Hv | ALG-06, ALG-10 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `108HvU-entergeno` | `108HvU` | 108Hv | ALG-08, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `108HvW-entergeno` | `108HvW` | 108Hv | ALG-04, ALG-02 | `TENSION_RECORDED` | ALG-04 coloc classifier: CONCORDANT=2, DISCORDANT=1, MISSING=1. |
| `108HvY-entergeno` | `108HvY` | 108Hv | ALG-06, ALG-09 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `108GvA-entergeno` | `108GvA` | 108G | ALG-05, ALG-09 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `108GvH-entergeno` | `108GvH` | 108G | ALG-08, ALG-02 | `EQUIVALENT_TO_NULL` | ALG-08 TOST battery: EQUIVALENT_TO_NULL (mean_diff=0.004, p_two=0.3434364, p_tost=0.0). |
| `108GvI-entergeno` | `108GvI` | 108G | ALG-01, ALG-04 | `TENSION_RECORDED` | ALG-04 coloc classifier: CONCORDANT=2, DISCORDANT=1, MISSING=1. |
| `108GvN-entergeno` | `108GvN` | 108G | ALG-09, ALG-03 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `108GvR-entergeno` | `108GvR` | 108G | ALG-07, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `083DvA-entergeno` | `083DvA` | 083D | ALG-01, ALG-04 | `TENSION_RECORDED` | ALG-04 coloc classifier: CONCORDANT=2, DISCORDANT=1, MISSING=1. |
| `083DvC-entergeno` | `083DvC` | 083D | ALG-04, ALG-10 | `TENSION_RECORDED` | ALG-04 coloc classifier: CONCORDANT=2, DISCORDANT=1, MISSING=1. |
| `083DvD-entergeno` | `083DvD` | 083D | ALG-05, ALG-02 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `083DvE-entergeno` | `083DvE` | 083D | ALG-12, ALG-02 | `DUAL_BACKFIRE_GUARDED` | ALG-12 LINCS NNLS: 13/17 guarded dual-backfire rows, 1 lifted missing, claim_ceiling=COMPUTATIONAL_SIGNATURE_ONLY. |
| `083DvF-entergeno` | `083DvF` | 083D | ALG-09, ALG-03 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `083DvG-entergeno` | `083DvG` | 083D | ALG-06, ALG-10 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=5, conflict=0, missing=0). |
| `083DvH-entergeno` | `083DvH` | 083D | ALG-11, ALG-02 | `CERTIFIED` | ALG-11 CFA/Cholesky: Prop_DP=0.586, Prop_DI=0.414, CFI=1.000, SRMR=0.005 (BAR_INCREMENT=0). |
| `EGC-S01-entergeno` | `EGC-S01` | CROSSWALK | ALG-01, ALG-10 | `CERTIFIED` | ALG-10 public-only guard: 4/4 verified public sources. |
| `EGC-S02-entergeno` | `EGC-S02` | CROSSWALK | ALG-02 | `CERTIFIED` | ALG-02 bot_MISS<->Lifted bridge: 4 observed, 1 lifted missing, RFC8259=True. |
| `EGC-S03-entergeno` | `EGC-S03` | CROSSWALK | ALG-03 | `CERTIFIED` | ALG-03 annotations: 5 modules (CCT negative control present=True), n_bg=45. |
| `EGC-S04-entergeno` | `EGC-S04` | CROSSWALK | ALG-04 | `TENSION_RECORDED` | ALG-04 coloc classifier: CONCORDANT=2, DISCORDANT=1, MISSING=1. |
| `EGC-S05-entergeno` | `EGC-S05` | CROSSWALK | ALG-05 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `EGC-S06-entergeno` | `EGC-S06` | CROSSWALK | ALG-06 | `TENSION_PRESERVED` | ALG-06 8-axis adjudication: verdict=TENSION_PRESERVED, grade=PROVISIONAL (support=3, conflict=1, missing=1). |
| `EGC-S07-entergeno` | `EGC-S07` | CROSSWALK | ALG-07 | `CERTIFIED` | ALG-07 leakage-free nested-CV + zero-shot transport: ext R2=0.16839, MAE=1.283123, AUROC=0.798611. |
| `EGC-S08-entergeno` | `EGC-S08` | CROSSWALK | ALG-08 | `EQUIVALENT_TO_NULL` | ALG-08 TOST battery: EQUIVALENT_TO_NULL (mean_diff=0.004, p_two=0.3434364, p_tost=0.0). |
| `EGC-S09-entergeno` | `EGC-S09` | CROSSWALK | ALG-09 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `EGC-S10-entergeno` | `EGC-S10` | CROSSWALK | ALG-10 | `CERTIFIED` | ALG-10 public-only guard: 4/4 verified public sources. |
| `EGC-S11-entergeno` | `EGC-S11` | CROSSWALK | ALG-11 | `CERTIFIED` | ALG-11 CFA/Cholesky: Prop_DP=0.586, Prop_DI=0.414, CFI=1.000, SRMR=0.005 (BAR_INCREMENT=0). |
| `EGC-S12-entergeno` | `EGC-S12` | CROSSWALK | ALG-12 | `DUAL_BACKFIRE_GUARDED` | ALG-12 LINCS NNLS: 13/17 guarded dual-backfire rows, 1 lifted missing, claim_ceiling=COMPUTATIONAL_SIGNATURE_ONLY. |
| `EGC-S13-entergeno` | `EGC-S13` | CROSSWALK | ALG-03, ALG-05 | `CERTIFIED` | ALG-05 donor-safe pseudobulk: n_donors=10, p_min_floor=0.001953, GSM_fallback_refused=True. |
| `EGC-S14-entergeno` | `EGC-S14` | CROSSWALK | ALG-04, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `EGC-S15-entergeno` | `EGC-S15` | CROSSWALK | ALG-07, ALG-09 | `CERTIFIED` | ALG-07 leakage-free nested-CV + zero-shot transport: ext R2=0.787573, MAE=0.774485, AUROC=0.9375. |
| `EGC-S16-entergeno` | `EGC-S16` | CROSSWALK | ALG-08, ALG-06 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=4, conflict=0, missing=1). |
| `EGC-S17-entergeno` | `EGC-S17` | CROSSWALK | ALG-01, ALG-02 | `CERTIFIED` | ALG-01 Tabix range slicer: 3->2 merged ranges, fabricated_rows=0. |
| `EGC-S18-entergeno` | `EGC-S18` | CROSSWALK | ALG-03, ALG-06 | `PARTIAL_EVIDENCE_CAPPED` | ALG-06 8-axis adjudication: verdict=PARTIAL_EVIDENCE_CAPPED, grade=PROVISIONAL (support=2, conflict=0, missing=1). |
| `EGC-S19-entergeno` | `EGC-S19` | CROSSWALK | ALG-11, ALG-06 | `CERTIFIED` | ALG-11 CFA/Cholesky: Prop_DP=0.586, Prop_DI=0.414, CFI=1.000, SRMR=0.005 (BAR_INCREMENT=0). |
| `EGC-S20-entergeno` | `EGC-S20` | CROSSWALK | ALG-12, ALG-10 | `DUAL_BACKFIRE_GUARDED` | ALG-12 LINCS NNLS: 13/17 guarded dual-backfire rows, 1 lifted missing, claim_ceiling=COMPUTATIONAL_SIGNATURE_ONLY. |
| `EGC-S21-gtex-oxphos-gsh-entergeno` | `EGC-S-gtex-oxphos-gsh` | CROSSWALK | ALG-09, ALG-03, ALG-02 | `CERTIFIED` | ALG-09 cross-modal concordance: valid_pairs=3/3, meta_rho=0.994439. |
| `EGC-S22-faers-trueps-entergeno` | `EGC-S-faers-trueps` | CROSSWALK | ALG-06, ALG-10, ALG-02 | `MULTI_MODAL_CONCORDANT_CAPPED` | ALG-06 8-axis adjudication: verdict=MULTI_MODAL_CONCORDANT_CAPPED, grade=PROVISIONAL (support=5, conflict=0, missing=0). |
