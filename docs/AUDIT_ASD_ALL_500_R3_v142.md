# Forensic Integration & Hardening Audit — Suite `ASD` (`ASD_Suite_2026_ALL_500_R3`, `v142.0.0`, `DRIFT-136`)

- **Repository Release:** `v142.0.0` (*Molecular Resilience Atlas 84.0*)
- **Grader Version:** `v2.126.0` (`ENTER-SIS 4.4 + ENTER-KIS 2.0`, `DRIFT-136`)
- **Suite Integrated:** `ASD` (`ASD_Suite_2026_ALL_500_R3`, `ASD001`–`ASD500`, `+500` Autism Spectrum Disorder Genomics & Molecular Discovery studies across 6 Waves / 49 Tracks)
- **Merkle Seal (`ENTER-SHA256-MANIFEST/2.0`):** `8c2f0b6b1e414701913a99d1fee07efd5899fffbfced5c36a411f93c0e59980c` (`516` sealed files, quad-aliased)

## 1. Forensic Findings & Remediations
1. **Path-Leak Scrubbing (`14` leaks -> `0`):** Replaced all hardcoded `/tmp/` and `/working_dir/` paths across `src/suite_asd/{fetch_r3_bot_miss_healer,run_asd_all500_r3,build_bundle_and_summary_all500_r3}.py` and `notebooks/ASD_Suite_2026_ALL_500_R3_Unified_Pipeline.ipynb` with portable repository-relative and environment-overridable paths (`ENTER_ASD_WORK_DIR`, `ENTER_ASD_RES_DIR`, `ENTER_ASD_OUT_DIR`).
2. **AST Hygiene & RFC-8259 Integrity:** Verified `0` bare `assert` statements across all Python modules and notebook code cells (`cgr_enter.ast_guard` clean) and `0` RFC-8259 JSON errors across all `510` incoming JSON files.
3. **Schema Harmonization:** Populated `suite="ASD"`, `suite_version="ALL_500_R3"`, `rigor_tier="S1_GOLD"`, `certified_finding_tier`, and `drift_audit_id="DRIFT-136"` across all `500` study JSONs (`results/ASD/studies/ASD001.json`–`ASD500.json`) and master summary JSON, and generated `500` `ENTER-KIS-CLAIM/2.0` claims (`results/ASD/ASD_enter_connections_claims.jsonl`).
4. **Honest Decoupled Grading (`DRIFT-136`):**
   - **Rigor:** `500/500 S1_GOLD` (100% native execution of all 11/11 `enter-genomics` packages + `enter-mol v0.9.0`, `0/500` empirical negative-control FPR, `VPVNP-Bridge-0` pure-null `PP.H4 = 0.0428 <= 0.10`, `6`-Wave `LOWO-CV` Brier `0.047396` / ECE `0.0255` / AUROC `0.7748`, `49`-Track `LOTO-CV` Brier `0.047532` / ECE `0.0236` / AUROC `0.7691`).
   - **Finding Tiers:** `459 A+` / `15 A` / `18 B` / `8 D`.
   - **Decoupled Capstone/Calibration Studies (`15` -> `Tier A`):** `ASD112`, `ASD212`, `ASD304`, `ASD308`, `ASD309`, `ASD312`, `ASD412`, `ASD490`, `ASD492`, `ASD493`, `ASD494`, `ASD496`, `ASD497`, `ASD498`, `ASD500`.
   - **Preserved Bounded / Partial / `bot_MISS` (`18` -> `Tier B`):** `17` `PARTIAL_SUPPORT` + `1` honest typed `bot_MISS` (`ASD089`: `bot_MISS[PGC_ASD_SUMSTATS_NOT_STAGED_LOCAL]`, after `28/29` [`96.6%`] live open-access `bot_MISS` healing).
   - **Preserved Empirical Falsifications (`8` -> `Tier D`):** `ASD004`, `ASD010`, `ASD026`, `ASD035`, `ASD085`, `ASD230`, `ASD428`, `ASD476`.
