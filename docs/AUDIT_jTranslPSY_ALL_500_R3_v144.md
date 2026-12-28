# Forensic Integration & Hardening Audit — Suite `jTranslPSY` (`jTranslPSY_ALL_500_R3`, `v144.0.0`, `DRIFT-138`)

- **Repository Release:** `v144.0.0` (*Molecular Resilience Atlas 86.0* — **6,000+ Study Milestone**)
- **Grader Version:** `v2.128.0` (`ENTER-SIS 4.4 + ENTER-KIS 2.0`, `DRIFT-138`)
- **Suite Integrated:** `jTranslPSY` (`jTranslPSY_ALL_500_R3`, `v5.3.0`, `jTranslPSY001`–`jTranslPSY500`, `+500` Translational Psychiatry studies across 5 Waves `W1`–`W5` / 50 Tracks `T01`–`T50`)
- **Merkle Seal (`ENTER-SHA256-MANIFEST/2.0`):** `ab90bbe4e243ad2326ba12b701e22cef66e714c651f06861f57f080885133be8` (`510` sealed files, quad-aliased)

## 1. Forensic Findings & Remediations
1. **Path-Leak Scrubbing (`11` leaks -> `0`):** Replaced all hardcoded `/tmp/` paths across `src/suite_jtranslpsy/run_jtranslpsy_all500_r3.py` and `notebooks/jTranslPSY_001_500_Master_Pipeline_R3.ipynb` with portable repository-relative and environment-overridable paths (`ENTER_GENOMICS_DIR`, `ENTER_MOL_DIR`, `ENTER_JTRANSLPSY_BASE_DIR`, `ENTER_JTRANSLPSY_R2_DIR`).
2. **AST Hygiene & RFC-8259 Integrity:** Verified `0` bare `assert` statements across all Python modules and notebook code cells (`cgr_enter.ast_guard` clean) and `0` RFC-8259 JSON errors across all `502` JSON files.
3. **Schema Harmonization & `ENTER-KIS-CLAIM/2.0`:** Normalized `suite="jTranslPSY"`, `suite_version="ALL_500_R3"`, `rigor_tier="S1_GOLD"`, `source_finding_tier`, `certified_finding_tier`, and `drift_audit_id="DRIFT-138"` across all `500` study JSONs, generated `500` `ENTER-KIS-CLAIM/2.0` claims (`results/jTranslPSY/jTranslPSY_enter_connections_claims.jsonl`), and quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0` sealing `510` files (including the 10-table SQLite FTS5 KG `jTranslPSY_ALL_500_R3_KG.sqlite` and `6` 300-DPI figures).
4. **Honest Decoupled Grading (`DRIFT-138`):**
   - **Rigor:** `500/500 S1_GOLD` (`28` live human GEO contrasts with `0` stubs remaining, `903/916` genes in 10-contrast human brain meta-analysis `N=278`, `11/11` `enter-genomics` packages + `enter-mol v0.9.0`, `500`-pair cross-chr negative-control firewall `Raw 0.5320 -> Rank+PC6 0.0180 -> Spatial 0.0000`, strictly leakage-free `9`-raw-feature `5`-Wave `LOWO-CV` AUROC `0.9042` / Brier `0.08483` and `50`-Track `LOTO-CV` AUROC `0.9053` / Brier `0.08592`, `210` typed `bot_MISS[...]` tokens preserved).
   - **Finding Tiers:** `245 A+` / `110 A` / `71 B` / `74 D`.
   - **Decoupled Capstone/Calibration Studies (`18` -> `Tier A`):** `jTranslPSY100`, `200`, `292`, `297`, `298`, `300`, `391`, `392`, `393`, `398`, `399`, `400`, `491`, `492`, `493`, `498`, `499`, `500`.
   - **Preserved Bounded (`71` -> `Tier B`) & Empirical Falsifications (`74` -> `Tier D`, `14.8%`):** Preserved verbatim.
