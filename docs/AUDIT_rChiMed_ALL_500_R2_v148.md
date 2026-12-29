# Forensic Audit — Suite rChiMed (`rChiMed_ALL_500_R2`, v2.0.0 -> `enter-conjectures v148.0.0`, `DRIFT-142`)

## Scope & Milestone
- **Suite:** `rChiMed` (`rChiMed001`–`rChiMed500`, `+500` Traditional Chinese Medicine, Ethnopharmacology & Molecular Resilience studies across Waves `W1`–`W5`, `50` Tracks `T01`–`T50`, `300` Bioinfo/Genomics + `200` Drug/Molecular Discovery).
- **Repository Milestone:** Advances `cheungngo/enter-conjectures` from `v147.0.0` (`7,062` studies / `148` suites) to **`v148.0.0` (`7,562` studies / `149` suites — 7,500+ Study Milestone)**, *Molecular Resilience Atlas 90.0*, `enter-conjectures-grader v2.132.0`.

## Forensic Defects Identified & Remediated (`DRIFT-142`)
1. **Production Bare `assert` Statements Hardened (`KIS-26`):** Replaced `2` bare `assert` statements in `src/suite_rchimed/prepare_all500_r2_data.py` (L116, L153) with explicit `if ...: raise RuntimeError(...)` guards.
2. **Hardcoded `/tmp/` Path Leaks Scrubbed:** Scrubbed all `49` `/tmp/` path leaks across `src/suite_rchimed/` (`41` in `prepare_all500_r2_data.py`, `3` in `run_rchimed_all_500_r2.py`, `2` in `build_all500_r2_deliverables.py`), `notebooks/rChiMed_ALL_500_R2_Unified_Pipeline.ipynb` (`1`), and tests (`2`), replacing them with portable repo-relative / env-overridable paths.
3. **Strict RFC-8259 Verification:** Verified `0` `NaN`/`Infinity` tokens across all `500` per-study JSONs, `46` data files, summary JSON, and notebook.
4. **ENTER-SIS 4.4 Capstone / Calibration Decoupling (`DRIFT-142`):** Decoupled `17` CV-calibration / pytest / AST-guard / KG / Merkle / SEP-ledger / governance-capstone studies from self-graded `Tier A+` to `Tier A` (`rChiMed099, rChiMed100, rChiMed149, rChiMed199, rChiMed249, rChiMed298, rChiMed299, rChiMed349, rChiMed398, rChiMed399, rChiMed491, rChiMed492, rChiMed495, rChiMed496, rChiMed497, rChiMed498, rChiMed499`), shifting raw tiers (`{'A': 25, 'A+': 421, 'D': 54}`) to certified tiers (`{'A': 42, 'A+': 404, 'D': 54}`) while preserving all `54` honest `Tier D` falsifications (`10.8%`) and `500/500 S1_GOLD` rigor.
5. **ENTER-KIS-CLAIM/2.0 & Quad-Alias Merkle Seal:** Generated `500` `ENTER-KIS-CLAIM/2.0` claims (`results/rChiMed/rChiMed_enter_connections_claims.jsonl`) and quad-alias SHA-256 Merkle manifests (`555` sealed files, Merkle root `e9ca115aedf4c22ff4d7c3531d1f601f8259881823b3df5cf88d441768517c5e`).

## Key Scientific Verification Highlights
- **Uniform 12-Package Stack (`11/11 enter-genomics` + `enter-mol v0.9.0`):** `0` `cgr_enter.ast_guard` violations, `BAR_INCREMENT = 0`, `51` sealed live public datasets.
- **7 Live Human GEO Cohorts + 54-Tissue GTEx v8 (`102` genes) & Variant-Aligned Coloc/MR (`9` loci):** `FAAH` `PP.H4 = 0.95671` (`62` variants), `NFKB1` `PP.H3 = 0.98736` (`82` variants), `SRL` `PP.H3 = 0.98191` (`41` variants); `500`-pair cross-chr null firewall `Raw 0.46 -> Perm BH-FDR 0.0` (CLOSED); `18` PGS Catalog portability audits (median `99.55%` EUR, stacking condition number `3.0`).
- **`enter-mol v0.9.0` Lambda-6 & `B3DB` (`7,807` Compounds) Audit:** `9/9` contracts PASS, `SO(3)` force equivariance PASS, `0` universal counterexamples, `B3DB` nested Pythagorean MRD `deficit = 0.0`, `SIE B2^2 = 0.21323`.
- **Triple Zero-Leakage CV & 8-Table SQLite FTS5 KG:** `5`-Wave `LOWO-CV` AUROC `0.9878` / Brier `0.03222`, `50`-Track `LOTO-CV` AUROC `0.9910` / Brier `0.01634`, `2`-Domain `LODO-CV` AUROC `0.9785` / Brier `0.04341` (all `90.0%` Mondrian split-conformal coverage PASS); SQLite FTS5 KG (`500` studies, `20` bridges, `53` hypotheses, `160` tensions, `1,753` edges).
