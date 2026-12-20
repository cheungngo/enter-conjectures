# AUDIT_083E_v2_to_v3.md — Programme 083E v3.0 (ENTER-SIS 4.0 Evidence-Resolved Edition)

Generated UTC: 2026-12-20T11:24:35.707749Z  
Governance: `BAR_INCREMENT = 0` | `PUBLIC_DATA_ONLY = True` | Adversarial Suite: `0/25 PASS` (standard & `python3 -O`)

## Headline v2 → v3 Scientific & Methodological Deltas
1. **083EvG (A10 + A11 — Conclusion-Changing Fix)**:
   - Eliminated 75-gene pseudoreplication: Pancreatic Islet `SenMayo_Authentic` shifted from false-positive `FDR = 0.0203` to paired-batch `batch_p = 0.2439, bh_fdr_batch_level = 0.7759` (`0` FDR-significant pathways across all 6 tissues; `n = 2` paired batches `EX2`/`EX3` has exact sign-flip floor `P >= 0.50`).
   - Added Cross-Batch Independent-Reference Reversal (`EX2 High_vs_Low -> EX3 Drug_vs_High` and `EX3 -> EX2`), exposing massive shared-reference coupling inflation: Liver Semaglutide collapsed from `+0.5657` to `+0.1472` (`+0.4185` inflation), Gut `+0.4910 -> +0.0903`, Adipocyte `+0.4178 -> +0.0021`, Skeletal Myoblast `+0.3284 -> -0.0413`, Pancreatic Islet `+0.2067 -> +0.0142`, Midbrain Metformin `+0.3492 -> -0.3414`.
2. **083EvI (A13 + A14 — Major Empirical Unblock)**:
   - Fixed Matrix Market sibling file matcher (`Path(n).name.lower()` so `filtered_feature_bc_matrix` parent folder no longer hijacked `features.tsv.gz`), composite `(sample_id, barcode)` matching, spatial `tissue_positions_list.csv(.gz)` loading, and `NON-AD`/Control diagnosis parsing (`category`/`stage`).
   - Result jumped from `6/12 PASS (0 slices loaded)` to **`12/12 PASS (5/5 calibration clean, 6/6 Visium slices, 25,293 spots, 3 AD vs 3 Control donors)`**!
   - Removed circular `"NMNAT2": 8.03` from default polygenic weights.
3. **083EvF (A08 + A09 — Standardized Equivalence & Live EvE Bridge)**:
   - Recalibrated TOST (`±0.50 g`, `±0.80 g`) and 90% CIs onto the exact same standardized Hedges' `g` scale as `MDE80 = 1.23 g`: `23/28` module×state pairs are `INCONCLUSIVE_UNDERPOWERED_FOR_0.80_G` (`5/28` `EQUIVALENT_WITHIN_0.80_G`, `0/28` `±0.50 g`).
   - Imported 11 real empirical GTEx v8 muscle slopes from `083EvE v3.0` (`Basal empirical_reversal_cosine = -0.6411`, `Insulin = +0.0763`).
4. **083EvD (A07 — Claim Ceiling & Confounding Atlas)**:
   - Capped bulk marker-adjusted persistence at `COMPOSITION_ADJUSTED_BULK_ASSOCIATION` (not `CELL_INTRINSIC`), bumped donor bootstrap to 200 replicates, and emitted `083EvD_v3_confounding_atlas.csv` identifying 2 sign reversals (`Cystine_Transport`, `NRF2_Response`).
5. **083EvK (A16 + A17 — Clinical Safety Role Attribution)**:
   - Corrected OpenFDA `drugcharacterization` mapping to official schema (`1 = Suspect`, `2 = Concomitant`, `3 = Interacting`), renamed `OPENFDA_TRUE_PS` → `OPENFDA_ELEMENTWISE_SUSPECT`, and updated unit test T3.
6. **083EvA, 083EvB, 083EvC, 083EvH, 083EvJ, 083EvL (A01–A06, A12, A15, A18–A27)**:
   - Reconciled `rs12705390` GRCh37 = `106,410,777` (A01) and `CCDC71L` = `ENSG00000253276` (A02) against Ensembl REST.
   - Blocked pathway-dominance verdicts in `083EvB` when `0/12` MVMR models succeed (`SUPPORTED_7Q22_VASCULAR_ASSOCIATION_MEDIATION_UNRESOLVED`, A03), renamed `relative_max_z2_signal_share_pct` (A04), and removed NNLS `else 0.0` imputation (A05).
   - Mapped retired eQTL Catalogue REST API HTTP 410 to `BOT_MISS_QTL_API_RETIRED` / `RETRIEVAL_FAILED` (A06, A15).
   - Removed constant-unit LD-score fallback in `083EvL` (`BOT_MISS_EMPIRICAL_LD_SCORES_REQUIRED`, A18), fixed true column-major `vech()` (A20), relabeled internal tests `INTERNAL_ANALYTICAL_TEST_ONLY` (A19), and fixed empty `.dropna().all()`.
   - Converted **161** bare `assert` statements to optimization-safe `_check_cond()` across all 12 scripts (A27).
   - Fixed SHA-256 manifest artifact ordering & excluded generated outputs from input manifests (A22).
   - Isolated notebook cell namespaces in `083EvA_vL_v3.ipynb` (A24).
