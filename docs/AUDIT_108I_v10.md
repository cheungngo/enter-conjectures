# Programme EC-2026 — Suite `108I` Forensic Audit & Upgrade Report (`v10.0.0`)

## Summary
- **Repository**: `cheungngo/enter-conjectures` **`v10.0.0`** (Molecular Resilience Atlas 10.0 — **259 studies across 11 suites**)
- **Suite Incorporated**: **`108I`** (`108IvA`–`108IvT`, 20 empirical studies across 6 axes, 6 300-DPI figures, 19 tables, 16 explicit `bot_MISS` boundaries)
- **Prior Studies Preserved Untouched**: 239 (`146` legacy + `34` v8 `-entergeno` + `59` v9 crosswalk `-entergeno`)

## Forensic Upgrades Applied (`I1`–`I5`)
| Fix ID | Target | Issue Identified in Raw Archive | v10.0.0 Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **I1** | `108IvG` (`axis3_causal_genetics.py`, CSV, JSON, `Fig3`) | `108GvE`/`108GvF` use `coloc_PP_H3_1e5`/`H4_1e5` (not `coloc_PP_H3`/`H4`), and `anderson_rubin_test` expects 1-D `np.ndarray` inputs, leaving all 170 `coloc_PP_H3`, `coloc_PP_H4`, and `enter_mr_ar_p` values `NaN` (`n_pph3_traps_flagged=0`). | Populated **170/170** coloc rows and **170/170** live Anderson–Rubin p-values, flagging **3** true `PP_H3 >= 0.50` LD-bystander traps and regenerating `Fig3_108IvG_enterMR_PPH3_Triage.png`. |
| **I2** | `108IvH` (`axis3_causal_genetics.py`, CSV, JSON) | Looked up missing `grade`/`priority_score` columns instead of `grade_108G`/`grade_108F` in `108GvT_Target_Prioritization_v4.csv`, leaving all 25 rows `NaN`. | Live-populated all **25/25** `atlas_v6_grade`, `priority_score_v6`, `best_cisMR_fdr`, and `max_coloc_PP_H4` fields. |
| **I3** | `108IvL` (`108IvL_tissue_to_blood_proteome_bridge.csv`) | Inherited 2 all-`NaN` columns (['muscle_rna_GSE164471_r', 'muscle_rna_p']) from `108GvP`. | Dropped dead all-`NaN` columns and added explicit `muscle_rna_GSE164471_status = "bot_MISS[not_assayed_in_108GvP]"` (`MISS != 0.0`). |
| **I4** | `suite_108i/`, `108I_run_suite.py`, `Programme_108I_20Studies.ipynb` | Package sat outside `src/enter_conjectures/`; Cell 02 hardcoded `/content/drive` and `/tmp/`; `108IvT` stopped at 166 studies. | Packaged under `src/enter_conjectures/suite_108i/`, moved CLI to `studies/108I_run_suite.py`, scrubbed hardcoded paths in notebook (AST-verified), and synced `v10.0.0` (`259` studies across 11 suites). |
| **I5** | `SHA256_MANIFEST_108I.json` & `pytest` | Raw manifest predated `I1`–`I4` upgrades. | Recomputed SHA-256 over all files in `results/108I/` and verified both `tests/test_suite_108i.py` and `tests/test_enter_conjectures.py` (`TestSuite108Iv10`). |
