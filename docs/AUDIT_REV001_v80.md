# Audit Report — Series `REV001` (`v80.0.0` Incorporation)

- **Repository Release**: `cheungngo/enter-conjectures v80.0.0`
- **Series / Suite**: `REV001` (`v1.0.0`, `12` live studies `REV001vA`–`REV001vL` matching `NOC-H01`–`NOC-H12` across 4 pillars)
- **Originating Benchmark**: Pengbo Zhao & Huixia Lu (Dali University), *"From gene-level agreement to pathway-level uncertainty: context-dependent transcriptional responses to N-nitroso compounds"* (`LDCT-2026-1391_Proof_hi.pdf`)
- **Governance Standard**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, strict RFC-8259 JSON `allow_nan=False`)
- **Grader Release**: `enter-conjectures-grader v2.64.0` (`DRIFT-74`)

## Hardening & Audit Checks
1. **Path Portability & Lazy Directory Creation**: Installed `src/enter_conjectures/suite_rev001/` (`step1_parsers.py`, `step2_stats_engine.py`, `step3_run_all_pillars.py`), replaced all hardcoded `/tmp/noc_data/`, `/content/`, and `/working_dir/` paths with `EC2026_REV001_DATA_DIR` / `EC2026_REV001_OUT_DIR` / `tempfile.gettempdir()`, wrapped import-time `mkdir` in lazy `ensure_dirs()`, and AST-verified `0` bare asserts and `0` forbidden paths across both `src/` and `notebooks/Programme_REV001_NOC_6Dataset_Toxicogenomics.ipynb`.
2. **Per-Study Materialization & Dual-Schema Manifest**: Materialized all `12` structured per-study JSON ledgers (`REV001vA`–`REV001vL`) from `master_results_enter_sis44.json` and `pillar4_12_hypotheses_falsification_audit.csv`, verified all `17` live CSV tables and `5` 300-DPI PNG figures, and generated dual-schema `ENTER-SHA256-MANIFEST/2.0` (`files`, `entries`, `sha256`).
3. **Explicit `bot_MISS` Quarantine**: Preserved strict typed missingness for unassayed `GSE118799` Affymetrix `NNK` (`bot_MISS[GSE118799_AFFY_NNK_NOT_PROFILED]`) and upstream-unavailable Open TG-GATEs Rat Liver *in vivo* NDEA (`bot_MISS[OPEN_TGGATES_RAT_LIVER_INVIVO_PENDING_EXTERNAL]`) with zero coercion to `0.0`.
