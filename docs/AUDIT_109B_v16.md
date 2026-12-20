# Forensic Audit & Pipeline Upgrade Report — Suite `109B` (`v16.0.0`)

**Suite:** `109B` (`109BvA`–`109BvL`, 12 Comparative Cancer Genomics, HIV Host Immunogenomics & Molecular Resilience studies across 4 tracks)  
**Target Release:** `cheungngo/enter-conjectures` `v16.0.0` (Molecular Resilience Atlas 16.0 — **371 studies across 17 suites**)  
**Governance:** `ENTER-SIS 4.2` (18/18 ledgers `L01`–`L18` PASS, `PUBLIC_DATA_ONLY=true`, `BAR_INCREMENT=0`, 15 typed `bot_MISS` witnesses with `zero_imputed=false`, strict RFC 8259 JSON, 35 SHA-256 verified files)

## Forensic Audit & Five Upgrades (`B1`–`B5`)

| Fix ID | Target | Issue Identified in Attached `Programme_109B_Results_v2.0.zip` | `v16.0.0` Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **B1** | `109B_MASTER_SUMMARY.json` & `109B_run_suite.py` | Key mismatch (`ledger_summary` vs `ledgers_L01_L18`, `figures` vs `figures_300dpi`, `primary_verdict` vs `outcome_class`/`evidence_grade`) left `ledger_summary={}`, `figures=[]`, and empty `primary_verdict=""` for all 12 studies. | Repaired summary builder in `studies/109B_run_suite.py`, populated `109B_MASTER_SUMMARY.json` (18/18 PASS ledgers, 6 figures, all 12 study verdicts/grades), and resealed `SHA256_MANIFEST_109B.json` (35 files). |
| **B2** | `src/enter_conjectures/suite_109b/` | Top-level `suite_109b` imports, unused `enter_mr`/`enter_spatial` imports in `core_109b.py`, and `Paths109B.discover()` unconditionally creating `manifests/` on read-only imports. | Packaged cleanly under `src/enter_conjectures/suite_109b/` (6 AST-verified modules) with relative imports, pruned unused imports, and repo-aware `Paths109B.discover(root=None, create_dirs=True)`. |
| **B3** | `tests/test_suite_109b.py` | Bare `assert` statements silently stripped under `python3 -O`; lacked full 14-CSV parseability and `109B_MASTER_SUMMARY.json` non-empty checks. | Rewrote all 8 tests using explicit `pytest.fail(...)`, strict RFC 8259 parsing, `B1` master summary assertions, and 14-CSV verification (verified under both `python3` and `python3 -O`). |
| **B4** | `notebooks/Programme_109B_12Studies.ipynb` | Attached notebook hardcoded `/content/drive` & `MyDrive` in Cell 01, used bare `assert`s in Cells 03 & 05, unguarded `display()` in Cells 06 & 07, and 140 KB inline file-writing boilerplate. | Delivered portable, AST-verified `notebooks/Programme_109B_12Studies.ipynb` importing `enter_conjectures.suite_109b` with env-configurable Colab mount, guarded `display()`, and `RuntimeError` verification gates. |
| **B5** | Repo Integration, CLI & `v16.0.0` Sync | Standalone archive lacked `summary`/`verify` CLI modes, `docs/` archiving, and `enter-conjectures` `v16.0.0` metadata/lockfile sync. | Built unified `studies/109B_run_suite.py` (`summary`/`verify`/`run`), archived `docs/Programme_109B_Master_Summary.md`, added `TestSuite109Bv16`, synced `v16.0.0` (371 studies across 17 suites), and verified dual-mode `pytest`. |
