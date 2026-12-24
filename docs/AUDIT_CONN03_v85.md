# Forensic Audit & Upgrade Report — Suite CONN03 (`CONN03-R1`, v1.0.0) in `enter-conjectures` v85.0.0

- **Repository Release:** `v85.0.0` (`enter-conjectures-grader v2.69.0`, `DRIFT-79`, `enter-connections v1.0.0`)
- **Suite Scope:** 9 live public-data studies (`CONN03v0` + `CONN03vA`–`CONN03vH`) adjudicating `enter-connections` `BRIDGE-011` (`CD40` across 9 suites: `084E`, `086S`, `087G`, `091L`, `094I`, `106B`, `111D`, `113A`, `113C`).
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY=True`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`, zero bare asserts).

## Findings & Remediations Applied

1. **Hardcoded Temporary/Colab Paths in Stage Scripts & Notebook (`DRIFT-79`):**
   - *Finding:* Attached `Programme_CONN03_9Studies.ipynb` cells 1, 2, 4, 6, 8, and 9 referenced hardcoded `/tmp/conn03_cache`, `/tmp/conn01_cache`, `/tmp/conn03_results`, `/tmp/enter-genomics`, and `/content/drive/MyDrive/...` paths, and `test_suite_conn03.py` referenced `/tmp/` and `/working_dir/` paths.
   - *Remediation:* Extracted and hardened all three stage modules into `src/enter_conjectures/suite_conn03/` (`stage1_cd40_gtex_bryois.py`, `stage2_visium_pd_aorta.py`, `stage3_dnam_safety_kg.py`) with env-configurable `EC2026_CONN03_*` / `tempfile.gettempdir()` defaults, `main()` guards (zero import-time side effects), zero bare asserts, and zero forbidden path literals. Scrubbed `notebooks/Programme_CONN03_9Studies.ipynb` and rewrote `tests/test_suite_conn03.py` to resolve repository-relative paths cleanly in dual-mode `pytest`.
2. **Google Search Redirect URLs in Master Summary:**
   - *Finding:* Section 4 of the attached master summary contained 12 `https://www.google.com/search?q=...` redirect URLs.
   - *Remediation:* Decoded all 12 URLs to canonical direct dataset endpoints in `docs/Suite_CONN03_Master_Summary.md` and `README.md`.
3. **Dual-Schema Cryptographic Sealing & CLI Verification:**
   - *Remediation:* Materialized all 31 sealed files under `results/CONN03/` with `SHA256_MANIFEST_CONN03.json` and `sha256_manifest.json` alias, verified by `studies/CONN03_run_suite.py` (`31/31` SHA-256 verified, `9/9` RFC-8259 study JSONs, `11` explicit typed `bot_MISS[...]` tokens preserved).
