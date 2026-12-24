# Forensic Audit & Upgrade Report — Suite CONN04 (`CONN04-R1`, v1.0.0) in `enter-conjectures` v87.0.0

- **Repository Release:** `v87.0.0` (`enter-conjectures-grader v2.71.0`, `DRIFT-81`, `enter-connections v1.0.0`)
- **Suite Scope:** 9 live public-data studies (`CONN04v0` + `CONN04vA`–`CONN04vH`) jointly adjudicating `BRIDGE-012` (`SIRT5`), `BRIDGE-013` (`SARM1`), `113CvZ` (`NMNAT2`–`SARM1` composition artifact), `TENS-0010` (`C9orf72`), `TENS-0015` (`SIRT5`), `TENS-0018` (`STMN2`), and `TENS-0019` (`UNC13A`).
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY=True`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`, zero bare asserts).

## Findings & Remediations Applied

1. **Bare `assert` & Hardcoded Temporary/Colab Paths (`DRIFT-81`):**
   - *Finding:* Attached `Programme_CONN04_9Studies.ipynb` cell 3 contained 1 bare `assert` statement (stripped under `python3 -O`), and cells 1, 3, 5, 7, and 9 referenced hardcoded temporary and Colab Drive paths.
   - *Remediation:* Extracted and hardened all 3 stage modules in `src/enter_conjectures/suite_conn04/` (`stage1_nmnat2_kitagawa_power.py`, `stage2_sirt5_cct_c9orf72.py`, `stage3_ncrna_faers_kg.py`) with `RuntimeError` invariant guards, env-configurable `EC2026_CONN04_*` / `tempfile.gettempdir()` defaults, `main()` guards (0 bare asserts, 0 forbidden paths), and scrubbed `notebooks/Programme_CONN04_9Studies.ipynb`.
2. **Google Search Redirect URLs in Master Summary:**
   - *Finding:* Section 4 of the attached master summary contained 11 `https://www.google.com/search?q=...` redirect URLs.
   - *Remediation:* Decoded all 11 URLs to canonical direct GEO endpoints in `docs/Suite_CONN04_Master_Summary.md` and `README.md`.
3. **Dual-Schema Manifest & CLI Verification:**
   - *Remediation:* Added dual-schema `checksums` map alongside `sha256_by_path` in `results/CONN04/SHA256_MANIFEST_CONN04.json` plus `sha256_manifest.json` alias (`34` sealed files), and installed `studies/CONN04_run_suite.py` (`9/9` RFC-8259 study JSONs, `7 SUPPORTED / 2 REFUTED`, `7` explicit typed `bot_MISS[...]` tokens preserved).
