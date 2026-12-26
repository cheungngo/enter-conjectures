# Forensic Audit & Integration Ledger — Suite `rSup` (`rSup_ALL_R2`, `v2.0.0`) → `enter-conjectures v111.0.0` (`DRIFT-105`)

**Release:** `enter-conjectures v111.0.0` (`Molecular Resilience Atlas 53.0`, **`2,104` studies / `101` suites**)  
**Grader:** `enter-conjectures-grader v2.95.0` (`DRIFT-105`, `RESOLVED`)  
**Knowledge Graph:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)  
**Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0` | `PUBLIC_DATA_ONLY = True` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0` | `STRICT_RFC8259_JSON = True`

## 1. Incoming Forensic Audit & Hardening Fixes (`DRIFT-105`)

| Defect Category | Incoming State (`rSup_ALL_R2_Results`) | Resolution in `v111.0.0` |
|---|---|---|
| **Runtime `SyntaxError` (`import os` before shebang & `__future__`)** | `scripts/fetch_rsup_all_r2_live.py` and `tests/test_rsup_all_r2_invariants.py` placed `import os` on line 1 before `#!/usr/bin/env python3` and `from __future__ import annotations` | Restored `#!/usr/bin/env python3` on line 1 and moved `import os` below `from __future__ import annotations`; verified `compile(ast.parse(...))` passes on every module. |
| **Hardcoded Container & `/tmp/` Paths** | `rsup_all_r2_tracks_1_2.py` hardcoded `/working_dir/...` & `/tmp/rsup_all_r2_cache`; `fetch_rsup_all_r2_live.py` hardcoded `/tmp/rsup_r2_scratch`; notebook hardcoded `/tmp/enter-genomics` & `/tmp/enter-conjectures` | Scrubbed `100%` of `/working_dir/` and `/tmp/` tokens to portable `os.environ.get(...)` / repo-relative paths across `src/suite_rsup/` and `notebooks/rSup001_rSup048_EnterGenomics_Unified_R2_Suite.ipynb`. |
| **Unprotected `packages` Directory Walk** | `rsup_all_r2_tracks_1_2.py` iterated `(EG_ROOT / "packages").iterdir()` unconditionally | Guarded with `if (EG_ROOT / "packages").is_dir()` for standalone execution. |
| **Manifest Schema Compatibility** | `ENTER_SHA256_MANIFEST.json` lacked `sha256_by_path`, `sha256`, `checksums`, and `hashes` aliases | Sealed `46` artifacts in `results/rSup/` under tri-schema `ENTER-SHA256-MANIFEST/2.0` in `SHA256_MANIFEST_rSup.json`, `sha256_manifest.json`, and `ENTER_SHA256_MANIFEST.json`. |
| **ENTER-KIS 2.0 Claims Metadata** | `rSup_ALL_R2_enter_connections_claims.jsonl` used `suite="rSup_W3_R2_001_048"` without `suite_id` / `kis_version="2.0"` | Normalized all `48` JSONL claims with `suite_id="rSup"`, `kis_version="2.0"`, and `kis_spec="ENTER-KIS 2.0"` under strict RFC-8259 JSON (`allow_nan=False`). |
| **Standalone Test Portability** | `tests/test_rsup_all_r2_invariants.py` imported optional `enter-genomics` modules unconditionally and defaulted `OUT_R2_DIR` to CWD | Adapted `tests/rSup/test_rsup_all_r2_invariants.py` to auto-resolve `results/rSup` and guard optional `enter-genomics` imports via `pytest.mark.skipif`; `14 passed, 2 skipped` in both `python3` and `python3 -O`. |

## 2. Two-Axis Grader Adjudication (`enter-conjectures-grader v2.95.0`)

- **Suite `rSup` (`48` unified Wave 1–3 studies: `rSup001`–`rSup048`):**
  - **Rigor Axis:** **`48/48 S1_GOLD`** (mean rigor **`100.00`**, promoting all `7` former Wave-1 `S2` studies `rSup001`, `rSup002`, `rSup004`, `rSup006`, `rSup008`, `rSup011`, `rSup014` to `S1_GOLD` with `0` `S2` remaining).
  - **Finding Axis:** **`48/48 A+`** (mean composite priority **`89.06`**; top `92.3` shared by `rSup016`, `rSup023`, `rSup031`, `rSup043`, `rSup047`).
- **Corpus Totals (`v111.0.0`):** `2,104` studies / `101` suites | `1,944 S1_GOLD` (92.4%), `140 S2_HIGH`, `6 S3_STANDARD`, `4 S4_EXPLORATORY`, `10 S5_STAGED_ONLY` | `1,158 A+`, `203 A`, `369 B`, `111 C`, `163 D`, `53 M`, `27 U`, `20 X` | Mean rigor **`95.37`**, mean priority **`80.91`**, **`105`** drift records (`DRIFT-01`–`DRIFT-105`).

## 3. `enter-connections v2.0.0` Knowledge Graph Integration

- **Updated KG Totals:** `2,735` nodes (+62), `6,477` edges (+402), `3,277` atomic claims (+112), `530` canonical entities (+13), `458` connections (+6), `160` preserved contradictions, `20` scientific bridges, `53` hypotheses, `3` upstream discrepancies, `30/30` KIS PASS.
- **Suite `rSup` Cross-Suite Linkages (`144` connections, `112` ingested claims):**
  - Convergent `K1_ESTABLISHED` gene & target hubs: `NAMPT` (`CONN-00027`, `10` suites / `12` studies), `LMNA` (`CONN-00024`, `6` suites / `15` studies), `SLC7A11` (`CONN-00039`, `6` suites / `10` studies), `NFKB1` (`CONN-00029`, `6` suites / `6` studies), and `TPE_OLD` (`CONN-00059`, `7` suites / `15` studies).
  - Internal Suite `rSup` KG (`145` nodes / `651` edges) achieves 3-Wave LOWO `LINK-19` CV **AUROC `0.6845`** (`W1+W2->W3` **`0.7727`**, Brier `0.02652`, family-blocked non-paralog AUROC `0.6834`, $\Delta = +0.0011$).
