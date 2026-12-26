# Forensic Pipeline Audit & Integration Report — Suite `rDrugN_W3` (`v116.0.0`)

- **Suite:** `rDrugN` (Wave-3 Extension `rDrugN_W3`, `v3.0.0` — extends Suite `rDrugN` in-place from `29` to `41` unified studies `rDrugN000`–`rDrugN040`)
- **Repository Version:** `enter-conjectures v116.0.0` (`Molecular Resilience Atlas 58.0`)
- **Grader Release:** `enter-conjectures-grader v2.100.0` (`DRIFT-110`, `2,306` studies across `104` suites)
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0`, `PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, RFC-8259 strict JSON, dual-mode `-O`-safe verification.

## 1. Forensic Findings & Remediations Applied

1. **Hardcoded Sandbox Path in `src/rdrugn3_suite/run_all_w3.py` (Fixed):** Replaced hardcoded `artifacts/file_generation/ttl=63d/intermediate/rDrugN_W3_contact_sheet.png` contact-sheet path with portable environment-variable-backed `Path(os.environ.get("RDRUGN_W3_CONTACT_DIR", str(out_dir / "intermediate"))) / "rDrugN_W3_contact_sheet.png"`.
2. **Colab Path Leaks in `notebooks/rDrugN029_rDrugN040_EnterGenomics_Suite.ipynb` (Fixed):** Scrubbed `/content/drive` and `/content/work` in Cell 2 to portable `os.environ.get("RDRUGN_W3_WORK_DIR", "./rdrugn_w3_work")`.
3. **ENTER-KIS 2.0 Claim Schema Normalization & Unification (Fixed):** Normalized all `24` Wave-3 claims from `rdrugn3_claims.jsonl` with `suite_id="rDrugN"`, `source_suite="rDrugN"`, `kis_version="2.0"` and merged into unified `results/rDrugN/rDrugN_enter_connections_claims.jsonl` (`37 + 24 = 61` unified atomic claims; `0` duplicate `claim_id`s).
4. **Unified Tri-Schema SHA-256 + Merkle Manifest (Upgraded):** Merged all Wave-1 + Wave-2 + Wave-3 artifacts in `results/rDrugN/` into synchronized `SHA256_MANIFEST_rDrugN.json`, `sha256_manifest.json`, and `ENTER_SHA256_MANIFEST.json` (`ENTER-SHA256-MANIFEST/2.0`, including `merkle_root_sha256`, `files`, `entries`, `sha256_by_path`, `checksums`, and `hashes`).
5. **Dual-Mode `-O`-Safe Test Harness (`tests/rDrugN/test_rdrugn_w3_suite.py`) (Upgraded):** Relocated `OUT_DIR` to `results/rDrugN` and `SRC_DIR` to `src`, scoped figure verification to Wave-3 `Fig*_rDrugN0[234][0-9]*` (`12` PNG + `12` SVG alongside `16` PNG + `16` SVG from R1+R2 = `28` PNG + `28` SVG total), and guarded optional `enter-genomics` live runtime imports with AST zero-bare-assert, zero-path-leak, and sealed JSON `packages_used` verification so all `12` tests pass identically under `python3 -m pytest` and `python3 -O -m pytest`.

## 2. Study-Level Adjudication (`rDrugN029`–`rDrugN040`)

All `12/12` Wave-3 studies execute live (`LIVE_COMPLETED`, `BAR_INCREMENT = 0`, `S1_GOLD` × `Tier A+`), bringing Suite `rDrugN` to **`41/41 S1_GOLD`** (`37 Tier A+`, `4 Tier D` preregistered falsifications from R1/R2) with `0` JSON/JSONL syntax errors and `0` `Lifted(` leaks.
