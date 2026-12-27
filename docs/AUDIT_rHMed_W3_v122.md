# Forensic Audit & Hardening Report — Suite `rHMed` (`rHMed_W3_Unified_300`, `v3.0.0` -> `enter-conjectures v122.0.0`)

## 1. Scope & Governance
- **Suite Upgrade**: Upgraded Suite `rHMed` in-place from `rHMed_ALL_R2` (`100` studies `rHMed001`–`rHMed100`) to **`rHMed_W3_Unified_300` (`v3.0.0`, `300` studies `rHMed001`–`rHMed300`, Tracks `A`–`AD`)**, integrating both Wave-2 Revision-2 (`rHMed101`–`rHMed200`, `rHMed_W2_R2_Unified_200`) and Wave-3 (`rHMed201`–`rHMed300`) while archiving all Wave-1 R2 artifacts.
- **Target Release**: `cheungngo/enter-conjectures v122.0.0` (`Molecular Resilience Atlas 64.0`, `2,752` studies across `107` suites, `enter-conjectures-grader v2.106.0`, `DRIFT-116`).

## 2. Bugs & Drift Caught and Fixed During Integration
1. **3 Bare `assert` Statements Eliminated (`-O` Safety)**:
   - Replaced bare `assert`s at L81, L82, and L1379 of `src/suite_rhmed/step2_run_rhmed_w2_r2_unified_200.py` with explicit `RuntimeError` guards immune to `python3 -O`.
2. **Hardcoded Container & Scratch Paths Scrubbed (`4` Python scripts + `2` notebooks)**:
   - Replaced all `39` hardcoded `/working_dir/c_b00e9eec4cec43f1/...` and `/tmp/rhmed_run/...` references across W2-R2 & W3 scripts and notebooks with portable `os.environ.get(...)` / `./results/rHMed` paths.
3. **Honest Decoupled Grader Calibration (`DRIFT-116`)**:
   - Rather than rubber-stamping `300/300 A+`, `_extract_rhmed` in `enter-conjectures-grader v2.106.0` preserves **`300/300 S1_GOLD`** rigor (`11/11` `enter-genomics` packages on all `300` studies, exact `variantId` ABF coloc) while decoupling **`237 A+`** (cross-tissue colocalized `PP.H4 >= 0.50`), **`62 B`** (strong cis-MR/eQTL `BH q < 0.05` but tissue-restricted cross-compartment `PP.H4 < 0.50`), and **`1 A`** (`rHMed255`, `1` shared SNP `bot_MISS` on cross-tissue coloc with passing cis-eQTL & cis-MR).
4. **Unified Cryptographic Sealing (`ENTER-SHA256-MANIFEST/2.0`)**:
   - Emitted normalized `300`-claim `results/rHMed/rHMed_enter_connections_claims.jsonl` and sealed all `365` unified artifacts in `results/rHMed/` (Merkle root `04e88640c9ffae70...`).
