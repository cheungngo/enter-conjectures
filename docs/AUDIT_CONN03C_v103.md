# Audit Record — Suite `CONN03C-R1` (`v1.0.0`) Incorporation (`v103.0.0`, `DRIFT-97`)

- **Release:** `enter-conjectures v103.0.0` (`Molecular Resilience Atlas 45.0`)
- **Grader:** `enter-conjectures-grader v2.87.0` (`1,933` studies / `93` suites / `DRIFT-01`–`DRIFT-97`)
- **Connections:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, strict RFC-8259 JSON, zero bare `assert`s)

## 1. Debugging & Pipeline Upgrades Applied
1. **Bare `assert` Remediation (`stage1_v0_vA_vB_vC.py:63`):** Replaced bare `assert len(ALL_GENES) == 40` (stripped under `python3 -O`) with an explicit `RuntimeError` guard so all 4 package modules pass AST verification with `0` bare `assert`s.
2. **Hardcoded `/tmp/` Path Scrubbing (23 Instances Eliminated):** Replaced all `8` hardcoded `/tmp/` paths across `stage1`–`stage3` & `test_suite_conn03c.py` (including cross-suite `CACHE2 = "/tmp/conn02c_cache"`) plus all `15` hardcoded `/tmp/` paths in `notebooks/Programme_CONN03C_9Studies.ipynb` with portable `os.environ.get(...)` and repo-relative defaults.
3. **`ENTER-KIS 2.0` Claims Upgrade & Dual-Schema Manifest Resealing:** Added `results/CONN03C/CONN03C_enter_connections_claims.jsonl` upgrading all 8 empirical claims (`CLM-CONN03C-01`–`08`) with `suite_id`, `study_id`, `predicate`, `verdict`, and `kis_version: "2.0"`; resealed all `42` artifacts under dual-schema `ENTER-SHA256-MANIFEST/2.0` (`SHA256_MANIFEST_CONN03C.json` + `sha256_manifest.json` alias).
4. **Offline Verification CLI:** Added `enter_conjectures.suite_conn03c.verify_artifacts()` and `studies/CONN03C_run_suite.py --verify --summary`.

## 2. Empirical Highlights (`CONN03Cv0`–`CONN03CvH`)
- **Paralog Divergence (`CONN03CvA`):** In `GSE125583` AD fusiform cortex ($N=289$), `FOXRED2 <-> CGR01` collapses after neuronal/glia/AD control ($+0.556 \to -0.023, p=0.701$), whereas `TXNDC16 <-> CGR01` strengthens ($+0.325 \to +0.489, p=8.91\times 10^{-19}$).
- **3/3 Cross-Disorder Steiger Replication (`CONN03CvB`):** `TXNDC16` couples more strongly to core ERAD (`SEL1L`/`SYVN1`/`VCP`) than kynurenine (`IDO1`/`KMO`/`KYNU`) in AD ($Z=+3.60$), SCZ/BD/MDD ($Z=+7.95$), and PD ($Z=+3.42$).
- **Acute ER Stress / Ferroptosis Perturbation (`CONN03CvC`):** In `GSE104462`, Erastin induces `TXNDC16` ($+0.608, p=0.0343$, Ferrostatin-1 reversal `134.7%`) and `SEL1L` ($+1.000$), whereas `FOXRED2` is unresponsive ($-0.171$).
- **`BRIDGE-006` 100% Peripheral-to-CNS Firewall & `HYP-EC-0009` Coloc (`CONN03CvD`–`CONN03CvE`):** `8/8` ERAD genes are `CNS_INTRINSIC_BALANCED` (`FOXRED2` `0.19x`, `TXNDC16` `0.29x`) vs `8/8` kynurenine genes `PERIPHERAL_POWER_BIAS_RISK` (`TDO2` `251.7x`, `KYNU` `75.5x`, `IDO1` `37.6x`, `KMO` `21.0x`); `FOXRED2` Blood–Brain/Aorta ($\text{PP.H4}=1.000$) and `TXNDC16` Blood–Aorta (`0.980`) pass `PASS_ROBUST_COLOC`, while `TXNDC16` brain-to-periphery pairs are downgraded (`DOWNGRADED_PRIOR_SENSITIVE`).
- **3/3 Universal `cgr-v2` Adaptive ERAD − UPR Balance & FAERS True-PS (`CONN03CvF`–`CONN03CvG`):** Balance predicts `CGR01` preservation in AD ($+0.505$), Psych ($+0.437$), and PD ($+0.526$); `URSODIOL` shows `50.3x` bystander inflation (`2.0%` True-PS), `4-PBA` `50%` True-PS (`16%` hep/GI), `EPACADOSTAT` `81%` True-PS (`21.3%` hep/GI), and `CB-5083`/`RO 61-8048` remain `bot_MISS`.
