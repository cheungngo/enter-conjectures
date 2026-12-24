# Audit Record — Suite `CONN02C-R1` (`v1.0.0`) Incorporation (`v102.0.0`, `DRIFT-96`)

- **Release:** `enter-conjectures v102.0.0` (`Molecular Resilience Atlas 44.0`)
- **Grader:** `enter-conjectures-grader v2.86.0` (`1,924` studies / `92` suites / `DRIFT-01`–`DRIFT-96`)
- **Connections:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, strict RFC-8259 JSON, zero bare `assert`s)

## 1. Debugging & Pipeline Upgrades Applied
1. **Bare `assert` Remediation (`stage1_v0_vA_vB_vC.py:96`):** Replaced bare `assert len(ALL_REG_GENES) == 40` (which would be stripped under `python3 -O`) with an explicit `RuntimeError` guard so all 4 package modules pass AST verification with `0` bare `assert`s.
2. **Hardcoded `/tmp/` Path Scrubbing (25 Instances Eliminated):** Replaced all `9` hardcoded `/tmp/` paths across `stage1`–`stage3` & `test_suite_conn02c.py` (including the cross-suite `MITO_XLS = "/tmp/conn01c_cache/Human.MitoCarta3.0.xls"` path) plus all `16` hardcoded `/tmp/` paths in `notebooks/Programme_CONN02C_9Studies.ipynb` with portable `os.environ.get(...)` and repo-relative defaults.
3. **`ENTER-KIS 2.0` Claims Upgrade & Dual-Schema Manifest Resealing:** Added `results/CONN02C/CONN02C_enter_connections_claims.jsonl` upgrading all 8 empirical claims (`CLM-CONN02C-01`–`08`) with `suite_id`, `study_id`, `predicate`, `verdict`, and `kis_version: "2.0"`; resealed all `43` artifacts under dual-schema `ENTER-SHA256-MANIFEST/2.0` (`SHA256_MANIFEST_CONN02C.json` + `sha256_manifest.json` alias).
4. **Offline Verification CLI:** Added `enter_conjectures.suite_conn02c.verify_artifacts()` and `studies/CONN02C_run_suite.py --verify --summary`.

## 2. Empirical Highlights (`CONN02Cv0`–`CONN02CvH`)
- **Opposite-Sign Lineage Split (`CONN02CvA`–`CONN02CvB`):** `GSE118257` MS white-matter snRNA-seq (`17,799` nuclei) splits `ATP2A2 <-> IL7R` cleanly (`IMMUNE_MG` $\rho=+0.670$ vs `ODC` $\rho=-0.306$), explaining bulk cancellation in `GSE138614` MS lesions ($N=98$, $\rho_{\text{raw}}=+0.027$, CR2 $\beta_{\text{IL7R}}=+0.065$).
- **`CONN-00336` (`CD40 <-> OXPHOS`) Compartment Boundary (`CONN02CvC`):** `GSE174367` AD PFC snRNA-seq (`61,472` nuclei) confirms AD `CD40` elevation in `EX` ($+0.715, p=4.31\times 10^{-3}$), `OPC` ($+0.695$), and `ODC` ($+0.274$), while `CD40 <-> OXPHOS` is mildly negative only in `MG` ($\rho=-0.276$) and orthogonal in `PER.END`/`ODC`/`ASC`.
- **`BRIDGE-001` Cross-Organ cis-sQTL Dominance (`CONN02CvD`):** `8/20` gene-tissue cells strictly `sQTL_DOMINANT`; `OAS1` sQTL (`Blood <-> Brain` & `Blood <-> Heart`: $\text{PP.H4}=1.000, F=1034.2$) and `SRL` sQTL (`Heart LV <-> Atrial`: $\text{PP.H4}=0.998, F=148.1$) achieve `PASS_ROBUST_COLOC`, while `MAPT` Cortex–BA9 sQTL is flagged `DOWNGRADED_PRIOR_SENSITIVE` ($\Delta=0.482$).
- **6-Axis `ENTER-KIS 2.0` Closure (`CONN02CvE`):** Closes `HYP-EC-0023` (`ATP2A2`) via `IMMUNE_MG`/`ODC` lineage split and `HYP-EC-0029` (`CD40`) via Steiger dependent-$r$ confirmation ($Z=+5.801, p=6.57\times 10^{-9}$ for T-cell vs OXPHOS in `GSE138614`).
- **Live OpenFDA FAERS True-PS Audit (`CONN02CvG`):** Fc-silenced anti-`CD40` `ISCALIMAB` (`100/100` True-PS) shows `0.0%` thromboembolic events and `22.0%` infection vs anti-`CD20` `OCRELIZUMAB` (`89%` True-PS, `38.2%` infection/PML) and `SIPONIMOD` (`84%` True-PS, `21.4%` inf/PML, `4.8%` thrombo); premarket `LUSVERTIKIMAB`/`GSK2618960`/`FREXALIMAB` remain strictly `bot_MISS`.
