# Programme EC-2026 — Suite `107B-R2` Master Summary (`v51.0.0`, 36 Live Studies)

- **Suite:** `107B` (`107B-R2`, `107Bv0` + `107BvA`–`107BvAI`, **36 live public-data studies**)
- **Governance:** `ENTER-SIS 4.4`, `PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `ALLOW_SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `CLINICAL_PRESCRIBING_OUTPUT=False`, `STRICT_RFC8259_JSON=True`
- **Status:** `ALL_36_STUDIES_VERIFIED_LIVE` (`36/36 PASS`, `execution_grade=A+` across all 36 arms; `finding_grade`: `20 A`, `12 B`, `2 C`, `2 E`)
- **Adjudication Ledgers:** `15` formal hypotheses (`10 SUPPORTED`, `3 FALSIFIED`, `2 UNRESOLVED_MISSING_PUBLIC_DATA`) and `7` typed `bot_MISS` sentinels (`missing_as_zero=False`).

## Three Major Falsifications

1. **`107BvI` (Cell-Type Composition Attenuation):** Female MDD cortical TBR elevation is attenuated by **78.9%** (`GSE53987`) and **98.8%** (`GSE101521`) after adjusting for `InN+Oli+Ast+ExN` cell-type composition.
2. **`107BvP` (Peripheral-to-Central Cycle Transfer Falsified):** Peripheral endometrial menstrual cycle expression does **not** globally transfer to central hippocampal estrous cycle expression ($\rho = -0.017, p = 0.829$; TOST equivalent to null within $\pm 0.25$).
3. **`107BvX` (Low-Dose VPA HDAC-Sparing Window Falsified):** `300 mg QHS ER` valproate does **not** achieve a strictly HDAC-sparing direct-ABAT window (live ChEMBL HDAC1 $\text{IC}_{50} = 40\,\mu\text{M} \to 26.1\%$ plasma HDAC1 occupancy vs `0.16%` brain ABAT occupancy; $P[\text{window}] = 0.000$).

## Seven Major Positive Replications

1. **`107BvB` / `107BvD`:** `4` concordant `enter_coloc` ($\text{PP.H4} \ge 0.50$) + cis-MR hits across live GTEx v10 & PGC/PCOS GWAS.
2. **`107BvF`:** `204` sex-heterogeneous brain sn-eQTLs (BH-FDR < 0.05) in SingleBrain 2025.
3. **`107BvG` / `107BvH`:** 2-cohort Female MDD TBR meta-analysis $g = +0.760$ ($p = 0.0368, I^2 = 0\%$).
4. **`107BvJ`:** Independent endometrial LSE-vs-MSE cycle replication (`GSE4888` vs `GSE246529` $\rho = +0.444, p = 1.82 \times 10^{-9}$).
5. **`107BvQ` / `107BvR` / `107BvT`:** Triple-organoid VPA teratogenicity convergence (Brain–Forebrain $\rho = +0.487$; Brain–Spinal $\rho = +0.391$; Rapamycin reversal $\rho = -0.515$).
6. **`107BvU`:** BrainSpan developmental onset firewall separates SafetyA from adult Therapeutic targets (MWU $p = 0.000379$, permutation $p \le 0.001$).
7. **`107BvAD`:** `153` full 4-node HDAC-sparing low-hazard research-prioritization combinations out of `1,940` audited across 15 non-VPA comparators.
