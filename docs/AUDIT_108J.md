# ENTER-SIS 4.4 Compliance & Audit Report — Suite 108J-R2

## Governance Invariants Verified
- `PUBLIC_DATA_ONLY = True` / `CONTROLLED_ACCESS_DATA = False`
- `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False`
- `MISSING_AS_ZERO = False` / `MISSING_AS_P_ONE = False` / `BAR_INCREMENT = 0`
- `STRICT_RFC8259_JSON = True` (`41/41` JSON files validated with zero `NaN`/`Infinity` tokens)
- `REQUIRE_SHA256 = True` (`SHA256_MANIFEST_108J.json` covers all study JSONs, tables, ledgers, GraphML DAG, and 18 PNG figures)
- `REQUIRE_DUAL_MODE_PYTEST = True` (`python3 -m pytest -q` and `python3 -O -m pytest -q`)

## Quarantines & Corrections Enforced
1. **Phenotype Quarantine (`GSE144413`):** Excluded after live GEO header inspection confirmed malaria cohort (`n=121`); replaced by `GSE139912` (`n=33` SCD) and `GSE254951` (`n=50` SCD).
2. **Assay Quarantine (`GSE38528`):** Marked `supports_junction_analysis = False` (3'-biased microarray).
3. **Compartment Quarantine (`GSE117221`):** Separated as erythroid progenitors rather than whole blood.
4. **Species Quarantine (`GSE297707`, `GSE298932`):** Marked `human_replication = False`.
5. **Tissue Quarantine (`GSE157988`):** Marked `direct_cardiac_evidence = False` (human skeletal muscle NMN RCT).
6. **Sample-Count Hygiene (`GSE180313`):** Distinguished readcounts matrix (`n=20` sample columns: 13 `M*` HCM + 7 `D*` Donor; 28 total columns after `geneID`) from publication-wide `n=40`.
7. **Biosecurity & Dual-Use Hygiene (`108JvW`, Conjecture #112):** Strictly restricted to published Europe PMC literature audit (`126` hits); zero novel microbial mimicry sequences generated.
8. **Typed Missingness (`MISSINGNESS_LEDGER_108J.json`):** `20` explicit `bot_MISS[...]` entries logged with `zero_imputed = False`, `p_one_imputed = False`, and `bar_increment = 0`.
