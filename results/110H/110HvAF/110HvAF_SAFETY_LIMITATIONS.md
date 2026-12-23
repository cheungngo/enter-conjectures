# 110HvAF OpenFDA FAERS Pharmacovigilance Limitations

1. **Spontaneous Reporting Bias**: FAERS captures voluntary and mandatory post-marketing reports without true denominator exposure counts; ROR/PRR cannot estimate incidence or absolute risk.
2. **Indication Confounding in ALS**: High ROR values for `RESPIRATORY FAILURE`, `DYSPHAGIA`, `MUSCULAR WEAKNESS`, and `FALL` reflect underlying ALS disease progression rather than drug toxicity.
3. **True Primary-Suspect (PS) Restriction**: All drug queries enforce `patient.drug.drugcharacterization:1` (Primary Suspect) to reduce concomitant-medication inflation.
4. **Launch-Era & Weber Effect**: Newly approved therapies (e.g., tofersen / Qalsody, Relyvrio) exhibit smaller total report counts and heightened early-launch surveillance reporting.
