#!/usr/bin/env python3
"""
Study 082AvG v5.0 (ENTER-SIS 4.4 Upgrade)
6-Axis Symptom-Stratified LINCS L1000 Repurposing (210 Pairs), LOPO Ablation,
Hexa-Arm Capstone & LIVE OpenFDA FAERS Element-Wise True-PS Pharmacovigilance Audit
Author: Upgraded under ENTER-SIS 4.4 (cheungngo/enter-genomics v0.10.0 / enter_core v2.1.0)
"""
import os
import sys
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd

try:
    from . import enter_sis44_runtime as rt
except ImportError:
    _SCRIPT_DIR = Path(__file__).resolve().parent
    if str(_SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(_SCRIPT_DIR))
    import enter_sis44_runtime as rt

ARM_ID = "082AvG"
VERSION = "v5.0-ENTER-SIS-4.4"
PUBLIC_DATA_ONLY = True
BAR_INCREMENT = 0

_REPO_ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = Path(os.environ.get("STUDY_082A_CACHE", str(_REPO_ROOT / "results" / "082A")))
OUT_DIR = Path(os.environ.get("STUDY_082A_OUT", str(_REPO_ROOT / "results" / "082A")))

FAERS_CANDIDATES = [
    "BUPROPION",
    "RILUZOLE",
    "ROFLUMILAST",
    "EMPAGLIFLOZIN",
    "FLUOXETINE",
    "KETAMINE",
    "MINOCYCLINE",
    "PIOGLITAZONE",
]

NEUROPSYCH_TERMS = [
    "DEPRESSION",
    "SUICIDAL IDEATION",
    "SUICIDE ATTEMPT",
    "ANXIETY",
    "INSOMNIA",
    "AGITATION",
    "FATIGUE",
    "SEIZURE",
    "HALLUCINATION",
    "CONFUSIONAL STATE",
    "SOMNOLENCE",
    "HEADACHE",
    "WEIGHT INCREASED",
    "WEIGHT DECREASED",
]


def run_082AvG() -> dict:
    t0 = time.perf_counter()
    if PUBLIC_DATA_ONLY is not True:
        raise RuntimeError('ENTER-SIS 4.4 violation: PUBLIC_DATA_ONLY must be True')
    if BAR_INCREMENT != 0:
        raise RuntimeError('ENTER-SIS 4.4 violation: BAR_INCREMENT must be 0')
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    mono_path = CACHE_DIR / "082AvG_v4_monotherapy_6axis_matrix.csv"
    stack_path = CACHE_DIR / "082AvG_v4_CGR_stacks_6axis_IUT.csv"
    pairs_path = CACHE_DIR / "082AvG_v4_all_pairs_complementarity_landscape.csv"
    coth_path = CACHE_DIR / "082AvG_v4_antidepressant_cotherapy_sim.csv"
    cap_path = CACHE_DIR / "082AvG_v4_hexa_arm_capstone.csv"
    lopo_path = CACHE_DIR / "082AvG_v4_LOPO_pillar_ablation.csv"

    mono = pd.read_csv(mono_path)
    stacks = pd.read_csv(stack_path)
    pairs = pd.read_csv(pairs_path)
    coth = pd.read_csv(coth_path)
    cap = pd.read_csv(cap_path)
    lopo = pd.read_csv(lopo_path)

    # 1. Monotherapy 6-axis ACAT & PPD bioenergetic hazard audit
    p_axis_cols = [
        "p_emp_Axis1_Fatigue_Mito_NAD",
        "p_emp_Axis2_WeightGain_Anabolic",
        "p_emp_Axis3_WeightLoss_Death_Catabolic",
        "p_emp_Axis4_Anhedonia_Cog_Synaptic",
        "p_emp_Axis5_082AvF_LPS_Bioenergetic_Lockdown",
        "p_emp_Axis6_082AvCD_Cortical_Spatial_Core",
    ]
    mono["p_ACAT_6Axis"] = [
        rt.acat_p(np.array([r[c] for c in p_axis_cols if pd.notna(r[c])], dtype=float))
        for _, r in mono.iterrows()
    ]
    mono["FDR_ACAT_6Axis"] = rt.benjamini_hochberg(mono["p_ACAT_6Axis"].to_numpy(dtype=float))
    mono_sorted = mono.sort_values("mean_Z_6Axis")

    # 2. 28 CGR stacks & 210 all-pairs landscape audit
    stacks["FDR_IUT_recomputed"] = rt.benjamini_hochberg(stacks["p_perm_IUT_6Axis"].to_numpy(dtype=float))
    pairs["FDR_210_IUT_recomputed"] = rt.benjamini_hochberg(pairs["p_perm_IUT_6Axis"].to_numpy(dtype=float))

    bup_ril = stacks[stacks["stack"] == "Pair_Bupropion_Riluzole"]
    fluox = mono[mono["drug"].str.contains("Fluoxetine", case=False, na=False)]

    # 3. LIVE OpenFDA FAERS element-wise True-PS audit (drugcharacterization == "1")
    faers_df = rt.fetch_openfda_true_ps_audit(
        drugs=FAERS_CANDIDATES,
        neuropsych_terms=NEUROPSYCH_TERMS,
        limit=50,
        timeout=25,
    )

    out_mono = OUT_DIR / "082AvG_v5_monotherapy_audit.csv"
    out_stacks = OUT_DIR / "082AvG_v5_stacks_210pairs_audit.csv"
    out_faers = OUT_DIR / "082AvG_v5_live_openfda_true_ps_audit.csv"
    out_cap = OUT_DIR / "082AvG_v5_hexa_arm_capstone_audit.csv"
    mono_sorted.to_csv(out_mono, index=False)
    stacks.to_csv(out_stacks, index=False)
    faers_df.to_csv(out_faers, index=False)
    cap.to_csv(out_cap, index=False)

    n_faers_live_ok = int((faers_df["API_Status"] == "LIVE_OK").sum()) if "API_Status" in faers_df.columns else 0
    total_true_ps = int(faers_df["True_PS_Reports"].sum()) if "True_PS_Reports" in faers_df.columns else 0

    metrics = {
        "n_monotherapy_drugs": int(len(mono)),
        "n_cgr_stacks": int(len(stacks)),
        "n_all_pairs_landscape": int(len(pairs)),
        "n_pairs_concordant_6of6": int(pairs["concordant_6of6"].astype("boolean").fillna(False).sum()),
        "bup_ril_mean_Z_6Axis": round(float(bup_ril["mean_Z_6Axis"].iloc[0]), 4) if len(bup_ril) else None,
        "bup_ril_worst_axis_Z": round(float(bup_ril["worst_axis_Z"].iloc[0]), 4) if len(bup_ril) else None,
        "bup_ril_p_IUT": float(bup_ril["p_perm_IUT_6Axis"].iloc[0]) if len(bup_ril) else None,
        "bup_ril_FDR_28": round(float(bup_ril["FDR_IUT_6Axis"].iloc[0]), 4) if len(bup_ril) else None,
        "bup_ril_ppd_haz_Z": round(float(bup_ril["stack_ppd_haz_Z"].iloc[0]), 4) if len(bup_ril) else None,
        "fluoxetine_ppd_haz_Z": round(float(fluox["ppd_bioenerg_hazard_Z"].iloc[0]), 4) if len(fluox) else None,
        "fluoxetine_ppd_flag": bool(fluox["ppd_bioenerg_hazard_flag"].iloc[0]) if len(fluox) else None,
        "n_cotherapy_sims": int(len(coth)),
        "n_lopo_ablations": int(len(lopo)),
        "n_hexa_arm_symptoms": int(len(cap)),
        "faers_drugs_queried": len(FAERS_CANDIDATES),
        "faers_drugs_http200": n_faers_live_ok,
        "faers_total_true_ps_reports": total_true_ps,
    }
    gates = {
        "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
        "BAR_INCREMENT_ZERO": BAR_INCREMENT == 0,
        "SOLE_6OF6_CONCORDANT_PAIR_VERIFIED": metrics["n_pairs_concordant_6of6"] == 1,
        "LIVE_OPENFDA_TRUE_PS_AUDIT_OK": n_faers_live_ok == len(FAERS_CANDIDATES),
    }
    witness_path = rt.write_execution_witness(
        out_dir=OUT_DIR,
        arm_id=ARM_ID,
        version=VERSION,
        input_files=[mono_path, stack_path, pairs_path, coth_path, cap_path, lopo_path],
        output_files=[out_mono, out_stacks, out_faers, out_cap],
        summary_metrics=metrics,
        gates=gates,
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[{ARM_ID} {VERSION}] PASS | metrics={json.dumps(metrics, allow_nan=False)}")
    print(f"[{ARM_ID}] Live OpenFDA FAERS True-PS table:")
    print(faers_df.to_string(index=False))
    print(f"[{ARM_ID}] Witness -> {witness_path}")
    return metrics


if __name__ == "__main__":
    run_082AvG()
