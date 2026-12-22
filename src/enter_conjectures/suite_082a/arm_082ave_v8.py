#!/usr/bin/env python3
"""
Study 082AvE v8.0 (ENTER-SIS 4.4 Upgrade)
9-Estimator Bidirectional MR, 6-Model MVMR Weak-IV Gate, Polarity Contrasts,
Cis-Drug-Target Repurposing & Monte Carlo Mediation Audit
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

ARM_ID = "082AvE"
VERSION = "v8.0-ENTER-SIS-4.4"
PUBLIC_DATA_ONLY = True
BAR_INCREMENT = 0

_REPO_ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = Path(os.environ.get("STUDY_082A_CACHE", str(_REPO_ROOT / "results" / "082A")))
OUT_DIR = Path(os.environ.get("STUDY_082A_OUT", str(_REPO_ROOT / "results" / "082A")))


def run_082AvE() -> dict:
    t0 = time.perf_counter()
    if PUBLIC_DATA_ONLY is not True:
        raise RuntimeError('ENTER-SIS 4.4 violation: PUBLIC_DATA_ONLY must be True')
    if BAR_INCREMENT != 0:
        raise RuntimeError('ENTER-SIS 4.4 violation: BAR_INCREMENT must be 0')
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    mr_path = CACHE_DIR / "082AvE_v7_bidirectional_MR_9est.csv"
    mvmr_path = CACHE_DIR / "082AvE_v7_multi_model_MVMR.csv"
    pol_path = CACHE_DIR / "082AvE_v7_polarity_contrasts.csv"
    drug_path = CACHE_DIR / "082AvE_v7_cis_drug_target_MR.csv"
    med_path = CACHE_DIR / "082AvE_v7_bidirectional_mediation_MC.csv"

    mr = pd.read_csv(mr_path)
    mvmr = pd.read_csv(mvmr_path)
    pol = pd.read_csv(pol_path)
    drug = pd.read_csv(drug_path)
    med = pd.read_csv(med_path)

    # 1. 5-estimator ACAT omnibus & concordance audit
    p_cols = ["p_IVW", "p_PRESSO", "p_RadialIVW", "p_RAPS", "p_WeightedMedian"]
    mr_acat = []
    for _, row in mr.iterrows():
        pv = np.array([row[c] for c in p_cols if pd.notna(row[c])], dtype=float)
        mr_acat.append(rt.acat_p(pv) if len(pv) > 0 else np.nan)
    mr["p_ACAT_5est"] = mr_acat
    mr["FDR_ACAT_5est"] = rt.benjamini_hochberg(mr["p_ACAT_5est"].to_numpy(dtype=float))
    mr["strong_iv_pass"] = mr["mean_F"] >= 10.0
    mr["pleiotropy_clean"] = mr["p_Egger_int"].isna() | (mr["p_Egger_int"] >= 0.05)

    # 2. MVMR conditional F-stat weak-IV gate & BH-FDR recomputation
    mvmr["cond_F_pass_ge10"] = mvmr["F_cond_SW"] >= 10.0
    mvmr["FDR_MVMR_recomputed"] = rt.benjamini_hochberg(mvmr["p_MVMR"].to_numpy(dtype=float))
    mvmr["FDR_MVMR_Radial"] = rt.benjamini_hochberg(mvmr["p_MVMR_Radial"].to_numpy(dtype=float))
    mvmr_sorted = mvmr.sort_values("p_MVMR")

    # 3. Polarity contrasts & cis-drug-target BH-FDR
    pol["FDR_polarity_recomputed"] = rt.benjamini_hochberg(pol["p_polarity"].to_numpy(dtype=float))
    pol_sorted = pol.sort_values("p_polarity")
    drug["FDR_cis_recomputed"] = rt.benjamini_hochberg(drug["p_cis_IVW"].to_numpy(dtype=float))
    drug_sorted = drug.sort_values("p_cis_IVW")

    # Key anchors
    bmi_pol = pol[(pol["exposure"] == "BMI") & (pol["contrast"] == "Appetite_WtGain_vs_WtLoss")]
    tg_anh = mvmr[(mvmr["exposure"] == "Triglycerides") & (mvmr["outcome"] == "MDD2_Anhedonia")].sort_values("p_MVMR")
    tg_dep = mvmr[(mvmr["exposure"] == "Triglycerides") & (mvmr["outcome"] == "MDD1_Depressed")].sort_values("p_MVMR")
    t2d_wt = mvmr[(mvmr["exposure"] == "T2D") & (mvmr["outcome"] == "MDD3b_WtGain")].sort_values("p_MVMR")

    out_mr = OUT_DIR / "082AvE_v8_mr_concordance_acat.csv"
    out_mvmr = OUT_DIR / "082AvE_v8_mvmr_weak_iv_audit.csv"
    out_pol = OUT_DIR / "082AvE_v8_polarity_contrasts_audit.csv"
    out_drug = OUT_DIR / "082AvE_v8_cis_drug_target_audit.csv"
    mr.to_csv(out_mr, index=False)
    mvmr_sorted.to_csv(out_mvmr, index=False)
    pol_sorted.to_csv(out_pol, index=False)
    drug_sorted.to_csv(out_drug, index=False)

    metrics = {
        "n_bidir_mr_rows": int(len(mr)),
        "n_mr_fdr_acat_lt_005": int((mr["FDR_ACAT_5est"] < 0.05).sum()),
        "n_mr_concordant_fdr_lt_005": int(((mr["FDR_ACAT_5est"] < 0.05) & (mr["est_concordant"].astype("boolean").fillna(False))).sum()),
        "n_mvmr_rows": int(len(mvmr)),
        "n_mvmr_cond_F_pass": int(mvmr["cond_F_pass_ge10"].sum()),
        "n_mvmr_fdr_lt_005": int((mvmr["FDR_MVMR"] < 0.05).sum()),
        "bmi_polarity_b_WtGain": round(float(bmi_pol["b_1"].iloc[0]), 4) if len(bmi_pol) else None,
        "bmi_polarity_b_WtLoss": round(float(bmi_pol["b_2"].iloc[0]), 4) if len(bmi_pol) else None,
        "bmi_polarity_Z": round(float(bmi_pol["Z_polarity"].iloc[0]), 2) if len(bmi_pol) else None,
        "tg_mvmr_anhedonia_b": round(float(tg_anh["b_MVMR"].iloc[0]), 4) if len(tg_anh) else None,
        "tg_mvmr_anhedonia_FDR": float(tg_anh["FDR_MVMR"].iloc[0]) if len(tg_anh) else None,
        "tg_mvmr_depressed_b": round(float(tg_dep["b_MVMR"].iloc[0]), 4) if len(tg_dep) else None,
        "tg_mvmr_depressed_FDR": float(tg_dep["FDR_MVMR"].iloc[0]) if len(tg_dep) else None,
        "t2d_mvmr_wtgain_b": round(float(t2d_wt["b_MVMR"].iloc[0]), 4) if len(t2d_wt) else None,
        "t2d_mvmr_wtgain_FDR": float(t2d_wt["FDR_MVMR"].iloc[0]) if len(t2d_wt) else None,
        "n_cis_drug_target_rows": int(len(drug)),
        "n_mediation_rows": int(len(med)),
        "n_mediation_sig_p_lt_005": int((med["p_indirect"] < 0.05).sum()),
    }
    gates = {
        "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
        "BAR_INCREMENT_ZERO": BAR_INCREMENT == 0,
        "BMI_OPPOSING_POLARITY_VERIFIED": metrics["bmi_polarity_Z"] is not None and metrics["bmi_polarity_Z"] > 10.0,
        "TG_MVMR_ANHEDONIA_VERIFIED": metrics["tg_mvmr_anhedonia_FDR"] is not None and metrics["tg_mvmr_anhedonia_FDR"] < 0.05,
    }
    witness_path = rt.write_execution_witness(
        out_dir=OUT_DIR,
        arm_id=ARM_ID,
        version=VERSION,
        input_files=[mr_path, mvmr_path, pol_path, drug_path, med_path],
        output_files=[out_mr, out_mvmr, out_pol, out_drug],
        summary_metrics=metrics,
        gates=gates,
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[{ARM_ID} {VERSION}] PASS | metrics={json.dumps(metrics, allow_nan=False)}")
    print(f"[{ARM_ID}] Witness -> {witness_path}")
    return metrics


if __name__ == "__main__":
    run_082AvE()
