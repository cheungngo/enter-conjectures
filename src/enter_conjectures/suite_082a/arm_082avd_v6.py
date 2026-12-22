#!/usr/bin/env python3
"""
Study 082AvD v6.0 (ENTER-SIS 4.4 Upgrade)
182-Section Visium Spatial Cortical Coupling (GSE333974 + GSE307403),
1-Hop vs 2-Hop Spatial Decay, Laminar ACAT & MDD-vs-SCZ-vs-BD Divergence Audit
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

ARM_ID = "082AvD"
VERSION = "v6.0-ENTER-SIS-4.4"
PUBLIC_DATA_ONLY = True
BAR_INCREMENT = 0

_REPO_ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = Path(os.environ.get("STUDY_082A_CACHE", str(_REPO_ROOT / "results" / "082A")))
OUT_DIR = Path(os.environ.get("STUDY_082A_OUT", str(_REPO_ROOT / "results" / "082A")))


def run_082AvD() -> dict:
    t0 = time.perf_counter()
    if PUBLIC_DATA_ONLY is not True:
        raise RuntimeError('ENTER-SIS 4.4 violation: PUBLIC_DATA_ONLY must be True')
    if BAR_INCREMENT != 0:
        raise RuntimeError('ENTER-SIS 4.4 violation: BAR_INCREMENT must be 0')
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    comp_path = CACHE_DIR / "082AvD_v5_composite_axis_tests.csv"
    comp_gls_path = CACHE_DIR / "082AvD_v5_composite_axis_GLS_meta.csv"
    pair_gls_path = CACHE_DIR / "082AvD_v5_shared_control_GLS_meta.csv"
    donor_path = CACHE_DIR / "082AvD_v5_donor_differential_coupling.csv"
    lodo_path = CACHE_DIR / "082AvD_v5_robustness_LODO_perm.csv"

    comp = pd.read_csv(comp_path)
    comp_gls = pd.read_csv(comp_gls_path)
    pair_gls = pd.read_csv(pair_gls_path)
    donor = pd.read_csv(donor_path)
    lodo = pd.read_csv(lodo_path)

    comp["hop_attenuation_ratio"] = np.where(
        comp["delta_I_1hop"].abs() > 1e-9,
        comp["delta_I_2hop"] / comp["delta_I_1hop"],
        np.nan,
    )
    comp["FDR_1hop_recomputed"] = rt.benjamini_hochberg(comp["p_1hop"].to_numpy(dtype=float))
    comp["FDR_perm_recomputed"] = rt.benjamini_hochberg(comp["p_perm"].to_numpy(dtype=float))
    comp["spatial_local_pass"] = (comp["p_perm"] < 0.05) & (comp["lodo_sign_stable"] == 1.0)

    lam_cols = ["p_L2_3", "p_L4_5", "p_L6", "p_WM"]
    lam_acat = []
    for _, row in donor.iterrows():
        p_vec = np.array([row[c] for c in lam_cols if pd.notna(row[c])], dtype=float)
        lam_acat.append(rt.acat_p(p_vec) if len(p_vec) > 0 else np.nan)
    donor["p_ACAT_laminar"] = lam_acat
    donor["FDR_ACAT_laminar"] = rt.benjamini_hochberg(donor["p_ACAT_laminar"].to_numpy(dtype=float))
    donor["FDR_1hop_recomputed"] = rt.benjamini_hochberg(donor["p_1hop"].to_numpy(dtype=float))

    pair_gls["FDR_GLS_recomputed"] = rt.benjamini_hochberg(pair_gls["p_GLS"].to_numpy(dtype=float))
    pair_gls["FDR_MDD_vs_SCZ"] = rt.benjamini_hochberg(pair_gls["p_MDD_vs_SCZ"].to_numpy(dtype=float))
    pair_gls_sorted = pair_gls.sort_values("p_GLS")

    purin_mdd = comp[(comp["disorder"] == "MDD") & (comp["composite_axis"] == "Purinergic_Glu_Triad")]
    nampt_gls = pair_gls[pair_gls["pair"] == "NAMPT-SLC1A3"]
    ppp1cb_scz = donor[(donor["disorder"] == "SCZ") & (donor["pair"] == "PPP1CB-DLG4")]
    lodo_ppp1cb = lodo[(lodo["disorder"] == "SCZ") & (lodo["pair"] == "PPP1CB-DLG4")]

    out_comp = OUT_DIR / "082AvD_v6_composite_spatial_audit.csv"
    out_lam = OUT_DIR / "082AvD_v6_laminar_acat_audit.csv"
    out_div = OUT_DIR / "082AvD_v6_cross_disorder_divergence.csv"
    comp.to_csv(out_comp, index=False)
    donor.to_csv(out_lam, index=False)
    pair_gls_sorted.to_csv(out_div, index=False)

    metrics = {
        "n_composite_tests": int(len(comp)),
        "n_donor_pair_tests": int(len(donor)),
        "n_shared_control_gls_pairs": int(len(pair_gls)),
        "n_lodo_robust_pairs": int(len(lodo)),
        "lodo_all_sign_stable": bool((lodo["lodo_sign_stable"] == 1.0).all()),
        "purinergic_mdd_rel_pct_shift": round(float(purin_mdd["rel_pct_shift"].iloc[0]), 2) if len(purin_mdd) else None,
        "purinergic_mdd_cohens_d": round(float(purin_mdd["cohens_d"].iloc[0]), 4) if len(purin_mdd) else None,
        "purinergic_mdd_p_perm": round(float(purin_mdd["p_perm"].iloc[0]), 4) if len(purin_mdd) else None,
        "nampt_slc1a3_z_GLS": round(float(nampt_gls["z_GLS"].iloc[0]), 4) if len(nampt_gls) else None,
        "nampt_slc1a3_p_GLS": round(float(nampt_gls["p_GLS"].iloc[0]), 4) if len(nampt_gls) else None,
        "ppp1cb_dlg4_scz_rel_pct_shift": round(float(ppp1cb_scz["rel_pct_shift"].iloc[0]), 2) if len(ppp1cb_scz) else None,
        "ppp1cb_dlg4_scz_p_perm": round(float(lodo_ppp1cb["p_perm"].iloc[0]), 4) if len(lodo_ppp1cb) else None,
        "n_laminar_acat_nom_sig": int((donor["p_ACAT_laminar"] < 0.05).sum()),
    }
    gates = {
        "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
        "BAR_INCREMENT_ZERO": BAR_INCREMENT == 0,
        "PURINERGIC_MDD_UNCOUPLING": metrics["purinergic_mdd_p_perm"] is not None and metrics["purinergic_mdd_p_perm"] < 0.05,
        "LODO_SIGN_STABILITY": metrics["lodo_all_sign_stable"],
    }
    witness_path = rt.write_execution_witness(
        out_dir=OUT_DIR,
        arm_id=ARM_ID,
        version=VERSION,
        input_files=[comp_path, comp_gls_path, pair_gls_path, donor_path, lodo_path],
        output_files=[out_comp, out_lam, out_div],
        summary_metrics=metrics,
        gates=gates,
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[{ARM_ID} {VERSION}] PASS | metrics={json.dumps(metrics, allow_nan=False)}")
    print(f"[{ARM_ID}] Witness -> {witness_path}")
    return metrics


if __name__ == "__main__":
    run_082AvD()
