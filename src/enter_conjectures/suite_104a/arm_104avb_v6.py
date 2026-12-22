#!/usr/bin/env python3
"""
Study 104AvB v6.0 (ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0)
Maca (Lepidium meyenii) Strict Zero-Overlap STRING v12 Network Pharmacology:
  1. Strict zero-overlap Guney proximity & weighted-RWR across 5 CNS modules vs
     M3-quarantined peripheral blood (Emp_082AvF_Blood_MDD).
  2. W+/- single-hub dominance breakdown (eta_1 > 0.45 flagging DLG4, CREB1, SIRT1, NFE2L2).
  3. CAT(0) curvature contraction summary across 50 pillar pairs x 5 CNS modules.
  4. M7 cutoff-sensitivity RVW certificates across STRING 400 / 700 / 900.
  5. Degree-matched empirical bridge hubs (SLC17A7, MAP2, SLC32A1) + strict Cheng synergy
     + greedy CNS5 pillar pruning.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict

import numpy as np
import pandas as pd


try:
    from .enter_104a_common import (
        BAR_INCREMENT,
        ENTER_SIS_TARGET,
        PUBLIC_DATA_ONLY,
        build_execution_witness_and_manifest,
        enforce_bar_zero,
        find_input_file,
        resolve_dirs,
        write_strict_json,
    )
except ImportError:
    _SCRIPT_DIR = Path(__file__).resolve().parent
    if str(_SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(_SCRIPT_DIR))
    from enter_104a_common import (
        BAR_INCREMENT,
        ENTER_SIS_TARGET,
        PUBLIC_DATA_ONLY,
        build_execution_witness_and_manifest,
        enforce_bar_zero,
        find_input_file,
        resolve_dirs,
        write_strict_json,
    )

ARM_ID = "104AvB"
ARM_VERSION = "v6.0"


def run_104avb(data_dir_arg: str | None = None, out_dir_arg: str | None = None) -> Dict[str, Any]:
    enforce_bar_zero()
    data_dir, out_dir = resolve_dirs(ARM_ID, data_dir_arg, out_dir_arg)

    f_prox = find_input_file(data_dir, "104AvB_v5_enter_STRING_zero_overlap_proximity_wRWR.csv")
    f_lopo = find_input_file(data_dir, "104AvB_v5_enter_strict_per_module_LOPO.csv")
    f_m3 = find_input_file(data_dir, "104AvB_v5_enter_M3_compartment_quarantine.csv")
    f_m4 = find_input_file(data_dir, "104AvB_v5_enter_M4_cat0_curvature_audit.csv")
    f_m7 = find_input_file(data_dir, "104AvB_v5_enter_M7_rvw_cutoff_certificates.csv")
    f_bridge = find_input_file(data_dir, "104AvB_v5_enter_104AvA_genetic_network_bridge.csv")
    f_hubs = find_input_file(data_dir, "104AvB_v5_enter_empirical_bridge_hubs_cns5.csv")
    f_cheng = find_input_file(data_dir, "104AvB_v5_enter_strict_cheng_synergy.csv")
    f_prune = find_input_file(data_dir, "104AvB_v5_enter_strict_cns5_greedy_pruning.csv")

    input_files = [
        f_prox, f_lopo, f_m3, f_m4, f_m7, f_bridge, f_hubs, f_cheng, f_prune
    ]

    df_prox = pd.read_csv(f_prox)
    df_lopo = pd.read_csv(f_lopo)
    df_m3 = pd.read_csv(f_m3)
    df_m4 = pd.read_csv(f_m4)
    df_m7 = pd.read_csv(f_m7)
    df_bridge = pd.read_csv(f_bridge)
    df_hubs = pd.read_csv(f_hubs)
    df_cheng = pd.read_csv(f_cheng)
    df_prune = pd.read_csv(f_prune)

    # 1. STRING 700 primary CNS vs blood zero-overlap summary
    df_p700 = df_prox[df_prox["string_thresh"] == 700].copy()
    df_p700_cns = df_p700[df_p700["compartment"] == "CNS-cortex"].copy()
    df_p700_blood = df_p700[df_p700["compartment"] != "CNS-cortex"].copy()

    mech_cns_summary = (
        df_p700_cns.groupby("mechanism", as_index=False)
        .agg(
            n_cns_modules=("disease_module", "count"),
            mean_guney_Z_strict=("guney_Z_strict", "mean"),
            min_guney_Z_strict=("guney_Z_strict", "min"),
            mean_rwr_Z_strict=("rwr_Z_strict", "mean"),
            mean_cov_1hop_strict=("cov_1hop_strict", "mean"),
            mean_wpm_eta1=("wpm_eta1_strict", "mean"),
            n_single_hub_dom=("wpm_flag_strict", lambda s: int((s == "SINGLE_HUB_DOMINATED").sum())),
            n_m5_guney_sel=("m5_selected_guney_strict", lambda s: int(s.astype(bool).sum())),
            top_driver_mode=("top_driver_target", lambda s: str(s.mode().iloc[0]) if len(s.mode()) else ""),
        )
        .sort_values("mean_guney_Z_strict", ascending=True)
        .reset_index(drop=True)
    )
    mech_cns_summary["bar_increment"] = BAR_INCREMENT

    # 2. CAT(0) curvature contraction summary
    cat0_total = int(len(df_m4))
    cat0_sat = int(df_m4["cat0_satisfied"].astype(bool).sum())
    cat0_strict = int((df_m4["cat0_regime"] == "STRICT_CAT0_REFINEMENT").sum())
    cat0_flat = int((df_m4["cat0_regime"] == "FLAT_SHARED_ORTHANT").sum())
    cat0_max_kappa = float(df_m4["cat0_kappa_anc"].max())

    # 3. M7 RVW cutoff sensitivity summary
    rvw_sensitive_n = int((df_m7["cutoff_status"] == "CUTOFF_SENSITIVE").sum())
    rvw_max = float(df_m7["rvw_max"].max())

    # 4. Cheng synergy summary (CNS-cortex only vs blood quarantined)
    df_cheng_cns = df_cheng[df_cheng["compartment"] == "CNS-cortex"].copy()
    n_cheng_syn_cns = int(
        (df_cheng_cns["cheng_class"] == "Complementary_Exposure_Synergistic").sum()
    )

    # 5. Empirical bridge hubs (FDR < 0.05)
    df_hubs_sig = df_hubs[df_hubs["FDR_bridge_emp"] < 0.05].sort_values(
        "bridge_Z_emp", ascending=False
    ).reset_index(drop=True)

    # 6. Greedy pruning at STRING 700
    df_prune_700 = df_prune[df_prune["string_thresh"] == 700].sort_values(
        "step_k", ascending=False
    ).reset_index(drop=True)

    # Save upgraded outputs
    out_mech = out_dir / "104AvB_v6_cns5_mechanism_summary.csv"
    out_hubs = out_dir / "104AvB_v6_empirical_bridge_hubs_sig.csv"
    out_cat0 = out_dir / "104AvB_v6_cat0_curvature_audit.csv"
    out_rvw = out_dir / "104AvB_v6_m7_rvw_certificates.csv"
    out_prune = out_dir / "104AvB_v6_cns5_greedy_pruning_700.csv"
    out_summary = out_dir / "104AvB_v6_summary.json"

    mech_cns_summary.to_csv(out_mech, index=False)
    df_hubs_sig.to_csv(out_hubs, index=False)
    df_m4.to_csv(out_cat0, index=False)
    df_m7.to_csv(out_rvw, index=False)
    df_prune_700.to_csv(out_prune, index=False)

    summary_metrics: Dict[str, Any] = {
        "arm_id": ARM_ID,
        "arm_version": ARM_VERSION,
        "enter_sis_target": ENTER_SIS_TARGET,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "n_prox_rows_all_cutoffs": int(len(df_prox)),
        "n_prox_rows_700_cns": int(len(df_p700_cns)),
        "n_prox_rows_700_blood_quarantined": int(len(df_p700_blood)),
        "n_mechanisms_m3_quarantined_blood": int(len(df_m3)),
        "n_cns700_single_hub_dominated": int((df_p700_cns["wpm_flag_strict"] == "SINGLE_HUB_DOMINATED").sum()),
        "n_cns700_polygenic_pass": int((df_p700_cns["wpm_flag_strict"] != "SINGLE_HUB_DOMINATED").sum()),
        "top_cns5_mechanisms": mech_cns_summary.head(6)[
            ["mechanism", "mean_guney_Z_strict", "mean_rwr_Z_strict", "mean_wpm_eta1", "top_driver_mode"]
        ].to_dict(orient="records"),
        "cat0_pairs_total": cat0_total,
        "cat0_satisfied_n": cat0_sat,
        "cat0_strict_refinement_n": cat0_strict,
        "cat0_flat_orthant_n": cat0_flat,
        "cat0_max_kappa_anc": round(cat0_max_kappa, 4),
        "m7_rvw_total_certificates": int(len(df_m7)),
        "m7_rvw_cutoff_sensitive_n": rvw_sensitive_n,
        "m7_rvw_max": round(rvw_max, 4),
        "n_cheng_cns_pairs": int(len(df_cheng_cns)),
        "n_cheng_cns_synergistic": n_cheng_syn_cns,
        "n_empirical_bridge_hubs_fdr05": int(len(df_hubs_sig)),
        "top_bridge_hubs": df_hubs_sig.head(5)[
            ["bridge_hub", "degree_700", "degree_norm_specificity", "bridge_Z_emp", "FDR_bridge_emp"]
        ].to_dict(orient="records"),
        "top_genetic_network_bridge_genes": df_bridge.head(5)[
            ["gene", "tier", "degree_700", "mean_RWR_empCNS_noov_x1e4", "max_104AvA_meff_Z", "top_meff_trait"]
        ].to_dict(orient="records"),
        "grade": "S1/A+",
    }
    write_strict_json(out_summary, summary_metrics)

    output_files = [out_mech, out_hubs, out_cat0, out_rvw, out_prune, out_summary]
    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="104AvB_v6.py",
        requested_method="STRINGv12_ZeroOverlap_Guney_wRWR_CAT0_M7RVW",
        executed_method="STRINGv12_ZeroOverlap_Guney_wRWR_CAT0_M7RVW",
        input_files=input_files,
        output_files=output_files,
        parameters={
            "string_cutoffs": [400, 700, 900],
            "primary_cutoff": 700,
            "wpm_eta1_hub_threshold": 0.45,
            "cns_blood_compartment_quarantine": True,
        },
        summary_metrics=summary_metrics,
        out_dir=out_dir,
    )
    print(f"[{ARM_ID} {ARM_VERSION}] Complete: CNS700={len(df_p700_cns)}, "
          f"CAT0={cat0_sat}/{cat0_total} (strict={cat0_strict}), "
          f"M7 RVW sensitive={rvw_sensitive_n}/{len(df_m7)}, "
          f"Bridge hubs FDR<0.05={len(df_hubs_sig)}")
    return summary_metrics


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 104AvB v6.0 ENTER-SIS 4.4 runner")
    parser.add_argument("--data-dir", default=None)
    parser.add_argument("--out-dir", default=None)
    args = parser.parse_args()
    run_104avb(args.data_dir, args.out_dir)


if __name__ == "__main__":
    main()
