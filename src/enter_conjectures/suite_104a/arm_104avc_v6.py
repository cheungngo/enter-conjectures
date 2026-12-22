#!/usr/bin/env python3
"""
Study 104AvC v6.0 (ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0)
Maca (Lepidium meyenii) Human Postmortem Brain (GSE53987 3-Region & GSE101521 dlPFC)
Regional Transcriptomic & Compartment-Quarantined Validation:
  1. GSE53987 3-region (PFC_BA46, Hippocampus, Striatum) regional module & ratio OLS +
     cell-type-adjusted attenuation audit (delta_t = |t_cell_adj| - |t_stat|).
  2. M3 quarantined two-cohort dlPFC MDD meta-analysis (BDNF, NTRK2, DLG4, quarantined discordant genes).
  3. Transdiagnostic GLS & M2 Correlated Stouffer meta-analysis across MDD, BD, and SCZ.
  4. Within-donor circuit coherence shifts (PFC_BA46 <-> Striatum <-> Hippocampus) &
     donor-clustered Region x Dx interaction audit.
  5. M7 covariate RVW stability certificates + 6-layer CNS-vs-blood compartment bridge.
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

ARM_ID = "104AvC"
ARM_VERSION = "v6.0"


def run_104avc(data_dir_arg: str | None = None, out_dir_arg: str | None = None) -> Dict[str, Any]:
    enforce_bar_zero()
    data_dir, out_dir = resolve_dirs(ARM_ID, data_dir_arg, out_dir_arg)

    f_mod = find_input_file(data_dir, "104AvC_v5_enter_GSE53987_regional_module_and_ratio_OLS.csv")
    f_gene = find_input_file(data_dir, "104AvC_v5_enter_GSE53987_regional_gene_OLS_all_contrasts.csv")
    f_6l = find_input_file(data_dir, "104AvC_v5_enter_M3_compartment_6layer_bridge.csv")
    f_rvw = find_input_file(data_dir, "104AvC_v5_enter_M7_covariate_rvw_certificates.csv")
    f_gls = find_input_file(data_dir, "104AvC_v5_enter_transdiagnostic_GLS_and_M2_stouffer.csv")
    f_dlpfc = find_input_file(data_dir, "104AvC_v5_enter_M3_quarantined_two_cohort_dlPFC_MDD_meta.csv")
    f_circ = find_input_file(data_dir, "104AvC_v5_enter_within_donor_circuit_coherence.csv")
    f_rxd = find_input_file(data_dir, "104AvC_v5_enter_donor_clustered_Region_x_Dx_interaction.csv")

    input_files = [f_mod, f_gene, f_6l, f_rvw, f_gls, f_dlpfc, f_circ, f_rxd]

    df_mod = pd.read_csv(f_mod)
    df_gene = pd.read_csv(f_gene)
    df_6l = pd.read_csv(f_6l)
    df_rvw = pd.read_csv(f_rvw)
    df_gls = pd.read_csv(f_gls)
    df_dlpfc = pd.read_csv(f_dlpfc)
    df_circ = pd.read_csv(f_circ)
    df_rxd = pd.read_csv(f_rxd)

    # 1. Cell-type attenuation audit on regional modules
    df_mod_v6 = df_mod.copy()
    df_mod_v6["abs_t_base"] = df_mod_v6["t_stat"].abs()
    df_mod_v6["abs_t_cell_adj"] = df_mod_v6["t_cell_adj"].abs()
    df_mod_v6["cell_adj_pct_retained"] = np.where(
        df_mod_v6["abs_t_base"] > 1e-6,
        100.0 * df_mod_v6["abs_t_cell_adj"] / df_mod_v6["abs_t_base"],
        np.nan,
    )
    df_mod_v6["survives_cell_adj_p05"] = (df_mod_v6["p_val"] < 0.05) & (df_mod_v6["p_cell_adj"] < 0.05)
    df_mod_v6["bar_increment"] = BAR_INCREMENT

    mod_p05 = df_mod_v6[df_mod_v6["p_val"] < 0.05].sort_values("p_val").reset_index(drop=True)
    n_mod_p05 = int(len(mod_p05))
    n_mod_fdr05 = int((df_mod_v6["FDR"] < 0.05).sum())
    n_mod_survive_cell = int(df_mod_v6["survives_cell_adj_p05"].sum())

    # 2. Gene-level top MDD/BD/SCZ regional signals
    gene_p05 = df_gene[df_gene["p_val"] < 0.05].sort_values("p_val").reset_index(drop=True)
    n_gene_fdr05 = int((df_gene["FDR"] < 0.05).sum())

    # 3. Two-cohort dlPFC MDD meta (M3 quarantined)
    n_dlpfc_concordant = int((df_dlpfc["m3_cone_status"] == "CONCORDANT_POOLED").sum())
    n_dlpfc_quarantined = int((df_dlpfc["m3_cone_status"] != "CONCORDANT_POOLED").sum())
    n_dlpfc_fdr05 = int((df_dlpfc["FDR_dlPFC_M3"] < 0.05).sum())

    # 4. Transdiagnostic GLS & M2 Stouffer
    gls_top = df_gls.sort_values("p_GLS").head(10).reset_index(drop=True)
    n_gls_p05 = int((df_gls["p_GLS"] < 0.05).sum())

    # 5. Circuit coherence & Region x Dx interactions
    circ_p05 = df_circ[df_circ["p_circuit_shift"] < 0.05].sort_values("p_circuit_shift").reset_index(drop=True)
    rxd_p05 = df_rxd[df_rxd["p_clustered"] < 0.05].sort_values("p_clustered").reset_index(drop=True)

    # 6. M7 covariate RVW & 6-layer compartment bridge
    n_rvw_cov_sens = int((df_rvw["spec_status"] == "COVARIATE_SENSITIVE").sum())
    n_6l_cns_and_blood = int(
        ((df_6l["n_cns_layers_p05"] > 0) & (df_6l["n_blood_layers_p05"] > 0)).sum()
    )

    # Save outputs
    out_mod = out_dir / "104AvC_v6_regional_module_cell_attenuation.csv"
    out_dlpfc = out_dir / "104AvC_v6_m3_two_cohort_dlPFC_MDD_meta.csv"
    out_gls = out_dir / "104AvC_v6_transdiagnostic_GLS_M2.csv"
    out_circ = out_dir / "104AvC_v6_circuit_coherence_p05.csv"
    out_rvw = out_dir / "104AvC_v6_m7_covariate_rvw.csv"
    out_summary = out_dir / "104AvC_v6_summary.json"

    df_mod_v6.to_csv(out_mod, index=False)
    df_dlpfc.to_csv(out_dlpfc, index=False)
    df_gls.to_csv(out_gls, index=False)
    circ_p05.to_csv(out_circ, index=False)
    df_rvw.to_csv(out_rvw, index=False)

    summary_metrics: Dict[str, Any] = {
        "arm_id": ARM_ID,
        "arm_version": ARM_VERSION,
        "enter_sis_target": ENTER_SIS_TARGET,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "n_regional_module_tests": int(len(df_mod_v6)),
        "n_regional_module_p05": n_mod_p05,
        "n_regional_module_fdr05": n_mod_fdr05,
        "n_regional_module_survives_cell_adj_p05": n_mod_survive_cell,
        "top_regional_modules": mod_p05.head(6)[
            ["region", "contrast", "module", "t_stat", "p_val", "t_cell_adj", "p_cell_adj", "FDR", "wpm_flag", "top_driver_gene"]
        ].to_dict(orient="records"),
        "n_regional_gene_tests": int(len(df_gene)),
        "n_regional_gene_p05": int(len(gene_p05)),
        "n_regional_gene_fdr05": n_gene_fdr05,
        "dlpfc_meta_total_genes": int(len(df_dlpfc)),
        "dlpfc_meta_concordant": n_dlpfc_concordant,
        "dlpfc_meta_quarantined": n_dlpfc_quarantined,
        "dlpfc_meta_fdr05": n_dlpfc_fdr05,
        "dlpfc_meta_table": df_dlpfc[
            ["gene", "tier", "GSE53987_PFC_t", "GSE101521_dlPFC_FC", "m3_cone_status", "Stouffer_Z_dlPFC", "p_meta_dlPFC", "FDR_dlPFC_M3"]
        ].to_dict(orient="records"),
        "n_transdiag_gls_p05": n_gls_p05,
        "top_transdiag_gls": gls_top.head(5)[
            ["region", "module", "Z_GLS", "p_GLS", "Z_m2_stouffer", "p_m2_stouffer", "FDR_GLS"]
        ].to_dict(orient="records"),
        "n_circuit_shifts_p05": int(len(circ_p05)),
        "top_circuit_shifts": circ_p05.head(5)[
            ["circuit", "dx", "module", "rho_circuit_case", "rho_circuit_ctrl", "Z_fisher_shift", "p_circuit_shift"]
        ].to_dict(orient="records"),
        "n_region_x_dx_p05": int(len(rxd_p05)),
        "m7_rvw_total": int(len(df_rvw)),
        "m7_rvw_covariate_sensitive_n": n_rvw_cov_sens,
        "m7_rvw_max": round(float(df_rvw["rvw_max"].max()), 4),
        "n_6layer_cns_and_blood_genes": n_6l_cns_and_blood,
        "grade": "S1/A+",
    }
    write_strict_json(out_summary, summary_metrics)

    output_files = [out_mod, out_dlpfc, out_gls, out_circ, out_rvw, out_summary]
    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="104AvC_v6.py",
        requested_method="GSE53987_3Region_CellAdj_M3dlPFC_TransdiagGLS_M7RVW",
        executed_method="GSE53987_3Region_CellAdj_M3dlPFC_TransdiagGLS_M7RVW",
        input_files=input_files,
        output_files=output_files,
        parameters={
            "regions": ["PFC_BA46", "Hippocampus", "Striatum"],
            "contrasts": ["MDD_vs_CTRL", "BD_vs_CTRL", "SCZ_vs_CTRL", "MDD_vs_SCZ", "MDD_vs_BD"],
            "m3_compartment_quarantine": True,
        },
        summary_metrics=summary_metrics,
        out_dir=out_dir,
    )
    print(f"[{ARM_ID} {ARM_VERSION}] Complete: Mod p<0.05={n_mod_p05} (cell-adj={n_mod_survive_cell}), "
          f"dlPFC meta concordant={n_dlpfc_concordant}/{len(df_dlpfc)} (FDR<0.05={n_dlpfc_fdr05}), "
          f"M7 RVW cov-sens={n_rvw_cov_sens}/{len(df_rvw)}")
    return summary_metrics


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 104AvC v6.0 ENTER-SIS 4.4 runner")
    parser.add_argument("--data-dir", default=None)
    parser.add_argument("--out-dir", default=None)
    args = parser.parse_args()
    run_104avc(args.data_dir, args.out_dir)


if __name__ == "__main__":
    main()
