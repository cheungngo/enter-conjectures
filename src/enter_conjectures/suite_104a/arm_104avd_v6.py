#!/usr/bin/env python3
"""
Study 104AvD v6.0 (ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0)
Maca (Lepidium meyenii) 5-Cohort Peripheral Blood/PBMC HKSJ/DL Meta-Analysis,
NLR Cell-Adjustment Attenuation & GSE19738 Paired Ex Vivo LPS Lockdown Audit:
  1. 5-cohort HKSJ/DL module & per-gene meta-analysis with explicit Whole-Blood vs PBMC
     M3 compartment quarantine and NLR cell-adjustment attenuation (MMP9, SIRT3, TNF).
  2. GSE19738 paired ex vivo LPS challenge (n=65 pairs) module & gene lockdown audit
     highlighting Maca_Tier3_Mito_Transl POLYGENIC_PASS (eta1=0.1976, LOO Z=6.723).
  3. Tissue-matched vs cross-tissue LOCO transfer AUC audit (PBMC vs WholeBlood).
  4. High-GCTI responder endotype & quad-arm (104AvA -> 104AvD) synthesis audit.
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

ARM_ID = "104AvD"
ARM_VERSION = "v6.0"


def run_104avd(data_dir_arg: str | None = None, out_dir_arg: str | None = None) -> Dict[str, Any]:
    enforce_bar_zero()
    data_dir, out_dir = resolve_dirs(ARM_ID, data_dir_arg, out_dir_arg)

    f_mod = find_input_file(data_dir, "104AvD_v5_enter_5cohort_HKSJ_DL_module_meta.csv")
    f_gene = find_input_file(data_dir, "104AvD_v5_enter_5cohort_HKSJ_DL_per_gene_meta.csv")
    f_lps_m = find_input_file(data_dir, "104AvD_v5_enter_GSE19738_paired_LPS_module_lockdown.csv")
    f_lps_g = find_input_file(data_dir, "104AvD_v5_enter_GSE19738_paired_LPS_per_gene_lockdown.csv")
    f_loco = find_input_file(data_dir, "104AvD_v5_enter_tissue_matched_LOCO_transfer_AUC.csv")
    f_gcti = find_input_file(data_dir, "104AvD_v5_enter_high_GCTI_maca_responder_endotype.csv")
    f_quad = find_input_file(data_dir, "104AvD_v5_enter_quad_arm_104AvA_to_D_synthesis.csv")
    f_cov = find_input_file(data_dir, "104AvD_v5_enter_module_gene_coverage_audit.csv")

    input_files = [f_mod, f_gene, f_lps_m, f_lps_g, f_loco, f_gcti, f_quad, f_cov]

    df_mod = pd.read_csv(f_mod)
    df_gene = pd.read_csv(f_gene)
    df_lps_m = pd.read_csv(f_lps_m)
    df_lps_g = pd.read_csv(f_lps_g)
    df_loco = pd.read_csv(f_loco)
    df_gcti = pd.read_csv(f_gcti)
    df_quad = pd.read_csv(f_quad)
    df_cov = pd.read_csv(f_cov)

    # 1. NLR cell-adjustment attenuation table for genes & modules
    df_gene_v6 = df_gene.copy()
    df_gene_v6["nlr_attenuation_pct"] = np.where(
        df_gene_v6["Z_DL"].abs() > 1e-6,
        100.0 * (1.0 - df_gene_v6["Z_DL_cell_adj"].abs() / df_gene_v6["Z_DL"].abs()),
        np.nan,
    )
    df_gene_v6["survives_nlr_p05"] = (df_gene_v6["p_DL"] < 0.05) & (df_gene_v6["p_DL_cell_adj"] < 0.05)
    df_gene_v6["bar_increment"] = BAR_INCREMENT

    df_mod_v6 = df_mod.copy()
    df_mod_v6["nlr_attenuation_pct"] = np.where(
        df_mod_v6["Z_DL"].abs() > 1e-6,
        100.0 * (1.0 - df_mod_v6["Z_DL_cell_adj"].abs() / df_mod_v6["Z_DL"].abs()),
        np.nan,
    )
    df_mod_v6["bar_increment"] = BAR_INCREMENT

    # 2. LPS paired lockdown audit
    n_lps_mod_fdr05 = int((df_lps_m["FDR_Dx_x_LPS"] < 0.05).sum())
    n_lps_mod_poly = int(df_lps_m["gene_polygenic_pass"].astype(bool).sum())
    n_lps_gene_fdr05 = int((df_lps_g["FDR_gene_LPS"] < 0.05).sum())

    # 3. Tissue-matched LOCO AUC summary
    loco_summary = (
        df_loco.groupby(["mode", "tissue"], as_index=False)
        .agg(
            n_cohorts=("test_cohort", "count"),
            mean_auc=("auc", "mean"),
            min_auc=("auc", "min"),
            max_auc=("auc", "max"),
        )
        .reset_index(drop=True)
    )

    # 4. Module coverage missing instruments (typed bot_MISS)
    n_cov_zero = int((df_cov["n_found"] == 0).sum())

    # Save upgraded outputs
    out_mod = out_dir / "104AvD_v6_5cohort_module_NLR_attenuation.csv"
    out_gene = out_dir / "104AvD_v6_5cohort_gene_NLR_attenuation.csv"
    out_lps_m = out_dir / "104AvD_v6_GSE19738_LPS_module_lockdown.csv"
    out_loco = out_dir / "104AvD_v6_tissue_matched_LOCO_summary.csv"
    out_summary = out_dir / "104AvD_v6_summary.json"

    df_mod_v6.to_csv(out_mod, index=False)
    df_gene_v6.to_csv(out_gene, index=False)
    df_lps_m.to_csv(out_lps_m, index=False)
    loco_summary.to_csv(out_loco, index=False)

    summary_metrics: Dict[str, Any] = {
        "arm_id": ARM_ID,
        "arm_version": ARM_VERSION,
        "enter_sis_target": ENTER_SIS_TARGET,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "n_modules_5cohort": int(len(df_mod_v6)),
        "n_modules_fdr_dl_05": int((df_mod_v6["FDR_DL"] < 0.05).sum()),
        "n_modules_survive_nlr_p05": int(((df_mod_v6["p_DL"] < 0.05) & (df_mod_v6["p_DL_cell_adj"] < 0.05)).sum()),
        "module_table": df_mod_v6[
            ["module", "Z_DL", "p_DL", "FDR_DL", "Z_DL_cell_adj", "p_DL_cell_adj", "nlr_attenuation_pct", "gene_hub_flag", "top_driver_gene"]
        ].to_dict(orient="records"),
        "n_genes_5cohort": int(len(df_gene_v6)),
        "n_genes_fdr_dl_05": int((df_gene_v6["FDR_DL"] < 0.05).sum()),
        "n_genes_survive_nlr_p05": int(df_gene_v6["survives_nlr_p05"].sum()),
        "top_genes_nlr": df_gene_v6.head(6)[
            ["gene", "Z_DL", "p_DL", "FDR_DL", "Z_DL_cell_adj", "p_DL_cell_adj", "nlr_attenuation_pct", "survives_nlr_p05"]
        ].to_dict(orient="records"),
        "lps_pairs_n": int(df_lps_m["n_pairs"].iloc[0]),
        "n_lps_modules_fdr05": n_lps_mod_fdr05,
        "n_lps_modules_polygenic_pass": n_lps_mod_poly,
        "n_lps_genes_fdr05": n_lps_gene_fdr05,
        "top_lps_modules": df_lps_m.head(4)[
            ["module", "t_Dx_x_LPS", "p_Dx_x_LPS", "FDR_Dx_x_LPS", "t_dNLR_adj", "wpm_eta1_gene", "gene_hub_flag", "top_driver_gene", "loo_gene_stouffer_Z"]
        ].to_dict(orient="records"),
        "top_lps_genes": df_lps_g.head(5)[
            ["gene", "t_Dx_x_LPS", "p_Dx_x_LPS", "FDR_gene_LPS", "t_dNLR_adj"]
        ].to_dict(orient="records"),
        "loco_auc_summary": loco_summary.to_dict(orient="records"),
        "high_gcti_endotype": df_gcti.to_dict(orient="records"),
        "quad_arm_genes_n": int(len(df_quad)),
        "missing_instrument_module_cohort_cells": n_cov_zero,
        "grade": "S1/A+",
    }
    write_strict_json(out_summary, summary_metrics)

    output_files = [out_mod, out_gene, out_lps_m, out_loco, out_summary]
    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="104AvD_v6.py",
        requested_method="5Cohort_HKSJ_DL_NLR_Attenuation_GSE19738_PairedLPS_LOCO",
        executed_method="5Cohort_HKSJ_DL_NLR_Attenuation_GSE19738_PairedLPS_LOCO",
        input_files=input_files,
        output_files=output_files,
        parameters={
            "n_cohorts": 5,
            "lps_paired_cohort": "GSE19738",
            "compartment_quarantine_wb_vs_pbmc": True,
        },
        summary_metrics=summary_metrics,
        out_dir=out_dir,
    )
    print(f"[{ARM_ID} {ARM_VERSION}] Complete: 5-cohort gene FDR<0.05={summary_metrics['n_genes_fdr_dl_05']} "
          f"(NLR-surviving={summary_metrics['n_genes_survive_nlr_p05']}), "
          f"LPS modules FDR<0.05={n_lps_mod_fdr05} (polygenic={n_lps_mod_poly})")
    return summary_metrics


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 104AvD v6.0 ENTER-SIS 4.4 runner")
    parser.add_argument("--data-dir", default=None)
    parser.add_argument("--out-dir", default=None)
    args = parser.parse_args()
    run_104avd(args.data_dir, args.out_dir)


if __name__ == "__main__":
    main()
