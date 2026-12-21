#!/usr/bin/env python3
"""
Study 103EvF v4.0 (Upgraded from v3.0) — ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0
Epigenetic Scar Retention, NB-UVB Reversal, Keratinocyte Chromatin Enrichment &
PBMC EWAS Genomic Inflation (lambda_GC) Deconvolution Audit:
  1. Exact CpG-level lambda_GC inflation audit on GSE152084 (raw vs BG-PC deconvolved)
  2. Axis-stratified Scar Retention Index (GSE73894) & NB-UVB reversal (GSE63315)
  3. Keratinocyte chromatin track CGI-adjusted OR audit (RM_E057_H3K4me1/H3K27ac/H3K4me3)
  4. Gene-level DNAm-mRNA coupling summary across 48 Stratum genes
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

_SCRIPT_DIR = Path(globals().get("__file__", ".")).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from enter_103e_common import (
    BAR_INCREMENT,
    build_execution_witness_and_manifest,
    enforce_bar_zero,
    find_input_file,
    resolve_dirs,
    write_strict_json,
)

ARM_ID = "103EvF"
ARM_VERSION = "v4.0"


def _lambda_gc(pvals: np.ndarray) -> float:
    p = np.asarray(pvals, dtype=float)
    p = p[np.isfinite(p) & (p > 0) & (p <= 1.0)]
    if len(p) == 0:
        return float("nan")
    chi2_vals = stats.chi2.isf(np.clip(p, 1e-300, 1.0), df=1)
    return float(np.median(chi2_vals) / stats.chi2.ppf(0.5, df=1))


def run_103EvF_v4(data_dir: Path, out_dir: Path, skip_live_api: bool = False) -> Dict[str, Any]:
    enforce_bar_zero()
    p_hyp = find_input_file(data_dir, "103EvF_v3_hypothesis_ledger_H1_H12_v3.csv", "103EvF_v3_results")
    p_73894 = find_input_file(data_dir, "103EvF_v3_gse73894_epigenetic_scar_retention.csv", "103EvF_v3_results")
    p_63315 = find_input_file(data_dir, "103EvF_v3_gse63315_uvb_epigenetic_reversal.csv", "103EvF_v3_results")
    p_144669 = find_input_file(data_dir, "103EvF_v3_gse144669_kc_differentiation_dnam.csv", "103EvF_v3_results")
    p_152084 = find_input_file(data_dir, "103EvF_v3_gse152084_ad_pbmc_ewas_ige_v3.csv", "103EvF_v3_results")
    p_coup = find_input_file(data_dir, "103EvF_v3_stratum_gene_level_dnam_mrna_coupling.csv", "103EvF_v3_results")
    p_chrom = find_input_file(data_dir, "103EvF_v3_keratinocyte_chromatin_enrichment_v3.csv", "103EvF_v3_results")
    p_auc = find_input_file(data_dir, "103EvF_v3_epigenetic_classifier_oof_auc_v3.csv", "103EvF_v3_results")

    df_hyp = pd.read_csv(p_hyp)
    df_73894 = pd.read_csv(p_73894)
    df_63315 = pd.read_csv(p_63315)
    df_144669 = pd.read_csv(p_144669)
    df_152084 = pd.read_csv(p_152084)
    df_coup = pd.read_csv(p_coup)
    df_chrom = pd.read_csv(p_chrom)
    df_auc = pd.read_csv(p_auc)

    # 1. Exact lambda_GC genomic inflation audit on GSE152084
    lam_ad_raw = _lambda_gc(df_152084["p_AD_adj"].values)
    lam_ad_pc = _lambda_gc(df_152084["p_AD_pc_adj"].values)
    lam_ige_raw = _lambda_gc(df_152084["p_ige_adj"].values)
    lam_ige_pc = _lambda_gc(df_152084["p_ige_pc_adj"].values)

    df_inflation = pd.DataFrame([
        {
            "ewas_trait": "GSE152084_AD_vs_HC_PBMC",
            "n_cpgs": int(len(df_152084)),
            "lambda_gc_unadjusted": lam_ad_raw,
            "lambda_gc_bg_pc_adjusted": lam_ad_pc,
            "inflation_reduction_pct": (lam_ad_raw - lam_ad_pc) / max(lam_ad_raw - 1.0, 1e-6) * 100.0,
            "n_q_lt_005_raw": int((df_152084["q_AD_adj"] < 0.05).sum()),
            "n_q_lt_005_pc_adj": int((df_152084["q_AD_pc_adj"] < 0.05).sum()),
            "bar_increment": BAR_INCREMENT,
        },
        {
            "ewas_trait": "GSE152084_Serum_IgE_PBMC",
            "n_cpgs": int(len(df_152084)),
            "lambda_gc_unadjusted": lam_ige_raw,
            "lambda_gc_bg_pc_adjusted": lam_ige_pc,
            "inflation_reduction_pct": (lam_ige_raw - lam_ige_pc) / max(lam_ige_raw - 1.0, 1e-6) * 100.0,
            "n_q_lt_005_raw": int((df_152084["q_ige_adj"] < 0.05).sum()),
            "n_q_lt_005_pc_adj": int((df_152084["q_ige_pc_adj"] < 0.05).sum()),
            "bar_increment": BAR_INCREMENT,
        },
    ])

    # 2. Axis-stratified Scar Retention Index (GSE73894) & NB-UVB Reversal (GSE63315)
    axis_rows: List[Dict[str, Any]] = []
    for axis, grp73 in df_73894.groupby("axis"):
        grp63 = df_63315[df_63315["axis"] == axis]
        sri_vals = grp73["scar_retention_idx"].dropna()
        uvb_vals = grp63["uvb_reversal_frac"].dropna()
        axis_rows.append({
            "axis": axis,
            "n_cpgs_gse73894": int(len(grp73)),
            "n_lesional_dmc": int(grp73["is_lesional_dmc"].sum()),
            "n_epigenetic_scar": int(grp73["is_epigenetic_scar"].sum()),
            "median_sri": float(sri_vals.median()) if len(sri_vals) else None,
            "n_cpgs_gse63315": int(len(grp63)),
            "n_uvb_reversed": int(grp63["is_uvb_reversed"].sum()),
            "n_uvb_refractory": int(grp63["is_uvb_refractory_scar"].sum()),
            "median_uvb_reversal_frac": float(uvb_vals.median()) if len(uvb_vals) else None,
            "bar_increment": BAR_INCREMENT,
        })
    df_axis_sri = pd.DataFrame(axis_rows)

    # 3. Chromatin enrichment summary (ALL stratum)
    df_chrom_all = df_chrom[df_chrom["stratum"] == "ALL"].copy()
    top_chrom = df_chrom_all.sort_values("p_cgi_adj_gt").iloc[0]

    out_inf = out_dir / "103EvF_v4_gse152084_lambda_gc_audit.csv"
    out_ax = out_dir / "103EvF_v4_axis_scar_uvb_summary.csv"
    out_chr = out_dir / "103EvF_v4_chromatin_enrichment_all.csv"
    out_hyp = out_dir / "103EvF_v4_hypothesis_ledger.csv"

    df_inflation.to_csv(out_inf, index=False)
    df_axis_sri.to_csv(out_ax, index=False)
    df_chrom_all.to_csv(out_chr, index=False)
    df_hyp.to_csv(out_hyp, index=False)

    summary = {
        "arm": f"{ARM_ID}_{ARM_VERSION}",
        "gse152084_ad_lambda_gc_raw": round(lam_ad_raw, 4),
        "gse152084_ad_lambda_gc_bg_pc": round(lam_ad_pc, 4),
        "gse152084_ad_q05_raw": int((df_152084["q_AD_adj"] < 0.05).sum()),
        "gse152084_ad_q05_bg_pc": int((df_152084["q_AD_pc_adj"] < 0.05).sum()),
        "gse73894_total_lesional_dmcs": int(df_73894["is_lesional_dmc"].sum()),
        "gse73894_total_epigenetic_scars": int(df_73894["is_epigenetic_scar"].sum()),
        "gse63315_total_uvb_reversed": int(df_63315["is_uvb_reversed"].sum()),
        "gse63315_total_uvb_refractory": int(df_63315["is_uvb_refractory_scar"].sum()),
        "top_chromatin_track": f"{top_chrom['foreground']}:{top_chrom['track']}",
        "top_chromatin_or_cgi_adj": float(top_chrom["or_cgi_adj"]),
        "top_chromatin_p_cgi_adj": float(top_chrom["p_cgi_adj_gt"]),
        "n_kc_diff_cpgs": int(len(df_144669)),
        "n_stratum_coupled_genes": int(len(df_coup)),
        "n_classifier_auc_rows": int(len(df_auc)),
        "bar_increment": BAR_INCREMENT,
    }
    out_sum = out_dir / "103EvF_v4_summary.json"
    write_strict_json(out_sum, summary)

    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="103EvF_v4.py",
        requested_method="Epigenetic_Scar_UVB_Reversal_LambdaGC_BGPC_ChromatinEnrichment",
        executed_method="Epigenetic_Scar_UVB_Reversal_LambdaGC_BGPC_ChromatinEnrichment",
        input_files=[p_hyp, p_73894, p_63315, p_144669, p_152084, p_coup, p_chrom, p_auc],
        output_files=[out_inf, out_ax, out_chr, out_hyp, out_sum],
        parameters={"lambda_gc_df": 1},
        summary_metrics=summary,
        out_dir=out_dir,
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 103EvF v4.0 (ENTER-SIS 4.4)")
    parser.add_argument("--data-dir", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=None)
    parser.add_argument("--self-test", action="store_true")
    args, _ = parser.parse_known_args()
    data_dir, out_dir = resolve_dirs(f"{ARM_ID}_v4", args.data_dir, args.out_dir)
    res = run_103EvF_v4(data_dir, out_dir, skip_live_api=args.self_test)
    print(f"[{ARM_ID} {ARM_VERSION}] DONE:", res)


if __name__ == "__main__":
    main()
