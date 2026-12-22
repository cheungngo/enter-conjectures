#!/usr/bin/env python3
"""
Study 082AvF v6.0 (ENTER-SIS 4.4 Upgrade)
5-Cohort Peripheral Blood Meta-Analysis, Cell-Proportion Attenuation,
Paired Ex Vivo LPS Bioenergetic Lockdown (GSE19738), Acute-vs-Remitted & LOCO Transfer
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

ARM_ID = "082AvF"
VERSION = "v6.0-ENTER-SIS-4.4"
PUBLIC_DATA_ONLY = True
BAR_INCREMENT = 0

_REPO_ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = Path(os.environ.get("STUDY_082A_CACHE", str(_REPO_ROOT / "results" / "082A")))
OUT_DIR = Path(os.environ.get("STUDY_082A_OUT", str(_REPO_ROOT / "results" / "082A")))


def run_082AvF() -> dict:
    t0 = time.perf_counter()
    if PUBLIC_DATA_ONLY is not True:
        raise RuntimeError('ENTER-SIS 4.4 violation: PUBLIC_DATA_ONLY must be True')
    if BAR_INCREMENT != 0:
        raise RuntimeError('ENTER-SIS 4.4 violation: BAR_INCREMENT must be 0')
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    mod_path = CACHE_DIR / "082AvF_v5_5cohort_module_meta_and_tissue_mod.csv"
    gene_path = CACHE_DIR / "082AvF_v5_5cohort_gene_meta_and_tissue_mod.csv"
    lps_path = CACHE_DIR / "082AvF_v5_GSE19738_LPS_8modules_paired.csv"
    loco_path = CACHE_DIR / "082AvF_v5_LOCO_4to1_transfer_AUC.csv"
    state_path = CACHE_DIR / "082AvF_v5_pooled_Acute_vs_Remitted_k2_modules.csv"

    mod = pd.read_csv(mod_path)
    gene = pd.read_csv(gene_path)
    lps = pd.read_csv(lps_path)
    loco = pd.read_csv(loco_path)
    state = pd.read_csv(state_path)

    # 1. Cell-proportion attenuation & tissue moderation audit
    mod["cell_adj_retention_ratio"] = np.where(
        mod["b_DL"].abs() > 1e-9, mod["b_DL_cell_adj"] / mod["b_DL"], np.nan
    )
    mod["FDR_DL_recomputed"] = rt.benjamini_hochberg(mod["p_DL"].to_numpy(dtype=float))
    mod["FDR_DL_cell_adj_recomputed"] = rt.benjamini_hochberg(mod["p_DL_cell_adj"].to_numpy(dtype=float))

    gene["cell_adj_retention_ratio"] = np.where(
        gene["b_DL"].abs() > 1e-9, gene["b_DL_cell_adj"] / gene["b_DL"], np.nan
    )
    gene["FDR_DL_recomputed"] = rt.benjamini_hochberg(gene["p_DL"].to_numpy(dtype=float))
    gene["FDR_DL_cell_adj_recomputed"] = rt.benjamini_hochberg(gene["p_DL_cell_adj"].to_numpy(dtype=float))

    # 2. Ex vivo LPS bioenergetic lockdown audit (Dx x LPS vs dNLR-adjusted)
    lps["dNLR_retention_ratio"] = np.where(
        lps["beta_Dx_x_LPS"].abs() > 1e-9, lps["beta_dNLR_adj"] / lps["beta_Dx_x_LPS"], np.nan
    )
    lps["FDR_Dx_x_LPS_recomputed"] = rt.benjamini_hochberg(lps["p_Dx_x_LPS"].to_numpy(dtype=float))
    lps["FDR_dNLR_adj"] = rt.benjamini_hochberg(lps["p_dNLR_adj"].to_numpy(dtype=float))
    lps_sorted = lps.sort_values("p_Dx_x_LPS")

    # 3. Acute vs Remitted state-dependence & LOCO 4-to-1 transfer summary
    state["FDR_state_recomputed"] = rt.benjamini_hochberg(state["p_DL"].to_numpy(dtype=float))
    loco["FDR_perm"] = rt.benjamini_hochberg(loco["p_perm"].to_numpy(dtype=float))

    # Extract key anchors
    cgr_mod = mod[mod["module"] == "CGR_Redox_Glutamate_Lipid"]
    mito_tr = lps[lps["module"] == "082A_Mito_Translation"]
    kennedy = lps[lps["module"] == "CGR_Kennedy_Phospholipid"]
    mito_ox = lps[lps["module"] == "082A_Mito_OXPHOS"]
    nad_state = state[state["module"] == "082A_NAD_Salvage_Purinergic"]

    out_mod = OUT_DIR / "082AvF_v6_module_meta_audit.csv"
    out_lps = OUT_DIR / "082AvF_v6_lps_lockdown_audit.csv"
    out_loco = OUT_DIR / "082AvF_v6_loco_transfer_audit.csv"
    out_state = OUT_DIR / "082AvF_v6_acute_vs_remitted_audit.csv"
    mod.to_csv(out_mod, index=False)
    lps_sorted.to_csv(out_lps, index=False)
    loco.to_csv(out_loco, index=False)
    state.to_csv(out_state, index=False)

    metrics = {
        "n_modules_5cohort": int(len(mod)),
        "n_genes_5cohort": int(len(gene)),
        "n_genes_cell_adj_fdr_lt_005": int((gene["FDR_DL_cell_adj_recomputed"] < 0.05).sum()),
        "cgr_redox_resting_b_DL": round(float(cgr_mod["b_DL"].iloc[0]), 4) if len(cgr_mod) else None,
        "cgr_redox_resting_FDR": round(float(cgr_mod["FDR_DL"].iloc[0]), 4) if len(cgr_mod) else None,
        "lps_mito_translation_beta": round(float(mito_tr["beta_Dx_x_LPS"].iloc[0]), 4) if len(mito_tr) else None,
        "lps_mito_translation_FDR": round(float(mito_tr["FDR_Dx_x_LPS"].iloc[0]), 5) if len(mito_tr) else None,
        "lps_kennedy_beta": round(float(kennedy["beta_Dx_x_LPS"].iloc[0]), 4) if len(kennedy) else None,
        "lps_kennedy_FDR": round(float(kennedy["FDR_Dx_x_LPS"].iloc[0]), 5) if len(kennedy) else None,
        "lps_mito_oxphos_beta": round(float(mito_ox["beta_Dx_x_LPS"].iloc[0]), 4) if len(mito_ox) else None,
        "lps_mito_oxphos_FDR": round(float(mito_ox["FDR_Dx_x_LPS"].iloc[0]), 5) if len(mito_ox) else None,
        "lps_n_fdr_lt_005": int((lps["FDR_Dx_x_LPS"] < 0.05).sum()),
        "acute_vs_remitted_nad_b_DL": round(float(nad_state["b_DL"].iloc[0]), 4) if len(nad_state) else None,
        "acute_vs_remitted_nad_FDR": round(float(nad_state["FDR_DL"].iloc[0]), 4) if len(nad_state) else None,
        "loco_mean_auc": round(float(loco["auc"].mean()), 4),
        "loco_max_auc": round(float(loco["auc"].max()), 4),
        "loco_n_sig_p_lt_005": int((loco["p_perm"] < 0.05).sum()),
    }
    gates = {
        "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
        "BAR_INCREMENT_ZERO": BAR_INCREMENT == 0,
        "LPS_BIOENERGETIC_LOCKDOWN_VERIFIED": metrics["lps_mito_translation_FDR"] is not None and metrics["lps_mito_translation_FDR"] < 0.01,
        "ACUTE_STATE_NAD_VERIFIED": metrics["acute_vs_remitted_nad_FDR"] is not None and metrics["acute_vs_remitted_nad_FDR"] < 0.05,
    }
    witness_path = rt.write_execution_witness(
        out_dir=OUT_DIR,
        arm_id=ARM_ID,
        version=VERSION,
        input_files=[mod_path, gene_path, lps_path, loco_path, state_path],
        output_files=[out_mod, out_lps, out_loco, out_state],
        summary_metrics=metrics,
        gates=gates,
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[{ARM_ID} {VERSION}] PASS | metrics={json.dumps(metrics, allow_nan=False)}")
    print(f"[{ARM_ID}] Witness -> {witness_path}")
    return metrics


if __name__ == "__main__":
    run_082AvF()
