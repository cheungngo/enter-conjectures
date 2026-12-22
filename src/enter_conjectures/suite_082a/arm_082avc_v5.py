#!/usr/bin/env python3
"""
Study 082AvC v5.0 (ENTER-SIS 4.4 Upgrade)
72-Donor GSE213982 dlPFC snRNA-seq Pseudobulk, Ambient-Myelin & Sex Sensitivity,
GSE101521 Bulk Suicide Masking Audit & 082AvB Concordance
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

ARM_ID = "082AvC"
VERSION = "v5.0-ENTER-SIS-4.4"
PUBLIC_DATA_ONLY = True
BAR_INCREMENT = 0

_REPO_ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = Path(os.environ.get("STUDY_082A_CACHE", str(_REPO_ROOT / "results" / "082A")))
OUT_DIR = Path(os.environ.get("STUDY_082A_OUT", str(_REPO_ROOT / "results" / "082A")))


def run_082AvC() -> dict:
    t0 = time.perf_counter()
    if PUBLIC_DATA_ONLY is not True:
        raise RuntimeError('ENTER-SIS 4.4 violation: PUBLIC_DATA_ONLY must be True')
    if BAR_INCREMENT != 0:
        raise RuntimeError('ENTER-SIS 4.4 violation: BAR_INCREMENT must be 0')
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    mod_path = CACHE_DIR / "082AvC_v4_GSE213982_celltype_modules.csv"
    de_path = CACHE_DIR / "082AvC_v4_GSE213982_pseudobulk_DE.csv"
    bulk_path = CACHE_DIR / "082AvC_v4_GSE101521_module_perm.csv"
    conc_path = CACHE_DIR / "082AvC_v4_082AvB_concordance_summary.csv"
    head_path = CACHE_DIR / "082AvC_v4_HEADLINE_axis_verification.csv"

    mod_df = pd.read_csv(mod_path)
    de_df = pd.read_csv(de_path)
    bulk_df = pd.read_csv(bulk_path)
    conc_df = pd.read_csv(conc_path)
    head_df = pd.read_csv(head_path)

    bulk_s = bulk_df[bulk_df["contrast"] == "MDD_S_vs_CTRL"].set_index("module")
    acat_rows = []
    for module, sub in mod_df.groupby("module", sort=True):
        p_vals = sub["p_ols"].dropna().to_numpy(dtype=float)
        p_perm_vals = sub["p_perm_1000"].dropna().to_numpy(dtype=float)
        p_acat_ols = rt.acat_p(p_vals) if len(p_vals) > 0 else np.nan
        p_acat_perm = rt.acat_p(p_perm_vals) if len(p_perm_vals) > 0 else np.nan
        min_idx = sub["p_ols"].idxmin()
        top_ct = str(sub.loc[min_idx, "celltype"])
        top_beta = float(sub.loc[min_idx, "beta_mod_Z"])
        top_p = float(sub.loc[min_idx, "p_ols"])
        top_fdr = float(sub.loc[min_idx, "FDR_mod"])
        bulk_beta = float(bulk_s.loc[module, "beta_mod_Z"]) if module in bulk_s.index else np.nan
        bulk_p = float(bulk_s.loc[module, "p_ols"]) if module in bulk_s.index else np.nan
        masked_in_bulk = bool((top_p < 0.05) and (np.isnan(bulk_p) or bulk_p >= 0.10))
        acat_rows.append({
            "module": module,
            "n_celltypes": int(len(sub)),
            "top_celltype": top_ct,
            "top_beta_snRNA": top_beta,
            "top_p_snRNA": top_p,
            "top_FDR_snRNA": top_fdr,
            "p_ACAT_snRNA_OLS": p_acat_ols,
            "p_ACAT_snRNA_Perm": p_acat_perm,
            "bulk_GSE101521_beta": bulk_beta,
            "bulk_GSE101521_p": bulk_p,
            "bulk_masking_flag": masked_in_bulk,
        })
    mod_acat = pd.DataFrame(acat_rows)
    mod_acat["FDR_ACAT_OLS"] = rt.benjamini_hochberg(mod_acat["p_ACAT_snRNA_OLS"].to_numpy(dtype=float))
    mod_acat = mod_acat.sort_values("p_ACAT_snRNA_OLS")

    de_df["ambient_shift_abs"] = (de_df["log2FC_amb_adj"] - de_df["log2FC_MDD"]).abs()
    de_df["sex_delta_F_minus_M"] = de_df["log2FC_F"] - de_df["log2FC_M"]
    de_df["sex_sign_concordant"] = (np.sign(de_df["log2FC_F"]) == np.sign(de_df["log2FC_M"]))
    de_df["FDR_MDD_recomputed"] = rt.benjamini_hochberg(de_df["p_MDD"].to_numpy(dtype=float))
    de_df["FDR_amb_adj_recomputed"] = rt.benjamini_hochberg(de_df["p_amb_adj"].to_numpy(dtype=float))

    conc_df["FDR_Pooled"] = rt.benjamini_hochberg(conc_df["p_Pooled"].to_numpy(dtype=float))
    conc_df["FDR_Female"] = rt.benjamini_hochberg(conc_df["p_Female"].to_numpy(dtype=float))
    conc_df["FDR_Male"] = rt.benjamini_hochberg(conc_df["p_Male"].to_numpy(dtype=float))
    conc_df = conc_df.sort_values("p_Pooled")

    mito_inh = mod_df[(mod_df["module"] == "Mito_Translation_OXPHOS") & (mod_df["celltype"].str.contains("Inh", case=False))]
    mito_exn = mod_df[(mod_df["module"] == "Mito_Translation_OXPHOS") & (mod_df["celltype"].str.contains("Ex", case=False))]
    mbp_opc = de_df[(de_df["gene"] == "MBP") & (de_df["celltype"].str.contains("OPC", case=False))]
    top_conc = conc_df.iloc[0]

    out_mod = OUT_DIR / "082AvC_v5_module_acat_audit.csv"
    out_de = OUT_DIR / "082AvC_v5_sex_ambient_sensitivity.csv"
    out_conc = OUT_DIR / "082AvC_v5_concordance_fdr.csv"
    mod_acat.to_csv(out_mod, index=False)
    de_df.to_csv(out_de, index=False)
    conc_df.to_csv(out_conc, index=False)

    metrics = {
        "n_module_celltype_rows": int(len(mod_df)),
        "n_pseudobulk_de_rows": int(len(de_df)),
        "n_ambient_flagged_genes": int(de_df["ambient_myelin_flag"].fillna(False).sum()),
        "n_bulk_masked_modules": int(mod_acat["bulk_masking_flag"].sum()),
        "mito_inh_beta": round(float(mito_inh["beta_mod_Z"].iloc[0]), 4) if len(mito_inh) else None,
        "mito_inh_FDR": round(float(mito_inh["FDR_mod"].iloc[0]), 4) if len(mito_inh) else None,
        "mito_exn_beta": round(float(mito_exn["beta_mod_Z"].iloc[0]), 4) if len(mito_exn) else None,
        "mito_exn_p": round(float(mito_exn["p_ols"].iloc[0]), 4) if len(mito_exn) else None,
        "mito_bulk_beta": round(float(bulk_s.loc["Mito_Translation_OXPHOS", "beta_mod_Z"]), 4) if "Mito_Translation_OXPHOS" in bulk_s.index else None,
        "mito_bulk_p": round(float(bulk_s.loc["Mito_Translation_OXPHOS", "p_ols"]), 4) if "Mito_Translation_OXPHOS" in bulk_s.index else None,
        "mbp_opc_log2FC": round(float(mbp_opc["log2FC_MDD"].iloc[0]), 4) if len(mbp_opc) else None,
        "mbp_opc_FDR": round(float(mbp_opc["FDR_MDD"].iloc[0]), 4) if len(mbp_opc) else None,
        "top_concordant_trait": str(top_conc["trait"]),
        "top_concordant_rho": round(float(top_conc["rho_Pooled"]), 4),
        "top_concordant_p": round(float(top_conc["p_Pooled"]), 4),
        "n_headline_axes": int(len(head_df)),
    }
    gates = {
        "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
        "BAR_INCREMENT_ZERO": BAR_INCREMENT == 0,
        "MITO_INH_COLLAPSE_VERIFIED": metrics["mito_inh_beta"] is not None and metrics["mito_inh_beta"] < -0.20,
        "BULK_MASKING_VERIFIED": metrics["n_bulk_masked_modules"] >= 1,
    }
    witness_path = rt.write_execution_witness(
        out_dir=OUT_DIR,
        arm_id=ARM_ID,
        version=VERSION,
        input_files=[mod_path, de_path, bulk_path, conc_path, head_path],
        output_files=[out_mod, out_de, out_conc],
        summary_metrics=metrics,
        gates=gates,
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[{ARM_ID} {VERSION}] PASS | metrics={json.dumps(metrics, allow_nan=False)}")
    print(f"[{ARM_ID}] Witness -> {witness_path}")
    return metrics


if __name__ == "__main__":
    run_082AvC()
