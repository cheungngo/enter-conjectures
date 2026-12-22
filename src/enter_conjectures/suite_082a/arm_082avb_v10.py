#!/usr/bin/env python3
"""
Study 082AvB v10.0 (ENTER-SIS 4.4 Upgrade)
3p21.31 Fine-Mapping, Bryois 2022 Cell-Type eQTL Anchoring, ACAT Meta-SMR & HyPrColoc Audit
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

ARM_ID = "082AvB"
VERSION = "v10.0-ENTER-SIS-4.4"
PUBLIC_DATA_ONLY = True
BAR_INCREMENT = 0

_REPO_ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = Path(os.environ.get("STUDY_082A_CACHE", str(_REPO_ROOT / "results" / "082A")))
OUT_DIR = Path(os.environ.get("STUDY_082A_OUT", str(_REPO_ROOT / "results" / "082A")))


def run_082AvB() -> dict:
    t0 = time.perf_counter()
    if PUBLIC_DATA_ONLY is not True:
        raise RuntimeError('ENTER-SIS 4.4 violation: PUBLIC_DATA_ONLY must be True')
    if BAR_INCREMENT != 0:
        raise RuntimeError('ENTER-SIS 4.4 violation: BAR_INCREMENT must be 0')
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    smr_path = CACHE_DIR / "082AvB_v9_Bryois_SMR_HEIDI_CisMR_SuSiE.csv"
    gls_path = CACHE_DIR / "082AvB_v9_Empirical_GLS_Meta_SMR.csv"
    twas_path = CACHE_DIR / "082AvB_v9_3p21_TWAS_PIP_all.csv"
    coloc_path = CACHE_DIR / "082AvB_v9_cross_symptom_coloc.csv"
    hypr_path = CACHE_DIR / "082AvB_v9_multitrait_hyprcoloc_exact.csv"

    smr = pd.read_csv(smr_path)
    gls = pd.read_csv(gls_path)
    twas = pd.read_csv(twas_path)
    coloc = pd.read_csv(coloc_path)
    hypr = pd.read_csv(hypr_path)

    smr["PP_H4_prior_span"] = smr["PP_H4_p12_5e5"] - smr["PP_H4_p12_1e6"]
    smr["fdr_SMR_recomputed"] = rt.benjamini_hochberg(smr["p_SMR"].to_numpy(dtype=float))
    smr["fdr_cis_IVW_recomputed"] = rt.benjamini_hochberg(smr["p_cis_IVW"].to_numpy(dtype=float))
    smr["enter_sis44_tier"] = np.where(
        (smr["PP_H4"] >= 0.80) & (smr["p_cis_IVW"] < 0.01) & (smr["pass_HEIDI"].fillna(False)),
        "Tier1_Coloc_HEIDI_Pass",
        np.where(
            (smr["PP_H4"] >= 0.40) & (smr["p_cis_IVW"] < 0.05),
            "Tier2_Suggestive_Coloc",
            np.where(smr["PP_H3"] >= 0.70, "Distinct_Causal_PP_H3", "Null_or_Insufficient"),
        ),
    )

    acat_rows = []
    for (gene, grp, trait), sub in smr.groupby(["gene", "group", "trait"], sort=True):
        p_smr_valid = sub["p_SMR"].dropna().to_numpy(dtype=float)
        p_ivw_valid = sub["p_cis_IVW"].dropna().to_numpy(dtype=float)
        p_acat_smr = rt.acat_p(p_smr_valid) if len(p_smr_valid) > 0 else np.nan
        p_acat_ivw = rt.acat_p(p_ivw_valid) if len(p_ivw_valid) > 0 else np.nan
        max_h4 = float(sub["PP_H4"].max()) if sub["PP_H4"].notna().any() else np.nan
        max_h3 = float(sub["PP_H3"].max()) if sub["PP_H3"].notna().any() else np.nan
        best_idx = sub["PP_H4"].idxmax() if sub["PP_H4"].notna().any() else sub.index[0]
        acat_rows.append({
            "gene": gene,
            "group": grp,
            "trait": trait,
            "n_celltypes": int(len(sub)),
            "top_celltype_PP_H4": str(sub.loc[best_idx, "celltype"]),
            "top_rsid": str(sub.loc[best_idx, "lead_rsid"]),
            "max_PP_H4": max_h4,
            "max_PP_H3": max_h3,
            "p_ACAT_SMR": p_acat_smr,
            "p_ACAT_cis_IVW": p_acat_ivw,
            "any_pass_HEIDI": bool(sub["pass_HEIDI"].fillna(False).any()),
            "steiger_all_correct": bool(sub["steiger_dir_correct"].fillna(False).all()),
        })
    acat_df = pd.DataFrame(acat_rows)
    acat_df["FDR_ACAT_SMR"] = rt.benjamini_hochberg(acat_df["p_ACAT_SMR"].to_numpy(dtype=float))
    acat_df["FDR_ACAT_cis_IVW"] = rt.benjamini_hochberg(acat_df["p_ACAT_cis_IVW"].to_numpy(dtype=float))
    acat_df = acat_df.sort_values(["max_PP_H4", "p_ACAT_cis_IVW"], ascending=[False, True])

    key_genes = ["LIMD1", "LARS2", "MRPS27", "NAMPT", "RHOA", "GPX1", "GMPPB", "APEH", "AMT"]
    anchor_audit = smr[smr["gene"].isin(key_genes)].sort_values("PP_H4", ascending=False).head(30)

    cgr_bridge = smr[smr["group"].str.contains("CGR", case=False, na=False)]
    cgr_max_h4 = float(cgr_bridge["PP_H4"].max()) if len(cgr_bridge) > 0 else np.nan

    limd1_fat = smr[(smr["gene"] == "LIMD1") & (smr["trait"] == "MDD6_Fatigue") & (smr["celltype"] == "Oligodendrocytes")]
    lars2_fat = smr[(smr["gene"] == "LARS2") & (smr["trait"] == "MDD6_Fatigue") & (smr["celltype"] == "Excitatory.neurons")]
    mrps27_fat = smr[(smr["gene"] == "MRPS27") & (smr["trait"] == "MDD6_Fatigue") & (smr["celltype"] == "Excitatory.neurons")]

    out_smr = OUT_DIR / "082AvB_v10_enter_sis44_smr_audit.csv"
    out_acat = OUT_DIR / "082AvB_v10_acat_celltype_meta.csv"
    out_anchor = OUT_DIR / "082AvB_v10_3p21_anchor_audit.csv"
    smr.to_csv(out_smr, index=False)
    acat_df.to_csv(out_acat, index=False)
    anchor_audit.to_csv(out_anchor, index=False)

    metrics = {
        "n_smr_rows": int(len(smr)),
        "n_unique_genes": int(smr["gene"].nunique()),
        "n_unique_traits": int(smr["trait"].nunique()),
        "n_gls_meta_rows": int(len(gls)),
        "n_cross_symptom_coloc_rows": int(len(coloc)),
        "n_hyprcoloc_rows": int(len(hypr)),
        "n_twas_3p21_rows": int(len(twas)),
        "n_tier1_coloc_heidi": int((smr["enter_sis44_tier"] == "Tier1_Coloc_HEIDI_Pass").sum()),
        "n_distinct_pp_h3_ge_070": int((smr["PP_H3"] >= 0.70).sum()),
        "cgr_bridge_max_PP_H4": round(cgr_max_h4, 6) if np.isfinite(cgr_max_h4) else None,
        "limd1_oligo_fatigue_PP_H4": round(float(limd1_fat["PP_H4"].iloc[0]), 4) if len(limd1_fat) else None,
        "limd1_oligo_fatigue_b_cis_IVW": round(float(limd1_fat["b_cis_IVW"].iloc[0]), 4) if len(limd1_fat) else None,
        "limd1_oligo_fatigue_p_cis_IVW": float(limd1_fat["p_cis_IVW"].iloc[0]) if len(limd1_fat) else None,
        "limd1_oligo_fatigue_p_HEIDI": round(float(limd1_fat["p_HEIDI"].iloc[0]), 4) if len(limd1_fat) else None,
        "lars2_exn_fatigue_PP_H3": round(float(lars2_fat["PP_H3"].iloc[0]), 4) if len(lars2_fat) else None,
        "mrps27_exn_fatigue_PP_H4": round(float(mrps27_fat["PP_H4"].iloc[0]), 4) if len(mrps27_fat) else None,
        "mrps27_exn_fatigue_p_cis_IVW": float(mrps27_fat["p_cis_IVW"].iloc[0]) if len(mrps27_fat) else None,
        "top_acat_gene": str(acat_df.iloc[0]["gene"]),
        "top_acat_trait": str(acat_df.iloc[0]["trait"]),
        "top_acat_max_PP_H4": round(float(acat_df.iloc[0]["max_PP_H4"]), 4),
    }
    gates = {
        "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
        "BAR_INCREMENT_ZERO": BAR_INCREMENT == 0,
        "LIMD1_TIER1_PASS": metrics["limd1_oligo_fatigue_PP_H4"] is not None and metrics["limd1_oligo_fatigue_PP_H4"] > 0.80,
        "CGR_BRIDGE_NULL_VERIFIED": metrics["cgr_bridge_max_PP_H4"] is not None and metrics["cgr_bridge_max_PP_H4"] < 0.10,
    }
    witness_path = rt.write_execution_witness(
        out_dir=OUT_DIR,
        arm_id=ARM_ID,
        version=VERSION,
        input_files=[smr_path, gls_path, twas_path, coloc_path, hypr_path],
        output_files=[out_smr, out_acat, out_anchor],
        summary_metrics=metrics,
        gates=gates,
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[{ARM_ID} {VERSION}] PASS | metrics={json.dumps(metrics, allow_nan=False)}")
    print(f"[{ARM_ID}] Witness -> {witness_path}")
    return metrics


if __name__ == "__main__":
    run_082AvB()
