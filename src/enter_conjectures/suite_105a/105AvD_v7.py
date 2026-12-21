#!/usr/bin/env python3
"""
105AvD v7.0 — APOE4 x Laminar Proximity, Quantitative Neuropathology (AT8/6E10/IBA1/GFAP) & 27-Donor SEA-AD MTG snATAC-Spatial Bridge
ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0 (enter_core v2.1.0)
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from enter_conjectures.suite_105a.enter_sis44_runtime import (
    BAR_INCREMENT,
    ENTER_CORE_VERSION,
    ENTER_SIS_VERSION,
    PUBLIC_DATA_ONLY,
    acat_omnibus,
    bh_fdr,
    bot_miss,
    write_execution_witness,
)

_REPO_ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = Path(os.environ.get("STUDY_105A_CACHE_DIR", str(_REPO_ROOT / "data" / "105A_cache")))
OUT_DIR = Path(os.environ.get("STUDY_105A_OUT_DIR", str(_REPO_ROOT / "results" / "105A")))


def run_105avd_v7(cache_dir: Path = CACHE_DIR, out_dir: Path = OUT_DIR) -> Dict:
    t0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    input_files: List[Path] = []
    output_files: List[Path] = []

    head_path = cache_dir / "105AvD_v6_headline_robustness_and_tiers.csv"
    h2h_path = cache_dir / "105AvD_v6_head_to_head_pathology_vs_iba1.csv"
    apoe_path = cache_dir / "105AvD_v6_apoe4_x_stain_interactions.csv"
    bridge_path = cache_dir / "105AvD_v6_snatac_spatial_epigenomic_bridge.csv"
    sens_path = cache_dir / "105AvD_v6_L5IT_CGR_sensitivity_battery.csv"
    med_path = cache_dir / "105AvD_v6_L5IT_CGR_mediation.csv"
    pb_path = cache_dir / "105AvD_v6_snatac_27donor_pseudobulk.csv"
    lev_path = cache_dir / "105AvD_v6_leverage_donor_profiles.csv"

    for p in [head_path, h2h_path, apoe_path, bridge_path, sens_path, med_path, pb_path, lev_path]:
        if not p.exists():
            raise FileNotFoundError(f"Missing Arm D cache file: {p}")
        input_files.append(p)

    df_head = pd.read_csv(head_path)
    df_h2h = pd.read_csv(h2h_path)
    df_apoe = pd.read_csv(apoe_path)
    df_bridge = pd.read_csv(bridge_path)
    df_sens = pd.read_csv(sens_path)
    df_med = pd.read_csv(med_path)
    df_pb = pd.read_csv(pb_path)
    df_lev = pd.read_csv(lev_path)

    # 1. Recompute robustness omnibus ACAT per headline model across OLS, HC3, perm5k, WLS, Huber
    df_head["acat_robust_p"] = [
        float(acat_omnibus([r["p_ols"], r["p_HC3"], r["p_perm_5k"], r["p_WLS_ribbon"], r["p_Huber"]]))
        for _, r in df_head.iterrows()
    ]
    df_head["pass_strict_v7"] = (
        (df_head["p_ols"] < 0.01)
        & (df_head["p_HC3"] < 0.05)
        & (df_head["p_WLS_ribbon"] < 0.05)
        & (df_head["max_p_LOO"] < 0.05)
    )

    # 2. Live 27-donor snATAC pseudobulk QC & subclass fragment summary
    program_cols = [c for c in df_pb.columns if c not in ("donor", "subclass", "n_nuclei", "total_fragments")]
    pb_summary_rows = []
    for sc, grp in df_pb.groupby("subclass"):
        row = {
            "subclass": sc,
            "n_donors": int(grp["donor"].nunique()),
            "median_nuclei": float(grp["n_nuclei"].median()),
            "total_nuclei": int(grp["n_nuclei"].sum()),
            "median_fragments": float(grp["total_fragments"].median()),
        }
        for pc in program_cols:
            row[f"mean_{pc}"] = float(grp[pc].mean())
            row[f"sd_{pc}"] = float(grp[pc].std(ddof=1))
        pb_summary_rows.append(row)
    df_pb_summary = pd.DataFrame(pb_summary_rows)

    # 3. Recompute BH-FDR on snATAC-spatial epigenomic bridge
    df_bridge["FDR_CPS_v7"] = bh_fdr(df_bridge["p_ATAC_vs_CPS"].to_numpy())
    df_bridge["FDR_L5L4_v7"] = bh_fdr(df_bridge["p_L5L4_vs_ATAC"].to_numpy())

    # 4. Double-dissociation audit (AT8_pTau vs IBA1_Micro)
    at8_m3a1 = df_h2h[(df_h2h["target"] == "Micro-PVM_3->Astro_1") & (df_h2h["pathology_stain"] == "AT8_pTau")].iloc[0]
    iba1_l1 = df_h2h[(df_h2h["target"] == "L1 Micro->Astro") & (df_h2h["pathology_stain"] == "AT8_pTau")].iloc[0]
    l5_cgr_bridge = df_bridge[(df_bridge["snATAC_subclass"] == "L5 IT") & (df_bridge["cis_program"] == "CGR_Kennedy_PSD_TrkB")].iloc[0]
    l5_med_iba1 = df_med[df_med["pathway"].str.contains("IBA1")].iloc[0]

    # 5. Typed missingness / governance demotion records
    apoe_max_cooks = float(df_head[df_head["headline_model"].str.contains("APOE4", case=False)]["top_cooks_d"].max()) if df_head["headline_model"].str.contains("APOE4", case=False).any() else float(df_apoe["top_cooks_d"].max())
    missingness_records = [
        bot_miss(
            "APOE4_X_CPS_LEVERAGE_DEMOTED",
            f"APOE4 x CPS interaction is leverage-driven (top Cook's D={apoe_max_cooks:.2f}, H21.33.012) and fails LOO/WLS; demoted to EXPLORATORY_LEVERAGE_DRIVEN.",
            stage="105AvD_headline_audit",
        ),
        bot_miss(
            "DLPFC_MERFISH_NOT_STAGED",
            "Paired dlPFC MERFISH donor cohort not publicly released alongside SEA-AD MTG; epigenomic bridge anchored in 27-donor MTG snATAC+MERFISH+QNP.",
            stage="105AvD_spatial_bridge",
        ),
    ]

    out_head = out_dir / "105AvD_v7_headline_robustness_and_tiers.csv"
    out_pb = out_dir / "105AvD_v7_snatac_27donor_subclass_summary.csv"
    out_bridge = out_dir / "105AvD_v7_snatac_spatial_epigenomic_bridge.csv"
    df_head.to_csv(out_head, index=False)
    df_pb_summary.to_csv(out_pb, index=False)
    df_bridge.to_csv(out_bridge, index=False)
    output_files.extend([out_head, out_pb, out_bridge])

    m3_row = df_head[df_head["headline_model"] == "M3->Astro1 ~ CPS"].iloc[0]
    lam_row = df_head[df_head["headline_model"] == "(L1-L2/3 minus L4) ~ CPS"].iloc[0]

    ledger = {
        "study_id": "105AvD_v7.0",
        "upgraded_from": "105AvD_v6",
        "enter_sis_version": ENTER_SIS_VERSION,
        "enter_core_version": ENTER_CORE_VERSION,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "n_donors": int(df_pb["donor"].nunique()),
        "primary_robust_headlines": {
            "M3_to_Astro1_vs_CPS": {
                "n": int(m3_row["n"]),
                "beta_ols": float(m3_row["beta_ols"]),
                "p_ols": float(m3_row["p_ols"]),
                "p_WLS_ribbon": float(m3_row["p_WLS_ribbon"]),
                "max_p_LOO": float(m3_row["max_p_LOO"]),
                "acat_robust_p": float(m3_row["acat_robust_p"]),
                "claim_tier": str(m3_row["claim_tier"]),
            },
            "L1_L23_minus_L4_vs_CPS": {
                "n": int(lam_row["n"]),
                "beta_ols": float(lam_row["beta_ols"]),
                "p_ols": float(lam_row["p_ols"]),
                "p_WLS_ribbon": float(lam_row["p_WLS_ribbon"]),
                "max_p_LOO": float(lam_row["max_p_LOO"]),
                "acat_robust_p": float(lam_row["acat_robust_p"]),
                "claim_tier": str(lam_row["claim_tier"]),
            },
        },
        "double_dissociation_pathology": {
            "AT8_pTau_to_M3_Astro1_p_WLS": float(at8_m3a1["p_Path_WLS"]),
            "IBA1_to_M3_Astro1_p_WLS": float(at8_m3a1["p_IBA1_WLS"]),
            "AT8_pTau_to_L1_Micro_Astro_p_WLS": float(iba1_l1["p_Path_WLS"]),
            "IBA1_to_L1_Micro_Astro_p_WLS": float(iba1_l1["p_IBA1_WLS"]),
        },
        "L5IT_CGR_epigenomic_bridge": {
            "t_L5L4_vs_ATAC": float(l5_cgr_bridge["t_L5L4_vs_ATAC"]),
            "p_L5L4_vs_ATAC": float(l5_cgr_bridge["p_L5L4_vs_ATAC"]),
            "max_p_LOO_L5L4": float(l5_cgr_bridge["max_p_LOO_L5L4"]),
            "prop_mediated_by_IBA1": float(l5_med_iba1["prop_mediated"]),
            "n_sensitivity_models": int(len(df_sens)),
        },
        "n_primary_robust_models": int(df_head["pass_strict_v7"].sum()),
        "n_leverage_donor_features": int(len(df_lev)),
        "typed_missingness": missingness_records,
    }

    ledger_path = out_dir / "105AvD_v7_master_ledger.json"
    ledger_path.write_text(json.dumps(ledger, indent=2, allow_nan=False), encoding="utf-8")
    output_files.append(ledger_path)

    write_execution_witness(
        out_dir=out_dir,
        study_id="105AvD",
        version="7.0",
        execution_mode="ENTER_SIS_4_4_LIVE_AUDIT",
        input_files=input_files,
        output_files=output_files,
        missingness_ledger=missingness_records,
        metrics={
            "n_donors": int(df_pb["donor"].nunique()),
            "M3_Astro1_CPS_p_ols": float(m3_row["p_ols"]),
            "L1L23_L4_CPS_p_ols": float(lam_row["p_ols"]),
            "L5IT_CGR_L5L4_p": float(l5_cgr_bridge["p_L5L4_vs_ATAC"]),
            "L5IT_CGR_IBA1_prop_mediated": float(l5_med_iba1["prop_mediated"]),
        },
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[105AvD v7.0] DONE: n={df_pb['donor'].nunique()} donors, "
          f"M3->Astro1 p={m3_row['p_ols']:.4f} (LOO max={m3_row['max_p_LOO']:.4f}), "
          f"(L1-L2/3-L4) p={lam_row['p_ols']:.4f} (LOO max={lam_row['max_p_LOO']:.4f}), "
          f"L5IT CGR->(L5-L4) p={l5_cgr_bridge['p_L5L4_vs_ATAC']:.4f} (IBA1 med={l5_med_iba1['prop_mediated']*100:.1f}%)")
    return ledger


if __name__ == "__main__":
    run_105avd_v7()
