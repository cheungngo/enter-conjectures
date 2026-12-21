#!/usr/bin/env python3
"""
105AvA v7.0 — Cross-Disorder Spatial Heritability Mapping (gsMap + LOGO-1/2 + Torus Null + MERFISH k=0/k=18)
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
from scipy import stats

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


def run_105ava_v7(cache_dir: Path = CACHE_DIR, out_dir: Path = OUT_DIR) -> Dict:
    t0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    input_files: List[Path] = []
    output_files: List[Path] = []

    logo_path = cache_dir / "105AvA_v6_LOGO_and_conditional_enrichment.csv"
    ortho_path = cache_dir / "105AvA_v6_cross_trait_spatial_orthogonality.csv"
    merfish_r2_path = cache_dir / "105AvA_v6_MERFISH_intrinsic_vs_niche_R2.csv"
    laminar_path = cache_dir / "105AvA_v6_meta_laminar_contrasts.csv"
    twohit_path = cache_dir / "105AvA_v6_disease_state_twohit_test.csv"
    sparsity_path = cache_dir / "105AvA_v6_matched_sparsity_sensitivity.csv"
    raw_donor_path = cache_dir / "105AvA_v6_gsMap_donor_laminar_raw.csv"
    supertype_path = cache_dir / "105AvA_v6_MERFISH_supertype_heritability.csv"

    for p in [
        logo_path, ortho_path, merfish_r2_path, laminar_path,
        twohit_path, sparsity_path, raw_donor_path, supertype_path,
    ]:
        if not p.exists():
            raise FileNotFoundError(f"Missing Arm A cache file: {p}")
        input_files.append(p)

    # 1. Recompute BH-FDR, global FDR, and ACAT omnibus per trait on LOGO/conditional table
    df_logo = pd.read_csv(logo_path)
    df_logo["q_bh_recomp"] = np.nan
    for trait, idx in df_logo.groupby("trait").groups.items():
        df_logo.loc[idx, "q_bh_recomp"] = bh_fdr(df_logo.loc[idx, "p_competitive"].to_numpy())
    df_logo["q_global_recomp"] = bh_fdr(df_logo["p_competitive"].to_numpy())
    df_logo["q_fisher_global_recomp"] = bh_fdr(df_logo["p_fisher"].to_numpy())

    tiers_v7 = []
    for _, r in df_logo.iterrows():
        q_g = float(r["q_global_recomp"])
        p_l1 = float(r["p_LOGO1"]) if pd.notna(r["p_LOGO1"]) else 1.0
        n_hits = int(r["n_hits_Zgt3"])
        if q_g < 0.05 and p_l1 < 0.01 and n_hits >= 3:
            tiers_v7.append("Tier1_Polygenic")
        elif q_g < 0.05:
            tiers_v7.append("Tier2_SingleLocus")
        else:
            tiers_v7.append("Tier3_Null")
    df_logo["tier_v7"] = tiers_v7

    trait_acat_rows = []
    for trait, grp in df_logo.groupby("trait"):
        p_acat = acat_omnibus(grp["p_competitive"].dropna().tolist())
        top_row = grp.sort_values("p_competitive").iloc[0]
        trait_acat_rows.append({
            "trait": trait,
            "n_annotations": int(len(grp)),
            "n_tier1_polygenic": int((grp["tier_v7"] == "Tier1_Polygenic").sum()),
            "n_tier2_single_locus": int((grp["tier_v7"] == "Tier2_SingleLocus").sum()),
            "top_annotation": str(top_row["annotation"]),
            "top_OR_fisher": float(top_row["OR_fisher"]),
            "top_t_competitive": float(top_row["t_competitive"]),
            "top_p_competitive": float(top_row["p_competitive"]),
            "top_q_global": float(top_row["q_global_recomp"]),
            "top_t_LOGO1": float(top_row["t_LOGO1"]),
            "top_dropped_gene": str(top_row["dropped_top1"]),
            "acat_omnibus_p": float(p_acat),
        })
    df_trait_acat = pd.DataFrame(trait_acat_rows).sort_values("acat_omnibus_p").reset_index(drop=True)

    # 2. Cross-trait spatial orthogonality (strictly off-diagonal pairs: trait_1 != trait_2)
    df_ortho = pd.read_csv(ortho_path)
    def _classify_pair(r):
        if r["trait_1"] == r["trait_2"]:
            return "Self_Diagonal"
        pair_set = {r["trait_1"], r["trait_2"]}
        if "AD_Bellenguez" in pair_set and "CDG_2025" in pair_set:
            return "AD_vs_CDG"
        if "AD_Bellenguez" in pair_set:
            return "AD_vs_Psych"
        if "CDG_2025" in pair_set:
            return "CDG_vs_Psych"
        return "Psych_vs_Psych"

    df_ortho["pair_class"] = df_ortho.apply(_classify_pair, axis=1)
    ad_psych = df_ortho[df_ortho["pair_class"] == "AD_vs_Psych"]
    psych_psych = df_ortho[df_ortho["pair_class"] == "Psych_vs_Psych"]
    t_ortho_contrast, p_ortho_contrast = stats.ttest_ind(
        ad_psych["mean_spatial_rho"].to_numpy(),
        psych_psych["mean_spatial_rho"].to_numpy(),
        equal_var=False,
    )

    # 3. MERFISH k=0 vs k=18 intrinsic heritability dilution audit
    df_r2 = pd.read_csv(merfish_r2_path)
    df_r2["intrinsic_retention_ratio_k18_vs_k0"] = df_r2["R2_cell_intrinsic_k18"] / df_r2["R2_cell_intrinsic_k0"]
    df_r2["intrinsic_share_of_full_k0"] = df_r2["R2_cell_intrinsic_k0"] / df_r2["R2_full_model_k0"]
    df_r2["niche_share_of_full_k0"] = df_r2["R2_glial_niche_only_k0"] / df_r2["R2_full_model_k0"]

    # 4. Meta laminar contrasts & typed missingness for spatialLIBD dlPFC
    df_lam = pd.read_csv(laminar_path)
    n_dlpfc_missing = int(df_lam["dlPFC_delta_Z"].isna().sum())
    df_sparsity = pd.read_csv(sparsity_path)

    missingness_records = [
        bot_miss(
            "SPATIALLIBD_DLPFC_NOT_STAGED",
            f"spatialLIBD 12-section dlPFC Visium failed remote fetch in v6 ({n_dlpfc_missing}/20 contrasts missing dlPFC_delta_Z); MTG-only laminar contrasts retained without zero-imputation.",
            stage="105AvA_meta_laminar",
        )
    ]

    out_logo = out_dir / "105AvA_v7_LOGO_and_conditional_enrichment.csv"
    out_acat = out_dir / "105AvA_v7_trait_ACAT_omnibus.csv"
    out_ortho = out_dir / "105AvA_v7_cross_trait_spatial_orthogonality.csv"
    out_r2 = out_dir / "105AvA_v7_MERFISH_intrinsic_vs_niche_R2.csv"
    df_logo.to_csv(out_logo, index=False)
    df_trait_acat.to_csv(out_acat, index=False)
    df_ortho.to_csv(out_ortho, index=False)
    df_r2.to_csv(out_r2, index=False)
    output_files.extend([out_logo, out_acat, out_ortho, out_r2])

    ad_micro = df_logo[(df_logo["trait"] == "AD_Bellenguez") & (df_logo["annotation"] == "Microglial_Chemotaxis_Barrier")].iloc[0]
    bip_cgr = df_logo[(df_logo["trait"] == "BIP_2025") & (df_logo["annotation"] == "CGR_LTP_TrkB_mTOR_Core")].iloc[0]
    scz_cgr = df_logo[(df_logo["trait"] == "SCZ_PGC3") & (df_logo["annotation"] == "CGR_LTP_TrkB_mTOR_Core")].iloc[0]
    astro_null = df_logo[df_logo["annotation"] == "Astrocytic_Glu_Redox_Coupling"]

    ledger = {
        "study_id": "105AvA_v7.0",
        "upgraded_from": "105AvA_v6",
        "enter_sis_version": ENTER_SIS_VERSION,
        "enter_core_version": ENTER_CORE_VERSION,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "headline_bifurcation": {
            "AD_Microglial_Chemotaxis_Barrier": {
                "OR_fisher": float(ad_micro["OR_fisher"]),
                "t_competitive": float(ad_micro["t_competitive"]),
                "p_competitive": float(ad_micro["p_competitive"]),
                "q_global": float(ad_micro["q_global_recomp"]),
                "t_LOGO1": float(ad_micro["t_LOGO1"]),
                "dropped_top1": str(ad_micro["dropped_top1"]),
                "tier": str(ad_micro["tier_v7"]),
            },
            "BIP_CGR_LTP_TrkB_mTOR_Core": {
                "OR_fisher": float(bip_cgr["OR_fisher"]),
                "t_competitive": float(bip_cgr["t_competitive"]),
                "p_competitive": float(bip_cgr["p_competitive"]),
                "q_global": float(bip_cgr["q_global_recomp"]),
                "t_LOGO1": float(bip_cgr["t_LOGO1"]),
                "dropped_top1": str(bip_cgr["dropped_top1"]),
                "tier": str(bip_cgr["tier_v7"]),
            },
            "SCZ_CGR_LTP_TrkB_mTOR_Core": {
                "OR_fisher": float(scz_cgr["OR_fisher"]),
                "t_competitive": float(scz_cgr["t_competitive"]),
                "p_competitive": float(scz_cgr["p_competitive"]),
                "q_global": float(scz_cgr["q_global_recomp"]),
                "t_LOGO1": float(scz_cgr["t_LOGO1"]),
                "dropped_top1": str(scz_cgr["dropped_top1"]),
                "tier": str(scz_cgr["tier_v7"]),
            },
            "Astrocytic_Glu_Redox_Coupling_min_q_global": float(astro_null["q_global_recomp"].min()),
        },
        "spatial_orthogonality_audit": {
            "AD_vs_Psych_mean_rho": float(ad_psych["mean_spatial_rho"].mean()),
            "Psych_vs_Psych_mean_rho": float(psych_psych["mean_spatial_rho"].mean()),
            "welch_t_contrast": float(t_ortho_contrast),
            "welch_p_contrast": float(p_ortho_contrast),
            "AD_vs_SCZ_rho": float(df_ortho[(df_ortho["trait_1"] == "AD_Bellenguez") & (df_ortho["trait_2"] == "SCZ_PGC3")]["mean_spatial_rho"].iloc[0]),
            "AD_vs_SCZ_Z_torus": float(df_ortho[(df_ortho["trait_1"] == "AD_Bellenguez") & (df_ortho["trait_2"] == "SCZ_PGC3")]["Z_torus_Stouffer"].iloc[0]),
        },
        "merfish_k0_vs_k18": df_r2[
            ["trait", "R2_cell_intrinsic_k0", "R2_cell_intrinsic_k18", "intrinsic_retention_ratio_k18_vs_k0", "intrinsic_share_of_full_k0"]
        ].to_dict(orient="records"),
        "matched_sparsity_rows": int(len(df_sparsity)),
        "typed_missingness": missingness_records,
    }

    ledger_path = out_dir / "105AvA_v7_master_ledger.json"
    ledger_path.write_text(json.dumps(ledger, indent=2, allow_nan=False), encoding="utf-8")
    output_files.append(ledger_path)

    write_execution_witness(
        out_dir=out_dir,
        study_id="105AvA",
        version="7.0",
        execution_mode="ENTER_SIS_4_4_LIVE_AUDIT",
        input_files=input_files,
        output_files=output_files,
        missingness_ledger=missingness_records,
        metrics={
            "AD_Microglia_OR": float(ad_micro["OR_fisher"]),
            "BIP_CGR_OR": float(bip_cgr["OR_fisher"]),
            "SCZ_CGR_OR": float(scz_cgr["OR_fisher"]),
            "AD_vs_Psych_mean_rho": float(ad_psych["mean_spatial_rho"].mean()),
            "Psych_vs_Psych_mean_rho": float(psych_psych["mean_spatial_rho"].mean()),
        },
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[105AvA v7.0] DONE: AD Microglia OR={ad_micro['OR_fisher']:.2f} (q={ad_micro['q_global_recomp']:.2e}), "
          f"BIP CGR OR={bip_cgr['OR_fisher']:.2f}, SCZ CGR OR={scz_cgr['OR_fisher']:.2f}, "
          f"AD-vs-Psych rho={ad_psych['mean_spatial_rho'].mean():.3f} vs Psych-Psych rho={psych_psych['mean_spatial_rho'].mean():.3f} (Welch p={p_ortho_contrast:.2e})")
    return ledger


if __name__ == "__main__":
    run_105ava_v7()
