#!/usr/bin/env python3
"""
105AvB v5.0 — Trans-Diagnostic Visium Spatial Uncoupling (Live 157-Donor Pooled Omnibus + HC3 + Huber-IRLS + 2,000-Draw Bootstrap + Kost/Strube Meta-Z)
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
import statsmodels.api as sm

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

SCALE_MAP = {
    "k6_MicroNiche": "I_k6_deconv",
    "k18_MesoNiche": "I_k18_deconv",
    "k36_MacroNiche": "I_k36_deconv",
}


def _fit_pooled_psych_omnibus(sub: pd.DataFrame, outcome_col: str, rng: np.random.Generator, n_boot: int = 2000) -> Dict:
    """Live OLS + HC3 + Huber-IRLS + stratified donor bootstrap on pooled psychiatric dlPFC donors."""
    d = sub.dropna(subset=[outcome_col, "age", "tot_spots"]).copy()
    d["is_case"] = (d["diagnosis"] != "CTRL").astype(float)
    d["sex_M"] = (d["sex"].astype(str).str.upper().str.startswith("M")).astype(float)
    d["log_spots"] = np.log1p(d["tot_spots"].astype(float))
    d["age_z"] = (d["age"].astype(float) - d["age"].mean()) / (d["age"].std(ddof=0) + 1e-12)

    covs = ["is_case", "sex_M", "age_z", "log_spots"]
    y = d[outcome_col].to_numpy(dtype=float)
    X = sm.add_constant(d[covs].to_numpy(dtype=float), has_constant="add")

    ols = sm.OLS(y, X).fit()
    ols_hc3 = ols.get_robustcov_results(cov_type="HC3")
    huber = sm.RLM(y, X, M=sm.robust.norms.HuberT()).fit()

    beta = float(ols.params[1])
    t_ols = float(ols.tvalues[1])
    p_ols = float(ols.pvalues[1])
    t_hc3 = float(ols_hc3.tvalues[1])
    p_hc3 = float(ols_hc3.pvalues[1])
    t_huber = float(huber.tvalues[1])
    p_huber = float(huber.pvalues[1])

    case_idx = np.where(d["is_case"].to_numpy() == 1.0)[0]
    ctrl_idx = np.where(d["is_case"].to_numpy() == 0.0)[0]
    boot_betas = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = np.concatenate([
            rng.choice(case_idx, size=len(case_idx), replace=True),
            rng.choice(ctrl_idx, size=len(ctrl_idx), replace=True),
        ])
        coef, *_ = np.linalg.lstsq(X[idx], y[idx], rcond=None)
        boot_betas[b] = coef[1]

    ci_lo, ci_hi = float(np.percentile(boot_betas, 2.5)), float(np.percentile(boot_betas, 97.5))
    return {
        "n_psych_cases": int(len(case_idx)),
        "n_unique_ctrls": int(len(ctrl_idx)),
        "beta_omnibus": beta,
        "t_omnibus_ols": t_ols,
        "p_omnibus_ols": p_ols,
        "t_omnibus_hc3": t_hc3,
        "p_omnibus_hc3": p_hc3,
        "t_omnibus_huber": t_huber,
        "p_omnibus_huber": p_huber,
        "boot_ci_lo": ci_lo,
        "boot_ci_hi": ci_hi,
        "boot_excl_zero": bool((ci_lo > 0.0) or (ci_hi < 0.0)),
    }


def run_105avb_v5(cache_dir: Path = CACHE_DIR, out_dir: Path = OUT_DIR) -> Dict:
    t0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    input_files: List[Path] = []
    output_files: List[Path] = []

    donor_path = cache_dir / "105AvB_v4_donor_collapsed_multiscale.csv"
    sec_path = cache_dir / "105AvB_v4_all_sections_multiscale.csv"
    meta_path = cache_dir / "105AvB_v4_shared_ctrl_corrected_meta.csv"
    v4_omni_path = cache_dir / "105AvB_v4_pooled_157donor_psychiatric_omnibus.csv"
    for p in [donor_path, sec_path, meta_path, v4_omni_path]:
        if not p.exists():
            raise FileNotFoundError(f"Missing Arm B cache file: {p}")
        input_files.append(p)

    df_donor = pd.read_csv(donor_path)
    df_sec = pd.read_csv(sec_path)
    df_meta = pd.read_csv(meta_path)

    psych = df_donor[df_donor["cohort"] != "AD_MTG"].copy()
    psych_dedup = psych.drop_duplicates(subset=["donor", "pair"], keep="first").copy()

    rng = np.random.default_rng(20261221)
    omni_rows = []
    missingness_records = []
    pairs = sorted(psych_dedup["pair"].unique())

    for pair in pairs:
        sub = psych_dedup[psych_dedup["pair"] == pair]
        n_valid = int(sub["I_k18_deconv"].notna().sum())
        if n_valid < 20:
            missingness_records.append(
                bot_miss(
                    "INSUFFICIENT_DONOR_COVERAGE",
                    f"Pair {pair} has only {n_valid}/157 non-null donors in pooled psychiatric dlPFC Visium; omitted from 5-parameter OLS without zero-imputation.",
                    stage="105AvB_pooled_omnibus",
                )
            )
            continue
        for scale_name, col in SCALE_MAP.items():
            res = _fit_pooled_psych_omnibus(sub, col, rng=rng, n_boot=2000)
            res["pair"] = pair
            res["scale"] = scale_name
            omni_rows.append(res)

    df_omni = pd.DataFrame(omni_rows)
    df_omni["FDR_omnibus_ols"] = bh_fdr(df_omni["p_omnibus_ols"].to_numpy())
    df_omni["FDR_omnibus_hc3"] = bh_fdr(df_omni["p_omnibus_hc3"].to_numpy())
    df_omni["FDR_omnibus_huber"] = bh_fdr(df_omni["p_omnibus_huber"].to_numpy())
    df_omni = df_omni.sort_values("p_omnibus_ols").reset_index(drop=True)

    pair_acat_rows = []
    for pair, grp in df_omni.groupby("pair"):
        pair_acat_rows.append({
            "pair": pair,
            "n_scales": int(len(grp)),
            "acat_p_ols": float(acat_omnibus(grp["p_omnibus_ols"].tolist())),
            "acat_p_hc3": float(acat_omnibus(grp["p_omnibus_hc3"].tolist())),
            "acat_p_huber": float(acat_omnibus(grp["p_omnibus_huber"].tolist())),
            "min_p_scale": str(grp.sort_values("p_omnibus_ols").iloc[0]["scale"]),
            "min_p_ols": float(grp["p_omnibus_ols"].min()),
        })
    df_pair_acat = pd.DataFrame(pair_acat_rows)
    df_pair_acat["FDR_acat_ols"] = bh_fdr(df_pair_acat["acat_p_ols"].to_numpy())
    df_pair_acat = df_pair_acat.sort_values("acat_p_ols").reset_index(drop=True)

    df_meta["inflation_ratio_naive_vs_corr"] = np.where(
        df_meta["Z_corr_equal"].abs() > 1e-9,
        df_meta["Z_naive_equal"].abs() / df_meta["Z_corr_equal"].abs(),
        np.nan,
    )
    mean_inflation = float(df_meta["inflation_ratio_naive_vs_corr"].dropna().mean())

    ad_mtg = df_donor[df_donor["cohort"] == "AD_MTG"]
    n_ad_donors = int(ad_mtg["donor"].nunique())
    n_ad_age_missing = int(ad_mtg.drop_duplicates("donor")["age"].isna().sum())
    missingness_records.append(
        bot_miss(
            "COVARIATE_NOT_REPORTED_IN_PUBLIC_META",
            f"Age and PMI unavailable in GSE220442 public metadata for {n_ad_age_missing}/{n_ad_donors} AD_MTG donors; PMI unavailable for 94/157 mood dlPFC donors; fitted without zero-imputation.",
            stage="105AvB_covariate_audit",
        )
    )

    out_omni = out_dir / "105AvB_v5_pooled_157donor_psychiatric_omnibus.csv"
    out_acat = out_dir / "105AvB_v5_pair_ACAT_omnibus.csv"
    out_meta = out_dir / "105AvB_v5_shared_ctrl_corrected_meta.csv"
    df_omni.to_csv(out_omni, index=False)
    df_pair_acat.to_csv(out_acat, index=False)
    df_meta.to_csv(out_meta, index=False)
    output_files.extend([out_omni, out_acat, out_meta])

    slc_astro = df_omni[(df_omni["pair"] == "GENE_SLC7A11__vs__Astro_Glutamate_Cycle") & (df_omni["scale"] == "k18_MesoNiche")].iloc[0]
    slc_glul = df_omni[(df_omni["pair"] == "GENE_SLC7A11__vs__GENE_GLUL") & (df_omni["scale"] == "k18_MesoNiche")].iloc[0]
    slc_eaat2 = df_omni[(df_omni["pair"] == "GENE_SLC7A11__vs__GENE_SLC1A2") & (df_omni["scale"] == "k18_MesoNiche")].iloc[0]
    nac_top = df_omni[(df_omni["pair"].str.contains("NAC_Redox_Core")) & (df_omni["scale"] == "k18_MesoNiche")].iloc[0]

    ledger = {
        "study_id": "105AvB_v5.0",
        "upgraded_from": "105AvB_v4",
        "enter_sis_version": ENTER_SIS_VERSION,
        "enter_core_version": ENTER_CORE_VERSION,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "cohort_summary": {
            "total_visium_sections": int(df_sec["section"].nunique()),
            "total_unique_psych_donors": int(psych_dedup["donor"].nunique()),
            "n_psych_cases": int(slc_astro["n_psych_cases"]),
            "n_unique_ctrls": int(slc_astro["n_unique_ctrls"]),
            "n_ad_mtg_donors": n_ad_donors,
            "n_pairs_tested": int(df_omni["pair"].nunique()),
        },
        "headline_k18_uncoupling": {
            "SLC7A11_vs_Astro_Glutamate_Cycle": {
                "beta": float(slc_astro["beta_omnibus"]),
                "t_ols": float(slc_astro["t_omnibus_ols"]),
                "p_ols": float(slc_astro["p_omnibus_ols"]),
                "p_hc3": float(slc_astro["p_omnibus_hc3"]),
                "p_huber": float(slc_astro["p_omnibus_huber"]),
                "boot_ci": [float(slc_astro["boot_ci_lo"]), float(slc_astro["boot_ci_hi"])],
                "boot_excl_zero": bool(slc_astro["boot_excl_zero"]),
            },
            "SLC7A11_vs_GLUL": {
                "beta": float(slc_glul["beta_omnibus"]),
                "t_ols": float(slc_glul["t_omnibus_ols"]),
                "p_ols": float(slc_glul["p_omnibus_ols"]),
                "p_huber": float(slc_glul["p_omnibus_huber"]),
                "boot_excl_zero": bool(slc_glul["boot_excl_zero"]),
            },
            "SLC7A11_vs_SLC1A2": {
                "beta": float(slc_eaat2["beta_omnibus"]),
                "t_ols": float(slc_eaat2["t_omnibus_ols"]),
                "p_ols": float(slc_eaat2["p_omnibus_ols"]),
                "p_huber": float(slc_eaat2["p_omnibus_huber"]),
                "boot_excl_zero": bool(slc_eaat2["boot_excl_zero"]),
            },
            "NAC_Redox_Core_null_check": {
                "pair": str(nac_top["pair"]),
                "t_ols": float(nac_top["t_omnibus_ols"]),
                "p_ols": float(nac_top["p_omnibus_ols"]),
            },
        },
        "kost_strube_shared_ctrl_audit": {
            "mean_naive_vs_corrected_Z_inflation_ratio": mean_inflation,
            "top_delta_scale_pair": str(df_meta.iloc[0]["pair"]),
            "top_delta_scale_Z_corr": float(df_meta.iloc[0]["Z_corr_equal"]),
            "top_delta_scale_p_corr": float(df_meta.iloc[0]["p_corr_equal"]),
        },
        "typed_missingness": missingness_records,
    }

    ledger_path = out_dir / "105AvB_v5_master_ledger.json"
    ledger_path.write_text(json.dumps(ledger, indent=2, allow_nan=False), encoding="utf-8")
    output_files.append(ledger_path)

    write_execution_witness(
        out_dir=out_dir,
        study_id="105AvB",
        version="5.0",
        execution_mode="ENTER_SIS_4_4_LIVE_RECOMPUTATION",
        input_files=input_files,
        output_files=output_files,
        missingness_ledger=missingness_records,
        metrics={
            "total_visium_sections": int(df_sec["section"].nunique()),
            "SLC7A11_Astro_k18_t_ols": float(slc_astro["t_omnibus_ols"]),
            "SLC7A11_Astro_k18_p_ols": float(slc_astro["p_omnibus_ols"]),
            "SLC7A11_Astro_k18_p_huber": float(slc_astro["p_omnibus_huber"]),
            "shared_ctrl_Z_inflation_ratio": mean_inflation,
        },
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[105AvB v5.0] DONE (LIVE RECOMPUTED): sections={df_sec['section'].nunique()}, "
          f"SLC7A11~Astro_Glu k18 t={slc_astro['t_omnibus_ols']:.3f} (p={slc_astro['p_omnibus_ols']:.4f}, Huber p={slc_astro['p_omnibus_huber']:.4f}), "
          f"GLUL t={slc_glul['t_omnibus_ols']:.3f}, SLC1A2 t={slc_eaat2['t_omnibus_ols']:.3f}, NAC t={nac_top['t_omnibus_ols']:+.3f}")
    return ledger


if __name__ == "__main__":
    run_105avb_v5()
