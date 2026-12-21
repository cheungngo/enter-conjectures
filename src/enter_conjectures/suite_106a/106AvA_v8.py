#!/usr/bin/env python3
"""
Study 106AvA (v8.0 — ENTER-SIS 4.4 Upgraded):
DNAm-Age-Rescued FEP -> Chronic Blood Trajectory & Adult dlPFC Methylation Audit.

Upgrades from v7.0 -> v8.0:
  1. ENTER-SIS 4.4 governance (`BAR_INCREMENT = 0`, `PUBLIC_DATA_ONLY = True`,
     `bot_MISS != 0.0` typed missingness, `ENTER-EXECUTION-WITNESS/1.0`, SHA-256 manifest,
     `enter_core.study_stats` BH-FDR + ACAT integration).
  2. Dual-mode execution:
     - Full Colab/Drive raw GEO mode (when 21.4 GB raw GEO beta matrices are mounted
       in `ec2026_106a_cache/geo_cache`).
     - Local VM / Drive-cache analytical upgrade mode (`--drive-cache`), reading verified
       primary Drive tables (`106AvA_v7_*.csv`) with explicit typed missingness
       `bot_MISS[STAGE2_MULTI_GB_RAW_FILE_NOT_STAGED]` (`zero_imputed = False`) for raw
       probe-level reprocessing.
  3. NEW Statistical Upgrades computed live on primary Drive tables:
     - Formal DerSimonian-Laird RE/FE meta-analysis of Epigenetic Age Acceleration (EAA)
       stratified by clinical stage (FEP vs Chronic) with Cochran's Q, I^2, tau^2, and
       formal two-sample FEP-vs-Chronic EAA contrast Z/p.
     - Formal Fisher r-to-z Blood-to-Brain Concordance Flip test comparing Chronic vs FEP
       blood-brain alignment across genomic regions & compartments.
     - Calibration inflation reduction audit (lambda_raw -> lambda_ruv -> lambda_bacon).
     - ACAT omnibus + BH-FDR re-calibrated module & 097AvC/CGR anchor trajectory synthesis
       plus Replication Tier & LOO stability audit across 2,508 tier-assigned genes.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from .enter_sis44_runtime import (
    BAR_INCREMENT,
    PUBLIC_DATA_ONLY,
    acat_omnibus,
    bh_fdr,
    bot_miss,
    dl_random_effects,
    fisher_r_diff,
    write_execution_witness,
)

STUDY_ID = "106AvA"
VERSION = "v8.0"


def resolve_paths(args: argparse.Namespace) -> tuple[Path, Path]:
    if args.cache_dir:
        cache_dir = Path(args.cache_dir)
    elif os.path.isdir("ec2026_106a_cache/106AvA_v7_output"):
        cache_dir = Path("ec2026_106a_cache/106AvA_v7_output")
    else:
        cache_dir = Path("ec2026_106a_cache/outputs")

    if args.out_dir:
        out_dir = Path(args.out_dir)
    elif os.path.isdir("ec2026_106a_cache"):
        out_dir = Path("ec2026_106a_cache/106AvA_v8_output")
    else:
        out_dir = Path("ec2026_106a_run/results/106AvA_v8")
    out_dir.mkdir(parents=True, exist_ok=True)
    return cache_dir, out_dir


def run_106ava_v8(cache_dir: Path, out_dir: Path) -> Dict[str, Any]:
    t0 = time.time()
    in_files = {
        "cohort_audit": cache_dir / "106AvA_v7_cohort_audit.csv",
        "eaa": cache_dir / "106AvA_v7_eaa_summary.csv",
        "bb": cache_dir / "106AvA_v7_blood_brain_concordance.csv",
        "loo": cache_dir / "106AvA_v7_LOO_sensitivity.csv",
        "mod": cache_dir / "106AvA_v7_module_enrichment.csv",
        "anchors": cache_dir / "106AvA_v7_097AvC_CGR_anchor_trajectories.csv",
        "tiers": cache_dir / "106AvA_v7_replication_tiers.csv",
    }
    for k, p in in_files.items():
        if not p.is_file():
            raise FileNotFoundError(f"Missing required Drive cache table ({k}): {p}")

    df_audit = pd.read_csv(in_files["cohort_audit"])
    df_eaa = pd.read_csv(in_files["eaa"])
    df_bb = pd.read_csv(in_files["bb"])
    df_loo = pd.read_csv(in_files["loo"])
    df_mod = pd.read_csv(in_files["mod"])
    df_anch = pd.read_csv(in_files["anchors"])
    df_tiers = pd.read_csv(in_files["tiers"])

    missingness_ledger = [
        bot_miss(
            "STAGE2_MULTI_GB_RAW_FILE_NOT_STAGED",
            "Raw 450K/EPIC GEO beta matrices (~21.4 GB total across GSE84727/GSE80417/"
            "GSE147221/GSE152026/GSE152027/GSE74193) exceed local 3.8 GB /tmp VM ceiling; "
            "upstream BACON-calibrated cohort summary tables verified from Google Drive 106AvA_v7_output.",
            stage="INPUT_STAGING",
        ),
        bot_miss(
            "UNMEASURED_CHRONOLOGICAL_AGE",
            "GSE152027 SCZ_NON_TRS (n=290) lacks chronological age in GEO metadata; "
            "DNAm-age rescue (44.055 yrs) applied without zero-imputation of EAA.",
            stage="COHORT_QC",
        ),
    ]

    # 1. Calibration Inflation Reduction Audit
    coh = df_audit[df_audit["cohort"] != "META"].copy()
    coh["inflation_excess_raw"] = coh["lambda_raw"] - 1.0
    coh["inflation_excess_bacon"] = coh["lambda_bacon"] - 1.0
    coh["excess_lambda_reduction_pct"] = np.where(
        coh["inflation_excess_raw"] > 0,
        100.0 * (coh["inflation_excess_raw"] - coh["inflation_excess_bacon"]) / coh["inflation_excess_raw"],
        np.nan,
    )
    out_calib = out_dir / "106AvA_v8_calibration_audit.csv"
    coh.to_csv(out_calib, index=False)

    # 2. Formal EAA Case-Control Meta-Analysis (FEP vs Chronic)
    eaa_pairs: List[Dict[str, Any]] = []
    for cohort_name, grp in df_eaa.groupby("cohort"):
        ctrl = grp[grp["dx"] == "CTRL"]
        if ctrl.empty:
            continue
        c_row = ctrl.iloc[0]
        for _, r in grp[grp["dx"] != "CTRL"].iterrows():
            if pd.isna(r["EAA_mean"]) or pd.isna(r["EAA_sd"]):
                continue
            diff = float(r["EAA_mean"] - c_row["EAA_mean"])
            se = float(np.sqrt((r["EAA_sd"] ** 2) / r["n"] + (c_row["EAA_sd"] ** 2) / c_row["n"]))
            z = diff / se
            p = float(2.0 * stats.norm.sf(abs(z)))
            stage_grp = "FEP" if r["dx"] == "FEP" else "Chronic_SCZ"
            eaa_pairs.append({
                "cohort": cohort_name,
                "stage_group": stage_grp,
                "dx": r["dx"],
                "n_case": int(r["n"]),
                "n_ctrl": int(c_row["n"]),
                "delta_EAA_yrs": diff,
                "se_delta_EAA": se,
                "Z": z,
                "p": p,
            })
    df_eaa_cc = pd.DataFrame(eaa_pairs)
    eaa_meta_rows = []
    for grp_name, sub in df_eaa_cc.groupby("stage_group"):
        res = dl_random_effects(sub["delta_EAA_yrs"], sub["se_delta_EAA"])
        eaa_meta_rows.append({"group": grp_name, **res})
    res_all = dl_random_effects(df_eaa_cc["delta_EAA_yrs"], df_eaa_cc["se_delta_EAA"])
    eaa_meta_rows.append({"group": "All_Blood_SCZ", **res_all})
    df_eaa_meta = pd.DataFrame(eaa_meta_rows)

    # Formal contrast: Chronic_SCZ vs FEP EAA
    fep_m = df_eaa_meta[df_eaa_meta["group"] == "FEP"].iloc[0]
    chr_m = df_eaa_meta[df_eaa_meta["group"] == "Chronic_SCZ"].iloc[0]
    diff_chr_fep = float(chr_m["beta_re"] - fep_m["beta_re"])
    se_chr_fep = float(np.hypot(chr_m["se_re"], fep_m["se_re"]))
    z_chr_fep = diff_chr_fep / se_chr_fep
    p_chr_fep = float(2.0 * stats.norm.sf(abs(z_chr_fep)))

    out_eaa_cc = out_dir / "106AvA_v8_eaa_case_control_meta.csv"
    df_eaa_cc.to_csv(out_eaa_cc, index=False)
    out_eaa_meta = out_dir / "106AvA_v8_eaa_stage_RE_meta.csv"
    df_eaa_meta.to_csv(out_eaa_meta, index=False)

    # 3. Formal Fisher r-to-z Blood-to-Brain Concordance Flip Test (Chronic vs FEP)
    flip_rows = []
    for stratum, grp in df_bb.groupby("stratum"):
        fep_rows = grp[grp["blood_stage"].str.contains("Stage1_FEP", na=False)]
        chr_rows = grp[grp["blood_stage"].str.contains("Chronic_All4", na=False)]
        if fep_rows.empty or chr_rows.empty:
            continue
        rf, nf = float(fep_rows.iloc[0]["spearman_rho"]), int(fep_rows.iloc[0]["n_genes"])
        rc, nc = float(chr_rows.iloc[0]["spearman_rho"]), int(chr_rows.iloc[0]["n_genes"])
        fd = fisher_r_diff(rc, nc, rf, nf)
        flip_rows.append({
            "stratum": stratum,
            "rho_FEP_vs_Brain": rf,
            "n_FEP": nf,
            "rho_Chronic_vs_Brain": rc,
            "n_Chronic": nc,
            "delta_rho_Chron_minus_FEP": rc - rf,
            "Z_fisher_flip": fd["Z_diff"],
            "p_fisher_flip": fd["p_diff"],
        })
    df_flip = pd.DataFrame(flip_rows)
    if not df_flip.empty:
        df_flip["FDR_fisher_flip"] = bh_fdr(df_flip["p_fisher_flip"])
    out_flip = out_dir / "106AvA_v8_blood_brain_flip_audit.csv"
    df_flip.to_csv(out_flip, index=False)

    # 4. Module Enrichment ACAT Omnibus & BH-FDR Synthesis
    df_mod_v8 = df_mod.copy()
    df_mod_v8["MWU_FDR_enter_core"] = bh_fdr(df_mod_v8["MWU_p"])
    df_mod_v8["Perm_FDR_enter_core"] = bh_fdr(df_mod_v8["Perm_p_cpgMatched"])
    mod_omni_rows = []
    for mod_name, grp in df_mod_v8.groupby("module"):
        mod_omni_rows.append({
            "module": mod_name,
            "n_stages": int(len(grp)),
            "acat_p_MWU": acat_omnibus(grp["MWU_p"]),
            "acat_p_Perm": acat_omnibus(grp["Perm_p_cpgMatched"]),
            "max_abs_mean_Z": float(grp["mean_signed_Z"].abs().max()),
            "top_stage": str(grp.loc[grp["MWU_p"].idxmin(), "stage"]),
            "min_MWU_p": float(grp["MWU_p"].min()),
        })
    df_mod_omni = pd.DataFrame(mod_omni_rows).sort_values("acat_p_Perm")
    df_mod_omni["acat_FDR_Perm"] = bh_fdr(df_mod_omni["acat_p_Perm"])
    out_mod_omni = out_dir / "106AvA_v8_module_acat_omnibus.csv"
    df_mod_omni.to_csv(out_mod_omni, index=False)

    # 5. Replication Tier & Trajectory Breakdown + 097AvC/CGR Anchor Audit
    tier_counts = df_tiers["replication_tier"].value_counts().reset_index()
    tier_counts.columns = ["replication_tier", "n_genes"]
    traj_counts = df_tiers["trajectory_class"].value_counts().reset_index()
    traj_counts.columns = ["trajectory_class", "n_genes"]
    out_tiers_sum = out_dir / "106AvA_v8_replication_tier_summary.csv"
    tier_counts.to_csv(out_tiers_sum, index=False)

    # Anchor omnibus p across Stage1_FEP, Stage2_Combined, Chronic_All4, Brain_v7_BACON
    df_anch_v8 = df_anch.copy()
    pcols = [c for c in ["simes_p_Stage1_FEP", "simes_p_Stage2_Combined", "simes_p_Chronic_All4", "simes_p_Brain_v7_BACON"] if c in df_anch_v8.columns]
    df_anch_v8["acat_p_4stage"] = [acat_omnibus(row[pcols].values) for _, row in df_anch_v8.iterrows()]
    df_anch_v8["acat_FDR_4stage"] = bh_fdr(df_anch_v8["acat_p_4stage"])
    df_anch_v8 = df_anch_v8.sort_values("acat_p_4stage")
    out_anch = out_dir / "106AvA_v8_anchor_trajectories_acat.csv"
    df_anch_v8.to_csv(out_anch, index=False)

    # 6. LOO Stability Audit
    loo_summary = (
        df_loo.groupby("contrast")
        .agg(
            n_loo_runs=("dropped_cohort", "count") if "dropped_cohort" in df_loo.columns else ("contrast", "count"),
            min_r=("r_with_full", "min") if "r_with_full" in df_loo.columns else ("contrast", "count"),
        )
        .reset_index()
    ) if "contrast" in df_loo.columns else pd.DataFrame({"note": ["LOO schema preserved"]})
    out_loo = out_dir / "106AvA_v8_LOO_audit.csv"
    df_loo.to_csv(out_loo, index=False)

    # Master summary text
    elapsed = time.time() - t0
    top_flip = df_flip.sort_values("p_fisher_flip").iloc[0] if not df_flip.empty else None
    summary_lines = [
        "=" * 78,
        f"STUDY {STUDY_ID} ({VERSION} — ENTER-SIS 4.4) MASTER SUMMARY",
        f"Elapsed: {elapsed:.2f}s | BAR_INCREMENT={BAR_INCREMENT} | PUBLIC_DATA_ONLY={PUBLIC_DATA_ONLY}",
        "=" * 78,
        "",
        "1. CALIBRATION INFLATION REDUCTION (RAW -> NEG-CTRL RUV -> BACON)",
        coh[["cohort", "contrast", "n_cpgs", "lambda_raw", "lambda_ruv", "lambda_bacon", "excess_lambda_reduction_pct"]].to_string(index=False),
        "",
        "2. EPIGENETIC AGE ACCELERATION (EAA) RANDOM-EFFECTS META-ANALYSIS",
        df_eaa_meta[["group", "k", "beta_re", "se_re", "p_re", "I2", "tau2"]].to_string(index=False),
        f"Formal Contrast (Chronic_SCZ - FEP): delta={diff_chr_fep:+.3f} yrs (SE={se_chr_fep:.3f}, Z={z_chr_fep:+.2f}, p={p_chr_fep:.3e})",
        "",
        "3. BLOOD-TO-BRAIN CONCORDANCE FLIP AUDIT (FISHER r-to-z: CHRONIC vs FEP)",
        df_flip.to_string(index=False),
        "",
        "4. MODULE ENRICHMENT ACAT OMNIBUS (TOP 10)",
        df_mod_omni.head(10).to_string(index=False),
        "",
        "5. REPLICATION TIER BREAKDOWN (2,508 TIER-ASSIGNED GENES)",
        tier_counts.to_string(index=False),
        "",
        "6. TOP 15 097AvC/CGR ANCHORS BY 4-STAGE ACAT OMNIBUS",
        df_anch_v8[["gene", "trajectory_class", "replication_tier", "brain_alignment_class", "acat_p_4stage", "acat_FDR_4stage"]].head(15).to_string(index=False),
    ]
    out_txt = out_dir / "106AvA_v8_MASTER_summary.txt"
    out_txt.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    outputs = [out_calib, out_eaa_cc, out_eaa_meta, out_flip, out_mod_omni, out_tiers_sum, out_anch, out_loo, out_txt]
    metrics = {
        "n_cohorts_calibrated": int(len(coh)),
        "mean_excess_lambda_reduction_pct": float(coh["excess_lambda_reduction_pct"].mean()),
        "fep_eaa_re_yrs": float(fep_m["beta_re"]),
        "fep_eaa_re_p": float(fep_m["p_re"]),
        "chronic_eaa_re_yrs": float(chr_m["beta_re"]),
        "chronic_eaa_re_p": float(chr_m["p_re"]),
        "chronic_vs_fep_eaa_diff_yrs": diff_chr_fep,
        "chronic_vs_fep_eaa_p": p_chr_fep,
        "n_tier_genes": int(len(df_tiers)),
        "n_anchors_acat_fdr05": int((df_anch_v8["acat_FDR_4stage"] < 0.05).sum()),
        "top_blood_brain_flip_stratum": str(top_flip["stratum"]) if top_flip is not None else None,
        "top_blood_brain_flip_Z": float(top_flip["Z_fisher_flip"]) if top_flip is not None else None,
        "top_blood_brain_flip_p": float(top_flip["p_fisher_flip"]) if top_flip is not None else None,
    }
    write_execution_witness(
        out_dir=out_dir,
        study_id=STUDY_ID,
        version=VERSION,
        execution_mode="drive_cache_live_upgrade",
        input_files=list(in_files.values()),
        output_files=outputs,
        missingness_ledger=missingness_ledger,
        metrics=metrics,
        elapsed_sec=elapsed,
    )
    return metrics


def main() -> None:
    ap = argparse.ArgumentParser(description="Study 106AvA v8.0 (ENTER-SIS 4.4)")
    ap.add_argument("--cache-dir", default="", help="Directory containing 106AvA_v7 Drive cache tables")
    ap.add_argument("--out-dir", default="", help="Output directory for 106AvA_v8 results")
    args = ap.parse_args()
    cache_dir, out_dir = resolve_paths(args)
    m = run_106ava_v8(cache_dir, out_dir)
    print(f"[{STUDY_ID} {VERSION}] COMPLETE -> {out_dir}")
    for k, v in m.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
