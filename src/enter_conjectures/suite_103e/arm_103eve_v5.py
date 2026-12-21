#!/usr/bin/env python3
"""
Study 103EvE v5.0 (Upgraded from v4.0) — ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0
Deconvolved Axis Coupling, Zero-Shot Classifier DeLong Meta-Audit, Biopsy-vs-TapeStrip
Polarity Inversion, and 3-Trial Orthogonal Longitudinal Remodeling Scorecard:
  1. DerSimonian-Laird random-effects meta-analysis of raw vs NNLS-adjusted axis correlations
  2. Paired DeLong meta-AUC comparison across cohorts
  3. Intra-patient Biopsy vs TapeStrip polarity inversion & detection-rate audit
  4. 3-trial orthogonal longitudinal DiD/ANCOVA remodeling scorecard
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

_SCRIPT_DIR = Path(globals().get("__file__", ".")).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from enter_103e_common import (
    BAR_INCREMENT,
    benjamini_hochberg,
    build_execution_witness_and_manifest,
    dersimonian_laird,
    enforce_bar_zero,
    find_input_file,
    resolve_dirs,
    write_strict_json,
)

ARM_ID = "103EvE"
ARM_VERSION = "v5.0"


def _fisher_z_dl(rhos: List[float], ns: List[int]) -> Dict[str, Any]:
    zs, ses = [], []
    for r, n in zip(rhos, ns):
        if np.isfinite(r) and n > 3:
            rc = float(np.clip(r, -0.999, 0.999))
            zs.append(0.5 * math.log((1.0 + rc) / (1.0 - rc)))
            ses.append(1.0 / math.sqrt(n - 3))
    dl = dersimonian_laird(zs, ses)
    if dl["beta_re"] is not None:
        dl["rho_re"] = float(math.tanh(dl["beta_re"]))
        dl["rho_ci95_lo"] = float(math.tanh(dl["ci95_lo"]))
        dl["rho_ci95_hi"] = float(math.tanh(dl["ci95_hi"]))
    else:
        dl["rho_re"] = None
        dl["rho_ci95_lo"] = None
        dl["rho_ci95_hi"] = None
    return dl


def run_103EvE_v5(data_dir: Path, out_dir: Path, skip_live_api: bool = False) -> Dict[str, Any]:
    enforce_bar_zero()
    p_hyp = find_input_file(data_dir, "103EvE_v4_hypothesis_ledger_H1_H15.csv", "103EvE_v4_results")
    p_inf = find_input_file(data_dir, "103EvE_v4_infiltrate_confounding_audit.csv", "103EvE_v4_results")
    p_de = find_input_file(data_dir, "103EvE_v4_composition_adjusted_de.csv", "103EvE_v4_results")
    p_auc = find_input_file(data_dir, "103EvE_v4_zeroshot_panel_aucs.csv", "103EvE_v4_results")
    p_dl = find_input_file(data_dir, "103EvE_v4_delong_paired_panel_audit.csv", "103EvE_v4_results")
    p_bt = find_input_file(data_dir, "103EvE_v4_intrapatient_biopsy_vs_tapestrip.csv", "103EvE_v4_results")
    p_did = find_input_file(data_dir, "103EvE_v4_longitudinal_did_audit.csv", "103EvE_v4_results")
    p_cl = find_input_file(data_dir, "103EvE_v4_clustering_vs_nmf_audit.csv", "103EvE_v4_results")
    p_logo = find_input_file(data_dir, "103EvE_v4_logo_driver_removal_audit.csv", "103EvE_v4_results")
    p_pso = find_input_file(data_dir, "103EvE_v4_ad_vs_pso_polarity_firewall.csv", "103EvE_v4_results")

    df_hyp = pd.read_csv(p_hyp)
    df_inf = pd.read_csv(p_inf)
    df_de = pd.read_csv(p_de)
    df_auc = pd.read_csv(p_auc)
    df_dl = pd.read_csv(p_dl)
    df_bt = pd.read_csv(p_bt)
    df_did = pd.read_csv(p_did)
    df_cl = pd.read_csv(p_cl)
    df_logo = pd.read_csv(p_logo)
    df_pso = pd.read_csv(p_pso)

    # 1. DerSimonian-Laird Fisher-z meta-analysis of raw vs NNLS-adjusted axis correlations
    # Use unique parent_cohort rows (highest n_covs per parent_cohort + axis pair)
    inf_primary = df_inf.sort_values("n_covs", ascending=False).drop_duplicates(
        subset=["parent_cohort", "axis_x", "axis_y"]
    )
    meta_inf_rows: List[Dict[str, Any]] = []
    for (ax, ay), grp in inf_primary.groupby(["axis_x", "axis_y"]):
        raw_dl = _fisher_z_dl(grp["raw_rho"].tolist(), grp["n_lesions"].tolist())
        adj_dl = _fisher_z_dl(grp["nnls_adj_rho"].tolist(), grp["n_lesions"].tolist())
        att_delta = (
            (adj_dl["rho_re"] - raw_dl["rho_re"])
            if (raw_dl["rho_re"] is not None and adj_dl["rho_re"] is not None)
            else None
        )
        meta_inf_rows.append({
            "axis_x": ax,
            "axis_y": ay,
            "k_cohorts": raw_dl["k"],
            "raw_rho_re": raw_dl["rho_re"],
            "raw_p_re": raw_dl["p_re"],
            "raw_I2_pct": raw_dl["I2_pct"],
            "nnls_adj_rho_re": adj_dl["rho_re"],
            "nnls_adj_p_re": adj_dl["p_re"],
            "nnls_adj_I2_pct": adj_dl["I2_pct"],
            "meta_attenuation_delta_rho": att_delta,
            "survives_deconvolution": bool(adj_dl["p_re"] is not None and adj_dl["p_re"] < 0.05),
            "bar_increment": BAR_INCREMENT,
        })
    df_meta_inf = pd.DataFrame(meta_inf_rows)
    df_meta_inf["nnls_adj_q_re"] = benjamini_hochberg(df_meta_inf["nnls_adj_p_re"].values)

    # 2. DeLong paired panel meta-AUC gain
    dl_meta_rows = []
    for (pa, pb), grp in df_dl.groupby(["panel_a", "panel_b"]):
        dl = dersimonian_laird(grp["delta_auc"].tolist(), grp["se_diff"].tolist())
        dl_meta_rows.append({
            "panel_a": pa,
            "panel_b": pb,
            "k_comparisons": dl["k"],
            "meta_delta_auc": dl["beta_re"],
            "se_meta": dl["se_re"],
            "p_meta": dl["p_re"],
            "I2_pct": dl["I2_pct"],
        })
    df_dl_meta = pd.DataFrame(dl_meta_rows)

    # 3. Biopsy vs TapeStrip polarity & detection gap summary
    df_bt["detection_gap_pct"] = df_bt["bio_detect_pct"] - df_bt["tape_detect_pct"]
    df_bt["polarity_inverted"] = df_bt["spearman_rho"] < 0

    # 4. 3-trial longitudinal DiD scorecard
    trial_score_rows = []
    for trial, grp in df_did.groupby("trial"):
        n_sig_did = int((grp["q_did"] < 0.05).sum()) if "q_did" in grp else 0
        n_sig_anc = int((grp["q_ancova"] < 0.05).sum()) if "q_ancova" in grp else 0
        top_row = grp.sort_values("p_did").iloc[0]
        trial_score_rows.append({
            "trial": trial,
            "n_features": int(len(grp)),
            "n_sig_did_q05": n_sig_did,
            "n_sig_ancova_q05": n_sig_anc,
            "top_feature": str(top_row["feature"]),
            "top_did_estimate": float(top_row["did_estimate"]),
            "top_p_did": float(top_row["p_did"]),
            "bar_increment": BAR_INCREMENT,
        })
    df_trial_score = pd.DataFrame(trial_score_rows)

    out_inf = out_dir / "103EvE_v5_deconvolution_dl_meta.csv"
    out_dl = out_dir / "103EvE_v5_delong_meta_auc.csv"
    out_bt = out_dir / "103EvE_v5_biopsy_vs_tapestrip_audit.csv"
    out_tr = out_dir / "103EvE_v5_longitudinal_3trial_scorecard.csv"
    out_hyp = out_dir / "103EvE_v5_hypothesis_ledger.csv"

    df_meta_inf.to_csv(out_inf, index=False)
    df_dl_meta.to_csv(out_dl, index=False)
    df_bt.to_csv(out_bt, index=False)
    df_trial_score.to_csv(out_tr, index=False)
    df_hyp.to_csv(out_hyp, index=False)

    summary = {
        "arm": f"{ARM_ID}_{ARM_VERSION}",
        "n_axis_pairs_meta": int(len(df_meta_inf)),
        "n_axis_pairs_survive_nnls_q05": int((df_meta_inf["nnls_adj_q_re"] < 0.05).sum()),
        "n_delong_pair_groups": int(len(df_dl_meta)),
        "n_biopsy_tapestrip_genes": int(len(df_bt)),
        "n_polarity_inverted_genes": int(df_bt["polarity_inverted"].sum()),
        "median_biopsy_vs_tapestrip_rho": float(df_bt["spearman_rho"].median()),
        "n_trials_scored": int(len(df_trial_score)),
        "n_comp_adj_de_rows": int(len(df_de)),
        "n_zeroshot_auc_rows": int(len(df_auc)),
        "bar_increment": BAR_INCREMENT,
    }
    out_sum = out_dir / "103EvE_v5_summary.json"
    write_strict_json(out_sum, summary)

    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="103EvE_v5.py",
        requested_method="NNLS_Deconvolution_DLMeta_DeLongMeta_TapeStripPolarity_3TrialDiD",
        executed_method="NNLS_Deconvolution_DLMeta_DeLongMeta_TapeStripPolarity_3TrialDiD",
        input_files=[p_hyp, p_inf, p_de, p_auc, p_dl, p_bt, p_did, p_cl, p_logo, p_pso],
        output_files=[out_inf, out_dl, out_bt, out_tr, out_hyp, out_sum],
        parameters={"fisher_z_dl": True},
        summary_metrics=summary,
        out_dir=out_dir,
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 103EvE v5.0 (ENTER-SIS 4.4)")
    parser.add_argument("--data-dir", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=None)
    parser.add_argument("--self-test", action="store_true")
    args, _ = parser.parse_known_args()
    data_dir, out_dir = resolve_dirs(f"{ARM_ID}_v5", args.data_dir, args.out_dir)
    res = run_103EvE_v5(data_dir, out_dir, skip_live_api=args.self_test)
    print(f"[{ARM_ID} {ARM_VERSION}] DONE:", res)


if __name__ == "__main__":
    main()
