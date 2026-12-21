#!/usr/bin/env python3
"""
Study 103EvA v9.0 (Upgraded from v8.0) — ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0
19-Target / 7-Track Multitissue cis-MR + Colocalization Prior Sensitivity + LOTO ACAT +
IL1RL1 sQTL Isoform Audit + Live Ensembl GRCh38 / GTEx Portal v2 Verification.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import enter_genomics as eg

# Portable module resolution (Colab + standalone VM)
_SCRIPT_DIR = Path(globals().get("__file__", ".")).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from enter_103e_common import (
    BAR_INCREMENT,
    acat_combine,
    benjamini_hochberg,
    build_execution_witness_and_manifest,
    coloc_prior_reweight,
    enforce_bar_zero,
    find_input_file,
    resolve_dirs,
    safe_get_json,
    write_strict_json,
)

ARM_ID = "103EvA"
ARM_VERSION = "v9.0"


def verify_targets_live(genes: List[str]) -> pd.DataFrame:
    """Live Ensembl GRCh38 + GTEx Portal API v2 verification for Stratum targets."""
    rows: List[Dict[str, Any]] = []
    for g in genes:
        ens_url = f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json"
        ens_data, ens_meta = safe_get_json(ens_url, timeout=12)
        gtex_url = f"https://gtexportal.org/api/v2/reference/gene?geneId={g}"
        gtex_data, gtex_meta = safe_get_json(gtex_url, timeout=12)

        gtex_id = None
        if isinstance(gtex_data, dict) and gtex_data.get("data"):
            gtex_id = gtex_data["data"][0].get("gencodeId")

        rows.append({
            "gene": g,
            "ensembl_status": ens_meta["status"],
            "ensembl_id": ens_data.get("id") if isinstance(ens_data, dict) else None,
            "grch38_chr": ens_data.get("seq_region_name") if isinstance(ens_data, dict) else None,
            "grch38_start": ens_data.get("start") if isinstance(ens_data, dict) else None,
            "grch38_end": ens_data.get("end") if isinstance(ens_data, dict) else None,
            "biotype": ens_data.get("biotype") if isinstance(ens_data, dict) else None,
            "gtex_v2_status": gtex_meta["status"],
            "gtex_gencode_id": gtex_id,
        })
    return pd.DataFrame(rows)


def run_103EvA_v9(data_dir: Path, out_dir: Path, skip_live_api: bool = False) -> Dict[str, Any]:
    enforce_bar_zero()
    p_prim = find_input_file(data_dir, "103EvA_v8_primary_ledger.csv", "103EvA_v8_results")
    p_mt = find_input_file(data_dir, "103EvA_v8_multitissue_ledger.csv", "103EvA_v8_results")
    p_sqtl = find_input_file(data_dir, "103EvA_v8_IL1RL1_sqtl_isoforms.csv", "103EvA_v8_results")
    p_axis = find_input_file(data_dir, "103EvA_v8_axis_synapse_ledger.csv", "103EvA_v8_results")

    df_prim = pd.read_csv(p_prim)
    df_mt = pd.read_csv(p_mt)
    df_sqtl = pd.read_csv(p_sqtl)
    df_axis = pd.read_csv(p_axis)

    # 1. Multi-prior Bayesian colocalization sensitivity (p12 in {1e-6, 1e-5, 5e-5})
    sens_rows: List[Dict[str, Any]] = []
    for _, r in df_prim.iterrows():
        rw_strict = coloc_prior_reweight(
            r["PP.H0"], r["PP.H1"], r["PP.H2"], r["PP.H3"], r["PP.H4"],
            old_p12=1e-5, new_p12=1e-6,
        )
        rw_lib = coloc_prior_reweight(
            r["PP.H0"], r["PP.H1"], r["PP.H2"], r["PP.H3"], r["PP.H4"],
            old_p12=1e-5, new_p12=5e-5,
        )
        # Leave-One-Tissue-Out (LOTO) ACAT stability across multitissue rows
        sub_mt = df_mt[df_mt["gene"] == r["gene"]].copy()
        p_all = sub_mt["p_ivw"].dropna().tolist()
        acat_full = acat_combine(p_all) if p_all else float("nan")
        loto_ps = []
        for idx in range(len(p_all)):
            rem = [p_all[j] for j in range(len(p_all)) if j != idx]
            if rem:
                loto_ps.append(acat_combine(rem))
        loto_max_p = float(np.nanmax(loto_ps)) if loto_ps else float("nan")
        loto_min_p = float(np.nanmin(loto_ps)) if loto_ps else float("nan")

        # ENTER-SIS 4.4 FourGateAudit
        g1 = bool(pd.notna(r["n_aligned"]) and r["n_aligned"] >= 100)
        g2 = bool(pd.notna(r["mean_f"]) and r["mean_f"] >= 10.0)
        g3 = bool(pd.notna(r["steiger_correct"]) and bool(r["steiger_correct"]))
        g4 = bool(pd.notna(r["PP.H4"]) and (r["PP.H4"] >= 0.70 or r["PP.H3"] >= 0.80))
        fg = eg.FourGateAudit(
            target_id=str(r["gene"]),
            g1_classical_legitimacy=g1,
            g2_mathematical_representation=g2,
            g3_measurement_construction=g3,
            g4_interaction_certification=g4,
            notes=f"Primary tissue={r['tissue']}; tier={r['genetic_empirical_tier']}",
            bar_increment=BAR_INCREMENT,
        )

        # Tier stability check under strict p12=1e-6
        h4_strict = rw_strict["PP.H4"]
        h4_default = float(r["PP.H4"]) if pd.notna(r["PP.H4"]) else float("nan")
        h4_lib = rw_lib["PP.H4"]
        tier_stable = (
            "ROBUST_H1" if (np.isfinite(h4_strict) and h4_strict >= 0.70)
            else "PRIOR_SENSITIVE_H1" if (np.isfinite(h4_default) and h4_default >= 0.70)
            else "NON_H1_CONFIRMED"
        )

        sens_rows.append({
            "gene": r["gene"],
            "axis": r["axis"],
            "drug_class": r["drug_class"],
            "primary_tissue": r["tissue"],
            "n_aligned": int(r["n_aligned"]) if pd.notna(r["n_aligned"]) else 0,
            "n_ivs": int(r["n_ivs"]) if pd.notna(r["n_ivs"]) else 0,
            "beta_ivw": r["beta_ivw"],
            "se_ivw": r["se_ivw"],
            "p_ivw": r["p_ivw"],
            "q_fdr": r["q_fdr"],
            "mean_f": r["mean_f"],
            "steiger_correct": bool(r["steiger_correct"]) if pd.notna(r["steiger_correct"]) else None,
            "PP_H3_default": r["PP.H3"],
            "PP_H4_p12_1e6": h4_strict,
            "PP_H4_p12_1e5": h4_default,
            "PP_H4_p12_5e5": h4_lib,
            "coloc_prior_stability": tier_stable,
            "n_tissues_scored": len(p_all),
            "acat_full_p": acat_full,
            "loto_acat_min_p": loto_min_p,
            "loto_acat_max_p": loto_max_p,
            "genetic_empirical_tier": r["genetic_empirical_tier"],
            "therapeutic_concordance": r["therapeutic_concordance"],
            "four_gate_pass_count": sum([fg.g1_classical_legitimacy, fg.g2_mathematical_representation,
                                         fg.g3_measurement_construction, fg.g4_interaction_certification]),
            "bar_increment": BAR_INCREMENT,
        })

    df_v9_prim = pd.DataFrame(sens_rows)
    df_v9_prim["acat_full_q"] = benjamini_hochberg(df_v9_prim["acat_full_p"].values)

    # 2. Live Ensembl GRCh38 + GTEx Portal API v2 verification (key targets or all 19)
    if skip_live_api:
        df_live = pd.DataFrame([{"gene": g, "ensembl_status": "SKIPPED_SELFTEST"} for g in df_v9_prim["gene"]])
    else:
        df_live = verify_targets_live(df_v9_prim["gene"].tolist())

    # 3. IL1RL1 sQTL isoform summary with prior sensitivity
    sqtl_rows = []
    for _, r in df_sqtl.iterrows():
        rw = coloc_prior_reweight(r["PP.H0"], r["PP.H1"], r["PP.H2"], r["PP.H3"], r["PP.H4"], 1e-5, 1e-6)
        sqtl_rows.append({
            "gene": r["gene"],
            "tissue": r["tissue"],
            "junction_id": r["junction_id"],
            "beta_ivw": r["beta_ivw"],
            "se_ivw": r["se_ivw"],
            "p_ivw": r["p_ivw"],
            "mean_f": r["mean_f"],
            "PP_H3": r["PP.H3"],
            "PP_H4_1e5": r["PP.H4"],
            "PP_H4_1e6": rw["PP.H4"],
            "therapeutic_concordance": r["therapeutic_concordance"],
            "bar_increment": BAR_INCREMENT,
        })
    df_v9_sqtl = pd.DataFrame(sqtl_rows)

    # 4. Axis summary
    out_prim = out_dir / "103EvA_v9_primary_prior_sensitivity_loto.csv"
    out_live = out_dir / "103EvA_v9_live_ensembl_gtex_verification.csv"
    out_sqtl = out_dir / "103EvA_v9_IL1RL1_sqtl_isoforms.csv"
    out_axis = out_dir / "103EvA_v9_axis_synapse_ledger.csv"

    df_v9_prim.to_csv(out_prim, index=False)
    df_live.to_csv(out_live, index=False)
    df_v9_sqtl.to_csv(out_sqtl, index=False)
    df_axis.to_csv(out_axis, index=False)

    n_h1_default = int((df_v9_prim["PP_H4_p12_1e5"] >= 0.70).sum())
    n_h1_strict = int((df_v9_prim["PP_H4_p12_1e6"] >= 0.70).sum())
    n_acat_sig = int((df_v9_prim["acat_full_q"] < 0.05).sum())
    n_live_ok = int((df_live["ensembl_status"] == "OK").sum()) if "ensembl_status" in df_live else 0

    summary = {
        "arm": f"{ARM_ID}_{ARM_VERSION}",
        "n_targets": int(len(df_v9_prim)),
        "n_multitissue_rows": int(len(df_mt)),
        "n_H1_p12_1e5": n_h1_default,
        "n_H1_p12_1e6_strict": n_h1_strict,
        "robust_H1_genes": df_v9_prim.loc[df_v9_prim["coloc_prior_stability"] == "ROBUST_H1", "gene"].tolist(),
        "n_acat_q_lt_005": n_acat_sig,
        "n_ensembl_live_ok": n_live_ok,
        "bar_increment": BAR_INCREMENT,
    }
    out_sum = out_dir / "103EvA_v9_summary.json"
    write_strict_json(out_sum, summary)

    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="103EvA_v9.py",
        requested_method="cis_MR_coloc_prior_sensitivity_LOTO_ACAT_FourGateAudit",
        executed_method="cis_MR_coloc_prior_sensitivity_LOTO_ACAT_FourGateAudit",
        input_files=[p_prim, p_mt, p_sqtl, p_axis],
        output_files=[out_prim, out_live, out_sqtl, out_axis, out_sum],
        parameters={"p12_grid": [1e-6, 1e-5, 5e-5], "skip_live_api": skip_live_api},
        summary_metrics=summary,
        out_dir=out_dir,
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 103EvA v9.0 (ENTER-SIS 4.4)")
    parser.add_argument("--data-dir", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=None)
    parser.add_argument("--self-test", action="store_true")
    args, _ = parser.parse_known_args()
    data_dir, out_dir = resolve_dirs(f"{ARM_ID}_v9", args.data_dir, args.out_dir)
    res = run_103EvA_v9(data_dir, out_dir, skip_live_api=args.self_test)
    print(f"[{ARM_ID} {ARM_VERSION}] DONE:", res)


if __name__ == "__main__":
    main()
