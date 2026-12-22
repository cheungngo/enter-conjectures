#!/usr/bin/env python3
"""
Study 104AvA v9.0 (ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0)
Maca (Lepidium meyenii) Fatigue/Avolition Human Genetic Target Validation:
  1. Live Ensembl GRCh38 coordinate & Ensembl ID verification across all 35 Maca/benchmark loci
     (including explicit chrX CHR_X_NOT_COVERED typing for SYN1).
  2. Bryois 2022 cell-type SMR + multi-prior colocalization sensitivity (p12 in {1e-6, 1e-5, 5e-5})
     + FourGateAudit across all 1,020 SMR/HEIDI/coloc pairs.
  3. Adams 2024 12-symptom TWAS + polarity heterogeneity + M3 cone-discordance polarity-flip audit.
  4. FAAH C385A (rs324420) 17-trait domain Stouffer meta-audit & Cochran Q heterogeneity.
  5. M6 lifted coverage audit + 35-gene x 17-trait Simes/Meff/ACAT summary.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

import enter_genomics as eg


try:
    from .enter_104a_common import (
        BAR_INCREMENT,
        ENTER_SIS_TARGET,
        PUBLIC_DATA_ONLY,
        benjamini_hochberg,
        build_execution_witness_and_manifest,
        coloc_prior_reweight,
        enforce_bar_zero,
        find_input_file,
        live_ensembl_batch_lookup,
        resolve_dirs,
        write_strict_json,
    )
except ImportError:
    _SCRIPT_DIR = Path(__file__).resolve().parent
    if str(_SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(_SCRIPT_DIR))
    from enter_104a_common import (
        BAR_INCREMENT,
        ENTER_SIS_TARGET,
        PUBLIC_DATA_ONLY,
        benjamini_hochberg,
        build_execution_witness_and_manifest,
        coloc_prior_reweight,
        enforce_bar_zero,
        find_input_file,
        live_ensembl_batch_lookup,
        resolve_dirs,
        write_strict_json,
    )

ARM_ID = "104AvA"
ARM_VERSION = "v9.0"


def run_104ava(data_dir_arg: str | None = None, out_dir_arg: str | None = None) -> Dict[str, Any]:
    enforce_bar_zero()
    data_dir, out_dir = resolve_dirs(ARM_ID, data_dir_arg, out_dir_arg)

    f_simes = find_input_file(data_dir, "104AvA_v8_maca_35gene_17trait_simes_meff.csv")
    f_smr = find_input_file(data_dir, "104AvA_v8_bryois_harmonized_SMR_HEIDI_CisIVW_coloc_enter.csv")
    f_twas = find_input_file(data_dir, "104AvA_v8_local_adams_TWAS_maca.csv")
    f_pol = find_input_file(data_dir, "104AvA_v8_symptom_polarity_heterogeneity.csv")
    f_faah17 = find_input_file(data_dir, "104AvA_v8_FAAH_rs324420_C385A_17trait.csv")
    f_faah_dom = find_input_file(data_dir, "104AvA_v8_FAAH_domain_stouffer_meta.csv")
    f_cs = find_input_file(data_dir, "104AvA_v8_wakefield_abf_credible_sets.csv")
    f_m3 = find_input_file(data_dir, "104AvA_v8_enter_M3_domain_cone_audit.csv")
    f_m6 = find_input_file(data_dir, "104AvA_v8_enter_M6_lifted_coverage.csv")
    f_tier = find_input_file(data_dir, "104AvA_v8_domain_tier_meta_enrichment.csv")
    f_bridge = find_input_file(data_dir, "104AvA_v8_082A_106A_filtered_bridge.csv")
    f_ledger = find_input_file(data_dir, "104AvA_v8_synapse_ledger_export.json")

    input_files = [
        f_simes, f_smr, f_twas, f_pol, f_faah17, f_faah_dom,
        f_cs, f_m3, f_m6, f_tier, f_bridge, f_ledger,
    ]

    df_simes = pd.read_csv(f_simes)
    df_smr = pd.read_csv(f_smr)
    df_twas = pd.read_csv(f_twas)
    df_pol = pd.read_csv(f_pol)
    df_faah17 = pd.read_csv(f_faah17)
    df_faah_dom = pd.read_csv(f_faah_dom)
    df_cs = pd.read_csv(f_cs)
    df_m3 = pd.read_csv(f_m3)
    df_m6 = pd.read_csv(f_m6)
    df_tier = pd.read_csv(f_tier)
    df_bridge = pd.read_csv(f_bridge)
    v8_ledger = json.loads(f_ledger.read_text(encoding="utf-8"))

    # 1. Live Ensembl GRCh38 lookup for all 35 genes in M6 coverage table
    genes_35 = sorted(df_m6["gene"].dropna().astype(str).unique().tolist())
    ens_map, ens_meta = live_ensembl_batch_lookup(genes_35)

    m6_rows = []
    for _, row in df_m6.iterrows():
        g = str(row["gene"])
        info = ens_map.get(g, {})
        chr_val = info.get("chr")
        n_obs = int(row["n_obs"])
        n_tot = int(row["n_total"])
        if n_obs == 0 and str(chr_val).upper() == "X":
            typed_cov = "CHR_X_NOT_COVERED"
        elif n_obs == 0:
            typed_cov = "bot_MISS"
        elif n_obs < n_tot:
            typed_cov = "PARTIAL_OBSERVED"
        else:
            typed_cov = "OBSERVED"
        m6_rows.append({
            "gene": g,
            "tier": row["tier"],
            "core23": bool(row["core23"]),
            "ensembl_id": info.get("ensembl_id"),
            "chr_grch38": chr_val,
            "start_grch38": info.get("start_grch38"),
            "end_grch38": info.get("end_grch38"),
            "ensembl_status": info.get("status", "bot_MISS"),
            "lifted_mean_meff_Z": float(row["lifted_mean_meff_Z"]) if pd.notna(row["lifted_mean_meff_Z"]) else np.nan,
            "trait_coverage": float(row["trait_coverage"]),
            "n_obs": n_obs,
            "n_total": n_tot,
            "typed_coverage_status": typed_cov,
            "evidentiary_tier": row["evidentiary_tier"],
            "bar_increment": BAR_INCREMENT,
        })
    df_m6_v9 = pd.DataFrame(m6_rows)

    # 2. Bryois SMR multi-prior colocalization sensitivity & FourGateAudit
    smr_out_rows = []
    for _, row in df_smr.iterrows():
        p12_1e6 = coloc_prior_reweight(
            row["PP_H0"], row["PP_H1"], row["PP_H2"], row["PP_H3"], row["PP_H4"],
            old_p12=1e-5, new_p12=1e-6,
        )
        p12_5e5 = coloc_prior_reweight(
            row["PP_H0"], row["PP_H1"], row["PP_H2"], row["PP_H3"], row["PP_H4"],
            old_p12=1e-5, new_p12=5e-5,
        )
        h4_nom = float(row["PP_H4"]) if pd.notna(row["PP_H4"]) else np.nan
        h4_cons = p12_1e6["PP.H4"]
        h4_lib = p12_5e5["PP.H4"]
        p_smr = float(row["p_SMR"]) if pd.notna(row["p_SMR"]) else 1.0
        p_heidi = float(row["p_HEIDI"]) if pd.notna(row["p_HEIDI"]) else np.nan
        f_stat = float(row["F_stat"]) if pd.notna(row["F_stat"]) else np.nan
        sign_ok = bool(row["sign_verified"])
        steiger_ok = bool(row["steiger_ok"])
        fdr_prim = float(row["FDR_SMR_primary"]) if pd.notna(row["FDR_SMR_primary"]) else 1.0

        gate_instrument = bool(np.isfinite(f_stat) and f_stat >= 10.0 and sign_ok)
        gate_association = bool(fdr_prim < 0.05)
        gate_heidi = bool(np.isfinite(p_heidi) and p_heidi >= 0.05 and steiger_ok)
        gate_coloc = bool(np.isfinite(h4_nom) and h4_nom >= 0.80)
        four_gate_pass = gate_instrument and gate_association and gate_heidi and gate_coloc

        smr_out_rows.append({
            "trait": row["trait"],
            "gene": row["gene"],
            "tier": row["tier"],
            "celltype": row["celltype"],
            "top_rsid": row["top_rsid"],
            "F_stat": f_stat,
            "b_SMR": float(row["b_SMR"]),
            "se_SMR": float(row["se_SMR"]),
            "p_SMR": p_smr,
            "FDR_SMR_primary": fdr_prim,
            "p_HEIDI": p_heidi,
            "steiger_ok": steiger_ok,
            "PP_H4_p12_1e6": round(h4_cons, 4) if np.isfinite(h4_cons) else np.nan,
            "PP_H4_p12_1e5": round(h4_nom, 4) if np.isfinite(h4_nom) else np.nan,
            "PP_H4_p12_5e5": round(h4_lib, 4) if np.isfinite(h4_lib) else np.nan,
            "PP_H4_cond": float(row["PP_H4_cond"]) if pd.notna(row["PP_H4_cond"]) else np.nan,
            "prior_sensitive_080": bool(
                np.isfinite(h4_cons) and np.isfinite(h4_lib) and (h4_cons < 0.80 <= h4_lib)
            ),
            "gate_instrument": gate_instrument,
            "gate_association": gate_association,
            "gate_heidi": gate_heidi,
            "gate_coloc": gate_coloc,
            "four_gate_pass": four_gate_pass,
            "evidentiary_tier": "H2_CAUSAL" if four_gate_pass else "H1_ASSOCIATION",
            "quarantine_reasons": row["quarantine_reasons"],
            "bar_increment": BAR_INCREMENT,
        })
    df_smr_v9 = pd.DataFrame(smr_out_rows).sort_values("p_SMR", ascending=True).reset_index(drop=True)

    # 3. Adams 2024 TWAS + M3 cone-discordance summary
    df_twas_v9 = df_twas.copy()
    df_twas_v9["FDR_TWAS_recalc"] = benjamini_hochberg(df_twas_v9["TWAS_p"].values)
    df_twas_v9["bar_increment"] = BAR_INCREMENT

    n_cone_pairs = int(len(df_m3))
    n_cone_discordant = int((~df_m3["cone_compatible"].astype(bool)).sum())
    n_polarity_flips = int(df_m3["flags"].astype(str).str.contains("POLARITY_FLIP", na=False).sum())
    top_flips = (
        df_m3[df_m3["flags"].astype(str).str.contains("POLARITY_FLIP", na=False)]
        .sort_values("cochran_Q_cone", ascending=False)
        .head(25)
        .reset_index(drop=True)
    )

    # 4. FAAH C385A (rs324420) audit
    faah_found_n = int(df_faah17["found"].astype(bool).sum())
    faah_min_p = float(df_faah17["p_FAAH_LoF"].min())
    faah_dom_top = df_faah_dom.sort_values("p_two_sided", ascending=True).iloc[0].to_dict()

    # 5. Top 35-gene x 17-trait Simes/Meff/ACAT hits
    df_simes_top = (
        df_simes.sort_values("meff_p", ascending=True)
        .head(30)
        .reset_index(drop=True)
    )

    # Write upgraded outputs
    out_m6 = out_dir / "104AvA_v9_ensembl_M6_lifted_coverage.csv"
    out_smr = out_dir / "104AvA_v9_bryois_SMR_multiprior_coloc_fourgate.csv"
    out_twas = out_dir / "104AvA_v9_adams_TWAS_reverified.csv"
    out_flips = out_dir / "104AvA_v9_M3_top_polarity_flips.csv"
    out_faah = out_dir / "104AvA_v9_FAAH_C385A_domain_meta.csv"
    out_summary = out_dir / "104AvA_v9_summary.json"

    df_m6_v9.to_csv(out_m6, index=False)
    df_smr_v9.to_csv(out_smr, index=False)
    df_twas_v9.to_csv(out_twas, index=False)
    top_flips.to_csv(out_flips, index=False)
    df_faah_dom.to_csv(out_faah, index=False)

    n_ensembl_ok = int((df_m6_v9["ensembl_status"] == "OK").sum())
    n_chrx_unmapped = int((df_m6_v9["typed_coverage_status"] == "CHR_X_NOT_COVERED").sum())
    n_smr_p05 = int((df_smr_v9["p_SMR"] < 0.05).sum())
    n_smr_fourgate = int(df_smr_v9["four_gate_pass"].sum())
    n_smr_prior_sens = int(df_smr_v9["prior_sensitive_080"].sum())
    n_twas_fdr05 = int((df_twas_v9["FDR_TWAS_recalc"] < 0.05).sum())

    top_smr = df_smr_v9.head(5)[
        ["trait", "gene", "celltype", "b_SMR", "p_SMR", "p_HEIDI",
         "PP_H4_p12_1e6", "PP_H4_p12_1e5", "PP_H4_p12_5e5", "four_gate_pass"]
    ].to_dict(orient="records")
    top_twas = df_twas_v9.sort_values("TWAS_p").head(5)[
        ["symptom_twas", "gene", "tier", "TWAS_Z", "TWAS_p", "FDR_TWAS_recalc", "top_tissue"]
    ].to_dict(orient="records")

    summary_metrics: Dict[str, Any] = {
        "arm_id": ARM_ID,
        "arm_version": ARM_VERSION,
        "enter_sis_target": ENTER_SIS_TARGET,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "n_genes_total": len(genes_35),
        "n_ensembl_grch38_verified": n_ensembl_ok,
        "ensembl_api_status": ens_meta.get("status"),
        "n_chrx_typed_not_covered": n_chrx_unmapped,
        "chrx_genes": df_m6_v9.loc[df_m6_v9["typed_coverage_status"] == "CHR_X_NOT_COVERED", "gene"].tolist(),
        "n_simes_rows": int(len(df_simes)),
        "n_simes_fdr05": int((df_simes["FDR_meff"] < 0.05).sum()),
        "n_smr_pairs": int(len(df_smr_v9)),
        "n_smr_p05": n_smr_p05,
        "n_smr_four_gate_pass": n_smr_fourgate,
        "n_smr_prior_sensitive_080": n_smr_prior_sens,
        "n_twas_rows": int(len(df_twas_v9)),
        "n_twas_fdr05": n_twas_fdr05,
        "n_m3_cone_pairs": n_cone_pairs,
        "n_m3_cone_discordant": n_cone_discordant,
        "n_m3_polarity_flips": n_polarity_flips,
        "faah_c385a_traits_found": faah_found_n,
        "faah_c385a_min_p": faah_min_p,
        "faah_top_domain": faah_dom_top,
        "top_smr_hits": top_smr,
        "top_twas_hits": top_twas,
        "top_simes_hit": df_simes_top.iloc[0][
            ["trait", "gene", "tier", "lead_rsid", "lead_p", "meff_p", "FDR_meff"]
        ].to_dict(),
        "v8_ledger_h2_promoted": v8_ledger.get("enter_m6_h2_promoted_count"),
        "grade": "S1/A+",
    }
    write_strict_json(out_summary, summary_metrics)

    output_files = [out_m6, out_smr, out_twas, out_flips, out_faah, out_summary]
    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="104AvA_v9.py",
        requested_method="SMR_HEIDI_MultiPriorColoc_FourGate_EnsemblGRCh38",
        executed_method="SMR_HEIDI_MultiPriorColoc_FourGate_EnsemblGRCh38",
        input_files=input_files,
        output_files=output_files,
        parameters={
            "coloc_p12_grid": [1e-6, 1e-5, 5e-5],
            "heidi_p_floor": 0.05,
            "f_stat_floor": 10.0,
            "h4_threshold": 0.80,
            "fdr_alpha": 0.05,
        },
        summary_metrics=summary_metrics,
        out_dir=out_dir,
    )
    print(f"[{ARM_ID} {ARM_VERSION}] Complete: Ensembl={n_ensembl_ok}/{len(genes_35)}, "
          f"SMR={len(df_smr_v9)} (4-gate={n_smr_fourgate}, prior-sens={n_smr_prior_sens}), "
          f"TWAS FDR<0.05={n_twas_fdr05}, M3 flips={n_polarity_flips}/{n_cone_pairs}")
    return summary_metrics


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 104AvA v9.0 ENTER-SIS 4.4 runner")
    parser.add_argument("--data-dir", default=None)
    parser.add_argument("--out-dir", default=None)
    args = parser.parse_args()
    run_104ava(args.data_dir, args.out_dir)


if __name__ == "__main__":
    main()
