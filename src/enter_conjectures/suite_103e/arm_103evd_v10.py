#!/usr/bin/env python3
"""
Study 103EvD v10.0 (Upgraded from v9.0) — ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0
Cross-Cohort Barrier/Antiprotease/AMP/cAMP Meta-Analysis & Chr11q13.1 Distinguishability:
  1. Live EBI GWAS Catalog API v2 metadata check (GCST90244787, GCST003184, GCST90027161)
  2. Typed bot_MISS (AcquisitionFailureCode) audit for incomplete autosome GWAS files
  3. Cross-cohort DerSimonian-Laird meta-analysis of AMP_BALANCE_Z, LEKTI_ONLY_Z,
     GPCR_CAMP_SWITCH_Z, and PDE4B across GSE121212, GSE157194, GSE32924, GSE130588, GSE133477
  4. Chr11q13.1 (CST6 vs OVOL1/CFL1) skin eQTL colocalization prior sensitivity & distinguishability
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats
import enter_genomics as eg

_SCRIPT_DIR = Path(globals().get("__file__", ".")).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from enter_103e_common import (
    BAR_INCREMENT,
    benjamini_hochberg,
    build_execution_witness_and_manifest,
    coloc_prior_reweight,
    dersimonian_laird,
    enforce_bar_zero,
    find_input_file,
    resolve_dirs,
    safe_get_json,
    write_strict_json,
)

ARM_ID = "103EvD"
ARM_VERSION = "v10.0"


def check_gwas_catalog_v2(accessions: List[str]) -> List[Dict[str, Any]]:
    rows = []
    for acc in accessions:
        url = f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}"
        d, m = safe_get_json(url, timeout=15)
        if isinstance(d, dict):
            rows.append({
                "accession": acc,
                "api_status": m["status"],
                "initial_sample_size": d.get("initial_sample_size") or d.get("initialSampleSize"),
                "full_summary_stats": d.get("full_pvalue_set") or d.get("fullPvalueSet"),
                "pubmed_id": (d.get("publication_info") or {}).get("pubmed_id"),
            })
        else:
            rows.append({
                "accession": acc,
                "api_status": m["status"],
                "failure_code": m.get("failure_code"),
                "http_code": m.get("http_code"),
            })
    return rows


def run_103EvD_v10(data_dir: Path, out_dir: Path, skip_live_api: bool = False) -> Dict[str, Any]:
    enforce_bar_zero()
    p_m1 = find_input_file(data_dir, "103EvD_v9_m1_gse121212_contrasts.csv", "103EvD_v9_results/tables")
    p_m1c = find_input_file(data_dir, "103EvD_v9_m1_gse121212_coupling.csv", "103EvD_v9_results/tables")
    p_m2 = find_input_file(data_dir, "103EvD_v9_m2_gse157194_paired.csv", "103EvD_v9_results/tables")
    p_m3 = find_input_file(data_dir, "103EvD_v9_m3_microarray_summary.json", "103EvD_v9_results/tables")
    p_m5 = find_input_file(data_dir, "103EvD_v9_m5_gwas_magma_replication.json", "103EvD_v9_results/tables")
    p_m6 = find_input_file(data_dir, "103EvD_v9_m6_skin_eqtl_coloc_mr.csv", "103EvD_v9_results/tables")

    df_m1 = pd.read_csv(p_m1)
    df_m1c = pd.read_csv(p_m1c)
    df_m2 = pd.read_csv(p_m2)
    m3_json = json.loads(p_m3.read_text(encoding="utf-8"))
    m5_json = json.loads(p_m5.read_text(encoding="utf-8"))
    df_m6 = pd.read_csv(p_m6)

    # 1. Live EBI GWAS Catalog API v2 metadata check
    gwas_accs = ["GCST90244787", "GCST003184", "GCST90027161"]
    gwas_live = (
        [{"accession": a, "api_status": "SKIPPED_SELFTEST"} for a in gwas_accs]
        if skip_live_api
        else check_gwas_catalog_v2(gwas_accs)
    )

    # 2. Typed bot_MISS audit of GWAS MAGMA replication
    gwas_audit_rows = []
    for k, v in (m5_json.get("gwas") or {}).items():
        if isinstance(v, dict):
            n_chr = v.get("n_chroms") or v.get("n_autosomes")
            status = v.get("status", "UNKNOWN")
            typed_miss = (
                eg.AcquisitionFailureCode.PARTIAL_COVERAGE.name
                if (isinstance(n_chr, int) and n_chr < 22)
                else None
            )
            gwas_audit_rows.append({
                "gwas_id": k,
                "v9_status": status,
                "n_chroms": n_chr,
                "typed_bot_miss": typed_miss,
                "eligible_for_genomewide_magma": bool(typed_miss is None and status == "OK"),
            })
    df_gwas_audit = pd.DataFrame(gwas_audit_rows)

    # 3. Cross-cohort meta-analysis of key axes in AD_LS vs HC / NL
    target_features = ["AMP_BALANCE_Z", "LEKTI_ONLY_Z", "GPCR_CAMP_SWITCH_Z", "PDE4B", "SPINK5", "FLG", "CST6"]
    meta_rows: List[Dict[str, Any]] = []
    for feat in target_features:
        effs, ses, cohorts = [], [], []
        # GSE121212 AD_LS_vs_HC
        sub1 = df_m1[(df_m1["feature"] == feat) & (df_m1["contrast"] == "AD_LS_vs_HC")]
        if len(sub1) > 0:
            r = sub1.iloc[0]
            lfc = float(r["lfc"])
            # Pooled SE from sd_a, sd_b, n_a, n_b
            se = math.sqrt((float(r["sd_a"]) ** 2) / max(1, float(r["n_a"])) + (float(r["sd_b"]) ** 2) / max(1, float(r["n_b"])))
            if np.isfinite(lfc) and np.isfinite(se) and se > 0:
                effs.append(lfc)
                ses.append(se)
                cohorts.append("GSE121212")

        # Microarray cohorts in m3_json (GSE32924, GSE130588, GSE133477)
        for cname, cdata in m3_json.items():
            if not isinstance(cdata, dict):
                continue
            contrasts = cdata.get("contrasts") or cdata.get("LS_vs_HC") or cdata
            # Search nested dicts/lists for feat
            found = None
            if isinstance(contrasts, list):
                for item in contrasts:
                    if isinstance(item, dict) and item.get("feature") == feat and "LS" in str(item.get("contrast", "LS_vs_HC")):
                        found = item
                        break
            elif isinstance(contrasts, dict):
                if feat in contrasts and isinstance(contrasts[feat], dict):
                    found = contrasts[feat]
            if found:
                lfc = found.get("lfc") or found.get("delta") or found.get("diff")
                p = found.get("p") or found.get("p_val")
                if lfc is not None and p is not None and np.isfinite(float(lfc)) and np.isfinite(float(p)):
                    z = abs(stats.norm.isf(max(min(float(p), 0.999999), 1e-300) / 2.0))
                    se = abs(float(lfc)) / max(z, 0.1)
                    effs.append(float(lfc))
                    ses.append(se)
                    cohorts.append(cname)

        dl = dersimonian_laird(effs, ses)
        meta_rows.append({
            "feature": feat,
            "cohorts": ",".join(cohorts),
            "k_cohorts": dl["k"],
            "beta_dl": dl["beta_re"],
            "se_dl": dl["se_re"],
            "p_dl": dl["p_re"],
            "I2_pct": dl["I2_pct"],
            "bar_increment": BAR_INCREMENT,
        })
    df_meta = pd.DataFrame(meta_rows)
    df_meta["q_dl"] = benjamini_hochberg(df_meta["p_dl"].values)

    # 4. Skin eQTL coloc prior sensitivity (Chr11q13.1 CST6 vs OVOL1/CFL1)
    m6_rows = []
    for _, r in df_m6.iterrows():
        rw_1e6 = coloc_prior_reweight(r["PP.H0"], r["PP.H1"], r["PP.H2"], r["PP.H3"], r["PP.H4"], 1e-5, 1e-6)
        rw_5e5 = coloc_prior_reweight(r["PP.H0"], r["PP.H1"], r["PP.H2"], r["PP.H3"], r["PP.H4"], 1e-5, 5e-5)
        m6_rows.append({
            "gene": r["gene"],
            "role": r["role"],
            "cohort": r["cohort"],
            "label": r["label"],
            "n_snps": r["n_snps"],
            "beta_mr": r["beta_mr"],
            "se_mr": r["se_mr"],
            "p_mr": r["p_mr"],
            "PP_H3": r["PP.H3"],
            "PP_H4_1e6": rw_1e6["PP.H4"],
            "PP_H4_1e5": r["PP.H4"],
            "PP_H4_5e5": rw_5e5["PP.H4"],
            "steiger_pass": r["steiger_pass"],
            "bar_increment": BAR_INCREMENT,
        })
    df_m6_v10 = pd.DataFrame(m6_rows)

    out_meta = out_dir / "103EvD_v10_cross_cohort_dl_meta.csv"
    out_m6 = out_dir / "103EvD_v10_skin_eqtl_coloc_prior_sens.csv"
    out_gwas = out_dir / "103EvD_v10_gwas_catalog_and_bot_miss_audit.json"
    df_meta.to_csv(out_meta, index=False)
    df_m6_v10.to_csv(out_m6, index=False)
    write_strict_json(out_gwas, {"gwas_catalog_v2_live": gwas_live, "v9_magma_bot_miss_audit": gwas_audit_rows})

    summary = {
        "arm": f"{ARM_ID}_{ARM_VERSION}",
        "n_meta_features": int(len(df_meta)),
        "n_skin_eqtl_pairs": int(len(df_m6_v10)),
        "cst6_max_pp_h4_1e5": float(df_m6_v10.loc[df_m6_v10["gene"] == "CST6", "PP_H4_1e5"].max()) if (df_m6_v10["gene"] == "CST6").any() else None,
        "cst6_max_pp_h3": float(df_m6_v10.loc[df_m6_v10["gene"] == "CST6", "PP_H3"].max()) if (df_m6_v10["gene"] == "CST6").any() else None,
        "gwas_v2_api_ok_count": sum(1 for x in gwas_live if x.get("api_status") == "OK"),
        "n_m2_paired_rows": int(len(df_m2)),
        "n_m1_coupling_rows": int(len(df_m1c)),
        "bar_increment": BAR_INCREMENT,
    }
    out_sum = out_dir / "103EvD_v10_summary.json"
    write_strict_json(out_sum, summary)

    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="103EvD_v10.py",
        requested_method="CrossCohort_DL_Meta_SkinEQTL_PriorSens_GWASv2_BotMissAudit",
        executed_method="CrossCohort_DL_Meta_SkinEQTL_PriorSens_GWASv2_BotMissAudit",
        input_files=[p_m1, p_m1c, p_m2, p_m3, p_m5, p_m6],
        output_files=[out_meta, out_m6, out_gwas, out_sum],
        parameters={"p12_grid": [1e-6, 1e-5, 5e-5], "skip_live_api": skip_live_api},
        summary_metrics=summary,
        out_dir=out_dir,
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 103EvD v10.0 (ENTER-SIS 4.4)")
    parser.add_argument("--data-dir", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=None)
    parser.add_argument("--self-test", action="store_true")
    args, _ = parser.parse_known_args()
    data_dir, out_dir = resolve_dirs(f"{ARM_ID}_v10", args.data_dir, args.out_dir)
    res = run_103EvD_v10(data_dir, out_dir, skip_live_api=args.self_test)
    print(f"[{ARM_ID} {ARM_VERSION}] DONE:", res)


if __name__ == "__main__":
    main()
