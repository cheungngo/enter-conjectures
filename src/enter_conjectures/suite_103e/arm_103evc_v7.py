#!/usr/bin/env python3
"""
Study 103EvC v7.0 (Upgraded from v6.0) — ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0
Multi-Modal Single-Cell + Spatial Visium (GSE197023) + Germline-vs-Somatic cis-Chi2 Audit:
  1. Live Ensembl GRCh38 REST resolution of CRLF2 (PAR1 chrX) fixing v6 COORD_UNRESOLVED
  2. 19-slide Visium DerSimonian-Laird random-effects meta-analysis + immune-burden attenuation
  3. 10,000-draw permutation test of germline-vs-somatic cis-chi2 enrichment
  4. 5q31 / 2q12 dual-locus Leave-One-Locus-Out (LOLO) stability check
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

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
    safe_get_json,
    write_strict_json,
)

ARM_ID = "103EvC"
ARM_VERSION = "v7.0"


def run_103EvC_v7(data_dir: Path, out_dir: Path, skip_live_api: bool = False) -> Dict[str, Any]:
    enforce_bar_zero()
    p_hyp = find_input_file(data_dir, "103EvC_v6_hypothesis_ledger.csv", "103EvC_v6_results")
    p_slides = find_input_file(data_dir, "103EvC_v6_visium_gse197023_slides.csv", "103EvC_v6_results")
    p_layer = find_input_file(data_dir, "103EvC_v6_visium_gse197023_layer_null.csv", "103EvC_v6_results")
    p_gene = find_input_file(data_dir, "103EvC_v6_cis_chi2_gene_detail.csv", "103EvC_v6_results")
    p_comp = find_input_file(data_dir, "103EvC_v6_cis_chi2_compartment_enrichment.csv", "103EvC_v6_results")
    p_ilc2 = find_input_file(data_dir, "103EvC_v6_ilc2_paired_sign_test.csv", "103EvC_v6_results")
    p_trm = find_input_file(data_dir, "103EvC_v6_trm_cyslt_audit.csv", "103EvC_v6_results")

    df_hyp = pd.read_csv(p_hyp)
    df_slides = pd.read_csv(p_slides)
    df_layer = pd.read_csv(p_layer)
    df_gene = pd.read_csv(p_gene)
    df_comp = pd.read_csv(p_comp)
    df_ilc2 = pd.read_csv(p_ilc2)
    df_trm = pd.read_csv(p_trm)

    # 1. Live Ensembl GRCh38 resolution of CRLF2 (fixing v6 COORD_UNRESOLVED on PAR1)
    if skip_live_api:
        crlf2_res = {"status": "SKIPPED_SELFTEST"}
    else:
        d, m = safe_get_json(
            "https://rest.ensembl.org/lookup/symbol/homo_sapiens/CRLF2?content-type=application/json"
        )
        crlf2_res = {
            "status": m["status"],
            "ensembl_id": d.get("id") if isinstance(d, dict) else None,
            "chrom": d.get("seq_region_name") if isinstance(d, dict) else None,
            "start": d.get("start") if isinstance(d, dict) else None,
            "end": d.get("end") if isinstance(d, dict) else None,
            "par_region": "PAR1_chrX_chrY",
            "gwas_autosome_status": "CHR_X_NOT_COVERED",
            "note": "Resolved GRCh38 PAR1 coordinates live; excluded from autosome-only Budu-Aggrey 2023 GWAS with typed bot_MISS (CHR_X_NOT_COVERED).",
        }

    # 2. Visium 19-slide DerSimonian-Laird meta-analysis of excess Moran's I (moran_i - null_mean_layer)
    vis_rows: List[Dict[str, Any]] = []
    for (score_mode, k_nn, cond, pair), g in df_slides.groupby(["score_mode", "k_nn", "condition", "pair"]):
        excess = (g["moran_i"] - g["null_mean_layer"]).values
        # Asymptotic Moran's I SE scales ~ 1/sqrt(n_spots)
        ses = 1.0 / np.sqrt(np.maximum(g["n_spots"].values.astype(float), 10.0))
        dl = dersimonian_laird(excess, ses)
        vis_rows.append({
            "score_mode": score_mode,
            "k_nn": int(k_nn),
            "condition": cond,
            "pair": pair,
            "n_slides": int(len(g)),
            "mean_moran_i": float(g["moran_i"].mean()),
            "mean_null_layer": float(g["null_mean_layer"].mean()),
            "dl_excess_moran_i": dl["beta_re"],
            "dl_se": dl["se_re"],
            "dl_p": dl["p_re"],
            "dl_I2_pct": dl["I2_pct"],
            "pct_slides_layer_p_lt05": float((g["perm_p_layer_stratified"] < 0.05).mean() * 100.0),
        })
    df_vis_meta = pd.DataFrame(vis_rows)
    df_vis_meta["dl_q"] = benjamini_hochberg(df_vis_meta["dl_p"].values)

    # Compute raw vs immune_burden_residualized attenuation in AD_Lesional (k=6)
    ad_k6 = df_vis_meta[(df_vis_meta["condition"] == "AD_Lesional") & (df_vis_meta["k_nn"] == 6)]
    piv_att = ad_k6.pivot(index="pair", columns="score_mode", values="dl_excess_moran_i")
    if {"raw_logcp10k", "immune_burden_residualized"}.issubset(piv_att.columns):
        piv_att["attenuation_pct"] = (
            (piv_att["raw_logcp10k"] - piv_att["immune_burden_residualized"])
            / np.maximum(np.abs(piv_att["raw_logcp10k"]), 1e-6)
            * 100.0
        )
    piv_att = piv_att.reset_index()

    # 3. 10,000-draw permutation test of germline-vs-somatic cis-chi2 enrichment & 5q31/2q12 LOLO
    rng = np.random.default_rng(20261221)
    valid_genes = df_gene.dropna(subset=["mean_chi2"]).copy()
    all_chi2 = valid_genes["mean_chi2"].values
    perm_rows: List[Dict[str, Any]] = []
    for cset, grp in valid_genes.groupby("compartment_geneset"):
        n_g = len(grp)
        obs_mean = float(grp["mean_chi2"].mean())
        # 10,000-draw permutation from gene pool
        draws = rng.choice(all_chi2, size=(10000, n_g), replace=True).mean(axis=1)
        p_perm = float((np.sum(draws >= obs_mean) + 1) / 10001.0)
        # 5q31 / 2q12 dual-locus LOLO (remove chr5 and chr2 genes)
        no_5q31 = grp[grp["chrom"].astype(str) != "5"]
        no_2q12 = grp[grp["chrom"].astype(str) != "2"]
        no_both = grp[~grp["chrom"].astype(str).isin(["2", "5"])]
        perm_rows.append({
            "compartment_geneset": cset,
            "role": grp["role"].iloc[0],
            "n_genes": int(n_g),
            "obs_mean_chi2": obs_mean,
            "perm10k_p": p_perm,
            "mean_chi2_no_chr5_5q31": float(no_5q31["mean_chi2"].mean()) if len(no_5q31) else None,
            "mean_chi2_no_chr2_2q12": float(no_2q12["mean_chi2"].mean()) if len(no_2q12) else None,
            "mean_chi2_no_chr2_chr5": float(no_both["mean_chi2"].mean()) if len(no_both) else None,
            "n_genes_no_chr2_chr5": int(len(no_both)),
        })
    df_perm = pd.DataFrame(perm_rows)
    df_perm["perm10k_q"] = benjamini_hochberg(df_perm["perm10k_p"].values)

    out_vis = out_dir / "103EvC_v7_visium_dl_meta.csv"
    out_att = out_dir / "103EvC_v7_visium_immune_attenuation.csv"
    out_perm = out_dir / "103EvC_v7_cis_chi2_perm10k_lolo.csv"
    out_crlf2 = out_dir / "103EvC_v7_crlf2_par1_resolution.json"
    out_hyp = out_dir / "103EvC_v7_hypothesis_ledger.csv"

    df_vis_meta.to_csv(out_vis, index=False)
    piv_att.to_csv(out_att, index=False)
    df_perm.to_csv(out_perm, index=False)
    write_strict_json(out_crlf2, crlf2_res)
    df_hyp.to_csv(out_hyp, index=False)

    summary = {
        "arm": f"{ARM_ID}_{ARM_VERSION}",
        "crlf2_ensembl_status": crlf2_res.get("status"),
        "crlf2_grch38_coords": (
            f"chr{crlf2_res.get('chrom')}:{crlf2_res.get('start')}-{crlf2_res.get('end')}"
            if crlf2_res.get("start") else None
        ),
        "n_visium_slide_rows": int(len(df_slides)),
        "n_visium_meta_strata": int(len(df_vis_meta)),
        "n_compartments_perm10k": int(len(df_perm)),
        "top_germline_compartment": str(df_perm.sort_values("obs_mean_chi2", ascending=False).iloc[0]["compartment_geneset"]),
        "top_germline_mean_chi2": float(df_perm["obs_mean_chi2"].max()),
        "n_ilc2_strata": int(len(df_ilc2)),
        "n_trm_strata": int(len(df_trm)),
        "bar_increment": BAR_INCREMENT,
    }
    out_sum = out_dir / "103EvC_v7_summary.json"
    write_strict_json(out_sum, summary)

    build_execution_witness_and_manifest(
        arm_id=ARM_ID,
        arm_version=ARM_VERSION,
        script_name="103EvC_v7.py",
        requested_method="SingleCell_Visium_DL_Meta_CisChi2_Perm10k_LOLO_CRLF2_PAR1",
        executed_method="SingleCell_Visium_DL_Meta_CisChi2_Perm10k_LOLO_CRLF2_PAR1",
        input_files=[p_hyp, p_slides, p_layer, p_gene, p_comp, p_ilc2, p_trm],
        output_files=[out_vis, out_att, out_perm, out_crlf2, out_hyp, out_sum],
        parameters={"n_perm": 10000, "seed": 20261221, "skip_live_api": skip_live_api},
        summary_metrics=summary,
        out_dir=out_dir,
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Study 103EvC v7.0 (ENTER-SIS 4.4)")
    parser.add_argument("--data-dir", type=str, default=None)
    parser.add_argument("--out-dir", type=str, default=None)
    parser.add_argument("--self-test", action="store_true")
    args, _ = parser.parse_known_args()
    data_dir, out_dir = resolve_dirs(f"{ARM_ID}_v7", args.data_dir, args.out_dir)
    res = run_103EvC_v7(data_dir, out_dir, skip_live_api=args.self_test)
    print(f"[{ARM_ID} {ARM_VERSION}] DONE:", res)


if __name__ == "__main__":
    main()
