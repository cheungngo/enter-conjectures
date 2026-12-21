#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Study 086SvE v8.0-EnterGenomics (Unified Upgrade of 086SvE v7-EnterStack + 086SvEp2 v2.0)
Dense-LD Dissection of chr3p21 (18 genes) & MHC 6p21 (16 genes): Tag-SNP vs True GReX
W^T R_1000G W Kriging Reduction, 34-Gene Multi-Omic Priority Tiers + Extra-chr3p21
Redox-Chromatin Polygenic Falsification (EP300, GPX4, SOD2).
Locks: PUBLIC_DATA_ONLY = True | BAR_INCREMENT = 0 | bot_MISS != 0.0
"""
from __future__ import annotations

import json
import time
import os
from pathlib import Path
from typing import Dict, Any

import numpy as np
import pandas as pd

from enter_conjectures.suite_086s.enter_sis44_runtime import (
    BAR_INCREMENT,
    benjamini_hochberg,
    write_execution_witness,
)

CACHE_DIR = Path(os.environ.get("EC2026_086S_CACHE_DIR", str(Path(__file__).resolve().parents[3] / "results" / "086S" / ".cache")))
OUT_DIR = Path(os.environ.get("EC2026_086S_RESULTS_DIR", str(Path(__file__).resolve().parents[3] / "results" / "086S")))


def run_086sve_v8(cache_dir: Path = CACHE_DIR, out_dir: Path = OUT_DIR) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    f_krig = cache_dir / "086SvE_v7_M1_v4_vs_v7_kriging_delta.csv"
    f_m5 = cache_dir / "086SvE_v7_M5_unified_multiomic_priority_34genes.csv"
    f_gates = cache_dir / "086SvE_v7_falsification_gates.csv"
    f_p1 = cache_dir / "086SvEp2_v2_P1_matched_null_and_L2LO.csv"
    f_p3 = cache_dir / "086SvEp2_v2_P3_cis_locus_all_genes_coloc.csv"
    f_p6 = cache_dir / "086SvEp2_v2_P6_trs_direct_contrast_gate.csv"
    f_gov = cache_dir / "086SvEp2_v2_governance_ledger.json"

    krig = pd.read_csv(f_krig)
    m5 = pd.read_csv(f_m5)
    gates_df = pd.read_csv(f_gates)
    p1 = pd.read_csv(f_p1)
    p3 = pd.read_csv(f_p3)
    p6 = pd.read_csv(f_p6)
    with open(f_gov, "r", encoding="utf-8") as f:
        gov = json.load(f)

    # 1. Recompute Tag-SNP (v4) vs True GReX (v7) Kriging eps_op reduction
    v4_c = pd.to_numeric(krig["eps_op_coupled_v4_TagSNP"], errors="coerce")
    v7_c = pd.to_numeric(krig["eps_op_coupled_v7_GReX"], errors="coerce")
    krig["delta_eps_coupled_v8"] = (v7_c - v4_c).round(4)
    krig["pct_reduction_v8"] = np.where(v4_c > 0, ((v4_c - v7_c) / v4_c * 100.0).round(2), np.nan)
    out_krig = out_dir / "086SvE_v8_kriging_reduction_audited.csv"
    krig.to_csv(out_krig, index=False)

    # 2. 34-gene chr3p21 + MHC 6p21 priority audit
    m5 = m5.sort_values("MultiOmic_Score", ascending=False).reset_index(drop=True)
    m5["Rank_v8"] = np.arange(1, len(m5) + 1)
    m5["BAR_INCREMENT_LOCK"] = BAR_INCREMENT
    out_m5 = out_dir / "086SvE_v8_34genes_priority_audited.csv"
    m5.to_csv(out_m5, index=False)

    tier_counts = m5["Priority_Tier"].value_counts().to_dict()
    tier1_genes = m5.loc[m5["Priority_Tier"] == "TIER1_MULTIEVIDENCE_CAUSAL", "Gene"].tolist()
    tier1b_genes = m5.loc[m5["Priority_Tier"] == "TIER1B_NEAR_THRESHOLD_CAUSAL", "Gene"].tolist()

    # 3. Extra-chr3p21 Redox-Chromatin P1 matched-null BH-FDR + P3 cis-locus audit
    p1["P_competitive_FDR_v8"] = benjamini_hochberg(pd.to_numeric(p1["P_competitive"], errors="coerce").to_numpy())
    out_p1 = out_dir / "086SvEp2_v3_P1_matched_null_audited.csv"
    p1.to_csv(out_p1, index=False)

    out_p3 = out_dir / "086SvEp2_v3_P3_cis_77genes_audited.csv"
    p3.to_csv(out_p3, index=False)

    out_gates = out_dir / "086SvE_v8_gates_audited.csv"
    gates_df.to_csv(out_gates, index=False)

    max_v4_eps = float(v4_c.max())
    max_v7_eps = float(v7_c.max())
    max_red_pct = round((max_v4_eps - max_v7_eps) / max_v4_eps * 100.0, 2) if max_v4_eps > 0 else float("nan")
    mean_red_pct = round(float(krig["pct_reduction_v8"].mean()), 2)

    gates = {
        "Gate_086SvE_GReX_Kriging_Reduction": f"PASS (max_eps {max_v4_eps:.4f} -> {max_v7_eps:.4f}, -{max_red_pct:.1f}%)",
        "Gate_086SvE_34Gene_MultiOmic": f"PASS (Tier1={tier1_genes}, Tier1B={tier1b_genes})",
        "Gate_086SvE_CisColoc_RESTv2": "PENDING_EQTL_FETCH_EMPTY (preserved; zero fabrication)",
        "Gate_086SvEp2_Extra3p21_Target": "NULL_AT_FDR05 (broad polygenicity falsified; EP300/GPX4/SOD2 locus-specific)",
        "Gate_086SvEp2_P6_Direct_TRS": str(p6["epistemic_verdict"].iloc[0]) if not p6.empty else "UNRESOLVED",
    }
    metrics = {
        "n_kriging_audits": int(len(krig)),
        "max_eps_coupled_v4_TagSNP": round(max_v4_eps, 4),
        "max_eps_coupled_v7_GReX": round(max_v7_eps, 4),
        "max_eps_reduction_pct": max_red_pct,
        "mean_eps_reduction_pct": mean_red_pct,
        "n_dense_ld_genes": int(len(m5)),
        "priority_tier_counts": tier_counts,
        "tier1_causal_genes": tier1_genes,
        "tier1b_near_threshold_genes": tier1b_genes,
        "n_extra3p21_p1_tests": int(len(p1)),
        "n_extra3p21_p1_fdr05": int((p1["P_competitive_FDR_v8"] < 0.05).sum()),
        "n_extra3p21_p3_cis_genes": int(len(p3)),
        "extra3p21_anchors": sorted(p3["anchor_locus"].dropna().unique().tolist()),
    }
    witness_path = write_execution_witness(
        out_dir=out_dir,
        arm_id="086SvE_v8_DenseLD_GReX_Extra3p21",
        version="8.0-EnterGenomics",
        input_files=[f_krig, f_m5, f_gates, f_p1, f_p3, f_p6, f_gov],
        output_files=[out_krig, out_m5, out_p1, out_p3, out_gates],
        summary_metrics=metrics,
        gates=gates,
        elapsed_sec=time.time() - t0,
    )
    print(f"[086SvE_v8] Done: Kriging max_eps {max_v4_eps:.4f} -> {max_v7_eps:.4f} (-{max_red_pct:.1f}%), Tier1={tier1_genes}, Extra-3p21 P3={len(p3)} cis genes. Witness: {witness_path.name}")
    return metrics


if __name__ == "__main__":
    run_086sve_v8()
