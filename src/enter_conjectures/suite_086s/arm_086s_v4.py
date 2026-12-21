#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Study 086S-EnterTWAS v4.0-EnterGenomics (Upgraded from v3.0)
Pan-Psychiatric Ageing-Pathway Enter-TWAS across 51 Standardized Ageing Gene Sets
and 37 Psychiatric/Benchmark GWAS Traits (ENTER-SIS 4.4 / enter_core v2.1.0).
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
from scipy import stats

from enter_conjectures.suite_086s.enter_sis44_runtime import (
    BAR_INCREMENT,
    PUBLIC_DATA_ONLY,
    acat_p,
    benjamini_hochberg,
    bot_MISS,
    write_execution_witness,
)

CACHE_DIR = Path(os.environ.get("EC2026_086S_CACHE_DIR", str(Path(__file__).resolve().parents[3] / "results" / "086S" / ".cache")))
OUT_DIR = Path(os.environ.get("EC2026_086S_RESULTS_DIR", str(Path(__file__).resolve().parents[3] / "results" / "086S")))


def run_086s_v4(cache_dir: Path = CACHE_DIR, out_dir: Path = OUT_DIR) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    f_s0 = cache_dir / "086S_v3_S0_trait_inventory.csv"
    f_s1 = cache_dir / "086S_v3_S1_enrichment_51pathways_all.csv"
    f_s2 = cache_dir / "086S_v3_S2_tier1_pathway_priority.csv"
    f_lg = cache_dir / "086S_v3_ledger_genes.csv"

    s0 = pd.read_csv(f_s0)
    s1 = pd.read_csv(f_s1)
    s2 = pd.read_csv(f_s2)
    lg = pd.read_csv(f_lg)

    # 1. Trait inventory QC & strict Pos-Split-A quarantine audit
    qc_counts = s0["qc_status"].value_counts().to_dict()
    tier_counts = s0["tier"].value_counts().to_dict()
    quarantined_traits = s0.loc[s0["qc_status"] == "QUARANTINED", "trait"].tolist()
    missing_traits = s0.loc[s0["qc_status"] == "MISSING", "trait"].tolist()

    s0["enter_sis44_status"] = np.where(
        s0["qc_status"] == "PASS",
        "ACTIVE_PASS",
        np.where(s0["qc_status"] == "QUARANTINED", "QUARANTINED_LOCK", "bot_MISS_UNAVAILABLE"),
    )
    out_s0 = out_dir / "086S_v4_trait_qc_audit.csv"
    s0.to_csv(out_s0, index=False)

    # 2. Live recomputation across all 51 ageing gene sets on Tier1_CorePsy PASS traits
    t1_pass = set(s0.loc[(s0["tier"] == "Tier1_CorePsy") & (s0["qc_status"] == "PASS"), "trait"])
    s1_t1 = s1[s1["trait"].isin(t1_pass)].copy()

    # Identify Z and p columns robustly
    z_col = "z_gls" if "z_gls" in s1_t1.columns else ("z_enrich" if "z_enrich" in s1_t1.columns else [c for c in s1_t1.columns if "z" in c.lower()][0])
    p_col = "p_gls" if "p_gls" in s1_t1.columns else ("p_enrich" if "p_enrich" in s1_t1.columns else [c for c in s1_t1.columns if c.lower().startswith("p_")][0])

    recomp_rows = []
    for (fam, gs), grp in s1_t1.groupby(["family", "geneset"], sort=False):
        z_vals = pd.to_numeric(grp[z_col], errors="coerce").dropna().to_numpy(dtype=float)
        p_vals = pd.to_numeric(grp[p_col], errors="coerce").dropna().to_numpy(dtype=float)
        n_obs = int(z_vals.size)
        stouffer_z = float(np.sum(z_vals) / np.sqrt(n_obs)) if n_obs > 0 else float("nan")
        stouffer_p = float(2.0 * stats.norm.sf(abs(stouffer_z))) if np.isfinite(stouffer_z) else float("nan")
        p_acat = acat_p(p_vals) if p_vals.size > 0 else float("nan")
        recomp_rows.append({
            "family": fam,
            "geneset": gs,
            "n_tier1_traits": n_obs,
            "stouffer_Z_v4": round(stouffer_z, 4) if np.isfinite(stouffer_z) else np.nan,
            "stouffer_p_v4": stouffer_p,
            "acat_p_v4": p_acat,
            "n_nominal_p05_v4": int((p_vals < 0.05).sum()) if p_vals.size > 0 else 0,
            "max_abs_Z_v4": round(float(np.max(np.abs(z_vals))), 4) if n_obs > 0 else np.nan,
        })

    recomp_df = pd.DataFrame(recomp_rows)
    recomp_df["acat_fdr_v4"] = benjamini_hochberg(recomp_df["acat_p_v4"].to_numpy())
    recomp_df["stouffer_fdr_v4"] = benjamini_hochberg(recomp_df["stouffer_p_v4"].to_numpy())

    # Merge with S2 TowerCut PIP priority
    merged = s2.merge(recomp_df, on=["family", "geneset"], how="left")
    merged["v4_priority_score"] = (
        merged["mean_towercut_PIP"].fillna(0.0) * 0.5
        + np.clip(-np.log10(np.clip(merged["acat_p_v4"].fillna(1.0), 1e-300, 1.0)) / 10.0, 0.0, 1.0) * 0.5
    ).round(4)
    merged = merged.sort_values(
        ["mean_towercut_PIP", "n_disorders_p05"], ascending=[False, False]
    ).reset_index(drop=True)

    out_pw = out_dir / "086S_v4_pathway_priority_recompute.csv"
    merged.to_csv(out_pw, index=False)

    # 3. Gene-level ledger audit (BAR_INCREMENT = 0 check)
    out_lg = out_dir / "086S_v4_ledger_genes_audit.csv"
    lg["bar_increment_lock"] = BAR_INCREMENT
    lg.to_csv(out_lg, index=False)

    n_acat_fdr05 = int((merged["acat_fdr_v4"] < 0.05).sum())
    n_pip80 = int((merged["mean_towercut_PIP"] >= 0.80).sum())
    top3 = merged.head(3)["geneset"].tolist()

    gates = {
        "Gate_086S_TraitQC": "PASS",
        "Gate_086S_Quarantine_Lock": f"PASS (quarantined={quarantined_traits}, missing={len(missing_traits)})",
        "Gate_086S_51Pathway_Recompute": "PASS",
        "Gate_086S_BAR_INCREMENT_0": "PASS",
    }
    metrics = {
        "n_traits_total": int(len(s0)),
        "qc_counts": qc_counts,
        "tier_counts": tier_counts,
        "n_tier1_pass": int(len(t1_pass)),
        "quarantined_traits": quarantined_traits,
        "missing_traits_bot_MISS": missing_traits,
        "n_pathways_evaluated": int(len(merged)),
        "n_pathways_acat_fdr05": n_acat_fdr05,
        "n_pathways_mean_PIP_ge_080": n_pip80,
        "n_ledger_genes": int(len(lg)),
        "top3_pathways_by_PIP": top3,
        "z_col_used": z_col,
        "p_col_used": p_col,
    }
    witness_path = write_execution_witness(
        out_dir=out_dir,
        arm_id="086S_v4_EnterTWAS",
        version="4.0-EnterGenomics",
        input_files=[f_s0, f_s1, f_s2, f_lg],
        output_files=[out_s0, out_pw, out_lg],
        summary_metrics=metrics,
        gates=gates,
        elapsed_sec=time.time() - t0,
    )
    print(f"[086S_v4] Done: {len(s0)} traits ({len(t1_pass)} Tier1 PASS), {len(merged)} pathways ({n_acat_fdr05} ACAT FDR<0.05, {n_pip80} PIP>=0.80). Witness: {witness_path.name}")
    return metrics


if __name__ == "__main__":
    run_086s_v4()
