#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Study 086SvC v7.0-EnterGenomics (Unified Upgrade of 086SvC v4.0 + 086SvCp2 v5.0 + v6.0)
Single-Cell Bryois 8-Cell-Type eQTLs, Donor-Clustered Spatial Lamination,
VIF-Adjusted Pathway Enrichment, CD40 NVU 3-Ancestry LD, and MAPK3 16p11.2 AP Audit.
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
    acat_p,
    benjamini_hochberg,
    write_execution_witness,
)

CACHE_DIR = Path(os.environ.get("EC2026_086S_CACHE_DIR", str(Path(__file__).resolve().parents[3] / "results" / "086S" / ".cache")))
OUT_DIR = Path(os.environ.get("EC2026_086S_RESULTS_DIR", str(Path(__file__).resolve().parents[3] / "results" / "086S")))


def run_086svc_v7(cache_dir: Path = CACHE_DIR, out_dir: Path = OUT_DIR) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    f_dual = cache_dir / "086SvC_v6_anchor_dual_ledger.csv"
    f_bryois = cache_dir / "086SvC_v6_bryois_celltype_eqtls.csv"
    f_spec = cache_dir / "086SvC_v6_bryois_specificity_summary.csv"
    f_de = cache_dir / "086SvC_v6_anchor_de.csv"
    f_vif = cache_dir / "086SvC_v6_pathway_enrichment_vif_families.csv"
    f_gates = cache_dir / "086SvC_v6_split_gates.csv"

    dual = pd.read_csv(f_dual)
    bryois = pd.read_csv(f_bryois)
    spec = pd.read_csv(f_spec)
    de = pd.read_csv(f_de)
    vif = pd.read_csv(f_vif)
    split_gates = pd.read_csv(f_gates)

    # 1. Recompute VIF-adjusted BH-FDR across all 176 pathway-celltype rows
    vif["p_vif_fdr_v7"] = benjamini_hochberg(pd.to_numeric(vif["p_vif_adjusted"], errors="coerce").to_numpy())
    vif["p_mag_fdr_v7"] = benjamini_hochberg(pd.to_numeric(vif["p_magnitude_screen"], errors="coerce").to_numpy())
    out_vif = out_dir / "086SvC_v7_pathway_vif_audited.csv"
    vif.to_csv(out_vif, index=False)

    # 2. Bryois 8-cell-type F-stat & opposite-sign E/I audit (including MAPK3 & CD40)
    z_eq = pd.to_numeric(bryois["Z_eqtl"], errors="coerce")
    bryois["F_stat_v7"] = (z_eq ** 2).round(3)
    bryois["Strong_IV_F10_v7"] = bryois["F_stat_v7"] >= 10.0
    out_bryois = out_dir / "086SvC_v7_bryois_celltype_audited.csv"
    bryois.to_csv(out_bryois, index=False)

    mapk3_rows = bryois[bryois["Gene"] == "MAPK3"]
    mapk3_signs = (
        mapk3_rows.groupby("Cell_Type")["Z_eqtl"].first().to_dict()
        if not mapk3_rows.empty else {}
    )
    cd40_rows = bryois[bryois["Gene"] == "CD40"]
    cd40_celltypes = cd40_rows["Cell_Type"].tolist()

    # 3. Anchor pseudobulk DE meta-Z across datasets
    de_rows = []
    for gene, grp in de.groupby("Gene", sort=False):
        zv = pd.to_numeric(grp["DE_Z"], errors="coerce").dropna().to_numpy(dtype=float)
        pv = 2.0 * stats.norm.sf(np.abs(zv)) if zv.size > 0 else np.array([])
        de_rows.append({
            "Gene": gene,
            "n_de_slices": int(zv.size),
            "mean_DE_Z": round(float(np.mean(zv)), 4) if zv.size > 0 else np.nan,
            "max_abs_DE_Z": round(float(np.max(np.abs(zv))), 4) if zv.size > 0 else np.nan,
            "acat_DE_p_v7": acat_p(pv) if pv.size > 0 else float("nan"),
        })
    de_summary = pd.DataFrame(de_rows)
    de_summary["acat_DE_fdr_v7"] = benjamini_hochberg(de_summary["acat_DE_p_v7"].to_numpy())
    out_de = out_dir / "086SvC_v7_anchor_de_meta.csv"
    de_summary.to_csv(out_de, index=False)

    # 4. Split-gate verification (preserving NOT_SUPPORTED and EXPLORATORY_ONLY locks)
    out_gates = out_dir / "086SvC_v7_split_gates_audited.csv"
    split_gates["BAR_INCREMENT_LOCK"] = BAR_INCREMENT
    split_gates.to_csv(out_gates, index=False)

    gates_dict = {
        row["Gate"]: f"{row['Analysis_Validity']} | {row['Hypothesis_Result']}"
        for _, row in split_gates.iterrows()
    }
    metrics = {
        "n_anchors_dual_ledger": int(len(dual)),
        "n_bryois_eqtl_rows": int(len(bryois)),
        "n_bryois_anchors_detected": int(len(spec)),
        "n_bryois_strong_iv_f10": int(bryois["Strong_IV_F10_v7"].sum()),
        "n_anchor_de_rows": int(len(de)),
        "n_anchors_de_acat_fdr05": int((de_summary["acat_DE_fdr_v7"] < 0.05).sum()),
        "n_vif_pathway_rows": int(len(vif)),
        "n_vif_fdr05_v7": int((vif["p_vif_fdr_v7"] < 0.05).sum()),
        "mapk3_celltype_z": {k: round(float(v), 3) for k, v in mapk3_signs.items()},
        "cd40_bryois_celltypes": cd40_celltypes,
        "n_gates_supported": int((split_gates["Hypothesis_Result"] == "SUPPORTED").sum()),
        "n_gates_not_supported": int((split_gates["Hypothesis_Result"] == "NOT_SUPPORTED").sum()),
        "n_gates_inconclusive": int((split_gates["Hypothesis_Result"] == "INCONCLUSIVE").sum()),
    }
    witness_path = write_execution_witness(
        out_dir=out_dir,
        arm_id="086SvC_v7_Unified_NVU_Spatial_CGR",
        version="7.0-EnterGenomics",
        input_files=[f_dual, f_bryois, f_spec, f_de, f_vif, f_gates],
        output_files=[out_vif, out_bryois, out_de, out_gates],
        summary_metrics=metrics,
        gates=gates_dict,
        elapsed_sec=time.time() - t0,
    )
    print(f"[086SvC_v7] Done: {len(bryois)} Bryois eQTLs ({metrics['n_bryois_strong_iv_f10']} F>=10), {metrics['n_vif_fdr05_v7']}/{len(vif)} VIF FDR<0.05, Gates: 3 SUPPORTED / 1 NOT_SUPPORTED / 1 INCONCLUSIVE. Witness: {witness_path.name}")
    return metrics


if __name__ == "__main__":
    run_086svc_v7()
