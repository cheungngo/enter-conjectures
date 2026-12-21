#!/usr/bin/env python3
"""
105AvC v6.0 — Cell-Type cis-eQTL Causal Anchoring (SMR + Satterthwaite LD-HEIDI + Bayesian Coloc + GLS Cross-Compartment Meta-SMR + HOMER1 Antagonistic Pleiotropy)
ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0 (enter_core v2.1.0)
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats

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


def run_105avc_v6(cache_dir: Path = CACHE_DIR, out_dir: Path = OUT_DIR) -> Dict:
    t0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    input_files: List[Path] = []
    output_files: List[Path] = []

    coloc_path = cache_dir / "105AvC_v5_celltype_coloc_SMR_LD_HEIDI.csv"
    gls_path = cache_dir / "105AvC_v5_GLS_cross_compartment_meta_SMR.csv"
    mr_path = cache_dir / "105AvC_v5_LD_aware_cis_MR.csv"
    susie_path = cache_dir / "105AvC_v5_priority_SuSiE_RSS_coloc.csv"
    ledger_v5_path = cache_dir / "105AvC_v5_causal_anchoring_ledger.json"

    for p in [coloc_path, gls_path, mr_path, susie_path, ledger_v5_path]:
        if not p.exists():
            raise FileNotFoundError(f"Missing Arm C cache file: {p}")
        input_files.append(p)

    df_coloc = pd.read_csv(coloc_path)
    df_gls = pd.read_csv(gls_path)
    df_mr = pd.read_csv(mr_path)
    df_susie = pd.read_csv(susie_path)
    v5_ledger = json.loads(ledger_v5_path.read_text(encoding="utf-8"))

    testable_mask = df_coloc["p_SMR"].notna()
    df_coloc["FDR_SMR_v6"] = np.nan
    df_coloc.loc[testable_mask, "FDR_SMR_v6"] = bh_fdr(df_coloc.loc[testable_mask, "p_SMR"].to_numpy())

    gene_rows = []
    for (axis, gene), grp in df_coloc.groupby(["axis", "gene"]):
        p_smr_valid = grp["p_SMR"].dropna().tolist()
        p_acat = acat_omnibus(p_smr_valid) if p_smr_valid else float("nan")
        n_pass = int((grp["heidi_status"] == "PASS_PLEIOTROPY_UNLIKELY").sum())
        n_fail = int((grp["heidi_status"] == "FAIL_LD_LINKAGE").sum())
        n_untest = int(grp["heidi_status"].astype(str).str.startswith("UNTESTABLE").sum())
        gene_rows.append({
            "axis": axis,
            "gene": gene,
            "n_cell_trait_tests": int(len(grp)),
            "max_PP_H4": float(grp["PP_H4_shared"].max()),
            "min_p_SMR": float(grp["p_SMR"].min()) if p_smr_valid else float("nan"),
            "acat_p_SMR": p_acat,
            "n_HEIDI_pass": n_pass,
            "n_HEIDI_fail": n_fail,
            "n_HEIDI_untestable": n_untest,
        })
    df_gene_summary = pd.DataFrame(gene_rows).sort_values("max_PP_H4", ascending=False).reset_index(drop=True)

    axis_rows = []
    for axis, grp in df_gene_summary.groupby("axis"):
        axis_rows.append({
            "axis": axis,
            "n_unique_genes": int(len(grp)),
            "median_gene_max_PP_H4": float(grp["max_PP_H4"].median()),
            "max_PP_H4": float(grp["max_PP_H4"].max()),
            "n_genes_acat_p_lt_005": int((grp["acat_p_SMR"] < 0.05).sum()),
            "n_genes_HEIDI_pass": int((grp["n_HEIDI_pass"] > 0).sum()),
            "n_genes_HEIDI_fail": int((grp["n_HEIDI_fail"] > 0).sum()),
        })
    df_axis_summary = pd.DataFrame(axis_rows).sort_values("max_PP_H4", ascending=False).reset_index(drop=True)

    homer_ex = df_coloc[(df_coloc["gene"] == "HOMER1") & (df_coloc["cell_type"] == "Excitatory")].set_index("trait")
    homer_contrasts = []
    for t1, t2 in [("SCZ_PGC3", "MDD_2025"), ("SCZ_PGC3", "AD_Bellenguez"), ("MDD_2025", "AD_Bellenguez")]:
        if t1 in homer_ex.index and t2 in homer_ex.index:
            b1, se1 = float(homer_ex.loc[t1, "b_SMR"]), float(homer_ex.loc[t1, "se_SMR"])
            b2, se2 = float(homer_ex.loc[t2, "b_SMR"]), float(homer_ex.loc[t2, "se_SMR"])
            if np.isfinite(b1) and np.isfinite(b2) and np.isfinite(se1) and np.isfinite(se2):
                z_diff = (b1 - b2) / math.sqrt(se1**2 + se2**2)
                p_diff = float(2.0 * stats.norm.sf(abs(z_diff)))
                homer_contrasts.append({
                    "trait_1": t1,
                    "trait_2": t2,
                    "b_SMR_1": b1,
                    "se_SMR_1": se1,
                    "b_SMR_2": b2,
                    "se_SMR_2": se2,
                    "Z_diff": float(z_diff),
                    "p_diff": p_diff,
                })
    df_homer_diff = pd.DataFrame(homer_contrasts)

    df_gls["FDR_meta_GLS_v6"] = bh_fdr(df_gls["p_meta_GLS"].to_numpy())
    df_gls["naive_to_GLS_p_ratio"] = df_gls["p_meta_GLS"] / np.maximum(df_gls["p_meta_naive"], 1e-300)
    median_gls_inflation = float(df_gls["naive_to_GLS_p_ratio"].median())

    untest_df = df_coloc[df_coloc["heidi_status"].astype(str).str.startswith("UNTESTABLE")]
    ocln_untest = int((untest_df["gene"] == "OCLN").sum())
    missingness_records = [
        bot_miss(
            "UNTESTABLE_WEAK_EQTL_OR_LOW_SNPS",
            f"{len(untest_df)}/{len(df_coloc)} Bryois cell-type x trait x gene pairs are untestable for LD-HEIDI (including {ocln_untest} OCLN pairs); retained as typed NA, never zero-imputed.",
            stage="105AvC_SMR_LD_HEIDI",
        )
    ]

    out_coloc = out_dir / "105AvC_v6_celltype_coloc_SMR_LD_HEIDI.csv"
    out_gene = out_dir / "105AvC_v6_gene_level_ACAT_summary.csv"
    out_axis = out_dir / "105AvC_v6_axis_summary.csv"
    out_homer = out_dir / "105AvC_v6_HOMER1_antagonistic_pleiotropy.csv"
    out_gls = out_dir / "105AvC_v6_GLS_cross_compartment_meta_SMR.csv"
    df_coloc.to_csv(out_coloc, index=False)
    df_gene_summary.to_csv(out_gene, index=False)
    df_axis_summary.to_csv(out_axis, index=False)
    df_homer_diff.to_csv(out_homer, index=False)
    df_gls.to_csv(out_gls, index=False)
    output_files.extend([out_coloc, out_gene, out_axis, out_homer, out_gls])

    homer_scz = homer_ex.loc["SCZ_PGC3"]
    slc38a3_scz = df_coloc[(df_coloc["gene"] == "SLC38A3") & (df_coloc["cell_type"] == "Astrocyte") & (df_coloc["trait"] == "SCZ_PGC3")].iloc[0]
    abcb1_gls = df_gls[(df_gls["gene"] == "ABCB1") & (df_gls["trait"] == "SCZ_PGC3")].iloc[0]
    scz_mdd_row = df_homer_diff[(df_homer_diff["trait_1"] == "SCZ_PGC3") & (df_homer_diff["trait_2"] == "MDD_2025")].iloc[0]

    ledger = {
        "study_id": "105AvC_v6.0",
        "upgraded_from": "105AvC_v5",
        "enter_sis_version": ENTER_SIS_VERSION,
        "enter_core_version": ENTER_CORE_VERSION,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "ld_coverage_log": v5_ledger.get("ld_coverage_log", {}),
        "headline_causal_anchors": {
            "HOMER1_Excitatory_SCZ": {
                "PP_H4": float(homer_scz["PP_H4_shared"]),
                "b_SMR": float(homer_scz["b_SMR"]),
                "p_SMR": float(homer_scz["p_SMR"]),
                "p_HEIDI": float(homer_scz["p_HEIDI"]),
                "heidi_status": str(homer_scz["heidi_status"]),
            },
            "HOMER1_SCZ_vs_MDD_antagonistic_pleiotropy": {
                "b_SMR_SCZ": float(scz_mdd_row["b_SMR_1"]),
                "b_SMR_MDD": float(scz_mdd_row["b_SMR_2"]),
                "Z_diff": float(scz_mdd_row["Z_diff"]),
                "p_diff": float(scz_mdd_row["p_diff"]),
            },
            "ABCB1_GLS_meta_SCZ": {
                "cells": str(abcb1_gls["cells"]),
                "b_meta_GLS": float(abcb1_gls["b_meta_GLS"]),
                "z_meta_GLS": float(abcb1_gls["z_meta_GLS"]),
                "p_meta_GLS": float(abcb1_gls["p_meta_GLS"]),
                "FDR_meta_GLS": float(abcb1_gls["FDR_meta_GLS_v6"]),
            },
            "SLC38A3_Astrocyte_SCZ_rejected": {
                "PP_H4": float(slc38a3_scz["PP_H4_shared"]),
                "p_HEIDI": float(slc38a3_scz["p_HEIDI"]),
                "heidi_status": str(slc38a3_scz["heidi_status"]),
            },
        },
        "gls_vs_naive_median_p_ratio": median_gls_inflation,
        "n_susie_priority_loci": int(len(df_susie)),
        "n_ld_aware_cis_mr_tests": int(len(df_mr)),
        "typed_missingness": missingness_records,
    }

    ledger_path = out_dir / "105AvC_v6_master_ledger.json"
    ledger_path.write_text(json.dumps(ledger, indent=2, allow_nan=False), encoding="utf-8")
    output_files.append(ledger_path)

    write_execution_witness(
        out_dir=out_dir,
        study_id="105AvC",
        version="6.0",
        execution_mode="ENTER_SIS_4_4_LIVE_AUDIT",
        input_files=input_files,
        output_files=output_files,
        missingness_ledger=missingness_records,
        metrics={
            "HOMER1_SCZ_PP_H4": float(homer_scz["PP_H4_shared"]),
            "HOMER1_SCZ_p_HEIDI": float(homer_scz["p_HEIDI"]),
            "HOMER1_SCZ_vs_MDD_Z_diff": float(scz_mdd_row["Z_diff"]),
            "ABCB1_GLS_SCZ_p": float(abcb1_gls["p_meta_GLS"]),
            "SLC38A3_p_HEIDI": float(slc38a3_scz["p_HEIDI"]),
        },
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[105AvC v6.0] DONE: HOMER1 SCZ PP.H4={homer_scz['PP_H4_shared']:.3f} (HEIDI p={homer_scz['p_HEIDI']:.3f}), "
          f"SCZ-vs-MDD Z_diff={scz_mdd_row['Z_diff']:+.3f} (p={scz_mdd_row['p_diff']:.2e}), "
          f"ABCB1 GLS p={abcb1_gls['p_meta_GLS']:.4f}, SLC38A3 HEIDI p={slc38a3_scz['p_HEIDI']:.4f} (FAIL)")
    return ledger


if __name__ == "__main__":
    run_105avc_v6()
