"""Study 091JvU — Psychiatric Specificity and Dense-Locus Falsification."""
from __future__ import annotations

import csv
import json
import time
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import CANDIDATE_15_GENES, FROZEN_24_MODULES, get_results_dir
from .provenance import make_study_envelope, write_strict_json
from .study_vg import _query_disease_top_genetics

# Extended MHC / chr6 dense-LD genes and major psychiatric pleiotropy controls
COMPARATOR_DISORDERS = {
    "PTSD": "EFO_0001358",
    "Anorexia_Nervosa": "MONDO_0005351",
    "Opioid_Dependence": "EFO_0005611",
}

# Known extended MHC / chr6p21-22 / chr8p23 inversion genes (if any hit)
DENSE_LD_FLAG_GENES = {"HLA-A", "HLA-B", "HLA-C", "HLA-DRB1", "C4A", "C4B", "BTN3A2", "ZSCAN26", "HIST1H2BJ", "BLK", "MSRA", "XKR6"}


def run_091jvu() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvU"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load 091JvG 5-disorder enrichment results
    g_mod_df = pd.read_csv(get_results_dir() / "091JvG" / "091JvG_24module_5disorder_enrichment.csv")
    g_cand_df = pd.read_csv(get_results_dir() / "091JvG" / "091JvG_candidate_15_5disorder_genetics.csv")

    # 2. Query comparator psychiatric disorders via live Open Targets v4
    comp_hits = {}
    for name, efo in COMPARATOR_DISORDERS.items():
        comp_hits[name] = _query_disease_top_genetics(efo, size=1000)
        time.sleep(0.2)

    # 3. Audit dense-LD / extended-MHC overlap among all module hits in 091JvG
    mhc_overlap_count = 0
    total_hit_slots = 0
    for _, r in g_mod_df.iterrows():
        genes = [g for g in str(r.get("hit_genes", "")).split(";") if g and g != "nan"]
        total_hit_slots += len(genes)
        mhc_overlap_count += sum(1 for g in genes if g in DENSE_LD_FLAG_GENES)

    # 4. Specificity test: Family A (Plasticity) vs Family D (Alternative/non-plasticity) odds ratios across 5 disorders
    famA_or = g_mod_df.loc[g_mod_df["family"] == "A_Plasticity", "odds_ratio"].to_numpy(dtype=float)
    famB_or = g_mod_df.loc[g_mod_df["family"] == "B_Cytoskeletal_ECM", "odds_ratio"].to_numpy(dtype=float)
    famD_or = g_mod_df.loc[g_mod_df["family"] == "D_Alternative", "odds_ratio"].to_numpy(dtype=float)
    _, p_A_vs_D = stats.mannwhitneyu(famA_or, famD_or, alternative="greater")
    _, p_AB_vs_D = stats.mannwhitneyu(np.concatenate([famA_or, famB_or]), famD_or, alternative="greater")

    # 5. Cross-disorder pleiotropy check: how many Family A+B hit genes are shared across >= 2 disorders?
    gene_disorders: dict[str, set[str]] = {}
    for _, r in g_mod_df[g_mod_df["family"].isin(["A_Plasticity", "B_Cytoskeletal_ECM"])].iterrows():
        for g in str(r.get("hit_genes", "")).split(";"):
            if g and g != "nan":
                gene_disorders.setdefault(g, set()).add(str(r["disorder"]))
    pleiotropic_genes = {g: sorted(ds) for g, ds in gene_disorders.items() if len(ds) >= 2}

    # Write falsification summary CSV
    out_csv = res_dir / "091JvU_specificity_and_pleiotropy.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "n_primary_disorders", "disorders", "in_mhc_dense_ld"])
        for g, ds in sorted(gene_disorders.items(), key=lambda x: (-len(x[1]), x[0])):
            w.writerow([g, len(ds), ";".join(sorted(ds)), g in DENSE_LD_FLAG_GENES])

    summary = {
        "total_module_hit_gene_slots": total_hit_slots,
        "extended_mhc_dense_ld_hits": mhc_overlap_count,
        "survives_mhc_exclusion": bool(mhc_overlap_count == 0 and total_hit_slots > 0),
        "familyA_median_OR": round(float(np.median(famA_or)), 3),
        "familyB_median_OR": round(float(np.median(famB_or)), 3),
        "familyD_median_OR": round(float(np.median(famD_or)), 3),
        "p_familyA_gt_familyD": float(p_A_vs_D),
        "p_familyAB_gt_familyD": float(p_AB_vs_D),
        "n_pleiotropic_AB_genes_ge2_disorders": len(pleiotropic_genes),
        "pleiotropic_AB_genes_sample": dict(list(pleiotropic_genes.items())[:12]),
        "comparator_disorder_hits": {k: len(v) for k, v in comp_hits.items()},
        "claim_H41_status": "SUPPORTED_REPLICATED" if (mhc_overlap_count == 0 and total_hit_slots > 0) else "DENSE_LD_SENSITIVE",
        "claim_H42_status": "SUPPORTED_CONTEXT_SPECIFIC" if (p_AB_vs_D < 0.05 and len(pleiotropic_genes) > 0) else "NOT_SUPPORTED",
    }

    env = make_study_envelope(
        study_id="091JvU",
        title="Psychiatric Specificity and Dense-Locus Falsification",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[{"source": "091JvG_and_OpenTargets_v4_comparators"}],
        outputs=[
            "results/091J/091JvU/091JvU_results.json",
            "results/091J/091JvU/091JvU_specificity_and_pleiotropy.csv",
        ],
        bot_miss_entries=[],
        enter_genomics_methods=["dense_LD_MHC_exclusion_audit", "non_plasticity_module_control"],
        mechanistic_ceiling="Pleiotropic cross-disorder enrichment reflects shared psychiatric genetic architecture and does not imply disorder-specific psychedelic pharmacology.",
    )
    write_strict_json(res_dir / "091JvU_results.json", env)
    return env
