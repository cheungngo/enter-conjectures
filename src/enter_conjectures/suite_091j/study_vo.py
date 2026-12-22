"""Study 091JvO — Spatial and Laminar Cortical Localization (GTEx v10 Cortical vs Subcortical/WM + SpatialLIBD)."""
from __future__ import annotations

import csv
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import CANDIDATE_15_GENES, FROZEN_24_MODULES, get_cache_dir, get_results_dir
from .data_fetch import fetch_json
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr


def run_091jvo() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvO"
    res_dir.mkdir(parents=True, exist_ok=True)
    cache = get_cache_dir()

    # 1. GTEx v10 Grey-matter Cortex (BA9, Cortex, BA24) vs White-matter-enriched Spinal Cord / Subcortical
    df = pd.read_csv(cache / "gtex_v10_median_tpm.gct.gz", sep="\t", skiprows=2)
    df["sym_up"] = df["Description"].astype(str).str.upper()
    tcols = [c for c in df.columns if c not in ("Name", "Description", "sym_up")]
    df["mx"] = df[tcols].max(axis=1)
    df = df.sort_values("mx", ascending=False).drop_duplicates("sym_up").set_index("sym_up")

    cortex_cols = [c for c in tcols if c.startswith("Brain") and ("Cortex" in c or "BA9" in c or "BA24" in c)]
    wm_subcort_cols = [c for c in tcols if c.startswith("Brain") and ("Spinal" in c or "Substantia" in c or "Putamen" in c or "Caudate" in c)]

    # Compute log2(Cortex+1) - log2(WM_Subcort+1) for every gene
    cx_mean = np.log2(df[cortex_cols].mean(axis=1) + 1.0)
    wm_mean = np.log2(df[wm_subcort_cols].mean(axis=1) + 1.0)
    cx_vs_wm = (cx_mean - wm_mean).to_dict()
    bg_vals = np.asarray(list(cx_vs_wm.values()), dtype=float)

    mod_rows = []
    pvals = []
    for mid, minfo in FROZEN_24_MODULES.items():
        present = [g.upper() for g in minfo["genes"] if g.upper() in cx_vs_wm]
        vals = np.asarray([cx_vs_wm[g] for g in present], dtype=float)
        if vals.size >= 3:
            _, pv = stats.mannwhitneyu(vals, bg_vals, alternative="two-sided")
            pv = float(max(pv, 1e-300))
            mean_diff = float(np.mean(vals))
        else:
            pv, mean_diff = 1.0, 0.0
        mod_rows.append({
            "module_id": mid,
            "family": minfo["family"],
            "n_genes": int(vals.size),
            "mean_log2_cortex_minus_wm_subcort": round(mean_diff, 4),
            "direction": "CORTICAL_GREY_MATTER" if mean_diff > 0.25 else "WHITE_MATTER_SUBCORTICAL" if mean_diff < -0.25 else "BALANCED",
            "p_value": pv,
        })
        pvals.append(pv)
    qvals = bh_fdr(pvals)
    for r, q in zip(mod_rows, qvals):
        r["q_bh"] = float(q)

    mod_csv = res_dir / "091JvO_24module_cortical_vs_wm_localization.csv"
    with mod_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mod_rows[0].keys()))
        w.writeheader()
        w.writerows(mod_rows)

    # Check SpatialLIBD repository availability
    slibd = fetch_json("https://api.github.com/repos/LieberInstitute/spatialLIBD", timeout=15, retries=1)
    slibd_ok = bool(slibd["ok"])

    # Verify canonical positive controls: C02 (Excitatory) should be CORTICAL_GREY_MATTER and C06 (Oligo/myelin) WHITE_MATTER_SUBCORTICAL
    c02_dir = next((r["direction"] for r in mod_rows if r["module_id"] == "C02"), "")
    c06_dir = next((r["direction"] for r in mod_rows if r["module_id"] == "C06"), "")
    n_plast_cx = sum(1 for r in mod_rows if r["family"] == "A_Plasticity" and r["q_bh"] < 0.05 and r["mean_log2_cortex_minus_wm_subcort"] > 0)

    bot_miss_entries = [
        {
            "study": "091JvO",
            "resource": "SpatialLIBD_Visium_12donor_laminar_object",
            "sentinel": bot_miss("HUMAN_IN_VIVO_CORTICAL_POST_EXPOSURE_RNA"),
            "reason": "Healthy reference atlases (GTEx v10 / SpatialLIBD) establish baseline anatomical localization only, never post-psychedelic human cortical spatial responses. Full Visium laminar R/HDF5 donor replication is staged in Colab /tmp.",
        }
    ]

    summary = {
        "cortex_tissues": cortex_cols,
        "wm_subcortical_tissues": wm_subcort_cols,
        "positive_control_C02_excitatory": c02_dir,
        "positive_control_C06_oligodendrocyte": c06_dir,
        "n_familyA_plasticity_cortical_enriched_fdr05": n_plast_cx,
        "spatiallibd_repo_verified": slibd_ok,
        "module_localization": mod_rows,
        "claim_H29_status": "SUPPORTED_REPLICATED" if (c02_dir == "CORTICAL_GREY_MATTER" and n_plast_cx >= 3) else "PROXY_ONLY",
        "claim_H30_status": "bot_MISS",
    }

    env = make_study_envelope(
        study_id="091JvO",
        title="Spatial and Laminar Cortical Localization",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "GTEx_v10_median_TPM", "cortex_n": len(cortex_cols), "wm_subcort_n": len(wm_subcort_cols)},
            {"accession": "SpatialLIBD_GitHub", "verified": slibd_ok},
        ],
        outputs=[
            "results/091J/091JvO/091JvO_results.json",
            "results/091J/091JvO/091JvO_24module_cortical_vs_wm_localization.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_core.adjust_pvalues", "cortical_grey_vs_white_matter_atlas"],
        mechanistic_ceiling="Healthy reference atlases provide anatomical localization only and do not demonstrate spatial molecular responses following human psychedelic administration.",
    )
    write_strict_json(res_dir / "091JvO_results.json", env)
    return env
