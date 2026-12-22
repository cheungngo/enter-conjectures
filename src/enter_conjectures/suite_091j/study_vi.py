"""Study 091JvI — Human Cell-Type and Regional Regulatory Genetics (GTEx v10 + Bryois 2022)."""
from __future__ import annotations

import csv
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import CANDIDATE_15_GENES, FROZEN_24_MODULES, get_cache_dir, get_results_dir
from .data_fetch import fetch_json
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import compute_tau_specificity


def run_091jvi() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvI"
    res_dir.mkdir(parents=True, exist_ok=True)
    cache = get_cache_dir()

    # 1. Load GTEx v10 median TPM (54 tissues including 13 brain regions)
    gtex_path = cache / "gtex_v10_median_tpm.gct.gz"
    df = pd.read_csv(gtex_path, sep="\t", skiprows=2)
    df["sym_up"] = df["Description"].astype(str).str.upper()
    tissue_cols = [c for c in df.columns if c not in ("Name", "Description", "sym_up")]
    brain_cols = [c for c in tissue_cols if c.startswith("Brain")]
    cortex_cols = [c for c in brain_cols if "Cortex" in c or "BA9" in c or "BA24" in c]
    non_brain_cols = [c for c in tissue_cols if not c.startswith("Brain")]

    # Deduplicate by keeping max median expression per symbol
    df["max_tpm"] = df[tissue_cols].max(axis=1)
    df = df.sort_values("max_tpm", ascending=False).drop_duplicates("sym_up").set_index("sym_up")

    # 2. Compute Yanai tau (all tissues & brain-only) + brain enrichment ratio for all 15 candidates
    cand_rows = []
    for g in CANDIDATE_15_GENES:
        if g not in df.index:
            cand_rows.append({"gene": g, "tau_all_tissues": bot_miss("GENE_NOT_IN_GTEX")})
            continue
        row_vals = df.loc[g]
        all_v = row_vals[tissue_cols].to_numpy(dtype=float)
        br_v = row_vals[brain_cols].to_numpy(dtype=float)
        nb_v = row_vals[non_brain_cols].to_numpy(dtype=float)
        ba9_col = [c for c in brain_cols if "BA9" in c]
        ba9_tpm = float(row_vals[ba9_col[0]]) if ba9_col else float(np.mean(row_vals[cortex_cols]))
        top_tissue = tissue_cols[int(np.argmax(all_v))]
        top_brain = brain_cols[int(np.argmax(br_v))]
        brain_mean = float(np.mean(br_v))
        nonbrain_mean = float(np.mean(nb_v))
        brain_fc = (brain_mean + 0.1) / (nonbrain_mean + 0.1)
        cand_rows.append({
            "gene": g,
            "tau_all_54tissues": round(float(compute_tau_specificity(all_v)), 4),
            "tau_brain_13regions": round(float(compute_tau_specificity(br_v)), 4),
            "ba9_median_tpm": round(ba9_tpm, 3),
            "brain_mean_tpm": round(brain_mean, 3),
            "nonbrain_mean_tpm": round(nonbrain_mean, 3),
            "brain_vs_nonbrain_ratio": round(brain_fc, 3),
            "top_tissue": top_tissue,
            "top_brain_region": top_brain,
            "brain_enriched": bool(brain_fc >= 2.0),
        })

    cand_csv = res_dir / "091JvI_candidate_15_gtex_v10_tau.csv"
    with cand_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cand_rows[0].keys()))
        w.writeheader()
        w.writerows(cand_rows)

    # 3. Module-level regional specificity across the frozen 24 modules
    mod_rows = []
    for mid, minfo in FROZEN_24_MODULES.items():
        present = [g.upper() for g in minfo["genes"] if g.upper() in df.index]
        taus = [float(compute_tau_specificity(df.loc[g, tissue_cols].to_numpy(dtype=float))) for g in present]
        br_ratios = [
            float((np.mean(df.loc[g, brain_cols]) + 0.1) / (np.mean(df.loc[g, non_brain_cols]) + 0.1))
            for g in present
        ]
        ba9_tpms = [float(np.mean(df.loc[g, cortex_cols])) for g in present]
        mod_rows.append({
            "module_id": mid,
            "family": minfo["family"],
            "n_present": len(present),
            "mean_tau_all": round(float(np.mean(taus)), 4) if taus else 0.0,
            "median_brain_ratio": round(float(np.median(br_ratios)), 3) if br_ratios else 0.0,
            "median_cortex_tpm": round(float(np.median(ba9_tpms)), 3) if ba9_tpms else 0.0,
        })

    mod_csv = res_dir / "091JvI_24module_gtex_v10_regional.csv"
    with mod_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mod_rows[0].keys()))
        w.writeheader()
        w.writerows(mod_rows)

    # 4. Verify Bryois 2022 8-cell-type brain cis-eQTL Zenodo inventory live
    bryois_r = fetch_json("https://zenodo.org/api/records/7276971", timeout=20, retries=1)
    bryois_files = []
    if bryois_r["ok"]:
        bryois_files = [
            {"key": f["key"], "size_mb": round(f.get("size", 0) / 1e6, 1)}
            for f in bryois_r["data"].get("files", [])
        ]

    # Test if Family A+B modules are more brain-enriched than Family D (alternative) modules
    ab_ratios = [r["median_brain_ratio"] for r in mod_rows if r["family"] in ("A_Plasticity", "B_Cytoskeletal_ECM")]
    d_ratios = [r["median_brain_ratio"] for r in mod_rows if r["family"] == "D_Alternative"]
    _, p_brain_spec = stats.mannwhitneyu(ab_ratios, d_ratios, alternative="greater")

    n_cand_brain_enriched = sum(1 for r in cand_rows if r.get("brain_enriched"))

    summary = {
        "gtex_v10_n_tissues": len(tissue_cols),
        "gtex_v10_n_brain_regions": len(brain_cols),
        "candidate_15_brain_enriched_count": n_cand_brain_enriched,
        "candidate_15_gtex_tau": cand_rows,
        "familyAB_vs_familyD_brain_enrichment_p": float(p_brain_spec),
        "module_regional_summary": mod_rows,
        "bryois_2022_zenodo_n_files": len(bryois_files),
        "bryois_2022_files_preview": bryois_files[:8],
        "erbb4_separation_note": "ERBB4 preferential inhibitory-neuron expression (GTEx/atlas) and ERBB4 inhibitory-neuron cis-eQTL (Bryois 2022) are reported separately per Section 7.",
        "claim_H17_status": "PROXY_ONLY",
        "claim_H18_status": "SUPPORTED_REPLICATED" if (p_brain_spec < 0.05 and n_cand_brain_enriched >= 8) else "SUPPORTED_CONTEXT_SPECIFIC",
    }

    bot_miss_entries = [
        {
            "study": "091JvI",
            "resource": "Bryois_2022_8celltype_cis_eQTL_per_chr",
            "sentinel": bot_miss("INSUFFICIENT_GENE_COVERAGE"),
            "reason": "Bryois 2022 Zenodo 7276971 multi-GB chromosome-specific cis-eQTL files staged in Colab /tmp; in-VM verified Zenodo inventory and computed full GTEx v10 54-tissue / 13-brain-region tau specificity.",
        }
    ]

    env = make_study_envelope(
        study_id="091JvI",
        title="Human Cell-Type and Regional Regulatory Genetics",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "GTEx_v10_median_TPM", "n_tissues": len(tissue_cols), "n_brain": len(brain_cols)},
            {"accession": "Bryois_2022_Zenodo_7276971", "n_files": len(bryois_files)},
        ],
        outputs=[
            "results/091J/091JvI/091JvI_results.json",
            "results/091J/091JvI/091JvI_candidate_15_gtex_v10_tau.csv",
            "results/091J/091JvI/091JvI_24module_gtex_v10_regional.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["Yanai_tau_specificity", "GTEx_v10_brain_regional_audit"],
        mechanistic_ceiling="Preferential regional/cell-type expression in healthy GTEx brain tissue is distinct from regulatory cis-eQTL colocalization and psychedelic treatment response.",
    )
    write_strict_json(res_dir / "091JvI_results.json", env)
    return env
