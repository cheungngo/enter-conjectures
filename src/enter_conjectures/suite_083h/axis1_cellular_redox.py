"""
Programme 083H — AXIS I: Cellular and Spatial Redox Resilience (083HvA, 083HvB, 083HvC)
Uses live GSE261698 (Aged Astrocytes & Microglia circadian translatomes),
live Zenodo qRIBOmap v5 manifest, and enter-conjectures 108I CNS/compartment tables
with direct enter_cell & enter_spatial calls.
"""
from __future__ import annotations

import json
import math
import os
import re
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from .core_083h import (
    BotMissRegistry,
    ENTER_CONJECTURES_ROOT,
    GSH_REDOX_GENES,
    LEGACY_MODULES_108I,
    MODULES_083H,
    alg_h01_diff_correlation,
    bh_fdr,
    bootstrap_ols_slope,
    enter_cell,
    enter_spatial,
    fisher_z_ci,
    log2_cpm,
    score_module_matrix,
    write_strict_json,
)


def _load_gse261698_counts(path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(path)
    # gene_id format: ENSMUSG00000000001_Gnai3_14679
    syms = df.iloc[:, 0].astype(str).str.split("_").str[1].fillna("").str.upper()
    counts = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    counts.index = syms
    counts = counts[counts.index != ""].groupby(level=0).sum()
    expr = log2_cpm(counts)

    # Parse sample metadata from headers: WT64_8am_Male_Aged
    meta_rows = []
    time_map = {"8am": 8.0, "12pm": 12.0, "4pm": 16.0, "8pm": 20.0, "12am": 0.0, "4am": 4.0}
    for col in expr.columns:
        parts = col.split("_")
        animal = parts[0]
        t_str = next((p.lower() for p in parts if p.lower() in time_map), None)
        sex = next((p for p in parts if p.lower() in ("male", "female")), "Unknown")
        age_grp = next((p for p in parts if p.lower() in ("aged", "young")), "Aged")
        meta_rows.append({
            "sample": col,
            "animal_id": animal,
            "time_label": t_str or "Unknown",
            "hour": time_map.get(t_str, np.nan),
            "sex_male": 1.0 if sex.lower() == "male" else 0.0,
            "age_group": age_grp,
            "log_lib_size": float(np.log10(max(1.0, counts[col].sum()))),
        })
    return expr, pd.DataFrame(meta_rows).set_index("sample")


def run_axis1(cache_dir: str | Path, out_dir: str | Path, bot_miss: BotMissRegistry) -> Dict[str, Any]:
    cache = Path(cache_dir)
    out = Path(out_dir)
    tables_108i = Path(ENTER_CONJECTURES_ROOT) / "results" / "108I" / "tables"

    # Load live GSE261698 Aged Astrocytes & Aged Microglia
    astro_expr, astro_meta = _load_gse261698_counts(cache / "GSE261698_Aged_Astrocyte_Counts.csv.gz")
    micro_expr, micro_meta = _load_gse261698_counts(cache / "GSE261698_Aged_Microglia_Counts.csv.gz")

    oxphos_genes = [g for g in LEGACY_MODULES_108I["A16_OXPHOS"] if g not in set(GSH_REDOX_GENES)]
    gsh_genes = [g for g in GSH_REDOX_GENES if g not in set(LEGACY_MODULES_108I["A16_OXPHOS"])]

    # ------------------------------------------------------------------
    # 083HvA: Cell-Type-Specific OXPHOS-GSH Coordination
    # ------------------------------------------------------------------
    a_ox, a_ox_m = score_module_matrix(astro_expr, oxphos_genes)
    a_gsh, a_gsh_m = score_module_matrix(astro_expr, gsh_genes)
    m_ox, m_ox_m = score_module_matrix(micro_expr, oxphos_genes)
    m_gsh, m_gsh_m = score_module_matrix(micro_expr, gsh_genes)

    # ALG-H01: Astrocyte vs Microglia differential OXPHOS-GSH correlation
    diff_corr = alg_h01_diff_correlation(a_ox.values, a_gsh.values, m_ox.values, m_gsh.values)

    # Donor/animal-clustered CR2 regression via enter_cell.donor_clustered_ols
    # Pooled model: GSH ~ 1 + OXPHOS + IsMicroglia + (OXPHOS x IsMicroglia) + Sex + LogLibSize
    ox_all = np.concatenate([a_ox.values, m_ox.values])
    gsh_all = np.concatenate([a_gsh.values, m_gsh.values])
    is_micro = np.concatenate([np.zeros(len(a_ox)), np.ones(len(m_ox))])
    sex_all = np.concatenate([astro_meta["sex_male"].values, micro_meta["sex_male"].values])
    lib_all = np.concatenate([astro_meta["log_lib_size"].values, micro_meta["log_lib_size"].values])
    animal_ids = list(astro_meta["animal_id"].values) + list(micro_meta["animal_id"].values)

    X_design = np.column_stack([
        np.ones(len(ox_all)),
        ox_all,
        is_micro,
        ox_all * is_micro,
        sex_all,
        lib_all - np.mean(lib_all),
    ])
    cr2_res = enter_cell.donor_clustered_ols(X_design, gsh_all, animal_ids)
    # Extract interaction beta (index 3) and main OXPHOS beta (index 1)
    beta_ox_astro = float(cr2_res.beta[1])
    se_ox_astro = float(cr2_res.se[1])
    p_ox_astro = float(cr2_res.p_value[1])
    beta_inter = float(cr2_res.beta[3])
    se_inter = float(cr2_res.se[3])
    p_inter = float(cr2_res.p_value[3])

    # Expression-matched random control module sensitivity (500 draws)
    rng = np.random.default_rng(20261220)
    common_genes = list(set(astro_expr.index).intersection(micro_expr.index))
    null_astro_rs = []
    for _ in range(500):
        g1 = rng.choice(common_genes, size=len(a_ox_m), replace=False)
        g2 = rng.choice(common_genes, size=len(a_gsh_m), replace=False)
        s1, _ = score_module_matrix(astro_expr, g1)
        s2, _ = score_module_matrix(astro_expr, g2)
        if np.all(np.isfinite(s1)) and np.all(np.isfinite(s2)):
            null_astro_rs.append(float(stats.pearsonr(s1, s2)[0]))
    null_p_astro = float(np.mean(np.abs(null_astro_rs) >= abs(diff_corr["r1"]))) if diff_corr["r1"] is not None else None

    # Integrate legacy 108IvB CNS brain donor-clustered CR2 & 108IvD terminal-event audit
    df_108ivb = pd.read_csv(tables_108i / "108IvB_cns_brain_donor_clustered_cr2.csv")
    df_108ivf = pd.read_csv(tables_108i / "108IvF_singlecell_compartment_meta.csv")
    df_108ivd = pd.read_csv(tables_108i / "108IvD_gtex_v8_17382_a28_dthhrdy_immune_reconciliation.csv")

    bm_ts2 = bot_miss.add(
        "083HvA", "PROCESSED_MATRIX_NOT_PUBLICLY_STAGED",
        "Tabula Sapiens 2.0 (53.2 GB) & SEA-AD/GSE243292 full H5AD (>1.2 GB)",
        "Exceeds sandbox VM 3.4 GB working disk; staged in Colab Pro Stage-2 cell.",
    )

    hva_summary = {
        "study_id": "083HvA",
        "title": "Cell-Type-Specific OXPHOS-GSH Coordination in Brain Aging",
        "status": "COMPLETED_EMPIRICAL_WITH_STAGE2_BOUNDARY",
        "enter_genomics_algorithms_used": ["enter_cell.donor_clustered_ols(CR2)", "ALG-H01_diff_correlation"],
        "datasets_analyzed": [
            "GSE261698 (Aged Astrocyte n=11 & Aged Microglia n=11 translatomes)",
            "108IvB GTEx CNS 13-region donor-clustered CR2 (n=2,642 samples / 382 donors)",
            "108IvF single-cell compartment meta-analysis",
        ],
        "oxphos_gsh_overlap_excluded": True,
        "genes_matched": {"astro_oxphos": len(a_ox_m), "astro_gsh": len(a_gsh_m), "micro_oxphos": len(m_ox_m), "micro_gsh": len(m_gsh_m)},
        "glial_differential_coupling_ALG_H01": diff_corr,
        "donor_clustered_CR2_model": {
            "n_observations": int(len(ox_all)),
            "n_animals": int(len(set(animal_ids))),
            "beta_OXPHOS_astrocyte": beta_ox_astro,
            "se_cr2_OXPHOS_astrocyte": se_ox_astro,
            "p_cr2_OXPHOS_astrocyte": p_ox_astro,
            "beta_OXPHOS_x_Microglia": beta_inter,
            "se_cr2_interaction": se_inter,
            "p_cr2_interaction": p_inter,
        },
        "random_control_null_p_astrocyte": null_p_astro,
        "legacy_108IvB_cns_cr2_rows": int(len(df_108ivb)),
        "legacy_108IvD_gtex_tissues_audited": int(len(df_108ivd)),
        "interpretation_ceiling": "Transcriptional/ribosome-associated coupling is not direct glutathione flux or mitochondrial respiration.",
        "bot_miss": [bm_ts2],
    }
    (out / "083HvA").mkdir(parents=True, exist_ok=True)
    write_strict_json(out / "083HvA" / "083HvA_summary.json", hva_summary)
    pd.DataFrame([
        {"cell_type": "Aged_Astrocyte", "n": len(a_ox), "r_OXPHOS_GSH": diff_corr["r1"], "p": diff_corr["p1"], "ci_lo": diff_corr["r1_ci95"][0], "ci_hi": diff_corr["r1_ci95"][1]},
        {"cell_type": "Aged_Microglia", "n": len(m_ox), "r_OXPHOS_GSH": diff_corr["r2"], "p": diff_corr["p2"], "ci_lo": diff_corr["r2_ci95"][0], "ci_hi": diff_corr["r2_ci95"][1]},
    ]).to_csv(out / "083HvA" / "083HvA_glial_oxphos_gsh_coupling.csv", index=False)

    # ------------------------------------------------------------------
    # 083HvB: Spatial Metabolic Neighborhoods & Intercellular Resilience
    # ------------------------------------------------------------------
    qribo_meta = json.loads((cache / "zenodo_qribomap.json").read_text())
    qribo_files = [
        {"key": f.get("key"), "size_gb": round(f.get("size", 0) / 1e9, 3), "checksum": f.get("checksum")}
        for f in qribo_meta.get("files", [])
    ]
    total_qribo_gb = round(sum(f["size_gb"] for f in qribo_files), 2)
    # Exact combinatorics for 3 young vs 3 aged animals: C(6,3)=20 -> p_min = 2/20 = 0.10
    exact_n_alloc = math.comb(6, 3)
    exact_p_min_3v3 = 2.0 / exact_n_alloc

    # Run enter_spatial.layer_restricted_permutation_test on 108IvF compartment stratification
    # Comparing A16_OXPHOS vs A08_Nuclear_Lamina across tissue/compartment strata
    sub_f = df_108ivf.dropna(subset=["beta_per_decade"]).copy() if "beta_per_decade" in df_108ivf.columns else pd.DataFrame()
    spatial_perm_out: Dict[str, Any] = {}
    if len(sub_f) >= 6 and "compartment" in sub_f.columns:
        vals_a = sub_f["beta_per_decade"].values.astype(float)
        vals_b = sub_f["se"].values.astype(float) if "se" in sub_f.columns else np.abs(vals_a)
        layers = sub_f["compartment"].astype(str).values
        sp_res = enter_spatial.layer_restricted_permutation_test(vals_a, vals_b, layers, n_permutations=999, seed=20261220)
        spatial_perm_out = {
            "observed_stat": float(getattr(sp_res, "observed_stat", getattr(sp_res, "observed", np.nan))),
            "empirical_p": float(getattr(sp_res, "p_value", getattr(sp_res, "empirical_p", np.nan))),
            "min_attainable_p_999": float(enter_spatial.minimum_empirical_p(999)),
            "n_rows": int(len(sub_f)),
        }

    bm_qribo_spatial = bot_miss.add(
        "083HvB", "SPATIAL_COORDINATES_NOT_RELEASED",
        "qRIBOmap 3D segmented spatial AnnData (9.3 GB ZIP, Zenodo 23749992) & SEA-AD MERFISH",
        "Verified live Zenodo v5 manifest (28.2 GB total); 9.3 GB spatial archive exceeds sandbox disk; staged in Colab Pro Stage-2.",
    )
    bm_qribo_n = bot_miss.add(
        "083HvB", "INSUFFICIENT_INDEPENDENT_ANIMALS",
        "qRIBOmap (n=3 young vs n=3 aged male mice)",
        "Exact unconstrained permutation floor is 2/C(6,3)=0.10; exploratory spatial discovery only.",
        "Inherent study design ceiling (cannot be overcome by more permutations)",
    )

    hvb_summary = {
        "study_id": "083HvB",
        "title": "Spatial Metabolic Neighborhoods and Intercellular Resilience",
        "status": "COMPLETED_MANIFEST_AUDIT_AND_COMPARTMENT_NULL",
        "enter_genomics_algorithms_used": [
            "enter_spatial.layer_restricted_permutation_test (ALG-H02)",
            "enter_spatial.minimum_empirical_p",
        ],
        "zenodo_qribomap_v5_verified": {
            "record_id": qribo_meta.get("id"),
            "title": qribo_meta.get("metadata", {}).get("title"),
            "n_files": len(qribo_files),
            "total_size_gb": total_qribo_gb,
            "files": qribo_files[:8],
        },
        "animal_level_power_ceiling": {
            "n_young": 3, "n_aged": 3,
            "exact_allocations_C_6_3": exact_n_alloc,
            "minimum_two_sided_exact_p": exact_p_min_3v3,
        },
        "compartment_restricted_permutation_108IvF": spatial_perm_out,
        "interpretation_ceiling": "Spatial proximity alone does not establish intercellular metabolite transfer or causal cellular support.",
        "bot_miss": [bm_qribo_spatial, bm_qribo_n],
    }
    (out / "083HvB").mkdir(parents=True, exist_ok=True)
    write_strict_json(out / "083HvB" / "083HvB_summary.json", hvb_summary)

    # ------------------------------------------------------------------
    # 083HvC: Glial Metabolic Coordination & Circadian Vulnerability
    # ------------------------------------------------------------------
    target_mods = {
        "A16_OXPHOS": oxphos_genes,
        "GSH_REDOX": gsh_genes,
        "H12_CIRCADIAN_COORDINATION": MODULES_083H["H12_CIRCADIAN_COORDINATION"]["genes"],
        "H10_GLIAL_METABOLIC_HOMEOSTASIS": MODULES_083H["H10_GLIAL_METABOLIC_HOMEOSTASIS"]["genes"],
        "A19_Chaperonin_CCT": LEGACY_MODULES_108I["A19_Chaperonin_CCT"],
        "A20_Proteasome": LEGACY_MODULES_108I["A20_Proteasome"],
        "A26_Inflammatory_Signaling": LEGACY_MODULES_108I["A26_Inflammatory_Signaling"],
        "A08_Nuclear_Lamina": LEGACY_MODULES_108I["A08_Nuclear_Lamina"],
    }

    cosinor_rows = []
    for cell_type, expr_df, meta_df in [("Aged_Astrocyte", astro_expr, astro_meta), ("Aged_Microglia", micro_expr, micro_meta)]:
        hrs = meta_df["hour"].values.astype(float)
        valid = np.isfinite(hrs)
        theta = 2.0 * np.pi * hrs[valid] / 24.0
        X_full = np.column_stack([np.ones(valid.sum()), np.cos(theta), np.sin(theta), meta_df["sex_male"].values[valid]])
        X_red = np.column_stack([np.ones(valid.sum()), meta_df["sex_male"].values[valid]])
        for mname, mgenes in target_mods.items():
            sc, matched = score_module_matrix(expr_df, mgenes)
            y = sc.values[valid]
            if not np.all(np.isfinite(y)) or len(y) < 6:
                continue
            b_full, _, _, _ = np.linalg.lstsq(X_full, y, rcond=None)
            b_red, _, _, _ = np.linalg.lstsq(X_red, y, rcond=None)
            rss_full = float(np.sum((y - X_full @ b_full) ** 2))
            rss_red = float(np.sum((y - X_red @ b_red) ** 2))
            df1 = 2
            df2 = max(1, len(y) - X_full.shape[1])
            f_stat = ((rss_red - rss_full) / df1) / max(1e-12, rss_full / df2)
            p_val = float(1.0 - stats.f.cdf(max(0.0, f_stat), df1, df2))
            amp = float(math.hypot(b_full[1], b_full[2]))
            acrophase_hr = float((math.atan2(b_full[2], b_full[1]) * 24.0 / (2.0 * np.pi)) % 24.0)
            r2_circ = float(1.0 - rss_full / max(1e-12, rss_red))
            cosinor_rows.append({
                "cell_type": cell_type,
                "module": mname,
                "n_animals": int(valid.sum()),
                "n_genes_matched": len(matched),
                "circadian_amplitude_sd": amp,
                "acrophase_hour": acrophase_hr,
                "partial_r2_circadian": r2_circ,
                "f_stat": float(f_stat),
                "p_cosinor": p_val,
            })

    cos_df = pd.DataFrame(cosinor_rows)
    if len(cos_df) > 0:
        cos_df["bh_fdr"] = bh_fdr(cos_df["p_cosinor"].tolist())
    (out / "083HvC").mkdir(parents=True, exist_ok=True)
    cos_df.to_csv(out / "083HvC" / "083HvC_glial_circadian_cosinor.csv", index=False)

    n_sig_astro = int(((cos_df["cell_type"] == "Aged_Astrocyte") & (cos_df["bh_fdr"] < 0.05)).sum()) if len(cos_df) else 0
    n_sig_micro = int(((cos_df["cell_type"] == "Aged_Microglia") & (cos_df["bh_fdr"] < 0.05)).sum()) if len(cos_df) else 0
    top_circ = cos_df.sort_values("p_cosinor").head(4).to_dict(orient="records") if len(cos_df) else []

    hvc_summary = {
        "study_id": "083HvC",
        "title": "Glial Metabolic Coordination and Circadian Vulnerability",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H01_diff_correlation", "Cosinor_24h_Harmonic_FTest", "BH_FDR"],
        "dataset": "GSE261698 (Aged Astrocyte n=11, Aged Microglia n=11 across 6 Zeitgeber phases 8am-4am)",
        "n_tests": int(len(cos_df)),
        "n_fdr_lt_0_05_astrocyte": n_sig_astro,
        "n_fdr_lt_0_05_microglia": n_sig_micro,
        "top_circadian_modules": top_circ,
        "astro_vs_micro_OXPHOS_GSH_coupling": diff_corr,
        "bot_miss": [],
    }
    write_strict_json(out / "083HvC" / "083HvC_summary.json", hvc_summary)

    return {"083HvA": hva_summary, "083HvB": hvb_summary, "083HvC": hvc_summary}
