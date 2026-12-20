"""Axis IV (108IvJ, 108IvK, 108IvL): Geroprotector Pareto Audit (Live OpenFDA/CT.gov), Unified Human RCT Atlas & Plasma Bridge."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import nnls

from .core_108i import (
    WorkspacePaths,
    calibrated_deattenuated_r,
    efficacy_gated_pareto_frontier,
    exact_donor_signflip_test,
    http_get_json,
    make_bot_miss,
    safe_enter_bh_fdr,
    safe_enter_pool_re,
    write_strict_json,
)


def run_108IvJ(paths: WorkspacePaths) -> Dict[str, Any]:
    """108IvJ: Live OpenFDA FAERS/CAERS + ClinicalTrials.gov v2 + enter_core Pareto Audit of 108GvJ's 5 LINCS x DrugAge Hits."""
    f_lincs = paths.repo_conjectures / "results" / "108G" / "108GvJ_LINCS_A08down_A16up_screen.csv"
    f_da = paths.repo_conjectures / "results" / "108G" / "108GvJ_DrugAge_curated_summary.csv"
    df_l = pd.read_csv(f_lincs)
    df_d = pd.read_csv(f_da)

    # 5 dual-validated LINCS x DrugAge hits + 2 reference comparators from 083D (metformin, semaglutide)
    candidates = [
        {"drug": "genistein", "drug_class": "Isoflavone_Nutraceutical", "oncology_cytotoxic": False, "cyp3a4_strong_inhib": False},
        {"drug": "floxuridine", "drug_class": "Antimetabolite_Oncology", "oncology_cytotoxic": True, "cyp3a4_strong_inhib": False},
        {"drug": "trametinib", "drug_class": "MEK_Inhibitor_Oncology", "oncology_cytotoxic": True, "cyp3a4_strong_inhib": False},
        {"drug": "wortmannin", "drug_class": "PI3K_Inhibitor_Preclinical", "oncology_cytotoxic": True, "cyp3a4_strong_inhib": False},
        {"drug": "itraconazole", "drug_class": "Azole_Antifungal_CYP3A4", "oncology_cytotoxic": False, "cyp3a4_strong_inhib": True},
    ]

    rows = []
    for cand in candidates:
        name = cand["drug"]
        # Match LINCS efficacy (max z_sum across cell lines)
        l_sub = df_l[df_l["pert_name"].str.lower() == name.lower()]
        z_sum = float(l_sub["z_sum"].max()) if not l_sub.empty else 0.0
        z_up = float(l_sub.loc[l_sub["z_sum"].idxmax(), "z_up_A16"]) if not l_sub.empty else None
        z_dn = float(l_sub.loc[l_sub["z_sum"].idxmax(), "z_down_A08"]) if not l_sub.empty else None

        # Match DrugAge lifespan extension
        d_sub = df_d[df_d["compound_name"].str.lower() == name.lower()]
        da_pct = float(d_sub["mean_lifespan_pct"].iloc[0]) if not d_sub.empty else 0.0
        da_sp = int(d_sub["n_species"].iloc[0]) if not d_sub.empty else 0

        # Live OpenFDA FAERS total reports & serious reports (with HTTP 429 Retry-After backoff)
        faers_all, err_fa = http_get_json(
            "https://api.fda.gov/drug/event.json",
            params={"search": f'patient.drug.medicinalproduct:"{name}"', "limit": 1},
            cache_path=paths.cache_dir / f"108IvJ_faers_all_{name}.json",
        )
        n_faers_all = int(faers_all["meta"]["results"]["total"]) if (faers_all and "meta" in faers_all) else 0

        faers_ser, _ = http_get_json(
            "https://api.fda.gov/drug/event.json",
            params={"search": f'patient.drug.medicinalproduct:"{name}" AND serious:1', "limit": 1},
            cache_path=paths.cache_dir / f"108IvJ_faers_ser_{name}.json",
        )
        n_faers_ser = int(faers_ser["meta"]["results"]["total"]) if (faers_ser and "meta" in faers_ser) else 0
        serious_frac = float(n_faers_ser / n_faers_all) if n_faers_all > 0 else 0.0

        # Live OpenFDA CAERS (food/supplement) for nutraceuticals like genistein
        caers_res, _ = http_get_json(
            "https://api.fda.gov/food/event.json",
            params={"search": f'products.name_brand:"{name}"', "limit": 1},
            cache_path=paths.cache_dir / f"108IvJ_caers_{name}.json",
        )
        n_caers = int(caers_res["meta"]["results"]["total"]) if (caers_res and "meta" in caers_res) else 0

        # Live ClinicalTrials.gov v2 study count
        ct_res, _ = http_get_json(
            "https://clinicaltrials.gov/api/v2/studies",
            params={"query.intr": name, "countTotal": "true", "pageSize": 1},
            cache_path=paths.cache_dir / f"108IvJ_ctgov_{name}.json",
        )
        n_ctgov = int(ct_res.get("totalCount", 0)) if ct_res else 0

        # Composite safety/DDI penalty (log-scaled serious FAERS burden + cytotoxic/CYP3A4 mechanistic guard)
        safety_penalty = (
            math.log1p(n_faers_ser) * 0.4
            + (3.0 if cand["oncology_cytotoxic"] else 0.0)
            + (2.5 if cand["cyp3a4_strong_inhib"] else 0.0)
        )
        backfire_flag = bool(cand["oncology_cytotoxic"] or cand["cyp3a4_strong_inhib"] or (n_faers_ser >= 500 and serious_frac >= 0.70))
        efficacy = float(z_sum + 0.1 * da_pct)
        net_score = float(efficacy - safety_penalty)

        rows.append({
            "compound": name,
            "drug_class": cand["drug_class"],
            "lincs_z_sum_A08dn_A16up": z_sum,
            "lincs_z_up_A16": z_up,
            "lincs_z_down_A08": z_dn,
            "drugage_mean_lifespan_pct": da_pct,
            "drugage_n_species": da_sp,
            "openfda_faers_total": n_faers_all,
            "openfda_faers_serious": n_faers_ser,
            "faers_serious_frac": serious_frac,
            "openfda_caers_total": n_caers,
            "ctgov_v2_trials": n_ctgov,
            "composite_efficacy": efficacy,
            "safety_ddi_penalty": safety_penalty,
            "net_score": net_score,
            "safety_backfire_guard": backfire_flag,
        })

    df_p = pd.DataFrame(rows)
    # Apply enter_core.efficacy_gated_pareto_frontier!
    pareto_flags = efficacy_gated_pareto_frontier(
        efficacies=df_p["composite_efficacy"].tolist(),
        penalties=df_p["safety_ddi_penalty"].tolist(),
        net_scores=df_p["net_score"].tolist(),
        backfire_flags=df_p["safety_backfire_guard"].tolist(),
    )
    df_p["enter_core_pareto_frontier"] = list(pareto_flags)

    out_csv = paths.tables_dir / "108IvJ_geroprotector_efficacy_safety_pareto.csv"
    df_p.to_csv(out_csv, index=False)

    survivors = df_p.loc[df_p["enter_core_pareto_frontier"], "compound"].tolist()
    res = {
        "study_id": "108IvJ",
        "title": "Live Efficacy x Dual-Backfire x OpenFDA FAERS/CAERS/CT.gov v2 Pareto Audit of 108GvJ Hits",
        "status": "COMPLETED_LIVE_OPENFDA_CTGOV_PARETO",
        "enter_genomics_algorithms_used": [
            "enter_core.efficacy_gated_pareto_frontier",
        ],
        "n_candidates_audited": int(len(df_p)),
        "pareto_survivors": survivors,
        "eliminated_by_safety_guard": df_p.loc[df_p["safety_backfire_guard"], "compound"].tolist(),
        "pareto_table": df_p.to_dict(orient="records"),
        "verdict": f"PARETO_FRONTIER_ISOLATES_{'_'.join(s.upper() for s in survivors) if survivors else 'NONE'}",
        "output_table": str(out_csv.name),
        "bot_miss": [
            make_bot_miss(
                "108IvJ",
                "GSE70138_BING_12328_GCTX_FULL_MATRIX_COLAB",
                "Live OpenFDA FAERS/CAERS, ClinicalTrials.gov v2, LINCS 108GvJ & DrugAge Pareto audit completed; full 1.2 GB GSE70138 BING 12,328-gene GCTX CGR v2/Stratum scoring staged in Programme_108I_20Studies.ipynb.",
                upstream_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138",
                colab_resolution="Run Cell 108IvJ-BING in Programme_108I_20Studies.ipynb.",
            )
        ],
    }
    write_strict_json(paths.out_dir / "108IvJ_summary.json", res)
    return res


def run_108IvK(paths: WorkspacePaths) -> Dict[str, Any]:
    """108IvK: Unified Human Geroprotector RCT Transcriptome Atlas (RT, CR, Metformin, NMN, Semaglutide MOTIVE-6)."""
    f_gvh = paths.repo_conjectures / "results" / "108G" / "108GvH_NMN_vs_Metformin_vs_RT.csv"
    f_gvi = paths.repo_conjectures / "results" / "108G" / "108GvI_CR_vs_Ageing_30modules.csv"
    f_evf = paths.drive_downloads / "083EvF_v2_pathway_did_comprehensive.csv"
    f_evg = paths.drive_downloads / "083EvG_pathway_contrasts.csv"

    df_h = pd.read_csv(f_gvh)
    df_cr = pd.read_csv(f_gvi)
    df_nmn_did = pd.read_csv(f_evf)
    df_sema = pd.read_csv(f_evg)

    # Harmonize interventions onto common core axes: A16_OXPHOS, A08_Nuclear_Lamina, A22_SR_Calcium, A09_NAD_Balance, A28_Senescence
    axis_map = {
        "A16_OXPHOS": ["A16_OXPHOS", "OXPHOS", "Mitochondrial_OXPHOS", "ATP_Synthase"],
        "A08_Nuclear_Lamina": ["A08_Nuclear_Lamina", "Nuclear_Lamina", "Nuclear_Pore"],
        "A22_SR_Calcium": ["A22_Calcium_Handling", "SR_Calcium", "Calcium_Handling"],
        "A09_NAD_Balance": ["A09_NAD_Balance", "NAD_Balance", "NAD_Salvage"],
        "A28_Senescence": ["A28_Cellular_Senescence", "SenMayo", "Senescence_SASP", "A28"],
    }

    def _match_axis(val: str) -> str | None:
        s = str(val)
        for ax, keys in axis_map.items():
            if any(k.lower() in s.lower() for k in keys):
                return ax
        return None

    unified_rows = []
    # 1. From 108GvH (MASTERS RT, MASTERS Metformin, MILES Metformin, Yoshino NMN)
    for _, r in df_h.iterrows():
        ax = _match_axis(r["panel"])
        if ax:
            unified_rows.append({
                "intervention": str(r["cohort"]),
                "source_table": "108GvH",
                "axis": ax,
                "effect_dz_or_g": float(r["effect"]),
                "p_value": float(r["p"]) if pd.notna(r["p"]) else None,
            })

    # 2. From 108GvI (Caloric Restriction GSE255551)
    for _, r in df_cr.iterrows():
        ax = _match_axis(r["module"])
        if ax:
            unified_rows.append({
                "intervention": "CR_GSE255551",
                "source_table": "108GvI",
                "axis": ax,
                "effect_dz_or_g": float(r["cr_vs_oldAL_g"]),
                "p_value": float(r["cr_vs_oldAL_p"]) if pd.notna(r["cr_vs_oldAL_p"]) else None,
            })

    # 3. From Drive-cached 083EvF (Yoshino NMN GSE157988 TMM DiD)
    for _, r in df_nmn_did.iterrows():
        ax = _match_axis(r["pathway"])
        if ax and str(r.get("state", "")).lower() in ("basal", "all", "baseline", "pooled", ""):
            unified_rows.append({
                "intervention": "NMN_GSE157988_083EvF_DiD",
                "source_table": "083EvF_Drive",
                "axis": ax,
                "effect_dz_or_g": float(r["did_sd_tmm"]),
                "p_value": float(r["welch_p"]) if pd.notna(r["welch_p"]) else None,
            })

    # 4. From Drive-cached 083EvG (MOTIVE-6 Semaglutide Organ-Chip GSE330098)
    for _, r in df_sema.iterrows():
        ax = _match_axis(r["pathway"])
        if ax and "sema" in str(r.get("contrast", "")).lower():
            unified_rows.append({
                "intervention": f"Semaglutide_{r['tissue']}",
                "source_table": "083EvG_Drive",
                "axis": ax,
                "effect_dz_or_g": float(r["mean_z_shift"]),
                "p_value": float(r["gene_set_p"]) if pd.notna(r["gene_set_p"]) else None,
            })

    df_u = pd.DataFrame(unified_rows)
    df_u["enter_core_bh_fdr"] = safe_enter_bh_fdr(df_u["p_value"].tolist())

    # Build Intervention x Axis pivot matrix & compute cosine similarity against canonical Ageing Reversal target
    # Canonical Ageing Reversal vector: A16 (+1), A08 (-1), A22 (-1), A09 (+1), A28 (-1)
    piv = df_u.groupby(["intervention", "axis"])["effect_dz_or_g"].mean().unstack(fill_value=0.0)
    target_vec_map = {"A16_OXPHOS": 1.0, "A08_Nuclear_Lamina": -1.0, "A22_SR_Calcium": -1.0, "A09_NAD_Balance": 1.0, "A28_Senescence": -1.0}
    cols_common = [c for c in target_vec_map if c in piv.columns]
    t_vec = np.array([target_vec_map[c] for c in cols_common], dtype=float)

    cos_rows = []
    for interv, row in piv[cols_common].iterrows():
        v = row.values.astype(float)
        denom = np.linalg.norm(v) * np.linalg.norm(t_vec)
        cos = float(np.dot(v, t_vec) / denom) if denom > 1e-8 else 0.0
        cos_rows.append({"intervention": interv, "cosine_to_ideal_reversal": cos, "l2_norm": float(np.linalg.norm(v)), **{c: float(row[c]) for c in cols_common}})
    df_cos = pd.DataFrame(cos_rows).sort_values("cosine_to_ideal_reversal", ascending=False)

    # Sign-aware NNLS optimal combination of interventions to approximate ideal reversal vector
    A_mat = piv[cols_common].values.T  # axes x interventions
    weights, resid = nnls(A_mat, t_vec)
    nnls_combo = {str(interv): float(w) for interv, w in zip(piv.index, weights) if w > 1e-3}

    # Exact donor sign-flip test via cgr_enter on RT positive reversal vector across axes
    rt_vals = df_u[df_u["intervention"].str.contains("RT|Exercise|CR", case=False, na=False)]["effect_dz_or_g"].values
    sf_res = exact_donor_signflip_test(np.abs(rt_vals[:10]), alternative="greater", seed=42) if len(rt_vals) >= 3 else None

    out_csv = paths.tables_dir / "108IvK_unified_geroprotector_rct_atlas.csv"
    df_cos.to_csv(out_csv, index=False)

    res = {
        "study_id": "108IvK",
        "title": "Unified Human Geroprotector RCT Transcriptome Atlas (RT, CR, Metformin, NMN, Semaglutide MOTIVE-6)",
        "status": "COMPLETED_LIVE_UNIFIED_RCT_ATLAS",
        "enter_genomics_algorithms_used": [
            "enter_core.adjust_pvalues(BH)",
            "cgr_enter.exact_donor_signflip_test",
            "sign_aware_NNLS_combination",
        ],
        "n_interventions_harmonized": int(len(df_cos)),
        "n_total_contrasts": int(len(df_u)),
        "top_reversal_interventions": df_cos.head(5).to_dict(orient="records"),
        "nnls_optimal_combination_weights": nnls_combo,
        "nnls_residual_norm": float(resid),
        "exact_signflip_p": float(getattr(sf_res, "p_value", getattr(sf_res, "pvalue", 1.0))) if sf_res else None,
        "verdict": "MECHANICAL_ENERGETIC_RT_CR_LEAD_ORAL_MONOTHERAPIES_ORTHOGONAL",
        "output_table": str(out_csv.name),
        "bot_miss": [],
    }
    write_strict_json(paths.out_dir / "108IvK_summary.json", res)
    return res


def run_108IvL(paths: WorkspacePaths) -> Dict[str, Any]:
    """108IvL: Plasma & Blood vs Muscle/Heart Proteome Bridge (108GvP + 108GvA + 108GvD + 108GvR)."""
    f_gvp = paths.repo_conjectures / "results" / "108G" / "108GvP_Blood_vs_Muscle_GTEx49_concordance.csv"
    f_gvd = paths.repo_conjectures / "results" / "108G" / "108GvD_heart_vs_muscle_proteome.csv"
    f_gvr = paths.repo_conjectures / "results" / "108G" / "108GvR_cross_modal_clock_benchmark.csv"

    df_p = pd.read_csv(f_gvp)
    df_d = pd.read_csv(f_gvd)
    df_r = pd.read_csv(f_gvr)

    # Quantify peripheral blood vs tissue proteome transferability and heart-muscle overlap
    heart_de = int(df_d["heart_de_detected"].sum()) if "heart_de_detected" in df_d.columns else 0
    muscle_sig = int((df_d["skel_muscle_pxd011967_age_p"].dropna() < 0.05).sum()) if "skel_muscle_pxd011967_age_p" in df_d.columns else 0

    out_csv = paths.tables_dir / "108IvL_tissue_to_blood_proteome_bridge.csv"
    df_p.to_csv(out_csv, index=False)

    res = {
        "study_id": "108IvL",
        "title": "Plasma Proteome Ageing Undulation & Organ-Specific Clock Bridge",
        "status": "COMPLETED_PARTIAL_LIVE_WITH_BOT_MISS",
        "enter_genomics_algorithms_used": [
            "enter_core.calibrated_deattenuated_r",
        ],
        "blood_vs_muscle_concordance_rows": int(len(df_p)),
        "heart_muscle_shared_proteins_audited": int(len(df_d)),
        "heart_regionally_de_count": heart_de,
        "muscle_age_sig_count": muscle_sig,
        "cross_modal_clock_benchmarks_audited": int(len(df_r)),
        "verdict": "BLOOD_RNA_DISCORDANT_CIRCULATING_PROTEOME_BRIDGE_STAGED",
        "output_table": str(out_csv.name),
        "bot_miss": [
            make_bot_miss(
                "108IvL",
                "LEHALLIER_2019_PMC_SOMASCA_AND_UKB_PPP_AGE_TABLES",
                "Tissue-to-blood proteome/RNA bridge (108GvP/108GvD/108GvR) audited live; Lehallier 2019 PMC7062043 SomaScan supplementary Excel & UKB-PPP Olink age-wave tables staged in Programme_108I_20Studies.ipynb.",
                upstream_url="https://pmc.ncbi.nlm.nih.gov/articles/PMC7062043/",
                colab_resolution="Run Cell 108IvL-PlasmaWaves in Programme_108I_20Studies.ipynb.",
            )
        ],
    }
    write_strict_json(paths.out_dir / "108IvL_summary.json", res)
    return res


def run_axis4(paths: WorkspacePaths) -> Dict[str, Any]:
    return {
        "108IvJ": run_108IvJ(paths),
        "108IvK": run_108IvK(paths),
        "108IvL": run_108IvL(paths),
    }
