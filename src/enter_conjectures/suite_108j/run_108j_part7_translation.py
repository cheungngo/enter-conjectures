"""Track 7 (108JvAA, 108JvAB, 108JvAC, 108JvAD): ChEMBL, Open Targets, ClinicalTrials.gov v2 & OpenFDA FAERS True-PS."""
from __future__ import annotations

import json
import math
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from .enter_108j_common import (
    TARGETS_48,
    AdjustMethod,
    BotMissLedger,
    bh_adjust_floats,
    get_paths,
    write_study_result,
)


def _woolf_ror(a: float, b: float, c: float, d: float) -> Dict[str, Any]:
    """Compute Reporting Odds Ratio (ROR) and analytical Woolf 95% CI with Haldane-Anscombe 0.5 only if any cell == 0."""
    if min(a, b, c, d) < 0:
        return {"ror": None, "ci_low": None, "ci_high": None, "p_value": None}
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if 0.0 in (aa, bb, cc, dd):
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_low = math.exp(math.log(ror) - 1.96 * se)
    ci_high = math.exp(math.log(ror) + 1.96 * se)
    # Chi-square / z-test p-value from Woolf SE
    z = math.log(ror) / se if se > 0 else 0.0
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {"ror": float(ror), "ci_low": float(ci_low), "ci_high": float(ci_high), "se_log_ror": float(se), "p_value": p}


def run_part7(bot_miss: BotMissLedger) -> Dict[str, Any]:
    paths = get_paths()
    cache = paths["cache"]
    res_dir = paths["res"]
    tabs_dir = paths["tabs"]

    # --- 108JvAA: ChEMBL 25-target druggability audit ---
    chembl_raw = json.loads((cache / "api" / "chembl_25_targets.json").read_text())
    chembl_rows = []
    mapped, unmapped = 0, 0
    for gene, rec in chembl_raw.items():
        if rec.get("status") == "UNMAPPED_IN_CHEMBL":
            unmapped += 1
            bot_miss.add("108JvAA", "UNMAPPED_IN_CHEMBL", f"{gene} has no mapped human SINGLE PROTEIN ChEMBL target.", "ChEMBL_REST")
            chembl_rows.append({
                "gene": gene,
                "status": "bot_MISS[UNMAPPED_IN_CHEMBL]",
                "target_chembl_id": None,
                "pref_name": None,
                "n_activities": None,
            })
        else:
            mapped += 1
            chembl_rows.append({
                "gene": gene,
                "status": "MAPPED",
                "target_chembl_id": rec.get("target_chembl_id"),
                "pref_name": rec.get("pref_name"),
                "n_activities": rec.get("n_activities"),
            })
    df_ch = pd.DataFrame(chembl_rows)
    df_ch.to_csv(tabs_dir / "chembl_25_druggability.tsv", sep="\t", index=False)
    res_aa = {
        "title": "ChEMBL Human Single-Protein Druggability Audit (25 Cardiovascular Targets)",
        "n_targets_queried": len(chembl_rows),
        "n_mapped": mapped,
        "n_unmapped_bot_miss": unmapped,
        "top_activity_targets": df_ch.dropna(subset=["n_activities"]).sort_values("n_activities", ascending=False).head(8).to_dict(orient="records"),
        "table_path": "tables/chembl_25_druggability.tsv",
    }
    write_study_result(res_dir, "108JvAA", res_aa)

    # --- 108JvAB: Open Targets 48-target tractability & CV disease landscape ---
    ot_raw = json.loads((cache / "api" / "opentargets_48.json").read_text())
    ot_rows = []
    cv_kw = ("heart", "cardio", "myocard", "arrhythm", "atrial", "ventric", "hypertens", "vascular", "coronary", "ecg", "qrs", "qt ", "kidney", "renal", "anemia", "sickle", "thalass")
    for gene, cls in TARGETS_48:
        rec = ot_raw.get(gene) or {}
        tr = rec.get("tractability") or []
        sm_clin = any(t.get("modality") == "SM" and t.get("value") is True and "Clinical" in str(t.get("label", "")) for t in tr)
        sm_any = any(t.get("modality") == "SM" and t.get("value") is True for t in tr)
        ab_any = any(t.get("modality") == "AB" and t.get("value") is True for t in tr)
        pr_any = any(t.get("modality") == "PR" and t.get("value") is True for t in tr)
        assoc_rows = (rec.get("associatedDiseases") or {}).get("rows") or []
        cv_hits = []
        for a in assoc_rows:
            dname = str((a.get("disease") or {}).get("name", ""))
            if any(k in dname.lower() for k in cv_kw):
                cv_hits.append((float(a.get("score", 0.0)), dname))
        cv_hits.sort(reverse=True)
        ot_rows.append({
            "gene": gene,
            "class": cls,
            "ensembl_id": rec.get("id"),
            "sm_clinical": sm_clin,
            "sm_tractable": sm_any,
            "ab_tractable": ab_any,
            "protac_tractable": pr_any,
            "n_cv_renal_heme_assocs": len(cv_hits),
            "top_cv_score": cv_hits[0][0] if cv_hits else None,
            "top_cv_disease": cv_hits[0][1] if cv_hits else None,
        })
    df_ot = pd.DataFrame(ot_rows)
    df_ot.to_csv(tabs_dir / "opentargets_48_tractability.tsv", sep="\t", index=False)
    res_ab = {
        "title": "Open Targets 48-Target Tractability & Cardiovascular Disease Association Landscape",
        "n_targets": len(df_ot),
        "n_sm_clinical": int(df_ot["sm_clinical"].sum()),
        "n_sm_tractable": int(df_ot["sm_tractable"].sum()),
        "n_ab_tractable": int(df_ot["ab_tractable"].sum()),
        "n_protac_tractable": int(df_ot["protac_tractable"].sum()),
        "top_cv_genetic_targets": df_ot.dropna(subset=["top_cv_score"]).sort_values("top_cv_score", ascending=False).head(10).to_dict(orient="records"),
        "table_path": "tables/opentargets_48_tractability.tsv",
    }
    write_study_result(res_dir, "108JvAB", res_ab)

    # --- 108JvAC: ClinicalTrials.gov v2 Cardiovascular Pipeline & Reporting Gap ---
    ct_raw = json.loads((cache / "api" / "clinicaltrials_v2.json").read_text())
    ct_rows = []
    for ind, rec in ct_raw.items():
        sb = rec.get("status_breakdown") or {}
        samp = max(int(rec.get("sampled_count", 0)), 1)
        posted = int(rec.get("has_posted_results_in_sample", 0))
        ct_rows.append({
            "indication": ind,
            "total_trials": int(rec.get("total_count", 0)),
            "sampled_trials": int(rec.get("sampled_count", 0)),
            "posted_results_in_sample": posted,
            "posted_results_rate": posted / samp,
            "completed_in_sample": int(sb.get("COMPLETED", 0)),
            "recruiting_in_sample": int(sb.get("RECRUITING", 0)),
            "terminated_in_sample": int(sb.get("TERMINATED", 0)),
            "withdrawn_in_sample": int(sb.get("WITHDRAWN", 0)),
            "unknown_in_sample": int(sb.get("UNKNOWN", 0)),
        })
    df_ct = pd.DataFrame(ct_rows)
    df_ct.to_csv(tabs_dir / "clinicaltrials_v2_summary.tsv", sep="\t", index=False)
    res_ac = {
        "title": "ClinicalTrials.gov v2 Cardiovascular, Cardio-Renal, SCD & ICI-Myocarditis Trial Audit",
        "n_indications": len(df_ct),
        "total_trials_indexed": int(df_ct["total_trials"].sum()),
        "mean_posted_results_rate": float(df_ct["posted_results_rate"].mean()),
        "indications": ct_rows,
        "table_path": "tables/clinicaltrials_v2_summary.tsv",
    }
    write_study_result(res_dir, "108JvAC", res_ac)

    # --- 108JvAD: OpenFDA FAERS True-PS Pharmacovigilance Audit ---
    faers_raw = json.loads((cache / "api" / "openfda_faers_true_ps.json").read_text())
    N_total = int(faers_raw["_meta"]["total_faers_reports"])
    bg = faers_raw["_background"]
    faers_rows = []
    for drug, rec in faers_raw.items():
        if drug.startswith("_"):
            continue
        n_drug = int(rec.get("n_any_role_reports", 0))
        for ae in ("myocarditis", "cardiomyopathy", "heart_failure"):
            ae_rec = rec.get(ae) or {}
            doc_a = int(ae_rec.get("doc_level_total", 0))
            ps_frac = float(ae_rec.get("true_ps_fraction", 0.0)) if ae_rec.get("sampled_reports", 0) > 0 else 0.0
            ps_a = int(round(doc_a * ps_frac))
            bg_ae = int(bg.get(ae, 0))

            # Doc-level 2x2
            b_doc = max(n_drug - doc_a, 0)
            c_doc = max(bg_ae - doc_a, 0)
            d_doc = max(N_total - n_drug - c_doc, 1)
            w_doc = _woolf_ror(doc_a, b_doc, c_doc, d_doc)

            # True-PS adjusted 2x2
            b_ps = max(n_drug - ps_a, 0)
            c_ps = max(bg_ae - ps_a, 0)
            d_ps = max(N_total - n_drug - c_ps, 1)
            w_ps = _woolf_ror(ps_a, b_ps, c_ps, d_ps)

            faers_rows.append({
                "drug": drug,
                "adverse_event": ae,
                "n_drug_reports": n_drug,
                "doc_level_a": doc_a,
                "sampled_reports": int(ae_rec.get("sampled_reports", 0)),
                "true_ps_in_sample": int(ae_rec.get("true_ps_in_sample", 0)),
                "true_ps_fraction": ps_frac,
                "true_ps_est_a": ps_a,
                "doc_ror": w_doc["ror"],
                "doc_ci_low": w_doc["ci_low"],
                "doc_ci_high": w_doc["ci_high"],
                "true_ps_ror": w_ps["ror"],
                "true_ps_ci_low": w_ps["ci_low"],
                "true_ps_ci_high": w_ps["ci_high"],
                "true_ps_p": w_ps["p_value"],
            })
    df_f = pd.DataFrame(faers_rows)
    df_f["true_ps_q"] = bh_adjust_floats(df_f["true_ps_p"].fillna(1.0).to_numpy(dtype=float))
    df_f.to_csv(tabs_dir / "faers_true_ps_ror.tsv", sep="\t", index=False)

    ici_myo = df_f[(df_f["drug"].isin(["NIVOLUMAB", "PEMBROLIZUMAB", "IPILIMUMAB", "ATEZOLIZUMAB"])) & (df_f["adverse_event"] == "myocarditis")]
    res_ad = {
        "title": "OpenFDA FAERS Element-Wise True-PS Cardiovascular Pharmacovigilance Audit",
        "total_faers_reports": N_total,
        "n_drug_ae_pairs": len(df_f),
        "n_significant_true_ps_fdr_lt_0_05": int(((df_f["true_ps_q"] < 0.05) & (df_f["true_ps_ci_low"] > 1.0)).sum()),
        "ici_myocarditis_signals": ici_myo[["drug", "doc_level_a", "true_ps_fraction", "true_ps_ror", "true_ps_ci_low", "true_ps_ci_high", "true_ps_q"]].to_dict(orient="records"),
        "mavacamten_signals": df_f[df_f["drug"] == "MAVACAMTEN"][["adverse_event", "doc_level_a", "true_ps_fraction", "true_ps_ror", "true_ps_ci_low", "true_ps_ci_high"]].to_dict(orient="records"),
        "table_path": "tables/faers_true_ps_ror.tsv",
    }
    write_study_result(res_dir, "108JvAD", res_ad)
    return {"108JvAA": res_aa, "108JvAB": res_ab, "108JvAC": res_ac, "108JvAD": res_ad}
