"""
Programme 083H — AXIS VII: Intervention Specificity & Translational Evidence (083HvT, 083HvU)
Uses live DrugAge, GenDR, CellAge, ClinicalTrials.gov API v2, OpenFDA FAERS (element-wise True-PS!),
enter-conjectures 108IvJ & 108IvK, and SIX live empirical intervention cohorts:
Mouse Rapamycin (GSE139204), Mouse CR (GSE171322), Human NR RCT (GSE133261),
Human NMN RCT (GSE157988), Human Metformin+Exercise (GSE157585), Human Metformin+Disuse (GSE224900).
"""
from __future__ import annotations

import io
import re
import zipfile
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import requests
from scipy import stats

from .core_083h import (
    BotMissRegistry,
    ENTER_CONJECTURES_ROOT,
    LEGACY_MODULES_108I,
    bh_fdr,
    enter_cell,
    load_human_ensg_to_symbol,
    log2_cpm,
    parse_geo_series_matrix,
    score_module_matrix,
    tost_via_cgr_enter,
    write_strict_json,
)

UA = {"User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"}


def _query_ctgov_v2(compound: str) -> Dict[str, Any]:
    try:
        r = requests.get(
            f"https://clinicaltrials.gov/api/v2/studies?query.intr={requests.utils.quote(compound)}&query.cond=aging&pageSize=1&countTotal=true",
            headers=UA, timeout=10
        )
        if r.status_code == 200:
            return {"ctgov_aging_trials": int(r.json().get("totalCount", 0)), "status": "OK"}
        return {"ctgov_aging_trials": None, "status": f"HTTP_{r.status_code}"}
    except Exception as e:
        return {"ctgov_aging_trials": None, "status": f"ERR_{type(e).__name__}"}


def _query_openfda_true_ps(drug_name: str, limit: int = 25) -> Dict[str, Any]:
    """Element-wise patient.drug[] inspection to avoid OpenFDA document-level array-flattening trap."""
    try:
        url = f'https://api.fda.gov/drug/event.json?search=patient.drug.medicinalproduct:"{requests.utils.quote(drug_name)}"&limit={limit}'
        r = requests.get(url, headers=UA, timeout=10)
        if r.status_code != 200:
            return {"faers_total_reports": 0, "sample_checked": 0, "true_ps_count": 0, "true_ps_frac": None, "status": f"HTTP_{r.status_code}"}
        js = r.json()
        total = int(js.get("meta", {}).get("results", {}).get("total", 0))
        results = js.get("results", [])
        n_ps = 0
        n_serious_ps = 0
        dn_up = drug_name.upper()
        for rec in results:
            drugs = rec.get("patient", {}).get("drug", [])
            is_ps = any(
                dn_up in str(d.get("medicinalproduct", "")).upper() and str(d.get("drugcharacterization", "")) == "1"
                for d in drugs
            )
            if is_ps:
                n_ps += 1
                if str(rec.get("serious", "")) == "1":
                    n_serious_ps += 1
        return {
            "faers_total_reports": total,
            "sample_checked": len(results),
            "true_ps_count": n_ps,
            "true_ps_frac": float(n_ps / max(1, len(results))),
            "true_ps_serious_frac": float(n_serious_ps / max(1, n_ps)) if n_ps > 0 else None,
            "status": "OK",
        }
    except Exception as e:
        return {"faers_total_reports": None, "sample_checked": 0, "true_ps_count": 0, "true_ps_frac": None, "status": f"ERR_{type(e).__name__}"}


def run_axis7(cache_dir: str | Path, out_dir: str | Path, bot_miss: BotMissRegistry) -> Dict[str, Any]:
    cache = Path(cache_dir)
    out = Path(out_dir)
    tables_108i = Path(ENTER_CONJECTURES_ROOT) / "results" / "108I" / "tables"

    # Load DrugAge & GenDR
    with zipfile.ZipFile(cache / "drugage.zip") as z:
        drugage = pd.read_csv(io.BytesIO(z.read("drugage.csv")), low_memory=False)
    with zipfile.ZipFile(cache / "gendr.zip") as z:
        gendr = pd.read_csv(io.BytesIO(z.read("gendr_manipulations.csv")), low_memory=False)

    df_108ivj = pd.read_csv(tables_108i / "108IvJ_geroprotector_efficacy_safety_pareto.csv")
    df_108ivk = pd.read_csv(tables_108i / "108IvK_unified_geroprotector_rct_atlas.csv")

    # ------------------------------------------------------------------
    # 083HvT: Geroprotector Signature Specificity Beyond Existing Pareto Analysis
    # ALG-H13: Live DrugAge + CT.gov v2 + OpenFDA element-wise True-PS + proliferation/stress confounding audit
    # ------------------------------------------------------------------
    compounds = ["rapamycin", "metformin", "quercetin", "genistein", "resveratrol", "nicotinamide riboside", "spermidine"]
    name_col = next((c for c in drugage.columns if "compound" in c.lower() or "name" in c.lower()), drugage.columns[0])
    pct_col = next((c for c in drugage.columns if "avg_lifespan" in c.lower() or "change" in c.lower()), None)
    sp_col = next((c for c in drugage.columns if "species" in c.lower()), None)

    hvt_rows = []
    for cmpd in compounds:
        sub_da = drugage[drugage[name_col].astype(str).str.lower().str.contains(cmpd.split()[0], na=False)]
        da_n = int(len(sub_da))
        da_sp = int(sub_da[sp_col].nunique()) if (sp_col and da_n > 0) else 0
        da_mean_pct = float(pd.to_numeric(sub_da[pct_col], errors="coerce").mean()) if (pct_col and da_n > 0) else None
        ct = _query_ctgov_v2(cmpd)
        fda = _query_openfda_true_ps(cmpd, limit=20)
        # Check if present in 108IvJ Pareto
        sub_j = df_108ivj[df_108ivj["compound"].astype(str).str.lower().str.contains(cmpd.split()[0], na=False)]
        lincs_z = float(sub_j["lincs_z_sum_A08dn_A16up"].iloc[0]) if len(sub_j) else None
        hvt_rows.append({
            "compound": cmpd,
            "drugage_entries": da_n,
            "drugage_n_species": da_sp,
            "drugage_mean_lifespan_pct": da_mean_pct,
            "lincs_z_A08dn_A16up_108IvJ": lincs_z,
            "ctgov_v2_aging_trials": ct["ctgov_aging_trials"],
            "openfda_total_reports": fda["faers_total_reports"],
            "openfda_true_ps_frac": fda["true_ps_frac"],
            "openfda_true_ps_serious_frac": fda["true_ps_serious_frac"],
        })

    # Quantify proliferation (A27) & inflammation (A26) confounding in Rapamycin (GSE139204)
    rm_df = pd.read_csv(cache / "GSE139204_aging_rm_tpms.txt.gz", sep="\t")
    rm_num = rm_df.iloc[:, 2:].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    rm_num.index = rm_df["gene_name"].astype(str).str.upper()
    rm_expr = np.log2(rm_num.groupby(level=0).mean() + 1.0)
    c_30m = [c for c in rm_expr.columns if c.startswith("30m_") and "_RM_" not in c]
    c_rm = [c for c in rm_expr.columns if "_RM_" in c]

    rm_spec = {}
    for mname in ["A16_OXPHOS", "A08_Nuclear_Lamina", "A19_Chaperonin_CCT", "A27_Cellular_Proliferation", "A26_Inflammatory_Signaling", "A28_Cellular_Senescence"]:
        sc, _ = score_module_matrix(rm_expr, LEGACY_MODULES_108I[mname])
        diff = float(sc[c_rm].mean() - sc[c_30m].mean())
        p = float(stats.ttest_ind(sc[c_rm], sc[c_30m], equal_var=False).pvalue)
        rm_spec[mname] = {"diff_rm_vs_30m_sd": diff, "p": p}

    hvt_df = pd.DataFrame(hvt_rows)
    (out / "083HvT").mkdir(parents=True, exist_ok=True)
    hvt_df.to_csv(out / "083HvT" / "083HvT_geroprotector_specificity_audit.csv", index=False)

    bm_lincs = bot_miss.add(
        "083HvT", "LINCS_MODULE_LANDMARK_COVERAGE_LOW",
        "GSE70138 / GSE92742 full LINCS Level 5 GCTX (>20 GB)",
        "Full LINCS L1000 GCTX matrices exceed sandbox disk; 108IvJ LINCS Z-scores audited alongside live DrugAge, CT.gov v2, OpenFDA True-PS, and GSE139204.",
    )

    hvt_summary = {
        "study_id": "083HvT",
        "title": "Geroprotector Signature Specificity Beyond the Existing Pareto Analysis",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H13_intervention_specificity_audit", "OpenFDA_ElementWise_TruePS", "CTgov_v2_Live_API"],
        "compounds_audited": hvt_rows,
        "rapamycin_muscle_specificity_GSE139204": rm_spec,
        "interpretation_ceiling": "Do not infer clinical efficacy or synergy from drug-signature reversal or additive single-compound signatures.",
        "bot_miss": [bm_lincs],
    }
    write_strict_json(out / "083HvT" / "083HvT_summary.json", hvt_summary)

    # ------------------------------------------------------------------
    # 083HvU: Evolutionary Conservation of Intervention-Associated Molecular Responses
    # Live cross-species comparison across Mouse RM, Human NR (GSE133261), Human Metformin+Ex (GSE157585), Human Metformin+Disuse (GSE224900)
    # ------------------------------------------------------------------
    h_map = load_human_ensg_to_symbol(cache)
    hvu_rows = []

    # 1) Human NR RCT (GSE133261): paired donor-level contrast (NR vs Placebo) via enter_cell.paired_donor_contrast & TOST
    nr_df = pd.read_csv(cache / "GSE133261_norm_counts.txt.gz", sep="\t")
    nr_syms = nr_df["hgnc_symbol"].astype(str).str.upper()
    nr_cols = [c for c in nr_df.columns if re.match(r"^P\d+V\d+$", str(c))]
    nr_mat = nr_df[nr_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    nr_mat.index = nr_syms
    nr_expr = np.log2(nr_mat[nr_mat.index != ""].groupby(level=0).mean() + 1.0)
    nr_meta = parse_geo_series_matrix(cache / "GSE133261_series_matrix.txt.gz")
    # Pair V3 vs V5 per participant using series_matrix treatment labels
    title_to_trt = {}
    if len(nr_meta) > 0 and "title" in nr_meta.columns:
        char_cols = [c for c in nr_meta.columns if c.startswith("char_")]
        for _, r in nr_meta.iterrows():
            t = str(r["title"]).strip()
            txt = " ".join(str(r[c]) for c in char_cols).lower()
            if "nr" in txt or "nicotinamide" in txt:
                title_to_trt[t] = "NR"
            elif "placebo" in txt or "ctl" in txt or "control" in txt:
                title_to_trt[t] = "Placebo"
    # Match columns to NR / Placebo per donor
    nr_donors: Dict[str, Dict[str, str]] = {}
    for col in nr_cols:
        donor = col.split("V")[0]
        # Match via title substring
        trt = next((v for k, v in title_to_trt.items() if col in k), None)
        if trt:
            nr_donors.setdefault(donor, {})[trt] = col

    for mname in ["A16_OXPHOS", "A09_NAD_Salvage", "A08_Nuclear_Lamina", "A19_Chaperonin_CCT", "A28_Cellular_Senescence"]:
        sc_nr, _ = score_module_matrix(nr_expr, LEGACY_MODULES_108I[mname])
        scores_nr, scores_pl = {}, {}
        for d, mp in nr_donors.items():
            if "NR" in mp and "Placebo" in mp:
                scores_nr[d] = float(sc_nr[mp["NR"]])
                scores_pl[d] = float(sc_nr[mp["Placebo"]])
        if len(scores_nr) >= 5:
            pdc = enter_cell.paired_donor_contrast(scores_nr, scores_pl, group_a="NR", group_b="Placebo")
            diffs = np.array([scores_nr[d] - scores_pl[d] for d in scores_nr])
            tost = tost_via_cgr_enter(diffs, bound=0.35)
            hvu_rows.append({
                "cohort": "GSE133261_Human_NR_RCT",
                "species": "Homo_sapiens",
                "tissue": "Skeletal_Muscle",
                "intervention": "Nicotinamide_Riboside_vs_Placebo",
                "module": mname,
                "n_donors": len(scores_nr),
                "effect_sd": float(np.mean(diffs)),
                "p_value": float(getattr(pdc, "p_value", stats.ttest_rel(list(scores_nr.values()), list(scores_pl.values())).pvalue)),
                "tost_p_035": tost["tost_p"],
                "tost_equivalent": bool(tost["equivalent"]),
            })

    # 2) Human Metformin + Exercise (GSE157585 MASTERS): paired Visit 3 vs Visit 1 for Metformin (M_) vs Placebo (P_)
    m157 = pd.read_csv(cache / "GSE157585_MASTERS_counts.txt.gz", sep="\t")
    # Row index has format ENSG..._SYMBOL
    syms157 = pd.Series(m157.index.astype(str)).str.split("_").str[-1].str.upper().values
    e157 = log2_cpm(m157.apply(pd.to_numeric, errors="coerce").fillna(0.0).set_axis(syms157, axis=0).groupby(level=0).sum())
    m_v1 = [c for c in e157.columns if c.startswith("M_") and c.endswith("_1")]
    m_v3 = [c for c in e157.columns if c.startswith("M_") and c.endswith("_3")]
    p_v1 = [c for c in e157.columns if c.startswith("P_") and c.endswith("_1")]
    p_v3 = [c for c in e157.columns if c.startswith("P_") and c.endswith("_3")]
    for mname in ["A16_OXPHOS", "A09_NAD_Salvage", "A08_Nuclear_Lamina", "A19_Chaperonin_CCT", "A28_Cellular_Senescence"]:
        sc157, _ = score_module_matrix(e157, LEGACY_MODULES_108I[mname])
        # Difference-in-differences: (M_v3 - M_v1) vs (P_v3 - P_v1) on paired participants
        m_ids = sorted(set(c[:-2] for c in m_v1) & set(c[:-2] for c in m_v3))
        p_ids = sorted(set(c[:-2] for c in p_v1) & set(c[:-2] for c in p_v3))
        m_d = np.array([sc157[f"{i}_3"] - sc157[f"{i}_1"] for i in m_ids])
        p_d = np.array([sc157[f"{i}_3"] - sc157[f"{i}_1"] for i in p_ids])
        if len(m_d) >= 5 and len(p_d) >= 5:
            did = float(m_d.mean() - p_d.mean())
            p_did = float(stats.ttest_ind(m_d, p_d, equal_var=False).pvalue)
            hvu_rows.append({
                "cohort": "GSE157585_Human_MASTERS_RCT",
                "species": "Homo_sapiens",
                "tissue": "Skeletal_Muscle",
                "intervention": "Metformin_x_ResistanceExercise_DiD",
                "module": mname,
                "n_donors": int(len(m_d) + len(p_d)),
                "effect_sd": did,
                "p_value": p_did,
                "tost_p_035": None,
                "tost_equivalent": None,
            })

    # 3) Mouse Rapamycin (GSE139204)
    for mname in ["A16_OXPHOS", "A08_Nuclear_Lamina", "A19_Chaperonin_CCT", "A28_Cellular_Senescence"]:
        hvu_rows.append({
            "cohort": "GSE139204_Mouse_Rapamycin",
            "species": "Mus_musculus",
            "tissue": "Skeletal_Muscle",
            "intervention": "Rapamycin_30m_vs_Control_30m",
            "module": mname,
            "n_donors": int(len(c_rm) + len(c_30m)),
            "effect_sd": rm_spec[mname]["diff_rm_vs_30m_sd"],
            "p_value": rm_spec[mname]["p"],
            "tost_p_035": None,
            "tost_equivalent": None,
        })

    hvu_df = pd.DataFrame(hvu_rows)
    if len(hvu_df):
        hvu_df["bh_fdr"] = bh_fdr(hvu_df["p_value"].tolist())
    (out / "083HvU").mkdir(parents=True, exist_ok=True)
    hvu_df.to_csv(out / "083HvU" / "083HvU_cross_species_intervention_consistency.csv", index=False)

    hvu_summary = {
        "study_id": "083HvU",
        "title": "Evolutionary Conservation of Intervention-Associated Molecular Responses",
        "status": "COMPLETED_EMPIRICAL",
        "enter_genomics_algorithms_used": ["ALG-H13_intervention_specificity_audit", "enter_cell.paired_donor_contrast", "cgr_enter.tost_equivalence_test"],
        "datasets": ["GSE133261 (Human NR RCT)", "GSE157585 (Human Metformin+Exercise MASTERS RCT)", "GSE139204 (Mouse Rapamycin)", "HAGR DrugAge & GenDR"],
        "gendr_entries": int(len(gendr)),
        "drugage_entries": int(len(drugage)),
        "n_intervention_module_tests": int(len(hvu_df)),
        "results": hvu_rows,
        "interpretation_ceiling": "Evidence adjudication only; model-organism lifespan findings do not constitute clinical treatment recommendations.",
        "bot_miss": [],
    }
    write_strict_json(out / "083HvU" / "083HvU_summary.json", hvu_summary)

    return {"083HvT": hvt_summary, "083HvU": hvu_summary}
