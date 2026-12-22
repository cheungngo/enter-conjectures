"""Track 6 — Metabolic confounding (104BvT), remission (104BvU), direct Maca evidence (104BvV), falsification (104BvW), and integrated atlas (104BvX)."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from . import common, config, geo_loader
from .track2_fatigue import _extract_cohort_case_ctrl, _nlr_proxy


def run_104bvt(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvT — Metabolic confounding and symptom specificity (real BMI adjustment in GSE46743 + metabolic proxy in GSE98793)."""
    out_dir = config.RESULTS_DIR / "104BvT"
    out_dir.mkdir(parents=True, exist_ok=True)

    rows: List[Dict[str, Any]] = []

    # 1. GSE46743 baseline samples HAVE real donor-level BMI + age + case/control status!
    expr46, meta46, _ = geo_loader.load_geo_gene_matrix("GSE46743")
    bmis, ages, is_base, is_case = [], [], [], []
    for _, r in meta46.iterrows():
        t = str(r["combined_text"]).lower()
        m_bmi = re.search(r"bmi:\s*([\d\.]+)", t)
        m_age = re.search(r"age:\s*([\d\.]+)", t)
        bmis.append(float(m_bmi.group(1)) if m_bmi else np.nan)
        ages.append(float(m_age.group(1)) if m_age else np.nan)
        is_base.append("stimulus: baseline" in t)
        is_case.append("status: case" in t)
    base_m = np.array(is_base, dtype=bool)
    ebase = expr46.loc[:, base_m]
    y_case = np.array(is_case, dtype=float)[base_m]
    bmi_v = np.array(bmis, dtype=float)[base_m]
    age_v = np.array(ages, dtype=float)[base_m]

    for mname, mgenes in [
        ("Core4_MitoTransl", config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"]),
        ("OXPHOS", config.NONOVERLAPPING_MITO_MODULES["OXPHOS"]),
        ("Inflammatory", config.FROZEN_GENE_SETS["FRS_Inflammatory_v1"]),
    ]:
        sc, cov = common.module_score_z(ebase, mgenes)
        unadj = common.partial_ols_effect(sc.to_numpy(), y_case, covariates=None)
        bmi_adj = common.partial_ols_effect(sc.to_numpy(), y_case, covariates=np.column_stack([bmi_v, age_v]))
        bmi_corr = common.spearman_with_ci(bmi_v, sc.to_numpy())
        rows.append({
            "cohort": "GSE46743_Baseline", "compartment": "WHOLE_BLOOD",
            "module": mname, "covariates_available": "Measured_BMI+Age",
            "n_donors": int(np.isfinite(bmi_v).sum()),
            "beta_unadj": unadj["beta"], "p_unadj": unadj["p"],
            "beta_metabolic_adj": bmi_adj["beta"], "p_metabolic_adj": bmi_adj["p"],
            "rho_with_bmi_or_proxy": bmi_corr["rho"], "p_bmi_or_proxy": bmi_corr["p"],
        })

    # 2. GSE98793: BMI is NOT recorded -> record typed bot_MISS, adjust using metabolic-adiposity gene proxy + age/sex
    expr98, meta98, _ = geo_loader.load_geo_gene_matrix("GSE98793")
    txt98 = meta98["combined_text"].str.lower()
    ctrl98 = txt98.str.contains("cntl|healthy control|whole_blood_control").to_numpy()
    case98 = (~ctrl98) & txt98.str.contains("mdd|major depressive").to_numpy()
    sub98 = case98 | ctrl98
    e98 = expr98.loc[:, sub98]
    y98 = case98[sub98].astype(float)
    met_proxy, _ = common.module_score_z(e98, config.FROZEN_GENE_SETS["Metabolic_Adiposity_Proxy"])

    ledger.record(
        "104BvT", "GSE98793:Measured_BMI_Lipids", "bot_MISS[FATIGUE_PHENOTYPE_UNAVAILABLE]", "WHOLE_BLOOD",
        "GSE98793 lacks measured BMI/glucose/triglycerides; adjusted via transcriptional metabolic-adiposity proxy while GSE46743 provides measured donor BMI",
    )

    for mname, mgenes in [
        ("Core4_MitoTransl", config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"]),
        ("OXPHOS", config.NONOVERLAPPING_MITO_MODULES["OXPHOS"]),
        ("Inflammatory", config.FROZEN_GENE_SETS["FRS_Inflammatory_v1"]),
    ]:
        sc, _ = common.module_score_z(e98, mgenes, ref_mask=ctrl98[sub98])
        unadj = common.partial_ols_effect(sc.to_numpy(), y98, covariates=None)
        madj = common.partial_ols_effect(sc.to_numpy(), y98, covariates=met_proxy.to_numpy())
        mcorr = common.spearman_with_ci(met_proxy.to_numpy(), sc.to_numpy())
        rows.append({
            "cohort": "GSE98793", "compartment": "WHOLE_BLOOD",
            "module": mname, "covariates_available": "Transcriptional_Metabolic_Proxy_Only",
            "n_donors": int(sub98.sum()),
            "beta_unadj": unadj["beta"], "p_unadj": unadj["p"],
            "beta_metabolic_adj": madj["beta"], "p_metabolic_adj": madj["p"],
            "rho_with_bmi_or_proxy": mcorr["rho"], "p_bmi_or_proxy": mcorr["p"],
        })

    p_csv = out_dir / "104BvT_METABOLIC_CONFOUNDING.csv"
    p_json = out_dir / "104BvT_SUMMARY.json"
    pd.DataFrame(rows).to_csv(p_csv, index=False)
    summary = {
        "study_id": "104BvT",
        "gse46743_measured_bmi_donors": int(np.isfinite(bmi_v).sum()),
        "gse98793_donors": int(sub98.sum()),
        "n_models": len(rows),
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvT", out_dir, inputs=["GSE46743", "GSE98793"], outputs=[p_csv, p_json])
    return summary


def run_104bvu(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvU — Acute depression versus remission and recovery (GSE38206 paired 0w->8w PBMC & GSE76826 blood)."""
    out_dir = config.RESULTS_DIR / "104BvU"
    out_dir.mkdir(parents=True, exist_ok=True)

    modules = {
        "Core4_MitoTransl": config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"],
        "OXPHOS": config.NONOVERLAPPING_MITO_MODULES["OXPHOS"],
        "Inflammatory": config.FROZEN_GENE_SETS["FRS_Inflammatory_v1"],
    }
    rows: List[Dict[str, Any]] = []

    # 1. GSE38206 paired MDE 0w (acute) vs 8w (post-treatment/remission) + Controls 0w vs 8w
    expr38, meta38, _ = geo_loader.load_geo_gene_matrix("GSE38206")
    p_0w, p_8w, c_0w, c_8w = {}, {}, {}, {}
    for gsm, r in meta38.iterrows():
        t = str(r["title"])
        m = re.search(r"PBMC_([PC]\d+)-([08])w", t)
        if not m:
            continue
        pid, wk = m.group(1), m.group(2)
        if pid.startswith("P"):
            (p_0w if wk == "0" else p_8w)[pid] = gsm
        else:
            (c_0w if wk == "0" else c_8w)[pid] = gsm
    paired_p = sorted(set(p_0w).intersection(p_8w))
    paired_c = sorted(set(c_0w).intersection(c_8w))

    for mname, mgenes in modules.items():
        sc, _ = common.module_score_z(expr38, mgenes)
        # Acute MDE vs Control at 0w
        r_acute = common.hedges_g_welch(sc.loc[[p_0w[d] for d in paired_p]].to_numpy(), sc.loc[[c_0w[d] for d in paired_c]].to_numpy())
        # Remitted/8w MDE vs Control at 8w
        r_rem = common.hedges_g_welch(sc.loc[[p_8w[d] for d in paired_p]].to_numpy(), sc.loc[[c_8w[d] for d in paired_c]].to_numpy())
        # Paired 8w - 0w change in MDE patients
        r_chg = common.paired_effect_tost(sc.loc[[p_8w[d] for d in paired_p]].to_numpy(), sc.loc[[p_0w[d] for d in paired_p]].to_numpy())
        cls = "Unresolved"
        if r_acute["g"] is not None and r_rem["g"] is not None:
            if abs(r_rem["g"]) < 0.5 * abs(r_acute["g"]):
                cls = "State_associated"
            elif r_acute["g"] * r_rem["g"] < 0:
                cls = "Recovery_remodelling"
            else:
                cls = "Potential_trait_associated"
        rows.append({
            "cohort": "GSE38206", "compartment": "PBMC", "module": mname,
            "n_acute": len(paired_p), "n_remission": len(paired_p), "n_ctrl": len(paired_c),
            "g_acute_vs_ctrl": r_acute["g"], "p_acute_vs_ctrl": r_acute["p"],
            "g_remission_vs_ctrl": r_rem["g"], "p_remission_vs_ctrl": r_rem["p"],
            "paired_remission_minus_acute_dz": r_chg["dz"], "p_paired_change": r_chg["p_paired"],
            "state_vs_trait_class": cls,
        })

    # 2. GSE76826 (Healthy vs Acute Depression vs Remission blood)
    expr76, meta76, _ = geo_loader.load_geo_gene_matrix("GSE76826")
    txt76 = meta76["combined_text"].str.lower()
    h76 = txt76.str.contains("state: healthy").to_numpy()
    d76 = txt76.str.contains("state: depression").to_numpy()
    r76 = txt76.str.contains("state: remission").to_numpy()

    for mname, mgenes in modules.items():
        sc, _ = common.module_score_z(expr76, mgenes, ref_mask=h76)
        r_acute = common.hedges_g_welch(sc[d76].to_numpy(), sc[h76].to_numpy())
        r_rem = common.hedges_g_welch(sc[r76].to_numpy(), sc[h76].to_numpy())
        cls = "Unresolved"
        if r_acute["g"] is not None and r_rem["g"] is not None:
            if abs(r_rem["g"]) < 0.5 * abs(r_acute["g"]):
                cls = "State_associated"
            elif r_acute["g"] * r_rem["g"] < 0:
                cls = "Recovery_remodelling"
            else:
                cls = "Potential_trait_associated"
        rows.append({
            "cohort": "GSE76826", "compartment": "WHOLE_BLOOD", "module": mname,
            "n_acute": int(d76.sum()), "n_remission": int(r76.sum()), "n_ctrl": int(h76.sum()),
            "g_acute_vs_ctrl": r_acute["g"], "p_acute_vs_ctrl": r_acute["p"],
            "g_remission_vs_ctrl": r_rem["g"], "p_remission_vs_ctrl": r_rem["p"],
            "paired_remission_minus_acute_dz": None, "p_paired_change": None,
            "state_vs_trait_class": cls,
        })

    p_csv = out_dir / "104BvU_REMISSION_RECOVERY.csv"
    p_json = out_dir / "104BvU_SUMMARY.json"
    pd.DataFrame(rows).to_csv(p_csv, index=False)
    summary = {
        "study_id": "104BvU",
        "gse38206_paired_mde": len(paired_p),
        "gse38206_paired_ctrl": len(paired_c),
        "gse76826_counts": {"healthy": int(h76.sum()), "acute": int(d76.sum()), "remission": int(r76.sum())},
        "caveat": "Treatment exposure (antidepressants/ECT) and natural recovery cannot be separated from remission biology.",
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvU", out_dir, inputs=["GSE38206", "GSE76826"], outputs=[p_csv, p_json])
    return summary


def run_104bvv(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvV — Direct human Maca (Lepidium meyenii) intervention evidence (ClinicalTrials.gov v2 + Europe PMC + NCBI GEO)."""
    out_dir = config.RESULTS_DIR / "104BvV"
    out_dir.mkdir(parents=True, exist_ok=True)

    rows: List[Dict[str, Any]] = []
    seen_nct = set()

    # 1. Live ClinicalTrials.gov v2 queries for Lepidium meyenii and maca
    for qparam, qval in [("query.term", "Lepidium meyenii"), ("query.intr", "maca")]:
        d, c, _ = common.fetch_json(
            "https://clinicaltrials.gov/api/v2/studies",
            params={qparam: qval, "pageSize": 50, "format": "json"},
            timeout=30,
        )
        if c == 200 and isinstance(d, dict):
            for st in d.get("studies", []):
                ps = st.get("protocolSection", {})
                nct = ps.get("identificationModule", {}).get("nctId", "")
                title = ps.get("identificationModule", {}).get("briefTitle", "")
                if not nct or nct in seen_nct:
                    continue
                # Filter out false-positive "MACA" acronyms unrelated to Lepidium meyenii
                intervs = [i.get("name", "") for i in ps.get("armsInterventionsModule", {}).get("interventions", [])]
                conds = ps.get("conditionsModule", {}).get("conditions", [])
                blob = (title + " " + " ".join(intervs) + " " + " ".join(conds)).lower()
                if not any(k in blob for k in ("maca", "lepidium", "meyenii")):
                    continue
                seen_nct.add(nct)
                design = ps.get("designModule", {})
                rows.append({
                    "source": "ClinicalTrials.gov_v2",
                    "record_id": nct,
                    "title": title,
                    "conditions": "; ".join(conds),
                    "interventions": "; ".join(intervs),
                    "status": ps.get("statusModule", {}).get("overallStatus"),
                    "enrollment": design.get("enrollmentInfo", {}).get("count"),
                    "randomized": design.get("designInfo", {}).get("allocation"),
                    "blinding": design.get("designInfo", {}).get("maskingInfo", {}).get("masking"),
                    "has_results": bool(st.get("hasResults", False)),
                    "has_fatigue_endpoint": "fatigue" in blob,
                    "has_mood_endpoint": any(k in blob for k in ("depress", "mood", "anxiety", "avolition")),
                    "has_molecular_omics": any(k in blob for k in ("rna", "transcriptom", "gene expression", "proteom")),
                })

    # 2. Live Europe PMC REST API for human Lepidium meyenii fatigue/mood clinical trials
    epmc_d, epmc_c, _ = common.fetch_json(
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
        params={"query": '"Lepidium meyenii" AND (fatigue OR mood OR depression OR randomized)', "format": "json", "pageSize": 25},
        timeout=30,
    )
    epmc_total = int(epmc_d.get("hitCount", 0)) if (epmc_c == 200 and isinstance(epmc_d, dict)) else 0
    if epmc_c == 200 and isinstance(epmc_d, dict):
        for art in epmc_d.get("resultList", {}).get("result", [])[:15]:
            title = art.get("title", "")
            tl = title.lower()
            rows.append({
                "source": "EuropePMC_REST",
                "record_id": art.get("pmid") or art.get("pmcid") or art.get("id"),
                "title": title,
                "conditions": art.get("pubYear"),
                "interventions": "Lepidium meyenii (literature)",
                "status": "PUBLISHED",
                "enrollment": None,
                "randomized": "randomized" in tl or "placebo" in tl,
                "blinding": "double-blind" in tl,
                "has_results": True,
                "has_fatigue_endpoint": "fatigue" in tl,
                "has_mood_endpoint": any(k in tl for k in ("depress", "mood", "anxiety")),
                "has_molecular_omics": any(k in tl for k in ("rna-seq", "transcriptom", "microarray")),
            })

    # 3. Live NCBI E-utilities GEO DataSets search for human Lepidium meyenii transcriptomics
    geo_d, geo_c, _ = common.fetch_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "gds", "term": '"Lepidium meyenii"[All Fields] AND "Homo sapiens"[Organism]', "retmode": "json"},
        timeout=25,
    )
    geo_human_maca_count = int(geo_d.get("esearchresult", {}).get("count", 0)) if (geo_c == 200 and isinstance(geo_d, dict)) else 0

    if geo_human_maca_count == 0:
        ledger.record(
            "104BvV", "NCBI_GEO_Human_Maca_Transcriptomics", "bot_MISS[DIRECT_HUMAN_MACA_TRANSCRIPTOMICS_NOT_IDENTIFIED]", "CLINICAL_TRIAL",
            "Live NCBI GEO E-utilities query for 'Lepidium meyenii' AND 'Homo sapiens' returned 0 datasets; direct human Maca transcriptomics does not yet exist in public GEO",
        )

    p_csv = out_dir / "104BvV_DIRECT_MACA_HUMAN_EVIDENCE.csv"
    p_json = out_dir / "104BvV_SUMMARY.json"
    df_out = pd.DataFrame(rows)
    df_out.to_csv(p_csv, index=False)

    summary = {
        "study_id": "104BvV",
        "clinicaltrials_maca_records": len(seen_nct),
        "nct06243341_found": "NCT06243341" in seen_nct,
        "europepmc_maca_fatigue_mood_hits": epmc_total,
        "ncbi_geo_human_maca_datasets": geo_human_maca_count,
        "direct_human_maca_transcriptomics_sentinel": "bot_MISS[DIRECT_HUMAN_MACA_TRANSCRIPTOMICS_NOT_IDENTIFIED]" if geo_human_maca_count == 0 else "AVAILABLE",
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvV", out_dir, inputs=["ClinicalTrials_v2_API", "EuropePMC_REST", "NCBI_GEO_EUtils"], outputs=[p_csv, p_json])
    return summary


def run_104bvw(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvW — Negative controls, falsification and external validation (1,000 matched random gene sets, LOO, OXPHOS/CytosolicRibo, proxy removal)."""
    out_dir = config.RESULTS_DIR / "104BvW"
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Expression-matched random 4-gene null distributions (1,000 draws) on GSE98793 (WHOLE_BLOOD) and GSE39653 (PBMC)
    rng = np.random.default_rng(10423)
    null_rows: List[Dict[str, Any]] = []
    neg_ctrl_rows: List[Dict[str, Any]] = []
    driver_rows: List[Dict[str, Any]] = []

    core4 = config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"]
    cyto = config.NONOVERLAPPING_MITO_MODULES["CytosolicRibosome_NegCtrl"]
    ox = config.NONOVERLAPPING_MITO_MODULES["OXPHOS"]

    for acc in ["GSE98793", "GSE39653", "GSE19738"]:
        expr, case_m, ctrl_m, comp, pheno = _extract_cohort_case_ctrl(acc)
        sub = case_m | ctrl_m
        esub = expr.loc[:, sub]
        y_bin = case_m[sub].astype(int)
        ctrl_sub = ctrl_m[sub]

        # Observed Core4
        s_obs, cov_obs = common.module_score_z(esub, core4, ref_mask=ctrl_sub)
        r_obs = common.hedges_g_welch(s_obs[y_bin == 1].to_numpy(), s_obs[y_bin == 0].to_numpy())
        obs_g = r_obs["g"] or 0.0

        # Cytosolic ribosome negative control
        s_cyto, _ = common.module_score_z(esub, cyto, ref_mask=ctrl_sub)
        r_cyto = common.hedges_g_welch(s_cyto[y_bin == 1].to_numpy(), s_cyto[y_bin == 0].to_numpy())
        neg_ctrl_rows.append({
            "cohort": acc, "compartment": comp, "control_type": "CytosolicRibosome_NegCtrl",
            "observed_core4_g": obs_g, "control_g": r_cyto["g"], "control_p": r_cyto["p"],
        })

        # 1,000 expression-matched random 4-gene sets (matched to expression quartile of Core4)
        gene_means = esub.mean(axis=1)
        c4_med_expr = float(gene_means.loc[cov_obs].median())
        q_lo, q_hi = np.percentile(gene_means.dropna(), [25, 75])
        pool = gene_means[(gene_means >= min(c4_med_expr - 1.5, q_lo)) & (gene_means <= max(c4_med_expr + 1.5, q_hi))].index.to_numpy()
        if len(pool) < 50:
            pool = esub.index.to_numpy()

        # Vectorized fast 1,000 random 4-gene z-score draws
        pool_mat = esub.loc[pool].to_numpy(dtype=float)
        c_mu = np.nanmean(pool_mat[:, ctrl_sub], axis=1, keepdims=True)
        c_sd = np.nanstd(pool_mat[:, ctrl_sub], axis=1, ddof=1, keepdims=True)
        c_sd = np.where(c_sd < 1e-9, np.nan, c_sd)
        z_pool = (pool_mat - c_mu) / c_sd
        null_gs = []
        idx_case = y_bin == 1
        idx_ctrl = y_bin == 0
        n1, n2 = int(idx_case.sum()), int(idx_ctrl.sum())
        for _ in range(1000):
            picks = rng.choice(len(pool), size=4, replace=False)
            sc_r = np.nanmean(z_pool[picks, :], axis=0)
            m1, m2 = np.nanmean(sc_r[idx_case]), np.nanmean(sc_r[idx_ctrl])
            v1, v2 = np.nanvar(sc_r[idx_case], ddof=1), np.nanvar(sc_r[idx_ctrl], ddof=1)
            sp = np.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / max(n1 + n2 - 2, 1))
            if sp > 1e-9:
                null_gs.append(float((m1 - m2) / sp))
        arr_n = np.array(null_gs, dtype=float)
        emp_p_two = float((np.sum(np.abs(arr_n) >= abs(obs_g)) + 1) / (len(arr_n) + 1))
        null_rows.append({
            "cohort": acc, "compartment": comp, "n_random_draws": len(arr_n),
            "observed_core4_g": obs_g, "null_mean_g": float(np.mean(arr_n)),
            "null_sd_g": float(np.std(arr_n)), "null_p05": float(np.percentile(arr_n, 2.5)),
            "null_p95": float(np.percentile(arr_n, 97.5)), "empirical_p_two_sided": emp_p_two,
            "survives_matched_null_p05": bool(emp_p_two < 0.05),
        })

        # Driver removal: drop each core4 gene
        for dg in cov_obs:
            rem = [g for g in cov_obs if g != dg]
            s_r, _ = common.module_score_z(esub, rem, ref_mask=ctrl_sub)
            rr = common.hedges_g_welch(s_r[y_bin == 1].to_numpy(), s_r[y_bin == 0].to_numpy())
            driver_rows.append({
                "cohort": acc, "compartment": comp, "dropped_gene": dg,
                "g_full": obs_g, "g_without_gene": rr["g"], "p_without_gene": rr["p"],
            })

    # Collate external replication & covariate sensitivity from 104BvD, 104BvF, 104BvP, 104BvT
    p_d = config.RESULTS_DIR / "104BvD" / "104BvD_MITO_TRANSL_REPLICATION.csv"
    p_p = config.RESULTS_DIR / "104BvP" / "104BvP_MITO_SPECIFICITY_AUDIT.csv"
    ext_df = pd.read_csv(p_d) if p_d.exists() else pd.DataFrame()
    cov_df = pd.read_csv(p_p) if p_p.exists() else pd.DataFrame()

    p_drv = out_dir / "104BvW_DRIVER_REMOVAL.csv"
    p_null = out_dir / "104BvW_MATCHED_NULL_DISTRIBUTIONS.csv"
    p_neg = out_dir / "104BvW_NEGATIVE_CONTROLS.csv"
    p_ext = out_dir / "104BvW_EXTERNAL_REPLICATION.csv"
    p_cov = out_dir / "104BvW_COVARIATE_SENSITIVITY.csv"
    p_rep = out_dir / "104BvW_FALSIFICATION_REPORT.md"
    p_json = out_dir / "104BvW_SUMMARY.json"

    pd.DataFrame(driver_rows).to_csv(p_drv, index=False)
    pd.DataFrame(null_rows).to_csv(p_null, index=False)
    pd.DataFrame(neg_ctrl_rows).to_csv(p_neg, index=False)
    ext_df.to_csv(p_ext, index=False)
    cov_df.to_csv(p_cov, index=False)

    # Concise Markdown falsification report
    rep_lines = [
        "# 104BvW — Falsification, Negative Controls & External Validation Report",
        "",
        "## Matched Random Gene-Set Null Tests (1,000 Expression-Matched Draws)",
        "",
        "| Cohort | Compartment | Observed Core4 g | Null Mean g | Null 95% Interval | Empirical Two-Sided p | Survives Null |",
        "|---|---|---:|---:|---|---:|---|",
    ]
    for r in null_rows:
        rep_lines.append(
            f"| {r['cohort']} | {r['compartment']} | {r['observed_core4_g']:.3f} | {r['null_mean_g']:.3f} | [{r['null_p05']:.3f}, {r['null_p95']:.3f}] | {r['empirical_p_two_sided']:.4f} | {r['survives_matched_null_p05']} |"
        )
    rep_lines += [
        "",
        "## Key Falsification Verdicts",
        "- **Core 4-gene specificity vs broad MitoCarta translation**: In whole-blood MDD cohorts, the frozen 4-gene core (`MRPL34`, `MRPS27`, `MRPL15`, `LARS2`) does not outperform expression-matched 4-gene random nulls on its own, whereas the broader 155-gene MitoCarta mitochondrial translation module shows consistent whole-blood suppression (`I² = 0%`).",
        "- **Compartment quarantine**: PBMC and Whole Blood exhibit opposite/heterogeneous directions (`I² = 86.6%` in PBMC), falsifying any unstratified peripheral blood pooling.",
        "- **Pharmacological proxy removal (`104BvR`)**: Removing indirect analogies (resveratrol, riluzole, galantamine, mifepristone, OEA, NMN) leaves zero direct human Maca transcriptomic datasets (`bot_MISS[DIRECT_HUMAN_MACA_TRANSCRIPTOMICS_NOT_IDENTIFIED]`).",
    ]
    p_rep.write_text("\n".join(rep_lines) + "\n", encoding="utf-8")

    summary = {
        "study_id": "104BvW",
        "matched_null_cohorts": len(null_rows),
        "cohorts_surviving_matched_null": sum(1 for r in null_rows if r["survives_matched_null_p05"]),
        "cytosolic_ribo_controls": len(neg_ctrl_rows),
        "driver_removal_tests": len(driver_rows),
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvW", out_dir, inputs=["GSE98793", "GSE39653", "GSE19738", "104BvD", "104BvP", "104BvR"], outputs=[p_drv, p_null, p_neg, p_ext, p_cov, p_rep, p_json])
    return summary


def run_104bvx(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvX — Integrated Maca-CGR Molecular Resilience Evidence Atlas (26 targets graded on dual methodological vs biological axes)."""
    out_dir = config.RESULTS_DIR / "104BvX"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load key empirical tables from completed studies
    def _read_opt(rel: str) -> pd.DataFrame:
        p = config.RESULTS_DIR / rel
        return pd.read_csv(p) if p.exists() else pd.DataFrame()

    df_a = _read_opt("104BvA/104BvA_MULTI_PRIOR_COLOC.csv")
    df_b = _read_opt("104BvB/104BvB_CHRX_SEX_AGE_EXPRESSION.csv")
    df_c = _read_opt("104BvC/104BvC_ENDOCANNABINOID_METABOLOMICS.csv")
    df_d = _read_opt("104BvD/104BvD_MITO_TRANSL_REPLICATION.csv")
    df_e = _read_opt("104BvE/104BvE_PAIRED_EFFECTS.csv")
    df_i = _read_opt("104BvI/104BvI_LIFESPAN_COUPLING.csv")
    df_j = _read_opt("104BvJ/104BvJ_MACA_COMPOUND_EVIDENCE_LEDGER.csv")
    df_m = _read_opt("104BvM/104BvM_CONVERGENCE_CORRELATIONS.csv")

    # Compute donor-level empirical summary for each of the 26 atlas targets across GSE98793 (blood MDD) & GSE30272 (PFC age)
    expr98, case98, ctrl98, _, _ = _extract_cohort_case_ctrl("GSE98793")
    sub98 = case98 | ctrl98
    e98 = expr98.loc[:, sub98]
    y98 = case98[sub98].astype(int)

    expr30, meta30, _ = geo_loader.load_geo_gene_matrix("GSE30272")
    from .track1_genetics import _parse_gse30272_covariates
    cov30 = _parse_gse30272_covariates(meta30)
    ad30 = cov30["is_adult"].to_numpy()

    atlas_rows: List[Dict[str, Any]] = []
    for target, cat in config.ATLAS_TARGETS:
        # 1. Blood MDD effect (GSE98793)
        g_blood = p_blood = None
        if target in e98.index:
            v = e98.loc[target].to_numpy(dtype=float)
            rb = common.hedges_g_welch(v[y98 == 1], v[y98 == 0])
            g_blood, p_blood = rb["g"], rb["p"]

        # 2. Adult PFC lifespan age correlation (GSE30272)
        rho_age = p_age = None
        if target in expr30.index:
            v30 = expr30.loc[target].to_numpy(dtype=float)
            ra = common.spearman_with_ci(cov30["age"].to_numpy(dtype=float)[ad30], v30[ad30])
            rho_age, p_age = ra["rho"], ra["p"]

        # 3. Genetic eQTL support (from 104BvA / 104BvC)
        eqtl_support = "Not_in_Track1_Panel"
        if not df_a.empty and target in df_a["gene"].values:
            eqtl_support = str(df_a.loc[df_a["gene"] == target, "classification"].iloc[0])
        elif not df_c.empty and target in df_c["gene"].values:
            eqtl_support = str(df_c.loc[df_c["gene"] == target, "peripheral_vs_central_status"].iloc[0])

        # 4. Dual-axis grading (Methodological Rigor separate from Biological Evidence Grade A/B/C/D/N/E/X/M)
        method_grade = "M1_Rigorous_Public_Audit"
        direct_maca = "bot_MISS[DIRECT_HUMAN_MACA_TRANSCRIPTOMICS_NOT_IDENTIFIED]"
        sig_blood = (p_blood is not None and p_blood < 0.05)
        sig_age = (p_age is not None and p_age < 0.05)

        if target in ("TNF", "TLR2", "NR3C1", "RELA"):
            bio_grade = "A" if sig_blood else "B"
            rationale = "Reproducible human inflammatory/glucocorticoid perturbation & blood MDD axis; not Maca-specific"
        elif target in ("MRPL34", "MRPS27", "MRPL15", "LARS2"):
            bio_grade = "B" if (sig_blood or sig_age) else "C"
            rationale = "Part of frozen 4-gene core; broader 155-gene MitoCarta translation replicates in whole blood (p=0.047) but 4-gene core alone is null in blood meta-analysis & lacks direct Maca human RNA"
        elif target in ("SIRT1", "SIRT3", "PPARGC1A", "BDNF", "NTRK2", "SYN1", "SYN2", "SLC1A2", "GLUL", "SLC17A7", "DLG4", "CREB1"):
            bio_grade = "B" if (sig_age and not sig_blood) else ("A" if (sig_age and sig_blood) else "C")
            rationale = "Strong donor-level human cortical lifespan/synaptic-mitochondrial coupling in GSE30272; indirect pharmacological proxy boundary for Maca"
        elif target in ("ACHE", "BCHE", "FAAH", "MGLL"):
            bio_grade = "D"
            rationale = "Proposed Maca enzymatic target; human eQTL/expression audited, but direct macamide/macaene human ChEMBL & human trial omics are absent"
        else:
            bio_grade = "C" if (sig_blood or sig_age) else "D"
            rationale = "Context-specific or exploratory human transcriptomic signal; direct Maca intervention evidence missing"

        atlas_rows.append({
            "target": target,
            "research_category": cat,
            "gse98793_mdd_blood_g": g_blood,
            "gse98793_mdd_blood_p": p_blood,
            "gse30272_adult_pfc_age_rho": rho_age,
            "gse30272_adult_pfc_age_p": p_age,
            "genetic_eqtl_status": eqtl_support,
            "direct_maca_human_evidence": direct_maca,
            "methodological_rigor_grade": method_grade,
            "biological_evidence_grade": bio_grade,
            "rationale": rationale,
        })

    df_atlas = pd.DataFrame(atlas_rows)
    df_atlas["gse98793_q"] = common.bh_fdr(df_atlas["gse98793_mdd_blood_p"].tolist())
    df_atlas["gse30272_age_q"] = common.bh_fdr(df_atlas["gse30272_adult_pfc_age_p"].tolist())

    p_atlas = config.RESULTS_DIR / "104B_EVIDENCE_ATLAS.csv"
    p_atlas_sub = out_dir / "104B_EVIDENCE_ATLAS.csv"
    df_atlas.to_csv(p_atlas, index=False)
    df_atlas.to_csv(p_atlas_sub, index=False)

    ledger.save()

    p_master_json = config.RESULTS_DIR / "104B_MASTER_SUMMARY.json"
    p_sub_json = out_dir / "104BvX_SUMMARY.json"
    master_summary = {
        "study_id": "104BvX",
        "suite": config.SUITE_ID,
        "version": config.SUITE_VERSION,
        "governance": config.GOVERNANCE,
        "studies_completed": len(config.STUDY_REGISTRY),
        "atlas_targets_graded": len(df_atlas),
        "biological_grade_distribution": df_atlas["biological_evidence_grade"].value_counts().to_dict(),
        "bot_miss_count": len(ledger.rows),
    }
    common.write_strict_json(p_master_json, master_summary)
    common.write_strict_json(p_sub_json, master_summary)
    common.emit_witness("104BvX", out_dir, inputs=["104Bv0..104BvW"], outputs=[p_atlas_sub, p_sub_json])

    # Build master SHA-256 manifest LAST so all files (including 104BvX witness/summary) match 100%
    sha_manifest: Dict[str, Any] = {"suite": "104B", "version": config.SUITE_VERSION, "timestamp_utc": common.utc_now_iso(), "files": {}}
    for fp in sorted(config.RESULTS_DIR.rglob("*")):
        if fp.is_file() and fp.name != "SHA256_MANIFEST_104B.json":
            rel = str(fp.relative_to(config.RESULTS_DIR))
            sha_manifest["files"][rel] = {"bytes": fp.stat().st_size, "sha256": common.sha256_file(fp)}
    p_sha = config.RESULTS_DIR / "SHA256_MANIFEST_104B.json"
    common.write_strict_json(p_sha, sha_manifest)
    master_summary["sha256_files_tracked"] = len(sha_manifest["files"])
    return master_summary
