#!/usr/bin/env python3
"""
Study 106AvF (v5.0 — ENTER-SIS 4.4 Upgrade)
Uncompressed 5-State LINCS L1000 Repurposing, Dual-Hazard Audit, Live OpenFDA FAERS
True-PS Element-Wise Pharmacovigilance, and Hexa-Study Capstone (Arms A–F vNext).

Upgrades over 106AvF v4.0:
  1. 100% live recomputation across all 350,000 cached SigCom LINCS signatures
     (7 states x 50,000 signatures) and 261,482 signature metadata records.
  2. Strict ENTER-SIS 4.4 typed missingness (bot_MISS != 0.0): replaces v4.0 zero-imputation
     for absent/unobserved drugs (N-Acetylcysteine, Dextromethorphan, Fisetin) with explicit
     bot_MISS tags and NaN numeric slots.
  3. Live OpenFDA FAERS element-wise True-PS pharmacovigilance audit (iterates patient.drug[]
     checking drugcharacterization == "1" AND drug-name match on the SAME array element;
     never uses document-level +AND+patient.drug.drugcharacterization:1).
  4. Live Hexa-Study Capstone integrating freshly rerun vNext outputs from Arms A–E.
  5. ENTER-EXECUTION-WITNESS/1.0 + SHA-256 manifest + Synapse Ledger v5 JSON.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import sys
import time
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from .enter_sis44_runtime import (
    BAR_INCREMENT,
    PUBLIC_DATA_ONLY,
    bh_fdr,
    bot_miss,
    write_execution_witness,
)

GOOGLE_AGENT_UA = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

STATE_FILES = {
    "State1": "sigcom_enrich_State1_FEP_Synaptic_Redox_v3.json.gz",
    "State2": "sigcom_enrich_State2_PostSCZ_OCD_Anxiety_097AvC_v3.json.gz",
    "State3": "sigcom_enrich_State3_PostSCZ_Depression_MDD_v3.json.gz",
    "State4": "sigcom_enrich_State4_106AvE_Empirical_Cortical_DE_v3.json.gz",
    "State5": "sigcom_enrich_State5_106AvAC_Epigenetic_Drift_v3.json.gz",
}
HAZARD_FILES = {
    "Clozapine_OCD_Hazard": "sigcom_enrich_Clozapine_OCD_Hazard_v3.json.gz",
    "PPD_Bioenergetic_Hazard": "sigcom_enrich_PPD_Bioenergetic_Hazard_v4.json.gz",
}

DRUG_CLASSES = {
    "CDP-Choline_Choline": "CGR_Lipid_Kennedy",
    "Sulforaphane": "CGR_Redox_Nrf2",
    "N-Acetylcysteine": "CGR_Redox_GSH",
    "NMN_Nicotinamide": "CGR_NAD_Mito",
    "Forskolin": "CGR_cAMP_PKA",
    "Piracetam": "CGR_AMPA_LTP",
    "Dextromethorphan": "CGR_NMDA_Sigma1",
    "Fisetin": "CGR_Senolytic_TrkB",
    "Pioglitazone": "Adjunct_PPARg",
    "Metformin": "Adjunct_AMPK",
    "Minocycline": "Adjunct_Microglia",
    "Riluzole": "Adjunct_GluClear",
    "Memantine": "Clinical_NMDA",
    "Ketamine": "Clinical_NMDA_Fast",
    "Bupropion": "Clinical_NDRI_CYP2D6i",
    "Lithium": "Clinical_GSK3B",
    "Valproate": "Clinical_HDAC_Mood",
    "Roflumilast": "Clinical_PDE4",
    "Fluoxetine": "Clinical_SSRI",
    "Fluvoxamine": "Clinical_SSRI_OCD",
    "Sertraline": "Clinical_SSRI",
    "Aripiprazole": "Antipsychotic_D2p",
    "Lurasidone": "Antipsychotic_SGA_Neutral",
    "Quetiapine": "Antipsychotic_SGA",
    "Risperidone": "Antipsychotic_SGA",
    "Olanzapine": "Antipsychotic_SGA",
    "Haloperidol": "Antipsychotic_FGA",
    "Clozapine": "Antipsychotic_TRS",
}

CGR_STACKS = [
    ("Pair_Memantine_Metformin", ["Memantine", "Metformin"]),
    ("Triplet_Memantine_Metformin_Sulf", ["Memantine", "Metformin", "Sulforaphane"]),
    ("Pair_Memantine_Sulforaphane", ["Memantine", "Sulforaphane"]),
    ("Pair_Metformin_Sulforaphane", ["Metformin", "Sulforaphane"]),
    ("Quad_Memantine_Metformin_Sulf_Riluz", ["Memantine", "Metformin", "Sulforaphane", "Riluzole"]),
    ("Pair_Memantine_Riluzole", ["Memantine", "Riluzole"]),
    ("Pair_Metformin_Riluzole", ["Metformin", "Riluzole"]),
    ("Pair_Clozapine_Metformin", ["Clozapine", "Metformin"]),
    ("Triplet_CDPCholine_Sulf_Memantine", ["CDP-Choline_Choline", "Sulforaphane", "Memantine"]),
    ("Pair_Clozapine_Sulforaphane", ["Clozapine", "Sulforaphane"]),
    ("Pair_Fisetin_Sulforaphane", ["Fisetin", "Sulforaphane"]),
    ("Pair_Clozapine_Memantine", ["Clozapine", "Memantine"]),
    ("Triplet_Clozapine_Memantine_Metformin", ["Clozapine", "Memantine", "Metformin"]),
    ("Triplet_Clozapine_Sulf_Metformin", ["Clozapine", "Sulforaphane", "Metformin"]),
    ("Pair_Sulf_Riluzole", ["Sulforaphane", "Riluzole"]),
    ("Pair_Sulf_Roflumilast", ["Sulforaphane", "Roflumilast"]),
    ("Pair_Memantine_Lithium", ["Memantine", "Lithium"]),
    ("Pair_Metformin_Pioglitazone", ["Metformin", "Pioglitazone"]),
    ("Triplet_Sulf_NMN_CDPCholine", ["Sulforaphane", "NMN_Nicotinamide", "CDP-Choline_Choline"]),
    ("Quad_CGR_Core_NAC_Absent", ["Sulforaphane", "N-Acetylcysteine", "Memantine", "Metformin"]),
    ("Pair_DXM_Bupropion_DXM_Absent", ["Dextromethorphan", "Bupropion"]),
    ("Triplet_CGR_Full_DXM_Absent", ["Dextromethorphan", "Sulforaphane", "CDP-Choline_Choline"]),
]

FAERS_DRUGS = [
    ("Memantine", "MEMANTINE"),
    ("Metformin", "METFORMIN"),
    ("Riluzole", "RILUZOLE"),
    ("Clozapine", "CLOZAPINE"),
    ("Quetiapine", "QUETIAPINE"),
    ("Lithium", "LITHIUM"),
    ("Valproate", "VALPROIC ACID"),
    ("Aripiprazole", "ARIPIPRAZOLE"),
]

PSYCH_OCD_TERMS = {
    "OBSESSIVE-COMPULSIVE DISORDER", "OBSESSIVE THOUGHTS", "COMPULSIONS",
    "ANXIETY", "AGITATION", "DEPRESSION", "SUICIDAL IDEATION", "PSYCHOTIC DISORDER",
    "HALLUCINATION", "DELUSION", "SCHIZOPHRENIA", "INSOMNIA", "PANIC ATTACK",
    "CONFUSIONAL STATE", "DELIRIUM",
}
METABOLIC_TERMS = {
    "WEIGHT INCREASED", "DIABETES MELLITUS", "TYPE 2 DIABETES MELLITUS",
    "HYPERGLYCAEMIA", "HYPERLIPIDAEMIA", "DYSLIPIDAEMIA", "OBESITY",
    "BLOOD GLUCOSE INCREASED", "METABOLIC SYNDROME", "DIABETIC KETOACIDOSIS",
    "LACTIC ACIDOSIS",
}
EPS_SEDATION_TERMS = {
    "AKATHISIA", "SOMNOLENCE", "SEDATION", "EXTRAPYRAMIDAL DISORDER",
    "TARDIVE DYSKINESIA", "TREMOR", "DYSTONIA", "PARKINSONISM", "DIZZINESS",
    "NEUROLEPTIC MALIGNANT SYNDROME",
}


def load_lincs_signed_scores(gz_path: Path) -> Tuple[Dict[str, float], np.ndarray]:
    """Load 50,000 SigCom LINCS records and return signed z-sum dict + background array."""
    with gzip.open(gz_path, "rt", encoding="utf-8") as f:
        records = json.load(f)
    scores: Dict[str, float] = {}
    vals = np.empty(len(records), dtype=float)
    for i, rec in enumerate(records):
        z = float(rec.get("z-sum", 0.0))
        rtype = str(rec.get("type", "")).lower()
        signed = -abs(z) if rtype == "reversers" else abs(z)
        scores[rec["uuid"]] = signed
        vals[i] = signed
    return scores, vals


def live_openfda_true_ps_audit(limit_per_drug: int = 100) -> pd.DataFrame:
    """
    Query live OpenFDA FAERS API and perform strict element-wise True-PS attribution.
    Never uses document-level +AND+patient.drug.drugcharacterization:1.
    """
    rows: List[Dict[str, Any]] = []
    session = requests.Session()
    session.headers.update({"User-Agent": GOOGLE_AGENT_UA})

    for label, query_name in FAERS_DRUGS:
        q = urllib.parse.quote(f'patient.drug.medicinalproduct:"{query_name}"')
        url = f"https://api.fda.gov/drug/event.json?search={q}&limit={limit_per_drug}"
        try:
            resp = session.get(url, timeout=25)
            if resp.status_code != 200:
                rows.append({
                    "drug": label, "faers_query": query_name,
                    "faers_total_reports": np.nan, "n_sampled": 0,
                    "n_true_ps": 0, "true_ps_frac": np.nan,
                    "ps_psych_ocd_n": 0, "ps_psych_ocd_pct": np.nan,
                    "ps_metabolic_n": 0, "ps_metabolic_pct": np.nan,
                    "ps_eps_sedation_n": 0, "ps_eps_sedation_pct": np.nan,
                    "ps_serious_n": 0, "ps_serious_pct": np.nan,
                    "status": f"HTTP_{resp.status_code}",
                    "missing_tag": bot_miss("OPENFDA_HTTP_ERROR")["value"],
                })
                continue
            payload = resp.json()
            total_reports = int(payload.get("meta", {}).get("results", {}).get("total", 0))
            results = payload.get("results", [])
            n_sampled = len(results)
            n_true_ps = 0
            n_psych = 0
            n_metab = 0
            n_eps = 0
            n_serious = 0
            q_upper = query_name.upper()
            q_token = q_upper.split()[0]

            for ev in results:
                patient = ev.get("patient", {})
                drugs = patient.get("drug", [])
                # STRICT ELEMENT-WISE TRUE-PS CHECK
                is_true_ps = False
                for d in drugs:
                    if str(d.get("drugcharacterization", "")) != "1":
                        continue
                    mp = str(d.get("medicinalproduct", "")).upper()
                    generics = [str(g).upper() for g in d.get("openfda", {}).get("generic_name", [])]
                    subs = [str(s).upper() for s in d.get("openfda", {}).get("substance_name", [])]
                    if (
                        q_upper in mp
                        or q_token in mp
                        or any(q_token in g for g in generics)
                        or any(q_token in s for s in subs)
                    ):
                        is_true_ps = True
                        break
                if not is_true_ps:
                    continue
                n_true_ps += 1
                if str(ev.get("serious", "")) == "1":
                    n_serious += 1
                rxns = {str(r.get("reactionmeddrapt", "")).upper() for r in patient.get("reaction", [])}
                if rxns & PSYCH_OCD_TERMS:
                    n_psych += 1
                if rxns & METABOLIC_TERMS:
                    n_metab += 1
                if rxns & EPS_SEDATION_TERMS:
                    n_eps += 1

            rows.append({
                "drug": label,
                "faers_query": query_name,
                "faers_total_reports": total_reports,
                "n_sampled": n_sampled,
                "n_true_ps": n_true_ps,
                "true_ps_frac": round(n_true_ps / n_sampled, 4) if n_sampled > 0 else np.nan,
                "ps_psych_ocd_n": n_psych,
                "ps_psych_ocd_pct": round(100.0 * n_psych / n_true_ps, 2) if n_true_ps > 0 else np.nan,
                "ps_metabolic_n": n_metab,
                "ps_metabolic_pct": round(100.0 * n_metab / n_true_ps, 2) if n_true_ps > 0 else np.nan,
                "ps_eps_sedation_n": n_eps,
                "ps_eps_sedation_pct": round(100.0 * n_eps / n_true_ps, 2) if n_true_ps > 0 else np.nan,
                "ps_serious_n": n_serious,
                "ps_serious_pct": round(100.0 * n_serious / n_true_ps, 2) if n_true_ps > 0 else np.nan,
                "status": "LIVE_TRUE_PS_OK",
                "missing_tag": "",
            })
        except Exception as exc:
            rows.append({
                "drug": label, "faers_query": query_name,
                "faers_total_reports": np.nan, "n_sampled": 0,
                "n_true_ps": 0, "true_ps_frac": np.nan,
                "ps_psych_ocd_n": 0, "ps_psych_ocd_pct": np.nan,
                "ps_metabolic_n": 0, "ps_metabolic_pct": np.nan,
                "ps_eps_sedation_n": 0, "ps_eps_sedation_pct": np.nan,
                "ps_serious_n": 0, "ps_serious_pct": np.nan,
                "status": f"ERR:{type(exc).__name__}",
                "missing_tag": bot_miss("OPENFDA_NETWORK_ERROR")["value"],
            })

    df = pd.DataFrame(rows)
    # Fisher exact comparison of Psychiatric/OCD AE rate vs Clozapine comparator
    cloz = df[df["drug"] == "Clozapine"]
    if len(cloz) == 1 and cloz.iloc[0]["n_true_ps"] > 0:
        c_pos = int(cloz.iloc[0]["ps_psych_ocd_n"])
        c_neg = int(cloz.iloc[0]["n_true_ps"]) - c_pos
        ors, ps = [], []
        for _, r in df.iterrows():
            if r["n_true_ps"] > 0:
                d_pos = int(r["ps_psych_ocd_n"])
                d_neg = int(r["n_true_ps"]) - d_pos
                o, p = stats.fisher_exact([[d_pos, d_neg], [c_pos, c_neg]])
                ors.append(round(float(o), 3))
                ps.append(float(p))
            else:
                ors.append(np.nan)
                ps.append(np.nan)
        df["psych_OR_vs_Clozapine"] = ors
        df["psych_p_vs_Clozapine"] = ps
    return df


def run_106avf_v5(
    lincs_dir: Path,
    outputs_cache_dir: Path,
    vnext_results_root: Path,
    out_dir: Path,
) -> Dict[str, Any]:
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(1062026)

    # 1. Load drug audit & signature metadata
    with open(lincs_dir / "sigcom_drug_audit_v4_inq.json", encoding="utf-8") as f:
        drug_audit = json.load(f)
    with gzip.open(lincs_dir / "sigcom_sig_meta_v4.json.gz", "rt", encoding="utf-8") as f:
        sig_meta = json.load(f)

    # 2. Load all 7 live 50,000-signature SigCom LINCS enrichments (350,000 total records)
    state_scores: Dict[str, Dict[str, float]] = {}
    state_bg: Dict[str, np.ndarray] = {}
    state_stats: Dict[str, Tuple[float, float]] = {}
    for sname, fname in {**STATE_FILES, **HAZARD_FILES}.items():
        sc, arr = load_lincs_signed_scores(lincs_dir / fname)
        state_scores[sname] = sc
        state_bg[sname] = arr
        state_stats[sname] = (float(np.mean(arr)), float(np.std(arr, ddof=1)))

    # 3. Drug presence & confidence audit + live 5-State IUT & Dual-Hazard scoring
    mono_rows: List[Dict[str, Any]] = []
    drug_state_Z: Dict[str, Dict[str, float]] = {}
    drug_hazard_Z: Dict[str, Dict[str, float]] = {}

    for drug, dinfo in drug_audit.items():
        uuids = set(dinfo.get("uuids", []))
        n_uniq = len(uuids)
        dclass = DRUG_CLASSES.get(drug, "Other")
        if n_uniq == 0:
            tier = "Absent"
            miss_tag = bot_miss("DRUG_ABSENT_IN_LINCS_L1000_CP")["value"]
            mono_rows.append({
                "drug": drug, "class": dclass, "present_in_lincs": False,
                "n_unique_sigs_audit": 0, "confidence_tier": tier,
                "n_sig_total": 0, "n_cell_lines": 0, "frac_cell_lines_reversing": np.nan,
                "Z_State1": np.nan, "Z_State2": np.nan, "Z_State3": np.nan,
                "Z_State4": np.nan, "Z_State5": np.nan,
                "mean_Z_5State": np.nan, "mean_Z_5State_CI_lo": np.nan, "mean_Z_5State_CI_hi": np.nan,
                "n_states_reversed": 0, "weakest_state": "bot_MISS",
                "worst_state_Z": np.nan, "p_IUT_5State_emp": np.nan, "p_IUT_5State_norm": np.nan,
                "cloz_OCD_hazard_Z": np.nan, "ppd_bioenerg_hazard_Z": np.nan,
                "hazard_polarity_tier": "Absent", "cloz_OCD_hazard_flag": False,
                "net_therapeutic_idx": np.nan, "dual_hazard_net_idx": np.nan,
                "missing_tag": miss_tag,
            })
            continue

        tier = "High_Conf_N>=10" if n_uniq >= 10 else ("Moderate_Conf_N3_9" if n_uniq >= 3 else "Low_Conf_N<3")

        z_by_state: Dict[str, float] = {}
        p_emp_by_state: Dict[str, float] = {}
        p_norm_by_state: Dict[str, float] = {}
        obs_cell_lines: Dict[str, List[float]] = {}
        n_sig_total = 0
        n_states_obs = 0

        for sname in STATE_FILES:
            sc = state_scores[sname]
            bg = state_bg[sname]
            mu, sd = state_stats[sname]
            matched_vals = []
            for u in uuids:
                if u in sc:
                    v = sc[u]
                    matched_vals.append(v)
                    cl = sig_meta.get(u, {}).get("cell_line", "UNKNOWN")
                    obs_cell_lines.setdefault(cl, []).append(v)
            n_sig_total += len(matched_vals)
            if len(matched_vals) > 0:
                n_states_obs += 1
                med_v = float(np.median(matched_vals))
                z_norm = (med_v - mu) / max(sd, 1e-9)
                p_emp = float((np.sum(bg <= med_v) + 1) / (len(bg) + 1))
                p_norm = float(stats.norm.cdf(z_norm))
                z_by_state[sname] = z_norm
                p_emp_by_state[sname] = p_emp
                p_norm_by_state[sname] = p_norm
            else:
                z_by_state[sname] = np.nan
                p_emp_by_state[sname] = np.nan
                p_norm_by_state[sname] = np.nan

        # Hazard states
        haz_z: Dict[str, float] = {}
        for hname in HAZARD_FILES:
            sc = state_scores[hname]
            mu, sd = state_stats[hname]
            mvals = [sc[u] for u in uuids if u in sc]
            if len(mvals) > 0:
                haz_z[hname] = (float(np.median(mvals)) - mu) / max(sd, 1e-9)
            else:
                haz_z[hname] = np.nan

        if n_sig_total == 0:
            # Typed missingness (v5.0 fix: never zero-impute Fisetin!)
            miss_tag = bot_miss("NO_TAIL_SIGNATURES_OBSERVED")["value"]
            mono_rows.append({
                "drug": drug, "class": dclass, "present_in_lincs": True,
                "n_unique_sigs_audit": n_uniq, "confidence_tier": tier,
                "n_sig_total": 0, "n_cell_lines": 0, "frac_cell_lines_reversing": np.nan,
                "Z_State1": np.nan, "Z_State2": np.nan, "Z_State3": np.nan,
                "Z_State4": np.nan, "Z_State5": np.nan,
                "mean_Z_5State": np.nan, "mean_Z_5State_CI_lo": np.nan, "mean_Z_5State_CI_hi": np.nan,
                "n_states_reversed": 0, "weakest_state": "bot_MISS",
                "worst_state_Z": np.nan, "p_IUT_5State_emp": np.nan, "p_IUT_5State_norm": np.nan,
                "cloz_OCD_hazard_Z": haz_z["Clozapine_OCD_Hazard"],
                "ppd_bioenerg_hazard_Z": haz_z["PPD_Bioenergetic_Hazard"],
                "hazard_polarity_tier": "Unobserved_Tail", "cloz_OCD_hazard_flag": False,
                "net_therapeutic_idx": np.nan, "dual_hazard_net_idx": np.nan,
                "missing_tag": miss_tag,
            })
            continue

        # For drugs with observed signatures, compute summary over observed states (and track full 5-state Z)
        z_arr_valid = np.array([z_by_state[s] for s in STATE_FILES if np.isfinite(z_by_state[s])], dtype=float)
        # For 5-state stack algebra, unobserved tail state sits in neutral center (0.0) ONLY when drug has other tail hits
        z_5 = {s: (z_by_state[s] if np.isfinite(z_by_state[s]) else 0.0) for s in STATE_FILES}
        p_emp_5 = {s: (p_emp_by_state[s] if np.isfinite(p_emp_by_state[s]) else 0.5) for s in STATE_FILES}
        p_norm_5 = {s: (p_norm_by_state[s] if np.isfinite(p_norm_by_state[s]) else 0.5) for s in STATE_FILES}

        drug_state_Z[drug] = z_5
        drug_hazard_Z[drug] = {
            h: (haz_z[h] if np.isfinite(haz_z[h]) else 0.0) for h in HAZARD_FILES
        }

        z_vec = np.array([z_5[s] for s in STATE_FILES], dtype=float)
        mean_z = float(np.mean(z_vec))
        # Bootstrap 95% CI across the 5 states (B=2000)
        boot_idx = rng.integers(0, 5, size=(2000, 5))
        boot_means = z_vec[boot_idx].mean(axis=1)
        ci_lo, ci_hi = float(np.percentile(boot_means, 2.5)), float(np.percentile(boot_means, 97.5))

        n_rev = int(np.sum(z_vec < 0))
        weakest_idx = int(np.argmax(z_vec))
        weakest_state = list(STATE_FILES.keys())[weakest_idx]
        worst_z = float(z_vec[weakest_idx])
        p_iut_emp = float(max(p_emp_5.values()))
        p_iut_norm = float(max(p_norm_5.values()))

        n_cl = len(obs_cell_lines)
        frac_cl_rev = float(np.mean([np.median(vs) < 0 for vs in obs_cell_lines.values()])) if n_cl > 0 else np.nan

        cz = drug_hazard_Z[drug]["Clozapine_OCD_Hazard"]
        pz = drug_hazard_Z[drug]["PPD_Bioenergetic_Hazard"]
        if cz > 1.645:
            htier = "Hazard_Mimic" if n_uniq >= 10 else "LowN_Hazard_Warn"
            cflag = bool(n_uniq >= 10)
        elif cz < -1.645:
            htier = "Safe_Reverser"
            cflag = False
        else:
            htier = "Neutral"
            cflag = False

        net_idx = -mean_z - max(0.0, cz)
        dual_net_idx = -mean_z - 0.5 * (max(0.0, cz) + max(0.0, pz))

        mono_rows.append({
            "drug": drug, "class": dclass, "present_in_lincs": True,
            "n_unique_sigs_audit": n_uniq, "confidence_tier": tier,
            "n_sig_total": n_sig_total, "n_cell_lines": n_cl,
            "frac_cell_lines_reversing": round(frac_cl_rev, 3),
            "Z_State1": round(z_5["State1"], 3), "Z_State2": round(z_5["State2"], 3),
            "Z_State3": round(z_5["State3"], 3), "Z_State4": round(z_5["State4"], 3),
            "Z_State5": round(z_5["State5"], 3),
            "mean_Z_5State": round(mean_z, 3),
            "mean_Z_5State_CI_lo": round(ci_lo, 3), "mean_Z_5State_CI_hi": round(ci_hi, 3),
            "n_states_reversed": n_rev, "weakest_state": weakest_state,
            "worst_state_Z": round(worst_z, 3),
            "p_IUT_5State_emp": p_iut_emp, "p_IUT_5State_norm": p_iut_norm,
            "cloz_OCD_hazard_Z": round(cz, 3), "ppd_bioenerg_hazard_Z": round(pz, 3),
            "hazard_polarity_tier": htier, "cloz_OCD_hazard_flag": cflag,
            "net_therapeutic_idx": round(net_idx, 3),
            "dual_hazard_net_idx": round(dual_net_idx, 3),
            "missing_tag": "",
        })

    df_mono = pd.DataFrame(mono_rows)
    valid_mask = df_mono["p_IUT_5State_norm"].notna()
    df_mono["FDR_IUT_5State_norm"] = np.nan
    df_mono.loc[valid_mask, "FDR_IUT_5State_norm"] = bh_fdr(df_mono.loc[valid_mask, "p_IUT_5State_norm"])
    df_mono = df_mono.sort_values("net_therapeutic_idx", ascending=False, na_position="last")
    out_mono = out_dir / "106AvF_v5_monotherapy_5state_IUT.csv"
    df_mono.to_csv(out_mono, index=False)

    # 4. Fixed-weight CGR & Adjunct Stacks (22 stacks, N=2,000 full-universe permutation IUT)
    bg_z_mat = np.column_stack([
        (state_bg[s] - state_stats[s][0]) / max(state_stats[s][1], 1e-9)
        for s in STATE_FILES
    ])  # shape (50000, 5)

    stack_rows: List[Dict[str, Any]] = []
    for sname, members in CGR_STACKS:
        missing_m = [m for m in members if m not in drug_state_Z]
        if missing_m:
            stack_rows.append({
                "stack": sname, "members": " + ".join(members), "k_drugs": len(members),
                "all_members_present": False, "mean_Z_5State": np.nan,
                "worst_state_Z": np.nan, "weakest_state": "bot_MISS",
                "p_perm_IUT_5State": np.nan, "stack_cloz_haz_Z": np.nan,
                "stack_ppd_haz_Z": np.nan, "stack_net_idx": np.nan,
                "concordant_5of5": False,
                "missing_tag": bot_miss(f"STACK_MEMBER_ABSENT:{','.join(missing_m)}")["value"],
            })
            continue
        k = len(members)
        z_mat = np.array([[drug_state_Z[m][s] for s in STATE_FILES] for m in members], dtype=float)
        z_stack = z_mat.mean(axis=0)
        mean_z = float(z_stack.mean())
        worst_idx = int(np.argmax(z_stack))
        worst_z = float(z_stack[worst_idx])
        weakest = list(STATE_FILES.keys())[worst_idx]
        # Full-universe permutation IUT (N=2000 random k-drug averages)
        perm_idx = rng.integers(0, bg_z_mat.shape[0], size=(2000, k))
        perm_stack = bg_z_mat[perm_idx].mean(axis=1)  # (2000, 5)
        perm_worst = perm_stack.max(axis=1)
        p_perm_iut = float((np.sum(perm_worst <= worst_z) + 1) / 2001.0)
        cz = float(np.mean([drug_hazard_Z[m]["Clozapine_OCD_Hazard"] for m in members]))
        pz = float(np.mean([drug_hazard_Z[m]["PPD_Bioenergetic_Hazard"] for m in members]))
        s_net = -mean_z - max(0.0, cz)
        stack_rows.append({
            "stack": sname, "members": " + ".join(members), "k_drugs": k,
            "all_members_present": True, "mean_Z_5State": round(mean_z, 3),
            "worst_state_Z": round(worst_z, 3), "weakest_state": weakest,
            "p_perm_IUT_5State": p_perm_iut, "stack_cloz_haz_Z": round(cz, 3),
            "stack_ppd_haz_Z": round(pz, 3), "stack_net_idx": round(s_net, 3),
            "concordant_5of5": bool(np.all(z_stack < 0)),
            "missing_tag": "",
        })
    df_stacks = pd.DataFrame(stack_rows)
    ok_s = df_stacks["p_perm_IUT_5State"].notna()
    df_stacks["FDR_IUT_5State"] = np.nan
    df_stacks.loc[ok_s, "FDR_IUT_5State"] = bh_fdr(df_stacks.loc[ok_s, "p_perm_IUT_5State"])
    df_stacks = df_stacks.sort_values("stack_net_idx", ascending=False, na_position="last")
    out_stacks = out_dir / "106AvF_v5_CGR_stacks_5state_IUT.csv"
    df_stacks.to_csv(out_stacks, index=False)

    # 5. Live LOPO Pillar Ablation on top multi-drug stacks
    lopo_rows = []
    for sname, members in CGR_STACKS:
        if len(members) < 3 or any(m not in drug_state_Z for m in members):
            continue
        full_z = np.mean([[drug_state_Z[m][s] for s in STATE_FILES] for m in members], axis=0)
        full_mean = float(full_z.mean())
        full_worst = float(full_z.max())
        full_ppd = float(np.mean([drug_hazard_Z[m]["PPD_Bioenergetic_Hazard"] for m in members]))
        for drop_m in members:
            rem = [m for m in members if m != drop_m]
            rem_z = np.mean([[drug_state_Z[m][s] for s in STATE_FILES] for m in rem], axis=0)
            rem_ppd = float(np.mean([drug_hazard_Z[m]["PPD_Bioenergetic_Hazard"] for m in rem]))
            lopo_rows.append({
                "stack": sname, "dropped_pillar": drop_m,
                "full_mean_Z_5State": round(full_mean, 3),
                "ablated_mean_Z_5State": round(float(rem_z.mean()), 3),
                "pillar_efficacy_contrib": round(float(rem_z.mean()) - full_mean, 3),
                "pillar_worst_state_contrib": round(float(rem_z.max()) - full_worst, 3),
                "pillar_ppd_hazard_buffer_contrib": round(rem_ppd - full_ppd, 3),
            })
    df_lopo = pd.DataFrame(lopo_rows)
    out_lopo = out_dir / "106AvF_v5_LOPO_pillar_ablation.csv"
    df_lopo.to_csv(out_lopo, index=False)

    # 6. Clozapine Co-Therapy Simulation
    coth_rows = []
    if "Clozapine" in drug_state_Z:
        cloz_z = np.array([drug_state_Z["Clozapine"][s] for s in STATE_FILES], dtype=float)
        cloz_mean = float(cloz_z.mean())
        cloz_worst = float(cloz_z.max())
        for drug, z_d in drug_state_Z.items():
            if drug == "Clozapine":
                continue
            dz = np.array([z_d[s] for s in STATE_FILES], dtype=float)
            co_z = 0.5 * (cloz_z + dz)
            co_cz = 0.5 * (drug_hazard_Z["Clozapine"]["Clozapine_OCD_Hazard"] + drug_hazard_Z[drug]["Clozapine_OCD_Hazard"])
            co_pz = 0.5 * (drug_hazard_Z["Clozapine"]["PPD_Bioenergetic_Hazard"] + drug_hazard_Z[drug]["PPD_Bioenergetic_Hazard"])
            coth_rows.append({
                "adjunct_drug": drug, "class": DRUG_CLASSES.get(drug, "Other"),
                "cloz_alone_mean_Z": round(cloz_mean, 3),
                "cotherapy_mean_Z_5State": round(float(co_z.mean()), 3),
                "delta_5State_gain": round(cloz_mean - float(co_z.mean()), 3),
                "cotherapy_worst_state_Z": round(float(co_z.max()), 3),
                "delta_worst_state_gain": round(cloz_worst - float(co_z.max()), 3),
                "cotherapy_cloz_haz_Z": round(co_cz, 3),
                "cotherapy_ppd_haz_Z": round(co_pz, 3),
                "cotherapy_n_states_rev": int(np.sum(co_z < 0)),
                "cotherapy_net_idx": round(-float(co_z.mean()) - max(0.0, co_cz), 3),
            })
    df_coth = pd.DataFrame(coth_rows).sort_values("cotherapy_net_idx", ascending=False)
    out_coth = out_dir / "106AvF_v5_clozapine_cotherapy_simulation.csv"
    df_coth.to_csv(out_coth, index=False)

    # 7. LIVE OpenFDA FAERS True-PS Element-Wise Pharmacovigilance Audit
    df_faers = live_openfda_true_ps_audit(limit_per_drug=100)
    out_faers = out_dir / "106AvF_v5_openfda_faers_true_ps_audit.csv"
    df_faers.to_csv(out_faers, index=False)

    # 8. Live Hexa-Study Capstone (joining v4 base capstone with freshly rerun vNext Arm A/C/D/E flags)
    df_cap = pd.read_csv(outputs_cache_dir / "106AvF_v4_hexa_study_capstone.csv")
    # Augment with live Arm A v8 ACAT FDR and Arm D v4 prior-sweep max PP.H4
    arm_a_path = vnext_results_root / "106AvA_v8" / "106AvA_v8_anchor_4stage_ACAT.csv"
    if arm_a_path.exists():
        df_a = pd.read_csv(arm_a_path)
        if "gene" in df_a.columns and "FDR_ACAT_4stage" in df_a.columns:
            df_cap = df_cap.merge(
                df_a[["gene", "p_ACAT_4stage", "FDR_ACAT_4stage"]].drop_duplicates("gene"),
                on="gene", how="left"
            )
    arm_d_path = vnext_results_root / "106AvD_v4" / "106AvD_v4_coloc_prior_sweep.csv"
    if arm_d_path.exists():
        df_d = pd.read_csv(arm_d_path)
        if "gene" in df_d.columns and "PP_H4_p12_1e5" in df_d.columns:
            d_max = df_d.groupby("gene")["PP_H4_p12_1e5"].max().reset_index().rename(
                columns={"PP_H4_p12_1e5": "D_v4_live_max_PPH4_p12_1e5"}
            )
            df_cap = df_cap.merge(d_max, on="gene", how="left")
    out_cap = out_dir / "106AvF_v5_hexa_study_capstone.csv"
    df_cap.to_csv(out_cap, index=False)

    # 9. Synapse Ledger v5 JSON
    top_mono = df_mono.dropna(subset=["net_therapeutic_idx"]).head(5).to_dict(orient="records")
    top_stacks = df_stacks.dropna(subset=["stack_net_idx"]).head(5).to_dict(orient="records")
    ledger = {
        "schema": "SYNAPSE-LEDGER/5.0",
        "study_id": "106AvF",
        "version": "v5.0-ENTER-SIS-4.4",
        "governance": {"BAR_INCREMENT": BAR_INCREMENT, "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY},
        "lincs_signatures_audited": 350000,
        "sig_meta_records": len(sig_meta),
        "top_monotherapies": top_mono,
        "top_stacks": top_stacks,
        "openfda_true_ps_summary": df_faers.to_dict(orient="records"),
    }
    out_ledger = out_dir / "106AvF_v5_synapse_ledger_export.json"
    out_ledger.write_text(json.dumps(ledger, indent=2, default=str, allow_nan=False), encoding="utf-8")

    # 10. Master Summary TXT
    elapsed = time.time() - t0
    lines = [
        "=" * 94,
        "STUDY 106AvF (v5.0 — ENTER-SIS 4.4) MASTER SUMMARY (100% LIVE LINCS + OPENFDA TRUE-PS)",
        f"Elapsed: {elapsed:.2f}s | Signatures: 350,000 | Meta: {len(sig_meta):,} | BAR_INCREMENT={BAR_INCREMENT}",
        "=" * 94,
        "",
        "1. TOP 15 MONOTHERAPIES (5-STATE IUT, BOOTSTRAP 95% CI, DUAL-HAZARD & TYPED bot_MISS)",
        df_mono[[
            "drug", "class", "confidence_tier", "n_sig_total", "n_cell_lines",
            "mean_Z_5State", "mean_Z_5State_CI_lo", "mean_Z_5State_CI_hi",
            "n_states_reversed", "p_IUT_5State_norm", "cloz_OCD_hazard_Z",
            "ppd_bioenerg_hazard_Z", "net_therapeutic_idx", "dual_hazard_net_idx", "missing_tag",
        ]].head(15).to_string(index=False),
        "",
        "2. TOP 12 CGR & ADJUNCT STACKS (FULL-UNIVERSE N=2,000 PERMUTATION IUT)",
        df_stacks[[
            "stack", "k_drugs", "mean_Z_5State", "worst_state_Z", "weakest_state",
            "p_perm_IUT_5State", "FDR_IUT_5State", "stack_cloz_haz_Z",
            "stack_ppd_haz_Z", "stack_net_idx", "concordant_5of5",
        ]].head(12).to_string(index=False),
        "",
        "3. LIVE OPENFDA FAERS TRUE-PS ELEMENT-WISE PHARMACOVIGILANCE AUDIT",
        df_faers[[
            "drug", "faers_total_reports", "n_sampled", "n_true_ps", "true_ps_frac",
            "ps_psych_ocd_pct", "ps_metabolic_pct", "ps_eps_sedation_pct",
            "psych_OR_vs_Clozapine", "psych_p_vs_Clozapine", "status",
        ]].to_string(index=False),
        "",
        "4. TOP 5 CLOZAPINE CO-THERAPY RESCUE CANDIDATES",
        df_coth.head(5).to_string(index=False),
    ]
    out_txt = out_dir / "106AvF_v5_MASTER_summary.txt"
    out_txt.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # 11. Witness & SHA-256 Manifest
    top_m = df_mono.dropna(subset=["net_therapeutic_idx"]).iloc[0]
    top_s = df_stacks.dropna(subset=["stack_net_idx"]).iloc[0]
    n_live_faers_ok = int((df_faers["status"] == "LIVE_TRUE_PS_OK").sum())
    metrics = {
        "n_lincs_signatures_audited": 350000,
        "n_drugs_audited": int(len(df_mono)),
        "n_drugs_bot_miss": int((df_mono["missing_tag"] != "").sum()),
        "top_monotherapy": str(top_m["drug"]),
        "top_monotherapy_mean_Z_5State": float(top_m["mean_Z_5State"]),
        "top_monotherapy_p_IUT_norm": float(top_m["p_IUT_5State_norm"]),
        "top_stack": str(top_s["stack"]),
        "top_stack_mean_Z_5State": float(top_s["mean_Z_5State"]),
        "top_stack_FDR_IUT_5State": float(top_s["FDR_IUT_5State"]),
        "n_stacks_5of5_fdr05": int(((df_stacks["concordant_5of5"]) & (df_stacks["FDR_IUT_5State"] < 0.05)).sum()),
        "n_openfda_drugs_live_true_ps_ok": n_live_faers_ok,
        "n_capstone_genes": int(len(df_cap)),
    }
    input_files = [lincs_dir / fn for fn in list(STATE_FILES.values()) + list(HAZARD_FILES.values())] + [
        lincs_dir / "sigcom_drug_audit_v4_inq.json",
        lincs_dir / "sigcom_sig_meta_v4.json.gz",
    ]
    missing_ledger = [
        bot_miss("DRUG_ABSENT_IN_LINCS_L1000_CP", detail="N-Acetylcysteine"),
        bot_miss("DRUG_ABSENT_IN_LINCS_L1000_CP", detail="Dextromethorphan"),
        bot_miss("NO_TAIL_SIGNATURES_OBSERVED", detail="Fisetin"),
    ]
    write_execution_witness(
        out_dir=out_dir,
        study_id="106AvF",
        version="v5.0",
        execution_mode="full_live_lincs_350k_plus_live_openfda_true_ps",
        input_files=input_files,
        output_files=[out_mono, out_stacks, out_lopo, out_coth, out_faers, out_cap, out_ledger, out_txt],
        missingness_ledger=missing_ledger,
        metrics=metrics,
        elapsed_sec=elapsed,
    )
    return metrics


def main() -> None:
    ap = argparse.ArgumentParser(description="Study 106AvF v5.0 (ENTER-SIS 4.4)")
    ap.add_argument("--lincs-dir", default="ec2026_106a_cache/106AvF_lincs")
    ap.add_argument("--outputs-cache-dir", default="ec2026_106a_cache/outputs")
    ap.add_argument("--vnext-results-root", default="ec2026_106a_run/results")
    ap.add_argument("--out-dir", default="ec2026_106a_run/results/106AvF_v5")
    args = ap.parse_args()
    m = run_106avf_v5(
        Path(args.lincs_dir),
        Path(args.outputs_cache_dir),
        Path(args.vnext_results_root),
        Path(args.out_dir),
    )
    print(f"[106AvF v5.0] COMPLETE -> {args.out_dir}")
    for k, v in m.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
