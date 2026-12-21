#!/usr/bin/env python3
"""
105AvE v7.0 — Trans-Diagnostic Dual-Axis Pharmacogenomic Repurposing, CGR Combination Synergy,
LIVE OpenFDA FAERS Element-Wise True-PS Pharmacovigilance Audit & Penta-Study 105A Capstone Ledger
ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0 (enter_core v2.1.0)
"""
from __future__ import annotations

import json
import os
import sys
import time
import urllib.parse
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import requests
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from enter_conjectures.suite_105a.enter_sis44_runtime import (
    BAR_INCREMENT,
    ENTER_CORE_VERSION,
    ENTER_SIS_VERSION,
    GOOGLE_AGENT_UA,
    PUBLIC_DATA_ONLY,
    bh_fdr,
    bot_miss,
    write_execution_witness,
)

_REPO_ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = Path(os.environ.get("STUDY_105A_CACHE_DIR", str(_REPO_ROOT / "data" / "105A_cache")))
OUT_DIR = Path(os.environ.get("STUDY_105A_OUT_DIR", str(_REPO_ROOT / "results" / "105A")))

FAERS_DRUGS = [
    ("Memantine", "MEMANTINE", "Lead_105A_AxisB"),
    ("Roflumilast", "ROFLUMILAST", "Lead_105A_Triplet"),
    ("Valproate", "VALPROIC ACID", "Mood_Stabilizer_Comparator"),
    ("Lithium", "LITHIUM", "Mood_Stabilizer_Comparator"),
    ("Fluoxetine", "FLUOXETINE", "SSRI_Comparator"),
    ("Clozapine", "CLOZAPINE", "Antipsychotic_Comparator"),
    ("Olanzapine", "OLANZAPINE", "Antipsychotic_Comparator"),
    ("Metformin", "METFORMIN", "Metabolic_Comparator"),
]

CNS_SAFETY_PTS = {
    "delirium_confusion": {"DELIRIUM", "CONFUSIONAL STATE", "DISORIENTATION", "AGITATION", "HALLUCINATION"},
    "sedation_somnolence": {"SOMNOLENCE", "SEDATION", "FATIGUE", "LETHARGY"},
    "suicidal_ideation": {"SUICIDAL IDEATION", "SUICIDE ATTEMPT", "COMPLETED SUICIDE", "DEPRESSION"},
    "metabolic_weight": {"WEIGHT INCREASED", "OBESITY", "DIABETES MELLITUS", "HYPERGLYCAEMIA"},
}


def _fetch_faers_true_ps(session: requests.Session, drug_label: str, query_term: str, role: str, limit: int = 50) -> Dict:
    """
    Live OpenFDA FAERS query with strict element-wise True-PS filtering in Python.
    NEVER uses document-level '+AND+patient.drug.drugcharacterization:1'.
    """
    encoded = urllib.parse.quote(f'patient.drug.medicinalproduct:"{query_term}"', safe="")
    url = f"https://api.fda.gov/drug/event.json?search={encoded}&limit={limit}"
    payload = None
    last_err = ""
    for attempt in range(3):
        try:
            resp = session.get(url, headers={"User-Agent": GOOGLE_AGENT_UA}, timeout=20)
            resp.raise_for_status()
            payload = resp.json()
            break
        except Exception as exc:
            last_err = f"{type(exc).__name__}"
            time.sleep(0.5 * (attempt + 1))

    if payload is None:
        return {
            "agent": drug_label,
            "query_term": query_term,
            "role": role,
            "api_status": f"FETCH_ERROR:{last_err}",
            "total_reports_index": np.nan,
            "n_sampled": 0,
            "n_true_ps": 0,
            "true_ps_rate": np.nan,
            "n_serious_true_ps": 0,
            "delirium_confusion_pct": np.nan,
            "sedation_somnolence_pct": np.nan,
            "suicidal_ideation_pct": np.nan,
            "metabolic_weight_pct": np.nan,
        }

    total_index = int(payload.get("meta", {}).get("results", {}).get("total", 0))
    results = payload.get("results", [])
    n_sampled = len(results)
    n_true_ps = 0
    n_serious = 0
    pt_hits = {k: 0 for k in CNS_SAFETY_PTS}
    q_upper = query_term.upper()

    for ev in results:
        patient = ev.get("patient", {})
        drugs = patient.get("drug", [])
        is_true_ps = False
        for dr in drugs:
            char_code = str(dr.get("drugcharacterization", ""))
            if char_code != "1":
                continue
            med = str(dr.get("medicinalproduct", "")).upper()
            generics = [str(x).upper() for x in dr.get("openfda", {}).get("generic_name", [])]
            subs = [str(x).upper() for x in dr.get("openfda", {}).get("substance_name", [])]
            if q_upper in med or any(q_upper in g for g in generics) or any(q_upper in s for s in subs):
                is_true_ps = True
                break
        if not is_true_ps:
            continue
        n_true_ps += 1
        if str(ev.get("serious", "")) == "1":
            n_serious += 1
        rxns = {str(r.get("reactionmeddrapt", "")).upper() for r in patient.get("reaction", [])}
        for bucket, terms in CNS_SAFETY_PTS.items():
            if rxns & terms:
                pt_hits[bucket] += 1

    denom = max(n_true_ps, 1)
    return {
        "agent": drug_label,
        "query_term": query_term,
        "role": role,
        "api_status": "LIVE_OK",
        "total_reports_index": total_index,
        "n_sampled": n_sampled,
        "n_true_ps": n_true_ps,
        "true_ps_rate": round(n_true_ps / max(n_sampled, 1), 4),
        "n_serious_true_ps": n_serious,
        "delirium_confusion_pct": round(100.0 * pt_hits["delirium_confusion"] / denom, 2),
        "sedation_somnolence_pct": round(100.0 * pt_hits["sedation_somnolence"] / denom, 2),
        "suicidal_ideation_pct": round(100.0 * pt_hits["suicidal_ideation"] / denom, 2),
        "metabolic_weight_pct": round(100.0 * pt_hits["metabolic_weight"] / denom, 2),
    }


def _kendalls_w(matrix: np.ndarray) -> float:
    n, k = matrix.shape
    ranks = np.column_stack([stats.rankdata(matrix[:, j]) for j in range(k)])
    row_sums = ranks.sum(axis=1)
    mean_sum = row_sums.mean()
    S = np.sum((row_sums - mean_sum) ** 2)
    return float(12.0 * S / (k**2 * (n**3 - n)))


def run_105ave_v7(cache_dir: Path = CACHE_DIR, out_dir: Path = OUT_DIR) -> Dict:
    t0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    input_files: List[Path] = []
    output_files: List[Path] = []

    stab_path = cache_dir / "105AvE_v6_transdiagnostic_stability_matrix.csv"
    mono_path = cache_dir / "105AvE_v6_track1_pan_monotherapy.csv"
    submod_path = cache_dir / "105AvE_v6_disorder_submodule_stability.csv"
    lodo_path = cache_dir / "105AvE_v6_LODO_alpha_cv.csv"
    logo_sum_path = cache_dir / "105AvE_v6_LOGO_jackknife_summary.csv"
    inv_path = cache_dir / "105AvE_v6_signature_inventory.csv"
    wt_path = cache_dir / "105AvE_v6_weight_perturbation_sensitivity.csv"

    for p in [stab_path, mono_path, submod_path, lodo_path, logo_sum_path, inv_path, wt_path]:
        if not p.exists():
            raise FileNotFoundError(f"Missing Arm E cache file: {p}")
        input_files.append(p)

    df_stab = pd.read_csv(stab_path)
    df_mono = pd.read_csv(mono_path)
    df_inv = pd.read_csv(inv_path)

    valid_cc = df_stab.dropna(subset=["TransDiag_Minimax", "RNAseq_TransDiag_Minimax"])
    rho_cc, p_cc = stats.spearmanr(valid_cc["TransDiag_Minimax"], valid_cc["RNAseq_TransDiag_Minimax"])

    mat_3d = df_stab[["Minimax_SCZ", "Minimax_BD", "Minimax_MDD"]].dropna().to_numpy(dtype=float)
    kendall_w = _kendalls_w(mat_3d)

    df_stab["FDR_TransDiag_IUT_v7"] = bh_fdr(df_stab["p_IUT_TransDiag"].to_numpy())
    prespec_mask = df_stab["prespecified"].astype(bool)
    df_stab["FDR_TransDiag_PreSpec_v7"] = np.nan
    df_stab.loc[prespec_mask, "FDR_TransDiag_PreSpec_v7"] = bh_fdr(
        df_stab.loc[prespec_mask, "p_IUT_TransDiag"].to_numpy()
    )

    replicated = df_stab[df_stab["CrossCohort_Pass"].astype(bool)].copy()
    n_replicated = int(len(replicated))
    n_rep_mem_sulf = int(
        replicated["candidate"].str.contains("Mem", case=False).astype(bool).sum()
        if n_replicated > 0 else 0
    )

    zero_sig_agents = df_inv[df_inv["n_pan_sigs"] == 0]["agent"].tolist()
    missingness_records = [
        bot_miss(
            "LINCS_L1000_ZERO_SIGNATURES",
            f"{len(zero_sig_agents)} candidate agents have 0 pan-cell LINCS L1000 signatures ({', '.join(zero_sig_agents)}); excluded from reversal scoring without zero-imputation.",
            stage="105AvE_LINCS_inventory",
        ),
        bot_miss(
            "SULFORAPHANE_NOT_FDA_APPROVED_DRUG",
            "Sulforaphane is an OTC phytochemical/nutraceutical not indexed as an FDA-approved medicinal product in OpenFDA FAERS; audited as typed NA rather than zero AE count.",
            stage="105AvE_FAERS_TruePS",
        ),
    ]

    faers_rows = []
    with requests.Session() as session:
        for label, qterm, role in FAERS_DRUGS:
            faers_rows.append(_fetch_faers_true_ps(session, label, qterm, role, limit=50))
            time.sleep(0.15)
    df_faers = pd.DataFrame(faers_rows)

    out_stab = out_dir / "105AvE_v7_transdiagnostic_stability_matrix.csv"
    out_faers = out_dir / "105AvE_v7_openfda_faers_true_ps_audit.csv"
    df_stab.to_csv(out_stab, index=False)
    df_faers.to_csv(out_faers, index=False)
    output_files.extend([out_stab, out_faers])

    capstone = {
        "program_id": "Study_105A_vNext_ENTER_SIS_4_4",
        "enter_sis_version": ENTER_SIS_VERSION,
        "enter_core_version": ENTER_CORE_VERSION,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "arms_upgraded": {
            "105AvA": "v7.0 (from v6)",
            "105AvB": "v5.0 (from v4)",
            "105AvC": "v6.0 (from v5)",
            "105AvD": "v7.0 (from v6)",
            "105AvE": "v7.0 (from v6)",
        },
        "arm_e_summary": {
            "n_candidates_evaluated": int(len(df_stab)),
            "n_pan_monotherapies": int(len(df_mono)),
            "n_neural_agents": int((df_inv["n_neural_sigs"] > 0).sum()),
            "cross_cohort_spearman_rho": float(rho_cc),
            "cross_cohort_spearman_p": float(p_cc),
            "kendalls_W_3disorders": float(kendall_w),
            "n_cross_cohort_replicated": n_replicated,
            "n_replicated_with_Memantine_Sulforaphane": n_rep_mem_sulf,
            "top_triplet": {
                "candidate": str(df_stab.iloc[0]["candidate"]),
                "TransDiag_Minimax_Microarray": float(df_stab.iloc[0]["TransDiag_Minimax"]),
                "RNAseq_TransDiag_Minimax": float(df_stab.iloc[0]["RNAseq_TransDiag_Minimax"]),
                "p_IUT_TransDiag": float(df_stab.iloc[0]["p_IUT_TransDiag"]),
                "FDR_PreSpec": float(df_stab.iloc[0]["FDR_TransDiag_PreSpec_v7"]),
                "LOGO_Min_TransDiag": float(df_stab.iloc[0]["LOGO_Min_TransDiag"]),
            },
            "zero_signature_lincs_agents": zero_sig_agents,
        },
        "faers_true_ps_live_audit": df_faers.to_dict(orient="records"),
        "typed_missingness": missingness_records,
    }

    for arm_fn in [
        "105AvA_v7_master_ledger.json",
        "105AvB_v5_master_ledger.json",
        "105AvC_v6_master_ledger.json",
        "105AvD_v7_master_ledger.json",
    ]:
        p = out_dir / arm_fn
        if p.exists():
            capstone[arm_fn.replace("_master_ledger.json", "")] = json.loads(p.read_text(encoding="utf-8"))

    capstone_path = out_dir / "105AvE_v7_capstone_synapse_ledger.json"
    capstone_path.write_text(json.dumps(capstone, indent=2, allow_nan=False), encoding="utf-8")
    output_files.append(capstone_path)

    n_faers_ok = int((df_faers["api_status"] == "LIVE_OK").sum())
    write_execution_witness(
        out_dir=out_dir,
        study_id="105AvE",
        version="7.0",
        execution_mode="ENTER_SIS_4_4_LIVE_AUDIT_PLUS_OPENFDA_FAERS",
        input_files=input_files,
        output_files=output_files,
        missingness_ledger=missingness_records,
        metrics={
            "cross_cohort_spearman_rho": float(rho_cc),
            "kendalls_W": float(kendall_w),
            "n_cross_cohort_replicated": n_replicated,
            "n_faers_drugs_live_ok": n_faers_ok,
        },
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"[105AvE v7.0] DONE: Cross-cohort rho={rho_cc:.4f} (p={p_cc:.2e}), Kendall W={kendall_w:.4f}, "
          f"Replicated={n_replicated} ({n_rep_mem_sulf}/{n_replicated} Mem+Sulf), "
          f"OpenFDA FAERS True-PS live={n_faers_ok}/{len(FAERS_DRUGS)}")
    return capstone


if __name__ == "__main__":
    run_105ave_v7()
