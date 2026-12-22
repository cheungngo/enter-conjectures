"""Study 091JvV — Direct Human Clinical Evidence and Endpoint Audit (ClinicalTrials.gov v2 Paginated API)."""
from __future__ import annotations

import csv
import time
import urllib.parse
from typing import Any

from .config import get_results_dir
from .data_fetch import fetch_json
from .provenance import bot_miss, make_study_envelope, write_strict_json

CT_QUERIES = [
    ("Psilocybin_all", "psilocybin", None),
    ("Psilocin_all", "psilocin", None),
    ("LSD_all", "lysergic acid diethylamide", None),
    ("MDMA_all", "MDMA", None),
    ("Ketamine_all", "ketamine", None),
    ("Esketamine_all", "esketamine", None),
    ("Psilocybin_Depression", "psilocybin", "depression"),
    ("Psilocybin_OCD", "psilocybin", "OCD"),
    ("Psilocybin_OUD", "psilocybin", "opioid use disorder"),
]


def _fetch_ct_paginated(intr: str, cond: str | None = None, max_pages: int = 4) -> tuple[list[dict[str, Any]], bool]:
    """Fetch paginated ClinicalTrials.gov v2 studies with explicit continuation-token tracking."""
    studies: list[dict[str, Any]] = []
    token: str | None = None
    complete = False
    for _ in range(max_pages):
        params = {"query.intr": intr, "pageSize": "1000", "format": "json"}
        if cond:
            params["query.cond"] = cond
        if token:
            params["pageToken"] = token
        url = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(params)
        r = fetch_json(url, timeout=30, retries=1)
        if not r["ok"]:
            break
        d = r["data"]
        studies.extend(d.get("studies", []))
        token = d.get("nextPageToken")
        if not token:
            complete = True
            break
        time.sleep(0.2)
    return studies, complete


def run_091jvv() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvV"
    res_dir.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    detailed_rows = []

    for qlabel, intr, cond in CT_QUERIES:
        studies, pagination_complete = _fetch_ct_paginated(intr, cond, max_pages=4)
        n_total = len(studies)
        n_completed = 0
        n_rct = 0
        n_completed_rct_with_results = 0
        n_has_results = 0
        n_biomarker = 0
        total_enrol = 0

        for st in studies:
            ps = st.get("protocolSection", {})
            ident = ps.get("identificationModule", {})
            status_m = ps.get("statusModule", {})
            design_m = ps.get("designModule", {})
            design_info = design_m.get("designInfo", {})
            enrol_m = design_m.get("enrollmentInfo", {})
            out_m = ps.get("outcomesModule", {})

            status = str(status_m.get("overallStatus", ""))
            alloc = str(design_info.get("allocation", ""))
            masking = str(design_info.get("maskingInfo", {}).get("masking", ""))
            has_res = bool(st.get("hasResults", False))
            enrol = int(enrol_m.get("count", 0) or 0)
            total_enrol += enrol

            is_comp = status == "COMPLETED"
            is_rct = alloc == "RANDOMIZED"
            if is_comp:
                n_completed += 1
            if is_rct:
                n_rct += 1
            if has_res:
                n_has_results += 1
            if is_comp and is_rct and has_res:
                n_completed_rct_with_results += 1

            # Check if primary/secondary outcomes mention molecular/plasticity biomarkers (BDNF, MRI, EEG, RNA, epigen)
            out_txt = " ".join(
                str(o.get("measure", "")) for o in (out_m.get("primaryOutcomes", []) + out_m.get("secondaryOutcomes", []))
            ).lower()
            has_bio = any(k in out_txt for k in ("bdnf", "rna", "epigen", "splic", "neuroplast", "synap", "biomarker"))
            if has_bio:
                n_biomarker += 1

            if qlabel in ("Psilocybin_Depression", "Psilocybin_OCD", "Psilocybin_OUD"):
                tier = (
                    "E2_Completed_Controlled_Posted_Results" if (is_comp and is_rct and has_res)
                    else "E4_Human_Biomarker_Registered" if has_bio
                    else "E8_Registered_No_Posted_Results"
                )
                detailed_rows.append({
                    "query": qlabel,
                    "nct_id": ident.get("nctId", ""),
                    "title": str(ident.get("briefTitle", ""))[:120],
                    "status": status,
                    "phases": ";".join(design_m.get("phases", [])),
                    "allocation": alloc,
                    "masking": masking,
                    "enrollment": enrol,
                    "has_results": has_res,
                    "has_plasticity_biomarker_outcome": has_bio,
                    "evidence_tier": tier,
                })

        summary_rows.append({
            "query": qlabel,
            "intervention": intr,
            "condition": cond or "ALL",
            "n_studies_retrieved": n_total,
            "pagination_complete": pagination_complete,
            "n_completed": n_completed,
            "n_randomized": n_rct,
            "n_with_posted_results": n_has_results,
            "n_completed_rct_with_results_E2": n_completed_rct_with_results,
            "n_with_molecular_biomarker_outcome": n_biomarker,
            "total_enrollment": total_enrol,
        })
        time.sleep(0.15)

    sum_csv = res_dir / "091JvV_clinicaltrials_v2_summary.csv"
    with sum_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    det_csv = res_dir / "091JvV_psilocybin_indication_trials.csv"
    if detailed_rows:
        with det_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(detailed_rows[0].keys()))
            w.writeheader()
            w.writerows(detailed_rows)

    psi_dep = next((r for r in summary_rows if r["query"] == "Psilocybin_Depression"), {})
    psi_ocd = next((r for r in summary_rows if r["query"] == "Psilocybin_OCD"), {})
    psi_oud = next((r for r in summary_rows if r["query"] == "Psilocybin_OUD"), {})
    psi_all = next((r for r in summary_rows if r["query"] == "Psilocybin_all"), {})

    bot_miss_entries = []
    if psi_ocd.get("n_completed_rct_with_results_E2", 0) == 0:
        bot_miss_entries.append({
            "study": "091JvV",
            "resource": "Psilocybin_OCD_E2_posted_results",
            "sentinel": bot_miss("DIRECT_CONTROLLED_HUMAN_OUTCOME_EVIDENCE"),
            "reason": "Zero completed randomized psilocybin OCD trials with publicly posted numerical results on ClinicalTrials.gov v2.",
        })
    if psi_oud.get("n_completed_rct_with_results_E2", 0) == 0:
        bot_miss_entries.append({
            "study": "091JvV",
            "resource": "Psilocybin_OUD_E2_posted_results",
            "sentinel": bot_miss("DIRECT_CONTROLLED_HUMAN_OUTCOME_EVIDENCE"),
            "reason": "Zero completed randomized psilocybin opioid-use-disorder trials with publicly posted numerical results on ClinicalTrials.gov v2.",
        })

    summary = {
        "queries_summary": summary_rows,
        "psilocybin_depression_E2_completed_rct_results": psi_dep.get("n_completed_rct_with_results_E2", 0),
        "psilocybin_ocd_E2_completed_rct_results": psi_ocd.get("n_completed_rct_with_results_E2", 0),
        "psilocybin_oud_E2_completed_rct_results": psi_oud.get("n_completed_rct_with_results_E2", 0),
        "psilocybin_molecular_biomarker_trials": psi_all.get("n_with_molecular_biomarker_outcome", 0),
        "claim_H43_status": "SUPPORTED_CONTEXT_SPECIFIC" if psi_dep.get("n_completed_rct_with_results_E2", 0) >= 1 else "UNDERPOWERED",
        "claim_H44_status": "PROXY_ONLY" if psi_all.get("n_with_molecular_biomarker_outcome", 0) > 0 else "NOT_SUPPORTED",
    }

    env = make_study_envelope(
        study_id="091JvV",
        title="Direct Human Clinical Evidence and Endpoint Audit",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[{"resource": "ClinicalTrials.gov_v2_API", "n_queries": len(CT_QUERIES)}],
        outputs=[
            "results/091J/091JvV/091JvV_results.json",
            "results/091J/091JvV/091JvV_clinicaltrials_v2_summary.csv",
            "results/091J/091JvV/091JvV_psilocybin_indication_trials.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["CTgov_v2_paginated_E1_E8_audit"],
        mechanistic_ceiling="A registered clinical trial is not evidence of efficacy; a completed trial without posted numerical results is not a positive trial.",
    )
    write_strict_json(res_dir / "091JvV_results.json", env)
    return env
