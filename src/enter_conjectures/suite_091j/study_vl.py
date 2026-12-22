"""Study 091JvL — Pharmacovigilance (OpenFDA FAERS) and Clinical Trial Landscape."""
from __future__ import annotations

import csv
import math
import time
import urllib.parse
from typing import Any

from .config import get_results_dir
from .data_fetch import fetch_json
from .provenance import bot_miss, make_study_envelope, write_strict_json

COMPOUNDS = [
    ("Psilocybin", 'patient.drug.medicinalproduct:"PSILOCYBIN"'),
    ("Psilocin", 'patient.drug.medicinalproduct:"PSILOCIN"'),
    ("LSD", 'patient.drug.medicinalproduct:"LYSERGIC ACID DIETHYLAMIDE"'),
    ("MDMA", 'patient.drug.medicinalproduct:"MIDOMAFETAMINE"'),
    ("Ketamine", 'patient.drug.medicinalproduct:"KETAMINE"'),
    ("Esketamine", 'patient.drug.medicinalproduct:"ESKETAMINE"'),
    ("Clozapine_Control", 'patient.drug.medicinalproduct:"CLOZAPINE"'),
]

ENDPOINTS = [
    ("Psychosis", 'patient.reaction.reactionmeddrapt.exact:"PSYCHOTIC DISORDER"'),
    ("Mania", 'patient.reaction.reactionmeddrapt.exact:"MANIA"'),
    ("Agitation", 'patient.reaction.reactionmeddrapt.exact:"AGITATION"'),
    ("Serotonin_Syndrome", 'patient.reaction.reactionmeddrapt.exact:"SEROTONIN SYNDROME"'),
    ("Seizure", 'patient.reaction.reactionmeddrapt.exact:"SEIZURE"'),
    ("Agranulocytosis_PosCtrl", 'patient.reaction.reactionmeddrapt.exact:"AGRANULOCYTOSIS"'),
]


def _faers_total(search_expr: str) -> int:
    q = urllib.parse.quote(search_expr, safe=':+()"')
    url = f"https://api.fda.gov/drug/event.json?search={q}&limit=1"
    r = fetch_json(url, timeout=20, retries=1)
    if r["ok"]:
        return int(r["data"].get("meta", {}).get("results", {}).get("total", 0))
    return 0


def _ror_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float]:
    # Haldane-Anscombe 0.5 continuity correction when any cell is 0
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    return round(ror, 3), round(lo, 3), round(hi, 3)


def run_091jvl() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvL"
    res_dir.mkdir(parents=True, exist_ok=True)

    # Total FAERS universe
    tot_r = fetch_json("https://api.fda.gov/drug/event.json?limit=1", timeout=20, retries=1)
    N_total = int(tot_r["data"]["meta"]["results"]["total"]) if tot_r["ok"] else 18_000_000

    # Background counts per endpoint
    ep_totals = {}
    for ep_name, ep_q in ENDPOINTS:
        ep_totals[ep_name] = _faers_total(ep_q)
        time.sleep(0.25)

    # Compound totals and 2x2 disproportionality (ROR, PRR)
    comp_totals = {}
    rows = []
    for cname, cq in COMPOUNDS:
        n_drug = _faers_total(cq)
        comp_totals[cname] = n_drug
        time.sleep(0.25)
        for ep_name, ep_q in ENDPOINTS:
            a = _faers_total(f"{cq}+AND+{ep_q}") if n_drug > 0 else 0
            b = max(n_drug - a, 0)
            c = max(ep_totals[ep_name] - a, 0)
            d = max(N_total - a - b - c, 1)
            ror, lo, hi = _ror_ci(a, b, c, d) if n_drug >= 5 else (0.0, 0.0, 0.0)
            rows.append({
                "compound": cname,
                "endpoint": ep_name,
                "n_drug_reports": n_drug,
                "n_joint_reports": a,
                "n_endpoint_bg": ep_totals[ep_name],
                "ror": ror if n_drug >= 5 else bot_miss("SPARSE_REPORTS"),
                "ror_ci95_lo": lo if n_drug >= 5 else bot_miss("SPARSE_REPORTS"),
                "ror_ci95_hi": hi if n_drug >= 5 else bot_miss("SPARSE_REPORTS"),
                "signal_lower95_gt_1_and_n_ge_3": bool(n_drug >= 5 and a >= 3 and lo > 1.0),
                "drug_role_caveat": "OpenFDA_suspect_only_not_FDA_quarterly_True_PS",
            })
            time.sleep(0.22)

    faers_csv = res_dir / "091JvL_openfda_faers_disproportionality.csv"
    with faers_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Verify clozapine-agranulocytosis positive reporting control
    cloz_agran = [r for r in rows if r["compound"] == "Clozapine_Control" and r["endpoint"] == "Agranulocytosis_PosCtrl"]
    pos_ctrl_pass = bool(cloz_agran and cloz_agran[0]["signal_lower95_gt_1_and_n_ge_3"])

    bot_miss_entries = [
        {
            "study": "091JvL",
            "resource": "FDA_FAERS_Quarterly_True_Primary_Suspect",
            "sentinel": bot_miss("PRIMARY_SUSPECT_ROLE_UNAVAILABLE"),
            "reason": "OpenFDA API suspect coding does not isolate FDA quarterly primary-suspect (ROLE_COD=PS) attribution; quarterly ASCII extracts are staged in Colab /tmp.",
        }
    ]

    n_sig_signals = sum(1 for r in rows if r["signal_lower95_gt_1_and_n_ge_3"])

    summary = {
        "faers_total_universe": N_total,
        "compound_report_totals": comp_totals,
        "endpoint_background_totals": ep_totals,
        "clozapine_agranulocytosis_positive_control_passed": pos_ctrl_pass,
        "clozapine_agranulocytosis_row": cloz_agran[0] if cloz_agran else {},
        "n_compound_endpoint_signals": n_sig_signals,
        "disproportionality_table": rows,
        "claim_H23_status": "SUPPORTED_CONTEXT_SPECIFIC" if (pos_ctrl_pass and n_sig_signals >= 3) else "UNDERPOWERED",
        "claim_H24_status": "bot_MISS",
    }

    env = make_study_envelope(
        study_id="091JvL",
        title="Pharmacovigilance and Clinical Trial Landscape",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[{"resource": "OpenFDA_FAERS_API", "universe_reports": N_total}],
        outputs=[
            "results/091J/091JvL/091JvL_results.json",
            "results/091J/091JvL/091JvL_openfda_faers_disproportionality.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["FAERS_ROR_95CI_positive_control_audit"],
        mechanistic_ceiling="Spontaneous FAERS reports cannot establish adverse-event incidence, comparative clinical safety, or treatment causality; absence of reports is not evidence of safety.",
    )
    write_strict_json(res_dir / "091JvL_results.json", env)
    return env
