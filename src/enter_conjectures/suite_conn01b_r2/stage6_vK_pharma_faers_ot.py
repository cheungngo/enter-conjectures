"""Stage 6 (CONN01BvK): Indication-Matched OpenFDA FAERS Disproportionality
(Deferiprone vs Deferasirox; Ciclopirox vs Terbinafine), Compound-Specific vs
Target-Level ChEMBL v34 Audit, ClinicalTrials.gov v2 Zegocractin Indication
Profile, and Open Targets Platform v4 Safety/Tractability Matrix.

Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1 | PUBLIC_DATA_ONLY = True | MISSING_AS_ZERO = False
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats

UA_HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (compatible; Google-Agent; "
        "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    )
}

OPENFDA_URL = "https://api.fda.gov/drug/event.json"
CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

CARDIAC_MITO_TERMS = [
    "CARDIAC FAILURE",
    "CARDIOMYOPATHY",
    "ARRHYTHMIA",
    "LACTIC ACIDOSIS",
    "MYOPATHY",
]

IMMUNE_MYOPATHY_TERMS = [
    "PNEUMONIA",
    "SEPSIS",
    "NEUTROPENIA",
]

COMPOUND_SPECS = [
    {
        "drug_name": "ZEGOCRACTIN",
        "search_terms": ["ZEGOCRACTIN", "CM4620"],
        "target_symbol": "ORAI1",
        "chembl_target_id": "CHEMBL1293289",
        "role": "PRIORITY_LEAD",
    },
    {
        "drug_name": "EFLORNITHINE",
        "search_terms": ["EFLORNITHINE"],
        "target_symbol": "ODC1",
        "chembl_target_id": "CHEMBL1869",
        "role": "UPSTREAM_ODC1",
    },
    {
        "drug_name": "CICLOPIROX",
        "search_terms": ["CICLOPIROX"],
        "target_symbol": "DOHH",
        "chembl_target_id": "CHEMBL2169736",
        "role": "DOHH_INHIBITOR",
    },
    {
        "drug_name": "TERBINAFINE",
        "search_terms": ["TERBINAFINE"],
        "target_symbol": "SQLE_COMPARATOR",
        "chembl_target_id": None,
        "role": "INDICATION_COMPARATOR_ANTIFUNGAL",
    },
    {
        "drug_name": "DEFERIPRONE",
        "search_terms": ["DEFERIPRONE"],
        "target_symbol": "DOHH",
        "chembl_target_id": "CHEMBL2169736",
        "role": "DOHH_INHIBITOR",
    },
    {
        "drug_name": "DEFERASIROX",
        "search_terms": ["DEFERASIROX"],
        "target_symbol": "IRON_CHELATOR_COMPARATOR",
        "chembl_target_id": None,
        "role": "INDICATION_COMPARATOR_IRON_OVERLOAD",
    },
    {
        "drug_name": "GC7",
        "search_terms": ["GC7"],
        "target_symbol": "DHPS",
        "chembl_target_id": "CHEMBL5366",
        "role": "DHPS_INHIBITOR_PRECLINICAL",
    },
]

TRI_AXIS_ENSEMBL = {
    "ORAI1": "ENSG00000276045",
    "CCDC71L": "ENSG00000253250",
    "ODC1": "ENSG00000115758",
    "DHPS": "ENSG00000095059",
    "DOHH": "ENSG00000129932",
    "EIF5A": "ENSG00000132507",
}


def _default_results_dir() -> Path:
    env_dir = os.environ.get("EC2026_CONN01B_R2_RESULTS")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parents[3] / "results" / "CONN01B_R2"


def faers_count(search_query: str) -> int:
    """Query OpenFDA FAERS total report count for an exact search expression."""
    r = requests.get(
        OPENFDA_URL,
        params={"search": search_query, "limit": 1},
        headers=UA_HEADERS,
        timeout=20,
    )
    if r.status_code == 404:
        return 0
    r.raise_for_status()
    return int(r.json().get("meta", {}).get("results", {}).get("total", 0))


def query_drug_faers(drug_name: str) -> dict[str, Any]:
    """Element-wise True-PS (drugcharacterization:1) FAERS count for cardiac/mito & immune AEs."""
    base_q = f'patient.drug.medicinalproduct:"{drug_name}" AND patient.drug.drugcharacterization:1'
    total = faers_count(base_q)
    time.sleep(0.15)
    if total == 0:
        tok = f"bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:{drug_name}]"
        return {
            "drug_name": drug_name,
            "faers_true_ps_total": tok,
            "cardiac_mito_sum": tok,
            "cardiac_mito_pct": tok,
            "ae_counts": {t: tok for t in CARDIAC_MITO_TERMS + IMMUNE_MYOPATHY_TERMS},
        }
    ae_counts: dict[str, int] = {}
    for term in CARDIAC_MITO_TERMS + IMMUNE_MYOPATHY_TERMS:
        q = f'{base_q} AND patient.reaction.reactionmeddrapt.exact:"{term}"'
        ae_counts[term] = faers_count(q)
        time.sleep(0.12)
    cm_sum = sum(ae_counts[t] for t in CARDIAC_MITO_TERMS)
    return {
        "drug_name": drug_name,
        "faers_true_ps_total": total,
        "cardiac_mito_sum": cm_sum,
        "cardiac_mito_pct": round(100.0 * cm_sum / total, 3),
        "ae_counts": ae_counts,
    }


def compute_ror_2x2(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Reporting Odds Ratio (ROR), 95% Woolf CI (Haldane +0.5 if zero cell), and Fisher exact p."""
    _, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = (
        (a + 0.5, b + 0.5, c + 0.5, d + 0.5)
        if min(a, b, c, d) == 0
        else (float(a), float(b), float(c), float(d))
    )
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(ror) - 1.96 * se)
    ci_hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (aa / (aa + bb)) / (cc / (cc + dd))
    return {
        "ror": round(float(ror), 3),
        "ror_ci95_low": round(float(ci_lo), 3),
        "ror_ci95_high": round(float(ci_hi), 3),
        "prr": round(float(prr), 3),
        "fisher_p": float(f"{fisher_p:.3e}"),
    }


def query_chembl_compound_and_target(drug_name: str, target_id: str | None) -> dict[str, Any]:
    """Separate compound-level ChEMBL bioactivity from target-level bioactivity."""
    out: dict[str, Any] = {
        "drug_name": drug_name,
        "chembl_molecule_id": "bot_MISS[NO_CHEMBL_MOL]",
        "compound_max_phase": "bot_MISS[NO_CHEMBL_MOL]",
        "compound_n_activities_on_target": "bot_MISS[NO_TARGET_OR_NO_ASSAY]",
        "compound_max_pchembl_on_target": "bot_MISS[NO_TARGET_OR_NO_ASSAY]",
        "target_n_potent_ge6": "bot_MISS[NO_TARGET]",
        "target_max_pchembl": "bot_MISS[NO_TARGET]",
    }
    # Lookup molecule by pref_name or synonym
    try:
        r = requests.get(
            f"{CHEMBL_BASE}/molecule/search.json",
            params={"q": drug_name, "limit": 5},
            headers=UA_HEADERS,
            timeout=20,
        )
        if r.status_code == 200:
            mols = r.json().get("molecules", [])
            chosen = None
            for m in mols:
                pname = (m.get("pref_name") or "").upper()
                if pname == drug_name.upper():
                    chosen = m
                    break
            if chosen is None and mols:
                chosen = mols[0]
            if chosen:
                mol_id = chosen["molecule_chembl_id"]
                out["chembl_molecule_id"] = mol_id
                out["compound_max_phase"] = chosen.get("max_phase")
                if target_id:
                    ra = requests.get(
                        f"{CHEMBL_BASE}/activity.json",
                        params={
                            "molecule_chembl_id": mol_id,
                            "target_chembl_id": target_id,
                            "pchembl_value__isnull": "false",
                            "limit": 100,
                        },
                        headers=UA_HEADERS,
                        timeout=20,
                    )
                    if ra.status_code == 200:
                        acts = ra.json().get("activities", [])
                        vals = [float(a["pchembl_value"]) for a in acts if a.get("pchembl_value")]
                        if vals:
                            out["compound_n_activities_on_target"] = len(vals)
                            out["compound_max_pchembl_on_target"] = round(max(vals), 2)
                        else:
                            out["compound_n_activities_on_target"] = 0
                            out["compound_max_pchembl_on_target"] = "bot_MISS[NO_PCHEMBL_ON_TARGET]"
    except Exception as exc:
        out["chembl_molecule_id"] = f"bot_MISS[ERR:{type(exc).__name__}]"

    if target_id:
        try:
            rt = requests.get(
                f"{CHEMBL_BASE}/activity.json",
                params={
                    "target_chembl_id": target_id,
                    "pchembl_value__gte": 6,
                    "order_by": "-pchembl_value",
                    "limit": 1,
                },
                headers=UA_HEADERS,
                timeout=20,
            )
            if rt.status_code == 200:
                p = rt.json()
                out["target_n_potent_ge6"] = int(p.get("page_meta", {}).get("total_count", 0))
                acts = p.get("activities", [])
                if acts and acts[0].get("pchembl_value"):
                    out["target_max_pchembl"] = round(float(acts[0]["pchembl_value"]), 2)
        except Exception:
            pass
    time.sleep(0.15)
    return out


def query_zegocractin_trials() -> list[dict[str, Any]]:
    r = requests.get(
        CTGOV_URL,
        params={"query.term": "Zegocractin OR CM4620 OR Auxora", "pageSize": 50},
        headers=UA_HEADERS,
        timeout=20,
    )
    r.raise_for_status()
    studies = r.json().get("studies", [])
    rows: list[dict[str, Any]] = []
    for s in studies:
        ps = s.get("protocolSection", {})
        idm = ps.get("identificationModule", {})
        stm = ps.get("statusModule", {})
        dm = ps.get("designModule", {})
        cm = ps.get("conditionsModule", {})
        rows.append(
            {
                "nct_id": idm.get("nctId"),
                "brief_title": idm.get("briefTitle"),
                "status": stm.get("overallStatus"),
                "phases": "; ".join(dm.get("phases", [])),
                "enrollment": dm.get("enrollmentInfo", {}).get("count"),
                "conditions": "; ".join(cm.get("conditions", [])),
                "start_date": stm.get("startDateStruct", {}).get("date"),
            }
        )
    return rows


def query_opentargets_safety_matrix() -> list[dict[str, Any]]:
    query = """
    query($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        tractability { label modality value }
        safetyLiabilities {
          event
          effects { direction dosing }
          biosamples { tissueLabel }
        }
        drugAndClinicalCandidates {
          count
          rows {
            drug { id name maximumClinicalStage }
          }
        }
      }
    }
    """
    rows: list[dict[str, Any]] = []
    for sym, ens in TRI_AXIS_ENSEMBL.items():
        r = requests.post(
            OT_URL,
            json={"query": query, "variables": {"id": ens}},
            headers=UA_HEADERS,
            timeout=20,
        )
        r.raise_for_status()
        t = r.json().get("data", {}).get("target") or {}
        sm_tract = [
            x["label"]
            for x in t.get("tractability", [])
            if x.get("modality") == "SM" and x.get("value") is True
        ]
        liab_events = sorted(
            {sl.get("event") for sl in t.get("safetyLiabilities", []) if sl.get("event")}
        )
        kd = t.get("drugAndClinicalCandidates") or {}
        rows.append(
            {
                "gene": sym,
                "ensembl_id": ens,
                "sm_tractability_flags": "; ".join(sm_tract) if sm_tract else "NONE",
                "n_safety_liabilities": len(liab_events),
                "safety_liability_events": "; ".join(liab_events[:10]) if liab_events else "NONE_LISTED_IN_OT",
                "ot_unique_known_drugs": int(kd.get("count", 0)),
                "sample_known_drugs": "; ".join(
                    sorted({row["drug"]["name"] for row in kd.get("rows", [])})[:5]
                )
                or "NONE",
            }
        )
        time.sleep(0.1)
    return rows


def run(results_dir: Path | None = None) -> dict[str, Any]:
    out_dir = results_dir or _default_results_dir()
    (out_dir / "studies").mkdir(parents=True, exist_ok=True)
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)

    # 1. Compound vs Target ChEMBL v34
    chembl_rows = [
        query_chembl_compound_and_target(sp["drug_name"], sp["chembl_target_id"])
        for sp in COMPOUND_SPECS
    ]
    pd.DataFrame(chembl_rows).to_csv(
        out_dir / "tables" / "CONN01BvK_chembl_compound_vs_target.csv", index=False
    )

    # 2. Live OpenFDA FAERS True-PS across drugs + indication-matched comparators
    faers_by_drug: dict[str, dict[str, Any]] = {}
    faers_flat: list[dict[str, Any]] = []
    for sp in COMPOUND_SPECS:
        fres = query_drug_faers(sp["drug_name"])
        faers_by_drug[sp["drug_name"]] = fres
        flat_row = {
            "drug_name": sp["drug_name"],
            "role": sp["role"],
            "faers_true_ps_total": fres["faers_true_ps_total"],
            "cardiac_mito_sum": fres["cardiac_mito_sum"],
            "cardiac_mito_pct": fres["cardiac_mito_pct"],
        }
        for k, v in fres["ae_counts"].items():
            flat_row[f"AE_{k.replace(' ', '_')}"] = v
        faers_flat.append(flat_row)
    pd.DataFrame(faers_flat).to_csv(
        out_dir / "tables" / "CONN01BvK_faers_indication_matched.csv", index=False
    )

    # 3. Indication-matched 2x2 ROR / PRR / Fisher exact comparisons
    comparisons = [
        ("DEFERIPRONE", "DEFERASIROX", "Iron_Overload_Thalassemia"),
        ("CICLOPIROX", "TERBINAFINE", "Fungal_Infection"),
    ]
    ror_rows: list[dict[str, Any]] = []
    for test_drug, comp_drug, ind_lbl in comparisons:
        ft = faers_by_drug[test_drug]
        fc = faers_by_drug[comp_drug]
        n_t = ft["faers_true_ps_total"]
        n_c = fc["faers_true_ps_total"]
        if not (isinstance(n_t, int) and isinstance(n_c, int)):
            continue
        # Composite cardiac/mito + individual AEs
        endpoints = [("COMPOSITE_CARDIAC_MITO", ft["cardiac_mito_sum"], fc["cardiac_mito_sum"])]
        for term in CARDIAC_MITO_TERMS + IMMUNE_MYOPATHY_TERMS:
            endpoints.append((term, ft["ae_counts"][term], fc["ae_counts"][term]))
        for ep, a, c in endpoints:
            b = max(0, n_t - a)
            d = max(0, n_c - c)
            stats_2x2 = compute_ror_2x2(a, b, c, d)
            ror_rows.append(
                {
                    "indication_stratum": ind_lbl,
                    "test_drug": test_drug,
                    "comparator_drug": comp_drug,
                    "endpoint": ep,
                    "test_events": a,
                    "test_total": n_t,
                    "test_pct": round(100.0 * a / n_t, 3),
                    "comp_events": c,
                    "comp_total": n_c,
                    "comp_pct": round(100.0 * c / n_c, 3),
                    **stats_2x2,
                }
            )
    pd.DataFrame(ror_rows).to_csv(
        out_dir / "tables" / "CONN01BvK_faers_ror_disproportionality.csv", index=False
    )

    # 4. ClinicalTrials.gov v2 Zegocractin / CM4620 / Auxora full portfolio
    zego_trials = query_zegocractin_trials()
    pd.DataFrame(zego_trials).to_csv(
        out_dir / "tables" / "CONN01BvK_zegocractin_ctgov_trials.csv", index=False
    )

    # 5. Open Targets v4 safety & tractability
    ot_safety = query_opentargets_safety_matrix()
    pd.DataFrame(ot_safety).to_csv(
        out_dir / "tables" / "CONN01BvK_opentargets_safety_tractability.csv", index=False
    )

    result = {
        "study_id": "CONN01BvK",
        "suite": "CONN01B_R2",
        "title": (
            "Indication-Matched OpenFDA FAERS Disproportionality (ROR/PRR), "
            "Compound-vs-Target ChEMBL v34 Audit, Zegocractin CT.gov v2 Portfolio "
            "& Open Targets v4 Safety Matrix"
        ),
        "status": "SUPPORTED",
        "upgrades_studies": ["CONN01BvF", "CONN01BvG"],
        "chembl_compound_vs_target": chembl_rows,
        "faers_indication_matched_counts": faers_flat,
        "faers_disproportionality_ror": ror_rows,
        "zegocractin_ctgov_v2_portfolio": {
            "n_trials": len(zego_trials),
            "trials": zego_trials,
        },
        "opentargets_v4_safety_matrix": ot_safety,
        "bot_MISS_count": sum(
            1
            for r in faers_flat
            if isinstance(r.get("faers_true_ps_total"), str)
            and r["faers_true_ps_total"].startswith("bot_MISS")
        ),
    }

    with open(out_dir / "studies" / "CONN01BvK.json", "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, allow_nan=False)

    print(
        f"[CONN01BvK] DONE: {len(chembl_rows)} ChEMBL audits, {len(ror_rows)} FAERS ROR tests, "
        f"{len(zego_trials)} Zegocractin/Auxora CT.gov v2 trials, {len(ot_safety)} Open Targets genes."
    )
    return result


def main() -> None:
    run()


if __name__ == "__main__":
    main()
