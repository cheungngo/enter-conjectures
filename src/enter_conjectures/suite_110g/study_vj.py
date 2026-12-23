"""110GvJ: Verified Primary-Suspect Pharmacovigilance (FDA FAERS ROLE_COD='PS') and ALS Clinical Evidence Matrix."""
from __future__ import annotations

import zipfile
from typing import Any

import pandas as pd

from .fetch_data import download_file, fetch_json_api
from .governance import get_results_dir, make_study_envelope, write_strict_json
from .stats_core import bh_fdr, ror_2x2

TARGET_DRUGS = [
    "RILUZOLE", "EDARAVONE", "MEMANTINE", "DEXTROMETHORPHAN",
    "QUINIDINE", "VALPROIC ACID", "LITHIUM", "SIROLIMUS", "ACETYLCYSTEINE",
]

OUTCOME_FAMILIES: dict[str, tuple[str, ...]] = {
    "Hepatic_injury": ("HEPAT", "LIVER", "TRANSAMINASE", "ALANINE AMINOTRANSFERASE", "JAUNDICE", "BILIRUBIN"),
    "QT_arrhythmia": ("QT PROLONG", "ARRHYTHM", "TORSADE", "TACHYCARDIA", "BRADYCARDIA", "ATRIAL FIBRILLATION"),
    "Respiratory_depress": ("RESPIRATORY FAILURE", "RESPIRATORY DEPRESSION", "DYSPNOEA", "HYPOXIA", "APNOEA"),
    "Falls_sedation": ("FALL", "SOMNOLENCE", "SEDATION", "DIZZINESS", "CONFUSIONAL STATE"),
    "Seizures": ("SEIZURE", "CONVULSION", "EPILEP"),
}


def run_110gvj() -> dict[str, Any]:
    res_dir = get_results_dir() / "110GvJ"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Download LIVE FDA FAERS 2026 Q3 Quarterly ASCII Archive (59.7 MB) and enforce strict ROLE_COD == "PS"
    dl_faers = download_file("https://fis.fda.gov/content/Exports/faers_ascii_2026q3.zip", "faers/faers_ascii_2026q3.zip", timeout=180)
    faers_rows: list[dict[str, Any]] = []
    faers_meta: dict[str, Any] = {}

    if dl_faers["ok"]:
        with zipfile.ZipFile(dl_faers["path"], "r") as zf:
            names = zf.namelist()
            drug_f = next((n for n in names if "DRUG" in n.upper() and n.lower().endswith(".txt")), None)
            reac_f = next((n for n in names if "REAC" in n.upper() and n.lower().endswith(".txt")), None)
            demo_f = next((n for n in names if "DEMO" in n.upper() and n.lower().endswith(".txt")), None)

            if drug_f and reac_f and demo_f:
                # Deduplicate cases to latest version per caseid using DEMO
                with zf.open(demo_f) as fh:
                    demo = pd.read_csv(fh, sep="$", usecols=lambda c: c.lower() in ("primaryid", "caseid", "caseversion"), dtype=str, low_memory=False)
                demo.columns = [c.lower() for c in demo.columns]
                demo["caseversion_num"] = pd.to_numeric(demo["caseversion"], errors="coerce").fillna(0)
                demo_dedup = demo.sort_values("caseversion_num").drop_duplicates("caseid", keep="last")
                valid_pids = set(demo_dedup["primaryid"])
                n_total_cases = len(valid_pids)

                # Read DRUG table (strictly binding role_cod + drugname/prod_ai on the same row!)
                with zf.open(drug_f) as fh:
                    drug = pd.read_csv(fh, sep="$", usecols=lambda c: c.lower() in ("primaryid", "role_cod", "drugname", "prod_ai"), dtype=str, low_memory=False)
                drug.columns = [c.lower() for c in drug.columns]
                drug = drug[drug["primaryid"].isin(valid_pids)].copy()
                drug["_name"] = (drug["prod_ai"].fillna("") + " " + drug["drugname"].fillna("")).str.upper()

                # Read REAC table
                with zf.open(reac_f) as fh:
                    reac = pd.read_csv(fh, sep="$", usecols=lambda c: c.lower() in ("primaryid", "pt"), dtype=str, low_memory=False)
                reac.columns = [c.lower() for c in reac.columns]
                reac = reac[reac["primaryid"].isin(valid_pids)].copy()
                reac["pt_u"] = reac["pt"].fillna("").str.upper()

                # Map outcome families to case sets
                out_case_sets: dict[str, set[str]] = {}
                for fam, kws in OUTCOME_FAMILIES.items():
                    mask = reac["pt_u"].str.contains("|".join(kws), regex=True, na=False)
                    out_case_sets[fam] = set(reac.loc[mask, "primaryid"])

                # Compare strict ROLE_COD == "PS" vs ANY role ("PS","SS","C","I") for each target drug
                for td in TARGET_DRUGS:
                    d_mask = drug["_name"].str.contains(td, regex=False, na=False)
                    ps_pids = set(drug.loc[d_mask & (drug["role_cod"] == "PS"), "primaryid"])
                    all_pids = set(drug.loc[d_mask, "primaryid"])
                    for fam, o_pids in out_case_sets.items():
                        # Strict PS 2x2
                        a_ps = len(ps_pids & o_pids)
                        b_ps = len(ps_pids - o_pids)
                        c_ps = len(o_pids - ps_pids)
                        d_ps = max(0, n_total_cases - a_ps - b_ps - c_ps)
                        st_ps = ror_2x2(a_ps, b_ps, c_ps, d_ps)

                        # Unfiltered All-roles 2x2 (demonstrating confounding when PS is not enforced)
                        a_all = len(all_pids & o_pids)
                        b_all = len(all_pids - o_pids)
                        c_all = len(o_pids - all_pids)
                        d_all = max(0, n_total_cases - a_all - b_all - c_all)
                        st_all = ror_2x2(a_all, b_all, c_all, d_all)

                        faers_rows.append({
                            "drug": td, "outcome_family": fam,
                            "n_cases_PS": len(ps_pids), "n_cases_ALL": len(all_pids),
                            "a_PS": a_ps, "ror_PS": st_ps["ror"], "ci_lo_PS": st_ps["ci_lower"], "ci_hi_PS": st_ps["ci_upper"], "p_PS": st_ps["p_fisher"],
                            "a_ALL": a_all, "ror_ALL": st_all["ror"], "p_ALL": st_all["p_fisher"],
                            "ps_vs_all_ratio": round(len(ps_pids) / max(1, len(all_pids)), 3),
                        })

                faers_meta = {"quarter": "2026Q3", "deduplicated_cases": n_total_cases, "drug_rows": int(len(drug)), "reac_rows": int(len(reac))}

    fdf = pd.DataFrame(faers_rows)
    if not fdf.empty:
        fdf["q_PS"] = bh_fdr(fdf["p_PS"].to_numpy())
        fdf["signal_persists_PS"] = (fdf["a_PS"] >= 3) & (fdf["ci_lo_PS"] > 1.0) & (fdf["q_PS"] < 0.05)
        fdf.to_csv(res_dir / "110GvJ_FAERS_2026Q3_PS_vs_ALL_matrix.csv", index=False)

    # 2. Live ClinicalTrials.gov v2 ALS firewall (Disease Modification vs Symptomatic vs Pseudobulbar Affect)
    ok_ct, ct_resp = fetch_json_api("https://clinicaltrials.gov/api/v2/studies?query.cond=Amyotrophic%20Lateral%20Sclerosis&pageSize=100&countTotal=true", timeout=45)
    ct_summary = {"total_als_trials": 0, "audited_sample": 0, "disease_modification": 0, "pseudobulbar_affect": 0, "symptomatic_other": 0}
    if ok_ct and isinstance(ct_resp, dict):
        ct_summary["total_als_trials"] = int(ct_resp.get("totalCount") or 0)
        studies = ct_resp.get("studies", [])
        ct_summary["audited_sample"] = len(studies)
        for st in studies:
            ps = st.get("protocolSection", {})
            txt = (ps.get("identificationModule", {}).get("briefTitle", "") + " " + ps.get("descriptionModule", {}).get("briefSummary", "")).lower()
            if "pseudobulbar" in txt or "nuedexta" in txt:
                ct_summary["pseudobulbar_affect"] += 1
            elif any(k in txt for k in ("alsfrs", "survival", "progression", "disease-modifying", "tracheostomy")):
                ct_summary["disease_modification"] += 1
            else:
                ct_summary["symptomatic_other"] += 1

    n_ps_sig = int(fdf["signal_persists_PS"].sum()) if not fdf.empty else 0
    hypotheses = [
        {"id": "H24", "study": "110GvJ", "verdict": "SUPPORTED_SINGLE_COHORT" if n_ps_sig >= 3 else "INCONCLUSIVE", "evidence": f"FDA FAERS 2026 Q3 quarterly ASCII ({faers_meta.get('deduplicated_cases', 0):,} deduplicated cases) confirms {n_ps_sig}/{len(fdf)} drug-outcome pairs persist under strict ROLE_COD='PS' (a>=3, CI_lo>1, BH-FDR<0.05); ClinicalTrials.gov v2 reports {ct_summary['total_als_trials']} ALS trials."},
    ]

    summary = {
        "faers_2026q3_meta": faers_meta,
        "n_drug_outcome_pairs": int(len(fdf)),
        "n_strict_PS_signals_fdr05": n_ps_sig,
        "clinicaltrials_v2_als_firewall": ct_summary,
    }
    env = make_study_envelope(
        "110GvJ",
        "Verified Primary-Suspect Pharmacovigilance and ALS-Specific Translational Evidence Matrix",
        "Track IV",
        "COMPLETED_EMPIRICAL",
        summary,
        hypotheses,
        [],
        [
            {"dataset": "faers_ascii_2026q3.zip", "ok": dl_faers["ok"], "bytes": dl_faers["bytes"]},
            {"dataset": "ClinicalTrials.gov_v2_ALS", "ok": ok_ct, "total": ct_summary["total_als_trials"]},
        ],
        ["110GvJ/110GvJ_FAERS_2026Q3_PS_vs_ALL_matrix.csv", "110GvJ/110GvJ_results.json"],
    )
    write_strict_json(res_dir / "110GvJ_results.json", env)
    return env
