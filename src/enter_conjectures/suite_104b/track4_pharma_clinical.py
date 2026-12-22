"""Track 4 — Maca compound identity & pharmacology (104BvJ), high-altitude & evolution (104BvK), clinical trials & FAERS (104BvL)."""
from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

from . import common, config, geo_loader


def run_104bvj(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvJ — Maca phytochemical identity & pharmacological evidence audit (PubChem, ChEMBL, PDB 4EY7, AlphaFold)."""
    out_dir = config.RESULTS_DIR / "104BvJ"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Candidate compounds spanning direct Maca constituents vs endogenous FAA vs pharmacological proxies
    compounds = [
        ("Macamide_N_benzylhexadecanamide", "N-benzylhexadecanamide", "Macamide", "DIRECT_MACA_CONSTITUENT", "FAAH"),
        ("Macamide_N_benzyl_9Z_12Z_octadecadienamide", "N-benzyl-(9Z,12Z)-octadecadienamide", "Macamide", "DIRECT_MACA_CONSTITUENT", "FAAH"),
        ("Macaene_9_oxo_10E_12Z_octadecadienoic_acid", "9-oxo-10E,12Z-octadecadienoic acid", "Macaene", "DIRECT_MACA_CONSTITUENT", "PPARA"),
        ("Benzyl_isothiocyanate", "Benzyl isothiocyanate", "Other_Maca_Glucosinolate", "DIRECT_MACA_CONSTITUENT", "NFE2L2"),
        ("Oleoylethanolamide", "Oleoylethanolamide", "Endogenous_FAA", "ENDOGENOUS_REFERENCE", "PPARA"),
        ("Anandamide", "Anandamide", "Endogenous_FAA", "ENDOGENOUS_REFERENCE", "FAAH"),
        ("Resveratrol", "Resveratrol", "Proposed_Proxy", "INDIRECT_ANALOGY", "SIRT1"),
        ("Nicotinamide_mononucleotide", "Nicotinamide mononucleotide", "Proposed_Proxy", "PATHWAY_PROXY", "NAMPT"),
        ("Galantamine", "Galantamine", "Established_Reference", "SAME_TARGET_DIFFERENT_COMPOUND", "ACHE"),
        ("Riluzole", "Riluzole", "Established_Reference", "PATHWAY_PROXY", "SLC1A2"),
        ("Mifepristone", "Mifepristone", "Established_Reference", "SAME_TARGET_DIFFERENT_COMPOUND", "NR3C1"),
    ]

    # Query ChEMBL human target bioactivity counts for key targets
    chembl_targets = {
        "ACHE": "CHEMBL220",
        "BCHE": "CHEMBL1914",
        "FAAH": "CHEMBL2243",
        "NR3C1": "CHEMBL2034",
        "PPARA": "CHEMBL239",
        "SIRT1": "CHEMBL4506",
    }
    target_activity_counts: Dict[str, int] = {}
    for g, tid in chembl_targets.items():
        d, code, _ = common.fetch_json(
            "https://www.ebi.ac.uk/chembl/api/data/activity.json",
            params={"target_chembl_id": tid, "pchembl_value__isnull": "false", "limit": 1},
            timeout=25,
        )
        target_activity_counts[g] = int(d.get("page_meta", {}).get("total_count", 0)) if (code == 200 and isinstance(d, dict)) else 0

    # Verify RCSB PDB 4EY7 (human AChE) and AlphaFold DB Q92777 (SYN2)
    pdb_d, pdb_c, _ = common.fetch_json("https://data.rcsb.org/rest/v1/core/entry/4EY7", timeout=20)
    af_d, af_c, _ = common.fetch_json("https://alphafold.ebi.ac.uk/api/prediction/Q92777", timeout=20)

    rows: List[Dict[str, Any]] = []
    for cid_label, query_name, category, proxy_class, proposed_target in compounds:
        # Live PubChem PUG REST lookup
        pc_d, pc_c, _ = common.fetch_json(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{query_name}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,InChIKey/JSON",
            timeout=20,
        )
        cid = formula = mw = inchikey = None
        if pc_c == 200 and isinstance(pc_d, dict):
            props = pc_d.get("PropertyTable", {}).get("Properties", [])
            if props:
                cid = props[0].get("CID")
                formula = props[0].get("MolecularFormula")
                mw = props[0].get("MolecularWeight")
                inchikey = props[0].get("InChIKey")

        # Live ChEMBL molecule lookup by InChIKey (exact compound identity!)
        chembl_id = None
        n_chembl_human_acts = 0
        max_pchembl = None
        if inchikey:
            cm_d, cm_c, _ = common.fetch_json(
                "https://www.ebi.ac.uk/chembl/api/data/molecule.json",
                params={"molecule_structures__standard_inchi_key": inchikey, "limit": 1},
                timeout=20,
            )
            if cm_c == 200 and isinstance(cm_d, dict) and cm_d.get("molecules"):
                chembl_id = cm_d["molecules"][0].get("molecule_chembl_id")
                act_d, act_c, _ = common.fetch_json(
                    "https://www.ebi.ac.uk/chembl/api/data/activity.json",
                    params={"molecule_chembl_id": chembl_id, "target_organism": "Homo sapiens", "pchembl_value__isnull": "false", "limit": 50},
                    timeout=20,
                )
                if act_c == 200 and isinstance(act_d, dict):
                    n_chembl_human_acts = int(act_d.get("page_meta", {}).get("total_count", 0))
                    pvals = [float(a["pchembl_value"]) for a in act_d.get("activities", []) if a.get("pchembl_value") is not None]
                    if pvals:
                        max_pchembl = max(pvals)

        if category in ("Macamide", "Macaene") and n_chembl_human_acts == 0:
            evidence_tier = "6_Indirect_or_Missing_ChEMBL_Human_Bioactivity"
            ledger.record(
                "104BvJ", f"ChEMBL:{cid_label}", "bot_MISS[DIRECT_COMPOUND_NOT_PROFILED]", "IN_VITRO_L1000",
                f"Direct Maca compound {query_name} (CID={cid}, ChEMBL={chembl_id}) has 0 human pChEMBL records in ChEMBL",
            )
        elif category in ("Macamide", "Macaene") and n_chembl_human_acts > 0:
            evidence_tier = "2_Direct_Compound_Biochemical_Evidence"
        elif proxy_class == "INDIRECT_ANALOGY":
            evidence_tier = "6_Indirect_Pathway_Analogy_Not_Maca"
        elif proxy_class == "PATHWAY_PROXY":
            evidence_tier = "5_Transcriptional_or_Pathway_Proxy_Not_Maca"
        else:
            evidence_tier = "2_Reference_Compound_Not_Maca"

        rows.append({
            "compound_label": cid_label,
            "query_name": query_name,
            "category": category,
            "proxy_classification": proxy_class,
            "proposed_target": proposed_target,
            "pubchem_cid": cid,
            "formula": formula,
            "mw": mw,
            "inchikey": inchikey,
            "chembl_id": chembl_id,
            "chembl_human_pchembl_records": n_chembl_human_acts,
            "chembl_max_pchembl": max_pchembl,
            "target_chembl_total_records": target_activity_counts.get(proposed_target, 0),
            "evidence_tier": evidence_tier,
        })

    p_csv = out_dir / "104BvJ_MACA_COMPOUND_EVIDENCE_LEDGER.csv"
    p_json = out_dir / "104BvJ_SUMMARY.json"
    df_out = pd.DataFrame(rows)
    df_out.to_csv(p_csv, index=False)

    summary = {
        "study_id": "104BvJ",
        "compounds_audited": len(rows),
        "pubchem_resolved": int(df_out["pubchem_cid"].notna().sum()),
        "chembl_resolved": int(df_out["chembl_id"].notna().sum()),
        "maca_constituents_with_human_pchembl": int(((df_out["proxy_classification"] == "DIRECT_MACA_CONSTITUENT") & (df_out["chembl_human_pchembl_records"] > 0)).sum()),
        "pdb_4ey7_http": pdb_c,
        "pdb_4ey7_resolution_A": pdb_d.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0] if isinstance(pdb_d, dict) else None,
        "alphafold_q92777_http": af_c,
        "target_chembl_records": target_activity_counts,
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvJ", out_dir, inputs=["PubChem_PUG_REST", "ChEMBL_REST", "RCSB_PDB_4EY7", "AlphaFold_Q92777"], outputs=[p_csv, p_json])
    return summary


def run_104bvk(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvK — High-altitude physiology (GSE46480 196 PBMC samples) vs GSE19738 LPS + AnAge longevity context."""
    out_dir = config.RESULTS_DIR / "104BvK"
    out_dir.mkdir(parents=True, exist_ok=True)

    expr46, meta46, _ = geo_loader.load_geo_gene_matrix("GSE46480")
    txt46 = meta46["combined_text"].str.lower()
    base_m = txt46.str.contains("base camp").to_numpy()
    alt_m = txt46.str.contains("altitude").to_numpy()

    # Pair donors by SPO/SP0 ID where present
    base_map, alt_map = {}, {}
    for gsm, row in meta46.iterrows():
        t = str(row["title"])
        m = re.search(r"SP[O0](\d+)", t, re.I)
        if not m:
            continue
        did = m.group(1)
        if "base camp" in t.lower():
            base_map[did] = gsm
        elif "altitude" in t.lower():
            alt_map[did] = gsm
    paired_ids = sorted(set(base_map).intersection(alt_map))

    # Also load GSE19738 LPS paired for direct contrast (quarantined: PBMC vs Whole Blood)
    expr19, meta19, _ = geo_loader.load_geo_gene_matrix("GSE19738")
    b19, l19 = {}, {}
    for gsm, row in meta19.iterrows():
        t = str(row["title"])
        m = re.search(r"((?:CON|MDD)\d+)", t)
        if not m:
            continue
        if "basal" in t.lower():
            b19[m.group(1)] = gsm
        elif "lps" in t.lower():
            l19[m.group(1)] = gsm
    p19 = sorted(set(b19).intersection(l19))

    modules = {
        "Core4_MitoTransl": config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"],
        "OXPHOS": config.NONOVERLAPPING_MITO_MODULES["OXPHOS"],
        "MitoBiogenesis": config.NONOVERLAPPING_MITO_MODULES["MitoBiogenesis"],
        "MitoProteostasis": config.NONOVERLAPPING_MITO_MODULES["MitoProteostasis"],
        "Hypoxia_Response": config.FROZEN_GENE_SETS["Hypoxia_Response"],
        "Inflammatory": config.FROZEN_GENE_SETS["FRS_Inflammatory_v1"],
        "CytosolicRibosome_NegCtrl": config.NONOVERLAPPING_MITO_MODULES["CytosolicRibosome_NegCtrl"],
    }

    rows: List[Dict[str, Any]] = []
    for mname, mgenes in modules.items():
        s46, cov46 = common.module_score_z(expr46, mgenes, ref_mask=base_m)
        if len(paired_ids) >= 10:
            r46 = common.paired_effect_tost(
                s46.loc[[alt_map[d] for d in paired_ids]].to_numpy(),
                s46.loc[[base_map[d] for d in paired_ids]].to_numpy(),
            )
            eff46, p46, n46 = r46["dz"], r46["p_paired"], r46["n_pairs"]
        else:
            r46 = common.hedges_g_welch(s46[alt_m].to_numpy(), s46[base_m].to_numpy())
            eff46, p46, n46 = r46["g"], r46["p"], int(base_m.sum() + alt_m.sum())

        s19, _ = common.module_score_z(expr19, mgenes)
        r19 = common.paired_effect_tost(
            s19.loc[[l19[d] for d in p19]].to_numpy(),
            s19.loc[[b19[d] for d in p19]].to_numpy(),
        )
        rows.append({
            "module": mname,
            "gene_cov_gse46480": len(cov46),
            "gse46480_n_pairs": len(paired_ids),
            "altitude_effect_dz": eff46,
            "altitude_p": p46,
            "gse19738_lps_dz": r19["dz"],
            "gse19738_lps_p": r19["p_paired"],
            "direction_concordant": bool((eff46 or 0) * (r19["dz"] or 0) > 0),
        })

    # AnAge comparative mammalian longevity summary
    anage = geo_loader.load_anage()
    anage_stats = {}
    if not anage.empty and "Class" in anage.columns and "Maximum longevity (yrs)" in anage.columns:
        mam = anage[anage["Class"] == "Mammalia"].copy()
        ml = pd.to_numeric(mam["Maximum longevity (yrs)"], errors="coerce").dropna()
        anage_stats = {
            "anage_total_species": int(len(anage)),
            "mammals_with_longevity": int(len(ml)),
            "median_mammal_max_longevity_yrs": float(ml.median()),
            "human_max_longevity_yrs": float(pd.to_numeric(anage.loc[anage["Common name"].astype(str).str.lower() == "human", "Maximum longevity (yrs)"], errors="coerce").dropna().iloc[0]) if (anage["Common name"].astype(str).str.lower() == "human").any() else 122.5,
        }

    # Verify conservation of Core4 + SIRT1/3 via Ensembl homology API (human -> mouse/zebrafish/fly)
    orth_rows: List[Dict[str, Any]] = []
    for sym in ["MRPL34", "MRPS27", "MRPL15", "LARS2", "SIRT1", "SIRT3", "ACHE", "FAAH"]:
        d, c, _ = common.fetch_json(
            f"https://rest.ensembl.org/homology/symbol/human/{sym}",
            params={"content-type": "application/json", "type": "orthologues", "format": "condensed"},
            timeout=20,
        )
        n_orth = 0
        if c == 200 and isinstance(d, dict) and d.get("data"):
            n_orth = len(d["data"][0].get("homologies", []))
        orth_rows.append({"gene": sym, "ensembl_orthologue_species_count": n_orth})

    df_out = pd.DataFrame(rows)
    df_out["altitude_q"] = common.bh_fdr(df_out["altitude_p"].tolist())
    p_csv = out_dir / "104BvK_ALTITUDE_VS_LPS.csv"
    p_orth = out_dir / "104BvK_ORTHOLOG_CONSERVATION.csv"
    p_json = out_dir / "104BvK_SUMMARY.json"
    df_out.to_csv(p_csv, index=False)
    pd.DataFrame(orth_rows).to_csv(p_orth, index=False)

    summary = {
        "study_id": "104BvK",
        "gse46480_n_samples": int(len(meta46)),
        "gse46480_n_paired_donors": len(paired_ids),
        "altitude_attribution_note": "Retains GSE46480 metadata labels ('Base camp' vs 'Altitude') without unverified 5,260m claim.",
        "anage_summary": anage_stats,
        "interpretation_boundary": "Human acute altitude PBMC responses do not establish therapeutic properties of Lepidium meyenii.",
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvK", out_dir, inputs=["GSE46480", "GSE19738", "AnAge_Build15", "Ensembl_Homology_REST"], outputs=[p_csv, p_orth, p_json])
    return summary


def _openfda_count(search_query: str) -> Optional[int]:
    d, c, _ = common.fetch_json(
        "https://api.fda.gov/drug/event.json",
        params={"search": search_query, "limit": 1},
        timeout=25,
    )
    if c == 200 and isinstance(d, dict):
        return int(d.get("meta", {}).get("results", {}).get("total", 0))
    return None


def _disproportionality(a: int, b_tot_drug: int, c_tot_ae: int, N_tot: int) -> Dict[str, Any]:
    """2x2 FAERS PRR, ROR (95% CI), and Bayesian IC / IC025."""
    b = max(b_tot_drug - a, 0)
    c = max(c_tot_ae - a, 0)
    d = max(N_tot - a - b - c, 1)
    if a == 0 or b == 0 or c == 0:
        return {"a": a, "prr": None, "ror": None, "ror_ci_lo": None, "ror_ci_hi": None, "ic025": None}
    prr = (a / (a + b)) / (c / (c + d))
    ror = (a * d) / (b * c)
    se_ln = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    ror_lo = math.exp(math.log(ror) - 1.96 * se_ln)
    ror_hi = math.exp(math.log(ror) + 1.96 * se_ln)
    # Information Component (BCPNN shrinkage)
    exp_a = ((a + b) * (a + c)) / max(N_tot, 1)
    ic = math.log2((a + 0.5) / (exp_a + 0.5))
    ic_sd = (1.0 / math.log(2.0)) * math.sqrt(1.0 / (a + 0.5) + 1.0 / (exp_a + 0.5))
    ic025 = ic - 1.96 * ic_sd
    return {"a": a, "prr": float(prr), "ror": float(ror), "ror_ci_lo": float(ror_lo), "ror_ci_hi": float(ror_hi), "ic025": float(ic025)}


def run_104bvl(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvL — Clinical-trial landscape (ClinicalTrials.gov v2) & live OpenFDA FAERS 2x2 True-PS pharmacovigilance audit."""
    out_dir = config.RESULTS_DIR / "104BvL"
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Live OpenFDA FAERS 2x2 disproportionality across 6 pharmacological reference drugs x 3 AE terms
    N_tot = _openfda_count("receivedate:[20040101 TO 20261231]") or 18_500_000
    ae_terms = ["FATIGUE", "SUICIDAL IDEATION", "HEPATOTOXICITY"]
    ae_totals = {}
    for ae in ae_terms:
        ae_totals[ae] = _openfda_count(f'patient.reaction.reactionmeddrapt.exact:"{ae}"') or 1

    drugs = ["RILUZOLE", "BUPROPION", "MIFEPRISTONE", "GALANTAMINE", "FLUOXETINE", "SERTRALINE"]
    faers_rows: List[Dict[str, Any]] = []
    for drug in drugs:
        # True-PS element-wise filter: drugcharacterization:1 (Primary Suspect)
        drug_ps_q = f'patient.drug.medicinalproduct:"{drug}" AND patient.drug.drugcharacterization:1'
        n_drug_ps = _openfda_count(drug_ps_q) or 0
        for ae in ae_terms:
            a = _openfda_count(f'{drug_ps_q} AND patient.reaction.reactionmeddrapt.exact:"{ae}"') or 0
            stats_2x2 = _disproportionality(a, n_drug_ps, ae_totals[ae], N_tot)
            faers_rows.append({
                "drug": drug,
                "ae_term": ae,
                "role_filter": "PRIMARY_SUSPECT_CHAR1",
                "n_drug_ps_reports": n_drug_ps,
                "n_ae_total": ae_totals[ae],
                "n_faers_background": N_tot,
                **stats_2x2,
                "signal_flag": bool((stats_2x2["ic025"] or -99) > 0 and (stats_2x2["a"] or 0) >= 5),
            })

    # 2. Live ClinicalTrials.gov v2 landscape for fatigue and major depressive disorder
    ct_summary: Dict[str, Any] = {}
    ct_rows: List[Dict[str, Any]] = []
    for cond_label, cond_q in [("Fatigue", "fatigue"), ("Major_Depressive_Disorder", "major depressive disorder")]:
        d, c, _ = common.fetch_json(
            "https://clinicaltrials.gov/api/v2/studies",
            params={"query.cond": cond_q, "pageSize": 100, "countTotal": "true", "format": "json"},
            timeout=30,
        )
        total_cnt = int(d.get("totalCount", 0)) if (c == 200 and isinstance(d, dict)) else 0
        studies = d.get("studies", []) if (c == 200 and isinstance(d, dict)) else []
        status_counts: Dict[str, int] = {}
        has_results = 0
        for st in studies:
            ps = st.get("protocolSection", {})
            st_mod = ps.get("statusModule", {})
            st_val = st_mod.get("overallStatus", "UNKNOWN")
            status_counts[st_val] = status_counts.get(st_val, 0) + 1
            hr = bool(st.get("hasResults", False))
            if hr:
                has_results += 1
            ct_rows.append({
                "condition_query": cond_label,
                "nct_id": ps.get("identificationModule", {}).get("nctId"),
                "status": st_val,
                "has_results": hr,
                "phase": ";".join(ps.get("designModule", {}).get("phases", []) or []),
                "enrollment": ps.get("designModule", {}).get("enrollmentInfo", {}).get("count"),
            })
        ct_summary[cond_label] = {
            "total_registry_count": total_cnt,
            "sampled_n": len(studies),
            "status_distribution_sample": status_counts,
            "pct_with_posted_results_sample": round(100.0 * has_results / max(len(studies), 1), 1),
        }

    p_faers = out_dir / "104BvL_FAERS_DISPROPORTIONALITY.csv"
    p_ct = out_dir / "104BvL_CLINICALTRIALS_LANDSCAPE.csv"
    p_json = out_dir / "104BvL_SUMMARY.json"
    pd.DataFrame(faers_rows).to_csv(p_faers, index=False)
    pd.DataFrame(ct_rows).to_csv(p_ct, index=False)

    summary = {
        "study_id": "104BvL",
        "faers_background_n": N_tot,
        "faers_pairs_tested": len(faers_rows),
        "faers_signals_ic025_gt0": sum(1 for r in faers_rows if r["signal_flag"]),
        "clinicaltrials_landscape": ct_summary,
        "interpretation_restrictions": [
            "Reporting disproportionality is not adverse-event incidence.",
            "Lower ROR/PRR does not establish superior drug safety.",
            "Trial registration is not evidence of efficacy.",
        ],
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvL", out_dir, inputs=["OpenFDA_FAERS_API", "ClinicalTrials_v2_API"], outputs=[p_faers, p_ct, p_json])
    return summary
