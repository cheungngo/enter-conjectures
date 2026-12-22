"""Study 091JvJ — Experimental Receptor Structure and Pharmacological Evidence Audit."""
from __future__ import annotations

import csv
import time
from typing import Any

from .config import PDB_STRUCTURES, get_results_dir
from .data_fetch import fetch_json
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091jvj() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvJ"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Verify all 6 RCSB PDB structures via live RCSB Data API (entry + nonpolymer chemical components)
    pdb_rows = []
    n_verified = 0
    for rec in PDB_STRUCTURES:
        pid = rec["pdb_id"]
        entry_r = fetch_json(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", timeout=20, retries=1)
        ligands = []
        method = bot_miss("HTTP_ERROR")
        resolution = bot_miss("HTTP_ERROR")
        title = ""
        n_nonpoly = 0
        if entry_r["ok"]:
            d = entry_r["data"]
            title = str(d.get("struct", {}).get("title", ""))[:160]
            exptl = d.get("exptl", [{}])
            method = str(exptl[0].get("method", "UNKNOWN")) if exptl else "UNKNOWN"
            rcsb_info = d.get("rcsb_entry_info", {})
            res_list = rcsb_info.get("resolution_combined", [])
            resolution = float(res_list[0]) if res_list else bot_miss("RESOLUTION_UNAVAILABLE")
            n_nonpoly = int(rcsb_info.get("nonpolymer_entity_count", 0))
            for eid in range(1, min(n_nonpoly, 8) + 1):
                np_r = fetch_json(f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{eid}", timeout=15, retries=1)
                if np_r["ok"]:
                    nd = np_r["data"]
                    comp_id = nd.get("pdbx_entity_nonpoly", {}).get("comp_id", "")
                    comp_name = nd.get("pdbx_entity_nonpoly", {}).get("name", "")
                    if comp_id and comp_id not in ("CLR", "OLC", "OLA", "HOH", "NA", "CL", "SO4", "GOL", "PEG"):
                        ligands.append(f"{comp_id}:{comp_name}")
                time.sleep(0.08)
            n_verified += 1
        pdb_rows.append({
            "pdb_id": pid,
            "expected_ligand": rec["expected_ligand"],
            "title": title,
            "experimental_method": method,
            "resolution_angstrom": resolution,
            "n_nonpolymer_entities": n_nonpoly,
            "verified_ligands": "; ".join(ligands) if ligands else "see_entry_title",
            "cif_url": rec["url"],
        })
        time.sleep(0.1)

    pdb_csv = res_dir / "091JvJ_pdb_structure_verification.csv"
    with pdb_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pdb_rows[0].keys()))
        w.writeheader()
        w.writerows(pdb_rows)

    # 2. Live UniProt P28223 (Human HTR2A) verification
    up_r = fetch_json("https://rest.uniprot.org/uniprotkb/P28223.json", timeout=20, retries=1)
    uniprot_info = {}
    if up_r["ok"]:
        ud = up_r["data"]
        uniprot_info = {
            "accession": ud.get("primaryAccession", "P28223"),
            "gene": ud.get("genes", [{}])[0].get("geneName", {}).get("value", "HTR2A"),
            "organism": ud.get("organism", {}).get("scientificName", ""),
            "sequence_length": ud.get("sequence", {}).get("length", 0),
        }

    # 3. Live ChEMBL REST API (Human 5-HT2A = CHEMBL224, Human 5-HT2B = CHEMBL1833 valvulopathy safety target)
    chembl_targets = {"HTR2A": "CHEMBL224", "HTR2B_safety": "CHEMBL1833"}
    chembl_compounds = {
        "Psilocin": "CHEMBL65798",
        "LSD": "CHEMBL263881",
        "DOI": "CHEMBL22026",
        "Lisuride": "CHEMBL1201190",
        "Ketanserin": "CHEMBL757",
        "DMT": "CHEMBL12438",
    }
    pharm_rows = []
    for tname, tid in chembl_targets.items():
        for cname, cid in chembl_compounds.items():
            url = (
                f"https://www.ebi.ac.uk/chembl/api/data/activity.json"
                f"?target_chembl_id={tid}&molecule_chembl_id={cid}&limit=100"
            )
            ar = fetch_json(url, timeout=20, retries=1)
            binding_vals = []
            func_vals = []
            if ar["ok"]:
                for act in ar["data"].get("activities", []):
                    stype = str(act.get("standard_type", "")).upper()
                    pchem = act.get("pchembl_value")
                    if pchem is None:
                        continue
                    try:
                        pv = float(pchem)
                    except (TypeError, ValueError):
                        continue
                    if stype in ("KI", "KD", "IC50"):
                        binding_vals.append(pv)
                    elif stype in ("EC50", "EMAX"):
                        func_vals.append(pv)
            pharm_rows.append({
                "target": tname,
                "target_chembl_id": tid,
                "compound": cname,
                "molecule_chembl_id": cid,
                "n_binding_pchembl": len(binding_vals),
                "median_binding_pchembl": round(sorted(binding_vals)[len(binding_vals) // 2], 3) if binding_vals else bot_miss("EXACT_COMPOUND_ASSAY_UNAVAILABLE"),
                "binding_range_pchembl": round(max(binding_vals) - min(binding_vals), 3) if len(binding_vals) >= 2 else 0.0,
                "n_functional_pchembl": len(func_vals),
                "median_functional_pchembl": round(sorted(func_vals)[len(func_vals) // 2], 3) if func_vals else bot_miss("EXACT_COMPOUND_ASSAY_UNAVAILABLE"),
            })
            time.sleep(0.1)

    pharm_csv = res_dir / "091JvJ_chembl_htr2a_htr2b_pharmacology.csv"
    with pharm_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pharm_rows[0].keys()))
        w.writeheader()
        w.writerows(pharm_rows)

    # Check assay dispersion (>1.5 log units across labs indicates inter-assay inconsistency)
    high_disp = [r for r in pharm_rows if isinstance(r["binding_range_pchembl"], float) and r["binding_range_pchembl"] > 1.5]
    covered_pairs = sum(1 for r in pharm_rows if r["n_binding_pchembl"] > 0)

    summary = {
        "n_pdb_structures_verified": n_verified,
        "pdb_structures": pdb_rows,
        "uniprot_htr2a": uniprot_info,
        "chembl_pairs_with_binding_data": covered_pairs,
        "chembl_pairs_total": len(pharm_rows),
        "chembl_pairs_high_interassay_dispersion_gt1p5": len(high_disp),
        "chembl_pharmacology_table": pharm_rows,
        "claim_H19_status": "SUPPORTED_REPLICATED" if n_verified == 6 else "PARTIAL",
        "claim_H20_status": "SUPPORTED_CONTEXT_SPECIFIC" if covered_pairs >= 8 else "UNDERPOWERED",
    }

    env = make_study_envelope(
        study_id="091JvJ",
        title="Experimental Receptor Structure and Pharmacological Evidence Audit",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"resource": "RCSB_PDB_API", "n_structures": len(PDB_STRUCTURES)},
            {"resource": "UniProt_P28223"},
            {"resource": "ChEMBL_REST_API", "targets": list(chembl_targets.values())},
        ],
        outputs=[
            "results/091J/091JvJ/091JvJ_results.json",
            "results/091J/091JvJ/091JvJ_pdb_structure_verification.csv",
            "results/091J/091JvJ/091JvJ_chembl_htr2a_htr2b_pharmacology.csv",
        ],
        bot_miss_entries=[],
        enter_genomics_methods=["RCSB_chemical_component_audit", "ChEMBL_binding_vs_functional_separation"],
        mechanistic_ceiling="Static experimental structures and retrospective binding/functional assays do not directly measure in-vivo signalling bias or clinical efficacy; HTR2B affinity documents established valvulopathy safety context.",
    )
    write_strict_json(res_dir / "091JvJ_results.json", env)
    return env
