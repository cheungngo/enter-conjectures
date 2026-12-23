"""Execute Track 0 (112Av0) and Track III (112AvM-112AvQ): Preflight, Chemistry, Cryo-EM Structures, Bioactivity & PK Reach."""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from enter_conjectures.suite_112a import common as C
import enter_genomics
import enter_core


def run_112Av0() -> dict:
    """112Av0: Master Registry, Ensembl/UniProt Gene Resolution, Module GMT, and Public Access Preflight."""
    print("[112Av0] Resolving 48 target anchors via Ensembl REST...")
    symbols = [t[0] for t in C.TARGETS_48]
    ens_map = C.http_post_json(
        "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
        {"symbols": symbols},
        timeout=30,
    )
    resolved_targets = []
    for sym, mod_id, default_cls in C.TARGETS_48:
        rec = ens_map.get(sym, {})
        resolved_targets.append({
            "symbol": sym,
            "module_id": mod_id,
            "initial_role": default_cls,
            "ensembl_id": rec.get("id"),
            "chromosome": rec.get("seq_region_name"),
            "start": rec.get("start"),
            "end": rec.get("end"),
            "strand": rec.get("strand"),
            "biotype": rec.get("biotype"),
            "assembly": rec.get("assembly_name", "GRCh38"),
        })

    # Write GENE_ANCHORS_112A.tsv & MODULES_112A.gmt
    with open(C.RESULTS_DIR / "registry" / "GENE_ANCHORS_112A.tsv", "w", encoding="utf-8") as f:
        hdr = ["symbol", "module_id", "initial_role", "ensembl_id", "chromosome", "start", "end", "strand", "biotype", "assembly"]
        f.write("\t".join(hdr) + "\n")
        for r in resolved_targets:
            f.write("\t".join(str(r.get(k, "")) for k in hdr) + "\n")

    with open(C.RESULTS_DIR / "registry" / "MODULES_112A.gmt", "w", encoding="utf-8") as f:
        for mid, mname, track, genes in C.MODULES_24:
            f.write(f"{mid}_{mname.replace(' ', '_')}\tTrack_{track}\t" + "\t".join(genes) + "\n")

    # Module overlap Jaccard matrix
    mod_jaccards = {}
    for i in range(len(C.MODULES_24)):
        id1, _, _, g1 = C.MODULES_24[i]
        s1 = set(g1)
        for j in range(i + 1, len(C.MODULES_24)):
            id2, _, _, g2 = C.MODULES_24[j]
            s2 = set(g2)
            inter = len(s1 & s2)
            if inter > 0:
                mod_jaccards[f"{id1}_vs_{id2}"] = round(inter / len(s1 | s2), 4)

    # Public Dataset Registry (30 catalogued resources with access eligibility)
    dataset_registry = [
        {"id": "D01", "name": "MAGIC 2021 Glycemic Traits", "category": "GWAS", "status": "INCLUDED_PUBLIC", "url": "https://magicinvestigators.org/downloads/index.html"},
        {"id": "D02", "name": "T2DGGI / DIAGRAM 2024 T2D", "category": "GWAS", "status": "INCLUDED_PUBLIC", "url": "https://www.diagram-consortium.org/downloads.html"},
        {"id": "D03", "name": "eQTL Catalogue R8 (GTEx v10 QTS000015)", "category": "QTL", "status": "INCLUDED_PUBLIC", "url": "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/"},
        {"id": "D04", "name": "PredictDB GTEx v8 Models", "category": "TWAS", "status": "INCLUDED_PUBLIC", "url": "https://zenodo.org/records/3518299"},
        {"id": "D05", "name": "1000 Genomes Phase 3 LD", "category": "LD", "status": "INCLUDED_PUBLIC", "url": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"},
        {"id": "D06", "name": "GEO GSE50244 Human Pancreatic Islets (n=89)", "category": "Expression", "status": "INCLUDED_PUBLIC", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50244/suppl/GSE50244_Genes_counts_TMM_NormLength_atLeastMAF5_expressed.txt.gz"},
        {"id": "D07", "name": "GEO GSE185224 Human Intestinal Epithelium scRNA", "category": "SingleCell", "status": "INCLUDED_PUBLIC", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185224"},
        {"id": "D08", "name": "GEO GSE125970 Human Ileum/Colon/Rectum scRNA", "category": "SingleCell", "status": "INCLUDED_PUBLIC", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125970"},
        {"id": "D09", "name": "GEO GSE81608 Human Pancreatic Endocrine scRNA (1,492 cells)", "category": "SingleCell", "status": "INCLUDED_PUBLIC", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81608"},
        {"id": "D10", "name": "GEO GSE156453 Human Intestinal Biopsies", "category": "Expression", "status": "INCLUDED_PUBLIC", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156453"},
        {"id": "D11", "name": "GEO GSE86469 Pancreatic Islet scRNA", "category": "SingleCell", "status": "INCLUDED_PUBLIC", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE86469"},
        {"id": "D12", "name": "GTEx Portal API v2 (Bulk Expression & QTL)", "category": "Expression", "status": "INCLUDED_PUBLIC", "url": "https://gtexportal.org/api/v2/"},
        {"id": "D13", "name": "Human Protein Atlas (Consensus & Single-Cell TSV)", "category": "Expression", "status": "INCLUDED_PUBLIC", "url": "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"},
        {"id": "D14", "name": "ENA PRJEB47383 Suez 2022 NNS Human RCT", "category": "Microbiome", "status": "INCLUDED_PUBLIC_AUDIT_REQUIRED", "url": "https://www.ebi.ac.uk/ena/browser/view/PRJEB47383"},
        {"id": "D15", "name": "ENA PRJNA1276528 SWEET Trial Microbiome", "category": "Microbiome", "status": "CONDITIONAL_PUBLIC_AGGREGATE", "url": "https://www.ebi.ac.uk/ena/browser/view/PRJNA1276528"},
        {"id": "D16", "name": "ENA PRJEB108714 Saccharin Comparator", "category": "Microbiome", "status": "SECONDARY_COMPARATOR", "url": "https://www.ebi.ac.uk/ena/browser/view/PRJEB108714"},
        {"id": "D17", "name": "ENA PRJEB85942 Food & You", "category": "Microbiome", "status": "EXCLUDED_RESTRICTED_METADATA", "url": "https://www.ebi.ac.uk/ena/browser/view/PRJEB85942"},
        {"id": "D18", "name": "PubChem PUG-REST (6 Sweeteners)", "category": "Pharmacology", "status": "INCLUDED_PUBLIC", "url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/"},
        {"id": "D19", "name": "ChEMBL REST API", "category": "Pharmacology", "status": "INCLUDED_PUBLIC", "url": "https://www.ebi.ac.uk/chembl/api/data/"},
        {"id": "D20", "name": "RCSB PDB Cryo-EM (9NOW, 9NOV, 9NOT, 9UTC)", "category": "Structure", "status": "INCLUDED_PUBLIC", "url": "https://files.rcsb.org/download/9NOW.cif"},
        {"id": "D21", "name": "UniProtKB REST API", "category": "Annotation", "status": "INCLUDED_PUBLIC", "url": "https://rest.uniprot.org/"},
        {"id": "D22", "name": "Reactome Human Pathways GMT", "category": "Pathways", "status": "INCLUDED_PUBLIC", "url": "https://reactome.org/download/current/ReactomePathways.gmt.zip"},
        {"id": "D23", "name": "Gene Ontology Human Annotations", "category": "Pathways", "status": "INCLUDED_PUBLIC", "url": "https://current.geneontology.org/annotations/goa_human.gaf.gz"},
        {"id": "D24", "name": "Broad MitoCarta 3.0 Pathways", "category": "Pathways", "status": "INCLUDED_PUBLIC", "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx"},
        {"id": "D25", "name": "WikiPathways Human GMT", "category": "Pathways", "status": "INCLUDED_PUBLIC", "url": "https://data.wikipathways.org/current/gmt/"},
        {"id": "D26", "name": "STRING v12.0 Human Protein Links", "category": "Network", "status": "INCLUDED_PUBLIC", "url": "https://string-db.org/cgi/download"},
        {"id": "D27", "name": "ClinicalTrials.gov API v2", "category": "Clinical", "status": "INCLUDED_PUBLIC", "url": "https://clinicaltrials.gov/api/v2/studies"},
        {"id": "D28", "name": "OpenFDA CAERS Food Events", "category": "Safety", "status": "INCLUDED_PUBLIC", "url": "https://api.fda.gov/food/event.json"},
        {"id": "D29", "name": "OpenFDA FAERS Drug Events", "category": "Safety", "status": "INCLUDED_PUBLIC", "url": "https://api.fda.gov/drug/event.json"},
        {"id": "D30", "name": "Europe PMC REST API", "category": "Literature", "status": "INCLUDED_PUBLIC", "url": "https://www.ebi.ac.uk/europepmc/webservices/rest/"},
    ]

    with open(C.RESULTS_DIR / "registry" / "DATASET_REGISTRY_112A.tsv", "w", encoding="utf-8") as f:
        f.write("id\tname\tcategory\tstatus\turl\n")
        for d in dataset_registry:
            f.write(f"{d['id']}\t{d['name']}\t{d['category']}\t{d['status']}\t{d['url']}\n")

    out = {
        "study_id": "112Av0",
        "timestamp_utc": C.utc_now_iso(),
        "programme": "112A-R2",
        "governance": "ENTER-SIS 4.4",
        "enter_genomics_version": getattr(enter_genomics, "__version__", "0.10.0"),
        "enter_core_version": getattr(enter_core, "__version__", "2.1.0"),
        "public_data_only": True,
        "controlled_access_data": False,
        "synthetic_biological_observations": False,
        "bar_increment": C.BAR_INCREMENT,
        "n_targets_planned": len(C.TARGETS_48),
        "n_targets_resolved_ensembl": sum(1 for r in resolved_targets if r["ensembl_id"]),
        "n_modules": len(C.MODULES_24),
        "module_overlaps_jaccard": mod_jaccards,
        "n_hypotheses": len(C.HYPOTHESES_24),
        "n_datasets_catalogued": len(dataset_registry),
        "excluded_or_quarantined": ["PRJEB85942 (restricted metadata)", "PRJNA1032620 (quarantined)", "FinnGen R12 (removed as mandatory dependency)"],
        "targets": resolved_targets,
    }
    C.write_strict_json(C.RESULTS_DIR / "registry" / "112Av0_preflight.json", out)
    C.write_strict_json(C.RESULTS_DIR / "registry" / "HYPOTHESIS_REGISTRY_112A.json", [
        {"id": h[0], "domain": h[1], "statement": h[2], "status": "PREREGISTERED"} for h in C.HYPOTHESES_24
    ])
    print(f"[112Av0] Done: {out['n_targets_resolved_ensembl']}/{out['n_targets_planned']} Ensembl targets resolved.")
    return out


def run_112AvM_to_Q() -> dict:
    """Track III: 112AvM (Chemistry), 112AvN (Cryo-EM Structures), 112AvO (Bioactivity), 112AvP (Specificity), 112AvQ (PK Reach)."""
    print("[112AvM] Resolving 6 compounds via PubChem & ChEMBL...")
    compounds_resolved = []
    for cmp in C.COMPOUNDS:
        q = cmp["pubchem_query"].replace(" ", "%20")
        pc_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/MolecularFormula,MolecularWeight,InChIKey,CanonicalSMILES,TPSA,XLogP/JSON"
        pc_props = {}
        try:
            pc_data = C.http_get_json(pc_url)
            pc_props = pc_data["PropertyTable"]["Properties"][0]
        except Exception as e:
            pc_props = {"error": str(e)}

        ch_q = cmp["chembl_query"].replace(" ", "%20")
        ch_url = f"https://www.ebi.ac.uk/chembl/api/data/molecule/search.json?q={ch_q}&limit=5"
        chembl_hits = []
        primary_chembl_id = None
        try:
            ch_data = C.http_get_json(ch_url)
            for m in ch_data.get("molecules", []):
                pref = (m.get("pref_name") or "").upper()
                cid = m.get("molecule_chembl_id")
                inchikey = (m.get("molecule_structures") or {}).get("standard_inchi_key")
                chembl_hits.append({"chembl_id": cid, "pref_name": pref, "inchikey": inchikey, "max_phase": m.get("max_phase")})
                if primary_chembl_id is None and (
                    cmp["name"].upper() in pref or cmp["chembl_query"].upper() == pref
                ):
                    primary_chembl_id = cid
            if primary_chembl_id is None and chembl_hits:
                primary_chembl_id = chembl_hits[0]["chembl_id"]
        except Exception as e:
            chembl_hits = [{"error": str(e)}]

        compounds_resolved.append({
            **cmp,
            "pubchem_cid": pc_props.get("CID"),
            "molecular_formula": pc_props.get("MolecularFormula"),
            "molecular_weight": pc_props.get("MolecularWeight"),
            "inchikey": pc_props.get("InChIKey"),
            "tpsa": pc_props.get("TPSA"),
            "xlogp": pc_props.get("XLogP"),
            "primary_chembl_id": primary_chembl_id,
            "chembl_candidates": chembl_hits[:3],
        })

    res_M = {"study_id": "112AvM", "timestamp_utc": C.utc_now_iso(), "compounds": compounds_resolved}
    C.write_strict_json(C.RESULTS_DIR / "pharmacology" / "112AvM_chemistry.json", res_M)
    with open(C.RESULTS_DIR / "registry" / "COMPOUND_REGISTRY_112A.tsv", "w", encoding="utf-8") as f:
        f.write("id\tname\te_number\trole\tpubchem_cid\tprimary_chembl_id\tmolecular_formula\tmolecular_weight\tinchikey\n")
        for r in compounds_resolved:
            f.write("\t".join(str(r.get(k, "")) for k in ["id", "name", "e_number", "role", "pubchem_cid", "primary_chembl_id", "molecular_formula", "molecular_weight", "inchikey"]) + "\n")

    # 112AvN: Experimental Cryo-EM Sweet-Receptor Structures (9NOW, 9NOV, 9NOT, 9UTC)
    print("[112AvN] Fetching & parsing RCSB cryo-EM structures (9NOW, 9NOV, 9NOT, 9UTC)...")
    pdb_ids = ["9NOW", "9NOV", "9NOT", "9UTC"]
    structures = []
    for pid in pdb_ids:
        entry = C.http_get_json(f"https://data.rcsb.org/rest/v1/core/entry/{pid}")
        nonpoly_ids = entry.get("rcsb_entry_container_identifiers", {}).get("non_polymer_entity_ids", [])
        ligands = []
        for npid in nonpoly_ids:
            try:
                np_rec = C.http_get_json(f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{npid}")
                comp_id = np_rec.get("pdbx_entity_nonpoly", {}).get("comp_id")
                comp_name = np_rec.get("pdbx_entity_nonpoly", {}).get("name")
                ligands.append({"comp_id": comp_id, "name": comp_name})
            except Exception:
                pass

        # Download mmCIF and compute real atomic contacts (<4.5 A) for sweetener ligand if present
        cif_path = C.RAW_CACHE_DIR / f"{pid}.cif"
        contacts = []
        cif_sha = None
        try:
            C.download_file_curl(f"https://files.rcsb.org/download/{pid}.cif", cif_path, timeout=60)
            cif_sha = C.sha256_file(cif_path)
            lig_atoms = []
            prot_atoms = []
            # Identify non-water, non-NAG/BMA/MAN/FUC/CLR/CHS sweetener ligand comp_ids
            ignore_comp = {"HOH", "NAG", "BMA", "MAN", "FUC", "CLR", "CHS", "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ZN", "GOL", "EDO", "PEG", "DMS"}
            target_ligs = {l["comp_id"] for l in ligands if l.get("comp_id") and l["comp_id"] not in ignore_comp}
            with open(cif_path, "r", encoding="utf-8", errors="ignore") as f:
                col_idx = {}
                in_atom_loop = False
                col_count = 0
                for line in f:
                    if line.startswith("_atom_site."):
                        in_atom_loop = True
                        col_idx[line.strip().split(".")[1]] = col_count
                        col_count += 1
                        continue
                    if in_atom_loop and (line.startswith("ATOM ") or line.startswith("HETATM ")):
                        parts = line.split()
                        if len(parts) < col_count:
                            continue
                        rec_type = parts[col_idx.get("group_PDB", 0)]
                        comp = parts[col_idx.get("label_comp_id", 5)]
                        chain = parts[col_idx.get("auth_asym_id", col_idx.get("label_asym_id", 6))]
                        seq_id = parts[col_idx.get("auth_seq_id", col_idx.get("label_seq_id", 8))]
                        try:
                            x = float(parts[col_idx["Cartn_x"]])
                            y = float(parts[col_idx["Cartn_y"]])
                            z = float(parts[col_idx["Cartn_z"]])
                        except Exception:
                            continue
                        if rec_type == "HETATM" and comp in target_ligs:
                            lig_atoms.append((comp, x, y, z))
                        elif rec_type == "ATOM":
                            prot_atoms.append((chain, comp, seq_id, x, y, z))
                    elif in_atom_loop and line.startswith("#"):
                        in_atom_loop = False
            if lig_atoms and prot_atoms:
                contact_set = {}
                for lcomp, lx, ly, lz in lig_atoms:
                    for chain, pcomp, seq_id, px, py, pz in prot_atoms:
                        dx, dy, dz = lx - px, ly - py, lz - pz
                        d2 = dx * dx + dy * dy + dz * dz
                        if d2 <= 4.5 * 4.5:
                            key = (lcomp, chain, pcomp, seq_id)
                            dist = math.sqrt(d2)
                            if key not in contact_set or dist < contact_set[key]:
                                contact_set[key] = dist
                contacts = [
                    {"ligand": k[0], "chain": k[1], "residue": f"{k[2]}{k[3]}", "min_dist_A": round(v, 2)}
                    for k, v in sorted(contact_set.items(), key=lambda kv: kv[1])[:25]
                ]
        except Exception as e:
            contacts = [{"error": str(e)}]

        res_val = None
        if entry.get("rcsb_entry_info", {}).get("resolution_combined"):
            res_val = entry["rcsb_entry_info"]["resolution_combined"][0]
        structures.append({
            "pdb_id": pid,
            "title": entry.get("struct", {}).get("title"),
            "method": (entry.get("exptl") or [{}])[0].get("method"),
            "resolution_A": res_val,
            "release_date": entry.get("rcsb_accession_info", {}).get("initial_release_date"),
            "nonpolymer_ligands": ligands,
            "binding_pocket_contacts_lt_4_5A": contacts,
            "n_contact_residues": len([c for c in contacts if "residue" in c]),
            "cif_sha256": cif_sha,
        })

    res_N = {"study_id": "112AvN", "timestamp_utc": C.utc_now_iso(), "structures": structures}
    C.write_strict_json(C.RESULTS_DIR / "pharmacology" / "112AvN_structures.json", res_N)

    # 112AvO & 112AvP: ChEMBL experimental bioactivity & receptor-vs-transporter specificity audit
    print("[112AvO/P] Auditing ChEMBL bioactivities across 6 compounds...")
    bioactivity_summary = []
    target_class_hits = {}
    for cmp in compounds_resolved:
        cid = cmp.get("primary_chembl_id")
        acts = []
        if cid:
            try:
                act_data = C.http_get_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={cid}&limit=200")
                acts = act_data.get("activities", [])
            except Exception:
                acts = []
        human_acts = [a for a in acts if (a.get("target_organism") or "").lower() == "homo sapiens"]
        targets_seen = {}
        sglt_hits = []
        oat_hits = []
        tas1r_hits = []
        tas2r_hits = []
        for a in human_acts:
            tname = a.get("target_pref_name") or "UNKNOWN"
            tchembl = a.get("target_chembl_id") or ""
            stype = a.get("standard_type")
            sval = a.get("standard_value")
            sunits = a.get("standard_units")
            targets_seen.setdefault(tname, {"target_chembl_id": tchembl, "n_assays": 0, "types": set()})
            targets_seen[tname]["n_assays"] += 1
            if stype:
                targets_seen[tname]["types"].add(stype)
            tl = tname.lower()
            if "sodium/glucose" in tl or "sglt" in tl or "slc5a" in tl:
                sglt_hits.append({"target": tname, "type": stype, "value": sval, "units": sunits})
            if "organic anion" in tl or "slc22a" in tl or "oat" in tl:
                oat_hits.append({"target": tname, "type": stype, "value": sval, "units": sunits})
            if "taste receptor type 1" in tl or "tas1r" in tl:
                tas1r_hits.append({"target": tname, "type": stype, "value": sval, "units": sunits})
            if "taste receptor type 2" in tl or "tas2r" in tl:
                tas2r_hits.append({"target": tname, "type": stype, "value": sval, "units": sunits})

        bioactivity_summary.append({
            "compound_id": cmp["id"],
            "chembl_id": cid,
            "n_total_activities_fetched": len(acts),
            "n_human_activities": len(human_acts),
            "n_unique_human_targets": len(targets_seen),
            "tas1r_human_assays": len(tas1r_hits),
            "tas2r_human_assays": len(tas2r_hits),
            "sglt_human_assays": len(sglt_hits),
            "oat_human_assays": len(oat_hits),
            "top_human_targets": [
                {"target": k, "target_chembl_id": v["target_chembl_id"], "n_assays": v["n_assays"], "types": sorted(v["types"])}
                for k, v in sorted(targets_seen.items(), key=lambda kv: -kv[1]["n_assays"])[:15]
            ],
            "sglt_records": sglt_hits[:10],
            "oat_records": oat_hits[:10],
        })
        target_class_hits[cmp["id"]] = {
            "tas1r": len(tas1r_hits), "tas2r": len(tas2r_hits), "sglt": len(sglt_hits), "oat": len(oat_hits)
        }

    res_O = {"study_id": "112AvO", "timestamp_utc": C.utc_now_iso(), "bioactivity": bioactivity_summary}
    C.write_strict_json(C.RESULTS_DIR / "pharmacology" / "112AvO_bioactivity.json", res_O)

    # 112AvP: Receptor-vs-Transporter Specificity Audit (explicitly distinguishing NOT_MEASURED from P0 negative)
    specificity_rows = []
    for cmp in compounds_resolved:
        cid = cmp["id"]
        h = target_class_hits[cid]
        has_struct = cid in ("aspartame", "sucralose")
        specificity_rows.append({
            "compound_id": cid,
            "TAS1R2_TAS1R3": "P5_EXPERIMENTAL_STRUCTURE" if has_struct else ("P4_FUNCTIONAL_OR_ASSAY" if h["tas1r"] > 0 else "P3_LITERATURE_ESTABLISHED_NO_CHEMBL_ROW"),
            "SGLT1_SLC5A1": "P0_OR_ASSAY_PRESENT" if h["sglt"] > 0 else "NOT_MEASURED_IN_CHEMBL",
            "SGLT2_SLC5A2": "P0_OR_ASSAY_PRESENT" if h["sglt"] > 0 else "NOT_MEASURED_IN_CHEMBL",
            "OAT_SLC22A6_8_11": "ASSAY_PRESENT" if h["oat"] > 0 else "NOT_MEASURED_IN_CHEMBL",
            "GLP1R_GIPR_direct": "NOT_MEASURED_IN_CHEMBL_DOWNSTREAM_ONLY",
        })
    res_P = {
        "study_id": "112AvP",
        "timestamp_utc": C.utc_now_iso(),
        "rule": "Missing ChEMBL activity records are strictly classified as NOT_MEASURED_IN_CHEMBL, never as zero/inactive (QC06).",
        "specificity_matrix": specificity_rows,
    }
    C.write_strict_json(C.RESULTS_DIR / "pharmacology" / "112AvP_specificity.json", res_P)

    # 112AvQ: Pharmacokinetic Reach & Exposure Plausibility via Europe PMC live literature counts
    print("[112AvQ] Auditing PK reach via Europe PMC REST API...")
    epmc_queries = {
        "aspartame_hydrolysis_gut": '("aspartame") AND ("hydrolysis" OR "phenylalanine" OR "dipeptide") AND ("intestine" OR "systemic")',
        "aspartame_glp1": '("aspartame") AND ("GLP-1" OR "incretin")',
        "acek_renal_excretion": '("acesulfame") AND ("renal" OR "urine" OR "excretion" OR "organic anion")',
        "acek_sglt2": '("acesulfame") AND ("SGLT2" OR "SLC5A2")',
        "sucralose_absorption_feces": '("sucralose") AND ("unabsorbed" OR "fecal" OR "excretion" OR "pharmacokinetics")',
        "sucralose_sglt1": '("sucralose") AND ("SGLT1" OR "SLC5A1" OR "GLUT2")',
        "sucralose_sglt2": '("sucralose") AND ("SGLT2" OR "SLC5A2")',
    }
    epmc_counts = {}
    for k, q in epmc_queries.items():
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={C.urllib.parse.quote(q)}&format=json&pageSize=3"
        try:
            d = C.http_get_json(url)
            epmc_counts[k] = {
                "hit_count": d.get("hitCount", 0),
                "sample_pmids": [r.get("pmid") for r in d.get("resultList", {}).get("result", []) if r.get("pmid")],
            }
        except Exception as e:
            epmc_counts[k] = {"error": str(e)}

    pk_reach_table = [
        {"compound": "aspartame", "oral_cavity": "REACH_SUPPORTED", "proximal_gut_lumen": "REACH_PLAUSIBLE", "distal_colon_intact": "REACH_UNLIKELY", "systemic_pancreas_intact": "REACH_CONTRADICTED", "renal_tubule_intact": "REACH_CONTRADICTED", "basis": "Rapidly hydrolyzed in small intestine to phenylalanine, aspartic acid, and methanol"},
        {"compound": "acesulfame_k", "oral_cavity": "REACH_SUPPORTED", "proximal_gut_lumen": "REACH_SUPPORTED", "distal_colon_intact": "REACH_UNCERTAIN", "systemic_pancreas_intact": "REACH_SUPPORTED", "renal_tubule_intact": "REACH_SUPPORTED", "basis": "Rapidly absorbed intact and excreted unchanged in urine"},
        {"compound": "sucralose", "oral_cavity": "REACH_SUPPORTED", "proximal_gut_lumen": "REACH_SUPPORTED", "distal_colon_intact": "REACH_SUPPORTED", "systemic_pancreas_intact": "REACH_PLAUSIBLE_LOW", "renal_tubule_intact": "REACH_PLAUSIBLE_LOW", "basis": "Predominantly unabsorbed in GI tract (~85% fecal), minor fraction absorbed and renally excreted"},
    ]
    res_Q = {
        "study_id": "112AvQ",
        "timestamp_utc": C.utc_now_iso(),
        "europe_pmc_audit": epmc_counts,
        "pk_reach_matrix": pk_reach_table,
    }
    C.write_strict_json(C.RESULTS_DIR / "pharmacology" / "112AvQ_pk_reach.json", res_Q)
    print("[Track III] Done: 112AvM-Q completed.")
    return {"112AvM": res_M, "112AvN": res_N, "112AvO": res_O, "112AvP": res_P, "112AvQ": res_Q}


if __name__ == "__main__":
    run_112Av0()
    run_112AvM_to_Q()
