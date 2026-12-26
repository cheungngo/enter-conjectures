#!/usr/bin/env python3
"""Persistent Live Open-Access Public Dataset Fetcher for Unified 48-Study Revision-2 Suite (rSup001-rSup048 R2).

Stores compact filtered/compressed public files (~115 MB total) in WORK_DIR / 'cache_all_r2'
using resilient curl --max-time / --retry commands with Google-Agent User-Agent.
"""
from __future__ import annotations

import os

import gzip
import hashlib
import json
import subprocess
import time
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Set

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
WORK_DIR = Path(os.environ.get("RSUP_WORK_DIR", ".")).resolve()
CACHE_DIR = WORK_DIR / "cache_all_r2"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
TMP_SCRATCH = Path(os.environ.get("RSUP_SCRATCH_DIR", str(WORK_DIR / "rsup_r2_scratch")))
TMP_SCRATCH.mkdir(parents=True, exist_ok=True)


def curl_json(url: str, max_time: int = 15) -> Any:
    cmd = ["curl", "-fsSL", "--retry", "2", "--max-time", str(max_time), "-A", UA, url]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return json.loads(res.stdout)


def download_if_needed(name: str, url: str, filename: str) -> Dict[str, Any]:
    dest = CACHE_DIR / filename
    if dest.exists() and dest.stat().st_size > 100:
        h = hashlib.sha256(dest.read_bytes()).hexdigest()
        return {"name": name, "url": url, "path": str(dest), "bytes": dest.stat().st_size, "sha256": h, "status": "CACHED"}
    t0 = time.time()
    cmd = ["curl", "-fsSL", "--retry", "3", "--retry-delay", "1", "--max-time", "90", "-A", UA, "-o", str(dest), url]
    subprocess.run(cmd, check=True)
    total = dest.stat().st_size
    h = hashlib.sha256(dest.read_bytes()).hexdigest()
    print(f"[OK] {name}: {total/1e6:.2f} MB in {round(time.time() - t0, 2)}s")
    return {"name": name, "url": url, "path": str(dest), "bytes": total, "sha256": h, "status": "DOWNLOADED"}


def stream_sfn_splicing_filtered(url: str, target_genes: Set[str], out_name: str) -> Dict[str, Any]:
    dest = CACHE_DIR / out_name
    if dest.exists() and dest.stat().st_size > 200:
        return {"name": out_name, "url": url, "path": str(dest), "bytes": dest.stat().st_size, "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(), "status": "CACHED"}
    tmp_gz = TMP_SCRATCH / "_tmp_sfn_psi.tab.gz"
    subprocess.run(["curl", "-fsSL", "--retry", "3", "--max-time", "120", "-A", UA, "-o", str(tmp_gz), url], check=True)
    kept: List[str] = []
    n_lines = 0
    with gzip.open(tmp_gz, "rt", encoding="utf-8", errors="ignore") as gz:
        for line in gz:
            n_lines += 1
            if n_lines == 1:
                kept.append(line)
                continue
            tab_idx = line.find("\t")
            gene = line[:tab_idx].strip().upper() if tab_idx > 0 else ""
            if gene in target_genes:
                kept.append(line)
    tmp_gz.unlink(missing_ok=True)
    dest.write_text("".join(kept), encoding="utf-8")
    print(f"[OK] Streamed SFN splicing {out_name}: scanned {n_lines-1} events, kept {len(kept)-1} target events")
    return {"name": out_name, "url": url, "path": str(dest), "bytes": dest.stat().st_size, "scanned_events": n_lines - 1, "kept_events": len(kept) - 1, "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(), "status": "STREAM_FILTERED"}


def stream_bryois_filtered(cell_label: str, zenodo_file: str, target_ensgs: Dict[str, str], out_name: str) -> Dict[str, Any]:
    dest = CACHE_DIR / out_name
    url = f"https://zenodo.org/records/7276971/files/{zenodo_file}?download=1"
    if dest.exists() and dest.stat().st_size > 40:
        return {"name": out_name, "url": url, "path": str(dest), "bytes": dest.stat().st_size, "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(), "status": "CACHED"}
    tmp_gz = TMP_SCRATCH / f"_tmp_{zenodo_file}"
    subprocess.run(["curl", "-fsSL", "--retry", "3", "--max-time", "120", "-A", UA, "-o", str(tmp_gz), url], check=True)
    kept: List[str] = ["gene_id\tsymbol\tsnp_id\tdist_tss\tpval\tbeta\tcell_type\n"]
    n_lines = 0
    with gzip.open(tmp_gz, "rt", encoding="utf-8", errors="ignore") as gz:
        for line in gz:
            n_lines += 1
            ls = line.strip()
            if not ls:
                continue
            parts = ls.split()
            gid = parts[0].split(".")[0]
            matched_sym = None
            for ensg, sym in target_ensgs.items():
                if ensg in gid or gid == sym or gid.startswith(sym + "_"):
                    matched_sym = sym
                    break
            if matched_sym is not None and len(parts) >= 5:
                kept.append(f"{parts[0]}\t{matched_sym}\t{parts[1]}\t{parts[2]}\t{parts[3]}\t{parts[4]}\t{cell_label}\n")
    tmp_gz.unlink(missing_ok=True)
    dest.write_text("".join(kept), encoding="utf-8")
    print(f"[OK] Bryois {out_name}: scanned {n_lines} rows, kept {len(kept)-1} target snRNA cis-eQTLs")
    return {"name": out_name, "url": url, "path": str(dest), "bytes": dest.stat().st_size, "scanned_rows": n_lines, "kept_rows": len(kept) - 1, "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(), "status": "STREAM_FILTERED"}


def fetch_faers_active_comparators() -> Dict[str, Any]:
    dest = CACHE_DIR / "openfda_faers_active_comparators_r2.json"
    if dest.exists() and dest.stat().st_size > 400:
        return {"name": "OpenFDA_FAERS_ActiveComparators_R2", "path": str(dest), "bytes": dest.stat().st_size, "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(), "status": "CACHED"}

    agents = [
        ("BERBERINE", 'patient.drug.medicinalproduct:"BERBERINE"', ["BERBERINE"]),
        ("SEMAGLUTIDE", 'patient.drug.medicinalproduct:"SEMAGLUTIDE"', ["SEMAGLUTIDE", "OZEMPIC", "WEGOVY", "RYBELSUS"]),
        ("METFORMIN", 'patient.drug.openfda.generic_name:"METFORMIN"', ["METFORMIN"]),
        ("PYRIDOXINE", 'patient.drug.medicinalproduct:"PYRIDOXINE"', ["PYRIDOXINE"]),
        ("PYRIDOXAL_PHOSPHATE", 'patient.drug.medicinalproduct:"PYRIDOXAL"', ["PYRIDOXAL"]),
        ("LITHIUM", 'patient.drug.openfda.generic_name:"LITHIUM"', ["LITHIUM"]),
        ("LAMOTRIGINE", 'patient.drug.openfda.generic_name:"LAMOTRIGINE"', ["LAMOTRIGINE"]),
        ("ASHWAGANDHA", 'patient.drug.medicinalproduct:"ASHWAGANDHA"', ["ASHWAGANDHA", "WITHANIA"]),
        ("TURMERIC", 'patient.drug.medicinalproduct:"TURMERIC"', ["TURMERIC", "CURCUMIN"]),
        ("SILYMARIN", 'patient.drug.medicinalproduct:"MILK+THISTLE"', ["MILK THISTLE", "SILYMARIN", "SILIBININ"]),
        ("DEXTROMETHORPHAN_SOLO", 'patient.drug.openfda.generic_name:"DEXTROMETHORPHAN"', ["DEXTROMETHORPHAN"]),
        ("DXM_PLUS_BUPROPION_CYP2D6I", 'patient.drug.openfda.generic_name:"DEXTROMETHORPHAN"+AND+patient.drug.openfda.generic_name:"BUPROPION"', ["DEXTROMETHORPHAN", "AUVELITY"]),
        ("DXM_PLUS_FLUOXETINE_CYP2D6I", 'patient.drug.openfda.generic_name:"DEXTROMETHORPHAN"+AND+patient.drug.openfda.generic_name:"FLUOXETINE"', ["DEXTROMETHORPHAN"]),
    ]
    neuro_terms = {"NEUROPATHY", "PARAESTHESIA", "HYPOAESTHESIA", "TREMOR", "SEROTONIN", "CONFUSIONAL", "ATAXIA", "SOMNOLENCE", "AGITATION", "HALLUCINATION", "DIZZINESS", "SEIZURE"}
    hep_terms = {"HEPATITIS", "LIVER", "HEPATIC", "JAUNDICE", "TRANSAMINASES", "ALANINE", "ASPARTATE", "CHOLESTASIS", "BILIRUBIN"}
    gi_met_terms = {"NAUSEA", "VOMITING", "DIARRHOEA", "PANCREATITIS", "HYPOGLYCAEMIA", "ABDOMINAL", "LACTIC"}
    renal_terms = {"RENAL", "CREATININE", "NEPHROGENIC", "KIDNEY", "POLYURIA", "HYPOTHYROIDISM"}

    faers_out: Dict[str, Any] = {}
    for label, q_expr, substrs in agents:
        parts = q_expr.split("+AND+")
        q_final = "+AND+".join(urllib.parse.quote(p.replace("+", " ")) for p in parts)
        records = []
        total_db = 0
        for skip in (0, 100):
            url = f"https://api.fda.gov/drug/event.json?search={q_final}&limit=100&skip={skip}"
            try:
                raw = curl_json(url, max_time=12)
                total_db = int(raw["meta"]["results"]["total"])
                records.extend(raw["results"])
            except Exception:
                break
        n_tot = len(records)
        n_ps = n_ps_neuro = n_ps_hep = n_ps_gi = n_ps_renal = n_all_neuro = n_all_hep = 0
        for rec in records:
            p = rec["patient"] if "patient" in rec else {}
            drugs = p["drug"] if "drug" in p else []
            rxns = p["reaction"] if "reaction" in p else []
            rxn_blob = " ".join(str(r["reactionmeddrapt"]).upper() for r in rxns if "reactionmeddrapt" in r)
            has_neuro = any(t in rxn_blob for t in neuro_terms)
            has_hep = any(t in rxn_blob for t in hep_terms)
            has_gi = any(t in rxn_blob for t in gi_met_terms)
            has_renal = any(t in rxn_blob for t in renal_terms)
            if has_neuro:
                n_all_neuro += 1
            if has_hep:
                n_all_hep += 1
            is_true_ps = False
            for d in drugs:
                mp = str(d["medicinalproduct"]).upper() if "medicinalproduct" in d else ""
                gns = " ".join(d["openfda"]["generic_name"]).upper() if ("openfda" in d and "generic_name" in d["openfda"]) else ""
                if any(s in mp or s in gns for s in substrs):
                    if "drugcharacterization" in d and str(d["drugcharacterization"]) == "1":
                        is_true_ps = True
                        break
            if is_true_ps:
                n_ps += 1
                if has_neuro:
                    n_ps_neuro += 1
                if has_hep:
                    n_ps_hep += 1
                if has_gi:
                    n_ps_gi += 1
                if has_renal:
                    n_ps_renal += 1
        faers_out[label] = {
            "query": q_expr,
            "total_faers_reports": total_db,
            "n_sampled": n_tot,
            "n_true_ps": n_ps,
            "true_ps_rate": round(n_ps / n_tot, 4) if n_tot > 0 else None,
            "n_ps_neuro": n_ps_neuro,
            "n_ps_hepatic": n_ps_hep,
            "n_ps_gi_metabolic": n_ps_gi,
            "n_ps_renal_thyroid": n_ps_renal,
            "n_all_neuro": n_all_neuro,
            "n_all_hepatic": n_all_hep,
        }
        print(f"  [FAERS] {label}: total={total_db:,}, sampled={n_tot}, true_ps={n_ps} ({faers_out[label]['true_ps_rate']})")
    dest.write_text(json.dumps(faers_out, indent=2), encoding="utf-8")
    return {"name": "OpenFDA_FAERS_ActiveComparators_R2", "path": str(dest), "bytes": dest.stat().st_size, "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(), "status": "DOWNLOADED"}


def fetch_ensembl_orthology_and_anage() -> Dict[str, Any]:
    anage_rec = download_if_needed("AnAge_Build15_Mammalian_Longevity", "https://genomics.senescence.info/species/dataset.zip", "anage_dataset.zip")
    orth_dest = CACHE_DIR / "ensembl_vertebrate_orthology_r2.json"
    if not orth_dest.exists():
        genes = ["SIRT5", "NAMPT", "ODC1", "EIF5A", "DOHH", "METTL5", "NFE2L2", "GPX4", "SLC7A11", "SRL", "ATP2A2", "FOXRED2", "PDCD1", "BRCA1", "BARD1", "SLC12A5", "SLC6A6", "ABAT"]
        target_species = {"mus_musculus", "rattus_norvegicus", "heterocephalus_glaber", "macaca_mulatta", "canis_lupus_familiaris", "gallus_gallus", "xenopus_tropicalis", "danio_rerio"}
        orth_out: Dict[str, Any] = {}
        for g in genes:
            url = f"https://rest.ensembl.org/homology/symbol/human/{g}?type=orthologues;content-type=application/json"
            try:
                raw = curl_json(url, max_time=15)
                homs = raw["data"][0]["homologies"] if ("data" in raw and raw["data"] and "homologies" in raw["data"][0]) else []
                sp_map: Dict[str, float] = {}
                for h in homs:
                    tgt = h["target"] if "target" in h else {}
                    sp = tgt["species"] if "species" in tgt else None
                    if sp in target_species:
                        perc = float(tgt["perc_id"]) if "perc_id" in tgt else 0.0
                        cur_p = sp_map[sp] if sp in sp_map else 0.0
                        sp_map[sp] = max(cur_p, perc)
                orth_out[g] = {
                    "n_total_orthologues": len(homs),
                    "n_panel8_species_retained": len(sp_map),
                    "species_perc_id": sp_map,
                    "xenopus_retained": "xenopus_tropicalis" in sp_map,
                    "naked_mole_rat_perc_id": sp_map["heterocephalus_glaber"] if "heterocephalus_glaber" in sp_map else None,
                }
                print(f"  [Orthology] {g}: total={len(homs)}, panel8={len(sp_map)}/8, xenopus={'xenopus_tropicalis' in sp_map}")
            except Exception as e:
                orth_out[g] = {"error": str(e)}
        orth_dest.write_text(json.dumps(orth_out, indent=2), encoding="utf-8")
    return anage_rec


def main() -> None:
    manifest: List[Dict[str, Any]] = []
    manifest.append(download_if_needed("GEO_GSE241672_SFN_Metadata", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE241nnn/GSE241672/suppl/GSE241672_metadata_sample_description.txt.gz", "GSE241672_metadata_sample_description.txt.gz"))
    manifest.append(download_if_needed("GEO_GSE241672_SFN_GeneCounts", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE241nnn/GSE241672/suppl/GSE241672_gene_count.txt.gz", "GSE241672_gene_count.txt.gz"))
    sfn_splicing_targets = {
        "NFE2L2", "KEAP1", "NQO1", "GCLC", "GCLM", "HMOX1", "TXNRD1", "SRXN1", "SQSTM1",
        "GPX4", "SLC7A11", "OAS1", "OAS2", "OAS3", "RNASEL", "RTCB", "SIRT5", "SIRT1",
        "SRL", "LMNA", "NUP153", "NUP93", "MAPT", "UNC13A", "PDXK", "PNPO", "ABAT", "HDAC1",
        "ATP2A2", "ORAI1", "STIM1", "FOXRED2", "TXNDC16", "EIF5A", "DOHH", "ODC1", "SAT1", "METTL5", "CHCHD2"
    }
    manifest.append(stream_sfn_splicing_filtered(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE241nnn/GSE241672/suppl/GSE241672_INCLUSION_LEVELS_Sulfarophane_A549_MCF7.tab.gz",
        sfn_splicing_targets, "GSE241672_SFN_SplicingPSI_filtered.tsv"
    ))
    manifest.append(download_if_needed("GEO_GSE241672_SFN_SplicingMeta", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE241nnn/GSE241672/suppl/GSE241672_metadata_sample_description_forinclusionlevels.txt.gz", "GSE241672_metadata_sample_description_forinclusionlevels.txt.gz"))

    manifest.append(download_if_needed("GEO_GSE50244_SeriesMatrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50244/matrix/GSE50244_series_matrix.txt.gz", "GSE50244_series_matrix.txt.gz"))
    manifest.append(download_if_needed("GEO_GSE50244_Islet_GeneTMM", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50244/suppl/GSE50244_Genes_counts_TMM_NormLength_atLeastMAF5_expressed.txt.gz", "GSE50244_Genes_counts_TMM_NormLength_atLeastMAF5_expressed.txt.gz"))
    manifest.append(download_if_needed("GEO_GSE164416_SeriesMatrix", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164416/matrix/GSE164416_series_matrix.txt.gz", "GSE164416_series_matrix.txt.gz"))
    manifest.append(download_if_needed("GEO_GSE164416_Islet_HTSeq", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164416/suppl/GSE164416_DP_htseq_counts.txt.gz", "GSE164416_DP_htseq_counts.txt.gz"))

    manifest.append(download_if_needed("GEO_GSE268487_ProQuiSen_Counts", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_pro_qui_sen_ft_counts.txt.gz", "GSE268487_pro_qui_sen_ft_counts.txt.gz"))
    manifest.append(download_if_needed("GEO_GSE268487_SenVsPro_DE", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_sen_pro_out.txt.gz", "GSE268487_sen_pro_out.txt.gz"))
    manifest.append(download_if_needed("GEO_GSE268487_QuiVsPro_DE", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/GSE268487_qui_pro_out.txt.gz", "GSE268487_qui_pro_out.txt.gz"))

    manifest.append(download_if_needed("GEO_GSE28422_Muscle_Aging_Exercise", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28422/matrix/GSE28422_series_matrix.txt.gz", "GSE28422_series_matrix.txt.gz"))
    manifest.append(download_if_needed("GEO_GSE53987_Brain_3Region_Psych_205", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz", "GSE53987_series_matrix.txt.gz"))
    manifest.append(download_if_needed("GEO_GPL570_HG_U133_Plus_2_Annot", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", "GPL570.annot.gz"))

    for name, qtd in [
        ("QTD000266_GTEx_Heart_LV_ge", "QTD000266"),
        ("QTD000270_GTEx_Heart_LV_sQTL", "QTD000270"),
        ("QTD000281_GTEx_Muscle_ge", "QTD000281"),
        ("QTD000285_GTEx_Muscle_sQTL", "QTD000285"),
        ("QTD000316_GTEx_Pancreas_ge", "QTD000316"),
    ]:
        manifest.append(download_if_needed(name, f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/{qtd}/{qtd}.credible_sets.tsv.gz", f"{name}.credible_sets.tsv.gz"))

    manifest.append(download_if_needed("SpatialLIBD_151673_HexPositions", "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/151673/tissue_positions_list.txt", "SpatialLIBD_151673_positions.txt"))
    manifest.append(download_if_needed("SpatialLIBD_151673_Maynard_ManualLayers", "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/Analysis/Layer_Guesses/First_Round/" + urllib.parse.quote("spatialLIBD_layerGuesses_2019-12-19 17_14_24_151673.csv"), "SpatialLIBD_151673_manual_layers.csv"))

    chr6_targets = {"ENSG00000124523": "SIRT5", "ENSG00000244731": "C4A", "ENSG00000010704": "HFE", "ENSG00000137265": "IRF4"}
    chr12_targets = {"ENSG00000174437": "ATP2A2", "ENSG00000089127": "OAS1", "ENSG00000111424": "VDR", "ENSG00000111276": "CDKN1B"}
    chr16_targets = {"ENSG00000185739": "SRL", "ENSG00000183454": "GRIN2A", "ENSG00000180269": "GPR139", "ENSG00000089280": "FUS", "ENSG00000103257": "SLC7A5"}
    for cell_lbl, prefix in [
        ("Excitatory_Neurons", "Excitatory.neurons"),
        ("Inhibitory_Neurons", "Inhibitory.neurons"),
        ("Astrocytes", "Astrocytes"),
        ("Microglia", "Microglia"),
    ]:
        manifest.append(stream_bryois_filtered(cell_lbl, f"{prefix}.6.gz", chr6_targets, f"Bryois2022_{cell_lbl}_chr6_filtered.tsv"))
        manifest.append(stream_bryois_filtered(cell_lbl, f"{prefix}.12.gz", chr12_targets, f"Bryois2022_{cell_lbl}_chr12_filtered.tsv"))
        manifest.append(stream_bryois_filtered(cell_lbl, f"{prefix}.16.gz", chr16_targets, f"Bryois2022_{cell_lbl}_chr16_filtered.tsv"))

    manifest.append(fetch_faers_active_comparators())
    manifest.append(fetch_ensembl_orthology_and_anage())

    (CACHE_DIR / "rsup_all_r2_fetch_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\n[COMPLETE] Fetched & verified {len(manifest)} persistent R2 live streams in {CACHE_DIR}")


if __name__ == "__main__":
    main()
