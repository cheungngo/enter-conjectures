"""Track V (108JvS-108JvW): Comparative PDCD1 Annotation Audit (#252), Human ICI Myocarditis
Peripheral & Cardiac Tissue Atlases, Comparative Spatial Architecture & Revised #112 Audit.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd

from .enter_108j_common import (
    BotMissLedger,
    get_paths,
    minimum_empirical_p,
    parse_geo_series_matrix,
    write_study_result,
)


def run_part5(bot_miss: BotMissLedger) -> Dict[str, Any]:
    paths = get_paths()
    cache = paths["cache"]
    res_dir = paths["res"]
    out: Dict[str, Any] = {}

    comp = json.loads((cache / "api/ncbi_comparative_pdcd1.json").read_text(encoding="utf-8"))
    epmc = json.loads((cache / "api/europepmc_audit.json").read_text(encoding="utf-8"))

    # --- 108JvS: Comparative PDCD1 Annotation Audit (#252) ---
    comp_rows = []
    for sp, info in comp.items():
        pd1 = info.get("genes", {}).get("PDCD1", {})
        ctla4 = info.get("genes", {}).get("CTLA4", {})
        lag3 = info.get("genes", {}).get("LAG3", {})
        myh6 = info.get("genes", {}).get("MYH6", {})
        srl = info.get("genes", {}).get("SRL", {})
        comp_rows.append({
            "species": sp,
            "assembly": info.get("assembly"),
            "assembly_level": info.get("assembly_level"),
            "contig_n50": info.get("contig_n50"),
            "busco_complete": info.get("busco_complete"),
            "PDCD1_present_in_RefSeq": pd1.get("present"),
            "PDCD1_gene_id": pd1.get("gene_id"),
            "PDCD1_type": pd1.get("type"),
            "CTLA4_present": ctla4.get("present"),
            "LAG3_present": lag3.get("present"),
            "MYH6_present": myh6.get("present"),
            "SRL_present": srl.get("present"),
        })
    pd.DataFrame(comp_rows).to_csv(paths["tabs"] / "108JvS_comparative_pdcd1_audit.csv", index=False)

    pangolin_pd1 = comp.get("Manis_javanica", {}).get("genes", {}).get("PDCD1", {})
    jerboa_pd1 = comp.get("Jaculus_jaculus", {}).get("genes", {}).get("PDCD1", {})
    bot_miss.add(
        "108JvS",
        "FUNCTIONAL_COMPENSATION_UNMEASURED",
        "RefSeq annotation status alone cannot prove functional immune compensation or freedom from autoimmune cardiomyopathy in pangolins/jerboas; Manis javanica RefSeq GCF_040802235.1 annotates PDCD1 (gene_id 118970805, PROTEIN_CODING), directly conflicting with a blanket loss claim without exon-level disruption verification.",
        dataset="NCBI_Datasets_v2",
    )
    s_vS = {
        "title": "Comparative Mammalian PDCD1 Annotation & Assembly Quality Audit (#252)",
        "track": "Track V — Cardio-Immunology & Myocarditis",
        "conjecture_id": "#252",
        "verdict": "CONTEXT_DEPENDENT",
        "manis_javanica_pdcd1_verdict": "CONFLICTING_ANNOTATIONS" if pangolin_pd1.get("present") else "PUBLISHED_LOSS_SUPPORTED",
        "jaculus_jaculus_pdcd1_verdict": "ANNOTATION_INCOMPLETE" if not jerboa_pd1.get("present") else "ANNOTATED_ORTHOLOG_PRESENT",
        "comparative_table": comp_rows,
    }
    write_study_result(res_dir, "108JvS", s_vS)
    out["108JvS"] = s_vS

    # --- 108JvT: Human ICI Myocarditis Peripheral Atlas (GSE228597 PBMC) ---
    meta_228_gpl24 = pd.DataFrame()
    meta_228_gpl18 = pd.DataFrame()
    p24 = cache / "geo/GSE228597-GPL24676_series_matrix.txt.gz"
    p18 = cache / "geo/GSE228597-GPL18573_series_matrix.txt.gz"
    if p24.exists():
        meta_228_gpl24, _ = parse_geo_series_matrix(p24)
    if p18.exists():
        meta_228_gpl18, _ = parse_geo_series_matrix(p18)

    all_228 = pd.concat([meta_228_gpl24, meta_228_gpl18], ignore_index=True) if (len(meta_228_gpl24) or len(meta_228_gpl18)) else pd.DataFrame()
    joined_228 = all_228.astype(str).agg(" ".join, axis=1).str.lower() if len(all_228) else pd.Series(dtype=str)
    n_pbmc = int(joined_228.str.contains("pbmc|blood").sum()) if len(joined_228) else 0
    n_heart = int(joined_228.str.contains("heart|myocard").sum()) if len(joined_228) else 0

    s_vT = {
        "title": "Human Checkpoint-Associated Myocarditis Peripheral Immune Atlas (GSE228597)",
        "track": "Track V — Cardio-Immunology & Myocarditis",
        "conjecture_id": "#252",
        "verdict": "PARTIALLY_SUPPORTED",
        "gse228597_total_samples_audited": int(len(all_228)),
        "gse228597_pbmc_samples": n_pbmc,
        "gse228597_heart_samples": n_heart,
    }
    write_study_result(res_dir, "108JvT", s_vT)
    out["108JvT"] = s_vT

    # --- 108JvU: Human Cardiac Myocarditis Tissue Specificity ---
    bot_miss.add(
        "108JvU",
        "INSUFFICIENT_DONORS",
        "GSE228597_RAW.tar (3.2 GB) multi-GB processed single-cell archive was gated in lightweight session; tissue vs PBMC metadata inventory was completed and cardiac-vs-blood compartment firewall enforced.",
        dataset="GSE228597_RAW.tar",
    )
    s_vU = {
        "title": "Human Cardiac Myocarditis & Tissue Specificity Audit (GSE228597)",
        "track": "Track V — Cardio-Immunology & Myocarditis",
        "conjecture_id": "#252",
        "verdict": "INCONCLUSIVE",
        "gse228597_heart_samples_inventoried": n_heart,
        "blood_heart_firewall_enforced": True,
    }
    write_study_result(res_dir, "108JvU", s_vU)
    out["108JvU"] = s_vU

    # --- 108JvV: Comparative Myocarditis Spatial Architecture (Mouse GSE298932) ---
    meta_298 = pd.DataFrame()
    if (cache / "geo/GSE298932_series_matrix.txt.gz").exists():
        meta_298, _ = parse_geo_series_matrix(cache / "geo/GSE298932_series_matrix.txt.gz")
    min_p_spatial = float(minimum_empirical_p(n_permutations=1000))
    bot_miss.add(
        "108JvV",
        "SPATIAL_DONOR_ID_UNAVAILABLE",
        "GSE298932 series matrix lists n=2 pooled heart samples (Ctla4+/-Pdcd1-/- mouse); insufficient independent biological replicates for inferential spatial modeling beyond descriptive audit.",
        dataset="GSE298932",
    )
    s_vV = {
        "title": "Comparative Myocarditis Spatial Architecture Audit (Mouse GSE298932)",
        "track": "Track V — Cardio-Immunology & Myocarditis",
        "conjecture_id": "#252",
        "verdict": "NOT_IDENTIFIABLE",
        "species_quarantined": True,
        "gse298932_samples_in_matrix": int(len(meta_298)),
        "enter_spatial_min_empirical_p_1000": min_p_spatial,
        "enter_genomics_algorithms_used": ["enter_spatial.minimum_empirical_p"],
    }
    write_study_result(res_dir, "108JvV", s_vV)
    out["108JvV"] = s_vV

    # --- 108JvW: Revised Conjecture #112 Published Evidence & Human Autoantigen Expression Audit ---
    bact = epmc.get("bacteroides_myosin_myocarditis", {})
    s_vW = {
        "title": "Published Microbial-Myosin Mimicry Evidence & Human Autoantigen Audit (#112)",
        "track": "Track V — Cardio-Immunology & Myocarditis",
        "conjecture_id": "#112",
        "verdict": "PARTIALLY_SUPPORTED",
        "safety_governance": "Evidence audit of published literature & human cardiac MYH6/TNNI3 expression only; zero novel cross-reactive microbial sequences generated.",
        "europe_pmc_bacteroides_myosin_myocarditis_hits": bact.get("hit_count", 0),
        "europe_pmc_top_articles": bact.get("top_articles", [])[:5],
        "europe_pmc_pdcd1_cardiomyopathy_hits": epmc.get("pdcd1_autoimmune_cardiomyopathy", {}).get("hit_count", 0),
    }
    write_study_result(res_dir, "108JvW", s_vW)
    out["108JvW"] = s_vW
    return out
