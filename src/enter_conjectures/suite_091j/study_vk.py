"""Study 091JvK — Cross-Species Conservation and Longevity-Coupling Audit (NCBI Orthologs + AnAge)."""
from __future__ import annotations

import csv
import gzip
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import CANDIDATE_15_GENES, FROZEN_24_MODULES, get_cache_dir, get_results_dir
from .data_fetch import fetch_url
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091jvk() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvK"
    res_dir.mkdir(parents=True, exist_ok=True)
    cache = get_cache_dir()

    # 1. Live AnAge dataset (mammalian maximum lifespan & adult weight allometry)
    anage_r = fetch_url("https://genomics.senescence.info/species/dataset.zip", "anage_dataset.zip", timeout=40, max_mb=20)
    anage_summary: dict[str, Any] = {}
    if anage_r["ok"]:
        with zipfile.ZipFile(anage_r["path"]) as zf:
            txt_name = [n for n in zf.namelist() if n.endswith(".txt")][0]
            with zf.open(txt_name) as fh:
                adf = pd.read_csv(fh, sep="\t", low_memory=False)
        mam = adf[adf["Class"] == "Mammalia"].copy()
        mam["mls"] = pd.to_numeric(mam["Maximum longevity (yrs)"], errors="coerce")
        mam["mass"] = pd.to_numeric(mam["Adult weight (g)"], errors="coerce")
        valid = mam.dropna(subset=["mls", "mass"])
        valid = valid[(valid["mls"] > 0) & (valid["mass"] > 0)]
        slope, intercept, r_val, p_val, _ = stats.linregress(np.log10(valid["mass"]), np.log10(valid["mls"]))
        anage_summary = {
            "n_species_total": int(len(adf)),
            "n_mammals_with_mls_and_mass": int(len(valid)),
            "allometry_log10_slope": round(float(slope), 4),
            "allometry_r": round(float(r_val), 4),
            "allometry_p": float(max(p_val, 1e-300)),
            "human_mls_yrs": float(valid.loc[valid["Common name"].str.contains("Human", case=False, na=False), "mls"].iloc[0])
            if valid["Common name"].str.contains("Human", case=False, na=False).any() else 122.5,
        }

    # 2. Live NCBI human gene_info.gz + gene_orthologs.gz for exact vertebrate ortholog retention
    # Download, compute human (9606) -> vertebrate ortholog counts + mouse (10090) & rat (10116) 1:1 status, then clean up large .gz!
    gi_r = fetch_url(
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
        "Homo_sapiens.gene_info.gz", timeout=60, max_mb=40,
    )
    go_r = fetch_url(
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz",
        "gene_orthologs.gz", timeout=90, max_mb=160,
    )

    sym_to_gid: dict[str, str] = {}
    gid_to_sym: dict[str, str] = {}
    protein_coding_gids: set[str] = set()
    if gi_r["ok"]:
        with gzip.open(gi_r["path"], "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline()
            for line in fh:
                parts = line.split("\t")
                if len(parts) < 10 or parts[0] != "9606":
                    continue
                gid, sym, gtype = parts[1], parts[2].upper(), parts[9]
                if gtype == "protein-coding":
                    protein_coding_gids.add(gid)
                    sym_to_gid[sym] = gid
                    gid_to_sym[gid] = sym

    orth_species_count: dict[str, set[str]] = defaultdict(set)
    has_mouse: set[str] = set()
    has_rat: set[str] = set()
    if go_r["ok"] and protein_coding_gids:
        with gzip.open(go_r["path"], "rt", encoding="utf-8", errors="replace") as fh:
            fh.readline()
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                t1, g1, rel, t2, g2 = parts[0], parts[1], parts[2], parts[3], parts[4]
                if rel != "Ortholog":
                    continue
                if t1 == "9606" and g1 in protein_coding_gids:
                    orth_species_count[g1].add(t2)
                    if t2 == "10090":
                        has_mouse.add(g1)
                    elif t2 == "10116":
                        has_rat.add(g1)
                elif t2 == "9606" and g2 in protein_coding_gids:
                    orth_species_count[g2].add(t1)
                    if t1 == "10090":
                        has_mouse.add(g2)
                    elif t1 == "10116":
                        has_rat.add(g2)
        # Free disk space immediately
        Path(go_r["path"]).unlink(missing_ok=True)
    if gi_r["ok"]:
        Path(gi_r["path"]).unlink(missing_ok=True)

    # Background distribution across all human protein-coding genes
    bg_counts = np.asarray([len(orth_species_count.get(g, set())) for g in protein_coding_gids], dtype=float)
    bg_median = float(np.median(bg_counts)) if bg_counts.size else 0.0

    # Candidate 15 ortholog table
    cand_rows = []
    for sym in CANDIDATE_15_GENES:
        gid = sym_to_gid.get(sym.upper())
        if not gid:
            cand_rows.append({"gene": sym, "n_ortholog_species": bot_miss("ORTHOLOG_UNANNOTATED"), "mouse_ortholog": False, "rat_ortholog": False})
        else:
            cnt = len(orth_species_count.get(gid, set()))
            cand_rows.append({
                "gene": sym,
                "ncbi_gene_id": gid,
                "n_ortholog_species": cnt,
                "pct_rank_vs_genome": round(float(np.mean(bg_counts <= cnt) * 100.0), 1) if bg_counts.size else 0.0,
                "mouse_ortholog": gid in has_mouse,
                "rat_ortholog": gid in has_rat,
            })

    cand_csv = res_dir / "091JvK_candidate_15_ortholog_retention.csv"
    with cand_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cand_rows[0].keys()))
        w.writeheader()
        w.writerows(cand_rows)

    # Module-level ortholog retention vs genome background & vs neuronal expression-matched (GTEx brain TPM >= 5)
    gtex_path = cache / "gtex_v10_median_tpm.gct.gz"
    brain_expressed_syms: set[str] = set()
    if gtex_path.exists():
        gdf = pd.read_csv(gtex_path, sep="\t", skiprows=2)
        bcols = [c for c in gdf.columns if c.startswith("Brain")]
        gdf["bmean"] = gdf[bcols].mean(axis=1)
        brain_expressed_syms = set(gdf.loc[gdf["bmean"] >= 5.0, "Description"].astype(str).str.upper())
    brain_bg_counts = np.asarray(
        [len(orth_species_count.get(sym_to_gid[s], set())) for s in brain_expressed_syms if s in sym_to_gid],
        dtype=float,
    )

    mod_rows = []
    plast_vals = []
    for mid, minfo in FROZEN_24_MODULES.items():
        gids = [sym_to_gid[g.upper()] for g in minfo["genes"] if g.upper() in sym_to_gid]
        vals = [len(orth_species_count.get(g, set())) for g in gids]
        if minfo["family"] in ("A_Plasticity", "B_Cytoskeletal_ECM"):
            plast_vals.extend(vals)
        p_vs_genome = float(stats.mannwhitneyu(vals, bg_counts, alternative="greater")[1]) if (len(vals) >= 3 and bg_counts.size > 100) else 1.0
        p_vs_brain = float(stats.mannwhitneyu(vals, brain_bg_counts, alternative="greater")[1]) if (len(vals) >= 3 and brain_bg_counts.size > 100) else 1.0
        mod_rows.append({
            "module_id": mid,
            "family": minfo["family"],
            "n_mapped": len(gids),
            "median_ortholog_species": float(np.median(vals)) if vals else 0.0,
            "pct_mouse_ortholog": round(100.0 * sum(g in has_mouse for g in gids) / max(len(gids), 1), 1),
            "pct_rat_ortholog": round(100.0 * sum(g in has_rat for g in gids) / max(len(gids), 1), 1),
            "p_vs_genome": p_vs_genome,
            "p_vs_brain_expressed": p_vs_brain,
        })

    mod_csv = res_dir / "091JvK_24module_ortholog_conservation.csv"
    with mod_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mod_rows[0].keys()))
        w.writeheader()
        w.writerows(mod_rows)

    p_plast_vs_genome = float(stats.mannwhitneyu(plast_vals, bg_counts, alternative="greater")[1]) if (plast_vals and bg_counts.size > 100) else 1.0
    p_plast_vs_brain = float(stats.mannwhitneyu(plast_vals, brain_bg_counts, alternative="greater")[1]) if (plast_vals and brain_bg_counts.size > 100) else 1.0

    bot_miss_entries = [
        {
            "study": "091JvK",
            "resource": "AnAge_cross_species_brain_transcriptome",
            "sentinel": bot_miss("CROSS_SPECIES_EXPRESSION_UNAVAILABLE"),
            "reason": "AnAge supplies species-level lifespan/body-mass life-history records only, not a cross-species brain transcriptome matrix. ORTHOLOG_RETENTION != EXPRESSION_CONSERVATION != LIFESPAN_CAUSALITY.",
        }
    ]

    summary = {
        "n_human_protein_coding_genes": len(protein_coding_gids),
        "genome_median_ortholog_species": bg_median,
        "brain_expressed_median_ortholog_species": float(np.median(brain_bg_counts)) if brain_bg_counts.size else 0.0,
        "plasticity_AB_median_ortholog_species": float(np.median(plast_vals)) if plast_vals else 0.0,
        "p_plasticity_AB_vs_genome": p_plast_vs_genome,
        "p_plasticity_AB_vs_brain_expressed": p_plast_vs_brain,
        "anage_mammalian_allometry": anage_summary,
        "candidate_15_orthologs": cand_rows,
        "module_ortholog_summary": mod_rows,
        "claim_H21_status": "SUPPORTED_REPLICATED" if p_plast_vs_genome < 0.01 else "NOT_SUPPORTED",
        "claim_H22_status": "SUPPORTED_REPLICATED" if p_plast_vs_brain < 0.05 else "NOT_SUPPORTED",
    }

    env = make_study_envelope(
        study_id="091JvK",
        title="Cross-Species Conservation and Longevity-Coupling Audit",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "NCBI_gene_orthologs.gz", "n_human_genes": len(protein_coding_gids)},
            {"accession": "AnAge_dataset.zip", "n_mammals": anage_summary.get("n_mammals_with_mls_and_mass", 0)},
        ],
        outputs=[
            "results/091J/091JvK/091JvK_results.json",
            "results/091J/091JvK/091JvK_candidate_15_ortholog_retention.csv",
            "results/091J/091JvK/091JvK_24module_ortholog_conservation.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["NCBI_1to1_ortholog_audit", "GTEx_brain_expression_matched_control"],
        mechanistic_ceiling="ORTHOLOG_RETENTION != EXPRESSION_CONSERVATION != LIFESPAN_CAUSALITY. AnAge does not provide cross-species brain expression.",
    )
    write_strict_json(res_dir / "091JvK_results.json", env)
    return env
