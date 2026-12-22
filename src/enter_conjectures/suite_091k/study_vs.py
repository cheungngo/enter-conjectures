"""091KvS: Ortholog Retention and Cross-Species Expression Conservation (NCBI gene_orthologs + AnAge + GTEx Brain Controls)."""
from __future__ import annotations

import gzip
import zipfile
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import EXTENSION_12_MODULES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import load_gtex_v10_median_tpm
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091kvs() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvS"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvS", "field": "AnAge_expression", "sentinel": bot_miss("CROSS_SPECIES_EXPRESSION_UNAVAILABLE"), "reason": "AnAge supplies species life-history records only; ORTHOLOG_RETENTION != EXPRESSION_CONSERVATION != LONGEVITY_CAUSATION."},
    ]

    hinfo_dl = download_file("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz", "NCBI/Homo_sapiens.gene_info.gz")
    ortho_dl = download_file("https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz", "NCBI/gene_orthologs.gz", max_bytes=200 * 1024 * 1024)
    anage_dl = download_file("https://genomics.senescence.info/species/dataset.zip", "AnAge/dataset.zip")
    gtex_dl = download_file("https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz", "GTEx_v10/GTEx_v10_gene_median_tpm.gct.gz")

    # Map Human GeneID -> Symbol
    id2sym: dict[str, str] = {}
    if hinfo_dl["ok"]:
        with gzip.open(hinfo_dl["path"], "rt", encoding="utf-8", errors="replace") as fh:
            fh.readline()
            for line in fh:
                parts = line.split("\t")
                if len(parts) > 9 and parts[0] == "9606" and parts[9] == "protein-coding":
                    id2sym[parts[1]] = parts[2].upper()

    # Count distinct ortholog species per human protein-coding gene (tax_id == 9606)
    sym_species_cnt: dict[str, int] = {}
    if ortho_dl["ok"] and id2sym:
        with gzip.open(ortho_dl["path"], "rt", encoding="utf-8", errors="replace") as fh:
            fh.readline()
            for line in fh:
                parts = line.split("\t")
                if len(parts) >= 5 and parts[0] == "9606":
                    gid = parts[1]
                    if gid in id2sym:
                        s = id2sym[gid]
                        sym_species_cnt[s] = sym_species_cnt.get(s, 0) + 1

    # Brain-expressed control set from GTEx v10 (median cortical TPM >= 5.0)
    brain_expressed: set[str] = set()
    if gtex_dl["ok"]:
        gtex = load_gtex_v10_median_tpm(gtex_dl["path"])
        bcols = [c for c in gtex.columns if str(c).startswith(("Brain_", "Brain - "))]
        brain_expressed = set(gtex.index[gtex[bcols].median(axis=1) >= 5.0])

    frozen = load_frozen_091j_modules()["modules"]
    ab_genes = set(g for mid, m in frozen.items() if m["family"] in ("A_Plasticity", "B_Cytoskeletal_ECM") for g in m["genes"])
    ab_vals = [sym_species_cnt[g] for g in ab_genes if g in sym_species_cnt]
    genome_vals = list(sym_species_cnt.values())
    brain_ctrl_vals = [sym_species_cnt[g] for g in (brain_expressed - ab_genes) if g in sym_species_cnt]

    p_vs_genome = float(stats.mannwhitneyu(ab_vals, genome_vals, alternative="greater").pvalue) if (len(ab_vals) >= 5 and len(genome_vals) >= 50) else 1.0
    p_vs_brain = float(stats.mannwhitneyu(ab_vals, brain_ctrl_vals, alternative="greater").pvalue) if (len(ab_vals) >= 5 and len(brain_ctrl_vals) >= 50) else 1.0

    # Per-module conservation table
    mod_rows = []
    for mid, mdef in {**frozen, **EXTENSION_12_MODULES}.items():
        vals = [sym_species_cnt[g] for g in mdef["genes"] if g in sym_species_cnt]
        mod_rows.append({"module_id": mid, "family": mdef["family"], "n_mapped": len(vals), "median_ortholog_species": float(np.median(vals)) if vals else 0.0})
    pd.DataFrame(mod_rows).to_csv(res_dir / "091KvS_36module_ortholog_conservation.csv", index=False)

    n_anage_species = 0
    if anage_dl["ok"]:
        with zipfile.ZipFile(anage_dl["path"], "r") as z:
            for nm in z.namelist():
                if nm.endswith(".txt"):
                    n_anage_species = len(z.read(nm).decode("utf-8", errors="replace").splitlines()) - 1
                    break

    # Cross-species expression summary from 091KvA (pig vs human iPSC)
    va_p = get_results_dir() / "091KvA" / "091KvA_results.json"
    pig_ipsc_rho = None
    if va_p.exists():
        import json
        pig_ipsc_rho = json.loads(va_p.read_text(encoding="utf-8")).get("summary", {}).get("pig_vs_human_ipsc_concordance", {}).get("rho")

    summary = {
        "n_human_protein_coding_mapped": len(sym_species_cnt),
        "family_AB_median_orthologs": float(np.median(ab_vals)) if ab_vals else 0.0,
        "genome_median_orthologs": float(np.median(genome_vals)) if genome_vals else 0.0,
        "brain_ctrl_median_orthologs": float(np.median(brain_ctrl_vals)) if brain_ctrl_vals else 0.0,
        "p_AB_gt_genome": p_vs_genome,
        "p_AB_gt_brain_ctrl": p_vs_brain,
        "anage_species_records": n_anage_species,
        "pig_vs_human_ipsc_rho": pig_ipsc_rho,
    }
    c37 = "SUPPORTED_REPLICATED" if p_vs_brain < 0.05 else "NOT_SUPPORTED"
    c38 = "SUPPORTED_REPLICATED" if (isinstance(pig_ipsc_rho, float) and pig_ipsc_rho > 0.35) else "NOT_SUPPORTED"
    claims = [
        {"claim_id": "K37", "study": "091KvS", "final_classification": c37, "evidence_note": f"Family A+B median orthologs={summary['family_AB_median_orthologs']} vs genome={summary['genome_median_orthologs']} (p={p_vs_genome:.2e}), vs GTEx brain-expressed controls={summary['brain_ctrl_median_orthologs']} (p={p_vs_brain:.3f}). Replicates 091JvK falsification."},
        {"claim_id": "K38", "study": "091KvS", "final_classification": c38, "evidence_note": f"Measured cross-species expression concordance (pig cortex GSE172074 vs human iPSC) rho={pig_ipsc_rho}; ortholog retention does not guarantee expression generalization."},
    ]
    env = make_study_envelope(
        "091KvS", "Ortholog Retention and Cross-Species Expression Conservation", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"ortho_sha256": ortho_dl.get("sha256", "")},
        ["091KvS/091KvS_36module_ortholog_conservation.csv", "091KvS/091KvS_results.json"],
    )
    write_strict_json(res_dir / "091KvS_results.json", env)
    return env
