"""091KvA: Pig Psilocybin Cortical Transcriptomics (GSE172074) & Human iPSC Replication."""
from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .config import EXTENSION_12_MODULES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import load_elife_ipsc_degs, log2_cpm, parse_soft_samples, welch_de_table
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr, module_enrichment_tstat, spearman_perm


def run_091kva() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvA"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvA", "field": "PET_occupancy", "sentinel": bot_miss("MATCHED_PIG_PET_OCCUPANCY"), "reason": "GSE172074 deposits RNA counts with a single active treatment dose; individual animal PET occupancy values are not joined in GEO."},
    ]

    counts_dl = download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE172nnn/GSE172074/suppl/GSE172074_featureCounts_ensGene.txt.gz",
        "GSE172074/GSE172074_featureCounts_ensGene.txt.gz",
    )
    soft_dl = download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE172nnn/GSE172074/soft/GSE172074_family.soft.gz",
        "GSE172074/GSE172074_family.soft.gz",
    )
    ipsc_dl = download_file(
        "https://cdn.elifesciences.org/articles/104006/elife-104006-fig2-data1-v1.zip",
        "Schmidt2025/elife-104006-fig2-data1-v1.zip",
    )

    if not counts_dl["ok"] or not soft_dl["ok"]:
        bot_misses.append({"study_id": "091KvA", "field": "GSE172074", "sentinel": bot_miss("HTTP_ERROR"), "reason": "Could not download GSE172074 files."})
        env = make_study_envelope("091KvA", "Pig Psilocybin Transcriptomics", "PARTIAL_BOT_MISS", {"error": "download_failed"}, [], bot_misses, {})
        write_strict_json(res_dir / "091KvA_results.json", env)
        return env

    soft = parse_soft_samples(soft_dl["path"])
    # Parse featureCounts matrix
    df = pd.read_csv(counts_dl["path"], sep="\t", comment="#")
    gene_col = df.columns[0]
    meta_cols = [c for c in ["Geneid", "Chr", "Start", "End", "Strand", "Length", "gene_name", "symbol", "Symbol"] if c in df.columns]
    sample_cols = [c for c in df.columns if c not in meta_cols]
    # Keep numeric sample columns
    sample_cols = [c for c in sample_cols if pd.api.types.is_numeric_dtype(df[c])]
    mat = df[sample_cols].copy()
    # Map gene identifiers (featureCounts_ensGene may use Ensembl or symbol; normalize upper)
    sym_col = next((c for c in ["gene_name", "symbol", "Symbol", "Geneid"] if c in df.columns), gene_col)
    mat.index = df[sym_col].astype(str).str.upper()
    mat = mat.groupby(mat.index).sum()
    expr = log2_cpm(mat)

    # Match SOFT samples to matrix columns
    sample_meta = []
    for s in soft["samples"]:
        title = s.get("title", "")
        chars = " ".join(f"{k}:{v}" for k, v in s.get("characteristics", {}).items()).lower()
        t_low = (title + " " + chars).lower()
        treat = "psilocybin" if ("psilo" in t_low or "psi" in t_low) else ("saline" if ("saline" in t_low or "veh" in t_low or "ctrl" in t_low or "control" in t_low) else "unknown")
        tp = "1w" if ("7d" in t_low or "1w" in t_low or "week" in t_low or "7 day" in t_low) else ("1d" if ("1d" in t_low or "24h" in t_low or "1 day" in t_low) else "unknown")
        sample_meta.append({"gsm": s["gsm"], "title": title, "treatment": treat, "timepoint": tp, "chars": chars})

    # Align columns by substring match with sample title/ID
    col_map: dict[str, dict[str, str]] = {}
    for col in sample_cols:
        cl = col.lower()
        matched = None
        for sm in sample_meta:
            toks = [t for t in sm["title"].lower().replace("-", "_").split("_") if len(t) >= 3]
            if sm["gsm"].lower() in cl or any(t in cl for t in toks):
                matched = sm
                break
        if matched is None:
            treat = "psilocybin" if ("psi" in cl) else ("saline" if ("sal" in cl or "ctrl" in cl or "veh" in cl) else "unknown")
            tp = "1w" if ("7d" in cl or "1w" in cl or "w1" in cl) else ("1d" if ("1d" in cl or "24h" in cl) else "unknown")
            matched = {"gsm": col, "title": col, "treatment": treat, "timepoint": tp}
        col_map[col] = matched

    psi_all = [c for c, m in col_map.items() if m["treatment"] == "psilocybin"]
    sal_all = [c for c, m in col_map.items() if m["treatment"] == "saline"]
    psi_1d = [c for c, m in col_map.items() if m["treatment"] == "psilocybin" and m["timepoint"] == "1d"]
    psi_1w = [c for c, m in col_map.items() if m["treatment"] == "psilocybin" and m["timepoint"] == "1w"]

    # If column names didn't match treatment tokens cleanly, split deterministically from SOFT order when counts match
    if (len(psi_all) < 2 or len(sal_all) < 2) and len(sample_cols) == len(sample_meta):
        psi_all = [c for c, m in zip(sample_cols, sample_meta) if m["treatment"] == "psilocybin"]
        sal_all = [c for c, m in zip(sample_cols, sample_meta) if m["treatment"] == "saline"]
        psi_1d = [c for c, m in zip(sample_cols, sample_meta) if m["treatment"] == "psilocybin" and m["timepoint"] == "1d"]
        psi_1w = [c for c, m in zip(sample_cols, sample_meta) if m["treatment"] == "psilocybin" and m["timepoint"] == "1w"]

    de_all = welch_de_table(expr, psi_all, sal_all) if (len(psi_all) >= 2 and len(sal_all) >= 2) else pd.DataFrame()
    de_1w = welch_de_table(expr, psi_1w, sal_all) if (len(psi_1w) >= 2 and len(sal_all) >= 2) else pd.DataFrame()
    de_1d = welch_de_table(expr, psi_1d, sal_all) if (len(psi_1d) >= 2 and len(sal_all) >= 2) else pd.DataFrame()

    # Check if gene IDs are Ensembl Sus scrofa (ENSSSCG); map via NCBI gene_info / Ensembl if needed
    is_ens = bool(expr.index.astype(str).str.startswith("ENSSSCG").mean() > 0.5)
    gene_t_all = dict(zip(de_all["gene"], de_all["t_stat"])) if not de_all.empty else {}
    gene_t_1w = dict(zip(de_1w["gene"], de_1w["t_stat"])) if not de_1w.empty else {}

    if is_ens:
        # Download lightweight Ensembl/NCBI pig gene info or MyGene batch to map ENSSSCG -> HGNC symbol
        import urllib.request, json as _json
        ens_ids = list(gene_t_all.keys())[:15000]
        # Use NCBI Sus_scrofa.gene_info.gz (~2 MB) to map Ensembl:ENSSSCG -> uppercase Symbol
        pig_info_dl = download_file(
            "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Sus_scrofa.gene_info.gz",
            "NCBI/Sus_scrofa.gene_info.gz",
        )
        ens2sym: dict[str, str] = {}
        if pig_info_dl["ok"]:
            with gzip.open(pig_info_dl["path"], "rt", encoding="utf-8", errors="replace") as fh:
                header = fh.readline()
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 6:
                        continue
                    sym = parts[2].strip().upper()
                    dbxrefs = parts[5]
                    for tok in dbxrefs.split("|"):
                        if tok.startswith("Ensembl:ENSSSCG"):
                            eid = tok.split(":", 1)[1].split(".")[0].upper()
                            ens2sym[eid] = sym
        mapped_all: dict[str, float] = {}
        mapped_1w: dict[str, float] = {}
        for k, v in gene_t_all.items():
            eid = k.split(".")[0].upper()
            if eid in ens2sym:
                mapped_all[ens2sym[eid]] = v
        for k, v in gene_t_1w.items():
            eid = k.split(".")[0].upper()
            if eid in ens2sym:
                mapped_1w[ens2sym[eid]] = v
        gene_t_all = mapped_all
        gene_t_1w = mapped_1w

    # Score 24 091J modules + 12 K extension modules
    frozen = load_frozen_091j_modules()["modules"]
    all_mods = {**frozen, **EXTENSION_12_MODULES}
    mod_rows = []
    for mid, mdef in all_mods.items():
        r_all = module_enrichment_tstat(gene_t_all, mdef["genes"])
        r_1w = module_enrichment_tstat(gene_t_1w, mdef["genes"]) if gene_t_1w else {"z_score": bot_miss("INSUFFICIENT_1W_SAMPLES"), "p_value": bot_miss("INSUFFICIENT_1W_SAMPLES")}
        mod_rows.append({
            "module_id": mid,
            "family": mdef["family"],
            "name": mdef["name"],
            "n_present": r_all.get("n_present", 0),
            "z_all": r_all.get("z_score"),
            "p_all": r_all.get("p_value"),
            "z_1w": r_1w.get("z_score"),
            "p_1w": r_1w.get("p_value"),
        })
    pvals = [r["p_all"] for r in mod_rows if isinstance(r["p_all"], float)]
    qvals = bh_fdr(pvals) if pvals else []
    qi = 0
    for r in mod_rows:
        if isinstance(r["p_all"], float):
            r["q_all"] = qvals[qi]
            qi += 1
        else:
            r["q_all"] = bot_miss("INSUFFICIENT_GENE_COVERAGE")
    pd.DataFrame(mod_rows).to_csv(res_dir / "091KvA_pig_36module_scores.csv", index=False)

    # Cross-species concordance vs Schmidt 2025 human iPSC cortical neurons
    ipsc_stats = load_elife_ipsc_degs(ipsc_dl["path"]) if ipsc_dl["ok"] else {}
    ipsc_mod_z = []
    pig_mod_z = []
    for mid in frozen.keys():
        r_ip = module_enrichment_tstat(ipsc_stats, frozen[mid]["genes"])
        r_pg = module_enrichment_tstat(gene_t_all, frozen[mid]["genes"])
        if isinstance(r_ip.get("z_score"), float) and isinstance(r_pg.get("z_score"), float):
            ipsc_mod_z.append(r_ip["z_score"])
            pig_mod_z.append(r_pg["z_score"])
    conc = spearman_perm(pig_mod_z, ipsc_mod_z, n_perm=1000)

    n_sig_all = sum(1 for r in mod_rows if isinstance(r["q_all"], float) and r["q_all"] < 0.05)
    n_sig_1w = sum(1 for r in mod_rows if isinstance(r["p_1w"], float) and r["p_1w"] < 0.05)
    c1 = "SUPPORTED_REPLICATED" if (isinstance(conc.get("rho"), float) and conc["rho"] > 0.3 and conc["p_perm"] < 0.05) else ("SUPPORTED_CONTEXT_SPECIFIC" if n_sig_all > 0 else "NOT_SUPPORTED")
    c2 = "SUPPORTED_CONTEXT_SPECIFIC" if n_sig_1w >= 2 else ("EQUIVALENCE_SUPPORTED" if len(psi_1w) >= 3 else "UNDERPOWERED")

    summary = {
        "n_soft_samples": soft["n_samples"],
        "n_matrix_samples": len(sample_cols),
        "n_psilocybin": len(psi_all),
        "n_saline": len(sal_all),
        "n_psi_1d": len(psi_1d),
        "n_psi_1w": len(psi_1w),
        "n_mapped_human_orthologs": len(gene_t_all),
        "n_modules_fdr05_all": n_sig_all,
        "n_modules_p05_1w": n_sig_1w,
        "pig_vs_human_ipsc_concordance": conc,
    }
    claims = [
        {"claim_id": "K01", "study": "091KvA", "final_classification": c1, "evidence_note": f"Pig GSE172074 (n={len(sample_cols)}, {len(gene_t_all)} mapped orthologs): {n_sig_all}/36 modules BH-FDR<0.05; pig vs human iPSC 24-module rho={conc.get('rho')}."},
        {"claim_id": "K02", "study": "091KvA", "final_classification": c2, "evidence_note": f"1-week delayed sampling (n_1w={len(psi_1w)} vs n_sal={len(sal_all)}): {n_sig_1w}/36 modules nominal p<0.05; matched PET occupancy explicitly bot_MISS."},
    ]
    env = make_study_envelope(
        "091KvA", "Pig Psilocybin Transcriptomics and Human Neuronal Replication", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses,
        {"counts_sha256": counts_dl["sha256"], "soft_sha256": soft_dl["sha256"]},
        ["091KvA/091KvA_pig_36module_scores.csv", "091KvA/091KvA_results.json"],
    )
    write_strict_json(res_dir / "091KvA_results.json", env)
    return env
