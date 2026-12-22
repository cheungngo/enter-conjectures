"""Study 011Cv0 — Public Dataset Registry, Frozen 24-Module Lock & Dependency Auditor."""
from __future__ import annotations

import gzip
import zipfile
from pathlib import Path
from typing import Any

import networkx as nx
import numpy as np
import pandas as pd

from .common import ENTER_GENOMICS_VERSIONS
from .config import (
    GOVERNANCE_FLAGS,
    KNOWN_ALIASES,
    MODULE_DEFINITIONS,
    PRIORITY_GENES,
    ensure_dirs,
    get_cache_dir,
    get_data_dir,
    get_out_dir,
)
from .provenance import fetch_url, make_witness, write_strict_json

CORE_REFERENCE_URLS = {
    "R02_MitoPathways3": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx",
    "R05_ReactomeGMT": "https://reactome.org/download/current/ReactomePathways.gmt.zip",
    "R06_NCBI_GeneInfo": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "E20_GTEx_v10_Medians": "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
}


def _parse_mitopathways(path: Path) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    if not path.exists():
        return out
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 3:
        return out
    headers = lines[0].split("\t")
    cols: list[list[str]] = [[] for _ in headers]
    for line in lines[2:]:
        parts = line.split("\t")
        for i, val in enumerate(parts):
            if i < len(cols) and val.strip():
                cols[i].append(val.strip())
    for h, genes in zip(headers, cols):
        if h.strip():
            out[h.strip()] = sorted(set(genes))
    return out


def _parse_reactome_gmt_zip(path: Path) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    if not path.exists():
        return out
    with zipfile.ZipFile(path) as zf:
        gmt_names = [n for n in zf.namelist() if n.endswith(".gmt")]
        if not gmt_names:
            return out
        with zf.open(gmt_names[0]) as f:
            for raw in f:
                parts = raw.decode("utf-8", errors="ignore").rstrip("\n").split("\t")
                if len(parts) >= 3:
                    out[parts[0]] = [g.strip() for g in parts[2:] if g.strip()]
    return out


def _parse_ncbi_gene_info(path: Path) -> tuple[dict[str, str], dict[str, dict[str, Any]]]:
    alias_to_canon: dict[str, str] = {}
    symbol_meta: dict[str, dict[str, Any]] = {}
    if not path.exists():
        return alias_to_canon, symbol_meta
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        header = f.readline().lstrip("#").strip().split("\t")
        idx_sym = header.index("Symbol") if "Symbol" in header else 2
        idx_syn = header.index("Synonyms") if "Synonyms" in header else 4
        idx_chr = header.index("chromosome") if "chromosome" in header else 6
        idx_type = header.index("type_of_gene") if "type_of_gene" in header else 9
        idx_dbx = header.index("dbXrefs") if "dbXrefs" in header else 5
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(idx_sym, idx_syn, idx_chr, idx_type, idx_dbx):
                continue
            sym = parts[idx_sym].strip()
            gtype = parts[idx_type].strip()
            chrom = parts[idx_chr].strip()
            ensg = ""
            for xref in parts[idx_dbx].split("|"):
                if xref.startswith("Ensembl:"):
                    ensg = xref.split("Ensembl:", 1)[1]
                    break
            symbol_meta[sym] = {"symbol": sym, "chromosome": chrom, "type": gtype, "ensembl_id": ensg}
            syns = parts[idx_syn].strip()
            if syns and syns != "-":
                for s in syns.split("|"):
                    s = s.strip()
                    if s and s not in symbol_meta and s not in alias_to_canon:
                        alias_to_canon[s] = sym
    for old, new in KNOWN_ALIASES.items():
        alias_to_canon[old] = new
    return alias_to_canon, symbol_meta


def run() -> dict[str, Any]:
    data_dir = get_data_dir()
    cache_dir = get_cache_dir()
    out_dir = get_out_dir()
    s_out = out_dir / "011Cv0"
    ensure_dirs(data_dir, cache_dir, out_dir, s_out)

    manifest_rows = []
    bot_misses = []
    local_paths: dict[str, Path] = {}
    for rid, url in CORE_REFERENCE_URLS.items():
        fname = url.split("/")[-1]
        dest = cache_dir / f"{rid}_{fname}"
        rec = fetch_url(url, dest, timeout=180)
        rec["resource_id"] = rid
        manifest_rows.append(rec)
        if rec["bot_miss"]:
            bot_misses.append({"study": "011Cv0", "resource_id": rid, "sentinel": rec["bot_miss"], "url": url})
        else:
            local_paths[rid] = dest

    mito_paths = _parse_mitopathways(local_paths.get("R02_MitoPathways3", Path("/nonexistent")))
    reactome = _parse_reactome_gmt_zip(local_paths.get("R05_ReactomeGMT", Path("/nonexistent")))
    alias_map, symbol_meta = _parse_ncbi_gene_info(local_paths.get("R06_NCBI_GeneInfo", Path("/nonexistent")))

    # Freeze 24 modules from anchor seeds + MitoCarta 3.0 / Reactome expansion
    frozen_modules: dict[str, dict[str, Any]] = {}
    all_module_genes: set[str] = set()
    for mid, spec in MODULE_DEFINITIONS.items():
        genes = list(spec["anchors"])
        source_detail = "curated_anchors"
        if "mitocarta_pathway" in spec and mito_paths:
            kw = spec["mitocarta_pathway"].lower()
            for pname, pgenes in mito_paths.items():
                if kw in pname.lower():
                    genes.extend(pgenes[:60])
                    source_detail = f"MitoCarta3.0:{pname}"
                    break
        elif "reactome_keyword" in spec and reactome:
            kw = spec["reactome_keyword"].lower()
            for pname, pgenes in reactome.items():
                if kw in pname.lower() and 8 <= len(pgenes) <= 150:
                    genes.extend(pgenes[:60])
                    source_detail = f"Reactome:{pname}"
                    break
        # Canonicalize via NCBI gene_info
        canon_genes = []
        for g in genes:
            cg = alias_map.get(g, g)
            if cg not in canon_genes:
                canon_genes.append(cg)
        frozen_modules[mid] = {
            "id": mid,
            "name": spec["name"],
            "family": spec["family"],
            "source": source_detail,
            "n_genes": len(canon_genes),
            "genes": canon_genes,
            "anchors": spec["anchors"],
        }
        all_module_genes.update(canon_genes)

    # Parse GTEx v10 median TPM for brain expression universe & matched negative controls
    gtex_path = local_paths.get("E20_GTEx_v10_Medians")
    brain_expr_df = pd.DataFrame()
    neg_control_panels: dict[str, list[str]] = {}
    if gtex_path and gtex_path.exists():
        gtex = pd.read_csv(gtex_path, sep="\t", skiprows=2, compression="gzip")
        brain_cols = [c for c in gtex.columns if ("brain" in c.lower())]
        gtex["symbol_canon"] = gtex["Description"].map(lambda s: alias_map.get(str(s), str(s)))
        gtex["brain_median_tpm"] = gtex[brain_cols].median(axis=1)
        gtex_dedup = gtex.sort_values("brain_median_tpm", ascending=False).drop_duplicates("symbol_canon")
        brain_expr_df = gtex_dedup[["symbol_canon", "brain_median_tpm"] + brain_cols].set_index("symbol_canon")
        # Save compact GTEx v10 brain median table for downstream studies
        brain_expr_df.to_csv(cache_dir / "gtex_v10_brain_medians.csv.gz", compression="gzip")

        # Build 500 expression-matched negative-control gene panels (size=25 each)
        pc_pool = [
            g for g in brain_expr_df.index
            if g not in all_module_genes
            and symbol_meta.get(g, {}).get("type") == "protein-coding"
            and brain_expr_df.loc[g, "brain_median_tpm"] >= 1.0
        ]
        rng = np.random.default_rng(20260110)
        if len(pc_pool) >= 50:
            for i in range(500):
                chosen = rng.choice(pc_pool, size=25, replace=False).tolist()
                neg_control_panels[f"NC_{i+1:03d}"] = chosen

    # Gene alias ledger for all module + priority genes
    alias_rows = []
    for g in sorted(all_module_genes | set(PRIORITY_GENES)):
        meta = symbol_meta.get(g, {})
        old_names = [k for k, v in KNOWN_ALIASES.items() if v == g]
        alias_rows.append({
            "canonical_symbol": g,
            "known_aliases": "|".join(old_names),
            "chromosome": meta.get("chromosome", "UNKNOWN"),
            "type_of_gene": meta.get("type", "UNKNOWN"),
            "ensembl_id": meta.get("ensembl_id", ""),
            "brain_median_tpm_gtex_v10": (
                float(brain_expr_df.loc[g, "brain_median_tpm"])
                if (not brain_expr_df.empty and g in brain_expr_df.index) else None
            ),
        })
    pd.DataFrame(alias_rows).to_csv(s_out / "011Cv0_GENE_ALIAS_LEDGER.csv", index=False)

    # Phenotype dictionary enforcing strict phenotype quarantine
    pheno_rows = [
        {"variable": "age_at_diagnosis", "dataset_examples": "Zhang_2025_GWAS", "definition": "Chronological age when ASD diagnosis was recorded (GenomicSEM latent factors)", "prohibited_substitution": "Cannot be substituted by age_at_death or pubertal_stage"},
        {"variable": "age_at_death", "dataset_examples": "Velmeshev_2019;GSE28521;GSE64018;GSE102741;GSE53162", "definition": "Chronological age at postmortem tissue collection", "prohibited_substitution": "Cannot be used as an ASD Build/Refine subtype label"},
        {"variable": "developmental_stage", "dataset_examples": "BrainSpan;GSE30272", "definition": "Cross-sectional prenatal/postnatal chronological age of neurotypical brain tissue", "prohibited_substitution": "Cannot be interpreted as longitudinal within-individual progression"},
        {"variable": "chronological_age_report", "dataset_examples": "OpenFDA_FAERS", "definition": "Reported patient age category (A01-A06) in spontaneous adverse event reports", "prohibited_substitution": "Cannot be treated as measured pubertal status or drug contraindication"},
        {"variable": "molecular_dimension", "dataset_examples": "All_expression_cohorts", "definition": "Continuous Build/Refine pathway expression score", "prohibited_substitution": "Cannot be called clinically validated ASD subtype without external diagnosis-age labels"},
    ]
    pd.DataFrame(pheno_rows).to_csv(s_out / "011Cv0_PHENOTYPE_DICTIONARY.csv", index=False)
    pd.DataFrame(manifest_rows).to_csv(s_out / "011Cv0_DATASET_MANIFEST.csv", index=False)
    pd.DataFrame(bot_misses).to_csv(s_out / "011Cv0_BOT_MISS_LEDGER.csv", index=False)

    # Save frozen modules + 500 negative controls
    write_strict_json(s_out / "011Cv0_FROZEN_MODULES.json", {
        "modules": frozen_modules,
        "n_modules": len(frozen_modules),
        "n_unique_genes": len(all_module_genes),
        "n_negative_control_panels": len(neg_control_panels),
    })
    write_strict_json(cache_dir / "011Cv0_NEGATIVE_CONTROLS_500.json", neg_control_panels)

    # Build dependency & potential brain-bank overlap GraphML
    G = nx.DiGraph()
    for mid, m in frozen_modules.items():
        G.add_node(mid, kind="module", family=m["family"], n_genes=m["n_genes"])
    for ds, bank in [
        ("Velmeshev_2019", "ATP_NIH_NeuroBioBank"),
        ("GSE28521", "ATP_NICHD_Harvard"),
        ("GSE64018", "ATP_NIH_NeuroBioBank"),
        ("GSE102741", "NICHD_Brain_Bank"),
        ("GSE53162", "ATP_NICHD_Harvard"),
    ]:
        G.add_node(ds, kind="postmortem_cohort", brain_bank=bank)
    G.add_edge("GSE28521", "GSE53162", relation="potential_shared_brain_bank_donors")
    G.add_edge("Velmeshev_2019", "GSE64018", relation="potential_shared_brain_bank_donors")
    nx.write_graphml(G, s_out / "011Cv0_SAMPLE_OVERLAP.graphml")

    witness = make_witness(
        study_id="011Cv0",
        title="Public Dataset Registry, Frozen 24-Module Lock and Dependency Auditor",
        status="COMPLETED",
        metrics={
            "n_modules_frozen": len(frozen_modules),
            "n_unique_module_genes": len(all_module_genes),
            "n_mitocarta_pathways_parsed": len(mito_paths),
            "n_reactome_pathways_parsed": len(reactome),
            "n_ncbi_genes_indexed": len(symbol_meta),
            "n_gtex_v10_brain_genes": int(len(brain_expr_df)),
            "n_negative_control_panels": len(neg_control_panels),
            "enter_genomics_versions": ENTER_GENOMICS_VERSIONS,
        },
        datasets_used=list(local_paths.keys()),
        enter_genomics_algos=["enter_core", "enter_coloc", "enter_cell", "enter_spatial", "cgr_enter"],
        bot_misses=bot_misses,
        outputs=[
            "011Cv0/011Cv0_DATASET_MANIFEST.csv",
            "011Cv0/011Cv0_FROZEN_MODULES.json",
            "011Cv0/011Cv0_GENE_ALIAS_LEDGER.csv",
            "011Cv0/011Cv0_PHENOTYPE_DICTIONARY.csv",
            "011Cv0/011Cv0_SAMPLE_OVERLAP.graphml",
            "011Cv0/011Cv0_BOT_MISS_LEDGER.csv",
        ],
    )
    write_strict_json(s_out / "011Cv0_witness.json", witness)
    return witness
