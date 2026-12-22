"""
Suite 104C — Track 0: Study 104Cv0 (Preflight Hydration, SHA-256 Registry & Frozen Module Crosswalk)
"""
from __future__ import annotations

import gzip
import json
import zipfile
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd

from enter_conjectures.suite_104c.common import (
    CACHE_DIR,
    CORE4_GENES,
    ENTER_GENOMICS_LOADED,
    ENTER_GENOMICS_VERSION,
    FROZEN_MODULES_CANONICAL,
    FROZEN_MODULES_DISJOINT,
    RESULTS_DIR,
    download_file,
    emit_study_result,
    record_bot_miss,
    sha256_file,
    write_strict_json,
)

REFERENCE_SOURCES = [
    {
        "id": "MitoCarta3_xls",
        "name": "Human MitoCarta 3.0 Inventory",
        "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls",
        "dest": CACHE_DIR / "Human.MitoCarta3.0.xls",
        "max_mb": 20.0,
    },
    {
        "id": "MitoPathways3_gmx",
        "name": "Human MitoPathways 3.0 GMX",
        "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx",
        "dest": CACHE_DIR / "Human.MitoPathways3.0.gmx",
        "max_mb": 5.0,
    },
    {
        "id": "Reactome_GMT",
        "name": "Reactome Pathways GMT",
        "url": "https://reactome.org/download/current/ReactomePathways.gmt.zip",
        "dest": CACHE_DIR / "ReactomePathways.gmt.zip",
        "max_mb": 15.0,
    },
    {
        "id": "HPA_brain_tsv",
        "name": "Human Protein Atlas Brain Region RNA",
        "url": "https://www.proteinatlas.org/download/tsv/rna_brain_region_hpa.tsv.zip",
        "dest": CACHE_DIR / "rna_brain_region_hpa.tsv.zip",
        "max_mb": 25.0,
    },
    {
        "id": "GTEx_v10_median",
        "name": "GTEx v10 Median Tissue TPM",
        "url": "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
        "dest": CACHE_DIR / "GTEx_v10_gene_median_tpm.gct.gz",
        "max_mb": 40.0,
    },
    {
        "id": "NCBI_Homo_sapiens_gene_info",
        "name": "NCBI Gene Info (Homo sapiens)",
        "url": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
        "dest": CACHE_DIR / "Homo_sapiens.gene_info.gz",
        "max_mb": 30.0,
    },
]


def run_104cv0() -> Dict[str, Any]:
    manifest_rows: List[Dict[str, Any]] = []
    bot_misses: List[str] = []

    for src in REFERENCE_SOURCES:
        ok, status, digest = download_file(src["url"], src["dest"], timeout=45, max_mb=src["max_mb"])
        size_bytes = src["dest"].stat().st_size if (ok and src["dest"].exists()) else 0
        if not ok:
            bm = record_bot_miss("104Cv0", "PUBLIC_FILE_NOT_ACCESSIBLE", src["id"], status)
            bot_misses.append(bm)
        manifest_rows.append({
            "resource_id": src["id"],
            "name": src["name"],
            "url": src["url"],
            "acquired": ok,
            "status": status,
            "size_bytes": size_bytes,
            "sha256": digest or "bot_MISS[ARCHIVE_NOT_DOWNLOADED]",
        })

    # Parse MitoPathways 3.0 GMX to confirm official Mitochondrial translation gene list
    mito_transl_official: List[str] = []
    gmx_path = CACHE_DIR / "Human.MitoPathways3.0.gmx"
    if gmx_path.exists():
        df_gmx = pd.read_csv(gmx_path, sep="\t", dtype=str)
        for col in df_gmx.columns:
            if "translation" in col.lower() and "mito" in col.lower():
                genes = [str(g).strip().upper() for g in df_gmx[col].dropna().iloc[1:] if str(g).strip()]
                if len(genes) > len(mito_transl_official):
                    mito_transl_official = genes

    # Parse GTEx v10 median TPM & HPA brain counts
    gtex_n_genes = 0
    gtex_n_tissues = 0
    gtex_path = CACHE_DIR / "GTEx_v10_gene_median_tpm.gct.gz"
    if gtex_path.exists():
        with gzip.open(gtex_path, "rt", encoding="utf-8", errors="replace") as fh:
            _v = fh.readline()
            dims = fh.readline().strip().split("\t")
            if len(dims) >= 2:
                gtex_n_genes, gtex_n_tissues = int(dims[0]), int(dims[1])

    hpa_n_rows = 0
    hpa_path = CACHE_DIR / "rna_brain_region_hpa.tsv.zip"
    if hpa_path.exists():
        with zipfile.ZipFile(hpa_path) as zf:
            first = zf.namelist()[0]
            with zf.open(first) as f:
                hpa_n_rows = sum(1 for _ in f) - 1

    # Module overlap audit (Canonical vs Disjoint)
    overlap_rows: List[Dict[str, Any]] = []
    mkeys = list(FROZEN_MODULES_CANONICAL.keys())
    canon_overlaps = 0
    disjoint_overlaps = 0
    for i in range(len(mkeys)):
        for j in range(i + 1, len(mkeys)):
            a, b = mkeys[i], mkeys[j]
            ov_c = sorted(set(FROZEN_MODULES_CANONICAL[a]) & set(FROZEN_MODULES_CANONICAL[b]))
            ov_d = sorted(set(FROZEN_MODULES_DISJOINT[a]) & set(FROZEN_MODULES_DISJOINT[b]))
            if ov_c:
                canon_overlaps += 1
            if ov_d:
                disjoint_overlaps += 1
            if ov_c or ov_d:
                overlap_rows.append({
                    "module_a": a,
                    "module_b": b,
                    "canonical_overlap_n": len(ov_c),
                    "canonical_overlap_genes": ",".join(ov_c),
                    "disjoint_overlap_n": len(ov_d),
                })

    pd.DataFrame(manifest_rows).to_csv(RESULTS_DIR / "104C_PUBLIC_DATA_MANIFEST.csv", index=False)
    pd.DataFrame(overlap_rows).to_csv(RESULTS_DIR / "104C_MODULE_OVERLAP.csv", index=False)
    write_strict_json(RESULTS_DIR / "104Cv0_frozen_modules.json", {
        "canonical": FROZEN_MODULES_CANONICAL,
        "disjoint": FROZEN_MODULES_DISJOINT,
        "core4": CORE4_GENES,
        "mitocarta3_official_translation_n": len(mito_transl_official),
        "mitocarta3_official_translation_genes": mito_transl_official,
    })

    # Write minimal GraphML dependency graph
    graphml = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">',
        '  <graph id="Suite_104C_Dependency_Graph" edgedefault="directed">',
        '    <node id="104Cv0"/>',
    ]
    for ch in "ABCDEFGHIJKLMNOPQRSTUVWXYZ":
        sid = f"104Cv{ch}"
        graphml.append(f'    <node id="{sid}"/>')
        graphml.append(f'    <edge source="104Cv0" target="{sid}"/>')
        if ch != "Z":
            graphml.append(f'    <edge source="{sid}" target="104CvZ"/>')
    graphml.extend(["  </graph>", "</graphml>"])
    (RESULTS_DIR / "104C_DATASET_DEPENDENCY_GRAPH.graphml").write_text("\n".join(graphml), encoding="utf-8")

    primary = {
        "n_references_requested": len(REFERENCE_SOURCES),
        "n_references_acquired": sum(1 for r in manifest_rows if r["acquired"]),
        "enter_genomics_loaded": ENTER_GENOMICS_LOADED,
        "enter_genomics_version": ENTER_GENOMICS_VERSION,
        "n_frozen_modules": len(FROZEN_MODULES_CANONICAL),
        "canonical_pairwise_overlaps": canon_overlaps,
        "disjoint_pairwise_overlaps": disjoint_overlaps,
        "mitocarta3_official_translation_n": len(mito_transl_official),
        "gtex_v10_genes": gtex_n_genes,
        "gtex_v10_tissues": gtex_n_tissues,
        "hpa_brain_rows": hpa_n_rows,
    }
    emit_study_result(
        study_id="104Cv0",
        title="Public-Data Acquisition, Frozen Modules & Phenotype Integrity Preflight",
        track="Track 0 — Governance & Preflight",
        status="COMPLETED_EMPIRICAL",
        method_grade="M1",
        evidence_grade="B",
        datasets=manifest_rows,
        primary_results=primary,
        limitations=["Multi-GB single-cell/spatial raw matrices are audited at metadata/summary level under VM 1.8 GB disk cap."],
        bot_miss_entries=bot_misses,
        enter_genomics_algos=["enter_genomics.v0.10.0.governance_contract"],
    )
    return primary


if __name__ == "__main__":
    out = run_104cv0()
    print(json.dumps(out, indent=2, allow_nan=False))
