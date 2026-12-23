"""End-to-end 110EvQ v2.0.0 orchestrator with strict RFC 8259 JSON, TSV outputs, and SHA-256 sealing."""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict

import numpy as np

from .analysis import (
    build_baseline_r2_comparison,
    build_falsification_and_missingness,
    build_gene_census,
    build_module_summary,
    run_cns_vs_blood_polarity_audit,
    run_enter_coloc_cs_screen,
    run_enter_mr_on_cs,
)
from .config import (
    ALS_GWAS_N_CASES,
    ALS_GWAS_N_CONTROLS,
    ALS_GWAS_URL,
    DEFAULT_DATA_DIR,
    DEFAULT_ENTER_GENOMICS_ROOT,
    DEFAULT_GSE116622_SIG,
    ENTER_SIS,
    FIGURES_DIR,
    GOVERNANCE,
    RESULTS_DIR,
    SCHEMA,
    STUDY_ID,
    SUITE_ID,
    SUITE_REVISION,
    VERSION,
)
from .enter_genomics_bridge import wire_enter_genomics
from .io_loaders import (
    load_gene_ensembl_map,
    load_gse116622_spliced_genes,
    load_susie_datasets,
    sha256_file,
    stream_als_gwas_for_variants,
)
from .modules import get_all_panel_genes
from .plotting import generate_all_figures


def _sanitize_rfc8259(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        f = float(obj)
        return f if math.isfinite(f) else None
    if obj is None or isinstance(obj, str):
        return obj
    return str(obj)


def write_strict_json(path: Path, payload: Dict[str, Any]) -> None:
    clean = _sanitize_rfc8259(payload)
    text = json.dumps(clean, indent=2, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def run_pipeline(
    data_dir: Path | None = None,
    results_dir: Path | None = None,
    enter_genomics_root: Path | None = None,
    gse116622_sig_path: Path | None = None,
) -> Dict[str, Any]:
    d_dir = Path(data_dir) if data_dir is not None else DEFAULT_DATA_DIR
    r_dir = Path(results_dir) if results_dir is not None else RESULTS_DIR
    f_dir = r_dir / "figures"
    r_dir.mkdir(parents=True, exist_ok=True)
    f_dir.mkdir(parents=True, exist_ok=True)

    # 1. Wire live cheungngo/enter-genomics
    eg = wire_enter_genomics(enter_genomics_root or DEFAULT_ENTER_GENOMICS_ROOT)
    eg_funcs = eg["functions"]

    # 2. Load 228-gene Ensembl map and 24 eQTL Catalogue R8 SuSiE datasets
    sym_to_ensg = load_gene_ensembl_map()
    all_genes = sorted(sym_to_ensg.keys())
    ensg_to_sym = {v: k for k, v in sym_to_ensg.items()}
    susie = load_susie_datasets(d_dir, ensg_to_sym)
    cns_sqtl = susie["cns_sqtl"]
    cns_ge = susie["cns_ge"]
    blood = susie["blood"]
    dataset_manifest = susie["dataset_manifest"]

    # 3. Stream harmonised GRCh38 GCST90027164 ALS GWAS once for all needed CNS sQTL + CNS eQTL variants
    needed_variants = set(cns_sqtl["variant"].dropna().astype(str).unique().tolist()) | set(
        cns_ge["variant"].dropna().astype(str).unique().tolist()
    )
    gwas_path = d_dir / "GCST90027164.h.tsv.gz"
    gwas_matched, gwas_witness = stream_als_gwas_for_variants(gwas_path, needed_variants)

    # 4. Load optional 110EvM (GSE116622) significant splice junctions for Double-Hit triangulation
    gse_map = load_gse116622_spliced_genes(gse116622_sig_path or DEFAULT_GSE116622_SIG)

    # 5. Core analyses
    baseline = build_baseline_r2_comparison(cns_sqtl, cns_ge)
    gene_census = build_gene_census(all_genes, cns_sqtl, cns_ge, blood, gse_map)
    polarity_df, polarity_summary = run_cns_vs_blood_polarity_audit(cns_sqtl, blood)
    mr_sqtl, gene_mr_sqtl = run_enter_mr_on_cs(cns_sqtl, gwas_matched, eg_funcs, exposure_unit="sQTL_SD")
    mr_ge, gene_mr_ge = run_enter_mr_on_cs(cns_ge, gwas_matched, eg_funcs, exposure_unit="eQTL_SD")
    coloc_df = run_enter_coloc_cs_screen(cns_sqtl, gwas_matched, eg_funcs, min_snps=3)
    module_df = build_module_summary(gene_census, gene_mr_sqtl, coloc_df)

    hypotheses, missingness = build_falsification_and_missingness(
        baseline=baseline,
        gene_census=gene_census,
        polarity_summary=polarity_summary,
        mr_sqtl=mr_sqtl,
        gene_mr_sqtl=gene_mr_sqtl,
        mr_ge=mr_ge,
        coloc_df=coloc_df,
        module_df=module_df,
        gwas_witness=gwas_witness,
        eg_versions=eg["versions"],
    )

    # 6. Write all tabular results
    dataset_manifest.to_csv(r_dir / "dataset_manifest_24.tsv", sep="\t", index=False)
    gene_census.to_csv(r_dir / "gene_census_228.tsv", sep="\t", index=False)
    polarity_df.to_csv(r_dir / "cns_vs_blood_sqtl_polarity.tsv", sep="\t", index=False)
    mr_sqtl.to_csv(r_dir / "cns_sqtl_mr_als.tsv", sep="\t", index=False)
    gene_mr_sqtl.to_csv(r_dir / "gene_mr_sqtl_als.tsv", sep="\t", index=False)
    mr_ge.to_csv(r_dir / "cns_ge_mr_als.tsv", sep="\t", index=False)
    gene_mr_ge.to_csv(r_dir / "gene_mr_ge_als.tsv", sep="\t", index=False)
    coloc_df.to_csv(r_dir / "cns_sqtl_coloc_cs_screen.tsv", sep="\t", index=False)
    module_df.to_csv(r_dir / "module_sqtl_summary_32.tsv", sep="\t", index=False)

    # 7. Generate 6 300-DPI figures
    fig_paths = generate_all_figures(
        figures_dir=f_dir,
        dataset_manifest=dataset_manifest,
        baseline=baseline,
        gene_census=gene_census,
        polarity_df=polarity_df,
        polarity_summary=polarity_summary,
        mr_sqtl=mr_sqtl,
        gene_mr_sqtl=gene_mr_sqtl,
        coloc_df=coloc_df,
        module_df=module_df,
    )

    # 8. Build master JSON result
    n_cns_sqtl_cs_total = int(cns_sqtl[["dataset_id", "gene_base", "cs_id"]].drop_duplicates().shape[0])
    n_cns_ge_cs_total = int(cns_ge[["dataset_id", "gene_base", "cs_id"]].drop_duplicates().shape[0])
    n_blood_cs_total = int(blood[["dataset_id", "gene_base", "cs_id"]].drop_duplicates().shape[0])

    result_payload: Dict[str, Any] = {
        "schema": SCHEMA,
        "study_id": STUDY_ID,
        "version": VERSION,
        "suite_id": SUITE_ID,
        "suite_revision": SUITE_REVISION,
        "enter_sis": ENTER_SIS,
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "governance": GOVERNANCE,
        "enter_genomics_versions": eg["versions"],
        "sources": {
            "eqtl_catalogue_release": "R8 (24 SuSiE credible-set datasets: 15 CNS sQTL/exon/txrev, 7 matched CNS eQTL, 2 Blood controls)",
            "als_gwas": {
                "study_accession": "GCST90027164",
                "citation": "van Rheenen et al., Nature Genetics 2021 (PMID 34873335)",
                "url": ALS_GWAS_URL,
                "n_cases": ALS_GWAS_N_CASES,
                "n_controls": ALS_GWAS_N_CONTROLS,
                "witness": gwas_witness,
            },
            "triangulation_110evm": {
                "dataset": "GSE116622 (Humphrey et al. 2023 ALS-FTD LeafCutter)",
                "n_spliced_genes_loaded": len(gse_map),
            },
        },
        "headline_metrics": {
            "n_datasets_total": int(len(dataset_manifest)),
            "n_cns_sqtl_datasets": 15,
            "n_cns_ge_datasets": 7,
            "n_blood_control_datasets": 2,
            "n_panel_genes_queried": int(len(gene_census)),
            "n_cns_sqtl_unique_cs": n_cns_sqtl_cs_total,
            "n_cns_ge_unique_cs": n_cns_ge_cs_total,
            "n_blood_unique_cs": n_blood_cs_total,
            "n_genes_with_cns_sqtl": int(gene_census["has_cns_sqtl"].sum()),
            "n_genes_with_cns_ge": int(gene_census["has_cns_ge"].sum()),
            "n_genes_sqtl_beyond_ge": int(gene_census["sqtl_beyond_ge"].sum()),
            "n_genes_cns_specific_sqtl": int(gene_census["cns_specific_sqtl"].sum()),
            "n_genes_blood_shared_sqtl": int(gene_census["blood_shared_sqtl"].sum()),
            "n_genes_double_hit_110evm": int(gene_census["double_hit_somatic_x_sqtl"].sum()),
            "n_cns_sqtl_cs_mr_tested": int(len(mr_sqtl)),
            "n_cns_sqtl_cs_mr_fdr_lt_005": int((mr_sqtl["wald_fdr"] < 0.05).sum()) if len(mr_sqtl) else 0,
            "n_cns_sqtl_genes_mr_fdr_lt_005": int((gene_mr_sqtl["best_wald_fdr"] < 0.05).sum()) if len(gene_mr_sqtl) else 0,
            "n_cns_sqtl_genes_acat_fdr_lt_005": int((gene_mr_sqtl["gene_acat_fdr"] < 0.05).sum()) if len(gene_mr_sqtl) else 0,
            "n_cns_ge_cs_mr_tested": int(len(mr_ge)),
            "n_cns_ge_cs_mr_fdr_lt_005": int((mr_ge["wald_fdr"] < 0.05).sum()) if len(mr_ge) else 0,
            "n_coloc_cs_screened": int(len(coloc_df)),
            "n_coloc_pph4_ge_080": int((coloc_df["pp_h4"] >= 0.80).sum()) if len(coloc_df) else 0,
            "n_coloc_pph4_ge_050": int((coloc_df["pp_h4"] >= 0.50).sum()) if len(coloc_df) else 0,
        },
        "baseline_r2_comparison": baseline,
        "cns_vs_blood_polarity_audit": polarity_summary,
        "top_mr_sqtl_genes": gene_mr_sqtl.head(20).to_dict(orient="records") if len(gene_mr_sqtl) else [],
        "top_coloc_cs_hits": coloc_df.head(20).to_dict(orient="records") if len(coloc_df) else [],
        "falsification_ledger": hypotheses,
        "missingness_ledger": missingness,
        "figures": [p.name for p in fig_paths],
    }

    write_strict_json(r_dir / "110EvQ_v2_result.json", result_payload)

    # 9. SHA-256 Artifact Manifest
    manifest_entries = []
    for p in sorted(r_dir.rglob("*")):
        if p.is_file() and p.name != "sha256_manifest.json":
            rel = str(p.relative_to(r_dir))
            manifest_entries.append({
                "path": rel,
                "bytes": int(p.stat().st_size),
                "sha256": sha256_file(p),
            })
    write_strict_json(
        r_dir / "sha256_manifest.json",
        {
            "study_id": STUDY_ID,
            "version": VERSION,
            "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "n_files": len(manifest_entries),
            "files": manifest_entries,
        },
    )
    return result_payload


def verify_artifacts(results_dir: Path | None = None) -> Dict[str, Any]:
    """Verify SHA-256 manifest, strict RFC 8259 JSON, and governance invariants."""
    r_dir = Path(results_dir) if results_dir is not None else RESULTS_DIR
    m_path = r_dir / "sha256_manifest.json"
    manifest = json.loads(m_path.read_text(encoding="utf-8"))
    checked = 0
    mismatches = []
    for item in manifest["files"]:
        fp = r_dir / item["path"]
        if not fp.exists():
            mismatches.append(f"MISSING: {item['path']}")
            continue
        actual = sha256_file(fp)
        if actual != item["sha256"]:
            mismatches.append(f"SHA_MISMATCH: {item['path']}")
        checked += 1

    res = json.loads((r_dir / "110EvQ_v2_result.json").read_text(encoding="utf-8"))
    raw_txt = (r_dir / "110EvQ_v2_result.json").read_text(encoding="utf-8")
    has_nan_token = any(tok in raw_txt for tok in ("NaN", "Infinity", "-Infinity"))

    return {
        "ok": len(mismatches) == 0 and not has_nan_token and res["governance"]["bar_increment"] == 0,
        "files_verified": checked,
        "mismatches": mismatches,
        "rfc8259_strict": not has_nan_token,
        "bar_increment": res["governance"]["bar_increment"],
    }
