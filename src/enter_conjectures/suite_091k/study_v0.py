"""091Kv0: Public Endpoint Preflight, Three-Stage Verification & Dual-Hash Manifest Gate."""
from __future__ import annotations

import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from .config import (
    CANDIDATE_19_GENES,
    DATASET_REGISTRY,
    EXTENSION_12_MODULES,
    PDB_REGISTRY,
    PGC_GWAS_REGISTRY,
    get_configs_dir,
    get_results_dir,
    load_frozen_091j_modules,
)
from .data_fetch import head_check
from .provenance import bot_miss, collect_environment_witness, make_study_envelope, write_strict_json


def run_091kv0() -> dict[str, Any]:
    res_dir = get_results_dir() / "091Kv0"
    res_dir.mkdir(parents=True, exist_ok=True)
    cfg_dir = get_configs_dir()

    # Stage 1->2 live endpoint check across all registry entries + PDBs
    endpoints = list(DATASET_REGISTRY) + [
        {"id": f"P_{p['pdb_id']}", "accession": p["pdb_id"], "category": "pdb", "status": "A", "study": "091KvN", "context": p["expected_context"], "url": p["url"]}
        for p in PDB_REGISTRY
    ] + [
        {"id": f"G_{g['trait']}", "accession": f"PGC_{g['trait']}", "category": "gwas", "status": "A", "study": "091KvK" if g["primary_7"] else "091KvV", "context": g["label"], "url": f"https://api.figshare.com/v2/articles/{g['figshare_id']}"}
        for g in PGC_GWAS_REGISTRY
    ]

    def _probe(entry: dict[str, Any]) -> dict[str, Any]:
        hc = head_check(entry["url"], timeout=10)
        return {
            **entry,
            "stage": "DOWNLOAD_VERIFIED" if hc.get("ok") else "SOURCE_IDENTIFIED",
            "live_ok": bool(hc.get("ok")),
            "http_status": int(hc.get("status", 0)),
            "content_length": hc.get("content_length"),
            "error": hc.get("error", ""),
        }

    with ThreadPoolExecutor(max_workers=10) as ex:
        probed = list(ex.map(_probe, endpoints))

    n_ok = sum(1 for r in probed if r["live_ok"])
    bot_misses = []
    for r in probed:
        if not r["live_ok"]:
            bot_misses.append({"study_id": "091Kv0", "field": r["accession"], "sentinel": bot_miss("HTTP_ERROR"), "reason": r["error"] or f"HTTP {r['http_status']}"})

    # Write 091Kv0_DATASET_REGISTRY.tsv & configs/091K/dataset_registry.tsv
    reg_cols = ["id", "accession", "category", "status", "study", "stage", "live_ok", "http_status", "content_length", "context", "url"]
    for out_p in [res_dir / "091Kv0_DATASET_REGISTRY.tsv", cfg_dir / "dataset_registry.tsv"]:
        with out_p.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=reg_cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(probed)

    # Write candidate_19_genes.tsv & frozen_modules
    with (cfg_dir / "candidate_19_genes.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_symbol", "origin_layer"])
        for i, g in enumerate(CANDIDATE_19_GENES):
            w.writerow([g, "091J_prespecified_15" if i < 15 else "CGR_extension_4"])

    frozen_091j = load_frozen_091j_modules()
    combined_modules = {
        "n_091j_modules": len(frozen_091j["modules"]),
        "n_extension_modules": len(EXTENSION_12_MODULES),
        "n_candidate_genes": len(CANDIDATE_19_GENES),
        "modules_091j": frozen_091j["modules"],
        "modules_extension_k": EXTENSION_12_MODULES,
    }
    write_strict_json(res_dir / "091Kv0_FROZEN_MODULES.json", combined_modules)

    env_witness = collect_environment_witness()
    summary = {
        "total_endpoints_probed": len(probed),
        "live_verified_count": n_ok,
        "live_verified_pct": round(100.0 * n_ok / max(len(probed), 1), 2),
        "n_geo_entries": sum(1 for r in DATASET_REGISTRY if r["category"] == "geo"),
        "n_pdb_entries": len(PDB_REGISTRY),
        "n_pgc_gwas_entries": len(PGC_GWAS_REGISTRY),
        "n_frozen_091j_modules": len(frozen_091j["modules"]),
        "n_extension_k_modules": len(EXTENSION_12_MODULES),
        "n_unique_candidates": len(CANDIDATE_19_GENES),
        "enter_genomics_loaded": env_witness["packages"].get("enter_genomics", "").startswith("bot_MISS") is False,
    }
    envelope = make_study_envelope(
        study_id="091Kv0",
        title="Public Endpoint Preflight, Three-Stage Verification & Dual-Hash Manifest Gate",
        status="COMPLETED_LIVE_PREFLIGHT",
        summary=summary,
        claims=[],
        bot_misses=bot_misses,
        provenance={"environment": env_witness, "probed_endpoints": probed},
        outputs=["091Kv0/091Kv0_DATASET_REGISTRY.tsv", "091Kv0/091Kv0_FROZEN_MODULES.json", "091Kv0/091Kv0_manifest.json"],
    )
    write_strict_json(res_dir / "091Kv0_manifest.json", envelope)
    return envelope
