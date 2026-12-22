"""Study 091Jv0 — Public Data Manifest, Module Lock and Dependency Auditor."""
from __future__ import annotations

import csv
import json
import time
from pathlib import Path
from typing import Any

from .config import (
    CANDIDATE_15_GENES,
    DATASET_REGISTRY_60,
    FROZEN_24_MODULES,
    PDB_STRUCTURES,
    PREREGISTERED_48_CLAIMS,
    get_base_dir,
    get_results_dir,
)
from .data_fetch import fetch_json, fetch_url, head_probe, list_geo_suppl
from .provenance import (
    bot_miss,
    collect_environment_witness,
    make_study_envelope,
    require,
    write_strict_json,
)


def run_091jv0() -> dict[str, Any]:
    res_dir = get_results_dir() / "091Jv0"
    res_dir.mkdir(parents=True, exist_ok=True)
    cfg_dir = get_base_dir() / "configs" / "091J"
    cfg_dir.mkdir(parents=True, exist_ok=True)

    # 1. Freeze 24-module backbone & verify zero missing anchors
    module_gene_count = 0
    unique_genes: set[str] = set()
    for mid, info in FROZEN_24_MODULES.items():
        for anc in info["anchors"]:
            require(anc in info["genes"], f"Anchor {anc} missing from module {mid}")
        module_gene_count += len(info["genes"])
        unique_genes.update(info["genes"])

    frozen_modules_payload = {
        "n_modules": len(FROZEN_24_MODULES),
        "n_families": 4,
        "total_gene_slots": module_gene_count,
        "unique_backbone_genes": len(unique_genes),
        "candidate_15_genes": CANDIDATE_15_GENES,
        "modules": FROZEN_24_MODULES,
    }
    mod_sha = write_strict_json(get_results_dir() / "091J_FROZEN_MODULES.json", frozen_modules_payload)
    write_strict_json(cfg_dir / "frozen_24_modules.json", frozen_modules_payload)

    # 2. Live preflight of GEO supplementary inventories (compact directory listings)
    geo_series = [
        "GSE161626", "GSE179379", "GSE263662", "GSE285605", "GSE235175",
        "GSE277053", "GSE283929", "GSE281878", "GSE286904", "GSE246451",
        "GSE278644", "GSE326966", "GSE262982", "GSE287518", "GSE194289",
        "GSE174407", "GSE5281", "GSE284065",
    ]
    geo_inventories: dict[str, Any] = {}
    for gse in geo_series:
        geo_inventories[gse] = list_geo_suppl(gse)
        time.sleep(0.15)

    # 3. Live probe of non-GEO key public endpoints (Figshare API, Zenodo API, eQTL R8 metadata, APIs)
    endpoint_probes: list[dict[str, Any]] = []
    bot_miss_entries: list[dict[str, str]] = []

    for rec in DATASET_REGISTRY_60:
        entry = {
            "id": rec["id"],
            "accession": rec["accession"],
            "category": rec["category"],
            "registry_status": rec["status"],
            "context": rec["context"],
            "url": rec["url"],
        }
        acc = rec["accession"]
        if acc in geo_inventories:
            inv = geo_inventories[acc]
            entry["live_verified"] = bool(inv["ok"])
            entry["n_suppl_files"] = len(inv.get("files", []))
            entry["suppl_files_preview"] = inv.get("files", [])[:6]
            if not inv["ok"]:
                bot_miss_entries.append({
                    "study": "091Jv0",
                    "resource": acc,
                    "sentinel": inv.get("sentinel", bot_miss("HTTP_ERROR")),
                    "reason": "GEO supplementary directory unreachable",
                })
        elif "api.figshare.com" in rec["url"] or "zenodo.org/api" in rec["url"] or "clinicaltrials.gov/api/v2/version" in rec["url"]:
            jr = fetch_json(rec["url"], timeout=20, retries=1)
            entry["live_verified"] = bool(jr["ok"])
            if jr["ok"]:
                d = jr["data"]
                if isinstance(d, dict):
                    entry["resolved_title"] = str(d.get("title", d.get("metadata", {}).get("title", d.get("apiVersion", ""))))[:120]
                    files = d.get("files", [])
                    entry["n_files"] = len(files) if isinstance(files, list) else 0
            else:
                entry["sentinel"] = jr.get("sentinel", bot_miss("HTTP_ERROR"))
                bot_miss_entries.append({
                    "study": "091Jv0",
                    "resource": acc,
                    "sentinel": entry["sentinel"],
                    "reason": jr.get("detail", "API probe failed")[:120],
                })
            time.sleep(0.12)
        else:
            hp = head_probe(rec["url"], timeout=15)
            entry["live_verified"] = bool(hp["ok"])
            entry["http_status"] = hp["http_status"]
            entry["content_length"] = hp["content_length"]
            if not hp["ok"]:
                bot_miss_entries.append({
                    "study": "091Jv0",
                    "resource": acc,
                    "sentinel": bot_miss("HTTP_ERROR"),
                    "reason": hp["http_status"],
                })
            time.sleep(0.1)
        endpoint_probes.append(entry)

    # 4. Write dataset_registry.tsv & preflight table
    tsv_path = cfg_dir / "dataset_registry.tsv"
    with tsv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["id", "accession", "category", "registry_status", "live_verified", "context", "url"],
            delimiter="\t",
        )
        w.writeheader()
        for e in endpoint_probes:
            w.writerow({k: e.get(k, "") for k in w.fieldnames})

    # Write candidate gene registry
    cand_path = cfg_dir / "candidate_gene_registry.tsv"
    with cand_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_symbol", "layer", "in_5gene_panel"])
        for g in CANDIDATE_15_GENES:
            w.writerow([g, "prespecified_091I_candidate", g in ("RHOA", "ERBB4", "PLEKHG3", "LDB2", "SPATA13")])

    # 5. Record environment witness
    env_witness = collect_environment_witness()
    write_strict_json(get_results_dir() / "091J_EXECUTION_WITNESS.json", env_witness)

    n_verified = sum(1 for e in endpoint_probes if e.get("live_verified"))
    summary = {
        "n_registry_entries": len(endpoint_probes),
        "n_live_verified": n_verified,
        "n_failed_probes": len(endpoint_probes) - n_verified,
        "n_frozen_modules": len(FROZEN_24_MODULES),
        "n_unique_backbone_genes": len(unique_genes),
        "frozen_modules_sha256": mod_sha,
        "n_preregistered_claims": len(PREREGISTERED_48_CLAIMS),
        "n_pdb_structures": len(PDB_STRUCTURES),
        "geo_inventories": geo_inventories,
        "probes": endpoint_probes,
    }

    envelope = make_study_envelope(
        study_id="091Jv0",
        title="Public Data Manifest, Module Lock and Dependency Auditor",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[{"resource": "60_public_endpoints", "count": len(DATASET_REGISTRY_60)}],
        outputs=[
            "results/091J/091Jv0/091Jv0_manifest.json",
            "results/091J/091J_FROZEN_MODULES.json",
            "results/091J/091J_EXECUTION_WITNESS.json",
            "configs/091J/dataset_registry.tsv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_core.BAR_INCREMENT", "ENTER-SIS-4.4_preflight"],
        mechanistic_ceiling="Preflight verification establishes public availability and integrity only, not biological validity.",
    )
    write_strict_json(res_dir / "091Jv0_manifest.json", envelope)
    return envelope


if __name__ == "__main__":
    out = run_091jv0()
    s = out["summary"]
    print(f"091Jv0 DONE: {s['n_live_verified']}/{s['n_registry_entries']} endpoints live-verified.")
    for gse, inv in s["geo_inventories"].items():
        print(f"  {gse}: ok={inv['ok']} n_files={len(inv.get('files', []))} files={inv.get('files', [])[:4]}")
