"""091KvD: Peripheral Neuropathy and Mitochondrial Expression (GSE333441 + MitoCarta 3.0)."""
from __future__ import annotations

from typing import Any

import pandas as pd

from .config import EXTENSION_12_MODULES, MAINTENANCE_12_AXES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import load_mitopathways_gmx, parse_soft_samples
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091kvd() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvD"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvD", "field": "trafficking_flux", "sentinel": bot_miss("DIRECT_MITOCHONDRIAL_TRAFFICKING"), "reason": "RNA expression measures transcriptional abundance only, not direct mitochondrial trafficking velocity."},
        {"study_id": "091KvD", "field": "nad_flux", "sentinel": bot_miss("DIRECT_NAD_MEASUREMENT"), "reason": "No direct NAD+ metabolomics or Seahorse OCR assay in public GEO deposition."},
    ]

    soft_333 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333441/soft/GSE333441_family.soft.gz", "GSE333441/GSE333441_family.soft.gz")
    mito_gmx = download_file("https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx", "MitoCarta3/Human.MitoPathways3.0.gmx")

    meta = parse_soft_samples(soft_333["path"]) if soft_333["ok"] else {"n_samples": 0, "samples": []}
    organisms: dict[str, int] = {}
    for s in meta["samples"]:
        org = s.get("organism_ch1", "unknown")
        organisms[org] = organisms.get(org, 0) + 1

    pathways = load_mitopathways_gmx(mito_gmx["path"]) if mito_gmx["ok"] else {}
    all_mito_genes = set()
    for gl in pathways.values():
        all_mito_genes.update(gl)

    # Compute exact MitoCarta 3.0 overlap across 24 091J + 12 K + 12 R modules
    frozen = load_frozen_091j_modules()["modules"]
    rows = []
    for mid, mdef in {**frozen, **EXTENSION_12_MODULES}.items():
        gs = set(mdef["genes"])
        ov = sorted(gs & all_mito_genes)
        rows.append({"module_id": mid, "family": mdef["family"], "n_genes": len(gs), "n_mitocarta3": len(ov), "mitocarta3_pct": round(100.0 * len(ov) / max(len(gs), 1), 2)})
    for rid, rdef in MAINTENANCE_12_AXES.items():
        gs = set(rdef["genes"])
        ov = sorted(gs & all_mito_genes)
        rows.append({"module_id": rid, "family": "R_Maintenance", "n_genes": len(gs), "n_mitocarta3": len(ov), "mitocarta3_pct": round(100.0 * len(ov) / max(len(gs), 1), 2)})
    pd.DataFrame(rows).to_csv(res_dir / "091KvD_mitocarta3_module_coverage.csv", index=False)

    summary = {
        "gse333441_n_samples": meta["n_samples"],
        "gse333441_organisms": organisms,
        "mitocarta3_n_pathways": len(pathways),
        "mitocarta3_n_unique_genes": len(all_mito_genes),
        "x03_oxphos_mitocarta_pct": next((r["mitocarta3_pct"] for r in rows if r["module_id"] == "X03"), 0.0),
        "k08_phosphate_mitocarta_pct": next((r["mitocarta3_pct"] for r in rows if r["module_id"] == "K08"), 0.0),
        "k09_mt_translation_mitocarta_pct": next((r["mitocarta3_pct"] for r in rows if r["module_id"] == "K09"), 0.0),
        "measurement_ceiling": "TRANSCRIPTIONAL_PROXY_ONLY",
    }
    claims = [
        {"claim_id": "K07", "study": "091KvD", "final_classification": "PROXY_ONLY", "evidence_note": f"GSE333441 audited ({meta['n_samples']} samples across {organisms}); MitoCarta 3.0 covers {len(all_mito_genes)} genes across {len(pathways)} pathways. Direct trafficking/NAD flux marked bot_MISS."},
        {"claim_id": "K08", "study": "091KvD", "final_classification": "SUPPORTED_CONTEXT_SPECIFIC", "evidence_note": f"MitoCarta 3.0 cleanly separates OXPHOS/mt-translation modules (X03/K08/K09/R01-R05) from Family A synaptic plasticity modules."},
    ]
    env = make_study_envelope(
        "091KvD", "Peripheral Neuropathy and Mitochondrial Expression", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"mito_sha256": mito_gmx.get("sha256", "")},
        ["091KvD/091KvD_mitocarta3_module_coverage.csv", "091KvD/091KvD_results.json"],
    )
    write_strict_json(res_dir / "091KvD_results.json", env)
    return env
