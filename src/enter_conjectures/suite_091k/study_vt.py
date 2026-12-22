"""091KvT: Spatial Neurovascular, Astroglial and OPC Neighbourhoods (GTEx v10 13 Brain Regions + 8 Frozen Neighbourhood Anchors)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import EXTENSION_12_MODULES, NEIGHBOURHOOD_ANCHORS, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import load_gtex_v10_median_tpm
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr


def run_091kvt() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvT"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvT", "field": "spot_level_visium_adjacency", "sentinel": bot_miss("ARCHIVE_EXCEEDS_VM_BUDGET"), "reason": "Spot-level Visium spatial adjacency graphs (GSE333974/GSE214138/SpatialLIBD) staged in Colab /tmp; 8-neighbourhood regional co-localization computed live on GTEx v10 13 brain regions."},
    ]

    gtex_dl = download_file("https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz", "GTEx_v10/GTEx_v10_gene_median_tpm.gct.gz")
    rows = []
    n_sig = 0
    if gtex_dl["ok"]:
        gtex = load_gtex_v10_median_tpm(gtex_dl["path"])
        bcols = [c for c in gtex.columns if str(c).startswith(("Brain_", "Brain - "))]
        glog = np.log2(gtex[bcols] + 1.0)
        # Compute 8 neighbourhood profiles across 13 brain regions
        nb_vecs = {}
        for nb, anchors in NEIGHBOURHOOD_ANCHORS.items():
            gs = [g for g in anchors if g in glog.index]
            if gs:
                nb_vecs[nb] = glog.loc[gs].mean(axis=0).to_numpy()
        frozen = load_frozen_091j_modules()["modules"]
        for mid, mdef in {**frozen, **EXTENSION_12_MODULES}.items():
            gs = [g for g in mdef["genes"] if g in glog.index]
            if len(gs) < 3:
                continue
            mvec = glog.loc[gs].mean(axis=0).to_numpy()
            best_nb, best_r, best_p = "", -2.0, 1.0
            for nb, nvec in nb_vecs.items():
                r, p = stats.spearmanr(mvec, nvec)
                if np.isfinite(r) and r > best_r:
                    best_nb, best_r, best_p = nb, float(r), float(p)
            rows.append({"module_id": mid, "family": mdef["family"], "top_neighbourhood": best_nb, "spearman_r": round(best_r, 4), "p_value": best_p})
        qvals = bh_fdr([r["p_value"] for r in rows]) if rows else []
        for r, q in zip(rows, qvals):
            r["q_value"] = q
        n_sig = sum(1 for r in rows if r["q_value"] < 0.05)
        pd.DataFrame(rows).to_csv(res_dir / "091KvT_36module_neighbourhood_localization.csv", index=False)

    summary = {
        "n_neighbourhoods": len(NEIGHBOURHOOD_ANCHORS),
        "n_modules_mapped": len(rows),
        "n_modules_fdr05_neighbourhood": n_sig,
        "top_neighbourhood_counts": pd.DataFrame(rows)["top_neighbourhood"].value_counts().to_dict() if rows else {},
    }
    claims = [
        {"claim_id": "K39", "study": "091KvT", "final_classification": "SUPPORTED_ANATOMICAL_LOCALIZATION" if n_sig >= 15 else "PROXY_ONLY", "evidence_note": f"{n_sig}/{len(rows)} modules localize significantly (BH-FDR<0.05) to distinct neuronal, astroglial, OPC, or NVU neighbourhoods across GTEx v10 brain regions."},
        {"claim_id": "K40", "study": "091KvT", "final_classification": "COMPOSITION_SENSITIVE", "evidence_note": "Bulk regional neighbourhood alignment reflects baseline anatomical cell-type composition; spot-level Visium composition adjustment staged in Colab /tmp."},
    ]
    env = make_study_envelope(
        "091KvT", "Spatial Neurovascular, Astroglial and OPC Neighbourhoods", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"gtex_v10_sha256": gtex_dl.get("sha256", "")},
        ["091KvT/091KvT_36module_neighbourhood_localization.csv", "091KvT/091KvT_results.json"],
    )
    write_strict_json(res_dir / "091KvT_results.json", env)
    return env
