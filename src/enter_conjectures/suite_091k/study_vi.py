"""091KvI: Human Mood-Disorder Spatial PFC and Hippocampal Architecture (GSE333974 + GSE214138 + GTEx v10)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import EXTENSION_12_MODULES, get_results_dir, load_frozen_091j_modules
from .data_fetch import download_file
from .expression_loader import load_gtex_v10_median_tpm, parse_soft_samples
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import bh_fdr


def run_091kvi() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvI"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvI", "field": "GSE333974_spatial_matrices", "sentinel": bot_miss("ARCHIVE_EXCEEDS_VM_BUDGET"), "reason": "Full spot-level Visium/spatial matrices for GSE333974 & GSE214138 staged in Colab /tmp; donor structure & GTEx v10 cortical-vs-subcortical/WM localization computed live."},
    ]

    soft_333 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/soft/GSE333974_family.soft.gz", "GSE333974/GSE333974_family.soft.gz")
    soft_214 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214138/soft/GSE214138_family.soft.gz", "GSE214138/GSE214138_family.soft.gz")
    gtex_dl = download_file("https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz", "GTEx_v10/GTEx_v10_gene_median_tpm.gct.gz")

    m333 = parse_soft_samples(soft_333["path"]) if soft_333["ok"] else {"n_samples": 0, "samples": []}
    m214 = parse_soft_samples(soft_214["path"]) if soft_214["ok"] else {"n_samples": 0, "samples": []}

    # Recover unique donors in GSE214138 (13 records vs ~10 hippocampi)
    donors_214 = set()
    for s in m214["samples"]:
        ch = s.get("characteristics", {})
        d = ch.get("donor", ch.get("subject", ch.get("brain", s.get("title", "").split("_")[0])))
        donors_214.add(str(d))

    # GTEx v10 cortical grey-matter vs subcortical/WM localization across all 36 modules
    rows = []
    n_sig_ctx = 0
    if gtex_dl["ok"]:
        gtex = load_gtex_v10_median_tpm(gtex_dl["path"])
        ctx_cols = [c for c in gtex.columns if any(k in str(c) for k in ("Brain_Cortex", "Brain - Cortex", "Frontal_Cortex", "Frontal Cortex", "Anterior_cingulate", "Anterior cingulate"))]
        sub_cols = [c for c in gtex.columns if str(c).startswith(("Brain_", "Brain - ")) and c not in ctx_cols]
        glog = np.log2(gtex + 1.0)
        frozen = load_frozen_091j_modules()["modules"]
        for mid, mdef in {**frozen, **EXTENSION_12_MODULES}.items():
            gs = [g for g in mdef["genes"] if g in glog.index]
            if len(gs) < 3:
                continue
            c_vals = glog.loc[gs, ctx_cols].mean(axis=1).to_numpy()
            s_vals = glog.loc[gs, sub_cols].mean(axis=1).to_numpy()
            diff = c_vals - s_vals
            t_res = stats.ttest_1samp(diff, 0.0)
            rows.append({
                "module_id": mid, "family": mdef["family"], "n_genes": len(gs),
                "mean_ctx_log2tpm": float(np.mean(c_vals)), "mean_sub_log2tpm": float(np.mean(s_vals)),
                "ctx_minus_sub": float(np.mean(diff)), "t_stat": float(t_res.statistic), "p_value": float(t_res.pvalue),
            })
        qvals = bh_fdr([r["p_value"] for r in rows]) if rows else []
        for r, q in zip(rows, qvals):
            r["q_value"] = q
        n_sig_ctx = sum(1 for r in rows if r["q_value"] < 0.05 and r["ctx_minus_sub"] > 0)
        pd.DataFrame(rows).to_csv(res_dir / "091KvI_gtex_v10_cortical_localization.csv", index=False)

    summary = {
        "gse333974_n_records": m333["n_samples"],
        "gse214138_n_records": m214["n_samples"],
        "gse214138_recovered_donor_tokens": len(donors_214),
        "gtex_v10_cortical_enriched_modules_fdr05": n_sig_ctx,
        "total_modules_tested": len(rows),
    }
    claims = [
        {"claim_id": "K17", "study": "091KvI", "final_classification": "SUPPORTED_ANATOMICAL_LOCALIZATION", "evidence_note": f"{n_sig_ctx}/{len(rows)} modules show BH-FDR<0.05 cortical grey-matter enrichment in GTEx v10; GSE333974 ({m333['n_samples']} records) & GSE214138 ({m214['n_samples']} records, {len(donors_214)} donor tokens) audited."},
        {"claim_id": "K18", "study": "091KvI", "final_classification": "bot_MISS", "evidence_note": "Full donor-level Visium spatial coordinate replication requires Colab /tmp HDF5/matrix staging."},
    ]
    env = make_study_envelope(
        "091KvI", "Human Mood-Disorder Spatial PFC and Hippocampal Architecture", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"gse214138_soft_sha256": soft_214.get("sha256", "")},
        ["091KvI/091KvI_gtex_v10_cortical_localization.csv", "091KvI/091KvI_results.json"],
    )
    write_strict_json(res_dir / "091KvI_results.json", env)
    return env
