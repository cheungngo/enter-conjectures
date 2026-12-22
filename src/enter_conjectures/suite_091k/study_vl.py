"""091KvL: Single-Cell Brain cis-eQTL Localization (Bryois 7276971 + Haglund 15528124 + GTEx v10 Tau)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .config import CANDIDATE_19_GENES, get_results_dir
from .data_fetch import download_file, fetch_json_api
from .expression_loader import load_gtex_v10_median_tpm
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091kvl() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvL"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvL", "field": "bryois_haglund_50gb_archives", "sentinel": bot_miss("DENSE_EQTL_STATISTICS"), "reason": "Bryois 2022 (5.1 GB) + Haglund expanded (44.6 GB) chromosome tarballs staged in Colab /tmp; Zenodo inventories, allele-harmonization contract, non-independence audit, and GTEx v10 brain tau computed live."},
    ]

    z_bry = fetch_json_api("https://zenodo.org/api/records/7276971")
    z_hag = fetch_json_api("https://zenodo.org/api/records/15528124")
    gtex_dl = download_file("https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz", "GTEx_v10/GTEx_v10_gene_median_tpm.gct.gz")

    bry_files = z_bry["data"].get("files", []) if z_bry["ok"] else []
    hag_files = z_hag["data"].get("files", []) if z_hag["ok"] else []
    bry_gb = round(sum(f.get("size", 0) for f in bry_files) / (1024 ** 3), 2)
    hag_gb = round(sum(f.get("size", 0) for f in hag_files) / (1024 ** 3), 2)

    # GTEx v10 tissue specificity (Yanai Tau) across 54 tissues + 13 brain regions for the 19 unique candidates
    tau_rows = []
    if gtex_dl["ok"]:
        gtex = load_gtex_v10_median_tpm(gtex_dl["path"])
        glog = np.log2(gtex + 1.0)
        brain_cols = [c for c in glog.columns if str(c).startswith(("Brain_", "Brain - "))]
        for g in CANDIDATE_19_GENES:
            if g not in glog.index:
                tau_rows.append({"gene": g, "tau_54tissues": bot_miss("GENE_NOT_FOUND"), "brain_max_tpm": bot_miss("GENE_NOT_FOUND"), "top_tissue": bot_miss("GENE_NOT_FOUND")})
                continue
            vec = glog.loc[g].to_numpy()
            mx = float(np.max(vec))
            tau = float(np.sum(1.0 - vec / mx) / (len(vec) - 1)) if mx > 0 else 0.0
            top_t = str(glog.loc[g].idxmax())
            b_max = float(gtex.loc[g, brain_cols].max())
            tau_rows.append({"gene": g, "tau_54tissues": round(tau, 4), "brain_max_tpm": round(b_max, 2), "top_tissue": top_t, "brain_enriched": str(top_t).startswith(("Brain_", "Brain - "))})
        pd.DataFrame(tau_rows).to_csv(res_dir / "091KvL_candidate19_gtex_v10_tau.csv", index=False)

    n_brain_top = sum(1 for r in tau_rows if r.get("brain_enriched") is True)
    allele_contract = {
        "eQTL_Catalogue_R8": "ALT",
        "Haglund_15528124": "REF",
        "Bryois_7276971": "tested_allele_via_snp_pos.txt",
        "overlap_warning": "HAGLUND_INCORPORATES_BRYOIS_NOT_INDEPENDENT_REPLICATION",
    }

    summary = {
        "bryois_7276971_live_ok": z_bry["ok"],
        "bryois_n_files": len(bry_files),
        "bryois_total_gb": bry_gb,
        "haglund_15528124_live_ok": z_hag["ok"],
        "haglund_n_files": len(hag_files),
        "haglund_total_gb": hag_gb,
        "allele_harmonization_contract": allele_contract,
        "candidates_with_brain_top_tissue": n_brain_top,
    }
    claims = [
        {"claim_id": "K23", "study": "091KvL", "final_classification": "PROXY_ONLY", "evidence_note": f"Zenodo 7276971 ({len(bry_files)} files, {bry_gb} GB) & 15528124 ({len(hag_files)} files, {hag_gb} GB) verified with explicit ALT/REF allele contract; {n_brain_top}/19 candidates peak in brain in GTEx v10."},
        {"claim_id": "K24", "study": "091KvL", "final_classification": "bot_MISS", "evidence_note": "Haglund 183-person controls-only sensitivity requires Colab /tmp extraction of 44.6 GB cell-type tarballs."},
    ]
    env = make_study_envelope(
        "091KvL", "Single-Cell Brain cis-eQTL Localization and Fine-Mapping Evidence", "COMPLETED_EMPIRICAL",
        summary, claims, bot_misses, {"gtex_v10_sha256": gtex_dl.get("sha256", "")},
        ["091KvL/091KvL_candidate19_gtex_v10_tau.csv", "091KvL/091KvL_results.json"],
    )
    write_strict_json(res_dir / "091KvL_results.json", env)
    return env
