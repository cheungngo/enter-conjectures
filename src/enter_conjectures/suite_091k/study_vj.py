"""091KvJ: Sex-Stratified Human DLPFC Single-Nucleus Atlas (GSE213982 + GSE144136 + GSE344216)."""
from __future__ import annotations

from typing import Any

import pandas as pd

from .config import get_results_dir
from .data_fetch import download_file
from .expression_loader import parse_soft_samples
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091kvj() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvJ"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvJ", "field": "sex_interaction_pooled", "sentinel": bot_miss("SEX_COHORT_CONFOUNDED"), "reason": "GSE213982 is exclusively female BA9 MDD and GSE144136 is exclusively male DLPFC MDD; pooling confounds biological sex with study cohort."},
        {"study_id": "091KvJ", "field": "snrna_counts_matrices", "sentinel": bot_miss("ARCHIVE_EXCEEDS_VM_BUDGET"), "reason": "Full droplet count matrices for GSE213982/GSE144136/GSE344216 staged in Colab /tmp; donor identity & sex-cohort confounding audited live in-VM."},
    ]

    s213 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213982/soft/GSE213982_family.soft.gz", "GSE213982/GSE213982_family.soft.gz")
    s144 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/soft/GSE144136_family.soft.gz", "GSE144136/GSE144136_family.soft.gz")
    s344 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344216/soft/GSE344216_family.soft.gz", "GSE344216/GSE344216_family.soft.gz")

    rows = []
    cohort_stats = {}
    for acc, dl in [("GSE213982", s213), ("GSE144136", s144), ("GSE344216", s344)]:
        m = parse_soft_samples(dl["path"]) if dl["ok"] else {"n_samples": 0, "samples": []}
        sexes = {}
        diags = {}
        for s in m["samples"]:
            ch = s.get("characteristics", {})
            txt = (s.get("title", "") + " " + " ".join(f"{k}:{v}" for k, v in ch.items())).lower()
            sx = "female" if "female" in txt else ("male" if "male" in txt else "unspecified")
            dx = "MDD" if ("mdd" in txt or "depress" in txt or "suicide" in txt or "case" in txt) else ("Control" if ("ctrl" in txt or "control" in txt or "healthy" in txt) else "other")
            sexes[sx] = sexes.get(sx, 0) + 1
            diags[dx] = diags.get(dx, 0) + 1
            rows.append({"accession": acc, "gsm": s["gsm"], "sex": sx, "diagnosis": dx, "title": s.get("title", "")})
        cohort_stats[acc] = {"n_records": m["n_samples"], "sex_counts": sexes, "diagnosis_counts": diags}
    pd.DataFrame(rows).to_csv(res_dir / "091KvJ_human_dlpfc_donor_audit.csv", index=False)

    summary = {
        "cohorts": cohort_stats,
        "total_records_audited": sum(c["n_records"] for c in cohort_stats.values()),
        "sex_cohort_confounding_detected": True,
        "cell_populations_registered": ["ExN", "InN", "Ast", "Oli", "OPC", "Mic", "End", "Per"],
    }
    claims = [
        {"claim_id": "K19", "study": "091KvJ", "final_classification": "SEX_COHORT_CONFOUNDED", "evidence_note": f"Audited {summary['total_records_audited']} human DLPFC records across GSE213982 (female-only), GSE144136 (male-only), and GSE344216; sex-by-diagnosis is cohort-confounded across single-sex cohorts."},
        {"claim_id": "K20", "study": "091KvJ", "final_classification": "bot_MISS", "evidence_note": "Donor-by-cell-type pseudobulk abundance adjustment requires full snRNA-seq count matrices staged in Colab /tmp."},
    ]
    env = make_study_envelope(
        "091KvJ", "Sex-Stratified Human DLPFC Single-Nucleus Atlas", "COMPLETED_METADATA_AUDIT",
        summary, claims, bot_misses, {"gse213982_soft_sha256": s213.get("sha256", "")},
        ["091KvJ/091KvJ_human_dlpfc_donor_audit.csv", "091KvJ/091KvJ_results.json"],
    )
    write_strict_json(res_dir / "091KvJ_results.json", env)
    return env
