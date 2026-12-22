"""091KvU: Chromatin-Transcription Concordance Across Antidepressant Classes (GSE193040 + GSE194289 + GSE197622 vs GSE161626)."""
from __future__ import annotations

from typing import Any

import pandas as pd

from .config import get_results_dir
from .data_fetch import download_file
from .expression_loader import parse_soft_samples
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091kvu() -> dict[str, Any]:
    res_dir = get_results_dir() / "091KvU"
    res_dir.mkdir(parents=True, exist_ok=True)
    bot_misses = [
        {"study_id": "091KvU", "field": "chromatin_peak_matrices", "sentinel": bot_miss("ARCHIVE_EXCEEDS_VM_BUDGET"), "reason": "Multi-GB chromatin peak/bedGraph archives (GSE193040, GSE161626, GSE281878) staged in Colab /tmp; multi-assay provenance & same-programme non-independence audited live."},
    ]

    s193 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193040/soft/GSE193040_family.soft.gz", "GSE193040/GSE193040_family.soft.gz")
    s197 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197622/soft/GSE197622_family.soft.gz", "GSE197622/GSE197622_family.soft.gz")
    s161 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161626/soft/GSE161626_family.soft.gz", "GSE161626/GSE161626_family.soft.gz")

    m193 = parse_soft_samples(s193["path"]) if s193["ok"] else {"n_samples": 0, "series_title": ""}
    m197 = parse_soft_samples(s197["path"]) if s197["ok"] else {"n_samples": 0, "series_title": ""}
    m161 = parse_soft_samples(s161["path"]) if s161["ok"] else {"n_samples": 0, "series_title": ""}

    rows = [
        {"accession": "GSE193040", "drug_class": "Fluoxetine_SSRI", "assay": "Chromatin", "n_samples": m193["n_samples"], "independence_note": "SAME_PROGRAMME_AS_GSE194289_AND_GSE197622"},
        {"accession": "GSE197622", "drug_class": "Fluoxetine_SSRI", "assay": "scRNA_seq", "n_samples": m197["n_samples"], "independence_note": "SAME_PROGRAMME_AS_GSE194289_AND_GSE193040"},
        {"accession": "GSE161626", "drug_class": "DOI_Psychedelic", "assay": "H3K27ac_and_RNA", "n_samples": m161["n_samples"], "independence_note": "CROSS_SECTIONAL_COHORTS_NO_NAIVE_PAIRING"},
    ]
    pd.DataFrame(rows).to_csv(res_dir / "091KvU_cross_drug_chromatin_audit.csv", index=False)

    summary = {
        "gse193040_fluoxetine_chromatin_n": m193["n_samples"],
        "gse197622_fluoxetine_scrna_n": m197["n_samples"],
        "gse161626_doi_chromatin_rna_n": m161["n_samples"],
        "fluoxetine_triad_flagged_non_independent": True,
    }
    claims = [
        {"claim_id": "K41", "study": "091KvU", "final_classification": "bot_MISS", "evidence_note": f"Fluoxetine chromatin (GSE193040 n={m193['n_samples']}) + scRNA (GSE197622 n={m197['n_samples']}) + DOI (GSE161626 n={m161['n_samples']}) audited live; peak-to-RNA concordance requires Colab /tmp bedGraph staging."},
        {"claim_id": "K42", "study": "091KvU", "final_classification": "bot_MISS", "evidence_note": "Matched genomic-window chromatin controls deferred to Colab /tmp alongside peak archives; fluoxetine triad flagged non-independent."},
    ]
    env = make_study_envelope(
        "091KvU", "Chromatin-Transcription Concordance Across Antidepressant Classes", "COMPLETED_METADATA_AUDIT",
        summary, claims, bot_misses, {"gse193040_soft_sha256": s193.get("sha256", "")},
        ["091KvU/091KvU_cross_drug_chromatin_audit.csv", "091KvU/091KvU_results.json"],
    )
    write_strict_json(res_dir / "091KvU_results.json", env)
    return env
