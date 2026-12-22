"""Study 091JvB — Chromatin–RNA Concordance and Transcriptional Equivalence."""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import numpy as np

from .config import CANDIDATE_15_GENES, FROZEN_24_MODULES, get_results_dir
from .expression_loader import compute_de_log2cpm, load_gse286904
from .provenance import bot_miss, make_study_envelope, write_strict_json


def run_091jvb() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvB"
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. Audit exact GSE161626 ChIP vs RNA animal overlap from 091JvA map
    v0a_map = get_results_dir() / "091JvA" / "091JvA_animal_library_map.csv"
    chip_animals: set[str] = set()
    rna_animals: set[str] = set()
    rna_by_tp: dict[str, int] = {}
    chip_by_tp: dict[str, int] = {}
    if v0a_map.exists():
        with v0a_map.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if row["assay"] == "H3K27ac_ChIP":
                    chip_animals.add(row["animal_id"])
                    chip_by_tp[row["timepoint"]] = chip_by_tp.get(row["timepoint"], 0) + 1
                elif row["assay"] == "RNA_seq":
                    rna_animals.add(row["animal_id"])
                    rna_by_tp[row["timepoint"]] = rna_by_tp.get(row["timepoint"], 0) + 1

    # 2. Live empirical TOST equivalence & delayed vs acute transcriptional analysis on GSE286904 (DOI 1month vs Saline, 24h vs Saline)
    df_doi, df_psi, meta = load_gse286904()
    # Map metadata rows to exact columns in df_doi
    doi_cols = set(df_doi.columns)
    m_doi = [m for m in meta if m["col_id"] in doi_cols]
    # Group by (treatment, time)
    t_1m_doi = [m["col_id"] for m in m_doi if m["treatment"].upper() == "DOI" and "1month" in m["time"].lower()]
    t_1m_sal = [m["col_id"] for m in m_doi if m["treatment"].lower() == "saline" and "1month" in m["time"].lower()]
    t_24h_doi = [m["col_id"] for m in m_doi if m["treatment"].upper() == "DOI" and ("24h" in m["time"].lower() or "1day" in m["time"].lower() or "day1" in m["time"].lower())]
    t_24h_sal = [m["col_id"] for m in m_doi if m["treatment"].lower() == "saline" and ("24h" in m["time"].lower() or "1day" in m["time"].lower() or "day1" in m["time"].lower())]

    time_values = sorted({m["time"] for m in m_doi})
    # Fallback to exact observed time strings if 24h has a different label
    if not t_24h_doi:
        non_1m = [t for t in time_values if "1month" not in t.lower() and t]
        if non_1m:
            t_early = non_1m[0]
            t_24h_doi = [m["col_id"] for m in m_doi if m["treatment"].upper() == "DOI" and m["time"] == t_early]
            t_24h_sal = [m["col_id"] for m in m_doi if m["treatment"].lower() == "saline" and m["time"] == t_early]

    tost_margin = 0.25
    de_1m = compute_de_log2cpm(df_doi, t_1m_doi, t_1m_sal, tost_margin=tost_margin) if (len(t_1m_doi) >= 2 and len(t_1m_sal) >= 2) else None
    de_early = compute_de_log2cpm(df_doi, t_24h_doi, t_24h_sal, tost_margin=tost_margin) if (len(t_24h_doi) >= 2 and len(t_24h_sal) >= 2) else None

    cand_rows = []
    n_equiv_1m = 0
    n_sig_1m = 0
    n_inconc_1m = 0
    if de_1m is not None:
        de_1m_idx = de_1m.assign(g_up=de_1m["gene"].str.upper()).set_index("g_up")
        n_equiv_1m = int(de_1m["equivalent"].sum())
        n_sig_1m = int((de_1m["padj"] < 0.05).sum())
        n_inconc_1m = int(((de_1m["padj"] >= 0.05) & (~de_1m["equivalent"])).sum())
        for g in CANDIDATE_15_GENES:
            if g in de_1m_idx.index:
                r = de_1m_idx.loc[g]
                if hasattr(r, "iloc") and getattr(r, "ndim", 1) > 1:
                    r = r.iloc[0]
                if bool(r["padj"] < 0.05):
                    cls = "PERSISTENT_RNA_ASSOCIATION"
                elif bool(r["equivalent"]):
                    cls = "EQUIVALENCE_SUPPORTED_NO_MEANINGFUL_RNA_CHANGE"
                else:
                    cls = "INCONCLUSIVE_WIDE_CI"
                cand_rows.append({
                    "gene": g,
                    "log2FC_1month": float(r["log2FC"]),
                    "se_1month": float(r["se"]),
                    "padj_1month": float(r["padj"]),
                    "p_tost_0p25": float(r["p_tost"]),
                    "classification": cls,
                })
            else:
                cand_rows.append({
                    "gene": g,
                    "log2FC_1month": bot_miss("GENE_NOT_EXPRESSED"),
                    "se_1month": bot_miss("GENE_NOT_EXPRESSED"),
                    "padj_1month": bot_miss("GENE_NOT_EXPRESSED"),
                    "p_tost_0p25": bot_miss("GENE_NOT_EXPRESSED"),
                    "classification": bot_miss("GENE_NOT_EXPRESSED"),
                })

    tost_csv = res_dir / "091JvB_candidate_tost_equivalence.csv"
    if cand_rows:
        with tost_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(cand_rows[0].keys()))
            w.writeheader()
            w.writerows(cand_rows)

    bot_miss_entries = [
        {
            "study": "091JvB",
            "resource": "GSE161626_chromatin_RNA_pairing",
            "sentinel": bot_miss("CHROMATIN_RNA_PAIRING_UNRESOLVED"),
            "reason": "GSE161626 ChIP-seq and RNA-seq are cross-sectional cohorts; naive replicate-number pairing is prohibited. Raw 7 GB archive deferred to Colab /tmp.",
        }
    ]

    summary = {
        "gse161626_audit": {
            "n_unique_chip_animals": len(chip_animals),
            "n_unique_rna_animals": len(rna_animals),
            "chip_libraries_by_timepoint": chip_by_tp,
            "rna_libraries_by_timepoint": rna_by_tp,
            "cross_sectional_only": True,
        },
        "gse286904_delayed_equivalence_audit": {
            "observed_timepoints": time_values,
            "n_doi_1month": len(t_1m_doi),
            "n_saline_1month": len(t_1m_sal),
            "tost_margin_log2fc": tost_margin,
            "n_genes_tested_1month": int(len(de_1m)) if de_1m is not None else 0,
            "n_genes_fdr_sig_1month": n_sig_1m,
            "n_genes_tost_equivalent_1month": n_equiv_1m,
            "n_genes_inconclusive_1month": n_inconc_1m,
            "pct_tost_equivalent_1month": round(100.0 * n_equiv_1m / max(len(de_1m), 1), 2) if de_1m is not None else 0.0,
            "n_early_doi": len(t_24h_doi),
            "n_early_sal": len(t_24h_sal),
            "n_genes_fdr_sig_early": int((de_early["padj"] < 0.05).sum()) if de_early is not None else 0,
        },
        "candidate_15_tost": cand_rows,
        "claim_H03_status": "bot_MISS",
        "claim_H04_status": "EQUIVALENCE_SUPPORTED" if n_equiv_1m > 0 else "UNDERPOWERED",
    }

    env = make_study_envelope(
        study_id="091JvB",
        title="Chromatin–RNA Concordance and Transcriptional Equivalence",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[
            {"accession": "GSE161626_family.soft.gz", "role": "animal_overlap_audit"},
            {"accession": "GSE286904_90_doi.gz", "role": "delayed_1month_TOST_equivalence"},
        ],
        outputs=[
            "results/091J/091JvB/091JvB_results.json",
            "results/091J/091JvB/091JvB_candidate_tost_equivalence.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_core.adjust_pvalues", "TOST_equivalence_margin_0.25"],
        mechanistic_ceiling="Persistent chromatin with statistically equivalent steady-state RNA is consistent with regulatory persistence but does not independently establish epigenetic priming.",
    )
    write_strict_json(res_dir / "091JvB_results.json", env)
    return env
