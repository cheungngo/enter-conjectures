"""Study 091JvM — Persistent Alternative Splicing and Ribosome-Associated Neuronal RNA (GSE286904)."""
from __future__ import annotations

import csv
from collections import Counter
from typing import Any

import numpy as np
from scipy import stats

from .config import FROZEN_24_MODULES, get_results_dir
from .expression_loader import compute_de_log2cpm, load_gse286904
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .statistics import score_frozen_modules_from_logfc


def run_091jvm() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvM"
    res_dir.mkdir(parents=True, exist_ok=True)

    df_doi, df_psi, meta = load_gse286904()
    doi_cols = set(df_doi.columns)
    psi_cols = set(df_psi.columns)

    # Stratify by Cre-line (neuronal population) x treatment x timepoint
    cre_lines = sorted({m["cre_line"] for m in meta if m["cre_line"]})
    times = sorted({m["time"] for m in meta if m["time"]})

    strat_rows = []
    mod_vectors: dict[str, dict[str, float]] = {}

    # 1. DOI contrasts by Cre-line x Timepoint
    for cre in cre_lines:
        for tp in times:
            tr = [m["col_id"] for m in meta if m["col_id"] in doi_cols and m["cre_line"] == cre and m["time"] == tp and m["treatment"].upper() == "DOI"]
            ct = [m["col_id"] for m in meta if m["col_id"] in doi_cols and m["cre_line"] == cre and m["time"] == tp and m["treatment"].lower() == "saline"]
            if len(tr) >= 3 and len(ct) >= 3:
                de = compute_de_log2cpm(df_doi, tr, ct)
                lfc = dict(zip(de["gene"], de["log2FC"]))
                ms = score_frozen_modules_from_logfc(lfc, FROZEN_24_MODULES)
                key = f"DOI__{cre}__{tp}"
                mod_vectors[key] = {m: ms[m]["z_score"] for m in FROZEN_24_MODULES if isinstance(ms[m]["z_score"], (int, float))}
                n_mod_fdr = sum(1 for m in ms.values() if isinstance(m["q_value"], (int, float)) and m["q_value"] < 0.05)
                strat_rows.append({
                    "contrast": key,
                    "compound": "DOI",
                    "cre_line": cre,
                    "timepoint": tp,
                    "n_treat": len(tr),
                    "n_ctrl": len(ct),
                    "n_genes_tested": int(len(de)),
                    "n_genes_fdr05": int((de["padj"] < 0.05).sum()),
                    "n_genes_nom05": int((de["pvalue"] < 0.05).sum()),
                    "n_modules_fdr05": n_mod_fdr,
                    "P01_LTP_z": ms["P01"]["z_score"],
                    "A01_Rho_z": ms["A01"]["z_score"],
                    "X01_IEG_z": ms["X01"]["z_score"],
                    "X03_OXPHOS_z": ms["X03"]["z_score"],
                })

    # 2. Psilocybin contrasts by Cre-line x Timepoint
    for cre in cre_lines:
        for tp in times:
            tr = [m["col_id"] for m in meta if m["col_id"] in psi_cols and m["cre_line"] == cre and m["time"] == tp and "psi" in m["treatment"].lower()]
            ct = [m["col_id"] for m in meta if m["col_id"] in psi_cols and m["cre_line"] == cre and m["time"] == tp and "sal" in m["treatment"].lower()]
            if len(tr) >= 3 and len(ct) >= 3:
                de = compute_de_log2cpm(df_psi, tr, ct)
                lfc = dict(zip(de["gene"], de["log2FC"]))
                ms = score_frozen_modules_from_logfc(lfc, FROZEN_24_MODULES)
                key = f"PSI__{cre}__{tp}"
                mod_vectors[key] = {m: ms[m]["z_score"] for m in FROZEN_24_MODULES if isinstance(ms[m]["z_score"], (int, float))}
                n_mod_fdr = sum(1 for m in ms.values() if isinstance(m["q_value"], (int, float)) and m["q_value"] < 0.05)
                strat_rows.append({
                    "contrast": key,
                    "compound": "Psilocybin",
                    "cre_line": cre,
                    "timepoint": tp,
                    "n_treat": len(tr),
                    "n_ctrl": len(ct),
                    "n_genes_tested": int(len(de)),
                    "n_genes_fdr05": int((de["padj"] < 0.05).sum()),
                    "n_genes_nom05": int((de["pvalue"] < 0.05).sum()),
                    "n_modules_fdr05": n_mod_fdr,
                    "P01_LTP_z": ms["P01"]["z_score"],
                    "A01_Rho_z": ms["A01"]["z_score"],
                    "X01_IEG_z": ms["X01"]["z_score"],
                    "X03_OXPHOS_z": ms["X03"]["z_score"],
                })

    # 3. Compare DOI vs Psilocybin across matched Cre-line / timepoint module vectors
    doi_vs_psi = []
    for k1, v1 in mod_vectors.items():
        if not k1.startswith("DOI__"):
            continue
        for k2, v2 in mod_vectors.items():
            if not k2.startswith("PSI__"):
                continue
            common = sorted(set(v1.keys()) & set(v2.keys()))
            if len(common) >= 12:
                rho, p = stats.spearmanr([v1[m] for m in common], [v2[m] for m in common])
                doi_vs_psi.append({"doi_contrast": k1, "psi_contrast": k2, "spearman_rho": float(rho), "p_value": float(p)})

    strat_csv = res_dir / "091JvM_gse286904_cre_timepoint_riboRNA.csv"
    if strat_rows:
        with strat_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(strat_rows[0].keys()))
            w.writeheader()
            w.writerows(strat_rows)

    bot_miss_entries = [
        {
            "study": "091JvM",
            "resource": "GSE286904_exon_junction_PSI",
            "sentinel": bot_miss("RAW_JUNCTION_COUNTS_UNAVAILABLE"),
            "reason": "GEO GSE286904 supplementary matrices provide RSEM gene-level ribosome-associated RNA counts (118 samples); exon-level junction/rMATS splicing PSI requires raw BAM/FASTQ or isoform files in GSE286904_RAW.tar (staged in Colab /tmp).",
        }
    ]

    n_mod_sig_contrasts = sum(1 for r in strat_rows if r["n_modules_fdr05"] > 0)

    summary = {
        "accession": "GSE286904",
        "n_samples_total": len(meta),
        "cre_lines": cre_lines,
        "timepoints": times,
        "n_stratified_contrasts": len(strat_rows),
        "n_contrasts_with_module_fdr05": n_mod_sig_contrasts,
        "stratified_contrasts": strat_rows,
        "doi_vs_psilocybin_concordance": doi_vs_psi[:12],
        "classification": "RIBOSOME_ASSOCIATED_RNA_ONLY",
        "claim_H25_status": "bot_MISS",
        "claim_H26_status": "SUPPORTED_CONTEXT_SPECIFIC" if n_mod_sig_contrasts > 0 else "NOT_SUPPORTED",
    }

    env = make_study_envelope(
        study_id="091JvM",
        title="Persistent Alternative Splicing and Ribosome-Associated Neuronal RNA",
        status="EXECUTED_LIVE",
        summary=summary,
        inputs=[{"accession": "GSE286904", "n_samples": len(meta), "cre_lines": cre_lines}],
        outputs=[
            "results/091J/091JvM/091JvM_results.json",
            "results/091J/091JvM/091JvM_gse286904_cre_timepoint_riboRNA.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["enter_core.adjust_pvalues", "frozen_24module_cre_line_stratification"],
        mechanistic_ceiling="Ribosome-associated RNA (RiboTag/TRAP) measures ribosome-bound transcript abundance, not directly quantified protein synthesis rates; exon-junction PSI is explicitly bot_MISS in-VM.",
    )
    write_strict_json(res_dir / "091JvM_results.json", env)
    return env
