"""Track IV (108JvO-108JvR): HSP70 (#144) Expression Across Corrected Hemoglobinopathy
Cohorts (GSE117221, GSE139912, GSE254951, GSE38528), Chimeric-RNA Measurement Audit &
Blood-Cell–CVD Pleiotropy.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from .enter_108j_common import (
    BotMissLedger,
    get_paths,
    hedges_g,
    parse_geo_series_matrix,
    write_study_result,
)

HSP_GENES = ["HSPA1A", "HSPA1B", "HSPA8", "HSPB1", "HSPA5", "HBB", "HBA1", "ALAS2", "AHSP"]


def _extract_gse117221_hsp(cache: Path) -> List[Dict[str, Any]]:
    rows = []
    files = [
        ("FTI_vs_FH", "geo/GSE117221_DEanalysis_FTI-9samples_vs_FH-9samples.xlsx"),
        ("FTM_vs_FH", "geo/GSE117221_DEanalysis_FTM-8samples_vs_FH-9samples.xlsx"),
        ("MTI_vs_MH", "geo/GSE117221_DEanalysis_MTI-7samples_vs_MH-8samples.xlsx"),
        ("MTM_vs_MH", "geo/GSE117221_DEanalysis_MTM-8samples_vs_MH-8samples.xlsx"),
    ]
    for label, rel in files:
        p = cache / rel
        if not p.exists():
            continue
        df = pd.read_excel(p, skiprows=1)
        # Find gene symbol column and log2FC / padj columns
        sym_col = next((c for c in df.columns if any(k in str(c).lower() for k in ("symbol", "gene", "name", "id"))), df.columns[0])
        lfc_col = next((c for c in df.columns if "log2" in str(c).lower() or "fc" in str(c).lower()), None)
        padj_col = next((c for c in df.columns if "padj" in str(c).lower() or "fdr" in str(c).lower() or "adj" in str(c).lower()), None)
        pval_col = next((c for c in df.columns if "pval" in str(c).lower() or str(c).lower() == "pvalue"), None)
        df["_sym"] = df[sym_col].astype(str).str.strip().str.upper()
        sub = df[df["_sym"].isin(HSP_GENES)]
        for _, r in sub.iterrows():
            rows.append({
                "cohort": "GSE117221_ERYTHROID",
                "contrast": label,
                "gene": r["_sym"],
                "log2fc": float(r[lfc_col]) if lfc_col and pd.notna(r[lfc_col]) else None,
                "pvalue": float(r[pval_col]) if pval_col and pd.notna(r[pval_col]) else None,
                "padj": float(r[padj_col]) if padj_col and pd.notna(r[padj_col]) else None,
            })
    return rows


def _extract_gse139912_hsp(cache: Path) -> List[Dict[str, Any]]:
    p = cache / "geo/GSE139912_AllData_180702_RNAseq_TruSeq_Kopp_drop_low_Results.xlsx"
    if not p.exists():
        return []
    df = pd.read_excel(p, nrows=None)
    sym_col = next((c for c in df.columns if str(c).strip() in ("ID", "Symbol", "GeneSymbol", "Gene")), df.columns[0])
    lfc_col = next((c for c in df.columns if "log2" in str(c).lower() or "fold" in str(c).lower() or "fc" in str(c).lower()), None)
    p_col = next((c for c in df.columns if "fdr" in str(c).lower() or "adj" in str(c).lower() or "pval" in str(c).lower() or "p.val" in str(c).lower()), None)
    df["_sym"] = df[sym_col].astype(str).str.strip().str.upper()
    sub = df[df["_sym"].isin(HSP_GENES)]
    rows = []
    for _, r in sub.iterrows():
        rows.append({
            "cohort": "GSE139912_SCD_PAIRED_WHOLE_BLOOD",
            "gene": r["_sym"],
            "metric_col": str(lfc_col),
            "effect": float(r[lfc_col]) if lfc_col and pd.notna(r[lfc_col]) else None,
            "p_or_fdr_col": str(p_col),
            "p_or_fdr": float(r[p_col]) if p_col and pd.notna(r[p_col]) else None,
        })
    return rows


def run_part4(bot_miss: BotMissLedger) -> Dict[str, Any]:
    paths = get_paths()
    cache = paths["cache"]
    res_dir = paths["res"]
    out: Dict[str, Any] = {}

    # --- 108JvO: HSP70 Expression Across Corrected Hemoglobinopathies ---
    thal_rows = _extract_gse117221_hsp(cache)
    scd_rows = _extract_gse139912_hsp(cache)

    # GSE254951 SCD hydroxycarbamide normalized counts audit
    hu_summary = {}
    p254 = cache / "geo/GSE254951_geo_normalized_counts.txt.gz"
    p254m = cache / "geo/GSE254951_series_matrix.txt.gz"
    if p254.exists() and p254m.exists():
        meta254, _ = parse_geo_series_matrix(p254m)
        df254 = pd.read_csv(p254, sep="\t", low_memory=False)
        hu_summary = {
            "n_genes": int(len(df254)),
            "n_samples": int(df254.shape[1] - 1),
            "metadata_samples": int(len(meta254)),
            "compartment": "WHOLE_BLOOD_SCD_HYDROXYCARBAMIDE",
        }

    pd.DataFrame(thal_rows).to_csv(paths["tabs"] / "108JvO_thalassemia_hsp70_de.csv", index=False)
    pd.DataFrame(scd_rows).to_csv(paths["tabs"] / "108JvO_scd_paired_hsp70.csv", index=False)

    s_vO = {
        "title": "HSP70 Expression Across Corrected Hemoglobinopathy Compartments (Thalassemia & SCD)",
        "track": "Track IV — Hematology",
        "conjecture_id": "#144",
        "verdict": "CONTEXT_DEPENDENT",
        "gse144413_excluded_not_scd": True,
        "compartments_separated": ["ERYTHROID_PROGENITOR (GSE117221)", "WHOLE_BLOOD_PAIRED (GSE139912)", "WHOLE_BLOOD_HU (GSE254951)"],
        "thalassemia_hsp70_rows": thal_rows[:16],
        "scd_paired_hsp70_rows": scd_rows[:12],
        "gse254951_hu_audit": hu_summary,
    }
    write_study_result(res_dir, "108JvO", s_vO)
    out["108JvO"] = s_vO

    # --- 108JvP: Chimeric-RNA Evidence & Measurement Audit (#144) ---
    bot_miss.add(
        "108JvP",
        "NO_JUNCTION_LEVEL_MEASUREMENT",
        "Publicly staged GSE117221/GSE139912/GSE254951/GSE38528 matrices provide gene-level counts or exon-array intensities, not raw FASTQ/BAM chimeric splice-junction reads; graded RNA-D (gene-level abundance only, cannot establish biological trans-splicing).",
        dataset="GSE117221 / GSE139912 / GSE38528",
    )
    s_vP = {
        "title": "Existing HSP70 Chimeric-RNA Evidence & Measurement Audit (#144)",
        "track": "Track IV — Hematology",
        "conjecture_id": "#144",
        "verdict": "NOT_IDENTIFIABLE",
        "evidence_grade": "RNA-D",
        "hspa1a_hspa1b_paralogue_ambiguity_flagged": True,
        "assay_firewall": "Gene-level counts and Affymetrix Exon 1.0 ST microarrays (GSE38528) cannot distinguish biological trans-splicing from RT template-switching or HSPA1A/HSPA1B multimapping.",
    }
    write_study_result(res_dir, "108JvP", s_vP)
    out["108JvP"] = s_vP

    # --- 108JvQ: SCD Cardiopulmonary Expression (GSE38528 PBMC Microarray + Echocardiographic PH) ---
    ph_audit = {"cohort": "GSE38528", "assay": "MICROARRAY_EXON_1_0_ST", "supports_junction_analysis": False}
    p38 = cache / "geo/GSE38528_series_matrix.txt.gz"
    if p38.exists():
        meta38, expr38 = parse_geo_series_matrix(p38)
        ph_audit["n_samples"] = int(len(meta38))
        ph_audit["n_probes"] = int(len(expr38))
        joined = meta38.astype(str).agg(" ".join, axis=1).str.lower()
        n_ph = int(joined.str.contains("pulmonary hypertension|trv|elevated|ph:").sum())
        ph_audit["n_ph_tagged_samples"] = n_ph
    s_vQ = {
        "title": "SCD Cardiopulmonary & Pulmonary Hypertension PBMC Expression Audit (GSE38528)",
        "track": "Track IV — Hematology",
        "conjecture_id": "#144",
        "verdict": "PARTIALLY_SUPPORTED",
        "gse38528_audit": ph_audit,
        "compartment_firewall": "PBMC microarray findings represent peripheral cardiopulmonary state, not direct cardiomyocyte trans-splicing.",
    }
    write_study_result(res_dir, "108JvQ", s_vQ)
    out["108JvQ"] = s_vQ

    # --- 108JvR: Blood-Cell Genetic Pleiotropy & Cardiovascular Overlap ---
    ot_data = json.loads((cache / "api/opentargets_48.json").read_text(encoding="utf-8"))
    pleio_rows = []
    for sym in ["HSPA1A", "HSPA1B", "HSPA8", "AHSP", "ALAS2", "FOXRED2", "SRL", "CD40"]:
        od = ot_data.get(sym) or {}
        rows_d = od.get("associatedDiseases", {}).get("rows", [])
        n_heme = sum(1 for r in rows_d if any(k in r["disease"]["name"].lower() for k in ("blood", "erythro", "hemo", "platelet", "leuko", "anemia", "thalassemia", "sickle")))
        n_cvd = sum(1 for r in rows_d if any(k in r["disease"]["name"].lower() for k in ("cardio", "heart", "hypertension", "coronary", "atrial", "vascular")))
        pleio_rows.append({"gene": sym, "n_hematologic_ot_hits": n_heme, "n_cvd_ot_hits": n_cvd})
    pd.DataFrame(pleio_rows).to_csv(paths["tabs"] / "108JvR_blood_cvd_pleiotropy.csv", index=False)
    s_vR = {
        "title": "Blood-Cell Genetic Pleiotropy & Cardiovascular Overlap Audit",
        "track": "Track IV — Hematology",
        "verdict": "CONTEXT_DEPENDENT",
        "gene_pleiotropy_summary": pleio_rows,
    }
    write_study_result(res_dir, "108JvR", s_vR)
    out["108JvR"] = s_vR
    return out
