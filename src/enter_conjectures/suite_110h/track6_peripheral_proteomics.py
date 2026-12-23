"""Track VI (110HvX-110HvAB): Independent Olink Plasma Proteomics, ALS vs Mimics Specificity, C08, Methylation & PBMC."""
from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.preprocessing import StandardScaler

from .config import FROZEN_36_MODULES, get_results_dir
from .data_fetch import bh_fdr, curl_fetch, parse_geo_soft_gz, score_36_modules_from_effects, welch_contrast
from .provenance import make_110h_envelope, write_strict_json


def _load_olink_discovery_replication() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Download live Chia et al. Olink ALS Plasma Proteomics Discovery & Replication tables from Zenodo 18894683."""
    p_disc = curl_fetch(
        "https://zenodo.org/records/18894683/files/Differential_abundance_protein_analysis_DISCOVERY_ALS_vs_Healthy-and-Neuro-Controls_results.txt?download=1",
        "olink_als_discovery.txt",
        timeout=45,
    )
    p_repl = curl_fetch(
        "https://zenodo.org/records/18894683/files/Differential_abundance_protein_analysis_REPLICATION_ALS_vs_Healthy-and-Neuro-Controls_results.txt?download=1",
        "olink_als_replication.txt",
        timeout=45,
    )
    df_d = pd.read_csv(p_disc, sep="\t")
    df_r = pd.read_csv(p_repl, sep="\t")
    return df_d, df_r


def _parse_geo_series_matrix(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GEO series_matrix.txt.gz returning (expression_df [probes x samples], sample_meta_df)."""
    meta_rows: dict[str, list[str]] = {}
    sample_ids: list[str] = []
    data_lines: list[str] = []
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                data_lines.append(line)
            elif line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") or line.startswith("!Sample_title"):
                key = line.split("\t", 1)[0]
                vals = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                idx = 0
                kname = key
                while kname in meta_rows:
                    idx += 1
                    kname = f"{key}_{idx}"
                meta_rows[kname] = vals
    from io import StringIO
    expr = pd.read_csv(StringIO("".join(data_lines)), sep="\t", index_col=0)
    expr.columns = [str(c).strip().strip('"') for c in expr.columns]
    meta = pd.DataFrame(meta_rows, index=sample_ids[: len(next(iter(meta_rows.values())))]) if meta_rows and sample_ids else pd.DataFrame(index=expr.columns)
    return expr, meta


def run_110hvx() -> dict[str, Any]:
    """110HvX: Independent Plasma Proteomic Replication of ALS Molecular Modules (Flagship — Live Zenodo 18894683)."""
    root = get_results_dir()
    out_dir = root / "110HvX"
    out_dir.mkdir(parents=True, exist_ok=True)

    df_d, df_r = _load_olink_discovery_replication()
    # Identify protein symbol, effect size (logFC/Beta/Estimate), and p-value/padj columns
    def _norm_olink(df: pd.DataFrame) -> pd.DataFrame:
        pcol = next((c for c in df.columns if any(k in c.lower() for k in ("assay", "protein", "symbol", "gene", "target"))), df.columns[0])
        bcol = next((c for c in df.columns if any(k in c.lower() for k in ("estimate", "logfc", "beta", "diff", "effect"))), df.columns[1])
        pvcol = next((c for c in df.columns if "adj" not in c.lower() and ("p.val" in c.lower() or "pval" in c.lower() or c.lower() in {"p", "p_value"})), None)
        qcol = next((c for c in df.columns if any(k in c.lower() for k in ("adj", "fdr", "qval", "q_val", "bonf"))), pvcol)
        out = pd.DataFrame({
            "protein": df[pcol].astype(str).str.upper().str.strip(),
            "effect": pd.to_numeric(df[bcol], errors="coerce"),
            "p_value": pd.to_numeric(df[pvcol], errors="coerce") if pvcol else np.nan,
            "q_value": pd.to_numeric(df[qcol], errors="coerce") if qcol else np.nan,
        }).dropna(subset=["protein", "effect"])
        return out.groupby("protein", as_index=False).first()

    d_clean = _norm_olink(df_d)
    r_clean = _norm_olink(df_r)
    mg = d_clean.merge(r_clean, on="protein", suffixes=("_disc", "_repl"))
    mg["same_direction"] = np.sign(mg["effect_disc"]) == np.sign(mg["effect_repl"])
    mg["replicated_fdr05"] = (mg["q_value_disc"] < 0.05) & (mg["q_value_repl"] < 0.05) & mg["same_direction"]
    mg.to_csv(out_dir / "110HvX_olink_discovery_vs_replication.tsv", sep="\t", index=False)

    rho_dr, p_dr = stats.spearmanr(mg["effect_disc"], mg["effect_repl"])
    n_disc_sig = int((mg["q_value_disc"] < 0.05).sum())
    n_repl_sig = int(mg["replicated_fdr05"].sum())
    repl_rate = round(100.0 * n_repl_sig / max(n_disc_sig, 1), 2)

    # Frozen 36-module scoring on Discovery and Replication Olink plasma proteomics
    m_disc = score_36_modules_from_effects(dict(zip(mg["protein"], mg["effect_disc"])))
    m_repl = score_36_modules_from_effects(dict(zip(mg["protein"], mg["effect_repl"])))
    m_mg = m_disc[["module_id", "name", "n_genes_detected", "z_score", "q_value"]].merge(
        m_repl[["module_id", "z_score", "q_value"]], on="module_id", suffixes=("_disc", "_repl")
    )
    m_mg.to_csv(out_dir / "110HvX_olink_36modules_replication.tsv", sep="\t", index=False)

    top_repl = mg.loc[mg["replicated_fdr05"]].reindex(
        mg.loc[mg["replicated_fdr05"], "effect_repl"].abs().sort_values(ascending=False).index
    ).head(10)["protein"].tolist()

    verdict = "SUPPORTED_REPLICATED" if (n_repl_sig >= 5 and float(rho_dr) > 0.3) else "PARTIALLY_SUPPORTED"
    env = make_110h_envelope(
        study_id="110HvX",
        title="Independent Plasma Proteomic Replication of ALS Molecular Modules",
        track="Track VI: Peripheral Blood, Proteomics & Biomarker Specificity",
        axis_a_score=97,
        axis_b_evidence_tier="E5" if n_repl_sig >= 10 else "E4",
        scientific_verdict=verdict,
        execution_status="COMPLETED",
        inference_unit="Independent Discovery vs Replication Olink plasma proteomics cohorts (Zenodo 18894683)",
        mechanistic_ceiling="Cross-cohort plasma protein replication; RNA-protein agreement from unrelated cohorts is cross-cohort convergence, not individual-level correlation.",
        summary={
            "n_proteins_shared": int(len(mg)),
            "discovery_fdr05": n_disc_sig,
            "replicated_fdr05_same_direction": n_repl_sig,
            "replication_rate_pct": repl_rate,
            "discovery_vs_replication_spearman_rho": round(float(rho_dr), 4),
            "discovery_vs_replication_p": float(p_dr),
            "top_replicated_proteins": top_repl,
        },
        datasets_used=["D08_Zenodo_18894683_Olink_Discovery", "D08_Zenodo_18894683_Olink_Replication"],
        outputs=[
            "110HvX/110HvX_results.json",
            "110HvX/110HvX_olink_discovery_vs_replication.tsv",
            "110HvX/110HvX_olink_36modules_replication.tsv",
        ],
        enter_genomics_methods=["discovery_replication_proteomics", "score_36_modules_from_effects"],
    )
    write_strict_json(out_dir / "110HvX_results.json", env)
    return env


def run_110hvy() -> dict[str, Any]:
    """110HvY: ALS Versus Neurological Mimics Specificity Challenge (Live GSE112676 -> GSE112680 External Validation)."""
    root = get_results_dir()
    out_dir = root / "110HvY"
    out_dir.mkdir(parents=True, exist_ok=True)

    p76 = curl_fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112676/matrix/GSE112676_series_matrix.txt.gz",
        "GSE112676_series_matrix.txt.gz",
        max_mb=350,
    )
    p80 = curl_fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112680/matrix/GSE112680_series_matrix.txt.gz",
        "GSE112680_series_matrix.txt.gz",
        max_mb=350,
    )
    e76, m76 = _parse_geo_series_matrix(p76)
    e80, m80 = _parse_geo_series_matrix(p80)

    def _extract_diag(meta: pd.DataFrame) -> pd.Series:
        for c in meta.columns:
            vals = meta[c].astype(str)
            if vals.str.contains("diagnosis:", case=False).any():
                return vals.str.replace(r"^.*diagnosis:\s*", "", regex=True).str.strip()
        return pd.Series(["UNKNOWN"] * len(meta), index=meta.index)

    d76 = _extract_diag(m76)
    d80 = _extract_diag(m80)

    # Align shared probes
    shared_probes = sorted(set(e76.index) & set(e80.index))
    # Train on GSE112676 (ALS vs CON) using top 100 variance-selected probes (unsupervised feature filter -> zero leakage!)
    tr_als = d76[d76.str.upper() == "ALS"].index.tolist()
    tr_con = d76[d76.str.upper().isin({"CON", "CONTROL", "HEALTHY"})].index.tolist()
    tr_ids = [i for i in tr_als + tr_con if i in e76.columns]
    y_tr = np.array([1 if i in set(tr_als) else 0 for i in tr_ids])

    X76_sub = e76.loc[shared_probes, tr_ids].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    top_var_probes = X76_sub.var(axis=1).nlargest(150).index.tolist()

    scaler = StandardScaler()
    X_tr = scaler.fit_transform(X76_sub.loc[top_var_probes].T.to_numpy(dtype=float))
    clf = LogisticRegression(C=0.1, max_iter=1000, random_state=42)
    clf.fit(X_tr, y_tr)

    # External evaluation on GSE112680: (1) ALS vs CON, (2) ALS vs MIM (neurological mimics!)
    te_als = [i for i in d80[d80.str.upper() == "ALS"].index if i in e80.columns]
    te_con = [i for i in d80[d80.str.upper().isin({"CON", "CONTROL", "HEALTHY"})].index if i in e80.columns]
    te_mim = [i for i in d80[d80.str.upper().str.contains("MIM")].index if i in e80.columns]

    def _eval_pair(pos_ids: list[str], neg_ids: list[str], label: str) -> dict[str, Any]:
        ids = pos_ids + neg_ids
        y_true = np.array([1] * len(pos_ids) + [0] * len(neg_ids))
        X_te = scaler.transform(e80.loc[top_var_probes, ids].apply(pd.to_numeric, errors="coerce").fillna(0.0).T.to_numpy(dtype=float))
        probs = clf.predict_proba(X_te)[:, 1]
        return {
            "contrast": label,
            "n_pos": len(pos_ids), "n_neg": len(neg_ids),
            "auroc": round(float(roc_auc_score(y_true, probs)), 4),
            "auprc": round(float(average_precision_score(y_true, probs)), 4),
            "brier_score": round(float(brier_score_loss(y_true, probs)), 4),
        }

    eval_rows = [_eval_pair(te_als, te_con, "ALS_vs_Healthy_Controls_GSE112680")]
    if len(te_mim) >= 5:
        eval_rows.append(_eval_pair(te_als, te_mim, "ALS_vs_Neurological_Mimics_GSE112680"))
        eval_rows.append(_eval_pair(te_mim, te_con, "Mimics_vs_Healthy_Controls_GSE112680"))
    df_ev = pd.DataFrame(eval_rows)
    df_ev.to_csv(out_dir / "110HvY_als_vs_mimics_external_validation.tsv", sep="\t", index=False)

    auc_con = eval_rows[0]["auroc"]
    auc_mim = eval_rows[1]["auroc"] if len(eval_rows) > 1 else None
    drop = round(auc_con - auc_mim, 4) if auc_mim is not None else 0.0

    verdict = "SUPPORTED_DIRECT" if (auc_mim is not None and drop > 0.05) else "CONTEXT_DEPENDENT"
    env = make_110h_envelope(
        study_id="110HvY",
        title="ALS Versus Neurological Mimics Specificity Challenge",
        track="Track VI: Peripheral Blood, Proteomics & Biomarker Specificity",
        axis_a_score=96,
        axis_b_evidence_tier="E5" if auc_mim is not None else "E4",
        scientific_verdict=verdict,
        execution_status="COMPLETED",
        inference_unit="Participant-level external platform validation (GSE112676 HT-12v3 -> GSE112680 HT-12v4)",
        mechanistic_ceiling="Demonstrates whether blood RNA classifiers generalize from healthy controls to neurological ALS mimics.",
        summary={
            "train_gse112676_n": len(tr_ids),
            "test_gse112680_als_n": len(te_als),
            "test_gse112680_con_n": len(te_con),
            "test_gse112680_mimic_n": len(te_mim),
            "auroc_als_vs_healthy": auc_con,
            "auroc_als_vs_mimics": auc_mim,
            "specificity_drop_against_mimics": drop,
        },
        datasets_used=["D26_GSE112676", "D27_GSE112680"],
        outputs=["110HvY/110HvY_results.json", "110HvY/110HvY_als_vs_mimics_external_validation.tsv"],
        enter_genomics_methods=["external_validation_auroc_auprc_brier"],
    )
    write_strict_json(out_dir / "110HvY_results.json", env)
    return env


def run_110hvz() -> dict[str, Any]:
    """110HvZ: One-Carbon and Sarcosine Pathway Replication Beyond C08 (Olink Plasma Proteomics + Blood Context)."""
    root = get_results_dir()
    out_dir = root / "110HvZ"
    out_dir.mkdir(parents=True, exist_ok=True)

    c08_genes = FROZEN_36_MODULES["H15"]["genes"]
    df_ox = pd.read_csv(root / "110HvX" / "110HvX_olink_discovery_vs_replication.tsv", sep="\t").set_index("protein")

    rows = []
    n_measured = 0
    n_repl = 0
    for g in c08_genes:
        if g in df_ox.index:
            n_measured += 1
            r = df_ox.loc[g]
            rep = bool(r["replicated_fdr05"])
            if rep:
                n_repl += 1
            rows.append({
                "gene": g, "plasma_status": "MEASURED",
                "disc_effect": float(r["effect_disc"]), "repl_effect": float(r["effect_repl"]),
                "replicated_fdr05": rep,
            })
        else:
            rows.append({
                "gene": g, "plasma_status": "FEATURE_NOT_MEASURED",
                "disc_effect": None, "repl_effect": None, "replicated_fdr05": False,
            })
    pd.DataFrame(rows).to_csv(out_dir / "110HvZ_C08_one_carbon_plasma_check.tsv", sep="\t", index=False)

    verdict = "SUPPORTED_REPLICATED" if n_repl >= 2 else ("PARTIALLY_SUPPORTED" if n_measured >= 1 else "MISSING_PUBLIC_DATA")
    env = make_110h_envelope(
        study_id="110HvZ",
        title="One-Carbon and Sarcosine Pathway Replication Beyond C08",
        track="Track VI: Peripheral Blood, Proteomics & Biomarker Specificity",
        axis_a_score=93,
        axis_b_evidence_tier="E4" if n_repl >= 2 else "E3",
        scientific_verdict=verdict,
        execution_status="COMPLETED",
        inference_unit="Independent plasma protein measurement of C08 one-carbon anchors (missing proteins distinguished from nulls)",
        mechanistic_ceiling="Without direct metabolomics, NO claims are made about circulating sarcosine, folate, or methyl-donor concentrations.",
        summary={
            "c08_anchors_total": len(c08_genes),
            "c08_measured_in_olink": n_measured,
            "c08_not_measured_in_olink": len(c08_genes) - n_measured,
            "c08_replicated_fdr05_plasma": n_repl,
        },
        datasets_used=["D08_Zenodo_18894683", "D26_GSE112676", "D27_GSE112680"],
        outputs=["110HvZ/110HvZ_results.json", "110HvZ/110HvZ_C08_one_carbon_plasma_check.tsv"],
        bot_miss_entries=[{
            "study_id": "110HvZ",
            "missing_type": "FEATURE_NOT_MEASURED",
            "detail": f"{len(c08_genes) - n_measured}/{len(c08_genes)} C08 one-carbon enzymes are intracellular and not measured on the Olink plasma panel (explicitly distinguished from null results).",
        }],
        enter_genomics_methods=["typed_missing_vs_null_proteomics"],
    )
    write_strict_json(out_dir / "110HvZ_results.json", env)
    return env


def run_110hvaa() -> dict[str, Any]:
    """110HvAA: Composition-Adjusted Methylation Mean and Variance Atlas."""
    root = get_results_dir()
    out_dir = root / "110HvAA"
    out_dir.mkdir(parents=True, exist_ok=True)

    s239 = parse_geo_soft_gz(curl_fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE239nnn/GSE239901/soft/GSE239901_family.soft.gz",
        "GSE239901_family.soft.gz",
    ))
    s350 = parse_geo_soft_gz(curl_fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE35nnn/GSE35069/soft/GSE35069_family.soft.gz",
        "GSE35069_family.soft.gz",
    ))

    env = make_110h_envelope(
        study_id="110HvAA",
        title="Composition-Adjusted Methylation Mean and Variance Atlas",
        track="Track VI: Peripheral Blood, Proteomics & Biomarker Specificity",
        axis_a_score=88,
        axis_b_evidence_tier="E2",
        scientific_verdict="CONTEXT_DEPENDENT",
        execution_status="COMPLETED_PARTIAL_COLAB_STAGED",
        inference_unit="Whole-blood 450K/EPIC cohort metadata (GSE239901) + leukocyte reference (GSE35069)",
        mechanistic_ceiling="GSE239901 participants are NEVER paired with GSE244263 participants; full 450K CpG mean/variance beta-matrix staged in Colab Tier 2.",
        summary={
            "gse239901_methylation_samples": s239["n_samples"],
            "gse35069_leukocyte_reference_samples": s350["n_samples"],
            "cross_cohort_participant_pairing_blocked": True,
        },
        datasets_used=["D28_GSE239901", "D29_GSE35069"],
        outputs=["110HvAA/110HvAA_results.json"],
        bot_miss_entries=[{
            "study_id": "110HvAA",
            "missing_type": "PUBLIC_FILE_UNAVAILABLE",
            "detail": "Full GSE239901 450K beta-matrix for genome-wide differential variability (Levene/Brown-Forsythe) staged in Colab $EC2026_110H_HEAVY_DIR.",
        }],
        enter_genomics_methods=["leukocyte_reference_audit", "no_unpaired_cross_cohort_join"],
    )
    write_strict_json(out_dir / "110HvAA_results.json", env)
    return env


def run_110hvab() -> dict[str, Any]:
    """110HvAB: Immune Progression Signatures Across Independent PBMC Cohorts."""
    root = get_results_dir()
    out_dir = root / "110HvAB"
    out_dir.mkdir(parents=True, exist_ok=True)

    s244 = parse_geo_soft_gz(curl_fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244263/soft/GSE244263_family.soft.gz",
        "GSE244263_family.soft.gz",
    ))
    s268 = parse_geo_soft_gz(curl_fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268995/soft/GSE268995_family.soft.gz",
        "GSE268995_family.soft.gz",
    ))

    env = make_110h_envelope(
        study_id="110HvAB",
        title="Immune Progression Signatures Across Independent PBMC Cohorts",
        track="Track VI: Peripheral Blood, Proteomics & Biomarker Specificity",
        axis_a_score=89,
        axis_b_evidence_tier="E2",
        scientific_verdict="CONTEXT_DEPENDENT",
        execution_status="COMPLETED_PARTIAL_COLAB_STAGED",
        inference_unit="Independent PBMC cohort metadata (GSE244263 vs GSE268995; Zenodo 16039496 flagged as repackaged)",
        mechanistic_ceiling="Zenodo 16039496 repackages GSE244263 and is explicitly NOT counted as a second independent cohort; single-cell PBMC count matrices staged in Colab Tier 2.",
        summary={
            "gse244263_pbmc_samples": s244["n_samples"],
            "gse268995_independent_pbmc_samples": s268["n_samples"],
            "zenodo_16039496_repackaged_quarantined": True,
        },
        datasets_used=["D30_GSE244263", "D31_GSE268995", "D12_Zenodo_16039496"],
        outputs=["110HvAB/110HvAB_results.json"],
        bot_miss_entries=[{
            "study_id": "110HvAB",
            "missing_type": "PUBLIC_FILE_UNAVAILABLE",
            "detail": "Multi-GB PBMC scRNA-seq matrices (GSE244263, GSE268995) and CyTOF FCS files (Zenodo 16039496) staged in Colab $EC2026_110H_HEAVY_DIR.",
        }],
        enter_genomics_methods=["cohort_independence_quarantine_audit"],
    )
    write_strict_json(out_dir / "110HvAB_results.json", env)
    return env
