"""Comprehensive ENTER-SIS 4.2 verification & analytical unit tests for Suite 109B (v16.0.0).

Upgraded in v16.0.0 (Fix B3): uses explicit pytest.fail() via _check() instead of bare assert
so every single check executes identically under both `python3 -m pytest` and `python3 -O -m pytest`.
"""
from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from enter_conjectures.suite_109b.core_109b import (
    GOVERNANCE_109B,
    MODULES_16,
    Paths109B,
    enter_acat,
    enter_bh_fdr,
    enter_pool_re,
    nested_cv_binary_eval,
    ols_with_optional_cluster,
    paired_tost_cgr,
    welch_hedges_tost,
)

PATHS = Paths109B.discover(create_dirs=False)
RESULTS_DIR = PATHS.results

EXPECTED_STUDY_FILES = [
    "109BvA_MC38_Subline_Identity.json",
    "109BvB_BRCA1_HRD_Replication_Stress.json",
    "109BvC_POLE_MMR_Hypermutator.json",
    "109BvD_Checkpoint_Toxicity_irAE.json",
    "109BvE_HIV_Host_Immune_Exhaustion.json",
    "109BvF_MHC_ClassI_Antigen_Presentation.json",
    "109BvG_RNA_Processing_ISG_ADAR1_Senescence.json",
    "109BvH_HIV_Epigenetic_Aging_Confounding.json",
    "109BvI_LINC01278_LINE1_SexStratified.json",
    "109BvJ_Comparative_Genome_Orthology.json",
    "109BvK_Natural_System_Evidence_Grading.json",
    "109BvL_Master_Synthesis_Audit.json",
]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _strict_loads(text: str):
    def _reject_const(tok: str):
        raise ValueError(f"Non-RFC8259 JSON constant encountered: {tok}")
    obj = json.loads(text, parse_constant=_reject_const)
    json.dumps(obj, allow_nan=False)
    return obj


def test_01_governance_constants_enter_sis_42():
    _check(GOVERNANCE_109B["GOVERNANCE_SPEC"] == "ENTER-SIS 4.2", "GOVERNANCE_SPEC mismatch")
    _check(GOVERNANCE_109B["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(GOVERNANCE_109B["CONTROLLED_ACCESS_DATA"] is False, "CONTROLLED_ACCESS_DATA must be False")
    _check(GOVERNANCE_109B["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _check(GOVERNANCE_109B["SILENT_IMPUTATION"] is False, "SILENT_IMPUTATION must be False")
    _check(GOVERNANCE_109B["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(GOVERNANCE_109B["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")
    _check(len(MODULES_16) == 16, f"Expected 16 modules, got {len(MODULES_16)}")


def test_02_all_12_study_jsons_strict_rfc8259_and_master_summary_fix_b1():
    total_bot_miss = 0
    for fname in EXPECTED_STUDY_FILES:
        p = RESULTS_DIR / fname
        _check(p.exists(), f"Missing study artifact: {fname}")
        data = _strict_loads(p.read_text(encoding="utf-8"))
        _check("study_id" in data, f"Missing study_id in {fname}")
        _check(data.get("governance", {}).get("BAR_INCREMENT") == 0, f"BAR_INCREMENT != 0 in {fname}")
        for w in data.get("bot_miss_witnesses", []):
            total_bot_miss += 1
            _check(w.get("status") == "bot_MISS", f"Bad bot_MISS status in {fname}")
            _check(w.get("zero_imputed") is False, f"zero_imputed must be False in {fname}")
            _check(str(w.get("sentinel", "")).startswith("bot_MISS["), f"Bad sentinel in {fname}")
    _check(total_bot_miss >= 15, f"Expected >=15 bot_MISS witnesses, got {total_bot_miss}")

    # Verify Fix B1: 109B_MASTER_SUMMARY.json has populated ledger_summary, figures, and per-study verdicts
    master = _strict_loads((RESULTS_DIR / "109B_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    _check(master["total_studies"] == 12, "Expected total_studies == 12")
    lsum = master.get("ledger_summary", {})
    _check(lsum.get("total_ledgers") == 18 and lsum.get("passed") == 18 and lsum.get("all_pass") is True, f"Bad ledger_summary: {lsum}")
    _check(len(master.get("figures", [])) == 6, f"Expected 6 figures in master summary, got {master.get('figures')}")
    for sid, sinfo in master.get("studies", {}).items():
        _check(bool(sinfo.get("outcome_class")), f"Empty outcome_class for {sid}")
        _check(bool(sinfo.get("evidence_grade")), f"Empty evidence_grade for {sid}")
        _check(bool(sinfo.get("primary_verdict")), f"Empty primary_verdict for {sid}")


def test_03_audit_b01_b04_b07_b08_b09_b10_live_verifications():
    d_a = _strict_loads((RESULTS_DIR / "109BvA_MC38_Subline_Identity.json").read_text(encoding="utf-8"))
    titles = d_a["audit_b01_gse84264_verification"]["sample_titles"]
    _check(all("YUMM" in t for t in titles), "GSE84264 YUMM audit failed")

    d_b = _strict_loads((RESULTS_DIR / "109BvB_BRCA1_HRD_Replication_Stress.json").read_text(encoding="utf-8"))
    _check(any("UNANNOTATED_GENOME" in w["sentinel"] for w in d_b["bot_miss_witnesses"]), "Missing UNANNOTATED_GENOME witness")
    _check(d_b["tcga_human_cancer_results"]["BRCA"]["group_counts"]["BRCA1_truncating_or_homdel"] > 0, "Expected TCGA BRCA1 truncating/homdel > 0")

    d_d = _strict_loads((RESULTS_DIR / "109BvD_Checkpoint_Toxicity_irAE.json").read_text(encoding="utf-8"))
    _check(d_d["gse186143_toxicity_cohort"]["n_clinical_patients"] >= 50, "Expected >=50 GSE186143 clinical patients")
    _check(d_d["gse78220_antipd1_response_isolated"]["n_patients"] == 28, "Expected 28 GSE78220 patients")

    d_e = _strict_loads((RESULTS_DIR / "109BvE_HIV_Host_Immune_Exhaustion.json").read_text(encoding="utf-8"))
    b08 = d_e["audit_b08_gse144332_compartment_verification"]
    _check(b08["mean_log2_CD4"] is not None and b08["mean_log2_CD8A"] is not None, "Missing CD4/CD8A means")
    _check(b08["mean_log2_CD4"] > b08["mean_log2_CD8A"], "Expected mean_log2_CD4 > mean_log2_CD8A")

    d_g = _strict_loads((RESULTS_DIR / "109BvG_RNA_Processing_ISG_ADAR1_Senescence.json").read_text(encoding="utf-8"))
    _check("Tier G1" in d_g["mechanistic_ceiling"], "Expected Tier G1 mechanistic ceiling")
    _check(d_g["a549_ISG_IFNB_vs_Vehicle"]["p_welch"] < 1e-4, "Expected A549 ISG IFNB p_welch < 1e-4")

    d_h = _strict_loads((RESULTS_DIR / "109BvH_HIV_Epigenetic_Aging_Confounding.json").read_text(encoding="utf-8"))
    _check(d_h["within_hiv_severity_associations"]["cd4_cd8_ratio_vs_EAA"]["p_value"] < 0.01, "Expected CD4/CD8 vs EAA p < 0.01")
    _check(d_h["nested_cv_accelerated_eaa_classification"]["flow_cytometry_leukocytes"]["oof_auc"] > 0.60, "Expected flow cytometry OOF AUC > 0.60")

    d_i = _strict_loads((RESULTS_DIR / "109BvI_LINC01278_LINE1_SexStratified.json").read_text(encoding="utf-8"))
    _check(d_i["gtex_v8_linc01278_summary"]["n_tissues"] == 54, "Expected 54 GTEx v8 tissues")
    _check(any("CXNOREP39_NOT_RESOLVED" in w["sentinel"] for w in d_i["bot_miss_witnesses"]), "Missing CXNOREP39_NOT_RESOLVED witness")


def test_04_18_ledgers_and_14_csvs_parseable():
    df = pd.read_csv(RESULTS_DIR / "109B_18LEDGER_AUDIT.csv")
    _check(len(df) == 18, f"Expected 18 ledgers, got {len(df)}")
    _check(bool((df["status"] == "PASS").all()), "Non-PASS ledger encountered")

    csvs = sorted(RESULTS_DIR.rglob("*.csv"))
    _check(len(csvs) == 14, f"Expected 14 CSV tables in results/109B, got {len(csvs)}")
    for cf in csvs:
        tbl = pd.read_csv(cf)
        _check(len(tbl.columns) > 0 and len(tbl) > 0, f"Empty CSV: {cf.name}")


def test_05_six_publication_figures_300dpi_exist():
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    _check(len(figs) == 6, f"Expected 6 figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 50_000, f"Figure too small: {f.name}")


def test_06_sha256_manifest_integrity():
    mpath = RESULTS_DIR / "SHA256_MANIFEST_109B.json"
    _check(mpath.exists(), "SHA256_MANIFEST_109B.json missing")
    manifest = _strict_loads(mpath.read_text(encoding="utf-8"))
    files = manifest["files"]
    _check(isinstance(files, dict) and len(files) == 35, f"Expected 35 manifest files, got {len(files)}")
    for rel, meta in files.items():
        expected = meta["sha256"] if isinstance(meta, dict) else meta
        fp = RESULTS_DIR / rel
        _check(fp.exists(), f"Manifest file missing: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_07_enter_genomics_wrappers_and_stats_engines():
    qs = enter_bh_fdr([0.001, 0.04, 0.20, None])
    _check(qs[0] is not None and qs[0] < 0.01, "BH-FDR q[0] failed")
    _check(qs[3] is None, "BH-FDR must preserve None without imputing")
    _check(qs[0] <= qs[1] <= qs[2], "BH-FDR monotonicity failed")

    p_acat = enter_acat([0.001, 0.5, 0.8])
    _check(p_acat is not None and 0.0 < p_acat < 0.01, "ACAT failed")

    re_res = enter_pool_re([0.4, 0.6, 0.5], [0.1, 0.12, 0.11])
    _check(re_res["k"] == 3 and 0.4 < re_res["estimate"] < 0.6, "PM-HKSJ RE estimate failed")
    _check("enter_core.pool_effects" in re_res["engine"], "Expected enter_core.pool_effects engine")

    rng = np.random.default_rng(42)
    r_eq = welch_hedges_tost(rng.normal(0.0, 0.2, 120), rng.normal(0.01, 0.2, 120), delta_tost=0.25)
    _check(r_eq["classification"] == "EQUIVALENT_WITHIN_MARGIN", f"Unexpected TOST classification: {r_eq}")

    p_tost = paired_tost_cgr(rng.normal(0.0, 0.05, 40), delta_tost=0.25)
    _check(p_tost["equivalent"] is True and p_tost["engine"] == "cgr_enter.tost_equivalence_test", "Paired TOST failed")

    X = np.linspace(0, 1, 30)
    y = 2.0 * X + rng.normal(0, 0.1, 30)
    clusters = np.repeat(np.arange(10), 3)
    r_ols = ols_with_optional_cluster(y, X, cluster_ids=clusters, feature_index=0)
    _check("enter_cell.donor_clustered_ols" in r_ols["engine"] and abs(r_ols["beta"] - 2.0) < 0.3, "CR2 OLS failed")

    X_cv = np.vstack([rng.normal(1.0, 0.8, (30, 3)), rng.normal(-1.0, 0.8, (30, 3))])
    y_cv = np.array([1] * 30 + [0] * 30)
    cv_res = nested_cv_binary_eval(X_cv, y_cv, n_splits=5, seed=109)
    _check(cv_res["oof_auc"] > 0.90 and 0.0 <= cv_res["brier_score"] <= 0.25, "Nested CV failed")


def test_08_portable_notebook_109b_clean():
    nb_path = Path(__file__).resolve().parents[1] / "notebooks" / "Programme_109B_12Studies.ipynb"
    _check(nb_path.exists(), "Portable 109B notebook missing")
    raw = nb_path.read_text(encoding="utf-8")
    _check("/content/drive" not in raw and "MyDrive" not in raw, "Hardcoded Colab Drive path found in 109B notebook")
    nb = _strict_loads(raw)
    for idx, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") == "code":
            src = "".join(cell.get("source", []))
            ast.parse(src)
            _check("assert " not in src, f"Bare assert found in 109B notebook cell {idx}")
