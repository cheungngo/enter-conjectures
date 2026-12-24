import tempfile
#!/usr/bin/env python3
"""
REV001C Engineering & Scientific Governance Test Suite (42 Tests)
Must pass 42/42 in BOTH `python3 -m pytest` AND `python3 -O -m pytest`.
"""
import json
import math
import re
from pathlib import Path
import pandas as pd
import pytest

import sys
sys.path.insert(0, str(Path(tempfile.gettempdir()) / "rev001c/scripts"))
import rev001c_core as C

ALLOWED_VERDICTS = {
    "SUPPORTED",
    "PARTIALLY_SUPPORTED",
    "FALSIFIED",
    "INCONCLUSIVE_LOW_POWER",
    "INCONCLUSIVE_BOT_MISS",
    "INVALIDATED_PROVENANCE",
    "EXPLORATORY_ONLY",
}

def _load_track(n: int) -> dict:
    p = C.RES_DIR / f"track{n:02d}_summary.json"
    if not p.exists():
        pytest.fail(f"Missing track summary: {p}")
    return json.loads(p.read_text())

def _check_true(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)

# --- T01-T04: Core Frozen Registries ---
def test_01_candidates_48_frozen():
    _check_true(len(C.CANDIDATES_48) == 48, f"Expected 48 candidates, got {len(C.CANDIDATES_48)}")
    _check_true(len(set(C.CANDIDATES_48)) == 48, "Duplicate candidate symbols detected")
    _check_true(len(C.ORIG12) == 12 and set(C.ORIG12).issubset(set(C.CANDIDATES_48)), "ORIG12 must be subset of CANDIDATES_48")

def test_02_noc_public48_frozen():
    _check_true(len(C.NOC_PUBLIC48) == 48, f"Expected 48 modules, got {len(C.NOC_PUBLIC48)}")
    reg = pd.read_csv(C.TABLES_DIR / "REV001CvAO_8axis_specificity_resilience_ledger.csv")
    axes = set(reg["axis"].unique())
    _check_true(len(axes) == 8, f"Expected 8 biological axes, got {len(axes)}")

def test_03_dims_40_frozen():
    _check_true(len(C.DIMS_40) == 40, f"Expected 40 evidence dimensions, got {len(C.DIMS_40)}")
    dim_ids = [d[0] for d in C.DIMS_40]
    _check_true(len(set(dim_ids)) == 40, "Duplicate dimension IDs detected")

def test_04_atlas_product_is_3840():
    _check_true((len(C.CANDIDATES_48) + len(C.NOC_PUBLIC48)) * len(C.DIMS_40) == 3840, "Atlas dimensions must equal 96*40=3840")

# --- T05-T08: Strict JSON Integrity ---
def test_05_all_10_track_summaries_exist():
    for i in range(1, 11):
        p = C.RES_DIR / f"track{i:02d}_summary.json"
        _check_true(p.exists() and p.stat().st_size > 50, f"Missing or empty {p}")

def test_06_strict_json_no_nan_infinity():
    json_files = list(C.RES_DIR.rglob("*.json")) + list(C.MANIFEST_DIR.glob("*.json"))
    _check_true(len(json_files) >= 13, f"Expected >=13 JSON artifacts, found {len(json_files)}")
    bad_pat = re.compile(r"(?<![A-Za-z0-9_\"])(NaN|Infinity|-Infinity)(?![A-Za-z0-9_\"])")
    for jf in json_files:
        txt = jf.read_text()
        _check_true(not bad_pat.search(txt), f"Non-standard JSON token in {jf}")
        json.loads(txt)

def test_07_input_manifest_sha256_schema():
    m = json.loads((C.MANIFEST_DIR / "input_sha256.json").read_text())
    _check_true(len(m) >= 25, f"Expected >=25 live input files, got {len(m)}")
    for k, v in m.items():
        _check_true("sha256" in v and "bytes" in v, f"Invalid manifest entry for {k}")
        _check_true(len(v["sha256"]) == 64 and v["bytes"] > 100, f"Bad hash/size for {k}")

def test_08_output_manifest_sha256_schema():
    m = json.loads((C.MANIFEST_DIR / "output_sha256.json").read_text())
    _check_true(len(m) >= 50, f"Expected >=50 output files in manifest, got {len(m)}")
    for k, v in m.items():
        _check_true("sha256" in v and "bytes" in v and len(v["sha256"]) == 64, f"Bad output manifest entry for {k}")

# --- T09-T12: Public Data Provenance & Integrity ---
def test_09_public_data_registry_csv():
    df = pd.read_csv(C.TABLES_DIR / "REV001Cv0_public_data_registry.csv")
    _check_true(len(df) >= 25, f"Expected >=25 rows in public data registry, got {len(df)}")

def test_10_no_html_error_pages_in_data():
    for p in C.DATA_DIR.rglob("*"):
        if p.is_file() and p.suffix in {".json", ".tsv", ".csv"}:
            head = p.read_bytes()[:100].lstrip()
            _check_true(not head.startswith(b"<!DOCTYPE") and not head.startswith(b"<html"), f"HTML error page in {p}")

def test_11_gse332646_matrices_present():
    _check_true((C.DATA_DIR / "geo/GSE332646_WTDouble_DESeq2_normed.txt.gz").exists(), "Missing WT GSE332646 matrix")
    _check_true((C.DATA_DIR / "geo/GSE332646_MgmtDouble_DESeq2_normed2.txt.gz").exists(), "Missing Mgmt GSE332646 matrix")

def test_12_gse182860_and_human_cohorts_present():
    for rel in ["geo/GSE182860_RAW.tar", "geo/GSE93392_series_matrix.txt.gz", "geo/GSE6764_series_matrix.txt.gz", "geo/GSE89632_series_matrix.txt.gz"]:
        _check_true((C.DATA_DIR / rel).exists(), f"Missing {rel}")

# --- T13-T16: Track I Forensic Drift & Calibration ---
def test_13_track1_drift_reconciliation():
    s1 = _load_track(1)
    _check_true(s1["vA_sfl_exact_degs"] == 8, f"Expected SFL=8, got {s1['vA_sfl_exact_degs']}")
    _check_true(s1["vA_dge_exact_degs"] == 9, f"Expected 3'DGE=9, got {s1['vA_dge_exact_degs']}")
    _check_true(s1["vA_ddit4_rev001a_reconciled"] == 5 and s1["vA_ddit4_recomputed_lobo"] == 0, "DDIT4 LOBO reconciliation mismatch")

def test_14_track1_null_calibration():
    s1 = _load_track(1)
    _check_true(s1["vB_exact_cov_calibration_max_fpr"] <= 0.07, f"Null FPR too high: {s1['vB_exact_cov_calibration_max_fpr']}")
    _check_true(s1["vE_null_drift_models"] == 0, "Expected 0 calibration-drifting models")

def test_15_track1_cohort_independence_graph():
    s1 = _load_track(1)
    _check_true(s1["vC_independent_pairs"] >= 3, "Expected >=3 genuinely independent external pairs")
    df = pd.read_csv(C.TABLES_DIR / "REV001CvC_cohort_independence_graph.csv")
    _check_true("SHARED_LAB_WITHIN_LINEAGE" in set(df["independence_class"]), "Caco-2 shared provenance must be explicitly tagged")

def test_16_track1_main_vs_interaction_ratio():
    s1 = _load_track(1)
    _check_true(s1["vD_main_vs_int_r_ratio"] >= 3.0, "Main effects must exceed interactions >=3x")
    _check_true(s1["vD_det_rate_discordance_rho"] <= -0.30, "Detection rate discordance rho must be <= -0.30")

# --- T17-T21: Track II DNA-Repair Gated Damage Memory ---
def test_17_track2_sample_and_ortholog_scale():
    s2 = _load_track(2)
    _check_true(s2["n_mice_gse332646"] == 213, f"Expected 213 mice, got {s2['n_mice_gse332646']}")
    _check_true(s2["n_orthologs"] >= 14000, f"Expected >=14,000 orthologs, got {s2['n_orthologs']}")

def test_18_track2_wt_resolution_vs_mgmt_persistence():
    s2 = _load_track(2)
    _check_true(s2["vG_wt_day1_sig"] > 500 and s2["vG_wt_m10_sig"] == 0, "WT must show acute response and full Month10 resolution")
    _check_true(s2["vG_mgmt_m10_sig"] >= 300, f"Mgmt-/- must retain >=300 DEGs at Month10, got {s2['vG_mgmt_m10_sig']}")

def test_19_track2_memory_classes():
    s2 = _load_track(2)
    mc = s2["vF_memory_counts"]
    _check_true(sum(mc.values()) == s2["n_orthologs"], "Memory class counts must sum to n_orthologs")
    _check_true(mc["PERSISTENT_RESPONSE"] >= 100 and mc["DELAYED_RESPONSE"] >= 100, "Persistent & delayed classes must each be >=100")

def test_20_track2_aging_confound_ruled_out():
    s2 = _load_track(2)
    _check_true(s2["vI_late_ndma_vs_saline_age_r"] < 0.25, f"Aging confound r too high: {s2['vI_late_ndma_vs_saline_age_r']}")

def test_21_track2_variance_only_memory():
    s2 = _load_track(2)
    _check_true(s2["vJ_variance_only_memory_n"] >= 10, f"Expected >=10 variance-only memory genes, got {s2['vJ_variance_only_memory_n']}")

# --- T22-T26: Track III Multistage & Human Carcinogenesis ---
def test_22_track3_rat_den_hcc():
    s3 = _load_track(3)
    _check_true(s3["vK_gse182860_n_tumor"] == 16 and s3["vK_gse182860_n_nontumor"] == 24, "GSE182860 sample split mismatch")
    _check_true(s3["vK_gse182860_de_fdr05"] >= 3000, "GSE182860 DEGs must be >=3,000")

def test_23_track3_mouse_multistage_hcc():
    s3 = _load_track(3)
    _check_true(s3["vL_gse93392_adv_de_fdr05"] >= 3000, "GSE93392 AdvHCC DEGs must be >=3,000")

def test_24_track3_human_multistage_hcc():
    s3 = _load_track(3)
    _check_true(s3["vN_gse6764_hcc_de_fdr05"] >= 2000, "GSE6764 Human HCC DEGs must be >=2,000")
    _check_true(s3["vN_gse6764_cirr_de_fdr05"] >= 200, "GSE6764 Cirrhosis DEGs must be >=200")

def test_25_track3_rat_human_nonprolif_convergence():
    s3 = _load_track(3)
    _check_true(s3["vN_rat_vs_human_hcc_mod_r"] >= 0.40, "Rat->Human HCC module r must be >=0.40")
    _check_true(s3["vN_rat_vs_human_nonprolif_mod_r"] >= 0.30, "Non-proliferative Rat->Human r must survive (>=0.30)")

def test_26_track3_nash_negative_control():
    s3 = _load_track(3)
    _check_true(s3["vO_gse89632_nash_de_fdr05"] >= 2000, "GSE89632 NASH DEGs must be >=2,000")

# --- T27-T29: Track IV Somatic Evolution ---
def test_27_track4_prjeb37808_manifest():
    s4 = _load_track(4)
    _check_true(s4["vQ_prjeb37808_runs"] >= 3000 and s4["vQ_prjeb37808_samples"] >= 400, "PRJEB37808 scale mismatch")
    _check_true(s4["vT_mean_samples_per_animal_cluster"] > 1.5, "Multi-tumor animal clustering must exceed 1.5")

def test_28_track4_tcga_lihc_enrichment():
    s4 = _load_track(4)
    _check_true(s4["vR_tcga_lihc_top_mutated_n"] >= 150, "TCGA-LIHC mutated gene count too low")
    _check_true(s4["vS_tcga_mut_vs_de_odds_ratio"] >= 1.3 and s4["vS_tcga_mut_vs_de_p"] < 0.05, "TCGA-LIHC vs HCC DE enrichment failed")

def test_29_track4_orig12_zero_somatic_drivers():
    s4 = _load_track(4)
    _check_true(len(s4["vS_tcga_mut_in_orig12"]) == 0, "Expected 0 Orig12 genes in TCGA-LIHC top-200")

# --- T30-T32: Track V Orthogonal Multi-Omics & Firewall ---
def test_30_track5_pxd021142_linkage_firewall():
    s5 = _load_track(5)
    _check_true(s5["vV_pxd021142_linkage_class"] == "RELATED_STUDY", "PXD021142 must be classified as RELATED_STUDY")
    _check_true(s5["vV_pxd021142_n_files"] >= 5, "Expected >=5 PRIDE files for PXD021142")

def test_31_track5_phospho_bot_miss_preserved():
    s5 = _load_track(5)
    st = s5["vW_phospho_quantitative_matrix_status"]
    _check_true(st["status"] == "bot_MISS" and st["reason"] == "UNAVAILABLE_PUBLIC_FILE", "Phospho missingness must be bot_MISS:UNAVAILABLE_PUBLIC_FILE")

def test_32_track5_tggates_pathology():
    s5 = _load_track(5)
    _check_true(s5["vY_tggates_single24h_path_findings"] >= 5 and s5["vY_tggates_single24h_alt_fc"] > 1.2, "TG-GATEs pathology/ALT check failed")

# --- T33-T35: Track VI Spatial Architecture Firewall ---
def test_33_track6_visium_unit_firewall():
    s6 = _load_track(6)
    _check_true(s6["vAA_gse332601_deposited_sections"] == 4, "Expected 4 deposited Visium sections")
    _check_true(s6["vAA_animals_per_arm_timepoint"] == 1, "Expected n=1 animal/arm")
    _check_true(s6["vAA_permitted_inference"] == "WITHIN_SECTION_DESCRIPTIVE_ONLY", "Spatial inference must be restricted to WITHIN_SECTION_DESCRIPTIVE_ONLY")

def test_34_track6_morans_i_elevation():
    s6 = _load_track(6)
    _check_true(s6["vAB_ndma_over_saline_ratio"] >= 2.0, "NDMA Moran's I must exceed Saline by >=2x")
    _check_true(s6["vAC_metabolic_zonation_median_morans_I"] > s6["vAC_injury_remodeling_median_morans_I"], "Zonation Moran's I must exceed injury remodeling")

def test_35_track6_external_spatial_bot_miss():
    s6 = _load_track(6)
    _check_true(s6["vAE_human_spatial_external_status"]["status"] == "bot_MISS", "External human spatial must be bot_MISS")

# --- T36-T38: Tracks VII-IX Cellularity, Specificity & Translational Firewall ---
def test_36_track7_cellularity_and_fractionated_liver():
    s7 = _load_track(7)
    _check_true(s7["vAF_hpa_matched_48"] == 48, "HPA must match 48/48 candidates")
    _check_true(s7["vAG_gse63726_hc_de_fdr05"] >= 200 and s7["vAG_gse63726_npc_de_fdr05"] >= 100, "GSE63726 HC/NPC DEG counts too low")

def test_37_track8_lodo_and_mimics():
    s8 = _load_track(8)
    _check_true(s8["vAN_lodo_rat_sign_stable_pct"] >= 80.0 and s8["vAN_lodo_human_sign_stable_pct"] >= 75.0, "LODO stability below floor")
    _check_true(s8["vAK_phh_mnu_mimic_overlap_pct"] >= 50.0, "PHH MNU mimic overlap expected >=50%")

def test_38_track9_translational_firewall():
    s9 = _load_track(9)
    _check_true(s9["vAR_ot_hcc_matched_48"] >= 35 and s9["vAR_ot_cirrhosis_matched_48"] >= 35, "Open Targets coverage too low")
    _check_true(s9["vAT_human_exposure_status"]["reason"] == "NO_DIRECT_HUMAN_EXPOSURE_COHORT", "Human exposure firewall reason mismatch")

# --- T39-T42: Track X Atlas, Grader, Paradoxes, KG & Figures ---
def test_39_atlas_3840_and_bot_miss_never_zero():
    df = pd.read_csv(C.ATLAS_DIR / "REV001CvAZ_evidence_atlas_3840.csv")
    _check_true(len(df) == 3840, f"Expected 3840 atlas rows, got {len(df)}")
    obs = (df["status"] == "OBSERVED").sum()
    _check_true(obs / 3840 > 0.75, f"Observed atlas coverage too low: {obs}/3840")
    miss = df[df["status"].str.startswith("bot_MISS")]
    _check_true(len(miss) > 0, "Expected explicit bot_MISS slots")
    _check_true(miss["value"].isna().all(), "bot_MISS slots must NEVER be coerced to 0.0 (must be NaN/null)")
    _check_true(set(miss["status"]) >= {"bot_MISS:NOT_PROFILED", "bot_MISS:UNAVAILABLE_PUBLIC_FILE", "bot_MISS:NO_DIRECT_HUMAN_EXPOSURE_COHORT"}, "Required bot_MISS reason codes missing")

def test_40_100_hypothesis_grader_contract():
    df = pd.read_csv(C.GRADER_DIR / "REV001CvAZ_100_hypothesis_ledger.csv")
    _check_true(len(df) == 100, f"Expected 100 hypotheses, got {len(df)}")
    _check_true(df["hypothesis_id"].nunique() == 100, "Duplicate hypothesis IDs")
    _check_true(set(df["verdict"]).issubset(ALLOWED_VERDICTS), f"Invalid verdicts: {set(df['verdict']) - ALLOWED_VERDICTS}")
    _check_true((df["verdict"] == "FALSIFIED").sum() >= 5, "Falsification-first suite must contain genuine FALSIFIED verdicts")

def test_41_paradox_ledger_and_kg_audit():
    px = pd.read_csv(C.TABLES_DIR / "REV001CvAX_24_paradox_ledger.csv")
    _check_true(len(px) == 24, f"Expected 24 paradoxes, got {len(px)}")
    kg = json.loads((C.KG_DIR / "REV001CvAY_knowledge_graph_audit.json").read_text())
    _check_true(kg["n_nodes"] >= 100 and kg["n_edges"] >= 120, "KG node/edge floor not met")
    _check_true(kg["contradiction_or_failure_edges"] >= 2, "KG must include explicit contradiction/failure edges")
    _check_true((C.KG_DIR / "REV001CvAY_knowledge_graph.graphml").exists(), "Missing GraphML artifact")

def test_42_all_16_figures_valid_pngs():
    figs = sorted(C.FIGS_DIR.glob("Fig*.png"))
    _check_true(len(figs) == 16, f"Expected 16 figures, found {len(figs)}")
    for fp in figs:
        _check_true(fp.stat().st_size > 20_000, f"Figure too small/corrupt: {fp.name}")
        _check_true(fp.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n", f"Invalid PNG header: {fp.name}")
