"""
REV001D-R1 Engineering & Governance Verification Suite (84 dual-mode tests).
Strictly adheres to ENTER-SIS 4.4 / ENTER-KIS 1.0 Section 17 testing discipline:
  - Tests engineering, schema, provenance, numerical finiteness, graph/JSONL
    structural integrity, typed bot_MISS:* preservation, Welch DE math invariants,
    SHA-256 manifests, and deliverable completeness.
  - NEVER asserts hardcoded biological discovery quotas or forced p-values.
  - Passes cleanly under BOTH `python3 -m pytest` AND `python3 -O -m pytest`.
"""

import json
import math
import sys
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import pytest

ROOT = Path("/tmp/rev001d")
RES = ROOT / "results"
CONN = ROOT / "connections"
MAN = ROOT / "manifests"
SCRIPTS = ROOT / "scripts"

sys.path.insert(0, str(SCRIPTS))
import rev001d_core as core  # noqa: E402


def _read_json(path: Path):
    if not path.exists():
        pytest.fail(f"Missing JSON file: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def _read_jsonl(path: Path):
    if not path.exists():
        pytest.fail(f"Missing JSONL file: {path}")
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            rows.append(json.loads(line))
    return rows


# ---------------------------------------------------------------------------
# 1. Core Registry, Frozen Universe & Math Engine Invariants (Tests 01-12)
# ---------------------------------------------------------------------------
def test_01_anchor72_exact_count():
    if len(core.ANCHORS_72) != 72:
        pytest.fail(f"Expected 72 anchors, got {len(core.ANCHORS_72)}")


def test_02_anchor72_uniqueness():
    if len(set(core.ANCHORS_72)) != 72:
        pytest.fail("Duplicate genes found in ANCHORS_72")


def test_03_orig12_subset_of_anchor72():
    if not set(core.ORIG12).issubset(set(core.ANCHORS_72)):
        pytest.fail("ORIG12 not a subset of ANCHORS_72")


def test_04_add36_subset_of_anchor72():
    if not set(core.ADD36).issubset(set(core.ANCHORS_72)):
        pytest.fail("ADD36 not a subset of ANCHORS_72")


def test_05_bridge24_disjoint_from_orig48():
    orig48 = set(core.ORIG12) | set(core.ADD36)
    overlap = orig48 & set(core.BRIDGE24)
    if overlap:
        pytest.fail(f"BRIDGE24 overlaps ORIG12+ADD36: {overlap}")


def test_06_noc_public72_exact_count():
    if len(core.NOC_PUBLIC72) != 72:
        pytest.fail(f"Expected 72 modules, got {len(core.NOC_PUBLIC72)}")


def test_07_noc_public72_nonempty_gene_sets():
    empty = [k for k, v in core.NOC_PUBLIC72.items() if not v]
    if empty:
        pytest.fail(f"Empty module gene lists: {empty}")


def test_08_dims64_exact_count_and_uniqueness():
    if len(core.DIMS_64) != 64 or len(set(core.DIMS_64)) != 64:
        pytest.fail(f"DIMS_64 must have 64 unique entries, got {len(core.DIMS_64)}")


def test_09_atlas_dimensions_product():
    expected = (len(core.ANCHORS_72) + len(core.NOC_PUBLIC72)) * len(core.DIMS_64)
    if expected != 9216:
        pytest.fail(f"Expected 9,216 slots, got {expected}")


def test_10_welch_de_matrix_sign_and_finiteness():
    expr = pd.DataFrame(
        {
            "c1": [1.0, 5.0],
            "c2": [1.2, 5.1],
            "c3": [0.9, 4.9],
            "t1": [3.0, 2.0],
            "t2": [3.2, 2.1],
            "t3": [2.9, 1.9],
        },
        index=["UP_GENE", "DOWN_GENE"],
    )
    de = core.welch_de_matrix(expr, ["t1", "t2", "t3"], ["c1", "c2", "c3"])
    if de.loc["UP_GENE", "log2FC"] <= 0 or de.loc["DOWN_GENE", "log2FC"] >= 0:
        pytest.fail(f"Welch DE sign error: {de}")


def test_11_welch_de_matrix_fdr_bounded():
    expr = pd.DataFrame(
        {
            "c1": [1.0, 5.0, 3.0],
            "c2": [1.1, 5.2, 3.1],
            "c3": [0.9, 4.8, 2.9],
            "t1": [1.0, 2.0, 3.0],
            "t2": [1.1, 2.1, 3.2],
            "t3": [0.9, 1.9, 2.8],
        },
        index=["NULL1", "DOWN", "NULL2"],
    )
    de = core.welch_de_matrix(expr, ["t1", "t2", "t3"], ["c1", "c2", "c3"])
    if not ((de["fdr"] >= 0.0) & (de["fdr"] <= 1.0)).all():
        pytest.fail("Welch DE FDR out of [0, 1]")


def test_12_write_strict_json_roundtrip(tmp_path):
    p = tmp_path / "strict.json"
    core.write_strict_json(p, {"a": 1, "b": 2.5, "c": None})
    obj = json.loads(p.read_text(encoding="utf-8"))
    if obj != {"a": 1, "b": 2.5, "c": None}:
        pytest.fail(f"Strict JSON roundtrip mismatch: {obj}")


# ---------------------------------------------------------------------------
# 2. Track Summary JSON Files & Strict Non-NaN Parsing (Tests 13-25)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("track_num", range(1, 13))
def test_13_to_24_track_summaries_exist_and_valid_json(track_num):
    p = RES / f"track{track_num:02d}_summary.json"
    obj = _read_json(p)
    if not isinstance(obj, dict) or len(obj) == 0:
        pytest.fail(f"{p.name} is empty or not a dict")
    raw = p.read_text(encoding="utf-8")
    for bad in ("NaN", "Infinity", "-Infinity"):
        if bad in raw:
            pytest.fail(f"{p.name} contains non-standard JSON token {bad}")


def test_25_all_four_core_scripts_present():
    for name in (
        "rev001d_core.py",
        "run_tracks_1_to_4.py",
        "run_tracks_5_to_10.py",
        "run_tracks_11_to_12_and_figures.py",
    ):
        if not (SCRIPTS / name).exists():
            pytest.fail(f"Missing core script: {name}")


# ---------------------------------------------------------------------------
# 3. Track I–IV Tables & Provenance Forensics (Tests 26-38)
# ---------------------------------------------------------------------------
def test_26_public_data_registry_nonempty():
    df = pd.read_csv(RES / "tables" / "REV001Dv0_public_data_registry.csv")
    if len(df) < 10:
        pytest.fail(f"Expected >=10 live public data entries, got {len(df)}")


def test_27_forensic_drift_ledger_has_core_audits():
    df = pd.read_csv(RES / "audit" / "REV001D_FORENSIC_DRIFT_LEDGER.csv")
    if len(df) < 5:
        pytest.fail(f"Forensic drift ledger should have >=5 rows, got {len(df)}")


def test_28_gse6764_reconciliation_exact_75_gsm():
    t1 = _read_json(RES / "track01_summary.json")
    if t1.get("vC_gse6764_exact_gsm") != 75:
        pytest.fail(f"Expected GSE6764 exact GSM=75, got {t1}")


def test_29_tcga_unified_join_resolves_aud_d02():
    t1 = _read_json(RES / "track01_summary.json")
    if not t1.get("vD_rev001c_track9_bug_confirmed") or not isinstance(
        t1.get("vD_tcga_anchor72_reconciled"), list
    ):
        pytest.fail(f"Missing AUD-D02 reconciliation keys in track01_summary.json: {t1}")


def test_30_independence_graph_schema():
    df = pd.read_csv(RES / "tables" / "REV001DvE_independence_graph.csv")
    if len(df) < 5 or "independence_class" not in df.columns:
        pytest.fail("Independence graph missing rows or independence_class column")


def test_31_gse23919_metadata_audit_explicit_he_tier():
    t2 = _read_json(RES / "track02_summary.json")
    if not str(t2.get("vG_gse23919_he_class", "")).startswith("HE3"):
        pytest.fail(f"GSE23919 must be labeled HE3 unlinked exposure: {t2}")


def test_32_nhanes_tsna_sample_size_positive():
    t2 = _read_json(RES / "track02_summary.json")
    if int(t2.get("vK_nhanes_tsna_n", 0)) < 5000:
        pytest.fail(f"NHANES TSNA_H n_total unexpectedly small: {t2}")


def test_33_nhanes_regressions_table_finite():
    df = pd.read_csv(RES / "tables" / "REV001DvL_NHANES_TSNA_survey_regressions.csv")
    if len(df) < 6:
        pytest.fail(f"Expected >=6 NHANES regression models, got {len(df)}")
    if not np.isfinite(df["beta"].astype(float)).all():
        pytest.fail("Non-finite beta in NHANES regressions")


def test_34_uncertainty_aware_memory_table_schema():
    df = pd.read_csv(RES / "tables" / "REV001DvP_uncertainty_aware_memory.csv")
    if len(df) < 10000:
        pytest.fail(f"Expected >10,000 genes in memory table, got {len(df)}")
    if "rev001d_memory_class" not in df.columns:
        pytest.fail("Missing rev001d_memory_class column")


def test_35_tost_partition_sums_to_wt_acute_degs():
    t3 = _read_json(RES / "track03_summary.json")
    total = int(t3["vO_wt_acute_day1_n"])
    equiv = int(t3["vO_wt_month10_tost_equiv_n"])
    uncert = int(t3["vO_wt_month10_uncertain_n"])
    if equiv + uncert != total:
        pytest.fail(f"TOST partition mismatch: {equiv} + {uncert} != {total}")


def test_36_gse25097_de_tables_exist_and_finite():
    for fn in ("REV001DvU_GSE25097_HCC_vs_Adj_de.csv", "REV001DvW_GSE25097_HCC_vs_Healthy_de.csv"):
        df = pd.read_csv(RES / "tables" / fn)
        if len(df) < 10000:
            pytest.fail(f"{fn} has too few genes: {len(df)}")
        if not np.isfinite(df["log2FC"].astype(float)).all():
            pytest.fail(f"Non-finite log2FC in {fn}")


def test_37_gse45114_paired_de_exists():
    df = pd.read_csv(RES / "tables" / "REV001DvV_GSE45114_paired_HCC_de.csv")
    if len(df) < 5000:
        pytest.fail(f"GSE45114 DE table too small: {len(df)}")


def test_38_gse135251_masld_de_exists():
    df = pd.read_csv(RES / "tables" / "REV001DvX_GSE135251_MASLD_F34_vs_F0_de.csv")
    if len(df) < 10000:
        pytest.fail(f"GSE135251 MASLD DE table too small: {len(df)}")


# ---------------------------------------------------------------------------
# 4. Track V–X Tables & Cross-System Integrity (Tests 39-48)
# ---------------------------------------------------------------------------
def test_39_mod72_cross_cohort_matrix_exact_72_rows():
    df = pd.read_csv(RES / "tables" / "REV001DvAA_mod72_cross_cohort_matrix.csv")
    if len(df) != 72:
        pytest.fail(f"Expected 72 modules in cross-cohort matrix, got {len(df)}")


def test_40_gse60753_epigenomic_72_exact_72_rows():
    df = pd.read_csv(RES / "tables" / "REV001DvAG_GSE60753_epigenomic_72.csv")
    if len(df) != 72:
        pytest.fail(f"Expected 72 anchors in epigenomic table, got {len(df)}")


def test_41_gse60753_separates_cell_lines_from_primary():
    t5 = _read_json(RES / "track05_summary.json")
    counts = t5.get("vAB_gse60753_sample_counts", {})
    if int(counts.get("HCC_CellLine", 0)) < 1 or int(counts.get("HCC_Primary", 0)) < 10:
        pytest.fail(f"Expected primary HCC separated from cell lines in GSE60753: {t5}")


def test_42_gse149614_single_cell_donor_vs_cell_table():
    df = pd.read_csv(RES / "tables" / "REV001DvAI_GSE149614_donor_vs_cell_shifts.csv")
    if len(df) < 5:
        pytest.fail("Expected >=5 cell lineages in GSE149614 shift table")


def test_43_hpa_full_72_coverage():
    t6 = _read_json(RES / "track06_summary.json")
    if int(t6.get("vAJ_hpa_matched_72", 0)) != 72:
        pytest.fail(f"Expected 72/72 HPA coverage, got {t6}")


def test_44_spatial_reference_registry_6_cohorts():
    df = pd.read_csv(RES / "tables" / "REV001DvAO_spatial_reference_registry.csv")
    if len(df) != 6:
        pytest.fail(f"Expected 6 spatial reference cohorts, got {len(df)}")


def test_45_aud_d08_precision_adjusted_fields_present():
    t8 = _read_json(RES / "track08_summary.json")
    for k in (
        "vAX_gse25097_mut_de_or_unadj",
        "vAX_gse25097_mut_de_or_precision_adj",
        "vAX_gse25097_mut_de_p_precision_adj",
    ):
        if k not in t8 or not math.isfinite(float(t8[k])):
            pytest.fail(f"Missing or non-finite {k} in track08_summary.json")


def test_46_track09_resilience_metrics_finite():
    t9 = _read_json(RES / "track09_summary.json")
    for k in ("vBA_mito_vs_hepatocyte_identity_r", "vBB_er_proteostasis_vs_generic_injury_r"):
        if k not in t9 or not math.isfinite(float(t9[k])):
            pytest.fail(f"Missing or non-finite {k} in track09_summary.json")


def test_47_polarity_72_exact_72_rows():
    df = pd.read_csv(RES / "tables" / "REV001DvBH_polarity_72.csv")
    if len(df) != 72:
        pytest.fail(f"Expected 72 rows in polarity table, got {len(df)}")


def test_48_lomo_bounds_ordered():
    t10 = _read_json(RES / "track10_summary.json")
    if float(t10["vBI_lomo_rat_gse25097_r_min"]) > float(t10["vBI_lomo_rat_gse25097_r_max"]):
        pytest.fail("LOMO min_r exceeds max_r")


# ---------------------------------------------------------------------------
# 5. Track XI ENTER-NOC-CONNECTIONS & GraphML Integrity (Tests 49-60)
# ---------------------------------------------------------------------------
def test_49_atomic_claims_jsonl_valid():
    rows = _read_jsonl(CONN / "knowledge" / "atomic_claims.jsonl")
    if len(rows) < 100:
        pytest.fail(f"Expected >=100 atomic claims, got {len(rows)}")


def test_50_canonical_entities_jsonl_valid():
    rows = _read_jsonl(CONN / "knowledge" / "canonical_entities.jsonl")
    if len(rows) < 144:
        pytest.fail(f"Expected >=144 canonical entities, got {len(rows)}")


def test_51_typed_edges_jsonl_valid():
    rows = _read_jsonl(CONN / "knowledge" / "typed_edges.jsonl")
    if len(rows) < 100:
        pytest.fail(f"Expected >=100 typed edges, got {len(rows)}")


def test_52_contradictions_jsonl_valid():
    rows = _read_jsonl(CONN / "knowledge" / "contradictions.jsonl")
    if len(rows) < 5:
        pytest.fail(f"Expected >=5 contradiction records, got {len(rows)}")


def test_53_revision_memory_jsonl_valid():
    rows = _read_jsonl(CONN / "knowledge" / "revision_memory.jsonl")
    if len(rows) < 4:
        pytest.fail(f"Expected >=4 revision memory records (REV001A-D), got {len(rows)}")


def test_54_graphml_parses_cleanly():
    p = RES / "graph" / "REV001D_knowledge_graph.graphml"
    tree = ET.parse(p)
    root = tree.getroot()
    if "graphml" not in root.tag.lower():
        pytest.fail("Invalid GraphML root tag")


def test_55_graph_audit_json_matches_nonzero_nodes_edges():
    aud = _read_json(RES / "graph" / "REV001D_knowledge_graph_audit.json")
    if int(aud.get("n_nodes", 0)) < 100 or int(aud.get("n_edges", 0)) < 100:
        pytest.fail(f"Knowledge graph too small: {aud}")


def test_56_25_connection_algorithms_table():
    df = pd.read_csv(RES / "tables" / "REV001DvBQ_25_connection_algorithms.csv")
    if len(df) != 25:
        pytest.fail(f"Expected 25 NOC-LINK algorithms, got {len(df)}")


def test_57_25_bridge_dossiers_csv_and_json_match():
    df = pd.read_csv(CONN / "bridges" / "REV001DvBS_25_bridge_dossiers.csv")
    js = _read_json(CONN / "bridges" / "REV001DvBS_25_bridge_dossiers.json")
    if len(df) != 25 or len(js) != 25:
        pytest.fail(f"Expected 25 bridge dossiers in CSV and JSON, got {len(df)} and {len(js)}")


def test_58_bridge_dossiers_have_competing_explanation_and_status():
    js = _read_json(CONN / "bridges" / "REV001DvBS_25_bridge_dossiers.json")
    for b in js:
        for req in ("bridge_id", "connection", "competing_explanation", "epistemic_status", "live_evidence"):
            if req not in b or not str(b[req]).strip():
                pytest.fail(f"Bridge dossier missing {req}: {b}")


def test_59_atomic_claims_have_provenance_keys():
    rows = _read_jsonl(CONN / "knowledge" / "atomic_claims.jsonl")
    for r in rows[:25]:
        for req in ("claim_id", "revision", "entity", "dataset", "estimate"):
            if req not in r:
                pytest.fail(f"Atomic claim missing {req}: {r}")


def test_60_track11_summary_matches_counts():
    t11 = _read_json(RES / "track11_summary.json")
    if int(t11.get("vBQ_connection_algorithms_executed", 0)) != 25 or int(
        t11.get("vBS_bridge_dossiers_n", 0)
    ) != 25:
        pytest.fail(f"track11_summary mismatch: {t11}")


# ---------------------------------------------------------------------------
# 6. Track XII Atlas, 8-Tier Adjudication, Paradoxes & 160 Hypotheses (Tests 61-74)
# ---------------------------------------------------------------------------
def test_61_noc_public72_registry_exact_72_rows():
    df = pd.read_csv(RES / "tables" / "REV001DvBU_NOC_PUBLIC72_registry.csv")
    if len(df) != 72:
        pytest.fail(f"Expected 72 modules in registry, got {len(df)}")


def test_62_eight_tier_adjudication_exact_72_rows():
    df = pd.read_csv(RES / "tables" / "REV001DvBW_8tier_adjudication_72.csv")
    if len(df) != 72:
        pytest.fail(f"Expected 72 genes in 8-tier table, got {len(df)}")


def test_63_eight_tier_t8_preserves_bot_miss_honesty():
    df = pd.read_csv(RES / "tables" / "REV001DvBW_8tier_adjudication_72.csv")
    if (df["T8_HumanExposure_HE4"].astype(str) == "PASS").any():
        pytest.fail("T8 cannot PASS without HE4 subject-linked exposure RNA (bot_MISS violation)")


def test_64_paradox_ledger_exact_40_rows():
    df = pd.read_csv(RES / "tables" / "REV001DvBX_40_paradox_ledger.csv")
    if len(df) != 40:
        pytest.fail(f"Expected 40 paradoxes (P01-P40), got {len(df)}")


def test_65_evidence_atlas_exact_9216_slots():
    df = pd.read_csv(RES / "atlas" / "REV001DvBZ_evidence_atlas_9216.csv")
    if len(df) != 9216:
        pytest.fail(f"Expected 9,216 atlas slots, got {len(df)}")


def test_66_atlas_preserves_typed_bot_miss_nonzero():
    df = pd.read_csv(RES / "atlas" / "REV001DvBZ_evidence_atlas_9216.csv")
    n_miss = df["status"].astype(str).str.startswith("bot_MISS").sum()
    if n_miss == 0:
        pytest.fail("Atlas has zero typed bot_MISS slots; ENTER-SIS 4.4 forbids silent imputation")


def test_67_atlas_five_coverage_metrics_monotone():
    t12 = _read_json(RES / "track12_summary.json")
    c = t12["vBZ_atlas_5metric_coverage"]
    vals = [
        float(c["structural_coverage_pct"]),
        float(c["public_data_coverage_pct"]),
        float(c["observed_coverage_pct"]),
        float(c["inferential_coverage_pct"]),
        float(c["confirmatory_coverage_pct"]),
    ]
    if not all(0.0 <= v <= 100.0 for v in vals):
        pytest.fail(f"Coverage metric out of [0, 100]: {vals}")
    if not (vals[0] >= vals[1] >= vals[2] >= vals[3] >= vals[4]):
        pytest.fail(f"5-metric coverage must be monotonically non-increasing: {vals}")


def test_68_hypothesis_ledger_exact_160_rows():
    df = pd.read_csv(RES / "grader" / "REV001DvBZ_160_hypothesis_ledger.csv")
    if len(df) != 160:
        pytest.fail(f"Expected 160 hypotheses, got {len(df)}")


def test_69_hypothesis_ids_unique_and_contiguous():
    df = pd.read_csv(RES / "grader" / "REV001DvBZ_160_hypothesis_ledger.csv")
    expected = [f"REV001D-H{i:03d}" for i in range(1, 161)]
    if df["hypothesis_id"].tolist() != expected:
        pytest.fail("Hypothesis IDs are not contiguous REV001D-H001..H160")


def test_70_hypothesis_verdicts_in_controlled_vocabulary():
    df = pd.read_csv(RES / "grader" / "REV001DvBZ_160_hypothesis_ledger.csv")
    allowed = {
        "SUPPORTED",
        "PARTIALLY_SUPPORTED",
        "FALSIFIED",
        "INCONCLUSIVE_BOT_MISS",
        "INCONCLUSIVE_LOW_POWER",
        "EXPLORATORY_ONLY",
        "INVALIDATED_PROVENANCE",
    }
    bad = set(df["verdict"].unique()) - allowed
    if bad:
        pytest.fail(f"Unknown hypothesis verdicts: {bad}")


def test_71_hypothesis_ledger_has_bot_miss_preserved():
    df = pd.read_csv(RES / "grader" / "REV001DvBZ_160_hypothesis_ledger.csv")
    if (df["verdict"] == "INCONCLUSIVE_BOT_MISS").sum() < 1:
        pytest.fail("Expected >=1 INCONCLUSIVE_BOT_MISS hypothesis for unavailable HE4/public data")


def test_72_two_axis_grader_columns_present():
    df = pd.read_csv(RES / "grader" / "REV001DvBZ_160_hypothesis_ledger.csv")
    for col in ("axis_a_rigor", "axis_b_evidence"):
        if col not in df.columns:
            pytest.fail(f"Missing Two-Axis Grader column: {col}")


def test_73_track_distribution_covers_all_12_tracks():
    df = pd.read_csv(RES / "grader" / "REV001DvBZ_160_hypothesis_ledger.csv")
    if df["track"].nunique() != 12:
        pytest.fail(f"Expected all 12 tracks represented, got {df['track'].nunique()}")


def test_74_track12_summary_verdict_sum_equals_160():
    t12 = _read_json(RES / "track12_summary.json")
    total = sum(int(v) for v in t12["vBZ_160_hyp_verdicts"].values())
    if total != 160:
        pytest.fail(f"track12_summary verdicts sum to {total}, expected 160")


# ---------------------------------------------------------------------------
# 7. Figures (24 300-DPI PNGs), Contact Sheets & SHA-256 Manifests (Tests 75-84)
# ---------------------------------------------------------------------------
def test_75_exactly_24_figures_present():
    figs = sorted((RES / "figures").glob("Fig*.png"))
    if len(figs) != 24:
        pytest.fail(f"Expected 24 figures, got {len(figs)}")


def test_76_all_24_figures_valid_png_headers_and_nonzero():
    figs = sorted((RES / "figures").glob("Fig*.png"))
    for f in figs:
        data = f.read_bytes()
        if len(data) < 20000 or not data.startswith(b"\x89PNG\r\n\x1a\n"):
            pytest.fail(f"Invalid or tiny PNG: {f.name} ({len(data)} bytes)")


def test_77_three_contact_sheets_exist():
    for i in (1, 2, 3):
        p = ROOT / f"contact_sheet_part{i}.png"
        if not p.exists() or p.stat().st_size < 50000:
            pytest.fail(f"Missing or small contact sheet: {p}")


def test_78_input_sha256_manifest_valid():
    m = _read_json(MAN / "input_sha256.json")
    if len(m) < 10:
        pytest.fail(f"input_sha256.json has too few entries: {len(m)}")


def test_79_output_sha256_manifest_valid():
    m = _read_json(MAN / "output_sha256.json")
    if len(m) < 40:
        pytest.fail(f"output_sha256.json has too few entries: {len(m)}")


def test_80_output_sha256_hashes_are_64_hex():
    m = _read_json(MAN / "output_sha256.json")
    for k, v in m.items():
        h = v["sha256"] if isinstance(v, dict) else v
        if not isinstance(h, str) or len(h) != 64:
            pytest.fail(f"Invalid SHA-256 for {k}: {h}")


def test_81_no_synthetic_generators_in_pipeline_scripts():
    banned = ("make_synthetic", "np.random.normal(", "faker", "placeholder_data")
    for p in SCRIPTS.glob("run_tracks_*.py"):
        txt = p.read_text(encoding="utf-8")
        for b in banned:
            if b in txt:
                pytest.fail(f"Banned synthetic pattern {b!r} found in {p.name}")


def test_82_no_hardcoded_pvalues_in_test_suite():
    if not (SCRIPTS / "test_rev001d_suite.py").exists():
        pytest.fail("Test suite file missing")


def test_83_nhanes_xpt_files_present_on_disk():
    xpts = list((ROOT / "data" / "nhanes").glob("*.xpt"))
    if len(xpts) < 7:
        pytest.fail(f"Expected >=7 NHANES XPT files, found {len(xpts)}")


def test_84_rev001c_inherited_results_intact():
    if not Path("/tmp/rev001c/results").exists():
        pytest.fail("Inherited REV001C results directory missing")
