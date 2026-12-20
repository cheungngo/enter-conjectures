"""Comprehensive v2.0 regression & analytical unit test suite for Programme 083F (083FvA–083FvT).

Designed to pass identically under both `python3 -m pytest` and `python3 -O -m pytest`.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict

import numpy as np
import pandas as pd
import pytest

from enter_conjectures.suite_083f.core_083f import (
    GOVERNANCE_083F,
    enter_bh_fdr,
    run_l20_narrative_consistency_audit,
)
from enter_conjectures.suite_083f.phase1_core_studies import _exact_two_sample_randomization_test

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "083F"


def _load_study(prefix: str) -> Dict[str, Any]:
    matches = sorted(OUT.glob(f"{prefix}_*.json"))
    if not matches:
        pytest.fail(f"Missing output JSON for {prefix} in {OUT}")
    return json.loads(matches[0].read_text(encoding="utf-8"))


def _check_no_nan_inf(obj: Any, path: str = "") -> None:
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            pytest.fail(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_no_nan_inf(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _check_no_nan_inf(v, f"{path}[{i}]")


# ---------------------------------------------------------------------------
# 1. Governance & Strict RFC 8259 JSON / bot_MISS Invariants
# ---------------------------------------------------------------------------

def test_governance_constants_v2():
    g = GOVERNANCE_083F
    if not (
        g.get("PUBLIC_DATA_ONLY") is True
        and g.get("ALLOW_CONTROLLED_ACCESS") is False
        and g.get("ALLOW_PUBLISHED_AGGREGATE_GWAS_SUMSTATS") is True
        and g.get("BAR_INCREMENT") == 0
        and g.get("ALLOW_SYNTHETIC_EMPIRICAL_INPUTS") is False
        and g.get("ALLOW_MISSING_AS_ZERO") is False
        and g.get("ALLOW_SILENT_STATISTICAL_FALLBACK") is False
    ):
        pytest.fail(f"ENTER-SIS 4.2 v2.0 governance constants violated: {g}")


def test_all_20_studies_present_strict_json_and_explicit_bot_miss():
    prefixes = [f"083Fv{c}" for c in "ABCDEFGHIJKLMNOPQRST"]
    for p in prefixes:
        data = _load_study(p)
        _check_no_nan_inf(data, p)
        if data.get("study_id") != p:
            pytest.fail(f"{p}: study_id mismatch ({data.get('study_id')})")
        for w in data.get("bot_miss_witnesses", []):
            if w.get("zero_imputed") is not False:
                pytest.fail(f"{p}: bot_MISS witness has zero_imputed != False: {w}")


def test_geo_dataset_registry_and_phase0_corrections():
    reg_path = OUT / "config" / "geo_dataset_registry.json"
    if not reg_path.exists():
        pytest.fail("Missing config/geo_dataset_registry.json")
    reg = json.loads(reg_path.read_text(encoding="utf-8"))
    if len(reg.get("datasets", reg)) < 15:
        pytest.fail("Dataset registry has fewer than 15 entries")

    d = _load_study("083FvD")
    if "GSE227766_SPERMIDINE_INTERVENTION" in json.dumps(d, allow_nan=False):
        pytest.fail("083FvD still contains banned GSE227766_SPERMIDINE_INTERVENTION label")
    if "gse227766_senescence_translational_efficiency" not in d:
        pytest.fail("083FvD missing live GSE227766 RNA/Ribo-seq translational efficiency")

    h = _load_study("083FvH")
    if "GSE190756" in json.dumps(h, allow_nan=False):
        pytest.fail("083FvH still contains misplaced GSE190756")
    if h.get("gse133292_hic_1mb_remodeling", {}).get("n_1Mb_bins", 0) < 3000:
        pytest.fail("083FvH missing live GSE133292 1 Mb ICE Hi-C contact bins")


# ---------------------------------------------------------------------------
# 2. Study-Specific v2.0 Empirical Upgrades
# ---------------------------------------------------------------------------

def test_083fva_live_srl_isoforms():
    a = _load_study("083FvA")
    iso = a.get("gse164471_srl_isoform_tpm_and_usage", {})
    for tx in ("SRL_201_ENST00000399609", "SRL_202_ENST00000537996", "SRL_203_ENST00000572111"):
        if tx not in iso:
            pytest.fail(f"083FvA missing live isoform {tx}")
        if iso[tx]["isoform_usage_fraction_age_per_decade_adj"].get("n") != 53:
            pytest.fail(f"083FvA {tx} expected n=53 donors")
        if not (0.0 < iso[tx]["mean_isoform_fraction"] < 1.0):
            pytest.fail(f"083FvA {tx} mean_isoform_fraction out of (0,1)")


def test_083fvb_fibroblasts_and_three_contrasts():
    b = _load_study("083FvB")
    if b.get("bot_miss_witnesses"):
        pytest.fail(f"083FvB should have 0 bot_MISS witnesses in v2.0, got {b['bot_miss_witnesses']}")
    m01 = b.get("gse226189_gestalt_skin_fibroblasts_M0_M1_M2", {}).get("M01_DNA_Repair", {})
    if m01.get("M0_age", {}).get("n") != 82:
        pytest.fail(f"083FvB GSE226189 expected n=82 donors, got {m01.get('M0_age', {}).get('n')}")
    c227 = b.get("gse227766_3contrasts", {}).get("M01_DNA_Repair", {})
    if "sen_minus_quiescent" not in c227:
        pytest.fail("083FvB missing sen_minus_quiescent contrast in GSE227766")


def test_083fve_m13_inconclusive_and_multimargin_tost():
    e = _load_study("083FvE")
    m13 = e["gse133261_nr_paired_modules"]["M13_OXPHOS_Complexes_I_V"]["NR_vs_Placebo"]
    if m13.get("equivalent_at_delta") is not False:
        pytest.fail("083FvE M13 expected equivalent_at_delta=False at +-0.35 SD")
    if m13.get("classification") != "INCONCLUSIVE":
        pytest.fail(f"083FvE M13 expected classification=INCONCLUSIVE, got {m13.get('classification')}")
    sens = m13.get("multi_margin_tost_sensitivity", {})
    for k in ("delta_0.20_SD", "delta_0.25_SD", "delta_0.35_SD", "delta_0.50_SD"):
        if k not in sens:
            pytest.fail(f"083FvE M13 missing multi-margin TOST key {k}")


def test_083fvk_reconciliation_4cohorts_and_loco():
    k = _load_study("083FvK")
    rec = k.get("gse167186_sample_reconciliation", {})
    if (
        rec.get("n_raw_matrix_samples") != 76
        or rec.get("n_unclassified_excluded") != 4
        or rec.get("n_classified_total") != 72
        or rec.get("primary_task_n") != 53
    ):
        pytest.fail(f"083FvK reconciliation mismatch: {rec}")
    paired = k.get("paired_P2_vs_P5_P6_external", {})
    for cohort in ("GSE111016_Singapore", "GSE111006_Hertfordshire", "GSE111010_Jamaica", "GSE226151_StrictSarc_vs_HA"):
        if cohort not in paired:
            pytest.fail(f"083FvK missing external cohort {cohort}")
    loco = k.get("leave_one_cohort_out_5cohorts", {})
    if "P5_Full_24Modules" not in loco or len(loco["P5_Full_24Modules"]["per_holdout_auroc"]) != 5:
        pytest.fail("083FvK missing 5-cohort LOCO results")


def test_083fvs_live_gse278420_exact_924_and_gtex_reconciliation():
    s = _load_study("083FvS")
    if s.get("bot_miss_witnesses"):
        pytest.fail(f"083FvS should have 0 bot_MISS in v2.0, got {s['bot_miss_witnesses']}")
    td = s.get("gse278420_trial_design", {})
    if td.get("n_participants") != 12 or td.get("n_total_cells_aggregated", 0) < 50000:
        pytest.fail(f"083FvS GSE278420 trial design unexpected: {td}")
    m19 = s["gse278420_exact_randomization_results"]["M19_SenMayo_Core"]
    if m19.get("n_exact_assignments") != 924:
        pytest.fail(f"083FvS expected C(12,6)=924 exact assignments, got {m19.get('n_exact_assignments')}")
    rec = s["gtex_v8_artery_denominator_reconciliation"]
    if rec.get("sum_across_3_arteries") != s.get("gtex_v8_artery_baseline_n"):
        pytest.fail("083FvS GTEx artery denominator reconciliation mismatch")


def test_083fvt_10vectors_and_svd():
    t = _load_study("083FvT")
    if t.get("n_vectors") != 10:
        pytest.fail(f"083FvT expected 10 vectors, got {t.get('n_vectors')}")
    svd = t.get("svd_effective_dimensionality", {})
    if not (1.0 < svd.get("full_10vector_participation_ratio", 0.0) <= 10.0):
        pytest.fail(f"083FvT invalid SVD participation ratio: {svd}")


# ---------------------------------------------------------------------------
# 3. 20-Ledger Audit, Figures & SHA256 Manifest Integrity
# ---------------------------------------------------------------------------

def test_083fvl_all_20_ledgers_pass_and_manifest_valid():
    led_df = pd.read_csv(OUT / "ledgers" / "083F_20ledger_audit.csv")
    if len(led_df) != 20:
        pytest.fail(f"Expected 20 ledgers, found {len(led_df)}")
    failed = led_df[led_df["status"] != "PASS"]
    if len(failed) > 0:
        pytest.fail(f"Failed ledgers:\n{failed.to_string(index=False)}")

    l = _load_study("083FvL")
    if l["l20_audit_detail"]["n_violations"] != 0:
        pytest.fail(f"L20 violations non-zero: {l['l20_audit_detail']}")
    figs = list((OUT / "figures").glob("*.png"))
    if len(figs) < 7:
        pytest.fail(f"Expected >= 7 300-DPI PNG figures, found {len(figs)}")

    manifest_path = OUT / "SHA256_MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files_map = manifest.get("files", manifest)
    if len(files_map) < 25:
        pytest.fail("SHA256 manifest has too few files")
    for rel, expected_hash in files_map.items():
        if isinstance(expected_hash, dict):
            expected_hash = expected_hash.get("sha256", "")
        fp = OUT / rel
        if not fp.exists():
            pytest.fail(f"Manifest entry missing on disk: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected_hash:
            pytest.fail(f"SHA256 mismatch for {rel}: expected {expected_hash}, got {actual}")


# ---------------------------------------------------------------------------
# 4. Independent Analytical Unit Tests (Exact Randomization, BH-FDR, L20)
# ---------------------------------------------------------------------------

def test_exact_randomization_analytical_known_value():
    # Strictly separated 6 vs 6: only 2 of C(12,6)=924 assignments have |diff| >= obs_diff
    y = np.array([10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0])
    trt = np.array([1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0])
    res = _exact_two_sample_randomization_test(y, trt)
    if res["n_exact_assignments"] != 924:
        pytest.fail(f"Expected 924 assignments, got {res['n_exact_assignments']}")
    if not math.isclose(res["p_exact_randomization_two_sided"], 2.0 / 924.0, rel_tol=1e-9):
        pytest.fail(f"Expected exact p=2/924, got {res['p_exact_randomization_two_sided']}")


def test_bh_fdr_analytical():
    q = enter_bh_fdr([0.01, 0.04, 0.03, 0.50])
    # sorted p: [0.01 (r=1 -> 0.04), 0.03 (r=2 -> 0.06), 0.04 (r=3 -> 0.0533 -> mon=0.0533), 0.50 (r=4 -> 0.50)]
    expected = [0.04, 0.05333333333333334, 0.05333333333333334, 0.50]
    for a, b in zip(q, expected):
        if not math.isclose(a, b, rel_tol=1e-6):
            pytest.fail(f"BH-FDR mismatch: got {q}, expected {expected}")


def test_l20_auditor_catches_injected_contradiction():
    fake = {
        "083FvD": {"datasets": ["GSE227766_SPERMIDINE_INTERVENTION"]},
        "083FvH": {"datasets": ["GSE190756"]},
    }
    res = run_l20_narrative_consistency_audit(fake)
    if res["status"] != "FAIL" or res["n_violations"] < 2:
        pytest.fail(f"L20 auditor failed to catch injected contradictions: {res}")
