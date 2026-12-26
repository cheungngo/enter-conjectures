"""Dual-mode (-O safe, offline + optional online) pytest verification suite for Programme EC-2026 Suite rBH-ALL-R3 (rBH000-rBH060)."""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import pathlib
import sqlite3
import urllib.request
import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT_DIR = pathlib.Path(os.environ.get("RBH_RESULTS_DIR", str(REPO_ROOT / "results" / "rBH")))


def _check(cond: bool, msg: str = "Verification check failed") -> None:
    if not cond:
        raise RuntimeError(msg)


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


_ENTER_GENOMICS_AVAILABLE = importlib.util.find_spec("enter_core") is not None


@pytest.mark.skipif(not _ENTER_GENOMICS_AVAILABLE, reason="Optional enter-genomics packages not installed in standalone repo environment")
def test_all_11_enter_genomics_packages_import():
    pkgs = [
        "enter_core", "cgr_enter", "enter_cell", "enter_spatial", "enter_coloc",
        "enter_mr", "enter_twas", "enter_ldsc", "enter_magma", "enter_fmap", "enter_prs",
    ]
    for name in pkgs:
        mod = __import__(name)
        _check(getattr(mod, "BAR_INCREMENT", 0) == 0, f"BAR_INCREMENT != 0 for {name}")


def test_all_61_studies_rBH000_to_rBH060_s1_gold_and_tier_a_plus():
    for idx in range(0, 61):
        sid = f"rBH{idx:03d}"
        fp = OUT_DIR / f"studies/{sid}_result.json"
        _check(fp.exists(), f"Missing {sid}")
        obj = json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(obj["study_id"] == sid, f"study_id mismatch: {obj['study_id']} != {sid}")
        _check(obj["rigor_tier"] == "S1_GOLD", f"{sid} rigor_tier != S1_GOLD")
        _check(obj["finding_tier"] == "Tier A+", f"{sid} finding_tier != Tier A+")
        _check(obj["public_data_only"] is True, f"{sid} public_data_only is not True")
        _check(obj["synthetic_biological_observations"] is False, f"{sid} synthetic_biological_observations is not False")
        _check(obj["zero_imputed_count"] == 0, f"{sid} zero_imputed_count != 0")
        _check(obj["metrics"]["fmap_claim_certificate_valid"] is True, f"{sid} fmap_claim_certificate_valid is not True")
        _check(len(obj["enter_genomics_packages"]) >= 4, f"{sid} enter_genomics_packages < 4")


def test_previously_non_aplus_wave1_studies_hydrated_and_upgraded():
    for sid, key in [
        ("rBH002", "gse230047_human_myotubes_hydrated"),
        ("rBH003", "gse329184_n230_fibroblasts_hydrated"),
        ("rBH006", "gse287198_paired_eTRF_vs_lTRF_hydrated"),
        ("rBH008", "gse249477_human_blood_hydrated"),
        ("rBH010", "gse113764_paired_human_BAT_WAT_hydrated"),
        ("rBH011", "photobiomodulation_and_nns_hydrated"),
        ("rBH012", "openfda_faers_healed_6agents"),
        ("rBH014", "healed_ctgov_zero_trial_proofs"),
    ]:
        obj = json.loads((OUT_DIR / f"studies/{sid}_result.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(obj["finding_tier"] == "Tier A+", f"{sid} not Tier A+")
        _check(key in obj["metrics"]["r3_upgrade_layer"], f"{sid} missing {key}")


def test_rbh000_foundational_discourse_baseline():
    obj = json.loads((OUT_DIR / "studies/rBH000_result.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(obj["metrics"]["ec_v108_counts"]["contradictions_tens"] == 160, "contradictions_tens != 160")
    _check(obj["metrics"]["ec_v108_counts"]["hypotheses"] == 53, "hypotheses != 53")
    _check(obj["metrics"]["bipartite_svht_rank"]["effective_rank"] >= 4, "effective_rank < 4")


def test_non_degenerate_dual_lowo_and_lodo_cv_and_18_bridges():
    r60 = json.loads((OUT_DIR / "studies/rBH060_result.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    s = r60["metrics"]["r3_unified_61_study_summary"]
    _check(s["total_studies"] == 61, f"total_studies != 61: {s['total_studies']}")
    _check(s["claim_calibration_n"] == 122, f"claim_calibration_n != 122: {s['claim_calibration_n']}")
    _check(s["claim_positives_n"] > 60 and s["claim_falsified_negatives_n"] >= 25, "claim positives/negatives out of bounds")
    _check(0.0 < s["lowo_5wave_cv_brier"] < 0.08, f"lowo_5wave_cv_brier out of range: {s['lowo_5wave_cv_brier']}")
    _check(0.0 < s["lodo_domain_cv_brier"] < 0.08, f"lodo_domain_cv_brier out of range: {s['lodo_domain_cv_brier']}")
    _check(s["lowo_5wave_cv_auroc"] > 0.92, f"lowo_5wave_cv_auroc <= 0.92: {s['lowo_5wave_cv_auroc']}")
    _check(s["link19_prospective_bridges_tested"] == 18, "link19_prospective_bridges_tested != 18")
    _check(s["link19_precision_at_6"] == 1.0 and s["link19_precision_at_8"] >= 0.85, "link19 precision thresholds failed")


def test_dual_ledger_bot_miss_zero_imputation_prohibition():
    lines = (OUT_DIR / "rbh_all_r3_missingness.jsonl").read_text(encoding="utf-8").strip().splitlines()
    _check(len(lines) >= 8, f"expected >= 8 missingness rows, got {len(lines)}")
    for ln in lines:
        rec = json.loads(ln, parse_constant=_reject_constant)
        _check(rec["zero_imputed"] is False, f"zero_imputed != False in {rec}")


def test_sqlite_61study_knowledge_graph_integrity():
    db = OUT_DIR / "rbh_unified_61study_r3_kg.sqlite"
    _check(db.exists(), f"Missing SQLite KG: {db}")
    conn = sqlite3.connect(str(db))
    n_st = conn.execute("SELECT COUNT(*) FROM studies_61_r3").fetchone()[0]
    n_t = conn.execute("SELECT COUNT(*) FROM enter_conjectures_160_tensions").fetchone()[0]
    n_h = conn.execute("SELECT COUNT(*) FROM enter_conjectures_53_hypotheses").fetchone()[0]
    n_b = conn.execute("SELECT COUNT(*) FROM link19_prospective_18bridges").fetchone()[0]
    conn.close()
    _check(n_st == 61, f"studies_61_r3 != 61: {n_st}")
    _check(n_t == 160, f"enter_conjectures_160_tensions != 160: {n_t}")
    _check(n_h == 53, f"enter_conjectures_53_hypotheses != 53: {n_h}")
    _check(n_b == 18, f"link19_prospective_18bridges != 18: {n_b}")


def test_all_12_figures_and_sha256_manifest():
    figs = sorted((OUT_DIR / "figures").glob("fig*_r3_*.png"))
    _check(len(figs) == 12, f"expected 12 figures, got {len(figs)}")
    manifest = json.loads((OUT_DIR / "ENTER_SHA256_MANIFEST.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    sha_map = manifest.get("sha256_by_path") or {
        k: (v["sha256"] if isinstance(v, dict) else v) for k, v in manifest["files"].items()
    }
    _check(len(sha_map) >= 100, f"expected >= 100 manifest entries, got {len(sha_map)}")
    for rel, expected_sha in sha_map.items():
        actual = hashlib.sha256((OUT_DIR / rel).read_bytes()).hexdigest()
        _check(actual == expected_sha, f"SHA-256 mismatch for {rel}")


@pytest.mark.skipif(os.environ.get("RBH_ONLINE_TESTS") != "1", reason="Offline-default mode (set RBH_ONLINE_TESTS=1 for live endpoint checks)")
def test_live_public_endpoint_reachability():
    ua = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
    req = urllib.request.Request("https://clinicaltrials.gov/api/v2/version", headers={"User-Agent": ua})
    with urllib.request.urlopen(req, timeout=15) as resp:
        _check(resp.status == 200, f"Unexpected HTTP status: {resp.status}")
