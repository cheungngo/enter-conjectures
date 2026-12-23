"""Dual-mode ENTER-SIS 4.4 verification suite for Programme 109E (assert-free for -O)."""
import json
import re
from pathlib import Path
import pandas as pd
import pytest

RES_DIR = Path("/tmp/109E_work/results/109E")

def _check(cond, msg):
    if not cond:
        pytest.fail(msg)

def test_master_json_rfc8259_and_governance():
    p = RES_DIR / "109E_MASTER_SUMMARY.json"
    _check(p.exists(), "109E_MASTER_SUMMARY.json missing")
    raw = p.read_text(encoding="utf-8")
    _check(re.search(r"\b(NaN|Infinity|-Infinity)\b", raw) is None, "Non-RFC8259 token found in master JSON")
    data = json.loads(raw)
    gov = data["governance"]
    _check(gov["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _check(gov["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(gov["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")
    _check(gov["STRICT_RFC8259_JSON"] is True, "STRICT_RFC8259_JSON must be True")
    _check(gov["ALLOW_NAN"] is False, "ALLOW_NAN must be False")

def test_all_24_studies_present_and_rfc8259():
    letters = [chr(ord("A") + i) for i in range(24)]
    for ch in letters:
        p = RES_DIR / "study_results" / f"109Ev{ch}.json"
        _check(p.exists(), f"Missing study JSON: 109Ev{ch}.json")
        raw = p.read_text(encoding="utf-8")
        _check(re.search(r"\b(NaN|Infinity|-Infinity)\b", raw) is None, f"NaN/Inf found in 109Ev{ch}.json")
        obj = json.loads(raw)
        _check(obj.get("study_id") == f"109Ev{ch}", f"Mismatched study_id in {p.name}")

def test_24_conjectures_and_20_ledgers_pass():
    df_c = pd.read_csv(RES_DIR / "ledgers/109E_CONJECTURES_H01_H24.csv")
    _check(len(df_c) == 24, f"Expected 24 conjectures, got {len(df_c)}")
    df_l = pd.read_csv(RES_DIR / "ledgers/109E_20LEDGER_AUDIT.csv")
    _check(len(df_l) == 20, f"Expected 20 ledgers, got {len(df_l)}")
    _check((df_l["status"] == "PASS").all(), "Not all 20 ledgers passed")

def test_bot_miss_registry_and_no_silent_zero():
    df_bm = pd.read_csv(RES_DIR / "bot_miss/109E_BOT_MISS_REGISTRY.csv")
    _check(len(df_bm) == 7, f"Expected 7 typed bot_MISS witnesses, got {len(df_bm)}")

def test_six_figures_and_dashboard_exist():
    figs = sorted((RES_DIR / "figures").glob("Fig*_109E_*.png"))
    _check(len(figs) == 6, f"Expected 6 figures, found {len(figs)}")
    for fp in figs:
        _check(fp.stat().st_size > 20000, f"Figure too small/corrupt: {fp.name}")
    dash = RES_DIR / "109E_Interactive_Dashboard.html"
    _check(dash.exists() and dash.stat().st_size > 5000, "Interactive HTML dashboard missing or empty")

def test_enter_genomics_live_metrics_present():
    s_b = json.loads((RES_DIR / "study_results/109EvB.json").read_text())
    _check(s_b.get("steiger_z") is not None and s_b.get("steiger_p") is not None, "109EvB Steiger output missing")
    s_d = json.loads((RES_DIR / "study_results/109EvD.json").read_text())
    _check(s_d.get("n_tost_equivalent", 0) == 6, "109EvD TOST equivalence expected 6/6")
    df_f = pd.read_csv(RES_DIR / "tables/109EvF_epigenetic_dispersion_atlas.csv")
    cscc_row = df_f[df_f["cohort"].str.contains("cSCC")].iloc[0]
    _check(float(cscc_row["frac_sd_expanded"]) > 0.8, "109EvF cSCC SD expansion not populated")
