#!/usr/bin/env python3
"""
Dual-Mode (-O safe) Verification Suite for Programme EC-2026 Suite rNutr_R1 (rNutr001-rNutr100).
Uses explicit conditional raises (zero bare asserts) so python3 -m pytest and python3 -O -m pytest
enforce identical scientific, epistemic, and cryptographic invariants.
"""
from __future__ import annotations

import hashlib
import importlib
import json
import pathlib
import sqlite3

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
BUNDLE_DIR = REPO_ROOT / "results" / "rNutr"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_all_11_enter_genomics_packages_recorded_and_bar_increment_zero():
    pkgs = [
        "enter_core", "cgr_enter", "enter_cell", "enter_spatial",
        "enter_coloc", "enter_mr", "enter_twas", "enter_ldsc",
        "enter_magma", "enter_fmap", "enter_prs",
    ]
    master = json.loads((BUNDLE_DIR / "rNutr_R1_001_100_Master_Results.json").read_text(encoding="utf-8"))
    applied = set(master.get("enter_genomics_packages_applied") or [])
    _check(set(pkgs).issubset(applied), f"Missing packages in master JSON: {set(pkgs) - applied}")
    _check(master["governance"]["BAR_INCREMENT"] == 0, "Master governance BAR_INCREMENT must be 0")
    for name in pkgs:
        try:
            mod = importlib.import_module(name)
        except ModuleNotFoundError:
            continue
        bar = getattr(mod, "BAR_INCREMENT", 0)
        _check(bar == 0, f"{name}.BAR_INCREMENT expected 0, got {bar}")


def test_100_studies_complete_strict_rfc8259_and_epistemic_locks():
    master_p = BUNDLE_DIR / "rNutr_R1_001_100_Master_Results.json"
    _check(master_p.exists(), "Master results JSON missing")
    raw = master_p.read_text(encoding="utf-8")
    for forbidden in ("NaN", "Infinity", "-Infinity", "Lifted("):
        _check(forbidden not in raw, f"Forbidden token {forbidden} found in master JSON")
    master = json.loads(raw)
    _check(master["n_studies_completed"] == 100, f"Expected 100 studies, got {master['n_studies_completed']}")
    _check(master["n_packages_applied"] == 11, f"Expected 11 packages, got {master['n_packages_applied']}")
    gov = master["governance"]
    _check(gov["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(gov["CONTROLLED_ACCESS_DATA"] is False, "CONTROLLED_ACCESS_DATA must be False")
    _check(gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _check(gov["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(gov["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")

    studies_dir = BUNDLE_DIR / "studies"
    seen = set()
    for i in range(1, 101):
        sid = f"rNutr{i:03d}"
        sp = studies_dir / f"{sid}.json"
        _check(sp.exists(), f"Missing study file {sid}.json")
        stxt = sp.read_text(encoding="utf-8")
        _check("NaN" not in stxt and "Lifted(" not in stxt, f"Hygiene failure in {sid}.json")
        rec = json.loads(stxt)
        _check(rec["study_id"] == sid, f"ID mismatch in {sid}.json")
        _check(rec["n_packages"] == 11, f"{sid} did not apply all 11 packages")
        _check(rec["metrics"]["fmap_claim_certificate_valid"] is True, f"{sid} failed enter_fmap ClaimCertificate")
        seen.add(sid)
    _check(len(seen) == 100, "Duplicate or missing study IDs")


def test_missingness_ledger_bot_miss_zero_imputation():
    mp = BUNDLE_DIR / "MISSINGNESS_LEDGER_rNutr_R1.json"
    _check(mp.exists(), "Missingness ledger absent")
    data = json.loads(mp.read_text(encoding="utf-8"))
    _check("MISSING_AS_ZERO=False" in data["policy"], "Missingness policy violation")
    _check(len(data["global_witnesses"]) >= 3, "Expected explicit typed bot_MISS witnesses")


def test_sqlite_knowledge_graph_and_zero_collisions():
    kg_p = BUNDLE_DIR / "knowledge_graph" / "rNutr_R1_KG.sqlite"
    _check(kg_p.exists(), "SQLite KG missing")
    conn = sqlite3.connect(str(kg_p))
    n_st = conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0]
    n_ed = conn.execute("SELECT COUNT(*) FROM edges").fetchone()[0]
    conn.close()
    _check(n_st == 100, f"KG expected 100 studies, got {n_st}")
    _check(n_ed >= 500, f"KG expected >=500 edges, got {n_ed}")
    master = json.loads((BUNDLE_DIR / "rNutr_R1_001_100_Master_Results.json").read_text(encoding="utf-8"))
    _check(master["kg_id_collisions_with_v113"] == 0, "Non-zero ID collisions with enter-conjectures v113.0.0")


def test_six_figures_and_sha256_manifest_integrity():
    figs = sorted((BUNDLE_DIR / "figures").glob("*.png"))
    _check(len(figs) == 6, f"Expected 6 figures, found {len(figs)}")
    for fp in figs:
        _check(fp.stat().st_size > 15_000, f"Figure {fp.name} suspiciously small")

    man_p = BUNDLE_DIR / "SHA256_MANIFEST_rNutr_R1.json"
    _check(man_p.exists(), "SHA256 manifest missing")
    man = json.loads(man_p.read_text(encoding="utf-8"))
    _check(man["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(man["file_count"] == len(man["files"]), "Manifest file_count mismatch")
    for entry in man["files"]:
        fp = BUNDLE_DIR / entry["relative_path"]
        _check(fp.exists(), f"Manifest file missing: {entry['relative_path']}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == entry["sha256"], f"SHA256 mismatch on {entry['relative_path']}")


def test_faers_true_ps_csv_integrity():
    csv_p = BUNDLE_DIR / "tables" / "rNutr_R1_FAERS_TruePS_Audit.csv"
    _check(csv_p.exists(), "FAERS True-PS CSV missing")
    txt = csv_p.read_text(encoding="utf-8")
    _check("Lifted(" not in txt, "Lifted string leaked into FAERS CSV")
    lines = [l for l in txt.splitlines() if l.strip()]
    _check(len(lines) >= 14, f"Expected >=14 FAERS rows, got {len(lines)-1}")
