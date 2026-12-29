#!/usr/bin/env python3
"""
Dual-Mode (-O safe, zero bare asserts) Verification Suite for Programme EC-2026
Suite rNutr Waves 2-4 Unified 401-Study Expansion (rNutr_W4_Unified_401, v4.0.0,
Studies rNutr000-rNutr400 across Tracks 1-40).
"""
from __future__ import annotations

import ast
import hashlib
import json
import pathlib
import sqlite3
from collections import Counter

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
BUNDLE_DIR = REPO_ROOT / "results" / "rNutr"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def test_01_unified_401_studies_and_rfc8259_strict_json():
    studies_dir = BUNDLE_DIR / "studies"
    _check(studies_dir.is_dir(), f"Missing studies dir: {studies_dir}")
    for idx in range(0, 401):
        sid = f"rNutr{idx:03d}"
        fp = studies_dir / f"{sid}.json"
        _check(fp.is_file(), f"Missing study JSON: {fp}")
        data = json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(data.get("study_id") == sid, f"study_id mismatch in {fp}")
        _check(data.get("public_data_only") is True, f"{sid} public_data_only must be True")
        _check(data.get("missing_as_zero") is False, f"{sid} missing_as_zero must be False")
        _check(data.get("bar_increment") == 0, f"{sid} bar_increment must be 0")


def test_02_wave2_wave3_wave4_master_results_and_benchmarks():
    w2 = json.loads((BUNDLE_DIR / "rNutr_W2_101_200_Master_Results.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    w3 = json.loads((BUNDLE_DIR / "rNutr_W3_201_300_Master_Results.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    w4 = json.loads((BUNDLE_DIR / "rNutr_W4_301_400_Master_Results.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)

    _check(w2["n_wave2_studies_completed"] == 100 and w2["n_wave2_fdr_sig_0_05"] == 87, "W2 counts mismatch")
    _check(w3["n_wave3_studies_completed"] == 100 and w3["n_wave3_fdr_sig_0_05"] == 88, "W3 counts mismatch")
    _check(w4["n_wave4_studies_completed"] == 100 and w4["n_wave4_fdr_sig_0_05"] == 78, "W4 counts mismatch")
    _check(w4["n_unified_studies_completed"] == 401 and w4["n_unified_fdr_sig_0_05"] == 342, "Unified 401 counts mismatch")
    _check(w4["cumulative_4wave_human_cohorts"] == 166, "Expected 166 cumulative human cohorts")
    _check(w4["cumulative_4wave_tabix_triplets"] == 296, "Expected 296 cumulative Tabix triplets")
    _check(w4["unified_401_kg_nodes"] == 734 and w4["unified_401_kg_edges"] == 1140, "Unified 401 KG scale mismatch")


def test_03_unified_401_sqlite_kg_integrity():
    kg_path = BUNDLE_DIR / "knowledge_graph" / "rNutr_Unified_401_KG.sqlite"
    _check(kg_path.is_file(), f"Missing unified 401 KG sqlite: {kg_path}")
    conn = sqlite3.connect(str(kg_path))
    try:
        tables = {row[0] for row in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        _check(len(tables) >= 2, f"Expected >=2 tables in unified KG, got {tables}")
    finally:
        conn.close()


def test_04_normalized_401_enter_kis20_claims():
    claims_path = BUNDLE_DIR / "rNutr_enter_connections_claims.jsonl"
    _check(claims_path.is_file(), f"Missing claims file: {claims_path}")
    rows = [json.loads(l, parse_constant=_reject_constant) for l in claims_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    _check(len(rows) == 401, f"Expected 401 claims, got {len(rows)}")
    sids = {r["source_study"] for r in rows}
    _check(sids == {f"rNutr{i:03d}" for i in range(0, 401)}, "Missing study_id in normalized claims")


def test_05_quad_aliased_merkle_manifest_integrity():
    for mname in [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST_rNutr.json",
        "SHA256_MANIFEST_rNutr_R2.json",
        "SHA256_MANIFEST_rNutr_W4.json",
    ]:
        mp = BUNDLE_DIR / mname
        _check(mp.is_file(), f"Missing manifest alias: {mp}")
        m = json.loads(mp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Bad schema in {mname}")
        _check(m.get("n_studies") == 401, f"Expected n_studies=401 in {mname}")
        for key in ("sha256_by_path", "checksums", "hashes", "files", "entries"):
            _check(key in m, f"Missing key {key} in {mname}")
        _check(len(m["sha256_by_path"]) >= 490, f"Unexpected manifest file count: {len(m['sha256_by_path'])}")

    # Spot-check SHA-256 of master files & boundary study JSONs
    m = json.loads((BUNDLE_DIR / "SHA256_MANIFEST_rNutr_W4.json").read_text(encoding="utf-8"))
    for rel in [
        "studies/rNutr000.json",
        "studies/rNutr101.json",
        "studies/rNutr201.json",
        "studies/rNutr301.json",
        "studies/rNutr400.json",
        "rNutr_W4_301_400_Master_Results.json",
        "rNutr_enter_connections_claims.jsonl",
    ]:
        expected = m["sha256_by_path"][rel]
        actual = hashlib.sha256((BUNDLE_DIR / rel).read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_06_zero_tmp_path_leaks_and_zero_bare_asserts():
    for fp in [
        REPO_ROOT / "src" / "suite_rnutr" / "run_rnutr_w2_101_200.py",
        REPO_ROOT / "src" / "suite_rnutr" / "run_rnutr_w3_201_300.py",
        REPO_ROOT / "src" / "suite_rnutr" / "run_rnutr_w4_301_400.py",
        REPO_ROOT / "src" / "enter_conjectures" / "suite_rnutr" / "__init__.py",
        pathlib.Path(__file__),
    ]:
        txt = fp.read_text(encoding="utf-8")
        _check("/tmp" + "/rnutr_w4" not in txt, f"Hardcoded /tmp/ path leak in {fp.name}")
        tree = ast.parse(txt)
        bare = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(bare) == 0, f"Bare assert found in {fp.name} at lines {bare}")

    nb = (REPO_ROOT / "notebooks" / "rNutr_W4_301_400_Pipeline.ipynb").read_text(encoding="utf-8")
    _check("/tmp" + "/rnutr_w4" not in nb, "Hardcoded /tmp/ path leak in rNutr_W4_301_400_Pipeline.ipynb")


def test_07_decoupled_grader_calibration_401_studies():
    fg_path = REPO_ROOT / "results" / "grader" / "finding_grades_all_10143_studies.json"
    _check(fg_path.is_file(), f"Missing 4062 finding grades: {fg_path}")
    fg = json.loads(fg_path.read_text(encoding="utf-8"))
    findings = fg["findings"] if isinstance(fg, dict) and "findings" in fg else fg
    rn = [r for r in findings if r.get("suite") == "rNutr"]
    _check(len(rn) == 401, f"Expected 401 rNutr findings, got {len(rn)}")
    tiers = Counter(r["finding_tier"] for r in rn)
    _check(tiers == Counter({"A+": 310, "B": 32, "C": 9, "D": 50}), f"Unexpected rNutr decoupled tiers: {dict(tiers)}")
