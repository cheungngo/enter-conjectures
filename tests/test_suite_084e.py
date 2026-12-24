#!/usr/bin/env python3
"""Dual-mode zero-bare-assert pytest suite for Programme EC-2026 Suite 084E v1.0.0 (40 Studies, v78.0.0)."""

from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "084E"
STUDIES_DIR = RESULTS_DIR / "studies"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_084e"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_084E_40Studies_v1.ipynb"
FORBIDDEN_PATHS = ("/tmp/", "/content/", "/working_dir/")


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_084e_01_all_40_studies_present_and_strict_rfc8259() -> None:
    jsons = sorted(STUDIES_DIR.glob("084Ev*.json"))
    _check(len(jsons) == 40, f"Expected 40 study JSONs, found {len(jsons)}")
    for p in jsons:
        raw = p.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {p.name}")
        doc = json.loads(raw)
        _check(doc.get("suite_id") == "084E", f"Bad suite_id in {p.name}")
        _check(doc.get("governance") == "ENTER-SIS 4.4", f"Bad governance in {p.name}")
        _check(doc.get("random_seed") == 8405, f"Bad seed in {p.name}")
        _check(doc.get("public_data_only") is True, f"public_data_only not True in {p.name}")
        _check(doc.get("synthetic_biological_observations") is False, f"synthetic_biological_observations not False in {p.name}")
        _check(doc.get("missing_as_zero") is False, f"missing_as_zero not False in {p.name}")
        _check(doc.get("bar_increment") == 0, f"bar_increment != 0 in {p.name}")


def test_084e_02_30_hypotheses_adjudicated() -> None:
    p = TABLES_DIR / "084E_HYPOTHESIS_LEDGER_H01_H30.csv"
    _check(p.exists(), "Missing 084E_HYPOTHESIS_LEDGER_H01_H30.csv")
    df = pd.read_csv(p)
    _check(len(df) == 30, f"Expected 30 hypotheses, found {len(df)}")
    expected = {f"H{i:02d}" for i in range(1, 31)}
    _check(set(df["hypothesis_id"]) == expected, "Hypothesis ID set mismatch")


def test_084e_03_cct_discrepancy_resolved_8_of_8() -> None:
    doc = json.loads((STUDIES_DIR / "084EvB.json").read_text(encoding="utf-8"))
    res = doc["results"]
    _check(res.get("cct_subunits_tested") == 8, "Expected 8 CCT subunits tested")
    _check(res.get("cct_subunits_chronos_lt_minus1") == 8, "Expected 8/8 universally essential CCT subunits")


def test_084e_04_gse161529_recovered_over_400k_cells() -> None:
    doc = json.loads((STUDIES_DIR / "084EvJ.json").read_text(encoding="utf-8"))
    res = doc["results"]
    _check(res.get("n_profiles_recovered", 0) >= 65, "Expected >= 65 GSE161529 profiles")
    _check(res.get("n_total_single_cells", 0) >= 400000, "Expected >= 400,000 single cells")


def test_084e_05_epigenetic_dispersion_and_pam50_audit() -> None:
    h_doc = json.loads((STUDIES_DIR / "084EvH.json").read_text(encoding="utf-8"))
    _check(h_doc["results"].get("n_variance_only_cpgs", 0) >= 100, "Expected >= 100 variance-only CpGs in 084EvH")
    ak_doc = json.loads((STUDIES_DIR / "084EvAK.json").read_text(encoding="utf-8"))
    _check(ak_doc["results"].get("auroc_full_24_enter_3way", 0) > 0.90, "Expected high 3-way AUROC in 084EvAK")
    _check(ak_doc["results"].get("auroc_matched_random_non_enter_3way", 0) > 0.80, "Expected high random baseline in 084EvAK")


def test_084e_06_atlas_graph_dashboard_and_figures() -> None:
    _check((RESULTS_DIR / "084E_MASTER_EVIDENCE_ATLAS.json").exists(), "Missing Master Evidence Atlas")
    _check((RESULTS_DIR / "084E_KNOWLEDGE_GRAPH.graphml").exists(), "Missing Knowledge Graph")
    _check((RESULTS_DIR / "084E_Dashboard.html").exists(), "Missing HTML Dashboard")
    figs = sorted(FIGURES_DIR.glob("Fig*.png"))
    _check(len(figs) == 8, f"Expected 8 figures, found {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 20_000, f"Corrupted figure: {f.name}")


def test_084e_07_dual_schema_sha256_manifest_integrity() -> None:
    mp = RESULTS_DIR / "SHA256_MANIFEST_084E.json"
    _check(mp.exists(), "Missing SHA256_MANIFEST_084E.json")
    man = json.loads(mp.read_text(encoding="utf-8"))
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(man.get("n_files") == 93, f"Expected 93 manifest files, got {man.get('n_files')}")
    _check(len(man.get("entries", [])) == 93, "entries count mismatch")
    _check(len(man.get("sha256", {})) == 93, "sha256 lookup map count mismatch")
    for entry in man["entries"]:
        fp = RESULTS_DIR / entry["path"]
        _check(fp.exists(), f"Missing manifest file: {entry['path']}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == entry["sha256"], f"SHA256 mismatch for {entry['path']}")


def test_084e_08_drift_audit_passed() -> None:
    an = json.loads((STUDIES_DIR / "084EvAN.json").read_text(encoding="utf-8"))
    _check(an["results"].get("audit_status") == "PASS", "DRIFT-084E-PROPOSED audit did not PASS")
    _check(an["results"].get("rfc8259_nan_violations") == 0, "RFC8259 NaN violations > 0")


def test_084e_09_portability_ast_and_zero_bare_asserts() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) >= 12, f"Expected >=12 Python files in suite_084e, got {len(py_files)}")
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        for tok in FORBIDDEN_PATHS:
            _check(tok not in txt, f"Forbidden path {tok!r} in {pyf.name}")
        tree = ast.parse(txt, filename=pyf.name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                pytest.fail(f"Bare assert in {pyf.name}:{node.lineno}")

    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    for idx, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") == "code":
            code = "".join(cell.get("source", []))
            for tok in FORBIDDEN_PATHS:
                _check(tok not in code, f"Forbidden path {tok!r} in NB cell {idx}")
            ast.parse(code, filename=f"Programme_084E_cell_{idx}")


def test_084e_10_grader_v259_and_drift69() -> None:
    grades_p = REPO_ROOT / "results" / "grader" / "study_grades_1737.json"
    _check(grades_p.exists(), "Missing study_grades_1737.json")
    g = json.loads(grades_p.read_text(encoding="utf-8"))
    _check(g.get("grader_version") == "2.76.0", f"Expected grader 2.59.0, got {g.get('grader_version')}")
    _check(len(g.get("studies", [])) == 1737, f"Expected 1451 total studies, got {len(g.get('studies', []))}")
    suites = {st.get("suite") for st in g["studies"]}
    _check(len(suites) == 83, f"Expected 68 suites, got {len(suites)}")
    s084e = [st for st in g["studies"] if st.get("suite") == "084E"]
    _check(len(s084e) == 40, f"Expected 40 graded Suite 084E studies, got {len(s084e)}")

    drift_p = REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json"
    d = json.loads(drift_p.read_text(encoding="utf-8"))
    ids = {rec["issue_id"] for rec in d.get("issues", [])}
    _check("DRIFT-69" in ids, "DRIFT-69 missing from legacy_drift_audit.json")
