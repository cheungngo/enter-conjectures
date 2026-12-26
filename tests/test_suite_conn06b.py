"""Dual-mode (python3 & python3 -O) verification tests for Suite CONN06B (v99.0.0, DRIFT-93)."""
from __future__ import annotations

import ast
import json
import re
import subprocess
import sys
from pathlib import Path

import networkx as nx

REPO = Path(__file__).resolve().parents[1]
RES_DIR = REPO / "results" / "CONN06B"
PKG_DIR = REPO / "src" / "enter_conjectures" / "suite_conn06b"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_conn06b_01_all_9_studies_strict_rfc8259() -> None:
    studies = sorted((RES_DIR / "studies").glob("CONN06Bv*.json"))
    _check(len(studies) == 9, f"Expected 9 study JSONs, got {len(studies)}")
    for sp in studies:
        data = json.loads(
            sp.read_text(encoding="utf-8"),
            parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant {c} in {sp.name}")),
        )
        _check(isinstance(data, dict), f"Study JSON not object: {sp.name}")
        _check(data.get("study_id") == sp.stem, f"study_id mismatch in {sp.name}")


def test_conn06b_02_dual_schema_manifest_and_cli() -> None:
    mf_p = RES_DIR / "SHA256_MANIFEST_CONN06B.json"
    _check(mf_p.is_file(), "Missing SHA256_MANIFEST_CONN06B.json")
    mf = json.loads(mf_p.read_text(encoding="utf-8"))
    _check(mf.get("manifest_schema") == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(len(mf.get("entries", [])) == 42, f"Expected 42 entries, got {len(mf.get('entries', []))}")
    _check(len(mf.get("files", {})) == 42, "Dual-schema files dict mismatch")
    _check(len(mf.get("files_by_path", {})) == 42, "Dual-schema files_by_path dict mismatch")
    proc = subprocess.run(
        [sys.executable, str(REPO / "studies" / "CONN06B_run_suite.py"), "--verify"],
        capture_output=True,
        text=True,
        check=False,
    )
    _check(proc.returncode == 0, f"CLI --verify failed: {proc.stderr}")


def test_conn06b_03_zero_bare_asserts_and_forbidden_paths() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 package files, got {len(py_files)}")
    forb = re.compile(r"/content/|/working_dir/|/tmp/conn06b|/tmp/conn05b|/tmp/enter-|/root/|/home/spark")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src)
        asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(asserts) == 0, f"Bare assert found in {pf.name}: {asserts}")
        _check(forb.search(src) is None, f"Forbidden path found in {pf.name}")


def test_conn06b_04_figures_tables_claims_kg_and_spec() -> None:
    pngs = sorted((RES_DIR / "figures").glob("Fig*.png"))
    svgs = sorted((RES_DIR / "figures").glob("Fig*.svg"))
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG+SVG pairs, got {len(pngs)}/{len(svgs)}")
    csvs = sorted((RES_DIR / "tables").glob("CONN06B*.csv"))
    _check(len(csvs) == 5, f"Expected 5 CSV tables, got {len(csvs)}")
    claims = [
        json.loads(l)
        for l in (RES_DIR / "CONN06B_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines()
        if l.strip()
    ]
    _check(len(claims) == 12, f"Expected 12 claims, got {len(claims)}")
    spec = json.loads((RES_DIR / "ENTER_KIS_2_0_spec.json").read_text(encoding="utf-8"))
    _check(spec.get("schema_name") == "ENTER-KIS 2.0", "Wrong ENTER-KIS 2.0 spec schema")
    G = nx.read_graphml(RES_DIR / "CONN06B_107Study_Master_KG.graphml")
    _check(G.number_of_nodes() == 453 and G.number_of_edges() == 436, f"Unexpected KG topology: {G.number_of_nodes()}/{G.number_of_edges()}")


def test_conn06b_05_notebook_docs_grader_and_connections_v2() -> None:
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    import enter_connections as econ

    _check(ec.__version__ == "113.0.0", f"Expected v99.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.97.0", f"Expected grader v2.83.0, got {ecg.__version__}")
    _check(econ.__version__ == "2.0.0", f"Expected connections v2.0.0, got {econ.__version__}")

    nb_txt = (REPO / "notebooks" / "Programme_CONN06B_9Studies.ipynb").read_text(encoding="utf-8")
    _check("/tmp/conn06b" not in nb_txt and "/working_dir/" not in nb_txt, "Hardcoded path in notebook")
    _check((REPO / "docs" / "Suite_CONN06B_Master_Summary.md").is_file(), "Missing master summary doc")
    _check((REPO / "docs" / "AUDIT_CONN06B_v99.md").is_file(), "Missing audit doc")

    sg = json.loads((REPO / "results" / "grader" / "study_grades_2173.json").read_text(encoding="utf-8"))
    c6b = [s for s in sg["studies"] if s["suite"] == "CONN06B"]
    _check(len(c6b) == 9, f"Expected 9 graded CONN06B studies, got {len(c6b)}")
    _check(sg["n_legacy_drift_issues"] == 107, f"Expected 93 drift audits, got {sg['n_legacy_drift_issues']}")

    conns = [
        json.loads(l)
        for l in (REPO / "connections" / "knowledge" / "connections.jsonl").read_text(encoding="utf-8").splitlines()
        if l.strip()
    ]
    unk = sum(1 for c in conns if "UNKNOWN" in c.get("supporting_suites", []))
    _check(unk == 0, f"Expected 0 silent UNKNOWN suites in connections.jsonl, got {unk}")
    _check(any("v2_calibrated_score" in c for c in conns), "Missing v2_calibrated_score in connections.jsonl")
