"""Dual-mode (python3 & python3 -O) verification tests for Suite REV001D (v97.0.0, DRIFT-91)."""
from __future__ import annotations

import ast
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES_DIR = REPO / "results" / "REV001D"
PKG_DIR = REPO / "src" / "enter_conjectures" / "suite_rev001d"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_rev001d_01_all_79_studies_strict_rfc8259() -> None:
    studies = sorted((RES_DIR / "studies").glob("REV001Dv*_results.json"))
    _check(len(studies) == 79, f"Expected 79 study JSONs, got {len(studies)}")
    for sp in studies:
        raw = sp.read_text(encoding="utf-8")
        data = json.loads(
            raw,
            parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant {c} in {sp.name}")),
        )
        _check(data.get("suite") == "REV001D", f"Wrong suite in {sp.name}")
        _check(data.get("public_data_only") is True, f"public_data_only not True in {sp.name}")
        _check(data.get("missing_as_zero") is False, f"missing_as_zero not False in {sp.name}")


def test_rev001d_02_dual_schema_manifest_and_cli() -> None:
    mf_p = RES_DIR / "SHA256_MANIFEST_REV001D.json"
    _check(mf_p.is_file(), "Missing SHA256_MANIFEST_REV001D.json")
    mf = json.loads(mf_p.read_text(encoding="utf-8"))
    _check(mf.get("manifest_schema") == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(len(mf.get("entries", [])) == 152, f"Expected 152 entries, got {len(mf.get('entries', []))}")
    _check(len(mf.get("files", {})) == 152, "Dual-schema files dict mismatch")
    proc = subprocess.run(
        [sys.executable, str(REPO / "studies" / "REV001D_run_suite.py"), "--verify"],
        capture_output=True,
        text=True,
        check=False,
    )
    _check(proc.returncode == 0, f"CLI --verify failed: {proc.stderr}")


def test_rev001d_03_zero_bare_asserts_and_forbidden_paths() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 package files, got {len(py_files)}")
    forb = re.compile(r"/content/|/working_dir/|/tmp/REV001|/root/|/home/spark")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src)
        asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(asserts) == 0, f"Bare assert found in {pf.name}: {asserts}")
        _check(forb.search(src) is None, f"Forbidden path found in {pf.name}")


def test_rev001d_04_figures_and_contact_sheets() -> None:
    figs = sorted((RES_DIR / "results" / "figures").glob("Fig*.png"))
    _check(len(figs) == 24, f"Expected 24 figures, got {len(figs)}")
    sheets = sorted(RES_DIR.glob("contact_sheet_part*.png"))
    _check(len(sheets) == 3, f"Expected 3 contact sheets, got {len(sheets)}")


def test_rev001d_05_atlas_9216_and_160_hypotheses_and_40_paradoxes() -> None:
    with (RES_DIR / "results" / "atlas" / "REV001DvBZ_evidence_atlas_9216.csv").open(encoding="utf-8") as f:
        atlas_n = sum(1 for _ in csv.reader(f)) - 1
    _check(atlas_n == 9216, f"Expected 9216 atlas rows, got {atlas_n}")
    with (RES_DIR / "results" / "grader" / "REV001DvBZ_160_hypothesis_ledger.csv").open(encoding="utf-8") as f:
        hyp_n = sum(1 for _ in csv.reader(f)) - 1
    _check(hyp_n == 160, f"Expected 160 hypothesis rows, got {hyp_n}")
    with (RES_DIR / "results" / "tables" / "REV001DvBX_40_paradox_ledger.csv").open(encoding="utf-8") as f:
        px_n = sum(1 for _ in csv.reader(f)) - 1
    _check(px_n == 40, f"Expected 40 paradox rows, got {px_n}")


def test_rev001d_06_enter_kis11_claims_and_knowledge_graph() -> None:
    claims_p = RES_DIR / "REV001D_enter_connections_claims.jsonl"
    _check(claims_p.is_file(), "Missing REV001D_enter_connections_claims.jsonl")
    claims = [json.loads(l) for l in claims_p.read_text(encoding="utf-8").splitlines() if l.strip()]
    _check(len(claims) == 343, f"Expected 343 claims, got {len(claims)}")
    _check(all(c.get("suite_id") == "REV001D" for c in claims), "Missing suite_id on claims")
    kg_audit = json.loads((RES_DIR / "results" / "graph" / "REV001D_knowledge_graph_audit.json").read_text(encoding="utf-8"))
    _check(kg_audit.get("n_nodes", kg_audit.get("nodes")) == 169, f"Unexpected KG nodes: {kg_audit}")
    _check(kg_audit.get("n_edges", kg_audit.get("edges")) == 197, f"Unexpected KG edges: {kg_audit}")


def test_rev001d_07_25_bridges_and_notebook_and_docs() -> None:
    bridges = json.loads((RES_DIR / "connections" / "bridges" / "REV001DvBS_25_bridge_dossiers.json").read_text(encoding="utf-8"))
    _check(len(bridges) == 25, f"Expected 25 bridges, got {len(bridges)}")
    nb_p = REPO / "notebooks" / "Programme_REV001D_79Studies.ipynb"
    _check(nb_p.is_file(), "Missing Programme_REV001D_79Studies.ipynb")
    nb = json.loads(nb_p.read_text(encoding="utf-8"))
    _check(len(nb.get("cells", [])) == 6, "Unexpected notebook cell count")
    _check((REPO / "docs" / "Suite_REV001D_Master_Summary.md").is_file(), "Missing master summary doc")
    _check((REPO / "docs" / "AUDIT_REV001D_v97.md").is_file(), "Missing audit doc")


def test_rev001d_08_grader_and_release_integration() -> None:
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    _check(ec.__version__ == "101.0.0", f"Expected v97.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.85.0", f"Expected grader v2.81.0, got {ecg.__version__}")
    sg = json.loads((REPO / "results" / "grader" / "study_grades_1915.json").read_text(encoding="utf-8"))
    rev_studies = [s for s in sg["studies"] if s["suite"] == "REV001D"]
    _check(len(rev_studies) == 79, f"Expected 79 graded REV001D studies, got {len(rev_studies)}")
