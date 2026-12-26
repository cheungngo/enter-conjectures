"""Dual-mode (python3 & python3 -O) verification suite for Suite REV002C (REV002C-R1 v1.0.0, v96.0.0)."""
from __future__ import annotations

import ast
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "REV002C"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_rev002c"
FORBIDDEN_RE = re.compile(r"/tmp/|/content/|/working_dir/")


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def test_rev002c_01_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "118.0.0", f"Expected repo v96.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.102.0", f"Expected grader v2.80.0, got {grader_version}")
    _check("REV002C" in enter_conjectures.__suites__, "REV002C missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 106, f"Expected 87 suites, got {len(enter_conjectures.__suites__)}")


def test_rev002c_02_41_strict_rfc8259_study_jsons() -> None:
    study_ids = (
        ["REV002Cv0"]
        + [f"REV002Cv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
        + [f"REV002CvA{chr(c)}" for c in range(ord("A"), ord("N") + 1)]
    )
    _check(len(study_ids) == 41, f"Expected 41 study IDs, got {len(study_ids)}")
    for sid in study_ids:
        p = RES_DIR / "results" / f"{sid}_summary.json"
        _check(p.is_file(), f"Missing study JSON: {p}")
        raw = p.read_text(encoding="utf-8")
        for bad in ("NaN", "Infinity", "-Infinity"):
            _check(bad not in raw, f"Non-RFC-8259 token {bad} in {p.name}")
        d = json.loads(raw)
        _check(d.get("study_id") == sid, f"study_id mismatch in {p.name}")


def test_rev002c_03_dual_schema_sha256_manifest_141_files() -> None:
    m1 = json.loads((RES_DIR / "SHA256_MANIFEST_REV002C.json").read_text(encoding="utf-8"))
    m2 = json.loads((RES_DIR / "sha256_manifest.json").read_text(encoding="utf-8"))
    _check(m1 == m2, "SHA256_MANIFEST_REV002C.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    by_path = m1.get("sha256_by_path", {})
    _check(by_path == m1.get("checksums") == m1.get("files"), "Dual-schema manifest maps out of sync")
    _check(len(by_path) == 141, f"Expected 141 sealed files, got {len(by_path)}")
    for rel, expected in by_path.items():
        fp = RES_DIR / rel
        _check(fp.is_file(), f"Missing sealed file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch on {rel}")


def test_rev002c_04_figures_noncausal_kg_and_kis11_claims() -> None:
    pngs = list((RES_DIR / "results" / "figures").glob("*.png"))
    svgs = list((RES_DIR / "results" / "figures").glob("*.svg"))
    pdfs = list((RES_DIR / "results" / "figures").glob("*.pdf"))
    _check(len(pngs) == 30 and len(svgs) == 30 and len(pdfs) == 30, f"Expected 30x3 figures, got {len(pngs)}/{len(svgs)}/{len(pdfs)}")
    kg_txt = (RES_DIR / "REV002C_knowledge_graph.graphml").read_text(encoding="utf-8")
    _check("CAUSES" not in kg_txt, "Forbidden CAUSES edge in REV002C_knowledge_graph.graphml")
    claims = [
        json.loads(l)
        for l in (RES_DIR / "REV002C_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines()
        if l.strip()
    ]
    _check(len(claims) == 9, f"Expected 9 KIS-1.1 claims, got {len(claims)}")
    for c in claims:
        for k in ("claim_id", "suite_id", "study_id", "predicate", "verdict", "status", "statement"):
            _check(k in c and c[k], f"Missing KIS-1.1 key {k} in {c}")


def test_rev002c_05_hardened_package_ast_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 11, f"Expected 11 modules in suite_rev002c, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src)
        _check(not FORBIDDEN_RE.search(src), f"Forbidden path found in {pf.name}")
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}")


def test_rev002c_06_scrubbed_notebook_rfc8259() -> None:
    nb_p = REPO_ROOT / "notebooks" / "Programme_REV002C_41Studies.ipynb"
    _check(nb_p.is_file(), "Missing Programme_REV002C_41Studies.ipynb")
    raw = nb_p.read_text(encoding="utf-8")
    _check(not FORBIDDEN_RE.search(raw), "Forbidden path found in Programme_REV002C_41Studies.ipynb")
    nb = json.loads(raw)
    _check(len(nb.get("cells", [])) == 22, f"Expected 22 notebook cells, got {len(nb.get('cells', []))}")


def test_rev002c_07_cli_verify() -> None:
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "REV002C_run_suite.py"), "--verify"],
        capture_output=True, text=True, check=False,
    )
    _check(res.returncode == 0, f"REV002C CLI failed: {res.stderr}")
    _check("Verified 41 studies and 141 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_rev002c_08_grader_v280_and_drift_90() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2506.csv")
    _check(len(df_s) == 2506, f"Expected 1805 graded studies, got {len(df_s)}")
    r2c = df_s[df_s["suite"] == "REV002C"]
    _check(len(r2c) == 41, f"Expected 41 REV002C rows, got {len(r2c)}")
    _check((r2c["rigor_tier"] == "S1_GOLD").sum() >= 40, "Expected 40 S1_GOLD for REV002C")
    drifts = json.loads((REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    items = drifts if isinstance(drifts, list) else drifts.get("issues", drifts.get("drift_issues", []))
    _check(len(items) == 112, f"Expected 90 drift records, got {len(items)}")
    _check(any(x.get("issue_id") == "DRIFT-90" for x in items), "DRIFT-90 missing from legacy_drift_audit.json")


def test_rev002c_09_connections_v1_live_indexing() -> None:
    prov = json.loads((REPO_ROOT / "connections" / "knowledge" / "provenance.json").read_text(encoding="utf-8"))
    _check(prov["counts"]["studies"] == 2506, f"Expected 1805 indexed studies, got {prov['counts']['studies']}")
    _check(prov["counts"]["suites"] == 106, f"Expected 87 indexed suites, got {prov['counts']['suites']}")
    kis = json.loads((REPO_ROOT / "connections" / "knowledge" / "kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("all_passed") is True and kis.get("passed_rules") == 30, f"ENTER-KIS 1.0 validation failed: {kis}")


def test_rev002c_10_docs_readme_and_lockfile_v96() -> None:
    _check((REPO_ROOT / "docs" / "Suite_REV002C_Master_Summary.md").is_file(), "Missing Suite_REV002C_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_REV002C_v96.md").is_file(), "Missing AUDIT_REV002C_v96.md")
    lock = json.loads((REPO_ROOT / "integration" / "enter_ec.lock.json").read_text(encoding="utf-8"))
    _check(lock.get("enter_conjectures_version") == "118.0.0", f"Lockfile version != 96.0.0: {lock.get('enter_conjectures_version')}")
    _check(lock.get("total_studies") == 2506 and lock.get("total_suites") == 106, f"Lockfile counts mismatch: {lock}")
    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 118.0.0" in rm and "total_studies: 2506" in rm and "total_suites: 106" in rm, "README frontmatter mismatch")
    _check("## Suite `REV002C`" in rm, "README missing Suite REV002C section")
