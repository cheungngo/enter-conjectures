"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN05 (CONN05-R1 v1.0.0, v91.0.0).

Zero bare asserts: all checks use explicit RuntimeError guards via _check().
"""

from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_conn05_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "92.0.0", f"Expected repo v91.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.76.0", f"Expected grader v2.72.0, got {grader_version}")
    _check("CONN05" in enter_conjectures.__suites__, "CONN05 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 83, f"Expected 79 suites, got {len(enter_conjectures.__suites__)}")


def test_conn05_dual_schema_manifest_and_sha256() -> None:
    res_dir = REPO_ROOT / "results" / "CONN05"
    m1 = _load_strict_json(res_dir / "SHA256_MANIFEST_CONN05.json")
    m2 = _load_strict_json(res_dir / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN05.json and sha256_manifest.json alias differ")
    by_path = m1.get("sha256_by_path", {})
    checksums = m1.get("checksums", {})
    _check(len(by_path) == 31, f"Expected 31 sealed files, got {len(by_path)}")
    _check(by_path == checksums, "Dual-schema sha256_by_path and checksums mismatch")
    for rel, expected in by_path.items():
        fp = res_dir / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_conn05_eight_strict_study_jsons() -> None:
    studies_dir = REPO_ROOT / "results" / "CONN05" / "studies"
    expected_ids = [
        "CONN05v0", "CONN05vA", "CONN05vB", "CONN05vC",
        "CONN05vD", "CONN05vE", "CONN05vF", "CONN05vG",
    ]
    for sid in expected_ids:
        d = _load_strict_json(studies_dir / f"{sid}.json")
        _check(d.get("study_id") == sid, f"study_id mismatch in {sid}.json")
        _check(d.get("verdict") == "SUPPORTED", f"{sid} must be SUPPORTED, got {d.get('verdict')}")


def test_conn05_tens0011_resolution_and_bot_miss_tokens() -> None:
    studies_dir = REPO_ROOT / "results" / "CONN05" / "studies"
    vf = _load_strict_json(studies_dir / "CONN05vF.json")
    vg = _load_strict_json(studies_dir / "CONN05vG.json")

    _check(
        vg.get("tens_0011_resolution") == "DUAL_EFFECTOR_PRKAR2B_CIS_EQTL_PLUS_CCDC71L_VSMC_EXPRESSION",
        f"Unexpected TENS-0011 resolution: {vg.get('tens_0011_resolution')}",
    )
    _check(len(vf.get("bot_miss_tokens", [])) == 13, "Expected 13 bot_MISS tokens in CONN05vF")
    _check(len(vg.get("bot_miss_tokens", [])) == 13, "Expected 13 total bot_MISS tokens in CONN05vG")
    _check(vg.get("n_bot_miss_total") == 13, "CONN05vG n_bot_miss_total != 13")
    _check(vg.get("kg_nodes") == 26 and vg.get("kg_edges") == 20, "CONN05vG KG node/edge count mismatch")


def test_conn05_hardened_package_ast_and_portability() -> None:
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn05"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn05, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")


def test_conn05_notebook_and_docs_scrubbed() -> None:
    nb_path = REPO_ROOT / "notebooks" / "Programme_CONN05_8Studies.ipynb"
    nb = _load_strict_json(nb_path)
    _check(len(nb.get("cells", [])) == 10, f"Expected 10 notebook cells, got {len(nb.get('cells', []))}")
    for i, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell.get("source", []))
        for tok in ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]:
            _check(tok not in src, f"Forbidden path {tok!r} in notebook cell {i}")

    ms = (REPO_ROOT / "docs" / "Suite_CONN05_Master_Summary.md").read_text(encoding="utf-8")
    _check("www.google.com/search?q=" not in ms, "Google Search redirect URL left in Suite_CONN05_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN05_v88.md").is_file(), "Missing docs/AUDIT_CONN05_v88.md")


def test_conn05_cli_verify_and_summary() -> None:
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN05_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN05_run_suite.py failed: {res.stderr}")
    _check("Verified 8 studies and 31 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn05_tables_figures_and_kg_files() -> None:
    res_dir = REPO_ROOT / "results" / "CONN05"
    tables = list((res_dir / "tables").glob("*.csv"))
    pngs = list((res_dir / "figures").glob("*.png"))
    svgs = list((res_dir / "figures").glob("*.svg"))
    _check(len(tables) == 9, f"Expected 9 CSV tables, got {len(tables)}")
    _check(len(pngs) == 6 and len(svgs) == 6, f"Expected 6 PNG + 6 SVG figures, got {len(pngs)}+{len(svgs)}")
    _check((res_dir / "CONN05_knowledge_graph.graphml").is_file(), "Missing CONN05_knowledge_graph.graphml")
    _check((res_dir / "CONN05_enter_connections_claims.jsonl").is_file(), "Missing CONN05_enter_connections_claims.jsonl")


def test_conn05_grader_v272_and_drift_82() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_1737.csv")
    _check(len(df_s) == 1737, f"Expected 1737 studies, got {len(df_s)}")
    c5 = df_s[df_s["suite"] == "CONN05"]
    _check(len(c5) == 8, f"Expected 8 CONN05 graded studies, got {len(c5)}")
    _check((c5["rigor_tier"] == "S1_GOLD").all(), "All 8 CONN05 studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 86, f"Expected 82 drift records, got {len(items)}")
    d82 = [x for x in items if x.get("issue_id") == "DRIFT-82"]
    _check(len(d82) == 1 and d82[0].get("severity") == "RESOLVED", "DRIFT-82 missing or not RESOLVED")


def test_conn05_readme_and_connections_integration() -> None:
    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 92.0.0" in rm, "README.md YAML version != 88.0.0")
    _check("total_studies: 1737" in rm, "README.md YAML total_studies != 1737")
    _check("total_suites: 83" in rm, "README.md YAML total_suites != 79")
    _check("## Suite `CONN05`" in rm, "README.md missing Suite CONN05 section")
    prov = _load_strict_json(REPO_ROOT / Path("connections/knowledge/provenance.json"))
    _check(prov["counts"]["studies"] == 1737 and prov["counts"]["suites"] == 83, "Connections snapshot counts mismatch")
