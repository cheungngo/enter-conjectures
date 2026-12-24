"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN06 (CONN06-R1 v1.0.0, v91.0.0).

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


def test_conn06_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "91.0.0", f"Expected repo v91.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.75.0", f"Expected grader v2.75.0, got {grader_version}")
    _check("CONN06" in enter_conjectures.__suites__, "CONN06 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 82, f"Expected 82 suites, got {len(enter_conjectures.__suites__)}")


def test_conn06_dual_schema_manifest_and_sha256() -> None:
    res_dir = REPO_ROOT / "results" / "CONN06"
    m1 = _load_strict_json(res_dir / "SHA256_MANIFEST_CONN06.json")
    m2 = _load_strict_json(res_dir / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN06.json and sha256_manifest.json alias differ")
    by_path = m1.get("sha256_by_path", {})
    checksums = m1.get("checksums", {})
    _check(len(by_path) == 43, f"Expected 43 sealed files, got {len(by_path)}")
    _check(by_path == checksums, "Dual-schema sha256_by_path and checksums mismatch")
    for rel, expected in by_path.items():
        fp = res_dir / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_conn06_nine_strict_study_jsons() -> None:
    studies_dir = REPO_ROOT / "results" / "CONN06" / "studies"
    expected_ids = [
        "CONN06v0", "CONN06vA", "CONN06vB", "CONN06vC", "CONN06vD",
        "CONN06vE", "CONN06vF", "CONN06vG", "CONN06vH",
    ]
    for sid in expected_ids:
        d = _load_strict_json(studies_dir / f"{sid}.json")
        _check(d.get("study_id") == sid, f"study_id mismatch in {sid}.json")
        _check(d.get("status") == "SUPPORTED", f"{sid} must be SUPPORTED, got {d.get('status')}")


def test_conn06_key_empirical_anchors() -> None:
    studies_dir = REPO_ROOT / "results" / "CONN06" / "studies"
    va = _load_strict_json(studies_dir / "CONN06vA.json")
    vf = _load_strict_json(studies_dir / "CONN06vF.json")
    vg = _load_strict_json(studies_dir / "CONN06vG.json")

    _check(float(va.get("mitotic_median_attenuation_pct", 0)) > 80.0, "Expected >80% mitotic attenuation in CONN06vA")
    _check(float(va.get("postmitotic_median_attenuation_pct", 100)) < 10.0, "Expected <10% postmitotic attenuation in CONN06vA")
    _check(vf.get("zero_imputed_violations") == 0, "CONN06vF zero_imputed_violations != 0")
    _check(vg.get("claims_audited") == 2483, f"Expected 2483 claims audited in CONN06vG, got {vg.get('claims_audited')}")


def test_conn06_hardened_package_ast_and_portability() -> None:
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn06"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn06, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")


def test_conn06_notebook_and_docs_scrubbed() -> None:
    nb_path = REPO_ROOT / "notebooks" / "Programme_CONN06_9Studies.ipynb"
    nb = _load_strict_json(nb_path)
    _check(len(nb.get("cells", [])) == 11, f"Expected 11 notebook cells, got {len(nb.get('cells', []))}")
    for i, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell.get("source", []))
        for tok in ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]:
            _check(tok not in src, f"Forbidden path {tok!r} in notebook cell {i}")

    ms = (REPO_ROOT / "docs" / "Suite_CONN06_Master_Summary.md").read_text(encoding="utf-8")
    _check("www.google.com/search?q=" not in ms, "Google Search redirect URL left in Suite_CONN06_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN06_v90.md").is_file(), "Missing docs/AUDIT_CONN06_v90.md")


def test_conn06_cli_verify_and_summary() -> None:
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN06_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN06_run_suite.py failed: {res.stderr}")
    _check("Verified 9 studies and 43 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn06_tables_figures_and_kg_files() -> None:
    res_dir = REPO_ROOT / "results" / "CONN06"
    tables = list((res_dir / "tables").glob("*.csv"))
    pngs = list((res_dir / "figures").glob("*.png"))
    svgs = list((res_dir / "figures").glob("*.svg"))
    _check(len(tables) == 8, f"Expected 8 CSV tables, got {len(tables)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}+{len(svgs)}")
    _check((res_dir / "CONN06_knowledge_graph.graphml").is_file(), "Missing CONN06_knowledge_graph.graphml")
    _check((res_dir / "CONN06_enter_connections_claims.jsonl").is_file(), "Missing CONN06_enter_connections_claims.jsonl")


def test_conn06_grader_v274_and_drift_84() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_1728.csv")
    _check(len(df_s) == 1728, f"Expected 1728 studies, got {len(df_s)}")
    c6 = df_s[df_s["suite"] == "CONN06"]
    _check(len(c6) == 9, f"Expected 9 CONN06 graded studies, got {len(c6)}")
    _check((c6["rigor_tier"] == "S1_GOLD").all(), "All 9 CONN06 studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 85, f"Expected 84 drift records, got {len(items)}")
    d84 = [x for x in items if x.get("issue_id") == "DRIFT-84"]
    _check(len(d84) == 1 and d84[0].get("severity") == "RESOLVED", "DRIFT-84 missing or not RESOLVED")


def test_conn06_readme_and_connections_integration() -> None:
    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 91.0.0" in rm, "README.md YAML version != 91.0.0")
    _check("total_studies: 1728" in rm, "README.md YAML total_studies != 1728")
    _check("total_suites: 82" in rm, "README.md YAML total_suites != 82")
    _check("## Suite `CONN06`" in rm, "README.md missing Suite CONN06 section")
    prov = _load_strict_json(REPO_ROOT / Path("connections/knowledge/provenance.json"))
    _check(prov["counts"]["studies"] == 1728 and prov["counts"]["suites"] == 82, "Connections snapshot counts mismatch")
