"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN04 (CONN04-R1 v1.0.0, v91.0.0).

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


def test_conn04_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "91.0.0", f"Expected repo v91.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.75.0", f"Expected grader v2.71.0, got {grader_version}")
    _check("CONN04" in enter_conjectures.__suites__, "CONN04 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 82, f"Expected 78 suites, got {len(enter_conjectures.__suites__)}")


def test_conn04_dual_schema_manifest_and_sha256() -> None:
    res_dir = REPO_ROOT / "results" / "CONN04"
    m1 = _load_strict_json(res_dir / "SHA256_MANIFEST_CONN04.json")
    m2 = _load_strict_json(res_dir / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN04.json and sha256_manifest.json alias differ")
    by_path = m1.get("sha256_by_path", {})
    checksums = m1.get("checksums", {})
    _check(len(by_path) == 34, f"Expected 34 sealed files, got {len(by_path)}")
    _check(by_path == checksums, "Dual-schema sha256_by_path and checksums mismatch")
    for rel, expected in by_path.items():
        fp = res_dir / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_conn04_nine_strict_study_jsons() -> None:
    studies_dir = REPO_ROOT / "results" / "CONN04" / "studies"
    expected_ids = [
        "CONN04v0", "CONN04vA", "CONN04vB", "CONN04vC", "CONN04vD",
        "CONN04vE", "CONN04vF", "CONN04vG", "CONN04vH",
    ]
    verdicts = {}
    for sid in expected_ids:
        d = _load_strict_json(studies_dir / f"{sid}.json")
        _check(d.get("study_id") == sid, f"study_id mismatch in {sid}.json")
        verdicts[sid] = d.get("verdict")
    _check(verdicts["CONN04vA"] == "REFUTED", "CONN04vA must be REFUTED")
    _check(verdicts["CONN04vB"] == "REFUTED", "CONN04vB must be REFUTED")
    for sid in ["CONN04v0", "CONN04vC", "CONN04vD", "CONN04vE", "CONN04vF", "CONN04vG", "CONN04vH"]:
        _check(verdicts[sid] == "SUPPORTED", f"{sid} must be SUPPORTED, got {verdicts[sid]}")


def test_conn04_tensions_and_bot_miss_tokens() -> None:
    studies_dir = REPO_ROOT / "results" / "CONN04" / "studies"
    va = _load_strict_json(studies_dir / "CONN04vA.json")
    vb = _load_strict_json(studies_dir / "CONN04vB.json")
    vc = _load_strict_json(studies_dir / "CONN04vC.json")
    vg = _load_strict_json(studies_dir / "CONN04vG.json")
    vh = _load_strict_json(studies_dir / "CONN04vH.json")

    _check(va.get("adjudication_113CvZ") == 'COMPOSITION_ARTIFACT', "CONN04vA adjudication mismatch")
    _check(len(vc.get("bot_miss_tokens", [])) == 6, "Expected 6 bot_MISS tokens in CONN04vC")
    _check(len(vg.get("bot_miss_tokens", [])) == 1, "Expected 1 bot_MISS token in CONN04vG")
    _check(len(vh.get("bot_miss_tokens", [])) == 7, "Expected 7 total bot_MISS tokens in CONN04vH")
    _check(vh.get("n_bot_miss_total") == 7, "CONN04vH n_bot_miss_total != 7")
    _check(vh.get("kg_nodes") == 35 and vh.get("kg_edges") == 27, "CONN04vH KG node/edge count mismatch")
    _check("tens_0018_0019_power_audit" in vb, "Missing power audit in CONN04vB")


def test_conn04_hardened_package_ast_and_portability() -> None:
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn04"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn04, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")


def test_conn04_notebook_and_docs_scrubbed() -> None:
    nb_path = REPO_ROOT / "notebooks" / "Programme_CONN04_9Studies.ipynb"
    nb = _load_strict_json(nb_path)
    _check(len(nb.get("cells", [])) == 10, f"Expected 10 notebook cells, got {len(nb.get('cells', []))}")
    for i, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell.get("source", []))
        for tok in ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]:
            _check(tok not in src, f"Forbidden path {tok!r} in notebook cell {i}")

    ms = (REPO_ROOT / "docs" / "Suite_CONN04_Master_Summary.md").read_text(encoding="utf-8")
    _check("www.google.com/search?q=" not in ms, "Google Search redirect URL left in Suite_CONN04_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN04_v87.md").is_file(), "Missing docs/AUDIT_CONN04_v87.md")


def test_conn04_cli_verify_and_summary() -> None:
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN04_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN04_run_suite.py failed: {res.stderr}")
    _check("Verified 9 studies and 34 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn04_tables_figures_and_kg_files() -> None:
    res_dir = REPO_ROOT / "results" / "CONN04"
    tables = list((res_dir / "tables").glob("*.csv"))
    pngs = list((res_dir / "figures").glob("*.png"))
    svgs = list((res_dir / "figures").glob("*.svg"))
    _check(len(tables) == 11, f"Expected 11 CSV tables, got {len(tables)}")
    _check(len(pngs) == 6 and len(svgs) == 6, f"Expected 6 PNG + 6 SVG figures, got {len(pngs)}+{len(svgs)}")
    _check((res_dir / "CONN04_knowledge_graph.graphml").is_file(), "Missing CONN04_knowledge_graph.graphml")
    _check((res_dir / "CONN04_enter_connections_claims.jsonl").is_file(), "Missing CONN04_enter_connections_claims.jsonl")


def test_conn04_grader_v271_and_drift_81() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_1728.csv")
    _check(len(df_s) == 1728, f"Expected 1728 studies, got {len(df_s)}")
    c4 = df_s[df_s["suite"] == "CONN04"]
    _check(len(c4) == 9, f"Expected 9 CONN04 graded studies, got {len(c4)}")
    _check((c4["rigor_tier"] == "S1_GOLD").all(), "All 9 CONN04 studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get('issues', [])
    _check(len(items) == 85, f"Expected 81 drift records, got {len(items)}")
    d81 = [x for x in items if x.get("issue_id") == "DRIFT-81"]
    _check(len(d81) == 1 and d81[0].get("severity") == "RESOLVED", "DRIFT-81 missing or not RESOLVED")


def test_conn04_readme_and_connections_integration() -> None:
    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 91.0.0" in rm, "README.md YAML version != 87.0.0")
    _check("total_studies: 1728" in rm, "README.md YAML total_studies != 1728")
    _check("total_suites: 82" in rm, "README.md YAML total_suites != 78")
    _check("## Suite `CONN04`" in rm, "README.md missing Suite CONN04 section")
    prov = _load_strict_json(REPO_ROOT / Path('connections/knowledge/provenance.json'))
    _check(prov["counts"]["studies"] == 1728 and prov["counts"]["suites"] == 82, "Connections snapshot counts mismatch")
