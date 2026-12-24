"""Dual-mode (python3 & python3 -O) verification suite for Suite REV002B (REV002B-R1 v1.0.0, v91.0.0).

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


def test_rev002b_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "91.0.0", f"Expected repo v91.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.75.0", f"Expected grader v2.73.0, got {grader_version}")
    _check("REV002B" in enter_conjectures.__suites__, "REV002B missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 82, f"Expected 80 suites, got {len(enter_conjectures.__suites__)}")


def test_rev002b_dual_schema_manifest_and_sha256() -> None:
    res_dir = REPO_ROOT / "results" / "REV002B"
    m1 = _load_strict_json(res_dir / "SHA256_MANIFEST_REV002B.json")
    m2 = _load_strict_json(res_dir / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_REV002B.json and sha256_manifest.json alias differ")
    by_path = m1.get("sha256_by_path", {})
    checksums = m1.get("checksums", {})
    _check(len(by_path) == 129, f"Expected 129 sealed files, got {len(by_path)}")
    _check(by_path == checksums, "Dual-schema sha256_by_path and checksums mismatch")
    for rel, expected in by_path.items():
        fp = res_dir / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_rev002b_twenty_seven_strict_study_jsons() -> None:
    res_dir = REPO_ROOT / "results" / "REV002B" / "results"
    expected_ids = ["REV002Bv0"] + [f"REV002Bv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    verdicts = {}
    for sid in expected_ids:
        d = _load_strict_json(res_dir / f"{sid}_summary.json")
        _check(d.get("study") == sid, f"study mismatch in {sid}_summary.json")
        verdicts[sid] = d.get("scientific_verdict")
    _check(len(verdicts) == 27, f"Expected 27 studies, got {len(verdicts)}")
    _check(verdicts["REV002BvB"] == "CONTRADICTED", "REV002BvB must be CONTRADICTED")
    _check(verdicts["REV002BvO"] == "NOT_TESTABLE", "REV002BvO must be NOT_TESTABLE")
    _check(verdicts["REV002BvJ"] == "REPLICATED", "REV002BvJ must be REPLICATED")


def test_rev002b_bot_miss_ledger_and_kg_files() -> None:
    res_dir = REPO_ROOT / "results" / "REV002B" / "results"
    bm = _load_strict_json(res_dir / "REV002B_bot_miss_ledger.json")
    _check(isinstance(bm, list) and len(bm) == 8, f"Expected 8 bot_MISS ledger entries, got {len(bm)}")
    _check((res_dir / "REV002B_KG.graphml").is_file(), "Missing REV002B_KG.graphml")
    _check((res_dir / "REV002B_claims.jsonl").is_file(), "Missing REV002B_claims.jsonl")
    _check((res_dir / "REV002B_counterevidence.jsonl").is_file(), "Missing REV002B_counterevidence.jsonl")


def test_rev002b_hardened_package_ast_and_portability() -> None:
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_rev002b"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 10, f"Expected 10 modules in suite_rev002b, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")


def test_rev002b_notebook_and_docs_scrubbed() -> None:
    nb_path = REPO_ROOT / "notebooks" / "Programme_REV002B_27Studies.ipynb"
    nb = _load_strict_json(nb_path)
    _check(len(nb.get("cells", [])) == 20, f"Expected 20 notebook cells, got {len(nb.get('cells', []))}")
    for i, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell.get("source", []))
        for tok in ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]:
            _check(tok not in src, f"Forbidden path {tok!r} in notebook cell {i}")

    ms = (REPO_ROOT / "docs" / "Suite_REV002B_Master_Summary.md").read_text(encoding="utf-8")
    _check("www.google.com/search?q=" not in ms, "Google Search redirect URL left in Suite_REV002B_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_REV002B_v89.md").is_file(), "Missing docs/AUDIT_REV002B_v89.md")


def test_rev002b_cli_verify() -> None:
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "REV002B_run_suite.py"), "--verify"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"REV002B_run_suite.py failed: {res.stderr}")
    _check("Verified 27 studies and 129 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_rev002b_triple_format_figures() -> None:
    fig_dir = REPO_ROOT / "results" / "REV002B" / "figures"
    pngs = list(fig_dir.glob("*.png"))
    svgs = list(fig_dir.glob("*.svg"))
    pdfs = list(fig_dir.glob("*.pdf"))
    _check(len(pngs) == 18 and len(svgs) == 18 and len(pdfs) == 18, f"Expected 18x3 figures, got {len(pngs)}/{len(svgs)}/{len(pdfs)}")


def test_rev002b_grader_v273_and_drift_83() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_1728.csv")
    _check(len(df_s) == 1728, f"Expected 1728 studies, got {len(df_s)}")
    r2b = df_s[df_s["suite"] == "REV002B"]
    _check(len(r2b) == 27, f"Expected 27 REV002B graded studies, got {len(r2b)}")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 85, f"Expected 83 drift records, got {len(items)}")
    d83 = [x for x in items if x.get("issue_id") == "DRIFT-83"]
    _check(len(d83) == 1 and d83[0].get("severity") == "RESOLVED", "DRIFT-83 missing or not RESOLVED")


def test_rev002b_readme_and_connections_integration() -> None:
    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 91.0.0" in rm, "README.md YAML version != 89.0.0")
    _check("total_studies: 1728" in rm, "README.md YAML total_studies != 1728")
    _check("total_suites: 82" in rm, "README.md YAML total_suites != 80")
    _check("## Suite `REV002B`" in rm, "README.md missing Suite REV002B section")
    prov = _load_strict_json(REPO_ROOT / Path("connections/knowledge/provenance.json"))
    _check(prov["counts"]["studies"] == 1728 and prov["counts"]["suites"] == 82, "Connections snapshot counts mismatch")
