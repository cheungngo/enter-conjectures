"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN01B (CONN01B-R1 v1.0.0, v92.0.0).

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


def test_conn01b_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "92.0.0", f"Expected repo v92.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.76.0", f"Expected grader v2.76.0, got {grader_version}")
    _check("CONN01B" in enter_conjectures.__suites__, "CONN01B missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 83, f"Expected 83 suites, got {len(enter_conjectures.__suites__)}")


def test_conn01b_dual_schema_manifest_and_sha256() -> None:
    res_dir = REPO_ROOT / "results" / "CONN01B"
    m1 = _load_strict_json(res_dir / "SHA256_MANIFEST_CONN01B.json")
    m2 = _load_strict_json(res_dir / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN01B.json and sha256_manifest.json alias differ")
    by_path = m1.get("sha256_by_path", {})
    checksums = m1.get("checksums", {})
    _check(len(by_path) == 47, f"Expected 47 sealed files, got {len(by_path)}")
    _check(by_path == checksums, "Dual-schema sha256_by_path and checksums mismatch")
    for rel, expected in by_path.items():
        fp = res_dir / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_conn01b_nine_strict_study_jsons() -> None:
    studies_dir = REPO_ROOT / "results" / "CONN01B" / "studies"
    expected_ids = [
        "CONN01Bv0", "CONN01BvA", "CONN01BvB", "CONN01BvC", "CONN01BvD",
        "CONN01BvE", "CONN01BvF", "CONN01BvG", "CONN01BvH",
    ]
    for sid in expected_ids:
        d = _load_strict_json(studies_dir / f"{sid}.json")
        _check(d.get("study_id") == sid, f"study_id mismatch in {sid}.json")
        _check(d.get("status") == "SUPPORTED", f"{sid} must be SUPPORTED, got {d.get('status')}")


def test_conn01b_key_empirical_anchors() -> None:
    studies_dir = REPO_ROOT / "results" / "CONN01B" / "studies"
    v0 = _load_strict_json(studies_dir / "CONN01Bv0.json")
    vc = _load_strict_json(studies_dir / "CONN01BvC.json")
    vd = _load_strict_json(studies_dir / "CONN01BvD.json")
    vh = _load_strict_json(studies_dir / "CONN01BvH.json")

    _check(v0.get("ensembl_mapped") == 59 and v0.get("gtex_mapped") == 59, "CONN01Bv0 mapping mismatch")
    _check(vc.get("n_expressed_genes") == 7924, f"Expected 7924 expressed genes in CONN01BvC, got {vc.get('n_expressed_genes')}")
    _check(float(vc.get("eif5a_vs_dohh_pearson_r", 0)) > 0.80, "Expected r > 0.80 in CONN01BvC")
    _check(float(vd.get("heterogeneity", {}).get("I2_pct", 100.0)) == 0.0, "Expected I2=0.0% in CONN01BvD")
    _check(vh.get("n_studies_supported") == 9, "Expected 9/9 supported in CONN01BvH")


def test_conn01b_hardened_package_ast_and_portability() -> None:
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn01b"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn01b, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")


def test_conn01b_notebook_and_docs_scrubbed() -> None:
    nb_path = REPO_ROOT / "notebooks" / "Programme_CONN01B_9Studies.ipynb"
    nb = _load_strict_json(nb_path)
    _check(len(nb.get("cells", [])) == 11, f"Expected 11 notebook cells, got {len(nb.get('cells', []))}")
    for i, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell.get("source", []))
        for tok in ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]:
            _check(tok not in src, f"Forbidden path {tok!r} in notebook cell {i}")

    ms = (REPO_ROOT / "docs" / "Suite_CONN01B_Master_Summary.md").read_text(encoding="utf-8")
    _check("www.google.com/search?q=" not in ms, "Google Search redirect URL left in Suite_CONN01B_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN01B_v92.md").is_file(), "Missing docs/AUDIT_CONN01B_v92.md")


def test_conn01b_cli_verify_and_summary() -> None:
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN01B_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN01B_run_suite.py failed: {res.stderr}")
    _check("Verified 9 studies and 47 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn01b_tables_figures_and_kg_files() -> None:
    res_dir = REPO_ROOT / "results" / "CONN01B"
    tables = list((res_dir / "tables").glob("*.csv"))
    pngs = list((res_dir / "figures").glob("*.png"))
    svgs = list((res_dir / "figures").glob("*.svg"))
    _check(len(tables) == 12, f"Expected 12 CSV tables, got {len(tables)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}+{len(svgs)}")
    _check((res_dir / "CONN01B_knowledge_graph.graphml").is_file(), "Missing CONN01B_knowledge_graph.graphml")
    claims_p = res_dir / "CONN01B_enter_connections_claims.jsonl"
    _check(claims_p.is_file(), "Missing CONN01B_enter_connections_claims.jsonl")
    lines = [json.loads(l) for l in claims_p.read_text(encoding="utf-8").strip().splitlines()]
    _check(len(lines) == 8, f"Expected 8 KIS-1.1 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "CONN01B" and c.get("predicate") for c in lines), "Claims missing ENTER-KIS 1.1 fields")


def test_conn01b_grader_v276_and_drift_86() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_1737.csv")
    _check(len(df_s) == 1737, f"Expected 1737 studies, got {len(df_s)}")
    c1b = df_s[df_s["suite"] == "CONN01B"]
    _check(len(c1b) == 9, f"Expected 9 CONN01B graded studies, got {len(c1b)}")
    _check((c1b["rigor_tier"] == "S1_GOLD").all(), "All 9 CONN01B studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 86, f"Expected 86 drift records, got {len(items)}")
    d86 = [x for x in items if x.get("issue_id") == "DRIFT-86"]
    _check(len(d86) == 1 and d86[0].get("severity") == "RESOLVED", "DRIFT-86 missing or not RESOLVED")


def test_conn01b_readme_and_connections_integration() -> None:
    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 92.0.0" in rm, "README.md YAML version != 92.0.0")
    _check("total_studies: 1737" in rm, "README.md YAML total_studies != 1737")
    _check("total_suites: 83" in rm, "README.md YAML total_suites != 83")
    _check("## Suite `CONN01B`" in rm, "README.md missing Suite CONN01B section")
    _check("www.google.com/search?q=" not in rm, "Google Search redirect URL left in README.md")
    prov = _load_strict_json(REPO_ROOT / Path("connections/knowledge/provenance.json"))
    _check(prov["counts"]["studies"] == 1737 and prov["counts"]["suites"] == 83, "Connections snapshot counts mismatch")
