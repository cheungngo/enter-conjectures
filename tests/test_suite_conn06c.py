"""Dual-mode (python3 & python3 -O) verification suite for Capstone Suite CONN06C-R1 (v1.0.0, enter-conjectures v106.0.0).

Zero bare asserts: all checks use explicit RuntimeError guards via _check().
"""

from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import networkx as nx
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "CONN06C"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn06c"

EXPECTED_STUDIES = [f"CONN06Cv{s}" for s in ["0", "A", "B", "C", "D", "E", "F", "G", "H"]]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_conn06c_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "116.0.0", f"Expected repo v106.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.100.0", f"Expected grader v2.90.0, got {grader_version}")
    _check("CONN06C" in enter_conjectures.__suites__, "CONN06C missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 104, f"Expected 96 suites, got {len(enter_conjectures.__suites__)}")


def test_conn06c_all_9_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")


def test_conn06c_dual_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_CONN06C.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN06C.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["hashes"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 45, f"Expected 45 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_conn06c_empirical_anchors_161study_capstone() -> None:
    v0 = _load_strict_json(RESULTS / "studies" / "CONN06Cv0.json")
    vA = _load_strict_json(RESULTS / "studies" / "CONN06CvA.json")
    vB = _load_strict_json(RESULTS / "studies" / "CONN06CvB.json")
    vC = _load_strict_json(RESULTS / "studies" / "CONN06CvC.json")
    vD = _load_strict_json(RESULTS / "studies" / "CONN06CvD.json")
    vE = _load_strict_json(RESULTS / "studies" / "CONN06CvE.json")
    vF = _load_strict_json(RESULTS / "studies" / "CONN06CvF.json")
    vG = _load_strict_json(RESULTS / "studies" / "CONN06CvG.json")
    vH = _load_strict_json(RESULTS / "studies" / "CONN06CvH.json")

    _check(v0["n_prior_suites_locked"] == 17 and v0["n_total_programme_studies_with_conn06c"] == 161, "17 prior archives / 161 studies lock mismatch")
    _check(vA["n_wave3_connections_evaluated"] == 76 and vA["delta_auroc_v2_minus_v1"] > 0.50, "Out-of-time v2.0 AUROC gain mismatch")
    _check(vB["n_studies_audited"] == 161 and vB["n_studies_with_afr_ld_decay_loci"] == 58, "161-study firewall audit mismatch")
    _check(vC["n_hypotheses_audited"] == 53 and vC["n_bridges_audited"] == 20 and vC["coverage_pct"] == 100.0, "53 hypotheses / 20 bridges closure mismatch")
    _check(vD["n_connections"] == 393 and vD["verdict"] == "VERIFIED_V3_SUPERIOR_NESTED_CV", "v3.0 5-fold CV audit mismatch")
    _check(vE["n_unique_drugs_audited"] == 50 and vE["total_true_ps_reports_audited"] == 859600 and vE["zero_missing_as_zero_violations"] is True, "FAERS meta-audit mismatch")
    _check(vF["n_targets"] == 16 and vF["n_tier1"] == 7, "16-target trial matrix mismatch")
    _check(vG["n_total_pr_records"] == 88 and vG["schema_rfc8259_valid"] is True, "v3.0 PR export count mismatch")
    _check(vH["total_programme_suites"] == 18 and vH["total_programme_studies"] == 161 and vH["master_kg_nodes"] == 508, "Capstone synthesis mismatch")


def test_conn06c_package_notebook_ast_portability_and_cli() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) == 3, f"Expected 3 modules in suite_conn06c, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "Programme_CONN06C_9Studies.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in Programme_CONN06C_9Studies.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN06C_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN06C_run_suite.py failed: {res.stderr}")
    _check("Verified 9 studies and 45 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn06c_tables_figures_kg_claims_pr_and_docs() -> None:
    tables = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    svgs = list((RESULTS / "figures").glob("*.svg"))
    _check(len(tables) == 8, f"Expected 8 CSV tables, got {len(tables)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}+{len(svgs)}")
    G = nx.read_graphml(RESULTS / "CONN06C_Unified_161Study_Programme_Master_KG.graphml")
    _check(G.number_of_nodes() == 508 and G.number_of_edges() == 490, f"Master KG expected 508N/490E, got {G.number_of_nodes()}N/{G.number_of_edges()}E")

    claims_p = RESULTS / "CONN06C_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 7, f"Expected 7 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "CONN06C" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")

    pr_p = RESULTS / "CONN06CvG_enter_conjectures_v3_PR_export.jsonl"
    pr_lines = [json.loads(ln) for ln in pr_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(pr_lines) == 88, f"Expected 88 PR export records, got {len(pr_lines)}")

    _check((REPO_ROOT / "docs" / "Suite_CONN06C_Master_Summary.md").is_file(), "Missing Suite_CONN06C_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN06C_v106.md").is_file(), "Missing AUDIT_CONN06C_v106.md")


def test_conn06c_grader_v290_drift100_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2306.csv")
    _check(len(df_s) == 2306, f"Expected 1960 studies, got {len(df_s)}")
    c6c = df_s[df_s["suite"] == "CONN06C"]
    _check(len(c6c) == 9, f"Expected 9 CONN06C graded studies, got {len(c6c)}")
    _check((c6c["rigor_tier"] == "S1_GOLD").all(), "All 9 CONN06C studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 110, f"Expected 100 drift records, got {len(items)}")
    d100 = [x for x in items if x.get("issue_id") == "DRIFT-100"]
    _check(len(d100) == 1 and d100[0].get("severity") == "RESOLVED", "DRIFT-100 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 116.0.0" in rm, "README.md YAML version != 106.0.0")
    _check("total_studies: 2306" in rm, "README.md YAML total_studies != 1960")
    _check("total_suites: 104" in rm, "README.md YAML total_suites != 96")
    _check("## Suite `CONN06C`" in rm, "README.md missing Suite CONN06C section")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2306 and prov["counts"]["suites"] == 104, "Connections snapshot counts mismatch")
