"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN02C-R1 (v1.0.0, enter-conjectures v106.0.0).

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
RESULTS = REPO_ROOT / "results" / "CONN02C"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn02c"

EXPECTED_STUDIES = [f"CONN02Cv{s}" for s in ["0", "A", "B", "C", "D", "E", "F", "G", "H"]]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_conn02c_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "116.0.0", f"Expected repo v106.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.100.0", f"Expected grader v2.90.0, got {grader_version}")
    _check("CONN02C" in enter_conjectures.__suites__, "CONN02C missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 104, f"Expected 96 suites, got {len(enter_conjectures.__suites__)}")


def test_conn02c_all_9_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")


def test_conn02c_dual_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_CONN02C.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN02C.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["hashes"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 43, f"Expected 43 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_conn02c_empirical_anchors_snrna_bridge001_closure_faers() -> None:
    v0 = _load_strict_json(RESULTS / "studies" / "CONN02Cv0.json")
    vA = _load_strict_json(RESULTS / "studies" / "CONN02CvA.json")
    vC = _load_strict_json(RESULTS / "studies" / "CONN02CvC.json")
    vD = _load_strict_json(RESULTS / "studies" / "CONN02CvD.json")
    vE = _load_strict_json(RESULTS / "studies" / "CONN02CvE.json")
    vG = _load_strict_json(RESULTS / "studies" / "CONN02CvG.json")

    _check(v0["n_gtex_v8_mapped"] == 40 and v0["n_bot_miss"] == 0, "Registry must map 40/40 genes")
    _check(vA["n_nuclei"] == 17799, "GSE118257 must analyze 17,799 nuclei")
    _check(vC["n_nuclei"] == 61472, "GSE174367 must analyze 61,472 nuclei")
    _check(vD["n_robust_coloc"] >= 3, f"Expected >=3 robust BRIDGE-001 sQTL coloc pairs, got {vD['n_robust_coloc']}")
    _check(vD["n_prior_sensitive"] >= 1, "Expected >=1 prior-sensitive MAPT pair")
    _check(vE["n_hypotheses_closed"] == 2 and vE["verdict"] == "PASS_CLOSED", "HYP-EC-0023 & 0029 must be closed")

    by_d = {d["drug"]: d for d in vG["drug_safety_audit"]}
    for pre in ("LUSVERTIKIMAB", "GSK2618960", "FREXALIMAB"):
        _check("bot_MISS[" in str(by_d[pre]["faers_status"]), f"{pre} must be bot_MISS in FAERS")
    _check(by_d["ISCALIMAB"]["faers_true_ps_sampled"] == 100, "Iscalimab must have 100/100 True-PS")
    _check(by_d["OCRELIZUMAB"]["faers_true_ps_sampled"] >= 80, "Ocrelizumab must have live True-PS")


def test_conn02c_package_notebook_ast_portability_and_cli() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn02c, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "Programme_CONN02C_9Studies.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in Programme_CONN02C_9Studies.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN02C_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN02C_run_suite.py failed: {res.stderr}")
    _check("Verified 9 studies and 43 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn02c_tables_figures_kg_claims_and_docs() -> None:
    tables = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    svgs = list((RESULTS / "figures").glob("*.svg"))
    _check(len(tables) == 7, f"Expected 7 CSV tables, got {len(tables)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}+{len(svgs)}")
    G = nx.read_graphml(RESULTS / "CONN02C_Neuroimmune_Splicing_KG.graphml")
    _check(G.number_of_nodes() >= 10 and G.number_of_edges() >= 10, "KG must have >=10 nodes and edges")

    claims_p = RESULTS / "CONN02C_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 8, f"Expected 8 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "CONN02C" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")
    _check((REPO_ROOT / "docs" / "Suite_CONN02C_Master_Summary.md").is_file(), "Missing Suite_CONN02C_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN02C_v102.md").is_file(), "Missing AUDIT_CONN02C_v102.md")


def test_conn02c_grader_v286_drift96_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2306.csv")
    _check(len(df_s) == 2306, f"Expected 1960 studies, got {len(df_s)}")
    c2c = df_s[df_s["suite"] == "CONN02C"]
    _check(len(c2c) == 9, f"Expected 9 CONN02C graded studies, got {len(c2c)}")
    _check((c2c["rigor_tier"] == "S1_GOLD").all(), "All 9 CONN02C studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 110, f"Expected 100 drift records, got {len(items)}")
    d96 = [x for x in items if x.get("issue_id") == "DRIFT-96"]
    _check(len(d96) == 1 and d96[0].get("severity") == "RESOLVED", "DRIFT-96 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 116.0.0" in rm, "README.md YAML version != 106.0.0")
    _check("total_studies: 2306" in rm, "README.md YAML total_studies != 1960")
    _check("total_suites: 104" in rm, "README.md YAML total_suites != 96")
    _check("## Suite `CONN02C`" in rm, "README.md missing Suite CONN02C section")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2306 and prov["counts"]["suites"] == 104, "Connections snapshot counts mismatch")
