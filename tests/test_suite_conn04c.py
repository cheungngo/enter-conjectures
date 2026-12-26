"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN04C-R1 (v1.0.0, enter-conjectures v106.0.0).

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
RESULTS = REPO_ROOT / "results" / "CONN04C"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn04c"

EXPECTED_STUDIES = [f"CONN04Cv{s}" for s in ["0", "A", "B", "C", "D", "E", "F", "G", "H"]]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_conn04c_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "116.0.0", f"Expected repo v106.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.100.0", f"Expected grader v2.90.0, got {grader_version}")
    _check("CONN04C" in enter_conjectures.__suites__, "CONN04C missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 104, f"Expected 96 suites, got {len(enter_conjectures.__suites__)}")


def test_conn04c_all_9_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")


def test_conn04c_dual_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_CONN04C.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN04C.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["hashes"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 42, f"Expected 42 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_conn04c_empirical_anchors_oas_rtcb_ld_closure_faers() -> None:
    v0 = _load_strict_json(RESULTS / "studies" / "CONN04Cv0.json")
    vA = _load_strict_json(RESULTS / "studies" / "CONN04CvA.json")
    vB = _load_strict_json(RESULTS / "studies" / "CONN04CvB.json")
    vC = _load_strict_json(RESULTS / "studies" / "CONN04CvC.json")
    vD = _load_strict_json(RESULTS / "studies" / "CONN04CvD.json")
    vE = _load_strict_json(RESULTS / "studies" / "CONN04CvE.json")
    vF = _load_strict_json(RESULTS / "studies" / "CONN04CvF.json")
    vG = _load_strict_json(RESULTS / "studies" / "CONN04CvG.json")

    _check(v0["n_gtex_v8_mapped"] == 40 and v0["n_bot_miss"] == 0, "Registry must map 40/40 genes with 0 bot_MISS")
    _check(v0["mitocarta3_oxphos_genes"] == 169, "MitoCarta 3.0 OXPHOS lock must contain 169 genes")
    _check(vA["n_samples"] == 537 and vA["oas_vs_rtcb_adj"]["rho"] > 0.15, "GSE37250 OAS<->RTCB adj rho must be >0.15")
    _check(vA["steiger_oas_rnasel_vs_rtcb"]["steiger_z"] < -2.0, "Steiger Z must confirm OAS-RTCB > OAS-RNASEL")
    _check(vB["gse127468_oas_vs_rtcb"]["rho"] > 0.50 and vB["gse152075_oas_vs_rtcb"]["rho"] > 0.35, "Cross-virus OAS-RTCB replication mismatch")
    _check(len(vC["cohort_comparisons"]) == 5, "CONN04CvC must compare 5 mitotic/CNS cohorts")
    _check(vD["n_tests"] == 48 and vD["n_fdr_sig_full_adj"] == 33, "CONN04CvD must report 33/48 dual-adj FDR<0.05")
    _check(vE["n_afr_portability_decay_flagged"] == 3, "CONN04CvE must flag 3/5 HIV restriction loci for AFR LD decay")
    _check(set(vF["kis20_6axis_closure"].keys()) == {"HYP-EC-0024", "HYP-EC-0025"}, "CONN04CvF must close HYP-EC-0024 & HYP-EC-0025")
    _check(set(vG["openfda_faers_true_ps"].keys()) == {"MARAVIROC", "OLAPARIB", "PEMBROLIZUMAB", "LENACAPAVIR"}, "CONN04CvG FAERS drugs mismatch")


def test_conn04c_package_notebook_ast_portability_and_cli() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn04c, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "Programme_CONN04C_9Studies.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in Programme_CONN04C_9Studies.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN04C_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN04C_run_suite.py failed: {res.stderr}")
    _check("Verified 9 studies and 42 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn04c_tables_figures_kg_claims_and_docs() -> None:
    tables = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    svgs = list((RESULTS / "figures").glob("*.svg"))
    _check(len(tables) == 6, f"Expected 6 CSV tables, got {len(tables)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}+{len(svgs)}")
    G = nx.read_graphml(RESULTS / "CONN04C_BRIDGE007_HIV_Cancer_KG.graphml")
    _check(G.number_of_nodes() >= 10 and G.number_of_edges() >= 10, "KG must have >=10 nodes and edges")

    claims_p = RESULTS / "CONN04C_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 7, f"Expected 7 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "CONN04C" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")
    _check((REPO_ROOT / "docs" / "Suite_CONN04C_Master_Summary.md").is_file(), "Missing Suite_CONN04C_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN04C_v104.md").is_file(), "Missing AUDIT_CONN04C_v104.md")


def test_conn04c_grader_v288_drift98_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2306.csv")
    _check(len(df_s) == 2306, f"Expected 1960 studies, got {len(df_s)}")
    c4c = df_s[df_s["suite"] == "CONN04C"]
    _check(len(c4c) == 9, f"Expected 9 CONN04C graded studies, got {len(c4c)}")
    _check((c4c["rigor_tier"] == "S1_GOLD").all(), "All 9 CONN04C studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 110, f"Expected 100 drift records, got {len(items)}")
    d98 = [x for x in items if x.get("issue_id") == "DRIFT-98"]
    _check(len(d98) == 1 and d98[0].get("severity") == "RESOLVED", "DRIFT-98 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 116.0.0" in rm, "README.md YAML version != 106.0.0")
    _check("total_studies: 2306" in rm, "README.md YAML total_studies != 1960")
    _check("total_suites: 104" in rm, "README.md YAML total_suites != 96")
    _check("## Suite `CONN04C`" in rm, "README.md missing Suite CONN04C section")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2306 and prov["counts"]["suites"] == 104, "Connections snapshot counts mismatch")
