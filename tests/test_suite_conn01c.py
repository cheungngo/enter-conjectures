"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN01C-R1 (v1.0.0, enter-conjectures v101.0.0).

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
RESULTS = REPO_ROOT / "results" / "CONN01C"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn01c"

EXPECTED_STUDIES = [f"CONN01Cv{s}" for s in ["0", "A", "B", "C", "D", "E", "F", "G", "H"]]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_conn01c_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "122.0.0", f"Expected repo v101.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.106.0", f"Expected grader v2.85.0, got {grader_version}")
    _check("CONN01C" in enter_conjectures.__suites__, "CONN01C missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 107, f"Expected 91 suites, got {len(enter_conjectures.__suites__)}")


def test_conn01c_all_9_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")


def test_conn01c_dual_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_CONN01C.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN01C.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["hashes"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 41, f"Expected 41 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_conn01c_empirical_anchors_governance_firewall_faers() -> None:
    v0 = _load_strict_json(RESULTS / "studies" / "CONN01Cv0.json")
    vC = _load_strict_json(RESULTS / "studies" / "CONN01CvC.json")
    vD = _load_strict_json(RESULTS / "studies" / "CONN01CvD.json")
    vG = _load_strict_json(RESULTS / "studies" / "CONN01CvG.json")

    _check(v0["n_gtex_v8_mapped"] == 42, "Registry must map 42/42 genes")
    _check(v0["sasp_vs_proliferation_overlap"] == 0, "SASP and proliferation panels must be disjoint")
    _check("bot_MISS[" in vC["gse113957_fibroblasts"]["srl_compartment_status"], "SRL fibroblast must be bot_MISS")

    _check(vD["n_prior_sensitive"] == 2, f"Expected 2 prior-sensitive pairs, got {vD['n_prior_sensitive']}")
    _check(vD["n_robust_coloc"] == 1, f"Expected 1 robust coloc pair, got {vD['n_robust_coloc']}")
    for r in vD["pair_results"]:
        if r.get("firewall_status") == "DOWNGRADED_PRIOR_SENSITIVE":
            _check(r["delta_pp_h4"] > 0.25, "Downgraded pair must have delta_pp_h4 > 0.25")

    by_drug = {d["drug"]: d for d in vG["drug_safety_audit"]}
    _check("bot_MISS[" in str(by_drug["ZEGOCRACTIN"]["faers_status"]), "Zegocractin FAERS must be bot_MISS")
    _check(by_drug["DASATINIB"]["faers_true_ps_sampled"] > 50, "Dasatinib must have live True-PS hits")
    _check(by_drug["NAVITOCLAX"]["faers_true_ps_sampled"] > 50, "Navitoclax must have live True-PS hits")
    _check(by_drug["QUERCETIN"]["bystander_inflation_ratio"] > 50.0, "Quercetin bystander inflation must exceed 50x")


def test_conn01c_package_notebook_ast_portability_and_cli() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn01c, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "Programme_CONN01C_9Studies.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in Programme_CONN01C_9Studies.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN01C_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN01C_run_suite.py failed: {res.stderr}")
    _check("Verified 9 studies and 41 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn01c_tables_figures_kg_claims_and_docs() -> None:
    tables = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    svgs = list((RESULTS / "figures").glob("*.svg"))
    _check(len(tables) == 5, f"Expected 5 CSV tables, got {len(tables)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}+{len(svgs)}")
    G = nx.read_graphml(RESULTS / "CONN01C_Senescence_SOCE_KG.graphml")
    _check(G.number_of_nodes() >= 10 and G.number_of_edges() >= 10, "KG must have >=10 nodes and edges")

    claims_p = RESULTS / "CONN01C_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 8, f"Expected 8 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "CONN01C" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")
    _check((REPO_ROOT / "docs" / "Suite_CONN01C_Master_Summary.md").is_file(), "Missing Suite_CONN01C_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN01C_v101.md").is_file(), "Missing AUDIT_CONN01C_v101.md")


def test_conn01c_grader_v285_drift95_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2752.csv")
    _check(len(df_s) == 2752, f"Expected 1915 studies, got {len(df_s)}")
    c1c = df_s[df_s["suite"] == "CONN01C"]
    _check(len(c1c) == 9, f"Expected 9 CONN01C graded studies, got {len(c1c)}")
    _check((c1c["rigor_tier"] == "S1_GOLD").all(), "All 9 CONN01C studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 116, f"Expected 95 drift records, got {len(items)}")
    d95 = [x for x in items if x.get("issue_id") == "DRIFT-95"]
    _check(len(d95) == 1 and d95[0].get("severity") == "RESOLVED", "DRIFT-95 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 122.0.0" in rm, "README.md YAML version != 101.0.0")
    _check("total_studies: 2752" in rm, "README.md YAML total_studies != 1915")
    _check("total_suites: 107" in rm, "README.md YAML total_suites != 91")
    _check("## Suite `CONN01C`" in rm, "README.md missing Suite CONN01C section")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2752 and prov["counts"]["suites"] == 107, "Connections snapshot counts mismatch")
