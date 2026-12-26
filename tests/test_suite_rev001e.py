"""Dual-mode (python3 & python3 -O) verification suite for Suite REV001E-R1 (v1.0.0, enter-conjectures v108.0.0).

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
RESULTS = REPO_ROOT / "results" / "REV001E"
SRC_PKG = REPO_ROOT / "src" / "suite_rev001e"
WRAPPER_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_rev001e"

EXPECTED_STUDIES = [
    "REV001Ev0", "REV001EvA", "REV001EvB", "REV001EvC",
    "REV001EvD", "REV001EvE", "REV001EvF", "REV001EvG",
    "REV001EvH", "REV001EvI", "REV001EvJ",
    "REV001EvK", "REV001EvL", "REV001EvM", "REV001EvN",
    "REV001EvO", "REV001EvP", "REV001EvQ",
    "REV001EvR", "REV001EvS", "REV001EvT", "REV001EvU",
    "REV001EvV", "REV001EvW", "REV001EvX",
]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_rev001e_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "117.0.0", f"Expected repo v108.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.101.0", f"Expected grader v2.92.0, got {grader_version}")
    _check("REV001E" in enter_conjectures.__suites__, "REV001E missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 105, f"Expected 98 suites, got {len(enter_conjectures.__suites__)}")


def test_rev001e_all_25_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "studies" / f"{sid}_results.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")
        _check("grader_flags" in data and "hypotheses" in data, f"Missing DRIFT-97 grader_flags/hypotheses in {sid}")


def test_rev001e_tri_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_REV001E.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    m3 = _load_strict_json(RESULTS / "ENTER_SHA256_MANIFEST.json")
    _check(m1 == m2 == m3, "Manifest aliases differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["hashes"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 37 and len(m1["files"]) == 37, f"Expected 37 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_rev001e_empirical_anchors_and_30hyp_scorecard() -> None:
    v0 = _load_strict_json(RESULTS / "studies" / "REV001Ev0_results.json")
    vD = _load_strict_json(RESULTS / "studies" / "REV001EvD_results.json")
    vX = _load_strict_json(RESULTS / "studies" / "REV001EvX_results.json")

    _check(v0.get("n_int_degs_adjusted") == 1670, f"Expected 1670 adjusted DEGs, got {v0.get('n_int_degs_adjusted')}")
    _check(vD["hypotheses"]["REV001E-H06"]["supported"] is True, "HYP-EC-0051 closure (H06) must be SUPPORTED")
    _check(vX["n_hypotheses_graded"] == 30 and vX["n_supported"] == 15 and vX["n_falsified"] == 15, "30-hypothesis scorecard mismatch")


def test_rev001e_packages_notebook_ast_portability_and_cli() -> None:
    pkg_files = sorted(SRC_PKG.glob("*.py"))
    _check(len(pkg_files) == 10, f"Expected 10 modules in src/suite_rev001e, got {len(pkg_files)}")
    wrap_files = sorted(WRAPPER_DIR.glob("*.py"))
    _check(len(wrap_files) >= 1, "Missing wrapper package src/enter_conjectures/suite_rev001e")

    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in pkg_files + wrap_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "Programme_REV001E_25Studies.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in Programme_REV001E_25Studies.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "REV001E_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"REV001E_run_suite.py failed: {res.stderr}")
    _check("Verified 25 studies and 37 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_rev001e_atlas_figures_kg_claims_and_docs() -> None:
    csvs = list((RESULTS / "atlas").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    _check(len(csvs) == 3, f"Expected 3 atlas CSVs, got {len(csvs)}")
    _check(len(pngs) == 6, f"Expected 6 300-DPI PNG figures, got {len(pngs)}")

    G = nx.read_graphml(RESULTS / "connections" / "REV001E_subgraph.graphml")
    _check(G.number_of_nodes() == 19 and G.number_of_edges() == 9, f"Subgraph expected 19N/9E, got {G.number_of_nodes()}N/{G.number_of_edges()}E")

    claims_p = RESULTS / "REV001E_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 26, f"Expected 26 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "REV001E" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")

    _check((REPO_ROOT / "docs" / "Suite_REV001E_Master_Summary.md").is_file(), "Missing Suite_REV001E_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_REV001E_v108.md").is_file(), "Missing AUDIT_REV001E_v108.md")


def test_rev001e_grader_v292_drift102_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2406.csv")
    _check(len(df_s) == 2406, f"Expected 2010 studies, got {len(df_s)}")
    r1e = df_s[df_s["suite"] == "REV001E"]
    _check(len(r1e) == 25, f"Expected 25 REV001E graded studies, got {len(r1e)}")
    rigor_counts = r1e["rigor_tier"].value_counts().to_dict()
    _check(rigor_counts == {"S1_GOLD": 15, "S2_HIGH": 9, "S3_STANDARD": 1}, f"Unexpected REV001E rigor split: {rigor_counts}")

    df_f = pd.read_csv(REPO_ROOT / "results" / "grader" / "finding_grades_all_2406_studies.csv")
    r1ef = df_f[df_f["suite"] == "REV001E"]
    tier_counts = r1ef["finding_tier"].value_counts().to_dict()
    _check(tier_counts == {"D": 12, "A+": 7, "C": 4, "A": 1, "B": 1}, f"Unexpected REV001E finding split: {tier_counts}")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 111, f"Expected 102 drift records, got {len(items)}")
    d102 = [x for x in items if x.get("issue_id") == "DRIFT-102"]
    _check(len(d102) == 1 and d102[0].get("severity") == "RESOLVED", "DRIFT-102 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 117.0.0" in rm, "README.md YAML version != 108.0.0")
    _check("total_studies: 2406" in rm, "README.md YAML total_studies != 2010")
    _check("total_suites: 105" in rm, "README.md YAML total_suites != 98")
    _check("## Suite `REV001E`" in rm, "README.md missing Suite REV001E section")

    lock = _load_strict_json(REPO_ROOT / "integration" / "enter_ec.lock.json")
    _check(lock.get("enter_conjectures_version") == "117.0.0", "Lockfile version != 108.0.0")
    _check(lock.get("total_studies") == 2406 and lock.get("total_suites") == 105, "Lockfile counts mismatch")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2406 and prov["counts"]["suites"] == 105, "Connections snapshot counts mismatch")
