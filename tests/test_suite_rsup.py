"""Dual-mode (python3 & python3 -O) verification suite for Suite rSup (rSup_ALL_R2, v2.0.0, enter-conjectures v118.0.0).

Zero bare asserts: all checks use explicit RuntimeError guards via _check().
"""

from __future__ import annotations

import ast
import hashlib
import json
import sqlite3
import subprocess
import sys
from pathlib import Path

import networkx as nx
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "rSup"
SRC_PKG = REPO_ROOT / "src" / "suite_rsup"
WRAPPER_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_rsup"

EXPECTED_STUDIES = [f"rSup{i:03d}" for i in range(1, 49)]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_rsup_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "124.0.0", f"Expected repo v118.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.108.0", f"Expected grader v2.102.0, got {grader_version}")
    _check("rSup" in enter_conjectures.__suites__, "rSup missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 107, f"Expected 102 suites, got {len(enter_conjectures.__suites__)}")


def test_rsup_master_ledger_48_s1_gold_strict_rfc8259() -> None:
    ledger = _load_strict_json(RESULTS / "rsup_all_r2_master_ledger.json")
    gov = ledger["governance"]
    _check(gov["s1_gold_studies_count"] == 48 and gov["s2_remaining_count"] == 0, "Expected 48 S1_GOLD / 0 S2")
    ids = [s["study_id"] for s in ledger["studies"]]
    _check(ids == EXPECTED_STUDIES, f"Expected rSup001-rSup048, got {len(ids)}")


def test_rsup_tri_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_rSup.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    m3 = _load_strict_json(RESULTS / "ENTER_SHA256_MANIFEST.json")
    _check(m1 == m2 == m3, "Manifest aliases differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(
        m1["sha256_by_path"] == m1["sha256"] == m1["checksums"] == m1["hashes"],
        "Tri-schema checksum maps are not identical",
    )
    _check(m1["file_count"] == 46 and len(m1["files"]) == 46, f"Expected 46 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_rsup_packages_notebook_ast_portability_and_cli() -> None:
    pkg_files = sorted(SRC_PKG.glob("*.py"))
    _check(len(pkg_files) == 4, f"Expected 4 modules in src/suite_rsup, got {len(pkg_files)}")
    wrap_files = sorted(WRAPPER_DIR.glob("*.py"))
    _check(len(wrap_files) >= 1, "Missing wrapper package src/enter_conjectures/suite_rsup")

    forbidden = ["/working_dir/", "/tmp/", "/content/", "drive/MyDrive"]
    for pf in pkg_files + wrap_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        compile(tree, filename=str(pf), mode="exec")
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "rSup001_rSup048_EnterGenomics_Unified_R2_Suite.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in rSup001_rSup048_EnterGenomics_Unified_R2_Suite.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "rSup_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"rSup_run_suite.py failed: {res.stderr}")
    _check("Verified 48 studies (48 S1_GOLD), 145 KG nodes / 651 edges, and 46 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_rsup_tables_figures_kg_claims_and_docs() -> None:
    csvs = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    _check(len(csvs) == 32, f"Expected 32 CSV tables, got {len(csvs)}")
    _check(len(pngs) == 10, f"Expected 10 PNG figures, got {len(pngs)}")

    G = nx.read_graphml(RESULTS / "enter_rsup_48studies_r2_kg.graphml")
    _check(G.number_of_nodes() == 145 and G.number_of_edges() == 651, f"KG expected 145N/651E, got {G.number_of_nodes()}N/{G.number_of_edges()}E")

    conn = sqlite3.connect(RESULTS / "enter_rsup_48studies_r2_kg.sqlite")
    n_st = int(conn.execute("SELECT COUNT(*) FROM studies").fetchone()[0])
    conn.close()
    _check(n_st == 48, f"Expected 48 studies in SQLite KG, got {n_st}")

    claims_p = RESULTS / "rSup_ALL_R2_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 48, f"Expected 48 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "rSup" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")

    _check((REPO_ROOT / "docs" / "Suite_rSup_Master_Summary.md").is_file(), "Missing Suite_rSup_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_rSup_v111.md").is_file(), "Missing AUDIT_rSup_v111.md")


def test_rsup_grader_v295_drift105_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_3064.csv")
    _check(len(df_s) == 3064, f"Expected 2527 studies, got {len(df_s)}")
    rs = df_s[df_s["suite"] == "rSup"]
    _check(len(rs) == 48, f"Expected 48 rSup graded studies, got {len(rs)}")
    _check((rs["rigor_tier"] == "S1_GOLD").all(), "All 48 rSup studies must be S1_GOLD")

    df_f = pd.read_csv(REPO_ROOT / "results" / "grader" / "finding_grades_all_3064_studies.csv")
    rsf = df_f[df_f["suite"] == "rSup"]
    tier_counts = rsf["finding_tier"].value_counts().to_dict()
    _check(tier_counts == {"A+": 48}, f"Expected rSup 48 A+, got {tier_counts}")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 118, f"Expected 109 drift records, got {len(items)}")
    d105 = [x for x in items if x.get("issue_id") == "DRIFT-107"]
    _check(len(d105) == 1 and d105[0].get("severity") == "RESOLVED", "DRIFT-107 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 124.0.0" in rm, "README.md YAML version != 116.0.0")
    _check("total_studies: 3064" in rm, "README.md YAML total_studies != 2527")
    _check("total_suites: 107" in rm, "README.md YAML total_suites != 102")
    _check("## Suite `rSup`" in rm, "README.md missing Suite rSup section")

    lock = _load_strict_json(REPO_ROOT / "integration" / "enter_ec.lock.json")
    _check(lock.get("enter_conjectures_version") == "124.0.0", "Lockfile version != 116.0.0")
    _check(lock.get("total_studies") == 3064 and lock.get("total_suites") == 107, "Lockfile counts mismatch")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 3064 and prov["counts"]["suites"] == 107, "Connections snapshot counts mismatch")
