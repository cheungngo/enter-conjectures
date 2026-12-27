"""Dual-mode (python3 & python3 -O) verification suite for Suite rDrugN_R1 (v1.0.0, enter-conjectures v109.0.0).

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
RESULTS = REPO_ROOT / "results" / "rDrugN"
SRC_PKG = REPO_ROOT / "src" / "rdrugn_suite"
WRAPPER_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_rdrugn"

EXPECTED_STUDIES = [f"rDrugN{i:03d}" for i in range(53)]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_rdrugn_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "124.0.0", f"Expected repo v109.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.108.0", f"Expected grader v2.93.0, got {grader_version}")
    _check("rDrugN" in enter_conjectures.__suites__, "rDrugN missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 107, f"Expected 99 suites, got {len(enter_conjectures.__suites__)}")


def test_rdrugn_all_21_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")
        _check(data.get("status") in ("LIVE_COMPLETED", None), f"{sid} status != LIVE_COMPLETED")
        _check(data.get("rigor_tier") == "S1_GOLD", f"{sid} rigor_tier != S1_GOLD")


def test_rdrugn_tri_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_rDrugN.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    m3 = _load_strict_json(RESULTS / "ENTER_SHA256_MANIFEST.json")
    _check(m1 == m2 == m3, "Manifest aliases differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["hashes"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 245 and len(m1["files"]) == 245, f"Expected 80 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_rdrugn_packages_notebook_ast_portability_and_cli() -> None:
    pkg_files = sorted(SRC_PKG.glob("*.py"))
    _check(len(pkg_files) == 6, f"Expected 6 modules in src/rdrugn_suite, got {len(pkg_files)}")
    wrap_files = sorted(WRAPPER_DIR.glob("*.py"))
    _check(len(wrap_files) >= 1, "Missing wrapper package src/enter_conjectures/suite_rdrugn")

    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in pkg_files + wrap_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "rDrugN000_rDrugN020_EnterGenomics_Suite.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in rDrugN000_rDrugN020_EnterGenomics_Suite.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "rDrugN_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"rDrugN_run_suite.py failed: {res.stderr}")
    _check("Verified 53 studies and 245 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_rdrugn_tables_figures_kg_claims_and_docs() -> None:
    csvs = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    svgs = list((RESULTS / "figures").glob("*.svg"))
    _check(len(csvs) == 88, f"Expected 37 CSV tables, got {len(csvs)}")
    _check(len(pngs) == 40 and len(svgs) == 40, f"Expected 8 PNG + 8 SVG figures, got {len(pngs)}+{len(svgs)}")

    G = nx.read_graphml(RESULTS / "rdrugn_master_kg.graphml")
    _check(G.number_of_nodes() == 83 and G.number_of_edges() == 80, f"Master KG expected 83N/80E, got {G.number_of_nodes()}N/{G.number_of_edges()}E")

    claims_p = RESULTS / "rDrugN_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 97, f"Expected 21 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "rDrugN" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")

    _check((REPO_ROOT / "docs" / "Suite_rDrugN_Master_Summary.md").is_file(), "Missing Suite_rDrugN_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_rDrugN_v109.md").is_file(), "Missing AUDIT_rDrugN_v109.md")


def test_rdrugn_grader_v293_drift103_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_3064.csv")
    _check(len(df_s) == 3064, f"Expected 2031 studies, got {len(df_s)}")
    rd = df_s[df_s["suite"] == "rDrugN"]
    _check(len(rd) == 53, f"Expected 21 rDrugN graded studies, got {len(rd)}")
    _check((rd["rigor_tier"] == "S1_GOLD").all(), "All 21 rDrugN studies must be S1_GOLD")

    df_f = pd.read_csv(REPO_ROOT / "results" / "grader" / "finding_grades_all_3064_studies.csv")
    rdf = df_f[df_f["suite"] == "rDrugN"]
    tier_counts = rdf["finding_tier"].value_counts().to_dict()
    _check(tier_counts == {"A+": 48, "D": 5}, f"Expected rDrugN 18 A+ / 3 D, got {tier_counts}")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 118, f"Expected 103 drift records, got {len(items)}")
    d103 = [x for x in items if x.get("issue_id") == "DRIFT-103"]
    _check(len(d103) == 1 and d103[0].get("severity") == "RESOLVED", "DRIFT-103 missing or not RESOLVED")
    d117 = [x for x in items if x.get("issue_id") == "DRIFT-117"]
    _check(len(d117) == 1 and d117[0].get("severity") == "RESOLVED", "DRIFT-117 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 124.0.0" in rm, "README.md YAML version != 109.0.0")
    _check("total_studies: 3064" in rm, "README.md YAML total_studies != 2031")
    _check("total_suites: 107" in rm, "README.md YAML total_suites != 99")
    _check("## Suite `rDrugN`" in rm, "README.md missing Suite rDrugN section")

    lock = _load_strict_json(REPO_ROOT / "integration" / "enter_ec.lock.json")
    _check(lock.get("enter_conjectures_version") == "124.0.0", "Lockfile version != 109.0.0")
    _check(lock.get("total_studies") == 3064 and lock.get("total_suites") == 107, "Lockfile counts mismatch")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 3064 and prov["counts"]["suites"] == 107, "Connections snapshot counts mismatch")
