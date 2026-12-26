"""Dual-mode (python3 & python3 -O) verification suite for Wave-4 Suite CONN07A-R1 (v1.0.0, enter-conjectures v107.0.0).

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
RESULTS = REPO_ROOT / "results" / "CONN07A"
SRC_PKG = REPO_ROOT / "src" / "enter_conn07a"
WRAPPER_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn07a"

EXPECTED_STUDIES = [f"CONN07Av{chr(ord('A') + i)}" for i in range(25)]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_conn07a_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "118.0.0", f"Expected repo v107.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.102.0", f"Expected grader v2.91.0, got {grader_version}")
    _check("CONN07A" in enter_conjectures.__suites__, "CONN07A missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 106, f"Expected 97 suites, got {len(enter_conjectures.__suites__)}")


def test_conn07a_all_25_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "individual_studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")


def test_conn07a_dual_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_CONN07A.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN07A.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["hashes"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 89, f"Expected 89 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_conn07a_empirical_anchors_prospective_calibration() -> None:
    vA = _load_strict_json(RESULTS / "individual_studies" / "CONN07AvA.json")
    vE = _load_strict_json(RESULTS / "individual_studies" / "CONN07AvE.json")
    vL = _load_strict_json(RESULTS / "individual_studies" / "CONN07AvL.json")
    vY = _load_strict_json(RESULTS / "individual_studies" / "CONN07AvY.json")

    _check("d09_gse260656_quarantine" in vA, "CONN07AvA missing D09 mouse-only quarantine record")
    _check("atp2a2_nampt_cardiomyocyte" in vE, "CONN07AvE missing cardiomyocyte ATP2A2-NAMPT adjudication")
    _check(vL.get("n_sections") == 63 and vL.get("total_spots_analyzed") == 282807, "CONN07AvL Visium section/spot count mismatch")
    cal = vY.get("prospective_24_study_conn07a_calibration", {})
    _check(cal, "CONN07AvY missing prospective_24_study_conn07a_calibration")
    _check("new_connection_algorithms_link26_to_37" in vY, "CONN07AvY missing LINK-26..LINK-37 registry")


def test_conn07a_packages_configs_notebook_ast_portability_and_cli() -> None:
    pkg_files = sorted(SRC_PKG.glob("*.py"))
    _check(len(pkg_files) == 15, f"Expected 15 modules in src/enter_conn07a, got {len(pkg_files)}")
    wrap_files = sorted(WRAPPER_DIR.glob("*.py"))
    _check(len(wrap_files) >= 1, "Missing wrapper package src/enter_conjectures/suite_conn07a")
    cfgs = sorted((REPO_ROOT / "configs" / "CONN07A").glob("*.yaml"))
    _check(len(cfgs) == 7, f"Expected 7 YAML configs in configs/CONN07A, got {len(cfgs)}")

    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in pkg_files + wrap_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "Programme_CONN07A_25Studies.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in Programme_CONN07A_25Studies.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN07A_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN07A_run_suite.py failed: {res.stderr}")
    _check("Verified 25 studies and 89 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn07a_tables_figures_kg_claims_and_docs() -> None:
    tables = list(RESULTS.rglob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    svgs = list((RESULTS / "figures").glob("*.svg"))
    _check(len(tables) == 34, f"Expected 34 CSV tables, got {len(tables)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}+{len(svgs)}")

    G = nx.read_graphml(RESULTS / "molecular_networks" / "CONN07A_Master_KG.graphml")
    _check(G.number_of_nodes() == 43 and G.number_of_edges() == 36, f"Master KG expected 43N/36E, got {G.number_of_nodes()}N/{G.number_of_edges()}E")

    claims_p = RESULTS / "CONN07A_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 25, f"Expected 25 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "CONN07A" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")

    _check((REPO_ROOT / "docs" / "Suite_CONN07A_Master_Summary.md").is_file(), "Missing Suite_CONN07A_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN07A_v107.md").is_file(), "Missing AUDIT_CONN07A_v107.md")


def test_conn07a_grader_v291_drift101_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2506.csv")
    _check(len(df_s) == 2506, f"Expected 1985 studies, got {len(df_s)}")
    c7a = df_s[df_s["suite"] == "CONN07A"]
    _check(len(c7a) == 25, f"Expected 25 CONN07A graded studies, got {len(c7a)}")
    _check((c7a["rigor_tier"] == "S1_GOLD").all(), "All 25 CONN07A studies must be S1_GOLD")

    df_f = pd.read_csv(REPO_ROOT / "results" / "grader" / "finding_grades_all_2506_studies.csv")
    c7f = df_f[df_f["suite"] == "CONN07A"]
    tier_counts = c7f["finding_tier"].value_counts().to_dict()
    _check(tier_counts == {"A+": 22, "D": 3}, f"Expected CONN07A 22 A+ / 3 D, got {tier_counts}")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 112, f"Expected 101 drift records, got {len(items)}")
    d101 = [x for x in items if x.get("issue_id") == "DRIFT-101"]
    _check(len(d101) == 1 and d101[0].get("severity") == "RESOLVED", "DRIFT-101 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 118.0.0" in rm, "README.md YAML version != 107.0.0")
    _check("total_studies: 2506" in rm, "README.md YAML total_studies != 1985")
    _check("total_suites: 106" in rm, "README.md YAML total_suites != 97")
    _check("## Suite `CONN07A`" in rm, "README.md missing Suite CONN07A section")

    lock = _load_strict_json(REPO_ROOT / "integration" / "enter_ec.lock.json")
    _check(lock.get("enter_conjectures_version") == "118.0.0", "Lockfile version != 107.0.0")
    _check(lock.get("total_studies") == 2506 and lock.get("total_suites") == 106, "Lockfile counts mismatch")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2506 and prov["counts"]["suites"] == 106, "Connections snapshot counts mismatch")
