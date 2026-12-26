"""Dual-mode (python3 & python3 -O) verification suite for Suite 109F-R2 (v2.0.0, enter-conjectures v110.0.0).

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
RESULTS = REPO_ROOT / "results" / "109F"
SRC_PKG = REPO_ROOT / "src" / "suite_109f"
WRAPPER_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_109f"

EXPECTED_STUDIES = ["109Fv0"] + [f"109Fv{chr(c)}" for c in range(ord("A"), ord("X") + 1)]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_109f_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "119.0.0", f"Expected repo v110.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.103.0", f"Expected grader v2.94.0, got {grader_version}")
    _check("109F" in enter_conjectures.__suites__, "109F missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 106, f"Expected 100 suites, got {len(enter_conjectures.__suites__)}")


def test_109f_all_25_study_jsons_strict_rfc8259() -> None:
    live_n, part_n = 0, 0
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "study_results" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")
        st = data.get("status") or data.get("execution_status")
        if st == "LIVE_COMPLETED":
            live_n += 1
        elif st == "PARTIAL_LIVE_WITH_BOT_MISS":
            part_n += 1
    _check(live_n == 22 and part_n == 3, f"Expected 22 LIVE_COMPLETED + 3 PARTIAL, got {live_n} + {part_n}")


def test_109f_tri_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_109F.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    _check(m1 == m2, "Manifest aliases differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(
        m1["sha256_by_path"] == m1["sha256"] == m1["checksums"] == m1["hashes"],
        "Tri-schema checksum maps are not identical",
    )
    _check(m1["n_files"] == 54 and len(m1["files"]) == 54, f"Expected 54 sealed artifacts, got {m1['n_files']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_109f_packages_notebook_ast_portability_and_cli() -> None:
    pkg_files = sorted(SRC_PKG.glob("*.py"))
    _check(len(pkg_files) == 7, f"Expected 7 modules in src/suite_109f, got {len(pkg_files)}")
    wrap_files = sorted(WRAPPER_DIR.glob("*.py"))
    _check(len(wrap_files) >= 1, "Missing wrapper package src/enter_conjectures/suite_109f")

    forbidden = ["/working_dir/"]
    for pf in pkg_files + wrap_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "Programme_109F_25Studies.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in Programme_109F_25Studies.ipynb")

    log_txt = (RESULTS / "provenance" / "pytest_dual_mode_log.txt").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in log_txt, f"Forbidden path token {tok!r} in pytest_dual_mode_log.txt")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "109F_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"109F_run_suite.py failed: {res.stderr}")
    _check("Verified 25 studies (22 LIVE_COMPLETED + 3 PARTIAL_LIVE_WITH_BOT_MISS) and 54 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_109f_tables_figures_claims_dashboard_and_docs() -> None:
    csvs = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    _check(len(csvs) == 11, f"Expected 11 CSV tables, got {len(csvs)}")
    _check(len(pngs) == 8, f"Expected 8 PNG figures, got {len(pngs)}")
    _check((RESULTS / "109F_Interactive_Dashboard.html").is_file(), "Missing 109F_Interactive_Dashboard.html")

    claims_p = RESULTS / "knowledge_graph" / "109F_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 24, f"Expected 24 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "109F" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")

    _check((REPO_ROOT / "docs" / "Suite_109F_Master_Summary.md").is_file(), "Missing Suite_109F_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_109F_v110.md").is_file(), "Missing AUDIT_109F_v110.md")


def test_109f_grader_v294_drift104_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2526.csv")
    _check(len(df_s) == 2526, f"Expected 2056 studies, got {len(df_s)}")
    s109f = df_s[df_s["suite"] == "109F"]
    _check(len(s109f) == 25, f"Expected 25 109F graded studies, got {len(s109f)}")
    _check((s109f["rigor_tier"] == "S1_GOLD").all(), "All 25 109F studies must be S1_GOLD")

    df_f = pd.read_csv(REPO_ROOT / "results" / "grader" / "finding_grades_all_2526_studies.csv")
    f109f = df_f[df_f["suite"] == "109F"]
    tier_counts = f109f["finding_tier"].value_counts().to_dict()
    _check(tier_counts == {"A+": 23, "D": 2}, f"Expected 109F 23 A+ / 2 D, got {tier_counts}")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 113, f"Expected 104 drift records, got {len(items)}")
    d104 = [x for x in items if x.get("issue_id") == "DRIFT-104"]
    _check(len(d104) == 1 and d104[0].get("severity") == "RESOLVED", "DRIFT-104 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 119.0.0" in rm, "README.md YAML version != 110.0.0")
    _check("total_studies: 2526" in rm, "README.md YAML total_studies != 2056")
    _check("total_suites: 106" in rm, "README.md YAML total_suites != 100")
    _check("## Suite `109F`" in rm, "README.md missing Suite 109F section")

    lock = _load_strict_json(REPO_ROOT / "integration" / "enter_ec.lock.json")
    _check(lock.get("enter_conjectures_version") == "119.0.0", "Lockfile version != 110.0.0")
    _check(lock.get("total_studies") == 2526 and lock.get("total_suites") == 106, "Lockfile counts mismatch")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2526 and prov["counts"]["suites"] == 106, "Connections snapshot counts mismatch")
