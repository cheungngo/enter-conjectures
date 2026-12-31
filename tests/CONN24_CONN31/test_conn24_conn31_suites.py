"""End-to-end -O-safe verification suite for Suites CONN24-CONN31 (v149.0.0, DRIFT-131)."""
from __future__ import annotations

import ast
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader

REPO = Path(__file__).resolve().parents[2]
RES_DIR = REPO / "results" / "CONN24_CONN31"
SRC_DIR = REPO / "src" / "suite_conn24_conn31"
NB_PATH = REPO / "notebooks" / "Programme_CONN24_CONN31_56Studies.ipynb"
SUITES_24_31 = {f"CONN{i}" for i in range(24, 32)}


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_conn24_31_repo_and_grader_versions() -> None:
    _check(enter_conjectures.__version__ == "157.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.141.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.141.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    for s in SUITES_24_31:
        _check(s in enter_conjectures.__suites__, f"{s} missing from __suites__")


def test_conn24_31_zero_path_leaks_and_zero_bare_asserts() -> None:
    for pyf in [
        SRC_DIR / "__init__.py",
        SRC_DIR / "stage1_fetch_conn24_31.py",
        SRC_DIR / "run_conn24_to_conn31.py",
        Path(__file__),
    ]:
        txt = pyf.read_text(encoding="utf-8")
        if pyf != Path(__file__):
            for bad in ("/tmp/", "/working_dir/", "/content/"):
                _check(bad not in txt, f"Path leak {bad} in {pyf}")
        bare = [n for n in ast.walk(ast.parse(txt)) if isinstance(n, ast.Assert)]
        _check(len(bare) == 0, f"Bare assert found in {pyf}: {len(bare)}")

    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    for ci, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") == "code":
            code = "".join(cell.get("source", []))
            for bad in ("/tmp/", "/working_dir/", "/content/"):
                _check(bad not in code, f"Path leak {bad} in notebook cell {ci}")


def test_conn24_31_merkle_manifest_sqlite_and_56_studies() -> None:
    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "CONN24_CONN31_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES_DIR / mn).read_text(encoding="utf-8"))
        _check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", f"Bad manifest schema in {mn}")
        _check(m["file_count"] == len(m["files"]) and m["file_count"] >= 76, f"Unexpected file_count in {mn}")
        roots.add(m["merkle_root_sha256"])
        for entry in m["files"]:
            fp = RES_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA256 mismatch on {entry['path']}")
    _check(len(roots) == 1, f"Quad-aliased manifest roots diverged: {roots}")

    ledger = json.loads((RES_DIR / "CONN24_CONN31_MASTER_LEDGER.json").read_text(encoding="utf-8"))
    _check(len(ledger["studies"]) == 56, f"Expected 56 studies, got {len(ledger['studies'])}")
    for st in ledger["studies"]:
        sp = RES_DIR / "studies" / f"{st['study_id']}.json"
        _check(sp.is_file(), f"Missing study file {st['study_id']}")

    # Verify SQLite literature witnesses and Cytoscape KG
    conn = sqlite3.connect(str(RES_DIR / "conn31_literature_witnesses.sqlite"))
    try:
        tables = [r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
        _check(len(tables) >= 1, "conn31_literature_witnesses.sqlite has no tables")
    finally:
        conn.close()
    kg = json.loads((RES_DIR / "CONN24_CONN31_CYTOSCAPE_KG.json").read_text(encoding="utf-8"))
    _check("elements" in kg or "nodes" in kg, "Cytoscape KG missing elements/nodes")


def test_conn24_31_grader_and_drift131_decoupled_tiers() -> None:
    sg = json.loads((REPO / "results" / "grader" / "study_grades_10743.json").read_text(encoding="utf-8"))["studies"]
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_10743_studies.json").read_text(encoding="utf-8"))["findings"]
    dr = json.loads((REPO / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]

    _check(len(sg) == 10743, f"Expected 10743 graded studies, got {len(sg)}")
    _check(len(fg) == 10743, f"Expected 10743 graded findings, got {len(fg)}")
    _check(len(dr) == 153, f"Expected 131 drift issues, got {len(dr)}")
    _check(any(x["issue_id"] == "DRIFT-131" for x in dr), "DRIFT-131 missing from legacy_drift_audit.json")

    s24 = [r for r in sg if r["suite"] in SUITES_24_31]
    f24 = [r for r in fg if r["suite"] in SUITES_24_31]
    _check(len(s24) == 56, f"Expected 56 CONN24-31 graded studies, got {len(s24)}")
    _check(dict(Counter(r["rigor_tier"] for r in s24)) == {"S1_GOLD": 50, "S5_STAGED_ONLY": 6}, "Unexpected CONN24-31 rigor split")
    _check(dict(Counter(r["finding_tier"] for r in f24)) == {"A+": 31, "A": 16, "B": 3, "M": 6}, "Unexpected CONN24-31 finding tier split")


def test_conn24_31_readme_and_connections_anchors() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in ["version: 157.0.0", "total_studies: 10743", "total_suites: 158", "## Suite `CONN24`–`CONN31`"]:
        _check(anchor in readme, f"README missing anchor: {anchor}")
    kis = json.loads((REPO / "connections" / "knowledge" / "kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("total_rules") == 30, f"KIS validation not 30/30: {kis}")
