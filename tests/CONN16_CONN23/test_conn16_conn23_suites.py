"""End-to-end -O-safe verification suite for Suites CONN16-CONN23 (v149.0.0, DRIFT-129)."""
from __future__ import annotations

import ast
import hashlib
import json
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader

REPO = Path(__file__).resolve().parents[2]
RES_DIR = REPO / "results" / "CONN16_CONN23"
SRC_DIR = REPO / "src" / "suite_conn16_conn23"
NB_PATH = REPO / "notebooks" / "Programme_CONN16_CONN23_56Studies.ipynb"
SUITES_16_23 = {f"CONN{i}" for i in range(16, 24)}


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_conn16_23_repo_and_grader_versions() -> None:
    _check(enter_conjectures.__version__ == "153.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.137.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.137.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 154, f"Expected 132 suites, got {len(enter_conjectures.__suites__)}")
    for s in SUITES_16_23:
        _check(s in enter_conjectures.__suites__, f"{s} missing from __suites__")


def test_conn16_23_zero_path_leaks_and_zero_bare_asserts() -> None:
    for pyf in [
        SRC_DIR / "__init__.py",
        SRC_DIR / "stage1_fetch_conn16_23.py",
        SRC_DIR / "run_conn16_to_conn23.py",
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


def test_conn16_23_merkle_manifest_and_56_studies() -> None:
    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "SHA256_MANIFEST_CONN16_CONN23.json",
        "SHA256_MANIFEST_CONN16_CONN23_R1.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES_DIR / mn).read_text(encoding="utf-8"))
        _check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", f"Bad manifest schema in {mn}")
        _check(m["file_count"] == len(m["files"]) and m["file_count"] >= 70, f"Unexpected file_count in {mn}")
        roots.add(m["merkle_root_sha256"])
        for entry in m["files"]:
            fp = RES_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA256 mismatch on {entry['path']}")
    _check(len(roots) == 1, f"Quad-aliased manifest roots diverged: {roots}")

    ledger = json.loads((RES_DIR / "CONN16_CONN23_MASTER_LEDGER.json").read_text(encoding="utf-8"))
    _check(len(ledger["studies"]) == 56, f"Expected 56 studies, got {len(ledger['studies'])}")
    for st in ledger["studies"]:
        sp = RES_DIR / "studies" / f"{st['study_id']}.json"
        _check(sp.is_file(), f"Missing study file {st['study_id']}")


def test_conn16_23_grader_and_drift129_decoupled_tiers() -> None:
    sg = json.loads((REPO / "results" / "grader" / "study_grades_10062.json").read_text(encoding="utf-8"))["studies"]
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_10062_studies.json").read_text(encoding="utf-8"))["findings"]
    dr = json.loads((REPO / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]

    _check(len(sg) == 10062, f"Expected 10062 graded studies, got {len(sg)}")
    _check(len(fg) == 10062, f"Expected 10062 graded findings, got {len(fg)}")
    _check(len(dr) == 147, f"Expected 129 drift issues, got {len(dr)}")
    _check(any(x["issue_id"] == "DRIFT-129" for x in dr), "DRIFT-129 missing from legacy_drift_audit.json")

    s16 = [r for r in sg if r["suite"] in SUITES_16_23]
    f16 = [r for r in fg if r["suite"] in SUITES_16_23]
    _check(len(s16) == 56, f"Expected 56 CONN16-23 graded studies, got {len(s16)}")
    _check(dict(Counter(r["rigor_tier"] for r in s16)) == {"S1_GOLD": 48, "S4_EXPLORATORY": 8}, "Unexpected CONN16-23 rigor split")
    _check(dict(Counter(r["finding_tier"] for r in f16)) == {"A+": 23, "A": 19, "B": 6, "M": 8}, "Unexpected CONN16-23 finding tier split")


def test_conn16_23_readme_anchors() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in ["version: 153.0.0", "total_studies: 10062", "total_suites: 154", "## Suite `CONN16`–`CONN23`"]:
        _check(anchor in readme, f"README missing anchor: {anchor}")
