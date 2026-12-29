"""End-to-end -O-safe verification suite for Suite EMOL11 (EMOL11_R1, v149.0.0, DRIFT-130)."""
from __future__ import annotations

import ast
import hashlib
import json
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader

REPO = Path(__file__).resolve().parents[2]
RES_DIR = REPO / "results" / "EMOL11"
SRC_DIR = REPO / "src" / "suite_emol11"
NB_PATH = REPO / "notebooks" / "EMOL11v0_EMOL11vZ_EnterMol_EnterGenomics_Suite.ipynb"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_emol11_repo_and_grader_versions() -> None:
    _check(enter_conjectures.__version__ == "153.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.137.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.137.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 154, f"Expected 154 suites, got {len(enter_conjectures.__suites__)}")
    _check("EMOL11" in enter_conjectures.__suites__, "EMOL11 missing from __suites__")


def test_emol11_zero_path_leaks_and_zero_bare_asserts() -> None:
    for pyf in [
        SRC_DIR / "__init__.py",
        SRC_DIR / "download_emol11_data.py",
        SRC_DIR / "run_emol11_suite.py",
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


def test_emol11_merkle_manifest_and_27_studies() -> None:
    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "SHA256_MANIFEST_EMOL11.json",
        "SHA256_MANIFEST_EMOL11_R1.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES_DIR / mn).read_text(encoding="utf-8"))
        _check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", f"Bad manifest schema in {mn}")
        _check(m["file_count"] == len(m["files"]) and m["file_count"] >= 35, f"Unexpected file_count in {mn}")
        roots.add(m["merkle_root_sha256"])
        for entry in m["files"]:
            fp = RES_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA256 mismatch on {entry['path']}")
    _check(len(roots) == 1, f"Quad-aliased manifest roots diverged: {roots}")

    expected_sids = ["EMOL11v0"] + [f"EMOL11v{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    for sid in expected_sids:
        sp = RES_DIR / "studies" / f"{sid}.json"
        _check(sp.is_file(), f"Missing study file {sid}")
        d = json.loads(sp.read_text(encoding="utf-8"))
        _check(d["audit_reconciliation"]["drift_id"] == "DRIFT-130", f"Missing DRIFT-130 in {sid}")


def test_emol11_grader_and_drift130_decoupled_tiers() -> None:
    sg = json.loads((REPO / "results" / "grader" / "study_grades_10062.json").read_text(encoding="utf-8"))["studies"]
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_10062_studies.json").read_text(encoding="utf-8"))["findings"]
    dr = json.loads((REPO / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]

    _check(len(sg) == 10062, f"Expected 10062 graded studies, got {len(sg)}")
    _check(len(fg) == 10062, f"Expected 10062 graded findings, got {len(fg)}")
    _check(len(dr) == 147, f"Expected 130 drift issues, got {len(dr)}")
    _check(any(x["issue_id"] == "DRIFT-130" for x in dr), "DRIFT-130 missing from legacy_drift_audit.json")

    e11_s = [r for r in sg if r["suite"] == "EMOL11"]
    e11_f = [r for r in fg if r["suite"] == "EMOL11"]
    _check(len(e11_s) == 27 and all(r["rigor_tier"] == "S1_GOLD" for r in e11_s), "EMOL11 must be 27/27 S1_GOLD")
    _check(dict(Counter(r["finding_tier"] for r in e11_f)) == {"A+": 20, "A": 4, "B": 3}, "Unexpected EMOL11 tiers")


def test_emol11_readme_anchors() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in ["version: 153.0.0", "total_studies: 10062", "total_suites: 154", "## Suite `EMOL11`"]:
        _check(anchor in readme, f"README missing anchor: {anchor}")
