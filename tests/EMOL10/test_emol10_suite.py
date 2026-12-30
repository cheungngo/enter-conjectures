"""End-to-end -O-safe verification suite for Suite EMOL10 (EMOL10_R1, v149.0.0, DRIFT-128)."""
from __future__ import annotations

import ast
import hashlib
import json
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader

REPO = Path(__file__).resolve().parents[2]
RES_DIR = REPO / "results" / "EMOL10"
SRC_DIR = REPO / "src" / "suite_emol10"
NB_PATH = REPO / "notebooks" / "EMOL10v0_EMOL10vZ_EnterMol_EnterGenomics_Suite.ipynb"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_emol10_repo_and_grader_versions() -> None:
    _check(enter_conjectures.__version__ == "155.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.139.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.139.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 132 suites, got {len(enter_conjectures.__suites__)}")
    _check("EMOL10" in enter_conjectures.__suites__, "EMOL10 missing from __suites__")


def test_emol10_zero_path_leaks_and_zero_bare_asserts() -> None:
    for pyf in [
        SRC_DIR / "__init__.py",
        SRC_DIR / "download_emol10_data.py",
        SRC_DIR / "run_emol10_suite.py",
        Path(__file__),
    ]:
        txt = pyf.read_text(encoding="utf-8")
        if pyf != Path(__file__):
            _check("/tmp/" not in txt and "/working_dir/" not in txt, f"Path leak in {pyf}")
        tree = ast.parse(txt)
        bare = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(bare) == 0, f"Bare assert found in {pyf}: {len(bare)}")

    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    for ci, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") == "code":
            code = "".join(cell.get("source", []))
            _check("/tmp/" not in code and "/working_dir/" not in code, f"Path leak in notebook cell {ci}")


def test_emol10_merkle_manifest_and_27_studies() -> None:
    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "SHA256_MANIFEST_EMOL10.json",
        "SHA256_MANIFEST_EMOL10_R1.json",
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
            actual = hashlib.sha256(fp.read_bytes()).hexdigest()
            _check(actual == entry["sha256"], f"SHA256 mismatch on {entry['path']}")
    _check(len(roots) == 1, f"Quad-aliased manifest roots diverged: {roots}")

    expected_sids = ["EMOL10v0"] + [f"EMOL10v{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    for sid in expected_sids:
        sp = RES_DIR / "studies" / f"{sid}.json"
        _check(sp.is_file(), f"Missing study file {sid}")
        d = json.loads(sp.read_text(encoding="utf-8"))
        _check(d["audit_reconciliation"]["drift_id"] == "DRIFT-128", f"Missing DRIFT-128 in {sid}")


def test_emol10_grader_and_drift128_decoupled_tiers() -> None:
    sg_raw = json.loads((REPO / "results" / "grader" / "study_grades_10213.json").read_text(encoding="utf-8"))
    fg_raw = json.loads((REPO / "results" / "grader" / "finding_grades_all_10213_studies.json").read_text(encoding="utf-8"))
    dr_raw = json.loads((REPO / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))

    sg = sg_raw["studies"] if isinstance(sg_raw, dict) and "studies" in sg_raw else sg_raw
    fg = fg_raw["findings"] if isinstance(fg_raw, dict) and "findings" in fg_raw else fg_raw
    dr = dr_raw["issues"] if isinstance(dr_raw, dict) and "issues" in dr_raw else dr_raw

    _check(len(sg) == 10213, f"Expected 10213 graded studies, got {len(sg)}")
    _check(len(fg) == 10213, f"Expected 10213 graded findings, got {len(fg)}")
    _check(len(dr) == 151, f"Expected 128 drift issues, got {len(dr)}")
    _check(any(x["issue_id"] == "DRIFT-128" for x in dr), "DRIFT-128 missing from legacy_drift_audit.json")

    e10_s = [r for r in sg if r["suite"] == "EMOL10"]
    e10_f = [r for r in fg if r["suite"] == "EMOL10"]
    _check(len(e10_s) == 27 and all(r["rigor_tier"] == "S1_GOLD" for r in e10_s), "EMOL10 must be 27/27 S1_GOLD")
    tiers = Counter(r["finding_tier"] for r in e10_f)
    _check(dict(tiers) == {"A+": 19, "A": 4, "B": 4}, f"Unexpected EMOL10 tiers: {dict(tiers)}")


def test_emol10_readme_anchors() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in ["version: 155.0.0", "total_studies: 10213", "total_suites: 158", "## Suite `EMOL10`"]:
        _check(anchor in readme, f"README missing anchor: {anchor}")
