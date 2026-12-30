"""End-to-end -O-safe verification suite for Suite jMolPSY (Complete W1-W5 500 studies, v149.0.0, DRIFT-134)."""
from __future__ import annotations

import ast
import hashlib
import json
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader

REPO = Path(__file__).resolve().parents[2]
RES_DIR = REPO / "results" / "jMolPSY"
SRC_DIR = REPO / "src" / "suite_jmolpsy"
NB_DIR = REPO / "notebooks"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_jmolpsy_repo_and_grader_versions() -> None:
    _check(enter_conjectures.__version__ == "155.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.139.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.139.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    _check("jMolPSY" in enter_conjectures.__suites__, "jMolPSY missing from __suites__")


def test_jmolpsy_zero_path_leaks_and_zero_bare_asserts() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) >= 11, f"Expected >= 11 python modules in {SRC_DIR}, got {len(py_files)}")
    for pyf in [*py_files, Path(__file__)]:
        txt = pyf.read_text(encoding="utf-8")
        if pyf != Path(__file__):
            for bad in ("/tmp/", "/working_dir/", "/content/"):
                _check(bad not in txt, f"Path leak {bad} in {pyf}")
        bare = [n for n in ast.walk(ast.parse(txt)) if isinstance(n, ast.Assert)]
        _check(len(bare) == 0, f"Bare assert found in {pyf}: {len(bare)}")

    nbs = [
        NB_DIR / "jMolPSY_001_100_Complete_Pipeline.ipynb",
        NB_DIR / "jMolPSY_101_200_Complete_Pipeline.ipynb",
        NB_DIR / "jMolPSY_201_300_Complete_Pipeline.ipynb",
        NB_DIR / "jMolPSY_301_400_Complete_Pipeline.ipynb",
        NB_DIR / "jMolPSY_401_500_Complete_Pipeline.ipynb",
        NB_DIR / "jMolPSY_001_500_R2_Complete_Pipeline.ipynb",
    ]
    for nbp in nbs:
        _check(nbp.is_file(), f"Missing notebook {nbp}")
        nb = json.loads(nbp.read_text(encoding="utf-8"))
        for ci, cell in enumerate(nb.get("cells", [])):
            if cell.get("cell_type") == "code":
                code = "".join(cell.get("source", []))
                for bad in ("/tmp/", "/working_dir/", "/content/"):
                    _check(bad not in code, f"Path leak {bad} in {nbp.name} cell {ci}")


def test_jmolpsy_merkle_manifest_and_500_studies() -> None:
    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "jMolPSY_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES_DIR / mn).read_text(encoding="utf-8"))
        _check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", f"Bad manifest schema in {mn}")
        _check(m["file_count"] == len(m["files"]) and m["file_count"] >= 532, f"Unexpected file_count in {mn}: {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
        for entry in m["files"]:
            fp = RES_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA256 mismatch on {entry['path']}")
    _check(len(roots) == 1, f"Quad-aliased manifest roots diverged: {roots}")

    ledger = json.loads((RES_DIR / "jMolPSY_500_unified_ledger.json").read_text(encoding="utf-8"))
    _check(len(ledger["studies"]) == 500, f"Expected 500 unified studies, got {len(ledger['studies'])}")
    _check(ledger["waves_integrated"] == ["W1", "W2", "W3", "W4", "W5"], f"Unexpected waves_integrated: {ledger['waves_integrated']}")
    _check(ledger["waves_pending"] == [], f"Expected zero pending waves, got {ledger['waves_pending']}")
    for st in ledger["studies"]:
        sp = RES_DIR / "studies" / f"{st['study_id']}.json"
        _check(sp.is_file(), f"Missing study file {st['study_id']}")


def test_jmolpsy_grader_and_drift134_decoupled_tiers() -> None:
    sg = json.loads((REPO / "results" / "grader" / "study_grades_10213.json").read_text(encoding="utf-8"))["studies"]
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_10213_studies.json").read_text(encoding="utf-8"))["findings"]
    dr = json.loads((REPO / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]

    _check(len(sg) == 10213, f"Expected 10213 graded studies, got {len(sg)}")
    _check(len(fg) == 10213, f"Expected 10213 graded findings, got {len(fg)}")
    _check(len(dr) == 151, f"Expected 151 drift issues, got {len(dr)}")
    for did in ("DRIFT-132", "DRIFT-133", "DRIFT-134", "DRIFT-140"):
        _check(any(x["issue_id"] == did for x in dr), f"{did} missing from legacy_drift_audit.json")

    sj = [r for r in sg if r["suite"] == "jMolPSY"]
    fj = [r for r in fg if r["suite"] == "jMolPSY"]
    _check(len(sj) == 500, f"Expected 500 jMolPSY graded studies, got {len(sj)}")
    _check(dict(Counter(r["rigor_tier"] for r in sj)) == {"S1_GOLD": 500}, "Unexpected jMolPSY rigor split")
    _check(
        dict(Counter(r["finding_tier"] for r in fj)) == {'A+': 430, 'D': 54, 'A': 14, 'B': 2},
        f"Unexpected jMolPSY finding tier split: {Counter(r['finding_tier'] for r in fj)}",
    )


def test_jmolpsy_readme_and_connections_anchors() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in ["version: 155.0.0", "total_studies: 10213", "total_suites: 158", "## Suite `jMolPSY`"]:
        _check(anchor in readme, f"README missing anchor: {anchor}")
    kis = json.loads((REPO / "connections" / "knowledge" / "kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("total_rules") == 30, f"KIS validation not 30/30: {kis}")
