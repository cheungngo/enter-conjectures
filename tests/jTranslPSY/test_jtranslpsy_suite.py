"""End-to-end -O-safe verification suite for Suite jTranslPSY (jTranslPSY_ALL_500_R3, 500 studies, v149.0.0, DRIFT-138)."""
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
RES_DIR = REPO / "results" / "jTranslPSY"
SRC_DIR = REPO / "src" / "suite_jtranslpsy"
NB_PATH = REPO / "notebooks" / "jTranslPSY_001_500_Master_Pipeline_R3.ipynb"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_jtranslpsy_repo_and_grader_versions() -> None:
    _check(enter_conjectures.__version__ == "157.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.141.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.141.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    _check("jTranslPSY" in enter_conjectures.__suites__, "jTranslPSY missing from __suites__")


def test_jtranslpsy_zero_path_leaks_and_zero_bare_asserts() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) >= 2, f"Expected >= 2 python modules in {SRC_DIR}, got {len(py_files)}")
    for pyf in [*py_files, Path(__file__)]:
        txt = pyf.read_text(encoding="utf-8")
        if pyf != Path(__file__):
            for bad in ("/tmp/", "/working_dir/", "/content/"):
                _check(bad not in txt, f"Path leak {bad} in {pyf}")
        bare = [n for n in ast.walk(ast.parse(txt)) if isinstance(n, ast.Assert)]
        _check(len(bare) == 0, f"Bare assert found in {pyf}: {len(bare)}")

    _check(NB_PATH.is_file(), f"Missing notebook {NB_PATH}")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    for ci, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") == "code":
            code = "".join(cell.get("source", []))
            for bad in ("/tmp/", "/working_dir/", "/content/"):
                _check(bad not in code, f"Path leak {bad} in {NB_PATH.name} cell {ci}")


def test_jtranslpsy_merkle_manifest_500_studies_and_kg() -> None:
    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "jTranslPSY_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES_DIR / mn).read_text(encoding="utf-8"))
        _check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", f"Bad manifest schema in {mn}")
        _check(m["file_count"] == len(m["files"]) and m["file_count"] == 510, f"Unexpected file_count in {mn}: {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
        for entry in m["files"]:
            fp = RES_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA256 mismatch on {entry['path']}")
    _check(len(roots) == 1, f"Quad-aliased manifest roots diverged: {roots}")

    for idx in range(1, 501):
        sid = f"jTranslPSY{idx:03d}"
        sp = RES_DIR / "studies" / f"{sid}.json"
        _check(sp.is_file(), f"Missing individual study JSON {sid}")

    claims_lines = [
        line for line in (RES_DIR / "jTranslPSY_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    _check(len(claims_lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 claims, got {len(claims_lines)}")

    kg_path = RES_DIR / "jTranslPSY_ALL_500_R3_KG.sqlite"
    _check(kg_path.is_file(), f"Missing SQLite KG {kg_path}")
    conn = sqlite3.connect(str(kg_path))
    try:
        n_studies = conn.execute("SELECT COUNT(*) FROM studies_500").fetchone()[0]
        _check(n_studies == 500, f"Expected 500 studies in studies_500, got {n_studies}")
    finally:
        conn.close()


def test_jtranslpsy_grader_and_drift138_decoupled_tiers() -> None:
    sg = json.loads((REPO / "results" / "grader" / "study_grades_10743.json").read_text(encoding="utf-8"))["studies"]
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_10743_studies.json").read_text(encoding="utf-8"))["findings"]
    dr = json.loads((REPO / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]

    _check(len(sg) == 10743, f"Expected 10743 graded studies, got {len(sg)}")
    _check(len(fg) == 10743, f"Expected 10743 graded findings, got {len(fg)}")
    _check(len(dr) == 153, f"Expected 153 drift issues, got {len(dr)}")
    _check(any(x["issue_id"] == "DRIFT-138" for x in dr), "DRIFT-138 missing from legacy_drift_audit.json")

    ss = [r for r in sg if r["suite"] == "jTranslPSY"]
    fs = [r for r in fg if r["suite"] == "jTranslPSY"]
    _check(len(ss) == 500, f"Expected 500 graded jTranslPSY studies, got {len(ss)}")
    _check(len(fs) == 500, f"Expected 500 graded jTranslPSY findings, got {len(fs)}")

    rigor_counts = Counter(r["rigor_tier"] for r in ss)
    _check(rigor_counts == Counter({"S1_GOLD": 500}), f"Unexpected jTranslPSY rigor distribution: {rigor_counts}")

    tier_counts = Counter(r["finding_tier"] for r in fs)
    _check(
        tier_counts == Counter({"A+": 245, "A": 110, "B": 71, "D": 74}),
        f"Unexpected jTranslPSY finding tier distribution: {tier_counts}",
    )

    by_id = {r["study_id"]: r for r in fs}
    for cap_id in (
        "jTranslPSY100", "jTranslPSY200", "jTranslPSY292", "jTranslPSY297", "jTranslPSY298", "jTranslPSY300",
        "jTranslPSY391", "jTranslPSY392", "jTranslPSY393", "jTranslPSY398", "jTranslPSY399", "jTranslPSY400",
        "jTranslPSY491", "jTranslPSY492", "jTranslPSY493", "jTranslPSY498", "jTranslPSY499", "jTranslPSY500",
    ):
        _check(by_id[cap_id]["finding_tier"] == "A", f"Expected DRIFT-138 decoupled Tier A on {cap_id}, got {by_id[cap_id]['finding_tier']}")
    for d_id in ("jTranslPSY012", "jTranslPSY061", "jTranslPSY062", "jTranslPSY071", "jTranslPSY076", "jTranslPSY106", "jTranslPSY117"):
        _check(by_id[d_id]["finding_tier"] == "D", f"Expected honest falsification Tier D on {d_id}, got {by_id[d_id]['finding_tier']}")


def test_jtranslpsy_readme_and_connections_converged() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 157.0.0",
        "2.141.0",
        "total_studies: 10743",
        "total_suites: 158",
        "s1_gold_studies: 10569",
        "tier_a_plus_findings: 6617",
        "## Suite `jTranslPSY`",
        "DRIFT-138",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")

    kis = json.loads((REPO / "connections" / "knowledge" / "kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("total_rules") == 30, f"KIS validation not 30/30: {kis}")
