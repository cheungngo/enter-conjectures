"""End-to-end -O-safe verification suite for Suite jnpjSCHZ (jnpjSCHZ_ALL_R3_001_500, 500 studies, v149.0.0, DRIFT-137)."""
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
RES_DIR = REPO / "results" / "jnpjSCHZ"
SRC_DIR = REPO / "src" / "suite_jnpjschz"
NB_PATH = REPO / "notebooks" / "jnpjSCHZ001_500_Unified_R3_Programme_EC2026.ipynb"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_jnpjschz_repo_and_grader_versions() -> None:
    _check(enter_conjectures.__version__ == "155.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.139.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.139.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    _check("jnpjSCHZ" in enter_conjectures.__suites__, "jnpjSCHZ missing from __suites__")


def test_jnpjschz_zero_path_leaks_and_zero_bare_asserts() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) >= 3, f"Expected >= 3 python modules in {SRC_DIR}, got {len(py_files)}")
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


def test_jnpjschz_merkle_manifest_500_studies_and_kg() -> None:
    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "jnpjSCHZ_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES_DIR / mn).read_text(encoding="utf-8"))
        _check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", f"Bad manifest schema in {mn}")
        _check(m["file_count"] == len(m["files"]) and m["file_count"] == 517, f"Unexpected file_count in {mn}: {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
        for entry in m["files"]:
            fp = RES_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA256 mismatch on {entry['path']}")
    _check(len(roots) == 1, f"Quad-aliased manifest roots diverged: {roots}")

    for idx in range(1, 501):
        sid = f"jnpjSCHZ{idx:03d}"
        sp = RES_DIR / "studies" / f"{sid}.json"
        _check(sp.is_file(), f"Missing individual study JSON {sid}")

    claims_lines = [
        line for line in (RES_DIR / "jnpjSCHZ_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    _check(len(claims_lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 claims, got {len(claims_lines)}")

    kg_path = RES_DIR / "jnpjSCHZ_500_R3_KG.sqlite"
    _check(kg_path.is_file(), f"Missing SQLite KG {kg_path}")
    conn = sqlite3.connect(str(kg_path))
    try:
        n_studies = conn.execute("SELECT COUNT(*) FROM studies_r3").fetchone()[0]
        _check(n_studies == 500, f"Expected 500 studies in studies_r3, got {n_studies}")
    finally:
        conn.close()


def test_jnpjschz_grader_and_drift137_decoupled_tiers() -> None:
    sg = json.loads((REPO / "results" / "grader" / "study_grades_10213.json").read_text(encoding="utf-8"))["studies"]
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_10213_studies.json").read_text(encoding="utf-8"))["findings"]
    dr = json.loads((REPO / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]

    _check(len(sg) == 10213, f"Expected 10213 graded studies, got {len(sg)}")
    _check(len(fg) == 10213, f"Expected 10213 graded findings, got {len(fg)}")
    _check(len(dr) == 151, f"Expected 151 drift issues, got {len(dr)}")
    _check(any(x["issue_id"] == "DRIFT-137" for x in dr), "DRIFT-137 missing from legacy_drift_audit.json")

    ss = [r for r in sg if r["suite"] == "jnpjSCHZ"]
    fs = [r for r in fg if r["suite"] == "jnpjSCHZ"]
    _check(len(ss) == 500, f"Expected 500 graded jnpjSCHZ studies, got {len(ss)}")
    _check(len(fs) == 500, f"Expected 500 graded jnpjSCHZ findings, got {len(fs)}")

    rigor_counts = Counter(r["rigor_tier"] for r in ss)
    _check(rigor_counts == Counter({"S1_GOLD": 500}), f"Unexpected jnpjSCHZ rigor distribution: {rigor_counts}")

    tier_counts = Counter(r["finding_tier"] for r in fs)
    _check(
        tier_counts == Counter({"A+": 462, "A": 16, "D": 22}),
        f"Unexpected jnpjSCHZ finding tier distribution: {tier_counts}",
    )

    by_id = {r["study_id"]: r for r in fs}
    for cap_id in ("jnpjSCHZ098", "jnpjSCHZ099", "jnpjSCHZ100", "jnpjSCHZ198", "jnpjSCHZ199", "jnpjSCHZ200", "jnpjSCHZ299", "jnpjSCHZ300", "jnpjSCHZ399", "jnpjSCHZ400", "jnpjSCHZ492", "jnpjSCHZ493", "jnpjSCHZ495", "jnpjSCHZ496", "jnpjSCHZ499", "jnpjSCHZ500"):
        _check(by_id[cap_id]["finding_tier"] == "A", f"Expected DRIFT-137 decoupled Tier A on {cap_id}, got {by_id[cap_id]['finding_tier']}")
    for d_id in ("jnpjSCHZ021", "jnpjSCHZ041", "jnpjSCHZ043", "jnpjSCHZ061", "jnpjSCHZ405", "jnpjSCHZ445", "jnpjSCHZ453"):
        _check(by_id[d_id]["finding_tier"] == "D", f"Expected honest firewall Tier D on {d_id}, got {by_id[d_id]['finding_tier']}")


def test_jnpjschz_readme_and_connections_converged() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 155.0.0",
        "2.139.0",
        "total_studies: 10213",
        "total_suites: 158",
        "s1_gold_studies: 10039",
        "tier_a_plus_findings: 6176",
        "## Suite `jnpjSCHZ`",
        "DRIFT-137",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")

    kis = json.loads((REPO / "connections" / "knowledge" / "kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("total_rules") == 30, f"KIS validation not 30/30: {kis}")
