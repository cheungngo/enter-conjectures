"""End-to-end -O-safe verification suite for Suite ASD (ASD_Suite_2026_ALL_500_R3, 500 studies, v149.0.0, DRIFT-136)."""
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
RES_DIR = REPO / "results" / "ASD"
SRC_DIR = REPO / "src" / "suite_asd"
NB_PATH = REPO / "notebooks" / "ASD_Suite_2026_ALL_500_R3_Unified_Pipeline.ipynb"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_asd_repo_and_grader_versions() -> None:
    _check(enter_conjectures.__version__ == "155.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.139.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.139.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    _check("ASD" in enter_conjectures.__suites__, "ASD missing from __suites__")


def test_asd_zero_path_leaks_and_zero_bare_asserts() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) >= 4, f"Expected >= 4 python modules in {SRC_DIR}, got {len(py_files)}")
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


def test_asd_merkle_manifest_500_studies_and_kg() -> None:
    manifest_names = [
        "ENTER_SHA256_MANIFEST.json",
        "SHA256_MANIFEST.json",
        "ASD_SHA256_MANIFEST.json",
        "MANIFEST_SHA256.json",
    ]
    roots = set()
    for mn in manifest_names:
        m = json.loads((RES_DIR / mn).read_text(encoding="utf-8"))
        _check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", f"Bad manifest schema in {mn}")
        _check(m["file_count"] == len(m["files"]) and m["file_count"] == 516, f"Unexpected file_count in {mn}: {m['file_count']}")
        roots.add(m["merkle_root_sha256"])
        for entry in m["files"]:
            fp = RES_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA256 mismatch on {entry['path']}")
    _check(len(roots) == 1, f"Quad-aliased manifest roots diverged: {roots}")

    master = json.loads((RES_DIR / "asd_suite_all500_r3_master_summary.json").read_text(encoding="utf-8"))
    _check(len(master.get("studies", [])) == 500, f"Expected 500 master studies, got {len(master.get('studies', []))}")
    for idx in range(1, 501):
        sid = f"ASD{idx:03d}"
        sp = RES_DIR / "studies" / f"{sid}.json"
        _check(sp.is_file(), f"Missing individual study JSON {sid}")

    claims_lines = [
        line for line in (RES_DIR / "ASD_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    _check(len(claims_lines) == 500, f"Expected 500 ENTER-KIS-CLAIM/2.0 claims, got {len(claims_lines)}")

    kg_path = RES_DIR / "kg" / "asd_all500_r3_kis2.sqlite"
    _check(kg_path.is_file(), f"Missing SQLite KG {kg_path}")
    conn = sqlite3.connect(str(kg_path))
    try:
        n_nodes = conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
        n_edges = conn.execute("SELECT COUNT(*) FROM edges").fetchone()[0]
        _check(n_nodes == 1366 and n_edges == 4887, f"Unexpected KG counts: nodes={n_nodes}, edges={n_edges}")
    finally:
        conn.close()


def test_asd_grader_and_drift136_decoupled_tiers() -> None:
    sg = json.loads((REPO / "results" / "grader" / "study_grades_10213.json").read_text(encoding="utf-8"))["studies"]
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_10213_studies.json").read_text(encoding="utf-8"))["findings"]
    dr = json.loads((REPO / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]

    _check(len(sg) == 10213, f"Expected 10213 graded studies, got {len(sg)}")
    _check(len(fg) == 10213, f"Expected 10213 graded findings, got {len(fg)}")
    _check(len(dr) == 151, f"Expected 151 drift issues, got {len(dr)}")
    _check(any(x["issue_id"] == "DRIFT-136" for x in dr), "DRIFT-136 missing from legacy_drift_audit.json")

    sa = [r for r in sg if r["suite"] == "ASD"]
    fa = [r for r in fg if r["suite"] == "ASD"]
    _check(len(sa) == 500, f"Expected 500 graded ASD studies, got {len(sa)}")
    _check(len(fa) == 500, f"Expected 500 graded ASD findings, got {len(fa)}")

    rigor_counts = Counter(r["rigor_tier"] for r in sa)
    _check(rigor_counts == Counter({"S1_GOLD": 500}), f"Unexpected ASD rigor distribution: {rigor_counts}")

    tier_counts = Counter(r["finding_tier"] for r in fa)
    _check(
        tier_counts == Counter({"A+": 459, "A": 15, "B": 18, "D": 8}),
        f"Unexpected ASD finding tier distribution: {tier_counts}",
    )

    by_id = {r["study_id"]: r for r in fa}
    for cap_id in ("ASD112", "ASD212", "ASD304", "ASD308", "ASD309", "ASD312", "ASD412", "ASD490", "ASD492", "ASD493", "ASD494", "ASD496", "ASD497", "ASD498", "ASD500"):
        _check(by_id[cap_id]["finding_tier"] == "A", f"Expected DRIFT-136 decoupled Tier A on {cap_id}, got {by_id[cap_id]['finding_tier']}")
    _check(by_id["ASD089"]["finding_tier"] == "B", f"Expected typed bot_MISS Tier B on ASD089, got {by_id['ASD089']['finding_tier']}")
    for null_id in ("ASD004", "ASD010", "ASD026", "ASD035", "ASD085", "ASD230", "ASD428", "ASD476"):
        _check(by_id[null_id]["finding_tier"] == "D", f"Expected empirical falsification Tier D on {null_id}, got {by_id[null_id]['finding_tier']}")


def test_asd_readme_and_connections_converged() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    for anchor in (
        "version: 155.0.0",
        "2.139.0",
        "total_studies: 10213",
        "total_suites: 158",
        "s1_gold_studies: 10039",
        "tier_a_plus_findings: 6176",
        "## Suite `ASD`",
        "DRIFT-136",
    ):
        _check(anchor in readme, f"README.md missing anchor: {anchor}")

    kis = json.loads((REPO / "connections" / "knowledge" / "kis_validation_report.json").read_text(encoding="utf-8"))
    _check(kis.get("passed_rules") == 30 and kis.get("total_rules") == 30, f"KIS validation not 30/30: {kis}")
