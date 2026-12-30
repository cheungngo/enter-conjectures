"""Regression & forensic integrity tests for Suite jBJCancer (jBJCancer_ALL_R8, v149.0.0, DRIFT-139)."""

import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

import enter_conjectures
import enter_conjectures_grader

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "jBJCancer"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_v145_package_and_grader_counts() -> None:
    _check(enter_conjectures.__version__ == "156.0.0", f"Expected 146.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures.__grader_version__ == "2.140.0", f"Expected 2.130.0, got {enter_conjectures.__grader_version__}")
    _check(enter_conjectures_grader.__version__ == "2.140.0", f"Expected grader 2.130.0, got {enter_conjectures_grader.__version__}")
    _check(len(enter_conjectures.__suites__) == 158, f"Expected 158 suites, got {len(enter_conjectures.__suites__)}")
    _check("jBJCancer" in enter_conjectures.__suites__, "jBJCancer missing from __suites__")

    sg = json.loads((REPO / "results/grader/study_grades_10243.json").read_text(encoding="utf-8"))
    fg = json.loads((REPO / "results/grader/finding_grades_all_10243_studies.json").read_text(encoding="utf-8"))
    dr = json.loads((REPO / "results/grader/legacy_drift_audit.json").read_text(encoding="utf-8"))
    _check(len(sg["studies"]) == 10243, f"Expected 10243 graded studies, got {len(sg['studies'])}")
    _check(len(fg["findings"]) == 10243, f"Expected 10243 graded findings, got {len(fg['findings'])}")
    dr_list = dr["issues"] if isinstance(dr, dict) else dr
    _check(len(dr_list) == 152, f"Expected 152 drift issues, got {len(dr_list)}")
    _check(any(d.get("issue_id") == "DRIFT-139" for d in dr_list), "DRIFT-139 missing from drift audit")


def test_jbjcancer_decoupled_grading_and_tiers() -> None:
    fg = json.loads((REPO / "results/grader/finding_grades_all_10243_studies.json").read_text(encoding="utf-8"))
    sg = json.loads((REPO / "results/grader/study_grades_10243.json").read_text(encoding="utf-8"))
    bj_s = [s for s in sg["studies"] if s["suite"] == "jBJCancer"]
    bj_f = [f for f in fg["findings"] if f["suite"] == "jBJCancer"]
    _check(len(bj_s) == 500 and len(bj_f) == 500, f"Expected 500 jBJCancer studies/findings, got {len(bj_s)}/{len(bj_f)}")
    rigor_c = Counter(s["rigor_tier"] for s in bj_s)
    _check(rigor_c == Counter({"S1_GOLD": 500}), f"Expected 500 S1_GOLD, got {rigor_c}")
    tier_c = Counter(f["finding_tier"] for f in bj_f)
    _check(
        tier_c == Counter({"A+": 88, "A": 206, "B": 53, "D": 153}),
        f"Unexpected jBJCancer tier distribution: {tier_c}",
    )
    by_id = {f["study_id"]: f["finding_tier"] for f in bj_f}
    for sid in ("jBJCancer396", "jBJCancer492", "jBJCancer500"):
        _check(by_id[sid] == "A", f"Expected {sid} decoupled to Tier A, got {by_id[sid]}")


def test_jbjcancer_rfc8259_merkle_and_claims() -> None:
    manifest = json.loads((RES / "ENTER_SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    _check(manifest["file_count"] == 512, f"Expected 512 sealed files, got {manifest['file_count']}")
    _check(
        manifest["merkle_root_sha256"] == "12cb3179dc93c395b857e2cf9a04cfae012adba9aaeb2354d61e855e24a3ea6c",
        "Merkle root mismatch",
    )
    for jp in (RES / "studies").glob("jBJCancer*.json"):
        json.loads(jp.read_text(encoding="utf-8"), parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    claims = (RES / "jBJCancer_enter_connections_claims.jsonl").read_text(encoding="utf-8").strip().splitlines()
    _check(len(claims) == 500, f"Expected 500 KIS claims, got {len(claims)}")
    first = json.loads(claims[0])
    _check(first["schema"] == "ENTER-KIS-CLAIM/2.0" and first["suite"] == "jBJCancer", "Invalid KIS claim schema")


def test_jbjcancer_sqlite_kg_and_no_tmp_leaks() -> None:
    conn = sqlite3.connect(str(RES / "jBJCancer_500_R8_KG.sqlite"))
    try:
        n_rows = conn.execute("SELECT COUNT(*) FROM studies_r8").fetchone()[0]
        _check(n_rows == 500, f"Expected 500 rows in studies_r8, got {n_rows}")
    finally:
        conn.close()

    for p in (REPO / "src/suite_jbjcancer").glob("*.py"):
        _check("/tmp/" not in p.read_text(encoding="utf-8"), f"/tmp/ leak in {p}")
    nb_txt = (REPO / "notebooks/jBJCancer_ALL_R8_001_500_Pipeline.ipynb").read_text(encoding="utf-8")
    _check("/tmp/" not in nb_txt, "/tmp/ leak in jBJCancer notebook")


def test_v145_readme_and_connections_convergence() -> None:
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("version: 156.0.0" in readme, "README missing version: 156.0.0")
    _check("total_studies: 10243" in readme, "README missing total_studies: 10243")
    _check("total_suites: 158" in readme, "README missing total_suites: 158")
    _check("s1_gold_studies: 10069" in readme, "README missing s1_gold_studies: 10069")
    _check("tier_a_plus_findings: 6198" in readme, "README missing tier_a_plus_findings: 6198")
    _check("jBJCancer_ALL_R8" in readme, "README missing jBJCancer_ALL_R8")
