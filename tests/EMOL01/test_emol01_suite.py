"""Hardened -O-safe offline verification suite for Programme EC-2026 Suite EMOL01 (EMOL01_R1, v1.0.0, 25 studies EMOL01v0-EMOL01vX)."""

from __future__ import annotations

import ast
import json
import re
from pathlib import Path

from enter_conjectures.suite_emol01 import EXPECTED_STUDIES, verify_artifacts

REPO_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = REPO_ROOT / "results" / "EMOL01"
SRC_DIR = REPO_ROOT / "src" / "suite_emol01"


def _req(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_01_manifest_and_25_studies_verified() -> None:
    res = verify_artifacts(REPO_ROOT)
    _req(res["suite_id"] == "EMOL01", f"Unexpected suite_id: {res['suite_id']}")
    _req(res["n_studies"] == 25, f"Expected 25 studies, got {res['n_studies']}")
    _req(res["n_manifest_entries"] >= 57, f"Expected >=57 sealed files, got {res['n_manifest_entries']}")


def test_02_master_summary_and_governance_invariants() -> None:
    ms = json.loads((RES_DIR / "EMOL01_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    _req(ms["n_studies_completed"] == 25, "Expected 25 completed studies")
    _req(ms["n_s1_gold"] == 25, "Expected 25 S1_GOLD studies")
    _req(ms["bar_increment_sum"] == 0, "BAR_INCREMENT must remain 0")
    _req(ms["ast_traps_count"] == 0, "AST traps must be 0")
    _req(ms["silent_coercions_count"] == 0, "Silent coercions must be 0")
    _req(len(ms["enter_mol_packages_exercised"]) == 12, "Expected 12 enter-mol subsystems")
    _req(len(ms["enter_genomics_packages_exercised"]) == 11, "Expected 11 enter-genomics packages")
    _req(len(ms["separation_rules_exercised"]) == 10, "Expected 10 separation rules SEP-001..SEP-010")


def test_03_kis_claims_complete_25_and_normalized() -> None:
    raw = [json.loads(l) for l in (RES_DIR / "kis" / "claims.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    norm = [json.loads(l) for l in (RES_DIR / "EMOL01_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    _req(len(raw) == 25, f"Expected 25 rows in kis/claims.jsonl, got {len(raw)}")
    _req(len(norm) == 25, f"Expected 25 rows in EMOL01_enter_connections_claims.jsonl, got {len(norm)}")
    _req({r["study_id"] for r in norm} == set(EXPECTED_STUDIES), "Normalized claims must cover EMOL01v0..EMOL01vX")
    _req(all(r["suite_id"] == "EMOL01" and r["kis_version"] == "2.0" for r in norm), "All claims must carry suite_id=EMOL01, kis_version=2.0")


def test_04_zero_bare_asserts_and_zero_path_leaks_in_src() -> None:
    leak_re = re.compile(r"(/working_dir|/tmp/|/content/|artifacts/file_generation|/Users/|/home/|C:\\)")
    py_files = sorted(SRC_DIR.rglob("*.py"))
    _req(len(py_files) >= 8, f"Expected >=8 Python files in src/suite_emol01, got {len(py_files)}")
    for p in py_files:
        text = p.read_text(encoding="utf-8")
        tree = ast.parse(text, filename=str(p))
        bare = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _req(not bare, f"Bare assert found in {p}: lines {bare}")
        leaks = [i + 1 for i, l in enumerate(text.splitlines()) if leak_re.search(l)]
        _req(not leaks, f"Hardcoded path leak in {p}: lines {leaks}")


def test_05_figures_tables_and_databases_present() -> None:
    pngs = sorted((RES_DIR / "figures").glob("*.png"))
    svgs = sorted((RES_DIR / "figures").glob("*.svg"))
    csvs = sorted((RES_DIR / "tables").glob("*.csv"))
    _req(len(pngs) == 6, f"Expected 6 PNG figures, got {len(pngs)}")
    _req(len(svgs) == 7, f"Expected 7 SVG figures, got {len(svgs)}")
    _req(len(csvs) == 8, f"Expected 8 CSV tables, got {len(csvs)}")
    _req((RES_DIR / "emol01_literature_passages.sqlite").is_file(), "Missing literature SQLite DB")
    _req((RES_DIR / "kis" / "emol01_knowledge_graph.sqlite").is_file(), "Missing KIS SQLite KG")
    _req((RES_DIR / "kis" / "emol01_knowledge_graph.graphml").is_file(), "Missing KIS GraphML KG")


def test_06_grader_decoupled_calibration_emol01() -> None:
    sg = json.loads((REPO_ROOT / "results" / "grader" / "study_grades_10062.json").read_text(encoding="utf-8"))["studies"]
    fg = json.loads((REPO_ROOT / "results" / "grader" / "finding_grades_all_10062_studies.json").read_text(encoding="utf-8"))["findings"]
    f_by = {f["study_id"]: f for f in fg}
    emol_s = [s for s in sg if s["suite"] == "EMOL01"]
    _req(len(emol_s) == 25, f"Expected 25 EMOL01 graded studies, got {len(emol_s)}")
    _req(all(s["rigor_tier"] == "S1_GOLD" for s in emol_s), "All 25 EMOL01 studies must grade S1_GOLD")
    tiers = {}
    for s in emol_s:
        ft = f_by[s["study_id"]]["finding_tier"]
        tiers[ft] = tiers.get(ft, 0) + 1
    _req(tiers == {"A+": 18, "A": 3, "B": 4}, f"Expected decoupled EMOL01 tiers 18 A+ / 3 A / 4 B, got {tiers}")
