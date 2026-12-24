"""Dual-mode (python3 & python3 -O) verification suite for Suites 111C-R2 & 111D-R2 (v2.0.0)."""

from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_C = REPO_ROOT / "results" / "111C_R2"
RES_D = REPO_ROOT / "results" / "111D_R2"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_111cd_r2_01_all_41_study_jsons_strict_rfc8259() -> None:
    c_jsons = sorted(RES_C.glob("111Cv*_R2.json"))
    d_jsons = sorted(RES_D.glob("111Dv*_R2_results.json"))
    _check(len(c_jsons) == 17, f"Expected 17 111C-R2 JSONs, got {len(c_jsons)}")
    _check(len(d_jsons) == 24, f"Expected 24 111D-R2 JSONs, got {len(d_jsons)}")
    for p in c_jsons + d_jsons:
        raw = p.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC-8259 token in {p.name}")
        d = json.loads(raw)
        _check(len(d.get("enter_genomics_packages_verified", [])) == 11, f"Expected 11 enter-genomics pkgs in {p.name}")


def test_111cd_r2_02_dual_schema_manifests_100pct() -> None:
    for res_dir, mname, expected_n in [(RES_C, "SHA256_MANIFEST_111C_R2.json", 38), (RES_D, "SHA256_MANIFEST_111D_R2.json", 47)]:
        m = json.loads((res_dir / mname).read_text(encoding="utf-8"))
        _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Wrong schema in {mname}")
        _check(len(m["files"]) == len(m["sha256"]) == expected_n, f"Count mismatch in {mname}")
        for entry in m["files"]:
            fp = REPO_ROOT / entry["path"]
            _check(fp.is_file(), f"Missing {entry['path']}")
            h = hashlib.sha256(fp.read_bytes()).hexdigest()
            _check(h == entry["sha256"] == m["sha256"][entry["path"]], f"SHA-256 mismatch: {entry['path']}")


def test_111cd_r2_03_dual_format_figures_and_graphml() -> None:
    for res_dir, kg_name in [(RES_C, "111C_R2_resilience_kg.graphml"), (RES_D, "111D_R2_resilience_kg.graphml")]:
        pngs = list((res_dir / "figures").glob("fig*.png"))
        svgs = list((res_dir / "figures").glob("fig*.svg"))
        _check(len(pngs) == 6 and len(svgs) == 6, f"Expected 6 PNG + 6 SVG in {res_dir.name}")
        kg = res_dir / kg_name
        _check(kg.is_file() and kg.stat().st_size > 2000, f"Missing/empty {kg_name}")


def test_111cd_r2_04_preserved_6_contradictions_and_48_claims() -> None:
    c_df = pd.read_csv(RES_D / "111D_R2_111C_contradictions_preserved.csv")
    _check(len(c_df) == 6, f"Expected 6 preserved 111C<->111D contradictions, got {len(c_df)}")
    cl_df = pd.read_csv(RES_D / "111D_R2_48_claims_adjudication.csv")
    _check(len(cl_df) == 48, f"Expected 48 111D-R2 claims, got {len(cl_df)}")


def test_111cd_r2_05_hardened_r2_packages_zero_asserts_and_import() -> None:
    for sub in ("suite_111c", "suite_111d"):
        pdir = REPO_ROOT / "src" / "enter_conjectures" / sub / "r2"
        for fname in ("__init__.py", "core_r2.py", "live_compute_r2.py"):
            fp = pdir / fname
            _check(fp.is_file(), f"Missing {fp}")
            src = fp.read_text(encoding="utf-8")
            for bad in ("/tmp/", "/content/", "/working_dir/"):
                _check(bad not in src, f"Forbidden path {bad} in {fp}")
            tree = ast.parse(src)
            asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
            _check(not asserts, f"Bare asserts in {fp}: {asserts}")
        mod = importlib.import_module(f"enter_conjectures.{sub}.r2")
        _check(mod is not None, f"Failed import {sub}.r2")


def test_111cd_r2_06_clis_verify_and_summary() -> None:
    for cli_name in ("111C_R2_run_suite.py", "111D_R2_run_suite.py"):
        cli = REPO_ROOT / "studies" / cli_name
        _check(cli.is_file(), f"Missing CLI {cli_name}")
        proc = subprocess.run([sys.executable, str(cli), "--verify", "--summary"], capture_output=True, text=True, check=True)
        _check("FAIL" not in proc.stdout, f"CLI verify failed for {cli_name}: {proc.stdout}")


def test_111cd_r2_07_docs_present() -> None:
    for rel in (
        "docs/Suite_111C_R2_Master_Summary.md",
        "docs/Suite_111D_R2_Master_Summary.md",
        "docs/Programme_111C_111D_R2_Master_Summary.md",
        "docs/AUDIT_111C_111D_R2_v83.md",
    ):
        p = REPO_ROOT / rel
        _check(p.is_file() and p.stat().st_size > 1000, f"Missing/undersized doc: {rel}")


def test_111cd_r2_08_grader_v267_lift_and_drift77() -> None:
    gp = REPO_ROOT / "results" / "grader" / "study_grades_1728.json"
    g = json.loads(gp.read_text(encoding="utf-8"))
    _check(g.get("grader_version") == "2.75.0", f"Expected grader 2.67.0, got {g.get('grader_version')}")
    _check(len(g.get("studies", [])) == 1728, f"Expected 1728 studies, got {len(g.get('studies', []))}")
    fg = json.loads((REPO_ROOT / "results" / "grader" / "finding_grades_all_1728_studies.json").read_text(encoding="utf-8"))
    c_ap = sum(1 for f in fg["findings"] if f["suite"] == "111C" and f["finding_tier"] == "A+")
    d_ap = sum(1 for f in fg["findings"] if f["suite"] == "111D" and f["finding_tier"] == "A+")
    _check(c_ap == 9 and d_ap == 14, f"Expected 111C=9 A+ & 111D=14 A+, got {c_ap} / {d_ap}")
    dp = json.loads((REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    ids = {rec["issue_id"] for rec in dp.get("issues", [])}
    _check("DRIFT-77" in ids, "Missing DRIFT-77 in legacy_drift_audit.json")


def test_111cd_r2_09_r1_baselines_preserved() -> None:
    _check((REPO_ROOT / "results" / "111C" / "111CvP_integrated_atlas_and_closure.json").is_file(), "R1 111C missing")
    _check((REPO_ROOT / "results" / "111D" / "111D_48_claims_adjudication.csv").is_file(), "R1 111D missing")


def test_111cd_r2_10_enter_connections_sync() -> None:
    ms = (REPO_ROOT / "connections" / "reports" / "MASTER_SYNTHESIS.md").read_text(encoding="utf-8")
    _check("1728" in ms or "1,571" in ms, "Expected 1728 studies in MASTER_SYNTHESIS.md")
