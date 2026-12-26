"""Dual-mode (-O safe) 12-test verification suite for Programme EC-2026 Suite rHerbs (rHerbs_R2, v2.0.0)."""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import sqlite3
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = REPO_ROOT / "results" / "rHerbs"
STUDIES_DIR = RES_DIR / "studies"
FIG_DIR = RES_DIR / "figures"
SRC_DIR = REPO_ROOT / "src" / "rherbs_suite"

EXPECTED_PACKAGES = {
    "enter_core", "cgr_enter", "enter_cell", "enter_spatial", "enter_coloc",
    "enter_mr", "enter_twas", "enter_ldsc", "enter_magma", "enter_fmap", "enter_prs",
}


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 JSON constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_01_all_100_r2_studies_present_and_strict_json() -> None:
    _check(STUDIES_DIR.is_dir(), "Missing results/rHerbs/studies/")
    for i in range(1, 101):
        sid = f"rHerbs{i:03d}"
        fp = STUDIES_DIR / f"{sid}.json"
        _check(fp.is_file(), f"Missing {sid}.json")
        d = _strict_json(fp)
        _check(d.get("study_id") == sid, f"study_id mismatch in {sid}")
        _check(d.get("revision") == "R2 (v2.0.0)", f"revision != R2 in {sid}")
        _check(d.get("public_data_only") in (True, 1), f"public_data_only violation in {sid}")
        _check(d.get("synthetic_observations") in (False, 0), f"synthetic violation in {sid}")
        _check(d.get("missing_as_zero") in (False, 0), f"MISSING_AS_ZERO violation in {sid}")
        _check(d.get("bar_increment") == 0, f"BAR_INCREMENT != 0 in {sid}")


def test_02_master_manifest_and_csv_consistency() -> None:
    m = _strict_json(RES_DIR / "rherbs_r2_master_manifest.json")
    _check(m["n_studies_completed"] == 100, "n_studies_completed != 100")
    _check(m["n_fdr_significant"] == 53, f"n_fdr_significant={m['n_fdr_significant']}")
    _check(m["r2_bot_miss_tokens"] == 31, f"r2_bot_miss_tokens={m['r2_bot_miss_tokens']}")
    _check(set(m["packages_applied"].keys()) == EXPECTED_PACKAGES, "Missing enter-genomics packages")
    with (RES_DIR / "rherbs_r2_100_master_summary.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    _check(len(rows) == 100, f"Expected 100 CSV rows, got {len(rows)}")


def test_03_full_probe_geo_upgrades() -> None:
    m = _strict_json(RES_DIR / "rherbs_r2_master_manifest.json")
    g43 = m["gse43292_full_probe_cr2"]
    _check(g43["n_probes_full"] == 33297 and g43["cr2_p_plaque"] <= 1e-5, f"Unexpected GSE43292: {g43}")


def test_04_faers_true_ps_and_gwas_v2_recovery() -> None:
    m = _strict_json(RES_DIR / "rherbs_r2_master_manifest.json")
    _check(m["faers_live_recovered"] == "16/22", f"faers_live_recovered={m['faers_live_recovered']}")
    _check(m["gwas_v2_live_recovered"] == "20/20", f"gwas_v2_live_recovered={m['gwas_v2_live_recovered']}")


def test_05_sqlite_and_graphml_kg_artifacts() -> None:
    db_p = RES_DIR / "rherbs_r2_kg.sqlite"
    gml_p = RES_DIR / "rherbs_r2_kg.graphml"
    _check(db_p.is_file() and db_p.stat().st_size > 10000, "Missing or empty rherbs_r2_kg.sqlite")
    _check(gml_p.is_file() and gml_p.stat().st_size > 10000, "Missing or empty rherbs_r2_kg.graphml")
    con = sqlite3.connect(db_p)
    tables = [r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()]
    con.close()
    _check(len(tables) >= 2, f"Expected >=2 SQLite tables, got {tables}")


def test_06_six_figures_non_empty() -> None:
    expected = [
        "fig1_hype_vs_ctgov.png",
        "fig2_gnomad_gtex.png",
        "fig3_chembl_polypharmacology.png",
        "fig4_plant_genomes.png",
        "fig5_rherbs_r2_faers_true_ps.png",
        "fig6_rherbs_r2_upgrade_audit.png",
    ]
    for fn in expected:
        fp = FIG_DIR / fn
        _check(fp.is_file() and fp.stat().st_size > 20000, f"Figure missing or too small: {fn}")


def test_07_normalized_claims_and_tri_schema_manifest() -> None:
    cp = RES_DIR / "rHerbs_enter_connections_claims.jsonl"
    _check(cp.is_file(), "Missing rHerbs_enter_connections_claims.jsonl")
    rows = [json.loads(ln) for ln in cp.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(rows) == 100, f"Expected 100 claims, got {len(rows)}")
    for r in rows:
        _check(r["suite_id"] == "rHerbs" and r["source_suite"] == "rHerbs" and r["kis_version"] == "2.0", f"Bad claim: {r}")

    for mname in ("SHA256_MANIFEST_rHerbs.json", "sha256_manifest.json", "ENTER_SHA256_MANIFEST.json", "SHA256_MANIFEST_R2.json"):
        m = _strict_json(RES_DIR / mname)
        _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Bad schema in {mname}")
        _check(len(m["sha256_by_path"]) == 111, f"Expected 111 sealed files in {mname}, got {len(m['sha256_by_path'])}")
        for rel, exp in m["sha256_by_path"].items():
            actual = hashlib.sha256((RES_DIR / rel).read_bytes()).hexdigest()
            _check(actual == exp, f"SHA-256 mismatch on {rel}")


def test_08_src_rherbs_suite_ast_and_path_hygiene() -> None:
    _check(SRC_DIR.is_dir(), "Missing src/rherbs_suite/")
    forbidden = ["/content/", "/working_dir/", "/tmp/", "drive/MyDrive", "file:///"]
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) == 6, f"Expected 6 modules in src/rherbs_suite/, got {len(py_files)}")
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        bare_asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(bare_asserts) == 0, f"Bare asserts in {pyf.name}: {bare_asserts}")
        for tok in forbidden:
            _check(tok not in txt, f"Forbidden path token {tok!r} in {pyf.name}")
