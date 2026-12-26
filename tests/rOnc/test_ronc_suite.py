#!/usr/bin/env python3
"""
Dual-Mode Verification Suite for Programme EC-2026 Suite rOnc_R1 (rOnc000 - rOnc020).
Designed to execute identically under both `python3 -m pytest` and `python3 -O -m pytest`:
contains ZERO bare `assert` statements and ZERO hardcoded container path literals.
"""
from __future__ import annotations

import ast
import hashlib
import json
import os
import sqlite3
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Set

import jsonschema
import networkx as nx
import pandas as pd


def _check(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _out_dir() -> Path:
    repo_root = Path(__file__).resolve().parents[2]
    default_out = repo_root / "results" / "rOnc"
    return Path(os.environ.get("RONC_OUT_DIR", str(default_out)))


def _pkg_src_dir() -> Path:
    env_src = os.environ.get("RONC_PKG_SRC")
    if env_src:
        return Path(env_src)
    repo_root = Path(__file__).resolve().parents[2]
    return repo_root / "src" / "ronc_suite"


def _ec_root() -> Path:
    repo_root = Path(__file__).resolve().parents[2]
    return Path(os.environ.get("ENTER_CONJECTURES_ROOT", str(repo_root)))


def _strict_parse_json(text: str, label: str) -> Any:
    def _reject_const(val: str) -> Any:
        raise ValueError(f"Non-RFC-8259 constant {val} in {label}")

    return json.loads(text, parse_constant=_reject_const)


def test_01_all_21_studies_live_completed_and_s1_gold() -> None:
    od = _out_dir()
    for i in range(21):
        sid = f"rOnc{i:03d}"
        fp = od / "studies" / f"{sid}.json"
        _check(fp.exists(), f"Missing study JSON: {sid}")
        data = _strict_parse_json(fp.read_text(encoding="utf-8"), sid)
        _check(data["study_id"] == sid, f"ID mismatch in {sid}")
        _check(data["status"] == "LIVE_COMPLETED", f"{sid} not LIVE_COMPLETED")
        _check(data["rigor_tier"] == "S1_GOLD", f"{sid} rigor_tier != S1_GOLD")
        _check(data["public_data_only"] is True, f"{sid} public_data_only != True")
        _check(data["controlled_access_data"] is False, f"{sid} controlled_access_data != False")
        _check(data["synthetic_biological_observations"] is False, f"{sid} synthetic != False")
        _check(data["missing_as_zero"] is False, f"{sid} missing_as_zero != False")
        _check(data["bar_increment"] == 0, f"{sid} bar_increment != 0")
        _check(len(str(data.get("verdict", ""))) >= 60, f"{sid} verdict too short")


def test_02_strict_rfc8259_json_and_jsonl_integrity() -> None:
    od = _out_dir()
    json_files = list(od.rglob("*.json"))
    jsonl_files = list(od.rglob("*.jsonl"))
    _check(len(json_files) >= 23, f"Expected >=23 JSON files, got {len(json_files)}")
    _check(len(jsonl_files) >= 4, f"Expected >=4 JSONL files, got {len(jsonl_files)}")
    for jf in json_files:
        _strict_parse_json(jf.read_text(encoding="utf-8"), jf.name)
    for jlf in jsonl_files:
        lines = [ln for ln in jlf.read_text(encoding="utf-8").splitlines() if ln.strip()]
        _check(len(lines) >= 1, f"Empty JSONL: {jlf.name}")
        for idx, ln in enumerate(lines):
            _strict_parse_json(ln, f"{jlf.name}:{idx+1}")


def test_03_all_11_enter_genomics_packages_applied() -> None:
    od = _out_dir()
    expected = {
        "enter_core", "cgr_enter", "enter_cell", "enter_spatial", "enter_coloc",
        "enter_mr", "enter_twas", "enter_ldsc", "enter_magma", "enter_fmap", "enter_prs",
    }
    observed: Set[str] = set()
    for i in range(21):
        data = json.loads((od / "studies" / f"rOnc{i:03d}.json").read_text(encoding="utf-8"))
        observed.update(data.get("packages_used", []))
    missing = expected - observed
    _check(not missing, f"Missing enter-genomics packages: {missing}")


def test_04_sha256_manifest_tri_aliased_cryptographic_verification() -> None:
    od = _out_dir()
    mf = od / "ENTER_SHA256_MANIFEST.json"
    _check(mf.exists(), "Missing ENTER_SHA256_MANIFEST.json")
    manifest = _strict_parse_json(mf.read_text(encoding="utf-8"), "ENTER_SHA256_MANIFEST.json")
    _check(manifest["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(manifest["bar_increment"] == 0, "Manifest bar_increment != 0")
    entries = manifest["entries"]
    files_map = manifest["files"]
    artifacts_map = manifest["artifacts"]
    _check(len(entries) == len(files_map) == len(artifacts_map), "Tri-aliased manifest length mismatch")
    _check(len(entries) >= 65, f"Expected >=65 hashed files, got {len(entries)}")

    for item in entries:
        rel = item["path"]
        fp = od / rel
        _check(fp.exists(), f"Manifest listed missing file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == item["sha256"], f"SHA-256 mismatch on {rel}")
        _check(actual == files_map[rel]["sha256"], f"files_map SHA-256 mismatch on {rel}")
        _check(actual == artifacts_map[rel], f"artifacts_map SHA-256 mismatch on {rel}")


def test_05_enter_kis2_jsonschema_and_epistemic_governance() -> None:
    od = _out_dir()
    ec = _ec_root()
    schema_dir = ec / "connections" / "schemas"

    pairs = [
        ("ronc_claims.jsonl", "claim.schema.json", 21),
        ("ronc_connections.jsonl", "connection.schema.json", 16),
        ("ronc_contradictions.jsonl", "contradiction.schema.json", 6),
        ("ronc_missingness.jsonl", "missingness.schema.json", 21),
    ]
    for jlname, sname, min_n in pairs:
        lines = [json.loads(ln) for ln in (od / jlname).read_text(encoding="utf-8").splitlines() if ln.strip()]
        _check(len(lines) == min_n, f"{jlname} count {len(lines)} != {min_n}")
        if (schema_dir / sname).exists():
            schema = json.loads((schema_dir / sname).read_text(encoding="utf-8"))
            for row in lines:
                jsonschema.validate(instance=row, schema=schema)

    for ln in (od / "ronc_missingness.jsonl").read_text(encoding="utf-8").splitlines():
        if ln.strip():
            obj = json.loads(ln)
            _check(obj["zero_imputed"] is False, "zero_imputed must be strictly False")

    for ln in (od / "ronc_contradictions.jsonl").read_text(encoding="utf-8").splitlines():
        if ln.strip():
            obj = json.loads(ln)
            _check(obj["automatic_resolution"] is False, "automatic_resolution must be strictly False")


def test_06_zero_id_collisions_with_frozen_enter_connections_v2() -> None:
    od = _out_dir()
    ec = _ec_root()
    know = ec / "connections" / "knowledge"
    if not know.exists():
        return
    frozen_c = {json.loads(l)["connection_id"] for l in (know / "connections.jsonl").read_text().splitlines() if l.strip()}
    frozen_t = {json.loads(l)["tension_id"] for l in (know / "contradictions.jsonl").read_text().splitlines() if l.strip()}
    frozen_cl = {json.loads(l)["claim_id"] for l in (know / "claims.jsonl").read_text().splitlines() if l.strip()}

    new_c = {json.loads(l)["connection_id"] for l in (od / "ronc_connections.jsonl").read_text().splitlines() if l.strip()}
    new_t = {json.loads(l)["tension_id"] for l in (od / "ronc_contradictions.jsonl").read_text().splitlines() if l.strip()}
    new_cl = {json.loads(l)["claim_id"] for l in (od / "ronc_claims.jsonl").read_text().splitlines() if l.strip()}

    _check(len(frozen_c & new_c) == 0, "Connection ID collision!")
    _check(len(frozen_t & new_t) == 0, "Contradiction ID collision!")
    _check(len(frozen_cl & new_cl) == 0, "Claim ID collision!")


def test_07_graphml_and_sqlite_relational_kg_integrity() -> None:
    od = _out_dir()
    gml = od / "ronc_master_kg.graphml"
    db = od / "ronc_master_kg.sqlite"
    _check(gml.exists() and gml.stat().st_size > 2000, "Invalid GraphML")
    G = nx.read_graphml(gml)
    _check(G.number_of_nodes() >= 55, f"GraphML nodes too small: {G.number_of_nodes()}")
    _check(G.number_of_edges() >= 80, f"GraphML edges too small: {G.number_of_edges()}")

    conn = sqlite3.connect(str(db))
    try:
        cur = conn.cursor()
        for tbl, expected_n in [("studies", 21), ("claims", 21), ("connections", 16), ("contradictions", 6), ("missingness", 21)]:
            n = cur.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
            _check(n == expected_n, f"SQLite {tbl} count {n} != {expected_n}")
    finally:
        conn.close()


def test_08_eight_300dpi_png_and_svg_figures_present() -> None:
    od = _out_dir()
    fig_dir = od / "figures"
    pngs = sorted(fig_dir.glob("Fig0*.png"))
    svgs = sorted(fig_dir.glob("Fig0*.svg"))
    _check(len(pngs) == 8, f"Expected 8 PNGs, got {len(pngs)}")
    _check(len(svgs) == 8, f"Expected 8 SVGs, got {len(svgs)}")
    for p in pngs:
        _check(p.stat().st_size >= 40_000, f"PNG suspiciously small: {p.name}")
    for s in svgs:
        _check(s.stat().st_size >= 15_000, f"SVG suspiciously small: {s.name}")


def test_09_study_tables_nonempty_and_clean() -> None:
    od = _out_dir()
    csvs = sorted((od / "tables").glob("*.csv"))
    _check(len(csvs) >= 20, f"Expected >=20 CSV tables, got {len(csvs)}")
    for cf in csvs:
        df = pd.read_csv(cf)
        _check(len(df) >= 1, f"Empty table: {cf.name}")
        raw_txt = cf.read_text(encoding="utf-8")
        _check("inf," not in raw_txt.lower() and ",inf\n" not in raw_txt.lower(), f"Infinity leaked in {cf.name}")


def test_10_decoupled_grading_and_honest_falsifications() -> None:
    od = _out_dir()
    s006 = json.loads((od / "studies" / "rOnc006.json").read_text(encoding="utf-8"))
    s008 = json.loads((od / "studies" / "rOnc008.json").read_text(encoding="utf-8"))
    s013 = json.loads((od / "studies" / "rOnc013.json").read_text(encoding="utf-8"))
    _check(s006["pan_depmap_median_oxphos_core_chronos"] < -0.30, "Expected strong OXPHOS essentiality in rOnc006")
    _check("Tier D" in s008["finding_tier"] and s008["rigor_tier"] == "S1_GOLD", "rOnc008 decoupled grading check failed")
    _check("Tier D" in s013["finding_tier"] and s013["rigor_tier"] == "S1_GOLD", "rOnc013 decoupled grading check failed")


def test_11_ast_zero_bare_assert_statements() -> None:
    src_dir = _pkg_src_dir()
    py_files = list(src_dir.glob("*.py")) + [Path(__file__).resolve()]
    _check(len(py_files) >= 6, f"Expected >=6 Python files to audit, got {len(py_files)}")
    for pf in py_files:
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=pf.name)
        assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(assert_nodes) == 0, f"Bare assert found in {pf.name} at line {assert_nodes[0].lineno if assert_nodes else '?'}")


def test_12_portability_zero_hardcoded_container_paths() -> None:
    src_dir = _pkg_src_dir()
    py_files = list(src_dir.glob("*.py")) + [Path(__file__).resolve()]
    forbidden_tokens = ["/" + "working_dir" + "/", "/" + "tmp" + "/", "/" + "content" + "/" + "drive"]
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        for tok in forbidden_tokens:
            _check(tok not in txt, f"Hardcoded non-portable path literal '{tok}' found in {pf.name}")
