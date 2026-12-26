#!/usr/bin/env python3
"""
Dual-Mode Verification Test Suite (python3 -m pytest AND python3 -O -m pytest)
for Programme EC-2026 Wave-2 Suite rOnc_W2_R1 (rOnc021-rOnc040, unifying rOnc000-rOnc040).
Uses explicit _check() raises rather than bare assert so every invariant executes under -O.
"""
from __future__ import annotations

import ast
import hashlib
import json
import os
import sqlite3
from pathlib import Path
from typing import Any

import networkx as nx
import pandas as pd


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _out_dir() -> Path:
    return Path(os.environ.get("RONC_W2_OUT_DIR", str(_repo_root() / "results" / "rOnc")))


def _pkg_src_dir() -> Path:
    return _repo_root() / "src" / "ronc_suite"


def _ec_knowledge_dir() -> Path:
    root = Path(os.environ.get("ENTER_CONJECTURES_ROOT", str(_repo_root())))
    kd = root / "connections" / "knowledge"
    return kd if kd.exists() else (root / "connections")


def _strict_json_load(p: Path) -> Any:
    def _bad_const(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant {c} in {p}")

    return json.loads(p.read_text(encoding="utf-8"), parse_constant=_bad_const)


def test_01_all_20_wave2_study_jsons_s1_gold_and_rfc8259() -> None:
    out = _out_dir()
    for idx in range(21, 41):
        sid = f"rOnc{idx:03d}"
        fp = out / "studies" / f"{sid}.json"
        _check(fp.exists(), f"Missing study JSON: {sid}")
        d = _strict_json_load(fp)
        _check(d["study_id"] == sid, f"Mismatch study_id in {sid}")
        _check(d["status"] == "LIVE_COMPLETED", f"{sid} not LIVE_COMPLETED")
        _check(d["rigor_tier"] == "S1_GOLD", f"{sid} not S1_GOLD")
        _check(d["public_data_only"] is True, f"{sid} public_data_only != True")
        _check(d["controlled_access_data"] is False, f"{sid} controlled_access_data != False")
        _check(d["synthetic_biological_observations"] is False, f"{sid} synthetic != False")
        _check(d["missing_as_zero"] is False, f"{sid} missing_as_zero != False")
        _check(d["bar_increment"] == 0, f"{sid} bar_increment != 0")
        _check(len(str(d.get("verdict", ""))) > 60, f"{sid} verdict too short")


def test_02_all_11_enter_genomics_packages_applied() -> None:
    out = _out_dir()
    ms = _strict_json_load(out / "rOnc_W2_Master_Summary.json")
    expected = {
        "cgr_enter", "enter_cell", "enter_coloc", "enter_core", "enter_fmap",
        "enter_ldsc", "enter_magma", "enter_mr", "enter_prs", "enter_spatial", "enter_twas",
    }
    observed = set(ms["enter_genomics_packages"])
    _check(observed == expected, f"Expected 11 packages {expected}, got {observed}")
    _check(ms["n_enter_genomics_packages_applied"] == 11, "Package count != 11")


def test_03_all_21_wave2_tables_nonempty_and_clean() -> None:
    tbls = sorted((_out_dir() / "tables").glob("*.csv"))
    _check(len(tbls) >= 21, f"Expected >=21 CSV tables, found {len(tbls)}")
    for tp in tbls:
        df = pd.read_csv(tp)
        _check(len(df) >= 1 and len(df.columns) >= 2, f"Empty/malformed table: {tp.name}")


def test_04_all_16_figures_png_and_svg_valid() -> None:
    fig_dir = _out_dir() / "figures"
    pngs = sorted(fig_dir.glob("FigW2_*.png"))
    svgs = sorted(fig_dir.glob("FigW2_*.svg"))
    _check(len(pngs) == 8, f"Expected 8 PNG figures, got {len(pngs)}")
    _check(len(svgs) == 8, f"Expected 8 SVG figures, got {len(svgs)}")
    for p in pngs:
        _check(p.stat().st_size > 20_000, f"PNG suspiciously small: {p.name}")
    for s in svgs:
        head = s.read_text(encoding="utf-8", errors="replace")[:300]
        _check("<svg" in head, f"Invalid SVG header: {s.name}")


def test_05_sha256_manifest_bit_for_bit_integrity() -> None:
    out = _out_dir()
    mf = _strict_json_load(out / "ENTER_SHA256_MANIFEST.json")
    _check(mf["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(mf["bar_increment"] == 0, "bar_increment != 0")
    _check(len(mf["entries"]) == mf["n_files"] and mf["n_files"] >= 55, "Unexpected manifest file count")
    _check(set(mf["files"].keys()) == set(mf["artifacts"].keys()), "Tri-alias key mismatch")
    for entry in mf["entries"]:
        fp = out / entry["path"]
        _check(fp.exists(), f"Hashed file missing: {entry['path']}")
        live_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(live_sha == entry["sha256"], f"SHA-256 mismatch on {entry['path']}")
        _check(int(fp.stat().st_size) == int(entry["bytes"]), f"Byte-size mismatch on {entry['path']}")


def test_06_unified_41study_kis2_jsonls_schema_and_invariants() -> None:
    out = _out_dir()
    claims = [json.loads(ln) for ln in (out / "ronc_w2_claims.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    conns = [json.loads(ln) for ln in (out / "ronc_w2_connections.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    tens = [json.loads(ln) for ln in (out / "ronc_w2_contradictions.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    miss = [json.loads(ln) for ln in (out / "ronc_w2_missingness.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]

    _check(len(claims) == 41, f"Expected 41 unified claims, got {len(claims)}")
    _check(len(conns) == 36, f"Expected 36 cumulative CONN-RONC edges, got {len(conns)}")
    _check(len(tens) == 14, f"Expected 14 cumulative TENS-RONC contradictions, got {len(tens)}")
    _check(len(miss) == 41, f"Expected 41 missingness records, got {len(miss)}")
    for t in tens:
        _check(t["automatic_resolution"] is False, f"automatic_resolution must be False on {t['tension_id']}")
    for m in miss:
        _check(m["zero_imputed"] is False, f"zero_imputed must be False on {m['missingness_id']}")


def test_07_zero_id_collisions_with_frozen_enter_connections_v2() -> None:
    out = _out_dir()
    kd = _ec_knowledge_dir()
    frozen_c = {json.loads(ln)["connection_id"] for ln in (kd / "connections.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()}
    frozen_t = {json.loads(ln)["tension_id"] for ln in (kd / "contradictions.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()}
    frozen_clm = {json.loads(ln)["claim_id"] for ln in (kd / "claims.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()}

    _check(len(frozen_c) >= 400, f"Expected >=400 frozen connections, got {len(frozen_c)}")
    new_c = [json.loads(ln)["connection_id"] for ln in (out / "ronc_w2_connections.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    new_t = [json.loads(ln)["tension_id"] for ln in (out / "ronc_w2_contradictions.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    new_clm = [json.loads(ln)["claim_id"] for ln in (out / "ronc_w2_claims.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]

    non_ronc_c = {x for x in frozen_c if not x.startswith("CONN-RONC-")}
    non_ronc_t = {x for x in frozen_t if not x.startswith("TENS-RONC-")}
    non_ronc_clm = {x for x in frozen_clm if not x.startswith("CLM-rOnc")}
    _check(len(new_c) == len(set(new_c)) and not (set(new_c) & non_ronc_c), "Connection ID collision")
    _check(len(new_t) == len(set(new_t)) and not (set(new_t) & non_ronc_t), "Contradiction ID collision")
    _check(len(new_clm) == len(set(new_clm)) and not (set(new_clm) & non_ronc_clm), "Claim ID collision")


def test_08_master_kg_graphml_and_sqlite_relational_integrity() -> None:
    out = _out_dir()
    G = nx.read_graphml(out / "ronc_w2_master_kg.graphml")
    _check(G.number_of_nodes() >= 110 and G.number_of_edges() >= 150, "GraphML underpopulated")

    conn = sqlite3.connect(str(out / "ronc_w2_master_kg.sqlite"))
    try:
        cur = conn.cursor()
        counts = {
            tbl: cur.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
            for tbl in ("studies", "claims", "connections", "contradictions", "missingness")
        }
        _check(counts == {"studies": 41, "claims": 41, "connections": 36, "contradictions": 14, "missingness": 41}, f"SQLite table counts mismatch: {counts}")
    finally:
        conn.close()


def test_09_decoupled_grading_and_tier_d_falsification_honesty() -> None:
    s39 = _strict_json_load(_out_dir() / "studies" / "rOnc039.json")
    _check(s39["rigor_tier"] == "S1_GOLD", "rOnc039 rigor must be S1_GOLD")
    _check("Tier D" in s39["finding_tier"], "rOnc039 must preserve Tier D falsification grade")
    _check(s39["alternative_claims_falsified_n"] == 6, "Expected 6/6 falsified alternative claims")
    _check(s39["unadjusted_random_panel_nominal_p05_frac"] > s39["proliferation_adjusted_random_panel_p05_frac"], "Proliferation adjustment must reduce random-panel false positives")


def test_10_typed_bot_miss_without_zero_imputation() -> None:
    s25 = _strict_json_load(_out_dir() / "studies" / "rOnc025.json")
    s34 = _strict_json_load(_out_dir() / "studies" / "rOnc034.json")
    _check(any("AMPLICONREPOSITORY" in t for t in s25["bot_miss_tags"]), "rOnc025 missing AmpliconRepository bot_MISS")
    _check(any("CGGA" in t for t in s34["bot_miss_tags"]), "rOnc034 missing CGGA bot_MISS")


def test_11_two_wave_lowo_cv_calibration_and_link19_precision() -> None:
    s40 = _strict_json_load(_out_dir() / "studies" / "rOnc040.json")
    _check(s40["unified_total_studies_n"] == 41, "Unified study count != 41")
    _check(0.0 < float(s40["lowo_cv_brier_unified"]) < 0.05, f"Unexpected LOWO Brier: {s40['lowo_cv_brier_unified']}")
    _check(float(s40["link19_precision_at_5"]) == 1.0 and float(s40["link19_precision_at_10"]) == 1.0, "LINK-19 Precision@5/10 != 1.0")


def test_12_ast_zero_bare_asserts_across_all_suite_modules() -> None:
    src = _pkg_src_dir()
    py_files = sorted(src.glob("*.py"))
    _check(len(py_files) >= 7, "Expected >=7 package modules")
    for pf in py_files:
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=pf.name)
        assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(assert_nodes) == 0, f"Bare assert statement found in {pf.name}")


def test_13_zero_hardcoded_container_paths_in_code_and_outputs() -> None:
    forbidden = ("/" + "working_dir", "/" + "tmp/", "/" + "content/drive")
    for pf in sorted(_pkg_src_dir().glob("*.py")):
        txt = pf.read_text(encoding="utf-8")
        for pat in forbidden:
            _check(pat not in txt, f"Hardcoded container path {pat!r} found in {pf.name}")
    for of in sorted(_out_dir().rglob("*")):
        if of.is_file() and of.suffix in {".json", ".jsonl", ".csv"}:
            txt = of.read_text(encoding="utf-8", errors="replace")
            for pat in forbidden:
                _check(pat not in txt, f"Hardcoded container path {pat!r} leaked into {of.name}")


def test_14_master_summary_consistency() -> None:
    ms = _strict_json_load(_out_dir() / "rOnc_W2_Master_Summary.json")
    _check(ms["n_wave2_studies_planned"] == 20 and ms["n_wave2_studies_completed"] == 20, "Wave-2 count != 20")
    _check(ms["n_wave2_rigor_s1_gold"] == 20, "Wave-2 S1_GOLD count != 20")
    _check(ms["unified_programme_total_studies"] == 41, "Unified total != 41")
    _check(len(ms["studies_index"]) == 20, "studies_index len != 20")
