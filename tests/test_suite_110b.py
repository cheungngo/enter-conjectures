"""Dual-mode (python3 & python3 -O) verification suite for Programme EC-2026 Suite 110B (v22.0.0)."""
from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
RES_110B = REPO / "results" / "110B"
SRC_110B = REPO / "src" / "enter_conjectures" / "suite_110b"
NB_110B = REPO / "notebooks" / "Programme_110B_12Studies.ipynb"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_110b_all_13_study_jsons_and_strict_rfc8259() -> None:
    expected = [
        "110Bv0", "110BvA", "110BvB", "110BvC", "110BvD", "110BvE", "110BvF",
        "110BvG", "110BvH", "110BvI", "110BvJ", "110BvK", "110BvL",
    ]
    sj_dir = RES_110B / "study_json"
    _check(sj_dir.is_dir(), "Missing results/110B/study_json directory")
    for sid in expected:
        p = sj_dir / f"{sid}.json"
        _check(p.is_file(), f"Missing study JSON: {p}")
        data = json.loads(p.read_text(encoding="utf-8"), parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}")
        _check("evidence" in data and isinstance(data["evidence"], dict), f"Missing evidence dict in {sid}")


def test_110b_bot_miss_ledger_and_assets() -> None:
    bm = json.loads((RES_110B / "110B_BOT_MISS_LEDGER.json").read_text(encoding="utf-8"))
    entries = bm.get("entries", bm if isinstance(bm, list) else [])
    _check(len(entries) == 16, f"Expected 16 bot_MISS witnesses, got {len(entries)}")
    for e in entries:
        _check(e.get("imputed_as_zero") is False, f"bot_MISS witness imputed as zero: {e}")
    figs = sorted((RES_110B / "figures").glob("fig*.png"))
    _check(len(figs) == 14, f"Expected 14 figures, got {len(figs)}")
    tables = [p for p in (RES_110B / "tables").iterdir() if p.suffix in {".csv", ".tsv"}]
    _check(len(tables) == 18, f"Expected 18 tables, got {len(tables)}")
    _check((RES_110B / "110B_DATASET_DEPENDENCY_GRAPH.graphml").is_file(), "Missing GraphML dependency graph")


def test_110b_dual_schema_sha256_manifest() -> None:
    man_path = RES_110B / "SHA256_MANIFEST_110B.json"
    man = json.loads(man_path.read_text(encoding="utf-8"))
    files_map = man.get("files", {})
    sha_map = man.get("sha256", {})
    _check(len(files_map) >= 53, f"Expected >=53 sealed files, got {len(files_map)}")
    _check(len(sha_map) == len(files_map), "Dual-schema files vs sha256 length mismatch")
    for rel, expected in files_map.items():
        p = RES_110B / rel
        _check(p.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        _check(actual == expected, f"SHA-256 mismatch for {rel}")


def test_110b_b10_1_zero_hardcoded_paths_and_strict_json_in_src() -> None:
    py_files = sorted(SRC_110B.glob("*.py"))
    _check(len(py_files) == 10, f"Expected 10 modules in suite_110b, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden hardcoded path {bad!r} in {py.name}")
        if py.name in {"fetch_data.py", "fetch_gpls.py"}:
            _check("allow_nan=False" in txt, f"Missing allow_nan=False in {py.name}")


def test_110b_b10_2_linc03112_and_110bvk_audit_fixes() -> None:
    cw = pd.read_csv(RES_110B / "tables" / "110BvA_par1_identifier_crosswalk.tsv", sep="\t")
    linc = cw[cw["target_symbol"] == "LINC03112"]
    _check(len(linc) == 1, "Expected 1 LINC03112 row in crosswalk")
    note = str(linc.iloc[0]["note"])
    _check("present in GENCODE v39" in note and "absent in GENCODE v26/v39" not in note, f"Stale LINC03112 note: {note}")

    d_a = json.loads((RES_110B / "study_json" / "110BvA.json").read_text(encoding="utf-8"))
    _check(d_a.get("forensic_audit_v22", {}).get("drift_id") == "DRIFT-16", "Missing DRIFT-16 audit in 110BvA.json")

    d_k = json.loads((RES_110B / "study_json" / "110BvK.json").read_text(encoding="utf-8"))
    fa_k = d_k.get("forensic_audit_v22", {})
    _check(fa_k.get("phipson_smyth_perm_p_floor_applied_in_code") is True, "Missing Phipson-Smyth audit in 110BvK.json")
    _check(fa_k.get("gse117525_spliceosome_phipson_smyth_perm_p", 0) > 0, "Expected positive Phipson-Smyth floor")

    t4 = (SRC_110B / "track4_resilience_atlas.py").read_text(encoding="utf-8")
    _check("/ (n_perm + 1)" in t4, "Missing Phipson-Smyth (k+1)/(n_perm+1) formula in track4_resilience_atlas.py")
    core = (SRC_110B / "core_110b.py").read_text(encoding="utf-8")
    _check("ATP5A1" in core and "ATP5O" in core, "Missing legacy ATP_Synthase HGNC aliases in core_110b.py")


def test_110b_b10_3_portable_notebook_ast() -> None:
    _check(NB_110B.is_file(), "Missing Programme_110B_12Studies.ipynb")
    raw = NB_110B.read_text(encoding="utf-8")
    _check("/content/drive" not in raw and "MyDrive" not in raw, "Hardcoded Colab Drive path found in 110B notebook")
    nb = json.loads(raw)
    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    _check(len(code_cells) >= 8, f"Expected >=8 code cells in 110B notebook, got {len(code_cells)}")
    for idx, c in enumerate(code_cells):
        ast.parse("".join(c.get("source", [])))


def test_110b_key_empirical_metrics_preserved() -> None:
    d_f = json.loads((RES_110B / "study_json" / "110BvF.json").read_text(encoding="utf-8"))
    _check(d_f["evidence"]["verdict"] == "REPLICATED_TRANSCRIPTIONAL_COUPLING", "110BvF verdict mismatch")
    d_j = json.loads((RES_110B / "study_json" / "110BvJ.json").read_text(encoding="utf-8"))
    _check(d_j["evidence"]["verdict"] == "INDEPENDENTLY_REPLICATED_MUSCLE_REVERSAL", "110BvJ verdict mismatch")
    d_l = json.loads((RES_110B / "study_json" / "110BvL.json").read_text(encoding="utf-8"))
    _check(d_l["evidence"]["score"] == 100.0, "110BvL flagship score mismatch")


def test_110b_cli_runner_exists_and_valid() -> None:
    cli = REPO / "studies" / "110B_run_suite.py"
    _check(cli.is_file(), "Missing studies/110B_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))
