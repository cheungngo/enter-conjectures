"""Dual-mode (python3 & python3 -O) verification suite for Programme EC-2026 Suite 110A (v20.0.0)."""
from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_110A = REPO_ROOT / "results" / "110A"
PKG_110A = REPO_ROOT / "src" / "enter_conjectures" / "suite_110a"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _reject_nan(tok: str):
    raise ValueError(f"Non-RFC8259 token: {tok}")


def test_110a_all_13_study_jsons_and_rfc8259_strict():
    study_jsons = sorted((RES_110A / "study_json").glob("110A*.json"))
    _check(len(study_jsons) == 13, f"Expected 13 study JSONs (110Av0 + 110AvA-110AvL), got {len(study_jsons)}")
    ids = set()
    for jf in study_jsons:
        d = json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject_nan)
        ids.add(d["study_id"])
    expected = {"110Av0"} | {f"110Av{chr(ord('A') + i)}" for i in range(12)}
    _check(ids == expected, f"Study ID mismatch: missing={expected - ids}, extra={ids - expected}")


def test_110a_bot_miss_ledger_zero_imputed_false():
    ledger = json.loads((RES_110A / "110A_BOT_MISS_LEDGER.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    witnesses = ledger if isinstance(ledger, list) else ledger.get("witnesses", ledger.get("bot_miss_witnesses", []))
    _check(len(witnesses) == 12, f"Expected 12 bot_MISS witnesses, got {len(witnesses)}")
    for w in witnesses:
        _check(w.get("imputed_as_zero") is False, f"Witness imputed_as_zero must be False: {w}")


def test_110a_figures_and_dependency_graph_present():
    figs = sorted((RES_110A / "figures").glob("fig*.png"))
    _check(len(figs) == 8, f"Expected 8 300-DPI PNG figures, got {len(figs)}")
    for fp in figs:
        _check(fp.stat().st_size > 20_000, f"Figure too small: {fp.name}")
    _check((RES_110A / "110A_DATASET_DEPENDENCY_GRAPH.graphml").is_file(), "Missing dependency graphml")


def test_110a_forensic_fixes_a10_1_and_a10_2():
    d_ava = json.loads((RES_110A / "study_json" / "110AvA_linc03112_locus_brain_retina.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    _check(d_ava["gtex_v10_check"]["present"] is True, "110AvA GTEx v10 presence must be True")
    _check(d_ava.get("forensic_audit_v20", {}).get("fix_id") == "A10-1", "Missing A10-1 audit annotation")
    df_ev = pd.read_csv(RES_110A / "110A_MASTER_EVIDENCE_MATRIX.csv")
    ava_rat = str(df_ev.loc[df_ev["study_id"] == "110AvA", "cap_rationale"].iloc[0])
    _check("GTEx v8/v10" not in ava_rat and "present in GTEx v10" in ava_rat, f"110AvA cap_rationale not updated: {ava_rat}")

    d_avk = json.loads((RES_110A / "study_json" / "110AvK_hippo_nanobody_sponge_histidine.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    _check(d_avk.get("k2_sponge_histidine_steps_true_verified") == 0, "110AvK.2 verified true histidine steps must be 0")
    _check(d_avk.get("forensic_audit_v20", {}).get("fix_id") == "A10-2", "Missing A10-2 audit annotation")


def test_110a_sha256_manifest_dual_schema_integrity():
    mf = json.loads((RES_110A / "SHA256_MANIFEST_110A.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    _check(mf["n_files"] >= 45, f"Expected >= 45 sealed files, got {mf['n_files']}")
    _check("files" in mf and "sha256" in mf, "Manifest must include both files and sha256 maps")
    for rel, meta in mf["files"].items():
        fp = RES_110A / rel
        _check(fp.is_file(), f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual == meta["sha256"], f"SHA-256 mismatch for {rel}")


def test_110a_package_ast_and_notebook_portability():
    py_files = sorted(PKG_110A.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 python modules in suite_110a, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ("/content/drive", "MyDrive"):
            _check(bad not in txt, f"Hardcoded Drive path {bad} in {pf.name}")

    nb_path = REPO_ROOT / "notebooks" / "Programme_110A_12Studies.ipynb"
    _check(nb_path.is_file(), "Missing Programme_110A_12Studies.ipynb")
    nb_raw = nb_path.read_text(encoding="utf-8")
    for bad in ("/content/drive", "MyDrive"):
        _check(bad not in nb_raw, f"Hardcoded Drive path {bad} in notebook")
    nb = json.loads(nb_raw, parse_constant=_reject_nan)
    _check(len(nb["cells"]) == 19, f"Expected 19 notebook cells, got {len(nb['cells'])}")
