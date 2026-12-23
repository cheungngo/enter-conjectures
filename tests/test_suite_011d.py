"""Dual-mode (zero bare-assert) pytest suite for Programme EC-2026 Suite 011D v1.0.0 (33 studies)."""

from __future__ import annotations

import ast
import json
from pathlib import Path

import networkx as nx
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RES = REPO_ROOT / "results" / "011D"
ALL_33 = ["011Dv0"] + [f"011Dv{chr(ord('A') + i)}" for i in range(26)] + [
    "011DvAA", "011DvAB", "011DvAC", "011DvAD", "011DvAE", "011DvAF"
]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_01_all_33_witnesses_strict_rfc8259() -> None:
    for sid in ALL_33:
        wp = RES / sid / f"{sid}_witness.json"
        _check(wp.exists(), f"Missing witness {wp}")
        raw = wp.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {sid}")
        w = json.loads(raw)
        json.dumps(w, allow_nan=False)
        _check(w["study_id"] == sid, f"study_id mismatch: {w['study_id']} != {sid}")
        _check(w["public_data_only"] is True, f"public_data_only false in {sid}")
        _check(w["synthetic_biological_observations"] is False, f"synthetic true in {sid}")
        _check(w["bar_increment"] == 0, f"bar_increment != 0 in {sid}")


def test_02_frozen_48_modules_no_label_drift() -> None:
    d = json.loads((RES / "011Dv0" / "011D_FROZEN_48_MODULES.json").read_text(encoding="utf-8"))
    mods = d["modules"]
    _check(len(mods) == 48, f"Expected 48 modules, got {len(mods)}")
    _check("Astrocyte" in mods["R01"]["name"], f"Unexpected R01: {mods['R01']['name']}")
    _check("Complement" in mods["R03"]["name"], f"Unexpected R03: {mods['R03']['name']}")


def test_03_40_forensic_audits_pass() -> None:
    df = pd.read_csv(RES / "011DvAE" / "011DvAE_40_forensic_audits.csv")
    _check(len(df) == 40, f"Expected 40 forensic audits, got {len(df)}")
    _check(bool((df["status"] == "PASS").all()), "Not all 40 forensic audits passed")


def test_04_64_hypotheses_adjudicated() -> None:
    df = pd.read_csv(RES / "011DvAF" / "011DvAF_64_hypothesis_adjudication.csv")
    _check(len(df) == 64, f"Expected 64 hypotheses, got {len(df)}")
    valid_v = {"SUPPORTED", "PARTIALLY_SUPPORTED", "REFUTED", "INCONCLUSIVE_STAGE2_SENTINEL"}
    _check(set(df["verdict"]).issubset(valid_v), f"Invalid verdicts: {set(df['verdict']) - valid_v}")


def test_05_graphml_atlas_and_6_figures() -> None:
    G = nx.read_graphml(RES / "011DvAF" / "011DvAF_master_evidence_atlas.graphml")
    _check(G.number_of_nodes() >= 150, f"Expected >=150 GraphML nodes, got {G.number_of_nodes()}")
    _check(G.number_of_edges() >= 100, f"Expected >=100 GraphML edges, got {G.number_of_edges()}")
    figs = sorted((RES / "figures").glob("Fig*.png"))
    _check(len(figs) == 6, f"Expected 6 figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 20000, f"Figure too small: {f.name}")


def test_06_compartment_quarantine_and_sentinels() -> None:
    wad = json.loads((RES / "011DvAD" / "011DvAD_witness.json").read_text(encoding="utf-8"))
    _check(wad["key_metrics"]["compartment_quarantine_enforced"] is True, "Blood quarantine not enforced")
    wu = json.loads((RES / "011DvU" / "011DvU_witness.json").read_text(encoding="utf-8"))
    _check(any("bot_MISS" in s for s in wu["typed_sentinels"]), "Missing bot_MISS sentinel in 011DvU")
    waa = json.loads((RES / "011DvAA" / "011DvAA_witness.json").read_text(encoding="utf-8"))
    _check(any("bot_MISS" in s for s in waa["typed_sentinels"]), "Missing bot_MISS sentinel in 011DvAA")


def test_07_portability_dual_schema_manifest_and_notebook_ast() -> None:
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_011d"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 9, f"Expected 9 files in suite_011d/ (__init__ + 8 modules), got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        _check(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in {py.name}")
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden path {bad!r} in {py.name}")

    nb = json.loads((REPO_ROOT / "notebooks" / "Programme_011D_33Studies.ipynb").read_text(encoding="utf-8"))
    for i, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") == "code":
            s = "".join(cell.get("source", []))
            tree = ast.parse(s)
            _check(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in notebook cell {i}")
            for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
                _check(bad not in s, f"Forbidden path {bad!r} in notebook cell {i}")

    mf = json.loads((RES / "011D_SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    _check(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Missing dual-schema tag")
    _check(
        mf.get("n_files") == 81 and len(mf.get("sha256", {})) == 81 and len(mf.get("entries", [])) == 81,
        "Dual-schema count mismatch",
    )


def test_08_grader_v253_drift63_and_connections_ingestion() -> None:
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.extractors import _extract_011d
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(ec.__version__ == "77.0.0", f"Expected v69.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.61.0", f"Expected grader v2.53.0, got {ecg.__version__}")
    _check("011D" in ec.__suites__, "011D missing from __suites__")
    recs = _extract_011d(REPO_ROOT)
    _check(len(recs) == 33, f"Expected 33 Suite 011D records, got {len(recs)}")
    drifts = {d.issue_id for d in audit_legacy_drift(REPO_ROOT)}
    _check("DRIFT-63" in drifts, "DRIFT-63 missing from audit_legacy_drift")
