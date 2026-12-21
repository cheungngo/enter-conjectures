"""Dual-mode offline verification suite for Programme EC-2026 Suite 110D (zero bare asserts)."""

from __future__ import annotations

import json
import math
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import pytest

from enter_conjectures.suite_110d.governance import compute_adjudication_score, sha256_file

WORK_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = WORK_DIR / "results" / "110D"

STUDY_FILES = [
    "110Dv0_preflight_manifest.json",
    "110DvA_summary.json",
    "110DvB_summary.json",
    "110DvC_summary.json",
    "110DvD_summary.json",
    "110DvE_summary.json",
    "110DvF_summary.json",
    "110DvG_summary.json",
    "110DvH_summary.json",
    "110DvI_summary.json",
    "110DvJ_summary.json",
    "110DvK_summary.json",
    "110DvL_summary.json",
]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _walk_no_nan(obj: object, path: str = "$") -> None:
    if isinstance(obj, float):
        _check(math.isfinite(obj), f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _walk_no_nan(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _walk_no_nan(v, f"{path}[{i}]")


def test_all_13_study_jsons_exist_and_strict_rfc8259() -> None:
    for fname in STUDY_FILES:
        p = RESULTS_DIR / fname
        _check(p.exists(), f"Missing study JSON: {fname}")
        raw = p.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {fname}")
        data = json.loads(raw)
        _walk_no_nan(data, fname)
        gov = data.get("governance", {})
        _check(gov.get("PUBLIC_DATA_ONLY") is True, f"PUBLIC_DATA_ONLY not True in {fname}")
        _check(gov.get("CONTROLLED_ACCESS_DATA") is False, f"CONTROLLED_ACCESS_DATA not False in {fname}")
        _check(gov.get("SYNTHETIC_BIOLOGICAL_OBSERVATIONS") is False, f"SYNTHETIC_BIOLOGICAL_OBSERVATIONS not False in {fname}")
        _check(gov.get("MISSING_AS_ZERO") is False, f"MISSING_AS_ZERO not False in {fname}")
        _check(gov.get("BAR_INCREMENT") == 0, f"BAR_INCREMENT != 0 in {fname}")


def test_bot_miss_ledger_integrity() -> None:
    p = RESULTS_DIR / "110D_BOT_MISS_LEDGER.json"
    _check(p.exists(), "Missing 110D_BOT_MISS_LEDGER.json")
    data = json.loads(p.read_text(encoding="utf-8"))
    misses = data.get("bot_misses", [])
    _check(len(misses) >= 10, f"Expected >=10 explicit bot_MISS witnesses, found {len(misses)}")
    for m in misses:
        _check(m.get("imputed_as_zero") is False, f"bot_MISS imputed_as_zero violation: {m}")
        _check(m.get("evidence_eligible") is False, f"bot_MISS evidence_eligible violation: {m}")
        _check(str(m.get("sentinel", "")).startswith("bot_MISS["), f"Invalid sentinel format: {m}")


def test_claim_closure_and_adjudication_formula() -> None:
    p = RESULTS_DIR / "110D_075_CLAIM_CLOSURE.csv"
    _check(p.exists(), "Missing 110D_075_CLAIM_CLOSURE.csv")
    df = pd.read_csv(p)
    _check(len(df) == 14, f"Expected 14 adjudicated 075_MND claims, found {len(df)}")
    for _, row in df.iterrows():
        expected = compute_adjudication_score(
            float(row["D_directness"]),
            float(row["R_replication"]),
            float(row["Q_quality"]),
            float(row["C_causal"]),
            float(row["S_specificity"]),
        )
        _check(abs(float(row["E_score"]) - expected) < 0.05, f"Score mismatch for {row['claim_id']}: {row['E_score']} vs {expected}")


def test_two_axis_master_evidence_matrix() -> None:
    p = RESULTS_DIR / "110D_MASTER_EVIDENCE_MATRIX.csv"
    _check(p.exists(), "Missing 110D_MASTER_EVIDENCE_MATRIX.csv")
    df = pd.read_csv(p)
    _check(len(df) == 13, f"Expected 13 studies in master evidence matrix, found {len(df)}")
    _check(bool(df["public_data_only"].all()), "Not all studies marked public_data_only=True")
    _check(not bool(df["synthetic_obs"].any()), "Found synthetic_obs=True in master evidence matrix")


def test_dependency_graphml_valid_xml() -> None:
    p = RESULTS_DIR / "110D_DATASET_DEPENDENCY_GRAPH.graphml"
    _check(p.exists(), "Missing 110D_DATASET_DEPENDENCY_GRAPH.graphml")
    tree = ET.parse(p)
    root = tree.getroot()
    nodes = [el for el in root.iter() if el.tag.endswith("node")]
    edges = [el for el in root.iter() if el.tag.endswith("edge")]
    _check(len(nodes) >= 35, f"Expected >=35 GraphML nodes, found {len(nodes)}")
    _check(len(edges) >= 40, f"Expected >=40 GraphML edges, found {len(edges)}")


def test_figures_and_sha256_manifest() -> None:
    fig_dir = RESULTS_DIR / "figures"
    pngs = sorted(fig_dir.glob("*.png"))
    _check(len(pngs) >= 10, f"Expected >=10 300-DPI PNG figures, found {len(pngs)}")
    for f in pngs:
        _check(f.stat().st_size > 25_000, f"Figure too small/corrupt: {f.name}")

    mpath = RESULTS_DIR / "SHA256_MANIFEST_110D.json"
    _check(mpath.exists(), "Missing SHA256_MANIFEST_110D.json")
    mdata = json.loads(mpath.read_text(encoding="utf-8"))
    files = mdata.get("files", [])
    _check(len(files) >= 50, f"Expected >=50 sealed output files, found {len(files)}")
    for rec in files:
        fp = RESULTS_DIR / rec["relative_path"]
        _check(fp.exists(), f"Manifest file missing: {rec['relative_path']}")
        _check(sha256_file(fp) == rec["sha256"], f"SHA-256 mismatch for {rec['relative_path']}")


def test_key_empirical_invariants() -> None:
    # 110DvA reconciled 66 -> 64 donors
    dva = json.loads((RESULTS_DIR / "110DvA_summary.json").read_text(encoding="utf-8"))
    _check(dva["n_geo_records"] == 66 and dva["n_unique_donors_reconciled"] == 64, "110DvA donor reconciliation mismatch")
    # 110DvB modality separation sums to 255
    dvb = json.loads((RESULTS_DIR / "110DvB_summary.json").read_text(encoding="utf-8"))
    _check(sum(dvb["modality_breakdown"].values()) == 255, "110DvB modality breakdown does not sum to 255")
    # 110DvG zero-leakage subject overlap == 0 and mimics present
    dvg = json.loads((RESULTS_DIR / "110DvG_summary.json").read_text(encoding="utf-8"))
    _check(dvg["zero_leakage_ml_benchmark"]["subject_overlap_count"] == 0, "110DvG subject overlap != 0")
    _check(dvg["gse112680_counts"].get("MIM") == 75, "110DvG expected 75 ALS mimics in GSE112680")
    # 110DvJ raw counts used (DRIFT-16) and 11 NMN vs 12 Placebo
    dvj = json.loads((RESULTS_DIR / "110DvJ_summary.json").read_text(encoding="utf-8"))
    _check(dvj["drift_16_raw_counts_used_not_vst"] is True, "110DvJ DRIFT-16 flag violation")
    _check(dvj["nmn_paired_basal_subjects"] == {"NMN": 11, "Placebo": 12}, "110DvJ NMN participant count mismatch")


def test_110d_d10_1_zero_hardcoded_paths_and_strict_json_in_src() -> None:
    import ast
    src_dir = WORK_DIR / "src" / "enter_conjectures" / "suite_110d"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 10, f"Expected 10 modules in suite_110d, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden hardcoded path {bad!r} in {py.name}")
    trans_txt = (src_dir / "study_110dv_trans.py").read_text(encoding="utf-8")
    _check("allow_nan=False" in trans_txt, "Missing allow_nan=False in study_110dv_trans.py")


def test_110d_d10_2_portable_notebook_ast_and_dual_manifest() -> None:
    import ast
    nb_path = WORK_DIR / "notebooks" / "Programme_110D_12Studies.ipynb"
    _check(nb_path.is_file(), "Missing Programme_110D_12Studies.ipynb")
    raw = nb_path.read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/tmp/enter-genomics", "/content/drive", "MyDrive"]:
        _check(bad not in raw, f"Forbidden hardcoded path {bad!r} in 110D notebook")
    nb = json.loads(raw)
    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    _check(len(code_cells) >= 8, f"Expected >=8 code cells in 110D notebook, got {len(code_cells)}")
    for c in code_cells:
        ast.parse("".join(c.get("source", [])))
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_110D.json").read_text(encoding="utf-8"))
    _check(isinstance(man.get("sha256"), dict) and len(man["sha256"]) == len(man.get("files", [])), "Dual-schema sha256 map mismatch")


def test_110d_cli_runner_exists_and_valid() -> None:
    import ast
    cli = WORK_DIR / "studies" / "110D_run_suite.py"
    _check(cli.is_file(), "Missing studies/110D_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))
