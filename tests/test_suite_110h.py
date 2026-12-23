"""Suite 110H (110H-R1) — Zero-Bare-Assert Dual-Mode Verification Test Suite (standard & python3 -O)."""
from __future__ import annotations

import ast
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_110h.config import (
    ALL_36_STUDY_IDS,
    BAR_INCREMENT,
    EVIDENCE_DIMENSIONS_28,
    ORIGINAL_075_CLAIMS_14,
    PARADOXES_12,
    TARGETS_50,
    VALID_ADJUDICATION_STATES,
    VALID_EVIDENCE_TIERS,
    VALID_PARADOX_CLASSES,
)
from enter_conjectures.suite_110h.provenance import InvariantViolation, require

RESULTS_ROOT = ROOT / "results" / "110H"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_bar_increment_zero_and_require_active_under_optimize() -> None:
    _check(BAR_INCREMENT == 0, f"Expected BAR_INCREMENT == 0, got {BAR_INCREMENT}")
    require(True, "should pass")
    with pytest.raises(InvariantViolation):
        require(False, "must raise even under python3 -O")


def test_all_36_study_envelopes_strict_rfc8259_and_two_axis() -> None:
    for sid in ALL_36_STUDY_IDS:
        p = RESULTS_ROOT / sid / f"{sid}_results.json"
        _check(p.exists(), f"Missing envelope: {p}")
        raw = p.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {sid}")
        data = json.loads(raw)
        _check(data["study_id"] == sid, f"study_id mismatch: {data['study_id']} != {sid}")
        _check(data["bar_increment"] == 0, f"Non-zero bar_increment in {sid}")
        _check(data["governance"] == "ENTER-SIS-4.4", f"Unexpected governance in {sid}")
        grade = data["two_axis_grade"]
        _check(0 <= int(grade["axis_a_execution_rigor_0_100"]) <= 100, f"Axis A out of range in {sid}")
        _check(grade["axis_b_scientific_evidence_tier"] in VALID_EVIDENCE_TIERS, f"Invalid tier in {sid}")
        _check(grade["scientific_verdict"] in VALID_ADJUDICATION_STATES, f"Invalid verdict in {sid}")


def test_frozen_36_modules_and_cgr_inspired_labels() -> None:
    p = RESULTS_ROOT / "ledgers" / "110H_FROZEN_MODULES.json"
    _check(p.exists(), "Missing 110H_FROZEN_MODULES.json")
    data = json.loads(p.read_text(encoding="utf-8"))
    mods = data["modules"] if isinstance(data, dict) and "modules" in data else data
    _check(len(mods) == 36, f"Expected 36 modules, got {len(mods)}")
    items = list(mods.items()) if isinstance(mods, dict) else [(m["module_id"], m) for m in mods]
    h_mods = [v for k, v in items if str(k).startswith("H")]
    _check(len(h_mods) == 16, f"Expected 16 H-modules, got {len(h_mods)}")
    for m in h_mods:
        _check("CGR_INSPIRED" in json.dumps(m).upper(), f"Missing CGR_INSPIRED tag in {m}")


def test_1400_cell_typed_evidence_atlas_zero_missing_as_zero() -> None:
    p_tsv = RESULTS_ROOT / "atlas" / "110H_EVIDENCE_ATLAS_1400.tsv"
    p_json = RESULTS_ROOT / "atlas" / "110H_EVIDENCE_ATLAS_1400.json"
    _check(p_tsv.exists() and p_json.exists(), "Missing 1400-cell atlas files")
    df = pd.read_csv(p_tsv, sep="\t")
    _check(len(df) == 1400, f"Expected 1400 cells, got {len(df)}")
    _check(df["gene"].nunique() == len(TARGETS_50), "Target count mismatch")
    _check(df["dimension"].nunique() == len(EVIDENCE_DIMENSIONS_28), "Dimension count mismatch")
    miss = df[df["status"] == "MISSING"]
    _check(len(miss) > 0, "Expected typed MISSING cells")
    _check(bool(miss["missing_evidence_code"].notna().all()), "Untyped missing cell found")
    jdata = json.loads(p_json.read_text(encoding="utf-8"))
    _check(jdata["missing_as_zero_count"] == 0, "missing_as_zero_count must be 0")


def test_paradox_ledger_and_falsification_ledger() -> None:
    df_p = pd.read_csv(RESULTS_ROOT / "ledgers" / "110H_PARADOX_LEDGER.tsv", sep="\t")
    _check(len(df_p) == len(PARADOXES_12) == 12, f"Expected 12 paradoxes, got {len(df_p)}")
    _check(set(df_p["paradox_class"]).issubset(VALID_PARADOX_CLASSES), "Invalid paradox class")

    df_f = pd.read_csv(RESULTS_ROOT / "ledgers" / "110H_FALSIFICATION_LEDGER.tsv", sep="\t")
    c_rows = df_f[df_f["entity_type"] == "ORIGINAL_075_MND_CLAIM"]
    s_rows = df_f[df_f["entity_type"] == "SUITE_110H_STUDY"]
    _check(len(c_rows) == len(ORIGINAL_075_CLAIMS_14) == 14, f"Expected 14 claims, got {len(c_rows)}")
    _check(len(s_rows) == 36, f"Expected 36 study rows, got {len(s_rows)}")
    _check(set(df_f["adjudicated_state"]).issubset(VALID_ADJUDICATION_STATES), "Invalid adjudicated state")


def test_both_graphml_provenance_graphs_valid_xml() -> None:
    for name in ["110H_DONOR_DEPENDENCY_GRAPH.graphml", "110H_STUDY_DEPENDENCY_GRAPH.graphml"]:
        p = RESULTS_ROOT / "ledgers" / name
        _check(p.exists(), f"Missing {name}")
        tree = ET.parse(p)
        _check(tree.getroot().tag.endswith("graphml"), f"Invalid GraphML root in {name}")


def test_24_figures_300dpi_png_present() -> None:
    figs = sorted((RESULTS_ROOT / "figures").glob("Fig*.png"))
    _check(len(figs) == 24, f"Expected 24 PNG figures, got {len(figs)}")
    for f in figs:
        raw = f.read_bytes()
        _check(len(raw) > 10_000, f"Figure too small: {f.name}")
        _check(raw[:8] == b"\x89PNG\r\n\x1a\n", f"Invalid PNG header: {f.name}")


def test_sha256_manifest_100pct_integrity() -> None:
    mf = RESULTS_ROOT / "manifests" / "110H_MANIFEST_SHA256.txt"
    _check(mf.exists(), "Missing 110H_MANIFEST_SHA256.txt")
    lines = [ln.strip() for ln in mf.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) >= 80, f"Expected >=80 manifest lines, got {len(lines)}")
    for ln in lines:
        expected_hash, rel = ln.split("  ", 1)
        fp = RESULTS_ROOT / rel
        _check(fp.exists(), f"Manifest file missing: {rel}")
        actual_hash = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_hash == expected_hash, f"SHA-256 mismatch for {rel}")


def test_live_empirical_anchors() -> None:
    d_x = json.loads((RESULTS_ROOT / "110HvX" / "110HvX_results.json").read_text(encoding="utf-8"))["summary"]
    _check(d_x["n_proteins_shared"] >= 2800, "Expected >=2800 shared Olink proteins")
    _check(d_x["replicated_fdr05_same_direction"] >= 15, "Expected >=15 replicated Olink proteins")

    d_y = json.loads((RESULTS_ROOT / "110HvY" / "110HvY_results.json").read_text(encoding="utf-8"))["summary"]
    _check(d_y["auroc_als_vs_healthy"] > d_y["auroc_als_vs_mimics"], "Expected mimic specificity drop")

    d_ad = json.loads((RESULTS_ROOT / "110HvAD" / "110HvAD_results.json").read_text(encoding="utf-8"))["summary"]
    _check(d_ad["n_with_live_ot_als_association"] >= 30, "Expected >=30 Open Targets ALS associations")

    d_ae = json.loads((RESULTS_ROOT / "110HvAE" / "110HvAE_results.json").read_text(encoding="utf-8"))["summary"]
    _check(d_ae["n_interventional_trials_audited"] == 500, "Expected 500 ClinicalTrials.gov v2 ALS trials")

    d_af = json.loads((RESULTS_ROOT / "110HvAF" / "110HvAF_results.json").read_text(encoding="utf-8"))["summary"]
    _check(d_af["faers_background_total_reports"] > 20_000_000, "Expected >20M FAERS background reports")
    _check(d_af["drug_ps_totals"]["RILUZOLE"] > 1000, "Expected >1000 Riluzole PS reports")


def test_portability_dual_schema_manifest_zero_asserts_and_notebook_ast() -> None:
    m256 = json.loads((RESULTS_ROOT / "SHA256_MANIFEST_110H.json").read_text(encoding="utf-8"))
    _check(m256.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Expected dual-schema 2.0, got {m256.get('schema')}")
    _check(isinstance(m256.get("entries"), list) and len(m256["entries"]) == m256["n_files"], "entries mismatch")
    for rel, meta in m256["files"].items():
        fp = RESULTS_ROOT / rel
        _check(fp.is_file() and hashlib.sha256(fp.read_bytes()).hexdigest() == meta["sha256"], f"Dual manifest mismatch: {rel}")

    for pyf in list((ROOT / "src" / "enter_conjectures" / "suite_110h").glob("*.py")) + [Path(__file__)]:
        txt = pyf.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pyf.name}")
        if pyf != Path(__file__):
            _check(not re.search(r"(/tmp/|/content/drive|/working_dir/)", txt), f"Hardcoded path in {pyf.name}")

    nb = json.loads((ROOT / "notebooks" / "Programme_110H_36Studies.ipynb").read_text(encoding="utf-8"))
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        _check(not re.search(r"(/tmp/|/content/drive|/working_dir/)", src), f"Hardcoded path in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            clean = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
            ast.parse(clean)


def test_grader_v245_ingests_suite_110h_and_drift55() -> None:
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift
    from enter_conjectures_grader.extractors import _extract_110h

    _check(ec.__version__ == "67.0.0", f"Expected ec version 60.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.52.0", f"Expected grader version 2.45.0, got {ecg.__version__}")
    _check("110H" in ec.__suites__, "110H missing from __suites__")
    recs = _extract_110h(ROOT)
    _check(len(recs) == 36, f"Expected 36 Suite 110H records, got {len(recs)}")
    drifts = {d.issue_id for d in audit_legacy_drift(ROOT)}
    _check("DRIFT-55" in drifts, "DRIFT-55 missing from audit_legacy_drift")
