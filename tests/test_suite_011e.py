#!/usr/bin/env python3
"""Dual-mode pytest suite for Programme EC-2026 Suite 011E v2.0.0 (011E-R2, 60 studies, v78.0.0)."""

from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "011E"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_011e"
CONFIG_CGR = REPO_ROOT / "configs" / "011E" / "cgr_v2_synapse_ledger.json"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_011E_v2_60Studies.ipynb"
FORBIDDEN_PATHS = ("/tmp/", "/content/", "/working_dir/")

EXPECTED_STUDY_IDS = (
    ["011Ev0"]
    + [f"011Ev{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    + [f"011EvA{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    + [f"011EvB{chr(c)}" for c in range(ord("A"), ord("G") + 1)]
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_011e_all_60_study_witnesses_exist_and_strict_json():
    _check(len(EXPECTED_STUDY_IDS) == 60, f"Expected 60 study IDs, got {len(EXPECTED_STUDY_IDS)}")
    for sid in EXPECTED_STUDY_IDS:
        wp = RESULTS_DIR / sid / f"{sid}_witness.json"
        _check(wp.exists(), f"Missing witness JSON for {sid}: {wp}")
        raw = wp.read_text(encoding="utf-8")
        for bad_tok in (": NaN", ": Infinity", ": -Infinity", "[NaN", ", NaN"):
            _check(bad_tok not in raw, f"Non-RFC8259 token {bad_tok!r} in {wp}")
        parsed = json.loads(raw)
        _check(parsed.get("study_id") == sid, f"study_id mismatch in {wp}: {parsed.get('study_id')}")


def test_011e_72_module_bermr_lock_and_cgr_v2_synapse_ledger():
    ml = json.loads((RESULTS_DIR / "011Ev0" / "011E_MODULE_LOCK.json").read_text(encoding="utf-8"))
    _check(len(ml["modules"]) == 72, f"Expected 72 BERM-R modules, got {len(ml['modules'])}")
    all_genes = {g for v in ml["modules"].values() for g in v["genes"]}
    _check(len(all_genes) == 1403, f"Expected 1,403 unique BERM-R genes, got {len(all_genes)}")

    cgr = json.loads(CONFIG_CGR.read_text(encoding="utf-8"))
    _check(len(cgr["backbone_sets"]) == 24, f"Expected 24 CGR-v2 backbone sets, got {len(cgr['backbone_sets'])}")
    cgr_genes = {g for v in cgr["backbone_sets"].values() for g in v["genes"]}
    _check(len(cgr_genes) == 1213, f"Expected 1,213 unique CGR-v2 genes, got {len(cgr_genes)}")


def test_011e_76_forensic_audits_and_124_hypotheses():
    df_w = pd.read_csv(RESULTS_DIR / "011EvAY" / "011EvAY_76_forensic_audits_W01_W76.csv")
    _check(len(df_w) == 76, f"Expected 76 forensic audits, got {len(df_w)}")
    n_pass = int(df_w["status"].str.startswith("PASS").sum())
    _check(n_pass == 76, f"Expected 76/76 audits PASS, got {n_pass}/76")

    df_h = pd.read_csv(RESULTS_DIR / "011EvAY" / "011EvAY_124_hypotheses_H001_H124.csv")
    _check(len(df_h) == 124, f"Expected 124 hypotheses, got {len(df_h)}")
    _check(
        df_h["verdict"].isin({"SUPPORTED", "REFUTED", "PARTIALLY_SUPPORTED", "STAGE2_SENTINEL"}).all(),
        "Invalid hypothesis verdict found",
    )


def test_011e_track12_enter_genomics_and_live_outputs():
    w_ba = json.loads((RESULTS_DIR / "011EvBA" / "011EvBA_witness.json").read_text(encoding="utf-8"))
    _check(w_ba["n_backbone_sets"] == 24 and w_ba["n_cgr_components"] == 6, "011EvBA CGR-v2 set counts mismatch")
    _check(w_ba["n_multimodal_acat_fdr05"] >= 1, "011EvBA should detect >=1 ACAT FDR<0.05 CGR-v2 set")

    w_bb = json.loads((RESULTS_DIR / "011EvBB" / "011EvBB_witness.json").read_text(encoding="utf-8"))
    _check(w_bb["brainspan_vs_braincloud_dev_rho"] > 0.5, "011EvBB timing replication rho unexpectedly low")

    w_bd = json.loads((RESULTS_DIR / "011EvBD" / "011EvBD_witness.json").read_text(encoding="utf-8"))
    _check(w_bd["n_genes_with_live_brain_eqtl"] >= 10, "011EvBD live GTEx v8 brain eQTL count unexpectedly low")
    _check(w_bd["n_fieller_bounded"] >= 1, "011EvBD enter_mr Fieller bounds missing")

    w_be = json.loads((RESULTS_DIR / "011EvBE" / "011EvBE_witness.json").read_text(encoding="utf-8"))
    _check(w_be["n_spatial_null_fdr05"] >= 1, "011EvBE enter_spatial nulls missing")
    _check(w_be["n_paired_polya_modules"] >= 60, "011EvBE paired PolyA module count mismatch")

    w_bf = json.loads((RESULTS_DIR / "011EvBF" / "011EvBF_witness.json").read_text(encoding="utf-8"))
    _check(w_bf["n_bermr_modules_synthesized"] == 72, "011EvBF 72-module ACAT synthesis incomplete")

    w_bg = json.loads((RESULTS_DIR / "011EvBG" / "011EvBG_witness.json").read_text(encoding="utf-8"))
    _check(
        w_bg["bupropion_seizure_ror"] > w_bg["levothyroxine_negctrl_seizure_ror"],
        "011EvBG FAERS positive control (Bupropion) must exceed Levothyroxine negative control",
    )
    _check(w_bg["total_ct_studies_found"] >= 40, "011EvBG ClinicalTrials.gov v2 study count unexpectedly low")


def test_011e_20_figures_and_dual_schema_sha256_manifest():
    fig_dir = RESULTS_DIR / "figures"
    pngs = sorted(fig_dir.glob("Fig*.png"))
    _check(len(pngs) == 20, f"Expected 20 PNG figures, found {len(pngs)}")
    for p in pngs:
        _check(p.stat().st_size > 20_000, f"Figure too small / corrupted: {p.name}")

    for man_json in (
        RESULTS_DIR / "011EvAZ" / "011E_v2_SHA256_MANIFEST.json",
        RESULTS_DIR / "011E_SHA256_MANIFEST.json",
    ):
        _check(man_json.exists(), f"Missing dual-schema manifest: {man_json}")
        data = json.loads(man_json.read_text(encoding="utf-8"))
        _check(data.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {data.get('schema')}")
        _check(data.get("n_files") == 161, f"Expected 161 files, got {data.get('n_files')}")
        _check(len(data.get("entries", [])) == 161, "entries count mismatch")
        _check(len(data.get("sha256", {})) == 161, "sha256 dict count mismatch")
        for entry in data["entries"]:
            fp = RESULTS_DIR / entry["path"]
            _check(fp.exists(), f"Manifest file missing: {entry['path']}")
            _check(hashlib.sha256(fp.read_bytes()).hexdigest() == entry["sha256"], f"SHA-256 mismatch: {entry['path']}")


def test_011e_portability_ast_and_zero_bare_asserts():
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) >= 12, f"Expected >=12 Python modules in suite_011e, found {len(py_files)}")
    for py_file in py_files:
        txt = py_file.read_text(encoding="utf-8")
        for tok in FORBIDDEN_PATHS:
            _check(tok not in txt, f"Forbidden path {tok!r} in {py_file.name}")
        tree = ast.parse(txt, filename=str(py_file))
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                pytest.fail(f"Bare assert found in production source {py_file.name}:{node.lineno}")

    _check(NB_PATH.exists(), f"Missing v2 notebook: {NB_PATH}")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    for idx, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") == "code":
            code = "".join(cell.get("source", []))
            for tok in FORBIDDEN_PATHS:
                _check(tok not in code, f"Forbidden path {tok!r} in notebook cell {idx}")
            ast.parse(code, filename=f"Programme_011E_v2_60Studies_cell_{idx}")


def test_011e_grader_v257_and_drift67():
    grades_p = REPO_ROOT / "results" / "grader" / "study_grades_1728.json"
    _check(grades_p.exists(), "Missing study_grades_1728.json")
    g = json.loads(grades_p.read_text(encoding="utf-8"))
    _check(g.get("grader_version") == "2.75.0", f"Expected grader 2.59.0, got {g.get('grader_version')}")
    _check(len(g.get("studies", [])) == 1728, f"Expected 1358 total studies, got {len(g.get('studies', []))}")
    suites = {st.get("suite") for st in g["studies"]}
    _check(len(suites) == 82, f"Expected 66 suites, got {len(suites)}")
    s011e = [st for st in g["studies"] if st.get("suite") == "011E"]
    _check(len(s011e) == 60, f"Expected 60 graded Suite 011E studies, got {len(s011e)}")

    drift_p = REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json"
    d = json.loads(drift_p.read_text(encoding="utf-8"))
    ids = {rec["issue_id"] for rec in d.get("issues", [])}
    _check("DRIFT-67" in ids, "DRIFT-67 missing from legacy_drift_audit.json")
