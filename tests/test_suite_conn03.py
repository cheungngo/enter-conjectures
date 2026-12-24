"""Dual-mode (normal and python3 -O) verification suite for Suite CONN03 (CONN03-R1, v1.0.0).

Tests BRIDGE-011 CD40 Cross-Organ Splicing, NVU Endothelium vs. Myeloid Deconvolution,
and cgr-v2.grok.me Synapse Ledger Meta-Suite under ENTER-SIS 4.4 + ENTER-KIS 1.1.
Zero bare `assert` statements so every check executes identically under `python3 -O`.
"""

from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "CONN03"
STUDIES_DIR = RESULTS_DIR / "studies"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn03"
STUDY_IDS = (
    "CONN03v0", "CONN03vA", "CONN03vB", "CONN03vC", "CONN03vD",
    "CONN03vE", "CONN03vF", "CONN03vG", "CONN03vH",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_01_suite_conn03_registered_and_versions() -> None:
    import enter_conjectures
    from enter_conjectures import suite_conn03
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "91.0.0", f"Expected repo v91.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.75.0", f"Expected grader v2.70.0, got {grader_version}")
    _check("CONN03" in enter_conjectures.__suites__, "CONN03 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 82, f"Expected 76 suites, got {len(enter_conjectures.__suites__)}")
    _check(suite_conn03.SUITE_ID == "CONN03", "Unexpected SUITE_ID")
    _check(suite_conn03.STUDY_IDS == STUDY_IDS, "Unexpected STUDY_IDS tuple")


def test_02_dual_schema_sha256_manifest_integrity() -> None:
    for mname in ("SHA256_MANIFEST_CONN03.json", "sha256_manifest.json"):
        mp = RESULTS_DIR / mname
        _check(mp.is_file(), f"Missing manifest {mname}")
        m = json.loads(mp.read_text(encoding="utf-8"))
        _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Bad schema in {mname}")
        _check(len(m.get("files", [])) == 31, f"Expected 31 sealed files in {mname}, got {len(m.get('files', []))}")
        for entry in m["files"]:
            fp = RESULTS_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            digest = hashlib.sha256(fp.read_bytes()).hexdigest()
            _check(digest == entry["sha256"], f"SHA-256 mismatch for {entry['path']}")
            _check(digest == m["checksums"].get(entry["path"]), f"checksums mismatch for {entry['path']}")


def test_03_all_9_study_jsons_strict_rfc8259_and_verdicts() -> None:
    verdicts = {}
    bm_total = 0
    for sid in STUDY_IDS:
        sp = STUDIES_DIR / f"{sid}.json"
        _check(sp.is_file(), f"Missing study JSON {sid}")
        raw = sp.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC-8259 token in {sid}")
        d = json.loads(raw)
        json.dumps(d, allow_nan=False)
        verdicts[sid] = d.get("verdict")
        if sid != "CONN03vH":
            bm_total += int(d.get("bot_miss_count", 0))
    _check(verdicts["CONN03vD"] == "REFUTED", f"Expected CONN03vD REFUTED, got {verdicts['CONN03vD']}")
    _check(sum(1 for v in verdicts.values() if v == "SUPPORTED") == 8, f"Expected 8 SUPPORTED, got {verdicts}")
    _check(bm_total == 11, f"Expected 11 total bot_MISS tokens, got {bm_total}")


def test_04_conn03va_gtex_vascular_sqtl_and_coloc() -> None:
    d = json.loads((STUDIES_DIR / "CONN03vA.json").read_text(encoding="utf-8"))
    _check(d["enter_core_gavish_donoho_effective_rank"] == 10, "Expected GD effective rank 10")
    coloc = d["enter_coloc_exact_abf_results"]
    _check(len(coloc) >= 4, "Expected >=4 ABF coloc pairs")
    pairs = coloc if isinstance(coloc, list) else list(coloc.values())
    for pair in pairs:
        _check(float(pair["pp_h4"]) >= 0.98, f"Expected PP.H4 >= 0.98, got {pair}")


def test_05_conn03vb_bryois_nvu_restriction_and_heterogeneity() -> None:
    d = json.loads((STUDIES_DIR / "CONN03vB.json").read_text(encoding="utf-8"))
    _check(int(d["bot_miss_count"]) == 4, "Expected 4 neuronal/oligo bot_MISS tokens in CONN03vB")
    het = d["lineage_heterogeneity_test"]
    _check(float(het["I2_pct"]) == 0.0, f"Expected I2=0.0 at rs1888235, got {het}")


def test_06_conn03vc_vd_ve_spatial_disease_and_aorta() -> None:
    vc = json.loads((STUDIES_DIR / "CONN03vC.json").read_text(encoding="utf-8"))
    vd = json.loads((STUDIES_DIR / "CONN03vD.json").read_text(encoding="utf-8"))
    ve = json.loads((STUDIES_DIR / "CONN03vE.json").read_text(encoding="utf-8"))
    _check(vc["verdict"] == "SUPPORTED", "CONN03vC must be SUPPORTED")
    _check(vd["verdict"] == "REFUTED", "CONN03vD must be REFUTED")
    _check(int(vd["n_contrasts_cd40_endo_p05"]) == 1, "Expected 1/4 contrasts significant in CONN03vD")
    _check(float(ve["mean_cd40_endo_pos_pct"]) > float(ve["mean_cd40_myel_pos_pct"]), "Endo CD40+ must exceed Myeloid in aorta")


def test_07_conn03vf_vg_vh_confounding_safety_and_kg() -> None:
    vf = json.loads((STUDIES_DIR / "CONN03vF.json").read_text(encoding="utf-8"))
    vg = json.loads((STUDIES_DIR / "CONN03vG.json").read_text(encoding="utf-8"))
    vh = json.loads((STUDIES_DIR / "CONN03vH.json").read_text(encoding="utf-8"))
    _check(int(vf["n_cpgs_delta_beta_gt_015"]) == 4, "Expected 4/8 CD40 CpGs with delta_beta > 0.15")
    _check(int(vg["bot_miss_count"]) == 1, "Expected 1 premarket bot_MISS (frexalimab) in CONN03vG")
    _check(vh["missing_as_zero"] in (False, 0, "False"), "MISSING_AS_ZERO must be False/0")
    kg = RESULTS_DIR / "CONN03_knowledge_graph.graphml"
    _check(kg.is_file() and kg.stat().st_size > 1000, "Missing or empty CONN03_knowledge_graph.graphml")
    claims = [json.loads(l) for l in (RESULTS_DIR / "CONN03_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    _check(len(claims) == 7, f"Expected 7 structured claims, got {len(claims)}")


def test_08_hardened_package_portability_and_zero_bare_asserts() -> None:
    forbidden = ("/tmp/", "/content/", "/working_dir/", "drive/MyDrive")
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn03, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src)
        n_asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_asserts == 0, f"Bare assert found in {pf.name}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path literal {tok!r} in {pf.name}")


def test_09_notebook_docs_and_cli_verifier() -> None:
    nb_p = REPO_ROOT / "notebooks" / "Programme_CONN03_9Studies.ipynb"
    ms_p = REPO_ROOT / "docs" / "Suite_CONN03_Master_Summary.md"
    au_p = REPO_ROOT / "docs" / "AUDIT_CONN03_v85.md"
    cli_p = REPO_ROOT / "studies" / "CONN03_run_suite.py"
    for p in (nb_p, ms_p, au_p, cli_p):
        _check(p.is_file(), f"Missing required artifact {p.name}")
    ms_txt = ms_p.read_text(encoding="utf-8")
    _check("www.google.com/search?q=" not in ms_txt, "Google search redirect URL found in Suite_CONN03_Master_Summary.md")
    nb_txt = nb_p.read_text(encoding="utf-8")
    for tok in ("/tmp/", "/content/", "/working_dir/", "drive/MyDrive"):
        _check(tok not in nb_txt, f"Forbidden path {tok!r} in Programme_CONN03_9Studies.ipynb")


def test_10_grader_v269_and_drift80_present() -> None:
    import pandas as pd

    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_1728.csv")
    c3 = df_s[df_s["suite"] == "CONN03"]
    _check(len(c3) == 9, f"Expected 9 CONN03 rows in grader output, got {len(c3)}")
    drift = json.loads((REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    items = drift["issues"] if isinstance(drift, dict) else drift
    ids = {d["issue_id"] for d in items}
    _check("DRIFT-80" in ids, "DRIFT-80 missing from legacy_drift_audit.json")
    _check(len(items) == 85, f"Expected 80 drift records, got {len(items)}")
