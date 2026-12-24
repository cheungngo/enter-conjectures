"""Dual-mode zero-bare-assert verification tests for Series REV001 (6-Dataset NOC Toxicogenomics, ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import csv
import hashlib
import json
from pathlib import Path

import pytest

import enter_conjectures
import enter_conjectures_grader

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "REV001"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_rev001"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_REV001_NOC_6Dataset_Toxicogenomics.ipynb"
MANIFEST_PATH = RES_DIR / "SHA256_MANIFEST_REV001.json"
ALL_12 = [f"REV001v{chr(ord('A') + i)}" for i in range(12)]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_01_rev001_registered_and_versions():
    _check("REV001" in enter_conjectures.__suites__, "REV001 missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 83, f"Expected 72 suites, got {len(enter_conjectures.__suites__)}")
    _check(enter_conjectures.__version__ == "92.0.0", f"Expected 80.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.76.0", f"Expected grader 2.64.0, got {enter_conjectures_grader.__version__}")


def test_02_all_12_study_jsons_and_master_strict_rfc8259():
    master = json.loads((RES_DIR / "master_results_enter_sis44.json").read_text(encoding="utf-8"))
    json.dumps(master, allow_nan=False)
    _check(master.get("bar_increment") == 0, "Expected BAR_INCREMENT == 0")
    _check(master.get("synthetic_biological_observations") is False, "Synthetic biological observations must be False")
    for sid in ALL_12:
        sp = RES_DIR / sid / f"{sid}_results.json"
        _check(sp.is_file(), f"Missing study JSON: {sp}")
        d = json.loads(sp.read_text(encoding="utf-8"))
        json.dumps(d, allow_nan=False)
        _check(bool(d.get("verdict")), f"Missing verdict in {sid}")


def test_03_pillar1_aale_triad_and_ddit4_collapse():
    d_a = json.loads((RES_DIR / "REV001vA" / "REV001vA_results.json").read_text(encoding="utf-8"))
    d_b = json.loads((RES_DIR / "REV001vB" / "REV001vB_results.json").read_text(encoding="utf-8"))
    _check(d_a["verdict"] == "SUPPORTED", "NOC-H01 should be SUPPORTED")
    _check(d_b["verdict"] == "FALSIFIED", "NOC-H02 (DDIT4 3'DGE collapse) should be FALSIFIED")


def test_04_pillar2_caco2_treat_and_camera_fry_recovery():
    d_d = json.loads((RES_DIR / "REV001vD" / "REV001vD_results.json").read_text(encoding="utf-8"))
    d_f = json.loads((RES_DIR / "REV001vF" / "REV001vF_results.json").read_text(encoding="utf-8"))
    _check(d_d["verdict"] == "SUPPORTED", "NOC-H04 should be SUPPORTED")
    _check(d_f["verdict"] == "SUPPORTED", "NOC-H06 (CAMERA/FRY recovery) should be SUPPORTED")


def test_05_pillar3_tggates_bioactivation_and_tpod():
    d_g = json.loads((RES_DIR / "REV001vG" / "REV001vG_results.json").read_text(encoding="utf-8"))
    d_h = json.loads((RES_DIR / "REV001vH" / "REV001vH_results.json").read_text(encoding="utf-8"))
    d_i = json.loads((RES_DIR / "REV001vI" / "REV001vI_results.json").read_text(encoding="utf-8"))
    d_j = json.loads((RES_DIR / "REV001vJ" / "REV001vJ_results.json").read_text(encoding="utf-8"))
    _check(d_g["verdict"] == "FALSIFIED", "NOC-H07 (Caco-2 -> PHH transfer) should be FALSIFIED")
    _check(d_h["verdict"] == "SUPPORTED", "NOC-H08 (MNU > NDEA in PHH) should be SUPPORTED")
    _check(d_i["verdict"] == "SUPPORTED", "NOC-H09 (PHH vs PRH 1:1 orthologs) should be SUPPORTED")
    _check(d_j["verdict"] == "SUPPORTED", "NOC-H10 (tPOD stringency sensitivity) should be SUPPORTED")


def test_06_pillar4_12_hypotheses_and_4tier_ledger():
    with open(RES_DIR / "tables" / "pillar4_12_hypotheses_falsification_audit.csv", "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    _check(len(rows) == 12, f"Expected 12 hypotheses, got {len(rows)}")
    vcounts = {}
    for r in rows:
        vcounts[r["verdict"]] = vcounts.get(r["verdict"], 0) + 1
    _check(vcounts.get("SUPPORTED") == 8, f"Expected 8 SUPPORTED, got {vcounts}")
    _check(vcounts.get("FALSIFIED") == 3, f"Expected 3 FALSIFIED, got {vcounts}")
    _check(vcounts.get("PARTIAL_OR_FALSIFIED") == 1, f"Expected 1 PARTIAL_OR_FALSIFIED, got {vcounts}")


def test_07_explicit_bot_miss_gates():
    d_c = json.loads((RES_DIR / "REV001vC" / "REV001vC_results.json").read_text(encoding="utf-8"))
    d_i = json.loads((RES_DIR / "REV001vI" / "REV001vI_results.json").read_text(encoding="utf-8"))
    _check(any("bot_MISS[" in t for t in d_c.get("bot_miss_tokens", [])), "Missing Affy NNK bot_MISS token in REV001vC")
    _check(any("bot_MISS[" in t for t in d_i.get("bot_miss_tokens", [])), "Missing Rat in vivo bot_MISS token in REV001vI")


def test_08_17_csv_tables_5_png_figures_and_dual_manifest():
    csvs = list((RES_DIR / "tables").glob("*.csv"))
    pngs = list((RES_DIR / "figures").glob("*.png"))
    _check(len(csvs) == 17, f"Expected 17 CSV tables, got {len(csvs)}")
    _check(len(pngs) == 5, f"Expected 5 PNG figures, got {len(pngs)}")
    mf = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    _check(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(isinstance(mf.get("files"), dict) and isinstance(mf.get("entries"), list) and isinstance(mf.get("sha256"), dict), "Manifest must be dual-schema")
    for item in mf["entries"]:
        p = RES_DIR / item["path"]
        _check(p.is_file(), f"Missing manifest file: {item['path']}")
        _check(hashlib.sha256(p.read_bytes()).hexdigest() == item["sha256"], f"SHA-256 mismatch: {item['path']}")


def test_09_ast_zero_bare_asserts_and_portability():
    forbidden = ("/tmp/", "/content/", "/working_dir/", "/kaggle/")
    for pf in sorted(PKG_DIR.glob("*.py")):
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(not asserts, f"Bare asserts in {pf.name}: {asserts}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path {tok} in {pf.name}")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    for idx, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") == "code":
            code = "".join(cell.get("source", []))
            for tok in forbidden:
                _check(tok not in code, f"Forbidden path {tok} in notebook cell {idx}")
            non_magic = "\n".join(l for l in code.splitlines() if not l.lstrip().startswith(("!", "%")))
            tree = ast.parse(non_magic)
            _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in notebook cell {idx}")


def test_10_grader_v264_and_drift_74_live_outputs():
    report = (REPO_ROOT / "results" / "grader" / "GRADING_MASTER_REPORT.md").read_text(encoding="utf-8")
    _check("1,553" in report or "1553" in report, "Grader report missing 1,553 study count")
    _check("DRIFT-74" in report, "Grader report missing DRIFT-74")
    _check("REV001" in report, "Grader report missing Series REV001")
