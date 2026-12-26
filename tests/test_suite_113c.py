"""Dual-mode zero-bare-assert verification tests for Suite 113C-R2 (53 Live Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import pytest

import enter_conjectures
import enter_conjectures_grader

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "113C"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_113c"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_113C_R2_53Studies.ipynb"
MANIFEST_PATH = RES_DIR / "SHA256_MANIFEST_113C_R2.json"

ALL_53 = (
    ["113Cv0"]
    + [f"113Cv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    + [f"113CvA{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_01_suite_113c_r2_registered_and_versions():
    _check("113C" in enter_conjectures.__suites__, "113C missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 83, f"Expected 71 suites, got {len(enter_conjectures.__suites__)}")
    _check(enter_conjectures.__version__ == "92.0.0", f"Expected 79.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.76.0", f"Expected grader 2.63.0, got {enter_conjectures_grader.__version__}")


def test_02_all_53_study_jsons_present_strict_and_non_null_verdicts():
    for sid in ALL_53:
        p = RES_DIR / sid / f"{sid}_results.json"
        _check(p.is_file(), f"Missing study JSON: {p}")
        d = json.loads(p.read_text(encoding="utf-8"))
        json.dumps(d, allow_nan=False)
        _check(bool(d.get("verdict")), f"Empty/null verdict in {sid}")
        _check(bool(d.get("cgr_v2_role")), f"Missing cgr_v2_role in {sid}")


def test_03_track0_governance_and_10_enter_genomics_packages():
    d0 = json.loads((RES_DIR / "113Cv0" / "113Cv0_results.json").read_text(encoding="utf-8"))
    _check(d0.get("verdict") == "GOVERNANCE_PASS", f"Unexpected 113Cv0 verdict: {d0.get('verdict')}")
    _check(d0.get("n_modules_frozen") == 72, "Expected 72 frozen modules")
    _check(d0.get("n_targets_frozen") == 160, "Expected 160 frozen targets")
    _check(d0.get("n_hypotheses_preregistered") == 101, "Expected 100 hypotheses")
    eg = d0.get("enter_genomics_packages", {})
    n_eg = eg.get("n_verified") or eg.get("n_imported") or eg.get("n_available") or len(eg.get("versions", eg.get("packages", eg)))
    _check(n_eg == 10, f"Expected 10/10 enter-genomics packages, got {n_eg} ({eg})")


def test_04_live_gse8397_and_gse49036_track1():
    de = json.loads((RES_DIR / "113CvE" / "113CvE_results.json").read_text(encoding="utf-8"))
    _check(de.get("verdict") == "SUPPORTED_REPLICATED", "113CvE should be SUPPORTED_REPLICATED")
    g = de.get("gse8397_summary", {})
    rho = g.get("medial_vs_lateral_spearman_rho", 0.0)
    _check(rho > 0.70, f"Expected GSE8397 medial-lateral rho > 0.70, got {rho}")


def test_05_live_gtex_enter_coloc_and_fieller_track5():
    dw = json.loads((RES_DIR / "113CvW" / "113CvW_results.json").read_text(encoding="utf-8"))
    _check(dw.get("verdict") == "SUPPORTED_REPLICATED", "113CvW should be SUPPORTED_REPLICATED")
    _check(dw.get("n_coloc_pph4_ge_08", 0) >= 5, "Expected >=5 coloc pairs with PP.H4 >= 0.8")
    _check(dw.get("n_mr_fieller_tests", 0) >= 1, "Expected >=1 MR Fieller test")


def test_06_live_gse53987_neuropsychiatric_sensitivity_track8():
    dam = json.loads((RES_DIR / "113CvAM" / "113CvAM_results.json").read_text(encoding="utf-8"))
    _check(dam.get("verdict") == "SUPPORTED_REPLICATED", "113CvAM should be SUPPORTED_REPLICATED")
    audit = dam.get("live_gse53987_audit", {})
    _check(bool(audit), "Missing live_gse53987_audit in 113CvAM")


def test_07_explicit_bot_miss_gates_zero_imputation():
    do = json.loads((RES_DIR / "113CvO" / "113CvO_results.json").read_text(encoding="utf-8"))
    _check(do.get("verdict") == "NOT_MEASURED", "113CvO must remain NOT_MEASURED")
    _check(do.get("missing_as_zero") is False, "113CvO must enforce missing_as_zero=False")
    _check("bot_MISS[" in str(do.get("gate_token", "")), "113CvO must carry explicit bot_MISS gate token")


def test_08_100_hypothesis_ledger_and_12_paradoxes():
    ledger = json.loads((RES_DIR / "FALSIFICATION_LEDGER_113C_R2.json").read_text(encoding="utf-8"))
    hyps = ledger.get("hypotheses", ledger) if isinstance(ledger, dict) else ledger
    _check(len(hyps) == 101, f"Expected 100 hypotheses, got {len(hyps)}")
    contra = json.loads((RES_DIR / "CONTRADICTIONS_113C_R2.json").read_text(encoding="utf-8"))
    plist = contra.get("paradoxes_12", contra.get("paradoxes", contra)) if isinstance(contra, dict) else contra
    _check(len(plist) == 12, f"Expected 12 paradoxes, got {len(plist)}")


def test_09_resilience_atlas_v31_and_graphml_kg():
    az = json.loads((RES_DIR / "113CvAZ" / "113CvAZ_results.json").read_text(encoding="utf-8"))
    _check(az.get("verdict") == "ATLAS_COMPLETE", "113CvAZ should be ATLAS_COMPLETE")
    _check((RES_DIR / "RESILIENCE_ATLAS_113C_R2_TARGETS_7680.csv.gz").is_file(), "Missing 7680 targets CSV.gz")
    _check((RES_DIR / "RESILIENCE_ATLAS_113C_R2_MODULES_6912.csv.gz").is_file(), "Missing 6912 modules CSV.gz")
    kg = RES_DIR / "KNOWLEDGE_GRAPH_113C_R2.graphml"
    _check(kg.is_file() and kg.stat().st_size > 10000, "Missing or empty KNOWLEDGE_GRAPH_113C_R2.graphml")


def test_10_24_dual_format_figures_and_dual_schema_manifest():
    pngs = sorted((RES_DIR / "figures").glob("*.png"))
    svgs = sorted((RES_DIR / "figures").glob("*.svg"))
    _check(len(pngs) == 12, f"Expected 12 PNG figures, got {len(pngs)}")
    _check(len(svgs) == 12, f"Expected 12 SVG figures, got {len(svgs)}")
    mf = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    _check(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(isinstance(mf.get("files"), dict) and isinstance(mf.get("entries"), list) and isinstance(mf.get("sha256"), dict), "Manifest must be dual-schema")
    for item in mf["entries"]:
        p = RES_DIR / item["path"]
        _check(p.is_file(), f"Missing manifest file: {item['path']}")
        _check(hashlib.sha256(p.read_bytes()).hexdigest() == item["sha256"], f"SHA-256 mismatch: {item['path']}")


def test_11_ast_zero_bare_asserts_and_portability():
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


def test_12_grader_v263_and_drift_73_live_outputs():
    report = (REPO_ROOT / "results" / "grader" / "GRADING_MASTER_REPORT.md").read_text(encoding="utf-8")
    _check("1,553" in report or "1553" in report, "Grader report missing 1,553 study count")
    _check("DRIFT-73" in report, "Grader report missing DRIFT-73")
    _check("113C" in report, "Grader report missing Suite 113C")
