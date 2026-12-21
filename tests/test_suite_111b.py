"""ENTER-SIS 4.4 Verification Test Suite for Programme EC-2026 Suite 111B (v2.2.0)."""
import ast
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd

WORK_DIR = Path(__file__).resolve().parent.parent
RES_DIR = WORK_DIR / "results" / "111B"
FIG_DIR = RES_DIR / "figures"


def _strict_load(path: Path):
    def _reject(c):
        raise ValueError(f"Non-RFC8259 constant {c} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_01_all_12_studies_strict_rfc8259_json():
    for ch in "ABCDEFGHIJKL":
        p = RES_DIR / f"111Bv{ch}" / f"111Bv{ch}_summary.json"
        if not p.exists():
            raise AssertionError(f"Missing {p}")
        _strict_load(p)
    _strict_load(RES_DIR / "111B_MASTER_SUMMARY.json")
    _strict_load(RES_DIR / "SHA256_MANIFEST.json")
    _strict_load(RES_DIR / "configs" / "111B_module_registry_v2.json")


def test_02_governance_public_only_and_no_synthetic():
    m = _strict_load(RES_DIR / "111B_MASTER_SUMMARY.json")
    gov = m["governance"]
    if gov["PUBLIC_DATA_ONLY"] is not True or gov["CONTROLLED_ACCESS_ALLOWED"] is not False:
        raise AssertionError("Public-data-only governance violation")
    if gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is not False or gov["MISSING_AS_ZERO"] is not False:
        raise AssertionError("Synthetic or MISSING_AS_ZERO governance violation")
    if gov["VERSION"] != "2.2.0":
        raise AssertionError(f"Expected Suite 111B version 2.2.0, got {gov['VERSION']}")


def test_03_gene_aliases_and_stats_primitives():
    src_dir = WORK_DIR / "src"
    if str(src_dir) not in sys.path:
        sys.path.insert(0, str(src_dir))
    from enter_conjectures.suite_111b.core_111b import canonical_gene, wakefield_coloc_abf, mr_ivw_egger
    if canonical_gene("GPER") != "GPER1" or canonical_gene("ATP5G3") != "ATP5MC3":
        raise AssertionError("Gene alias resolution failed")
    bx = np.array([0.1, 0.2, 0.15, 0.25, 0.3])
    se = np.array([0.02] * 5)
    col = wakefield_coloc_abf(bx, se, bx * 0.8, se)
    if col["PP_H4"] is None or not (0.0 <= col["PP_H4"] <= 1.0):
        raise AssertionError("Wakefield coloc ABF failed")
    mr = mr_ivw_egger(bx, se, bx * 0.5, se)
    if mr["ivw_beta"] is None or abs(mr["ivw_beta"] - 0.5) > 1e-3:
        raise AssertionError("MR IVW/Egger primitive failed")


def test_04_evidence_ledger_graphml_and_12_figures():
    ev = pd.read_csv(RES_DIR / "111B_EVIDENCE_LEDGER.csv")
    expected = [f"SCZ-{i}" for i in range(19, 31)]
    if ev["claim_id"].tolist() != expected:
        raise AssertionError(f"Claim IDs mismatch: {ev['claim_id'].tolist()}")
    if int((ev["evidence_grade"] == "E2").sum()) != 9 or int((ev["evidence_grade"] == "E1").sum()) != 3:
        raise AssertionError("Expected 9 E2 and 3 E1 claims in Suite 111B v2.2.0")
    tree = ET.parse(RES_DIR / "111B_DATASET_DEPENDENCY_GRAPH.graphml")
    ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
    if len(tree.findall(".//g:edge", ns)) < 6:
        raise AssertionError("Dependency GraphML edges incomplete")
    if len(sorted(FIG_DIR.glob("fig*.png"))) != 12:
        raise AssertionError("Expected 12 300-DPI figures in results/111B/figures/")


def test_05_b11_7_zero_hardcoded_paths_in_src():
    src_dir = WORK_DIR / "src" / "enter_conjectures" / "suite_111b"
    py_files = sorted(src_dir.glob("*.py"))
    if len(py_files) != 4:
        raise AssertionError(f"Expected 4 modules in suite_111b v2.2.0, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            if bad in txt:
                raise AssertionError(f"Forbidden hardcoded path {bad!r} in {py.name}")


def test_06_b11_9_portable_notebook_ast_and_dual_manifest():
    nb_path = WORK_DIR / "notebooks" / "Programme_111B_12Studies.ipynb"
    if not nb_path.is_file():
        raise AssertionError("Missing Programme_111B_12Studies.ipynb")
    raw = nb_path.read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/content/drive", "MyDrive"]:
        if bad in raw:
            raise AssertionError(f"Forbidden hardcoded path {bad!r} in 111B notebook")
    nb = json.loads(raw)
    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    if len(code_cells) < 5:
        raise AssertionError(f"Expected >=5 code cells in 111B notebook, got {len(code_cells)}")
    for c in code_cells:
        ast.parse("".join(c.get("source", [])))
    man = _strict_load(RES_DIR / "SHA256_MANIFEST.json")
    if not isinstance(man.get("sha256"), dict) or len(man["sha256"]) != len(man.get("files", [])):
        raise AssertionError("Dual-schema sha256 map mismatch in results/111B/SHA256_MANIFEST.json")
    if man.get("n_figures") != 12:
        raise AssertionError(f"Expected n_figures=12 in SHA256_MANIFEST.json, got {man.get('n_figures')}")


def test_07_b11_cli_runner_valid():
    cli = WORK_DIR / "studies" / "111B_run_suite.py"
    if not cli.is_file():
        raise AssertionError("Missing studies/111B_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))


def test_08_b11_empirical_hydration_and_honest_111bvg():
    vl = _strict_load(RES_DIR / "111BvL" / "111BvL_summary.json")
    if vl.get("status") != "COMPLETED" or vl.get("n_claims_empirical_e2") != 9:
        raise AssertionError("111BvL summary status or empirical E2 claim count mismatch")
    vg = _strict_load(RES_DIR / "111BvG" / "111BvG_summary.json")
    if vg.get("status") != "PREFLIGHT_PENDING_HYDRATION" or vg.get("evidence_grade") != "E0":
        raise AssertionError("111BvG must remain honestly locked at PREFLIGHT_PENDING_HYDRATION (E0)")
