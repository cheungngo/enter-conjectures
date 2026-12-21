"""ENTER-SIS 4.4 Verification Test Suite for Programme EC-2026 Suite 111B (v2.0.0)."""
import json
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd

WORK_DIR = Path(__file__).resolve().parent.parent
RES_DIR = WORK_DIR / "results" / "111B"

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

def test_02_governance_public_only_and_no_synthetic():
    m = _strict_load(RES_DIR / "111B_MASTER_SUMMARY.json")
    gov = m["governance"]
    if gov["PUBLIC_DATA_ONLY"] is not True or gov["CONTROLLED_ACCESS_ALLOWED"] is not False:
        raise AssertionError("Public-data-only governance violation")
    if gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is not False or gov["MISSING_AS_ZERO"] is not False:
        raise AssertionError("Synthetic or MISSING_AS_ZERO governance violation")

def test_03_gene_alias_gper_to_gper1():
    import sys
    if str(WORK_DIR) not in sys.path:
        sys.path.insert(0, str(WORK_DIR))
    from enter_conjectures.suite_111b.core_111b import canonical_gene
    if canonical_gene("GPER") != "GPER1" or canonical_gene("ATP5G3") != "ATP5MC3":
        raise AssertionError("Gene alias resolution failed")

def test_04_evidence_ledger_and_dependency_graphml():
    ev = pd.read_csv(RES_DIR / "111B_EVIDENCE_LEDGER.csv")
    expected = [f"SCZ-{i}" for i in range(19, 31)]
    if ev["claim_id"].tolist() != expected:
        raise AssertionError(f"Claim IDs mismatch: {ev['claim_id'].tolist()}")
    tree = ET.parse(RES_DIR / "111B_DATASET_DEPENDENCY_GRAPH.graphml")
    ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
    if len(tree.findall(".//g:edge", ns)) < 6:
        raise AssertionError("Dependency GraphML edges incomplete")


def test_05_b11_1_zero_hardcoded_paths_in_src():
    import ast
    src_dir = WORK_DIR / "src" / "enter_conjectures" / "suite_111b"
    py_files = sorted(src_dir.glob("*.py"))
    if len(py_files) != 3:
        raise AssertionError(f"Expected 3 modules in suite_111b, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            if bad in txt:
                raise AssertionError(f"Forbidden hardcoded path {bad!r} in {py.name}")


def test_06_b11_2_portable_notebook_ast_and_dual_manifest():
    import ast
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


def test_07_b11_cli_runner_valid():
    import ast
    cli = WORK_DIR / "studies" / "111B_run_suite.py"
    if not cli.is_file():
        raise AssertionError("Missing studies/111B_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))
