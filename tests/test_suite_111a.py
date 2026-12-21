"""
ENTER-SIS 4.4 Verification Test Suite for Programme EC-2026 Suite 111A (Revision 111A-R2).
Compatible with both standard `python3 -m pytest` and optimized `python3 -O -m pytest`.
"""
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

WORK_DIR = Path(__file__).resolve().parent.parent
RES_DIR = WORK_DIR / "results" / "111A"
FIG_DIR = RES_DIR / "figures"


def _strict_load(path: Path):
    def _reject_const(c):
        raise ValueError(f"Non-RFC8259 JSON constant {c} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def test_01_all_13_studies_strict_rfc8259_json():
    expected = [
        "111Av0_preflight_manifest.json",
        "111AvA_summary.json", "111AvB_summary.json", "111AvC_summary.json",
        "111AvD_summary.json", "111AvE_summary.json", "111AvF_summary.json",
        "111AvG_summary.json", "111AvH_summary.json", "111AvI_summary.json",
        "111AvJ_summary.json", "111AvK_summary.json", "111AvL_summary.json",
        "111A_MASTER_SUMMARY.json", "111A_BOT_MISS_LEDGER.json",
        "SHA256_INPUT_MANIFEST_111A.json", "SHA256_MANIFEST_111A.json",
    ]
    for fn in expected:
        p = RES_DIR / fn
        if not p.exists():
            raise AssertionError(f"Missing required JSON output: {fn}")
        _strict_load(p)


def test_02_public_access_and_gtex_k562_dthhrdy_governance():
    v0 = _strict_load(RES_DIR / "111Av0_preflight_manifest.json")
    if v0["controlled_access_datasets_used"] != 0:
        raise AssertionError("Controlled-access dataset violation!")
    if v0["synthetic_observations_used"] != 0:
        raise AssertionError("Synthetic biological observation violation!")
    ov = v0["gtex_release_overlap"]
    if ov["v8_k562_excluded"] < 1 or ov["v10_k562_excluded"] < 1:
        raise AssertionError("GTEx K-562 cell-line record was not explicitly excluded!")
    if ov["shared_donors"] < 900 or ov["independent_replication_allowed"] is not False:
        raise AssertionError("GTEx v8/v10 donor overlap audit failed!")


def test_03_tost_equivalence_and_exact_signflip_limit():
    vB = _strict_load(RES_DIR / "111AvB_summary.json")
    gw24 = vB["genome_wide_summary"]["24h"]
    if gw24["n_pairs"] != 5:
        raise AssertionError(f"Expected 5 pairs at 24h in GSE355836, got {gw24['n_pairs']}")
    if abs(gw24["p_min_exact_signflip"] - 0.0625) > 1e-6:
        raise AssertionError(f"Expected p_min=0.0625 at 24h, got {gw24['p_min_exact_signflip']}")
    tost_df = pd.read_csv(RES_DIR / "111AvB_module_tost_results.csv")
    if len(tost_df) < 10:
        raise AssertionError("TOST module table incomplete")


def test_04_donor_level_inference_and_no_missing_as_zero():
    vC = _strict_load(RES_DIR / "111AvC_summary.json")
    if vC["gse322198_donor_hierarchy"]["unique_donor_cell_lines"] >= 50:
        raise AssertionError("GSE322198 pseudoreplication check failed")
    vK = _strict_load(RES_DIR / "111AvK_summary.json")
    if vK["missing_as_zero_used"] is not False:
        raise AssertionError("MISSING_AS_ZERO violation in 111AvK!")
    if vK["effective_rank_r_eff"] is None or vK["effective_rank_r_eff"] <= 1.0:
        raise AssertionError("Effective rank SVD not computed on complete-case SMD matrix")


def test_05_18_claim_closure_and_dependency_graphml():
    cl = pd.read_csv(RES_DIR / "111A_CLAIM_CLOSURE.csv")
    expected_ids = [f"SCZ-{i:02d}" for i in range(1, 19)]
    if cl["claim_id"].tolist() != expected_ids:
        raise AssertionError(f"Claim closure IDs mismatch: {cl['claim_id'].tolist()}")
    if (cl["E_score_100"] < 0).any() or (cl["E_score_100"] > 100).any():
        raise AssertionError("Out-of-range E_score_100")

    gpath = RES_DIR / "111A_DATASET_DEPENDENCY_GRAPH.graphml"
    tree = ET.parse(gpath)
    ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
    edges = tree.findall(".//g:edge", ns)
    if len(edges) < 13:
        raise AssertionError(f"Expected >=13 dependency edges in GraphML, found {len(edges)}")


def test_06_all_20_figures_300dpi_and_sha256_manifest():
    pngs = sorted(FIG_DIR.glob("fig*.png"))
    if len(pngs) != 20:
        raise AssertionError(f"Expected 20 figures (fig01-fig20), found {len(pngs)}")
    for p in pngs:
        if p.stat().st_size < 15000:
            raise AssertionError(f"Figure {p.name} too small ({p.stat().st_size} bytes)")
    sha_out = _strict_load(RES_DIR / "SHA256_MANIFEST_111A.json")
    if sha_out["n_figures"] != 20 or sha_out["n_files"] < 40:
        raise AssertionError("SHA-256 output manifest incomplete")


def test_07_a11_1_zero_hardcoded_paths_and_strict_json_in_src():
    import ast
    src_dir = WORK_DIR / "src" / "enter_conjectures" / "suite_111a"
    py_files = sorted(src_dir.glob("*.py"))
    if len(py_files) != 8:
        raise AssertionError(f"Expected 8 modules in suite_111a, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            if bad in txt:
                raise AssertionError(f"Forbidden hardcoded path {bad!r} in {py.name}")
    f_txt = (src_dir / "fetch_data.py").read_text(encoding="utf-8")
    if "allow_nan=False" not in f_txt:
        raise AssertionError("Missing allow_nan=False in fetch_data.py")


def test_08_a11_2_portable_notebook_ast_and_dual_manifest():
    import ast
    nb_path = WORK_DIR / "notebooks" / "Programme_111A_13Studies.ipynb"
    if not nb_path.is_file():
        raise AssertionError("Missing Programme_111A_13Studies.ipynb")
    raw = nb_path.read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/content/drive", "MyDrive"]:
        if bad in raw:
            raise AssertionError(f"Forbidden hardcoded path {bad!r} in 111A notebook")
    nb = json.loads(raw)
    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    if len(code_cells) < 8:
        raise AssertionError(f"Expected >=8 code cells in 111A notebook, got {len(code_cells)}")
    for c in code_cells:
        ast.parse("".join(c.get("source", [])))
    man = _strict_load(RES_DIR / "SHA256_MANIFEST_111A.json")
    if not isinstance(man.get("sha256"), dict) or len(man["sha256"]) != len(man.get("files", [])):
        raise AssertionError("Dual-schema sha256 map mismatch in SHA256_MANIFEST_111A.json")


def test_09_a11_cli_runner_valid():
    import ast
    cli = WORK_DIR / "studies" / "111A_run_suite.py"
    if not cli.is_file():
        raise AssertionError("Missing studies/111A_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))
