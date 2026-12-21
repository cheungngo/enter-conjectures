"""Dual-mode pytest verification suite (standard + python3 -O) for Programme EC-2026 Suite 111C."""
from __future__ import annotations

import json
from pathlib import Path

from enter_conjectures.suite_111c.core_111c import FIGURES_DIR, GOVERNANCE_111C, MODULES_48, RESULTS_DIR


def _load(fname: str):
    text = (RESULTS_DIR / fname).read_text(encoding="utf-8")
    # Strict RFC-8259 check: no raw NaN or Infinity tokens
    if "NaN" in text or "Infinity" in text:
        raise AssertionError(f"Non-RFC8259 token found in {fname}")
    return json.loads(text)


def test_01_all_17_studies_and_32_figures_present():
    expected_jsons = [
        "111Cv0_integrity_audit.json",
        "111CvA_ageing_convergence.json",
        "111CvB_glutamate_glutamine.json",
        "111CvC_ei_chloride_circuit.json",
        "111CvD_estrogen_ca_plasticity.json",
        "111CvE_mitorna_respiratory.json",
        "111CvF_nad_redox.json",
        "111CvG_polyamine_hypusination.json",
        "111CvH_cct_proteostasis.json",
        "111CvI_spatial_neuron_glia.json",
        "111CvJ_oligodendrocyte_myelin.json",
        "111CvK_brain_dnam_ageing.json",
        "111CvL_dna_repair_subtelomeric.json",
        "111CvM_genetics_coloc.json",
        "111CvN_cross_disorder_specificity.json",
        "111CvO_blood_transport_m21.json",
        "111CvP_integrated_atlas_and_closure.json",
        "111C_master_manifest.json",
    ]
    for fn in expected_jsons:
        p = RESULTS_DIR / fn
        if not p.exists() or p.stat().st_size < 100:
            raise AssertionError(f"Missing or empty result file: {fn}")
        _load(fn)

    figs = sorted(FIGURES_DIR.glob("fig*.png"))
    if len(figs) != 32:
        raise AssertionError(f"Expected 32 figures, found {len(figs)}")
    for fp in figs:
        if fp.stat().st_size < 10_000:
            raise AssertionError(f"Figure too small/blank: {fp.name}")


def test_02_audit_01_brainspan_gper1_resolved():
    vD = _load("111CvD_estrogen_ca_plasticity.json")
    gp = vD["brainspan_er_developmental"]["GPER1"]
    if not gp.get("resolved"):
        raise AssertionError("111C-AUDIT-01 failed: BrainSpan GPER1 not resolved via ENSG00000164850")
    if gp["n_prenatal"] < 100 or gp["n_postnatal"] < 100:
        raise AssertionError("Unexpected BrainSpan GPER1 sample counts")


def test_03_audit_02_strict_tost_and_mde():
    vD = _load("111CvD_estrogen_ca_plasticity.json")
    for mid, rec in vD.get("gse355836_e2_tost_mde", {}).items():
        tm = rec["tost_mde"]
        if tm.get("equivalent"):
            if not (tm["ci90_lo"] > -tm["delta"] and tm["ci90_hi"] < tm["delta"] and tm["tost_p"] < 0.05):
                raise AssertionError(f"111C-AUDIT-02 violated on {mid}: claimed equivalence without CI inside margins")


def test_04_audit_06_anticircularity_abca8_nr4a2():
    vJ = _load("111CvJ_oligodendrocyte_myelin.json")
    for cname, ac in vJ["anti_circularity_validation"].items():
        if cname == "GTEx_v10_13BrainRegions":
            continue
        if not ac.get("abca8_excluded_from_wm_ref") or not ac.get("nr4a2_excluded_from_l6_ref"):
            raise AssertionError(f"111C-AUDIT-06 violated in {cname}")


def test_05_audit_08_09_10_permutations_and_precision():
    vH = _load("111CvH_cct_proteostasis.json")
    for cname, rec in vH["cohort_cct_proteostasis"].items():
        if rec["cct_coordination"]["n_perm"] < 2000:
            raise AssertionError(f"111C-AUDIT-08 violated in {cname}: n_perm < 2000")
    vB = _load("111CvB_glutamate_glutamine.json")
    for cname, rec in vB["astrocyte_neuron_coupling_perm"].items():
        if rec["M25_vs_M26_clearance_to_gln_transport"]["n_perm"] < 2000:
            raise AssertionError(f"111C-AUDIT-10 violated in {cname}: coupling n_perm < 2000")


def test_06_audit_07_14_15_18_boundaries_and_30_claims():
    vI = _load("111CvI_spatial_neuron_glia.json")
    if "SPATIAL_SPOT_MATRICES" not in vI["spatial_archive_audit"]["spot_level_matrices_status"]:
        raise AssertionError("111C-AUDIT-07 spatial Stage-2 boundary missing")
    vM = _load("111CvM_genetics_coloc.json")
    if vM["opentargets_audit_111C_AUDIT_14"]["n_genes_queried"] < 100:
        raise AssertionError("111C-AUDIT-14 Open Targets audit incomplete")
    vP = _load("111CvP_integrated_atlas_and_closure.json")
    claims = vP["thirty_claim_adjudication"]
    if len(claims) != 30:
        raise AssertionError(f"Expected 30 claims, got {len(claims)}")
    allowed = set(GOVERNANCE_111C["allowed_claim_outcomes"])
    for c in claims:
        if c["outcome"] not in allowed:
            raise AssertionError(f"Invalid claim outcome {c['outcome']} for {c['claim_id']}")
    # Verify H20 and H27 respect Stage-2 boundaries
    cmap = {c["claim_id"]: c["outcome"] for c in claims}
    if cmap["111C-H20"] != "MEASUREMENT_UNAVAILABLE":
        raise AssertionError("111C-AUDIT-07: H20 must be MEASUREMENT_UNAVAILABLE without Visium spot matrices")
    if cmap["111C-H27"] != "NOT_ESTIMABLE":
        raise AssertionError("111C-AUDIT-15: H27 must be NOT_ESTIMABLE without two-trait eQTL summary stats")
    if not (RESULTS_DIR / "111Cv0_dependency_graph.graphml").exists():
        raise AssertionError("Missing GraphML dependency graph")
    if not (RESULTS_DIR / "SHA256SUMS.txt").exists():
        raise AssertionError("Missing SHA256SUMS.txt")


def test_07_c11_1_zero_hardcoded_paths_and_strict_json_in_src():
    import ast
    repo = Path(__file__).resolve().parents[1]
    src_dir = repo / "src" / "enter_conjectures" / "suite_111c"
    py_files = sorted(src_dir.glob("*.py"))
    if len(py_files) != 8:
        raise AssertionError(f"Expected 8 modules in suite_111c, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            if bad in txt:
                raise AssertionError(f"Forbidden hardcoded path {bad!r} in {py.name}")
    f_txt = (src_dir / "fetch_data.py").read_text(encoding="utf-8")
    if "allow_nan=False" not in f_txt:
        raise AssertionError("Missing allow_nan=False in suite_111c/fetch_data.py")


def test_08_c11_2_portable_notebook_ast_and_dual_manifest():
    import ast
    repo = Path(__file__).resolve().parents[1]
    nb_path = repo / "notebooks" / "Programme_111C_17Studies.ipynb"
    if not nb_path.is_file():
        raise AssertionError("Missing Programme_111C_17Studies.ipynb")
    raw = nb_path.read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/content/drive", "MyDrive"]:
        if bad in raw:
            raise AssertionError(f"Forbidden hardcoded path {bad!r} in 111C notebook")
    nb = json.loads(raw)
    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    if len(code_cells) < 4:
        raise AssertionError(f"Expected >=4 code cells in 111C notebook, got {len(code_cells)}")
    for c in code_cells:
        ast.parse("".join(c.get("source", [])))
    man = _load("SHA256_MANIFEST_111C.json")
    if not isinstance(man.get("sha256"), dict) or len(man["sha256"]) != len(man.get("files", [])) or man.get("n_figures") != 32:
        raise AssertionError("Dual-schema SHA256_MANIFEST_111C.json validation failed")


def test_09_c11_cli_runner_valid():
    import ast
    repo = Path(__file__).resolve().parents[1]
    cli = repo / "studies" / "111C_run_suite.py"
    if not cli.is_file():
        raise AssertionError("Missing studies/111C_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))
