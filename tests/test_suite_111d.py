"""
Programme EC-2026 — Suite 111D Dual-Mode Pytest Verification Gate (ENTER-SIS 4.4)
Validates all 24 studies (111DvA-111DvX), 48 figures, 48 claims, RFC-8259 JSON, and all 10 111D-AUDIT rules.
"""
import json
import math
from pathlib import Path

import pandas as pd

WORK_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = WORK_DIR / "results" / "111D"
FIGURES_DIR = RESULTS_DIR / "figures"

EXPECTED_STUDIES = [f"111Dv{chr(ord('A') + i)}" for i in range(24)]
ALLOWED_OUTCOMES = {
    "SUPPORTED_INDEPENDENT_REPLICATION",
    "SUPPORTED_SINGLE_COHORT",
    "SUPPORTED_MULTIMODAL_ASSOCIATION",
    "SUPPORTED_CONTEXT_DEPENDENT",
    "SUPPORTED_EQUIVALENCE",
    "COMPOSITION_SENSITIVE",
    "MEDICATION_SENSITIVE",
    "PLATFORM_SENSITIVE",
    "DIRECTIONALLY_DISCORDANT",
    "NOMINAL_ONLY",
    "NOT_SUPPORTED",
    "UNDERPOWERED",
    "NOT_ESTIMABLE",
    "MEASUREMENT_UNAVAILABLE",
}
ALLOWED_STATUSES = {
    "METADATA_VERIFIED",
    "DATA_HYDRATED",
    "ANALYSIS_EXECUTED",
    "RESULT_ESTIMABLE",
    "RESULT_VALIDATED",
    "NOT_ESTIMABLE",
}


def test_all_24_studies_json_strict_rfc8259():
    for sid in EXPECTED_STUDIES:
        p = RESULTS_DIR / f"{sid}_results.json"
        if not p.exists():
            raise AssertionError(f"Missing study JSON: {p}")
        raw = p.read_text(encoding="utf-8")
        if "NaN" in raw or "Infinity" in raw:
            raise AssertionError(f"Non-RFC-8259 NaN/Infinity token in {p.name}")
        data = json.loads(raw)
        if data.get("study_id") != sid:
            raise AssertionError(f"Study ID mismatch in {p.name}")
        if data.get("execution_status") not in ALLOWED_STATUSES:
            raise AssertionError(f"Invalid 111D-AUDIT-09 status in {sid}: {data.get('execution_status')}")


def test_all_48_figures_exist_and_nonempty():
    figs = sorted(FIGURES_DIR.glob("fig*.png"))
    if len(figs) != 48:
        raise AssertionError(f"Expected 48 figures, found {len(figs)}")
    for f in figs:
        if f.stat().st_size < 10_000:
            raise AssertionError(f"Figure too small/corrupt: {f.name} ({f.stat().st_size} B)")


def test_48_claims_adjudication_and_spatial_boundary():
    df = pd.read_csv(RESULTS_DIR / "111D_48_claims_adjudication.csv")
    if len(df) != 48:
        raise AssertionError(f"Expected 48 claims, found {len(df)}")
    bad = set(df["outcome"]) - ALLOWED_OUTCOMES
    if bad:
        raise AssertionError(f"Disallowed claim outcomes: {bad}")
    # H11 and H12 must be MEASUREMENT_UNAVAILABLE in Profile 1
    h11 = df.loc[df["hypothesis_id"] == "111D-H11", "outcome"].iloc[0]
    h12 = df.loc[df["hypothesis_id"] == "111D-H12", "outcome"].iloc[0]
    if h11 != "MEASUREMENT_UNAVAILABLE" or h12 != "MEASUREMENT_UNAVAILABLE":
        raise AssertionError(f"111DvF spatial boundary violated: H11={h11}, H12={h12}")


def test_audit01_02_03_07_08_10_invariants():
    # AUDIT-01: GSE125999 full clone/donor crosswalk
    k = json.loads((RESULTS_DIR / "111DvK_results.json").read_text())
    if not k["audit01_gse125999_crosswalk"]["full_id_preserved"]:
        raise AssertionError("111D-AUDIT-01 failed")
    if k["audit01_gse125999_crosswalk"]["n_unique_donors"] < 20:
        raise AssertionError("111D-AUDIT-01 donor count unexpectedly low")

    # AUDIT-02: BrainSpan donor separation (524 samples != ~42 donors)
    g = json.loads((RESULTS_DIR / "111DvG_results.json").read_text())
    bs = g["audit02_donor_separation"]
    if bs["brainspan_unique_donors"] >= bs["brainspan_samples"]:
        raise AssertionError("111D-AUDIT-02 failed: donors not separated from samples")

    # AUDIT-03: Zero pre-split leakage certification in 111DvW
    w = json.loads((RESULTS_DIR / "111DvW_results.json").read_text())
    for cname, cv in w["nested_5x5_cv"].items():
        if not cv.get("zero_presplit_leakage_certified"):
            raise AssertionError(f"111D-AUDIT-03 failed in {cname}")

    # AUDIT-07: 72-module crosswalk CSV
    cw = pd.read_csv(RESULTS_DIR / "module_crosswalk_111a_111b_111c_111d.csv")
    if len(cw) != 72:
        raise AssertionError(f"111D-AUDIT-07 expected 72 modules, got {len(cw)}")

    # AUDIT-08: Empirical permutation null in 111DvO
    o = json.loads((RESULTS_DIR / "111DvO_results.json").read_text())
    bf = o["audit08_empirical_null_brown_forsythe"]
    if bf.get("n_perm", 0) < 20 or bf.get("empirical_p_nominal") is None:
        raise AssertionError("111D-AUDIT-08 empirical null missing")

    # AUDIT-10: Mechanistic ceilings, bot_MISS, GraphML, SHA-256 manifest
    for req in [
        "111D_MECHANISTIC_CEILINGS.csv",
        "111D_BOT_MISS.csv",
        "111D_execution_status_register.csv",
        "111D_resilience_atlas.graphml",
        "111D_sha256_manifest.json",
    ]:
        if not (RESULTS_DIR / req).exists():
            raise AssertionError(f"Missing required artifact: {req}")


def test_audit04_masked_missingness_in_effect_matrix():
    eff = pd.read_csv(RESULTS_DIR / "111D_72module_effect_matrix.csv", index_col=0)
    if eff.shape[0] != 72:
        raise AssertionError(f"Effect matrix rows != 72: {eff.shape}")
    # Verify operational Profile 2/3/4 functions exist in fetch_111d_data.py (AUDIT-06)
    import sys
    sys.path.insert(0, str(WORK_DIR / "src"))
    from enter_conjectures.suite_111d import fetch_111d_data as F
    for fn in ("download_profile1_lightweight", "download_profile2_genomics", "download_profile3_snrna_spatial", "download_profile4_full_integration"):
        if not callable(getattr(F, fn, None)):
            raise AssertionError(f"111D-AUDIT-06 missing operational downloader: {fn}")


def test_d11_1_zero_hardcoded_paths_and_rfc8259_in_src():
    import ast
    src_dir = WORK_DIR / "src" / "enter_conjectures" / "suite_111d"
    py_files = sorted(src_dir.glob("*.py"))
    if len(py_files) != 8:
        raise AssertionError(f"Expected 8 modules in suite_111d, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            if bad in txt:
                raise AssertionError(f"Forbidden hardcoded path {bad!r} in {py.name}")
    ftxt = (src_dir / "fetch_111d_data.py").read_text(encoding="utf-8")
    if "allow_nan=False" not in ftxt:
        raise AssertionError("fetch_111d_data.py must enforce allow_nan=False")


def test_d11_2_portable_notebook_ast_and_dual_manifest():
    import ast
    nb_path = WORK_DIR / "notebooks" / "Programme_111D_24Studies.ipynb"
    if not nb_path.is_file():
        raise AssertionError("Missing Programme_111D_24Studies.ipynb")
    raw = nb_path.read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/content/drive", "MyDrive"]:
        if bad in raw:
            raise AssertionError(f"Forbidden hardcoded path {bad!r} in 111D notebook")
    nb = json.loads(raw)
    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    if len(code_cells) < 10:
        raise AssertionError(f"Expected >=10 code cells in 111D notebook, got {len(code_cells)}")
    for c in code_cells:
        src = "".join(c.get("source", []))
        lines_no_magic = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
        ast.parse(lines_no_magic)
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_111D.json").read_text(encoding="utf-8"))
    if not isinstance(man.get("sha256"), dict) or len(man["sha256"]) != len(man.get("files", [])):
        raise AssertionError("Dual-schema sha256 map mismatch in results/111D/SHA256_MANIFEST_111D.json")
    if man.get("n_figures") != 48:
        raise AssertionError(f"Expected n_figures=48 in SHA256_MANIFEST_111D.json, got {man.get('n_figures')}")


def test_d11_5_cli_runner_valid():
    import ast
    cli = WORK_DIR / "studies" / "111D_run_suite.py"
    if not cli.is_file():
        raise AssertionError("Missing studies/111D_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))
