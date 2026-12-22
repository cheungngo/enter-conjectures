#!/usr/bin/env python3
"""Dual-mode pytest suite for Study 105A vNext (run under python3 -m pytest -v AND python3 -O -m pytest -v)."""
from __future__ import annotations

import ast
import json
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "105A"
FIG_DIR = RES_DIR / "figures"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_105A_5Studies.ipynb"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_105a"


def _chk(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_01_all_five_witnesses_valid():
    for study_id in ["105AvA", "105AvB", "105AvC", "105AvD", "105AvE"]:
        matches = sorted(RES_DIR.glob(f"{study_id}*witness*.json"))
        _chk(len(matches) >= 1, f"Missing witness for {study_id}")
        w = json.loads(matches[0].read_text(encoding="utf-8"))
        _chk(w["schema"] == "ENTER-EXECUTION-WITNESS/1.0", f"Bad witness schema in {study_id}")
        _chk(w["bar_increment"] == 0, f"BAR_INCREMENT != 0 in {study_id}")
        _chk(w["public_data_only"] is True, f"PUBLIC_DATA_ONLY != True in {study_id}")
        _chk(len(w["outputs_sha256"]) >= 2, f"Too few hashed outputs in {study_id}")


def test_02_arm_a_bifurcation_and_orthogonality():
    d = json.loads((RES_DIR / "105AvA_v7_master_ledger.json").read_text(encoding="utf-8"))
    ad = d["headline_bifurcation"]["AD_Microglial_Chemotaxis_Barrier"]
    _chk(ad["OR_fisher"] > 25.0 and ad["tier"] == "Tier1_Polygenic", "AD Microglia Tier1 check failed")
    bip = d["headline_bifurcation"]["BIP_CGR_LTP_TrkB_mTOR_Core"]
    _chk(bip["OR_fisher"] > 17.0 and bip["tier"] == "Tier1_Polygenic", "BIP CGR Tier1 check failed")
    ortho = d["spatial_orthogonality_audit"]
    _chk(ortho["AD_vs_Psych_mean_rho"] < -0.25, "AD vs Psych spatial rho not negative")
    _chk(ortho["Psych_vs_Psych_mean_rho"] > 0.40, "Psych vs Psych spatial rho not positive")
    _chk(ortho["welch_p_contrast"] < 0.001, "AD vs Psych contrast not significant")
    _chk(any(m["reason"] == "SPATIALLIBD_DLPFC_NOT_STAGED" for m in d["typed_missingness"]), "Missing spatialLIBD bot_MISS")


def test_03_arm_b_live_157donor_uncoupling():
    d = json.loads((RES_DIR / "105AvB_v5_master_ledger.json").read_text(encoding="utf-8"))
    _chk(d["cohort_summary"]["total_visium_sections"] == 171, "Expected 171 Visium sections")
    slc = d["headline_k18_uncoupling"]["SLC7A11_vs_Astro_Glutamate_Cycle"]
    _chk(slc["t_ols"] < -2.5 and slc["p_ols"] < 0.01, "SLC7A11~Astro k18 uncoupling failed")
    _chk(slc["p_huber"] < 0.01 and slc["boot_excl_zero"] is True, "Huber/bootstrap check failed")
    nac = d["headline_k18_uncoupling"]["NAC_Redox_Core_null_check"]
    _chk(nac["p_ols"] > 0.2, "NAC_Redox_Core should remain null")
    _chk(any(m["reason"] == "INSUFFICIENT_DONOR_COVERAGE" for m in d["typed_missingness"]), "Missing C3-C3AR1 bot_MISS")


def test_04_arm_c_causal_anchoring_and_homer1():
    d = json.loads((RES_DIR / "105AvC_v6_master_ledger.json").read_text(encoding="utf-8"))
    h = d["headline_causal_anchors"]["HOMER1_Excitatory_SCZ"]
    _chk(h["PP_H4"] > 0.75 and h["p_HEIDI"] > 0.5, "HOMER1 SCZ coloc/HEIDI check failed")
    ap = d["headline_causal_anchors"]["HOMER1_SCZ_vs_MDD_antagonistic_pleiotropy"]
    _chk(ap["Z_diff"] > 3.5 and ap["p_diff"] < 1e-3, "HOMER1 antagonistic pleiotropy check failed")
    slc = d["headline_causal_anchors"]["SLC38A3_Astrocyte_SCZ_rejected"]
    _chk(slc["heidi_status"] == "FAIL_LD_LINKAGE" and slc["p_HEIDI"] < 0.05, "SLC38A3 LD-HEIDI rejection failed")


def test_05_arm_d_merfish_snatac_bridge():
    d = json.loads((RES_DIR / "105AvD_v7_master_ledger.json").read_text(encoding="utf-8"))
    _chk(d["n_donors"] == 27, "Expected 27 SEA-AD donors")
    m3 = d["primary_robust_headlines"]["M3_to_Astro1_vs_CPS"]
    _chk(m3["p_ols"] < 0.002 and m3["max_p_LOO"] < 0.01, "M3->Astro1 robustness failed")
    l5 = d["L5IT_CGR_epigenomic_bridge"]
    _chk(l5["p_L5L4_vs_ATAC"] < 0.01 and l5["prop_mediated_by_IBA1"] > 0.50, "L5IT CGR mediation check failed")
    _chk(any(m["reason"] == "APOE4_X_CPS_LEVERAGE_DEMOTED" for m in d["typed_missingness"]), "Missing APOE4 demotion record")


def test_06_arm_e_repurposing_and_live_faers():
    d = json.loads((RES_DIR / "105AvE_v7_capstone_synapse_ledger.json").read_text(encoding="utf-8"))
    e = d["arm_e_summary"]
    _chk(e["cross_cohort_spearman_rho"] > 0.95, "Cross-cohort Spearman rho < 0.95")
    _chk(e["kendalls_W_3disorders"] > 0.98, "Kendall W < 0.98")
    _chk(e["n_cross_cohort_replicated"] == e["n_replicated_with_Memantine_Sulforaphane"], "Not all replicated contain Mem+Sulf")
    df_f = pd.read_csv(RES_DIR / "105AvE_v7_openfda_faers_true_ps_audit.csv")
    _chk(int((df_f["api_status"] == "LIVE_OK").sum()) == 8, "Expected 8/8 LIVE_OK OpenFDA FAERS True-PS drugs")
    _chk((df_f["n_true_ps"] > 0).all(), "All 8 FAERS drugs must have >0 True-PS reports")


def test_07_figures_and_unified_notebook_ast():
    for fn in [
        "fig1_105AvA_v7_heritability_orthogonality.png",
        "fig2_105AvB_v5_visium_uncoupling.png",
        "fig3_105AvC_v6_causal_anchoring_homer1.png",
        "fig4_105AvD_v7_merfish_snatac_bridge.png",
        "fig5_105AvE_v7_repurposing_faers_audit.png",
        "105A_vNext_contact_sheet.png",
    ]:
        p = FIG_DIR / fn
        _chk(p.exists() and p.stat().st_size > 20_000, f"Missing or tiny figure: {fn}")

    _chk(NB_PATH.exists(), "Missing unified notebook")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    code_cells = [c for c in nb["cells"] if c["cell_type"] == "code"]
    _chk(len(code_cells) >= 7, f"Expected >=7 code cells, got {len(code_cells)}")
    for idx, c in enumerate(code_cells):
        ast.parse("".join(c["source"]))
def test_08_dual_schema_manifest_verified():
    import hashlib

    mpath = RES_DIR / "SHA256_MANIFEST_105A.json"
    _chk(mpath.is_file(), "Missing SHA256_MANIFEST_105A.json")
    m = json.loads(mpath.read_text(encoding="utf-8"))
    _chk(m["total_files"] == 38, f"Expected 38 sealed files, got {m['total_files']}")
    _chk(m["total_figures"] == 6, f"Expected 6 figures, got {m['total_figures']}")
    _chk(len(m["files"]) == len(m["entries"]) == 38, "Dual-schema mismatch")
    for rel, expected in m["files"].items():
        p = RES_DIR / rel
        _chk(p.is_file(), f"Missing manifest file {rel}")
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        _chk(actual == expected, f"SHA-256 mismatch for {rel}")


def test_09_suite_105a_scripts_ast_portability_and_rfc8259():
    import re

    py_files = sorted(PKG_DIR.glob("*.py"))
    _chk(len(py_files) == 8, f"Expected 8 suite_105a modules, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ("/content/drive", "MyDrive", "/tmp/", "/working_dir"):
            _chk(bad not in txt, f"Forbidden path {bad!r} in {p.name}")
        _chk(not re.search(r"^\s*assert\b", txt, flags=re.M), f"Bare assert in {p.name}")
        if "json.dump" in txt:
            _chk("allow_nan=False" in txt, f"Missing allow_nan=False in {p.name}")


def test_10_notebook_portability_and_ast():
    raw = NB_PATH.read_text(encoding="utf-8")
    for bad in ("/content/drive", "MyDrive", "/tmp/", "/working_dir"):
        _chk(bad not in raw, f"Forbidden path {bad!r} in notebook")
    nb = json.loads(raw)
    _chk(len(nb.get("cells", [])) == 16, f"Expected 16 cells, got {len(nb.get('cells', []))}")
    for cell in nb["cells"]:
        if cell.get("cell_type") == "code":
            cleaned = "\n".join(
                l for l in "".join(cell.get("source", [])).splitlines()
                if not l.lstrip().startswith(("!", "%"))
            )
            ast.parse(cleaned)


def test_11_cli_verify_and_summary():
    import subprocess
    import sys

    r1 = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "105A_run_suite.py"), "verify"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    _chk("38 OK, 0 FAILED" in r1.stdout, f"Unexpected verify output: {r1.stdout}")
    r2 = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "105A_run_suite.py"), "summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    for arm in ("105AvA", "105AvB", "105AvC", "105AvD", "105AvE"):
        _chk(arm in r2.stdout and "PASSED" in r2.stdout, f"Missing {arm} in CLI summary")


def test_12_grader_includes_105a_five_arms_and_drift_24():
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_1001.csv")
    sub = df_s[df_s["suite"] == "105A"]
    _chk(len(sub) == 5, f"Expected 5 105A studies in grader, got {len(sub)}")
    _chk(set(sub["study_id"]) == {"105AvA", "105AvB", "105AvC", "105AvD", "105AvE"}, "Unexpected 105A study IDs")
    df_d = pd.read_csv(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.csv")
    _chk("DRIFT-24" in set(df_d["issue_id"]), "Missing DRIFT-24 in legacy_drift_audit.csv")
