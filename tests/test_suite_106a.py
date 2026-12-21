#!/usr/bin/env python3
"""Zero-bare-assert dual-mode pytest suite for Study 106A vNext (ENTER-SIS 4.4 / enter-genomics v0.10.0).
Executes identically under `python3 -m pytest` and `python3 -O -m pytest`.
"""
import ast
import hashlib
import json
import sys
from pathlib import Path
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
RES = REPO_ROOT / "results" / "106A"
FIG = RES / "figures"
SRC_106A = REPO_ROOT / "src" / "enter_conjectures" / "suite_106a"

ARMS = [
    ("106AvA_v8", "106AvA_v8.0"),
    ("106AvB_v4", "106AvB_v4.0"),
    ("106AvC_v4", "106AvC_v4.0"),
    ("106AvD_v4", "106AvD_v4.0"),
    ("106AvE_v4", "106AvE_v4.0"),
    ("106AvF_v5", "106AvF_v5.0"),
]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


@pytest.mark.parametrize("arm_dir,prefix", ARMS)
def test_execution_witness_and_governance(arm_dir, prefix):
    wpath = RES / arm_dir / f"{prefix}_execution_witness.json"
    _check(wpath.is_file(), f"Missing witness: {wpath}")
    w = json.loads(wpath.read_text(encoding="utf-8"))
    _check(w.get("schema") == "ENTER-EXECUTION-WITNESS/1.0", "Bad witness schema")
    _check(w.get("bar_increment") == 0, "BAR_INCREMENT != 0")
    _check(w.get("public_data_only") is True, "public_data_only != True")
    _check(w.get("zero_imputed_missingness") is False, "zero_imputed_missingness != False")
    _check(w.get("enter_core_witness_verified") is True, "enter_core_witness_verified != True")


@pytest.mark.parametrize("arm_dir,prefix", ARMS)
def test_sha256_manifest_integrity(arm_dir, prefix):
    mpath = RES / arm_dir / f"{prefix}_SHA256_manifest.txt"
    _check(mpath.is_file(), f"Missing manifest: {mpath}")
    checked = 0
    for line in mpath.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 2 and len(parts[0]) == 64:
            expected_hex, fname = parts[0], parts[1]
            fpath = RES / arm_dir / Path(fname).name
            _check(fpath.is_file(), f"Manifest file missing: {fpath}")
            h = hashlib.sha256(fpath.read_bytes()).hexdigest()
            _check(h == expected_hex, f"SHA-256 mismatch for {fpath}")
            checked += 1
    _check(checked >= 4, f"Too few files verified in {mpath}: {checked}")


def test_bot_miss_never_zero():
    if str(REPO_ROOT / "src") not in sys.path:
        sys.path.insert(0, str(REPO_ROOT / "src"))
    from enter_conjectures.suite_106a import enter_sis44_runtime as rt
    m = rt.bot_miss("TEST_REASON")
    _check(m["sentinel"] != 0.0, "bot_MISS sentinel must never equal 0.0")
    _check("bot_MISS" in str(m["sentinel"]), "bot_MISS token missing")


def test_arm_a_blood_brain_flip():
    df = pd.read_csv(RES / "106AvA_v8" / "106AvA_v8_blood_brain_flip_audit.csv")
    row = df[df["stratum"] == "All_Probes"].iloc[0]
    _check(row["Z_fisher_flip"] < -7.0, f"Unexpected Z_fisher_flip: {row['Z_fisher_flip']}")
    _check(row["p_fisher_flip"] < 1e-12, f"Unexpected p_fisher_flip: {row['p_fisher_flip']}")


def test_arm_b_vmp_escalation():
    df = pd.read_csv(RES / "106AvB_v4" / "106AvB_v4_vmp_orthogonality_escalation.csv")
    fep = df[df["comparison"].str.contains("Stage1_FEP")].iloc[0]["n_VMP_FDR05"]
    chron = df[df["comparison"].str.contains("Chronic_All4")].iloc[0]["n_VMP_FDR05"]
    _check(fep == 1, f"Expected Stage1_FEP VMP=1, got {fep}")
    _check(chron >= 900, f"Expected Chronic_All4 VMP>=900, got {chron}")


def test_arm_c_live_clr_ilr_hc3():
    df = pd.read_csv(RES / "106AvC_v4" / "106AvC_v4_compositional_CLR_ILR_HC3_audit.csv")
    full_m = df[(df["model"] == "Full_Adjusted") & (df["target"] == "CLR_Microglia")].iloc[0]
    _check(full_m["n_donors"] == 431, f"Expected 431 donors, got {full_m['n_donors']}")
    _check(full_m["beta_SCZ"] > 0.2, f"Expected beta_SCZ > 0.2, got {full_m['beta_SCZ']}")
    _check(full_m["p_HC3"] < 0.05, f"Expected p_HC3 < 0.05, got {full_m['p_HC3']}")


def test_arm_d_mr_and_mediation():
    mr = pd.read_csv(RES / "106AvD_v4" / "106AvD_v4_bidirectional_6est_MR.csv")
    _check(len(mr) == 6, f"Expected 6 MR rows, got {len(mr)}")
    scz_anx = mr[(mr["exposure"] == "SCZ_CLOZUK") & (mr["outcome"] == "ANX_Strom2026")].iloc[0]
    _check(scz_anx["n_iv"] == 76, f"Expected 76 IVs, got {scz_anx['n_iv']}")
    _check(scz_anx["p_IVW"] < 1e-12, f"Expected p_IVW < 1e-12, got {scz_anx['p_IVW']}")
    med = pd.read_csv(RES / "106AvD_v4" / "106AvD_v4_mediation_MC10k_bootstrap.csv")
    _check(len(med) >= 2, f"Expected >=2 mediation rows, got {len(med)}")


def test_arm_e_spatial_hc3_and_discordance():
    dc = pd.read_csv(RES / "106AvE_v4" / "106AvE_v4_donor_differential_coupling_HC3.csv")
    top = dc.sort_values("p_k6_HC3").iloc[0]
    _check(top["FDR_k6_HC3"] < 0.05, f"Expected top FDR < 0.05, got {top['FDR_k6_HC3']}")
    svt = pd.read_csv(RES / "106AvE_v4" / "106AvE_v4_state_vs_trait_discordance.csv")
    _check(len(svt) == 130, f"Expected 130 state-vs-trait cells, got {len(svt)}")


def test_arm_f_lincs_and_live_openfda_true_ps():
    mono = pd.read_csv(RES / "106AvF_v5" / "106AvF_v5_monotherapy_5state_IUT.csv")
    _check(len(mono) == 28, f"Expected 28 drugs, got {len(mono)}")
    missing_rows = mono[mono["mean_Z_5State"].isna()]
    _check(set(missing_rows["drug"]) == {"N-Acetylcysteine", "Dextromethorphan", "Fisetin"}, "Missing drug set mismatch")
    wf = json.loads((RES / "106AvF_v5" / "106AvF_v5.0_execution_witness.json").read_text(encoding="utf-8"))
    _check(len(wf.get("missingness_ledger", [])) >= 3, "Missingness ledger incomplete")
    ranked = mono[mono["present_in_lincs"] == True].dropna(subset=["mean_Z_5State"]).sort_values("mean_Z_5State")
    _check(ranked.iloc[0]["drug"] == "Memantine", "Expected Memantine #1")
    _check(ranked.iloc[1]["drug"] == "Metformin", "Expected Metformin #2")
    faers = pd.read_csv(RES / "106AvF_v5" / "106AvF_v5_openfda_faers_true_ps_audit.csv")
    _check(len(faers) == 8, f"Expected 8 FAERS rows, got {len(faers)}")
    _check(bool((faers["status"] == "LIVE_TRUE_PS_OK").all()), "Not all FAERS rows LIVE_TRUE_PS_OK")
    _check(bool((faers["n_true_ps"] <= faers["n_sampled"]).all()), "True-PS exceeded sampled count")


def test_all_six_figures_exist():
    expected = [
        "fig1_106AvA_blood_brain_flip.png",
        "fig2_106AvB_vmp_chronicity.png",
        "fig3_106AvC_clr_ilr_microglia.png",
        "fig4_106AvD_mr_mediation_coloc.png",
        "fig5_106AvE_spatial_state_vs_trait.png",
        "fig6_106AvF_lincs_openfda_true_ps.png",
    ]
    for fn in expected:
        p = FIG / fn
        _check(p.is_file() and p.stat().st_size > 20_000, f"Missing or small figure: {p}")


def test_a106_1_zero_hardcoded_paths_and_rfc8259_in_src():
    py_files = sorted(SRC_106A.glob("*.py"))
    _check(len(py_files) == 8, f"Expected 8 modules in suite_106a, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden hardcoded path {bad!r} in {py.name}")
    rt_txt = (SRC_106A / "enter_sis44_runtime.py").read_text(encoding="utf-8")
    _check("allow_nan=False" in rt_txt, "enter_sis44_runtime.py must enforce allow_nan=False")


def test_a106_2_portable_notebook_ast_and_dual_manifest():
    nb_path = REPO_ROOT / "notebooks" / "Programme_106A_6Studies.ipynb"
    _check(nb_path.is_file(), "Missing Programme_106A_6Studies.ipynb")
    raw = nb_path.read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
        _check(bad not in raw, f"Forbidden hardcoded path {bad!r} in 106A notebook")
    nb = json.loads(raw)
    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    _check(len(code_cells) >= 8, f"Expected >=8 code cells in 106A notebook, got {len(code_cells)}")
    for c in code_cells:
        src = "".join(c.get("source", []))
        lines_no_magic = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
        ast.parse(lines_no_magic)
    man = json.loads((RES / "SHA256_MANIFEST_106A.json").read_text(encoding="utf-8"))
    _check(isinstance(man.get("sha256"), dict) and len(man["sha256"]) == len(man.get("files", [])), "Dual-schema manifest mismatch")
    _check(man.get("n_figures") == 7, f"Expected 7 PNGs (6 figs + contact sheet), got {man.get('n_figures')}")


def test_a106_6_cli_runner_valid():
    cli = REPO_ROOT / "studies" / "106A_run_suite.py"
    _check(cli.is_file(), "Missing studies/106A_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))
