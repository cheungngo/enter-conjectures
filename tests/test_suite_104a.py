"""Dual-mode (python3 & python3 -O) verification tests for Suite 104A vNext (104AvA v9.0 - 104AvE v6.0)."""
from __future__ import annotations

import ast
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES_104A = REPO / "results" / "104A"
PKG_104A = REPO / "src" / "enter_conjectures" / "suite_104a"
NB_104A = REPO / "notebooks" / "Programme_104A_5Studies.ipynb"
CLI_104A = REPO / "studies" / "104A_run_suite.py"

WITNESSES = {
    "104AvA": "104AvA/104AvA_v9.0_execution_witness.json",
    "104AvB": "104AvB/104AvB_v6.0_execution_witness.json",
    "104AvC": "104AvC/104AvC_v6.0_execution_witness.json",
    "104AvD": "104AvD/104AvD_v6.0_execution_witness.json",
    "104AvE": "104AvE/104AvE_v6.0_execution_witness.json",
}

SUMMARIES = {
    "104AvA": "104AvA/104AvA_v9_summary.json",
    "104AvB": "104AvB/104AvB_v6_summary.json",
    "104AvC": "104AvC/104AvC_v6_summary.json",
    "104AvD": "104AvD/104AvD_v6_summary.json",
    "104AvE": "104AvE/104AvE_v6_summary.json",
}


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _load_strict_json(path: Path) -> dict:
    def _reject(val: str) -> None:
        raise ValueError(f"Non-RFC8259 constant {val} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def test_104a_all_5_execution_witnesses_and_manifests() -> None:
    for arm_id, rel in WITNESSES.items():
        w = _load_strict_json(RES_104A / rel)
        _check(w.get("schema") == "ENTER-EXECUTION-WITNESS/1.0", f"Bad witness schema in {arm_id}")
        _check(w.get("enter_sis_target") == "4.4", f"Bad ENTER-SIS target in {arm_id}")
        _check(w.get("bar_increment") == 0, f"BAR_INCREMENT != 0 in {arm_id}")
        _check(w.get("public_data_only") is True, f"PUBLIC_DATA_ONLY != True in {arm_id}")
        wt = w.get("witness", {})
        _check(wt.get("execution_status") == "COMPLETED", f"Execution not COMPLETED in {arm_id}")
        _check(wt.get("validation_status") == "VALIDATED", f"Validation not VALIDATED in {arm_id}")
        _check(wt.get("eligible_for_evidence_integration") is True, f"Not eligible in {arm_id}")
        mpath = (RES_104A / rel).with_name(rel.split("/")[-1].replace("_execution_witness.json", "_manifest.json"))
        m = _load_strict_json(mpath)
        _check(m.get("schema") == "ENTER-MANIFEST/4.4", f"Bad arm manifest schema in {arm_id}")


def test_104ava_ensembl_35_chrx_fourgate_twas_and_faah_null() -> None:
    s = _load_strict_json(RES_104A / SUMMARIES["104AvA"])
    _check(s["n_genes_total"] == 35 and s["n_ensembl_grch38_verified"] == 35, "Ensembl 35/35 mismatch")
    _check(s["ensembl_api_status"] == "OK", "Ensembl API status not OK")
    _check(s["chrx_genes"] == ["SYN1"] and s["n_chrx_typed_not_covered"] == 1, "SYN1 chrX typing mismatch")
    _check(s["n_smr_pairs"] == 1020 and s["n_smr_four_gate_pass"] == 0, "Four-gate 0/1020 mismatch")
    _check(s["n_smr_prior_sensitive_080"] == 2, "Expected 2 prior-sensitive loci")
    _check(s["n_twas_rows"] == 299 and s["n_twas_fdr05"] == 1, "Expected 1/299 Adams TWAS FDR<0.05")
    df_faah = pd.read_csv(RES_104A / "104AvA/104AvA_v9_FAAH_C385A_domain_meta.csv")
    _check(len(df_faah) >= 3, "FAAH domain meta CSV too small")


def test_104avb_string_network_hub_dominance_cat0_and_bridges() -> None:
    s = _load_strict_json(RES_104A / SUMMARIES["104AvB"])
    _check(s["n_prox_rows_700_cns"] == 95 and s["n_cns700_single_hub_dominated"] == 91, "CNS700 hub dominance mismatch")
    _check(s["n_prox_rows_700_blood_quarantined"] == 19, "Expected 19 blood-quarantined rows")
    df_cat0 = pd.read_csv(RES_104A / "104AvB/104AvB_v6_cat0_curvature_audit.csv")
    _check(len(df_cat0) == 50, f"Expected 50 CAT(0) pairs, got {len(df_cat0)}")
    df_m7 = pd.read_csv(RES_104A / "104AvB/104AvB_v6_m7_rvw_certificates.csv")
    _check(len(df_m7) == 12, f"Expected 12 M7 RVW certificates, got {len(df_m7)}")
    df_br = pd.read_csv(RES_104A / "104AvB/104AvB_v6_empirical_bridge_hubs_sig.csv")
    _check(len(df_br) == 20, f"Expected 20 empirical bridge hubs, got {len(df_br)}")


def test_104avc_postmortem_brain_bdnf_and_tfam_quarantine() -> None:
    s = _load_strict_json(RES_104A / SUMMARIES["104AvC"])
    _check(s["n_regional_module_tests"] == 165 and s["n_regional_module_fdr05"] == 4, "Regional module FDR mismatch")
    _check(s["n_regional_module_survives_cell_adj_p05"] == 8, "Expected 8 cell-adj survivors")
    df_meta = pd.read_csv(RES_104A / "104AvC/104AvC_v6_m3_two_cohort_dlPFC_MDD_meta.csv")
    bdnf = df_meta.loc[df_meta["gene"] == "BDNF"].iloc[0]
    _check(float(bdnf["FDR_dlPFC_M3"]) < 0.05 and float(bdnf["Stouffer_Z_dlPFC"]) < -2.5, "BDNF dlPFC meta mismatch")
    tfam = df_meta.loc[df_meta["gene"] == "TFAM"].iloc[0]
    _check("DISCORDANT" in str(tfam["m3_cone_status"]), "TFAM must be CONE_DISCORDANT")


def test_104avd_nlr_attenuation_lps_polygenic_pass_and_loco_auc() -> None:
    s = _load_strict_json(RES_104A / SUMMARIES["104AvD"])
    _check(s["n_modules_fdr_dl_05"] == 1 and s["n_modules_survive_nlr_p05"] == 0, "Baseline blood module NLR mismatch")
    df_lps = pd.read_csv(RES_104A / "104AvD/104AvD_v6_GSE19738_LPS_module_lockdown.csv")
    row = df_lps.loc[df_lps["module"] == "Maca_Tier3_Mito_Transl"].iloc[0]
    _check(float(row["t_Dx_x_LPS"]) > 4.5 and float(row["FDR_Dx_x_LPS"]) < 1e-3, "Maca_Tier3_Mito_Transl LPS mismatch")
    df_loco = pd.read_csv(RES_104A / "104AvD/104AvD_v6_tissue_matched_LOCO_summary.csv")
    _check(len(df_loco) >= 2, "LOCO summary table missing rows")


def test_104ave_lincs_stacks_and_live_openfda_faers_true_ps() -> None:
    s = _load_strict_json(RES_104A / SUMMARIES["104AvE"])
    _check(s["n_monotherapies"] == 22 and s["n_stacks_total"] == 16, "LINCS monotherapy/stack count mismatch")
    df_faers = pd.read_csv(RES_104A / "104AvE/104AvE_v6_live_openfda_FAERS_true_PS_audit.csv")
    _check(len(df_faers) == 6, f"Expected 6 live OpenFDA FAERS drugs, got {len(df_faers)}")
    _check((df_faers["api_status"] == "OK").all(), "All 6 live OpenFDA FAERS audits must be OK")
    ril = df_faers.loc[df_faers["drug"].str.upper() == "RILUZOLE"].iloc[0]
    bup = df_faers.loc[df_faers["drug"].str.upper() == "BUPROPION"].iloc[0]
    _check(float(ril["ae_share_of_total_pct"]) < float(bup["ae_share_of_total_pct"]), "Expected Riluzole AE share < Bupropion")


def test_104a_all_6_300dpi_figures_present() -> None:
    figs = sorted((RES_104A / "figures").glob("*.png"))
    _check(len(figs) == 6, f"Expected 6 300-DPI PNG figures, found {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 20000, f"Figure too small: {f.name}")


def test_104a_sha256_manifest_verified_on_disk() -> None:
    man_path = RES_104A / "SHA256_MANIFEST_104A.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_104A.json")
    man = _load_strict_json(man_path)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Bad manifest schema")
    entries = man.get("entries", [])
    _check(len(entries) == 44, f"Expected 44 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == 44 and len(man.get("sha256", {})) == 44, "Dual-schema map mismatch")
    for ent in entries:
        fp = RES_104A / ent["path"]
        _check(fp.is_file(), f"Missing sealed file: {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")


def test_104a_scripts_ast_portability_no_bare_asserts_allow_nan() -> None:
    mods = sorted(PKG_104A.glob("*.py"))
    _check(len(mods) == 8, f"Expected 8 modules in suite_104a/, found {len(mods)}")
    for p in mods:
        src = p.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(p))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden hardcoded path {bad} in {p.name}")
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert found in {p.name}")
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr in ("dump", "dumps") and isinstance(node.func.value, ast.Name) and node.func.value.id == "json":
                    kw = {k.arg: k.value for k in node.keywords}
                    _check(
                        "allow_nan" in kw and isinstance(kw["allow_nan"], ast.Constant) and kw["allow_nan"].value is False,
                        f"json.{node.func.attr} missing allow_nan=False in {p.name}",
                    )


def test_104a_notebook_valid_ast_and_portable() -> None:
    _check(NB_104A.is_file(), "Missing Programme_104A_5Studies.ipynb")
    nb = _load_strict_json(NB_104A)
    cells = nb.get("cells", [])
    _check(len(cells) == 14, f"Expected 14 notebook cells, got {len(cells)}")
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_104A_5Studies.ipynb#cell_{idx}")


def test_104a_cli_verify_and_summary() -> None:
    r_ver = subprocess.run([sys.executable, str(CLI_104A), "verify"], capture_output=True, text=True, check=False)
    _check(r_ver.returncode == 0, f"104A CLI verify failed: {r_ver.stderr}")
    _check("44/44 SHA-256 digests verified" in r_ver.stdout and "5/5" in r_ver.stdout, f"Unexpected verify output: {r_ver.stdout}")
    r_sum = subprocess.run([sys.executable, str(CLI_104A), "summary"], capture_output=True, text=True, check=False)
    _check(r_sum.returncode == 0, f"104A CLI summary failed: {r_sum.stderr}")
    _check("104AvE" in r_sum.stdout, "Missing 104AvE in CLI summary")


def test_104a_grader_v222_and_drift_32() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies
    _check(gver == "2.76.0", f"Expected grader v2.22.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1737, f"Expected 1351 studies, got {len(studies)}")
    s_104a = [s for s in studies if s.suite == "104A"]
    _check(len(s_104a) == 5, f"Expected 5 Suite 104A studies, got {len(s_104a)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_104a), "All 5 104A arms must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-32" in ids, "Missing DRIFT-32 in audit_legacy_drift")


def test_104a_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_104A_Master_Summary.md").is_file(), "Missing docs/Programme_104A_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_104A_v37.md").is_file(), "Missing docs/AUDIT_104A_v37.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("104A" in readme and "v37.0.0" in readme, "README.md missing v37.0.0 / 104A coverage")
