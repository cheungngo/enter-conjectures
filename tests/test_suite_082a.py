"""Dual-mode (python3 & python3 -O) verification tests for Suite 082A vNext (082AvB v10.0 - 082AvG v5.0)."""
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
RES_082A = REPO / "results" / "082A"
PKG_082A = REPO / "src" / "enter_conjectures" / "suite_082a"
NB_082A = REPO / "notebooks" / "Programme_082A_6Studies.ipynb"
CLI_082A = REPO / "studies" / "082A_run_suite.py"

WITNESS_FILES = {
    "082AvB": "082AvB_witness.json",
    "082AvC": "082AvC_witness.json",
    "082AvD": "082AvD_witness.json",
    "082AvE": "082AvE_witness.json",
    "082AvF": "082AvF_witness.json",
    "082AvG": "082AvG_witness.json",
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


def test_082a_all_6_witnesses_valid_and_4of4_gates_pass() -> None:
    for arm_id, wname in WITNESS_FILES.items():
        wf = RES_082A / wname
        _check(wf.is_file(), f"Missing witness {wname}")
        w = _load_strict_json(wf)
        _check(w.get("schema") == "ENTER-EXECUTION-WITNESS/1.0", f"Bad witness schema in {arm_id}")
        _check(w.get("enter_sis_version") == "4.4", f"Bad ENTER-SIS version in {arm_id}")
        locks = w.get("epistemic_locks", {})
        _check(locks.get("PUBLIC_DATA_ONLY") is True, f"PUBLIC_DATA_ONLY != True in {arm_id}")
        _check(locks.get("BAR_INCREMENT") == 0, f"BAR_INCREMENT != 0 in {arm_id}")
        _check(locks.get("bot_MISS_neq_zero") is True, f"bot_MISS_neq_zero != True in {arm_id}")
        gates = w.get("gates", {})
        _check(len(gates) == 4 and all(bool(v) for v in gates.values()), f"Not all 4/4 gates PASS in {arm_id}")


def test_082avb_limd1_tier1_lars2_distinct_and_cgr_null() -> None:
    m = _load_strict_json(RES_082A / "082AvB_witness.json")["summary_metrics"]
    _check(m["n_smr_rows"] == 1536, f"Expected 1536 SMR rows, got {m['n_smr_rows']}")
    _check(m["n_tier1_coloc_heidi"] == 1, "Expected 1 Tier-1 coloc+HEIDI anchor")
    _check(math.isclose(m["limd1_oligo_fatigue_PP_H4"], 0.9121, rel_tol=1e-3), "LIMD1 PP.H4 mismatch")
    _check(math.isclose(m["lars2_exn_fatigue_PP_H3"], 0.8203, rel_tol=1e-3), "LARS2 PP.H3 mismatch")
    _check(m["cgr_bridge_max_PP_H4"] < 0.10, "CGR bridge max PP.H4 must be < 0.10")


def test_082avc_neuronal_mito_collapse_bulk_masking_and_opc_mbp() -> None:
    m = _load_strict_json(RES_082A / "082AvC_witness.json")["summary_metrics"]
    _check(m["n_bulk_masked_modules"] == 3, f"Expected 3 bulk-masked modules, got {m['n_bulk_masked_modules']}")
    _check(m["mito_inh_beta"] < -0.30 and m["mito_inh_FDR"] < 0.05, "Inh neuronal mito collapse mismatch")
    _check(abs(m["mito_bulk_beta"]) < 0.05 and m["mito_bulk_p"] > 0.50, "Bulk masking null mismatch")
    _check(m["mbp_opc_log2FC"] > 0.60 and m["mbp_opc_FDR"] < 0.05, "OPC MBP elevation mismatch")
    _check(m["top_concordant_trait"] == "MDD4a_SleepProb", "Expected MDD4a_SleepProb top concordant trait")


def test_082avd_purinergic_uncoupling_nampt_gls_and_lodo_stability() -> None:
    m = _load_strict_json(RES_082A / "082AvD_witness.json")["summary_metrics"]
    _check(m["n_lodo_robust_pairs"] == 12 and m["lodo_all_sign_stable"] is True, "LODO sign stability mismatch")
    _check(math.isclose(m["purinergic_mdd_rel_pct_shift"], -32.32, rel_tol=1e-2), "Purinergic shift mismatch")
    _check(m["nampt_slc1a3_p_GLS"] < 0.05, "NAMPT-SLC1A3 GLS p mismatch")
    _check(m["ppp1cb_dlg4_scz_rel_pct_shift"] > 90.0, "PPP1CB-DLG4 SCZ hyper-coupling mismatch")


def test_082ave_bmi_polarity_and_mvmr_tg_t2d_drivers() -> None:
    m = _load_strict_json(RES_082A / "082AvE_witness.json")["summary_metrics"]
    _check(m["n_mvmr_cond_F_pass"] == 200 and m["n_mvmr_fdr_lt_005"] == 20, "MVMR pass count mismatch")
    _check(m["bmi_polarity_b_WtGain"] > 0.85 and m["bmi_polarity_b_WtLoss"] < -0.50, "BMI polarity mismatch")
    _check(m["bmi_polarity_Z"] > 14.0, "BMI polarity Z mismatch")
    _check(m["tg_mvmr_anhedonia_FDR"] < 0.005 and m["t2d_mvmr_wtgain_FDR"] < 0.05, "MVMR TG/T2D FDR mismatch")


def test_082avf_lps_lockdown_and_acute_remitted_nad() -> None:
    m = _load_strict_json(RES_082A / "082AvF_witness.json")["summary_metrics"]
    _check(m["lps_n_fdr_lt_005"] == 3, "Expected 3 LPS FDR<0.05 modules")
    _check(m["lps_mito_translation_beta"] > 0.45 and m["lps_mito_translation_FDR"] < 0.005, "LPS mito translation mismatch")
    _check(m["acute_vs_remitted_nad_b_DL"] > 1.0 and m["acute_vs_remitted_nad_FDR"] < 0.01, "Acute vs Remitted NAD mismatch")
    _check(m["loco_n_sig_p_lt_005"] == 5, "Expected 5 LOCO sig tasks")


def test_082avg_bup_ril_6of6_fluoxetine_hazard_and_live_8of8_faers() -> None:
    m = _load_strict_json(RES_082A / "082AvG_witness.json")["summary_metrics"]
    _check(m["n_all_pairs_landscape"] == 210 and m["n_pairs_concordant_6of6"] == 1, "Expected 1/210 6/6 concordant pair")
    _check(math.isclose(m["bup_ril_mean_Z_6Axis"], -0.574, rel_tol=1e-2), "Bup+Ril mean Z mismatch")
    _check(m["fluoxetine_ppd_haz_Z"] > 2.5 and m["fluoxetine_ppd_flag"] is True, "Fluoxetine PPD hazard mismatch")
    _check(m["faers_drugs_queried"] == 8 and m["faers_drugs_http200"] == 8, "Expected 8/8 live OpenFDA FAERS HTTP 200")
    _check(m["faers_total_true_ps_reports"] == 206, "Expected 206 True-PS FAERS reports")


def test_082a_live_faers_csv_integrity() -> None:
    df = pd.read_csv(RES_082A / "082AvG_v5_live_openfda_true_ps_audit.csv")
    _check(len(df) == 8, f"Expected 8 FAERS rows, got {len(df)}")
    _check(int(df["True_PS_Reports"].sum()) == 206, "Expected 206 summed True-PS reports in CSV")


def test_082a_sha256_manifest_34_files_verified_on_disk() -> None:
    man_path = RES_082A / "SHA256_MANIFEST_082A.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_082A.json")
    man = _load_strict_json(man_path)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Bad manifest schema")
    entries = man.get("entries", [])
    _check(len(entries) == 34, f"Expected 34 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == 34 and len(man.get("sha256", {})) == 34, "Dual-schema map mismatch")
    for ent in entries:
        fp = RES_082A / ent["path"]
        _check(fp.is_file(), f"Missing sealed file: {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")


def test_082a_scripts_ast_portability_no_bare_asserts_allow_nan_no_import_mkdir() -> None:
    mods = sorted(PKG_082A.glob("*.py"))
    _check(len(mods) == 9, f"Expected 9 modules in suite_082a/, found {len(mods)}")
    for p in mods:
        src = p.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(p))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden hardcoded path {bad} in {p.name}")
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert found in {p.name}")
        for node in tree.body:
            if isinstance(node, ast.Expr) and isinstance(node.value, ast.Call):
                fn = node.value.func
                if isinstance(fn, ast.Attribute) and fn.attr == "mkdir":
                    raise AssertionError(f"Top-level import-time mkdir() in {p.name}")
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr in ("dump", "dumps") and isinstance(node.func.value, ast.Name) and node.func.value.id == "json":
                    kw = {k.arg: k.value for k in node.keywords}
                    _check(
                        "allow_nan" in kw and isinstance(kw["allow_nan"], ast.Constant) and kw["allow_nan"].value is False,
                        f"json.{node.func.attr} missing allow_nan=False in {p.name}",
                    )


def test_082a_notebook_valid_and_portable() -> None:
    _check(NB_082A.is_file(), "Missing Programme_082A_6Studies.ipynb")
    nb = _load_strict_json(NB_082A)
    cells = nb.get("cells", [])
    _check(len(cells) == 18, f"Expected 18 notebook cells, got {len(cells)}")
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_082A_6Studies.ipynb#cell_{idx}")


def test_082a_cli_verify_and_summary() -> None:
    r_ver = subprocess.run([sys.executable, str(CLI_082A), "verify"], capture_output=True, text=True, check=False)
    _check(r_ver.returncode == 0, f"082A CLI verify failed: {r_ver.stderr}")
    _check("34/34 SHA-256" in r_ver.stdout and "6/6" in r_ver.stdout, f"Unexpected verify output: {r_ver.stdout}")
    r_sum = subprocess.run([sys.executable, str(CLI_082A), "summary"], capture_output=True, text=True, check=False)
    _check(r_sum.returncode == 0, f"082A CLI summary failed: {r_sum.stderr}")
    _check("082AvG" in r_sum.stdout, "Missing 082AvG in CLI summary")


def test_082a_grader_v220_and_drift_30() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies
    _check(gver == "2.40.0", f"Expected grader v2.20.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1001, f"Expected 1001 studies, got {len(studies)}")
    s_082a = [s for s in studies if s.suite == "082A"]
    _check(len(s_082a) == 6, f"Expected 6 Suite 082A studies, got {len(s_082a)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_082a), "All 6 082A arms must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-30" in ids, "Missing DRIFT-30 in audit_legacy_drift")


def test_082a_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_082A_Master_Summary.md").is_file(), "Missing docs/Programme_082A_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_082A_v35.md").is_file(), "Missing docs/AUDIT_082A_v35.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("082A" in readme and "v35.0.0" in readme, "README.md missing v35.0.0 / 082A coverage")
