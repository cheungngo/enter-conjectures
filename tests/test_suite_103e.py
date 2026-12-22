"""Dual-mode (python3 & python3 -O) verification tests for Suite 103E vNext (103EvA v9.0 - 103EvG v4.0)."""
from __future__ import annotations

import ast
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES_103E = REPO / "results" / "103E"
PKG_103E = REPO / "src" / "enter_conjectures" / "suite_103e"
NB_103E = REPO / "notebooks" / "Programme_103E_7Studies.ipynb"
CLI_103E = REPO / "studies" / "103E_run_suite.py"

ARMS = (
    ("103EvA", "103EvA_v9"),
    ("103EvB", "103EvB_v4"),
    ("103EvC", "103EvC_v7"),
    ("103EvD", "103EvD_v10"),
    ("103EvE", "103EvE_v5"),
    ("103EvF", "103EvF_v4"),
    ("103EvG", "103EvG_v4"),
)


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


def test_103e_all_7_witnesses_valid_and_completed() -> None:
    for arm_id, folder in ARMS:
        wfiles = list((RES_103E / folder).glob("*_execution_witness.json"))
        _check(len(wfiles) == 1, f"Expected 1 witness for {arm_id}, found {len(wfiles)}")
        w = _load_strict_json(wfiles[0])
        _check(w.get("schema") == "ENTER-EXECUTION-WITNESS/1.0", f"Bad witness schema in {arm_id}")
        _check(w.get("enter_sis_target") == "4.4", f"Bad ENTER-SIS target in {arm_id}")
        _check(w.get("enter_genomics_version") == "0.10.0", f"Bad enter-genomics version in {arm_id}")
        _check(w.get("bar_increment") == 0, f"BAR_INCREMENT != 0 in {arm_id}")
        _check(w.get("public_data_only") is True, f"public_data_only != True in {arm_id}")
        wb = w.get("witness", {})
        _check(wb.get("execution_status") == "COMPLETED", f"Witness not COMPLETED in {arm_id}")
        _check(wb.get("validation_status") == "VALIDATED", f"Witness not VALIDATED in {arm_id}")
        _check(wb.get("eligible_for_evidence_integration") is True, f"Witness not eligible in {arm_id}")


def test_103e_all_7_summaries_strict_json_and_bar_zero() -> None:
    for arm_id, folder in ARMS:
        sfiles = list((RES_103E / folder).glob("*_summary.json"))
        _check(len(sfiles) == 1, f"Expected 1 summary for {arm_id}")
        s = _load_strict_json(sfiles[0])
        _check(s.get("bar_increment") == 0, f"Summary bar_increment != 0 in {arm_id}")
        _check(str(s.get("arm", "")).startswith(arm_id), f"Summary arm mismatch in {arm_id}")


def test_103eva_prior_sensitivity_and_acat_invariants() -> None:
    s = _load_strict_json(RES_103E / "103EvA_v9" / "103EvA_v9_summary.json")
    _check(s["n_targets"] == 19, f"Expected 19 targets, got {s['n_targets']}")
    _check(s["n_ensembl_live_ok"] == 19, f"Expected 19 live Ensembl OK, got {s['n_ensembl_live_ok']}")
    _check(s["n_H1_p12_1e6_strict"] == 0, "Expected 0 robust H1 at p12=1e-6")
    _check(s["n_acat_q_lt_005"] == 3, f"Expected 3 ACAT q<0.05 genes, got {s['n_acat_q_lt_005']}")


def test_103evb_pde4_dominance_and_distinguishability_invariants() -> None:
    s = _load_strict_json(RES_103E / "103EvB_v4" / "103EvB_v4_summary.json")
    _check(math.isclose(s["pde4b_to_pde4c_ratio_ad_ls"], 385.8, rel_tol=1e-2), "Unexpected PDE4B/PDE4C ratio")
    _check(s["distinguishability_condition_number"] > 10000.0, "Expected ill-conditioned kappa > 10,000")
    _check(s["distinguishability_is_distinguishable"] is False, "Expected is_distinguishable=False")
    _check(set(s["live_206792_x_at_symbols"]) == {"CIST1", "PDE4C"}, "Expected CIST1/PDE4C probe symbols")


def test_103evc_crlf2_par1_visium_attenuation_and_cis_chi2() -> None:
    s = _load_strict_json(RES_103E / "103EvC_v7" / "103EvC_v7_summary.json")
    _check(s["crlf2_ensembl_status"] == "OK", "CRLF2 Ensembl status must be OK")
    _check("chrY:1190490-1212723" in s["crlf2_grch38_coords"], "CRLF2 PAR1 GRCh38 coords mismatch")
    _check(s["top_germline_compartment"] == "ILC2_NonCircular_Axis", "Unexpected top germline compartment")
    _check(math.isclose(s["top_germline_mean_chi2"], 7.0336, rel_tol=1e-3), "Unexpected ILC2 mean chi2")


def test_103evd_meta_gwas_v2_and_cst6_coloc() -> None:
    s = _load_strict_json(RES_103E / "103EvD_v10" / "103EvD_v10_summary.json")
    _check(s["gwas_v2_api_ok_count"] == 3, "Expected 3/3 live GWAS Catalog v2 OK")
    _check(s["cst6_max_pp_h4_1e5"] < 0.05, "Expected CST6 max PP.H4 < 0.05")
    _check(s["cst6_max_pp_h3"] > 0.60, "Expected CST6 max PP.H3 > 0.60")


def test_103eve_nnls_deconvolution_tapestrip_and_3trials() -> None:
    s = _load_strict_json(RES_103E / "103EvE_v5" / "103EvE_v5_summary.json")
    _check(s["n_axis_pairs_meta"] == 7, "Expected 7 axis pairs")
    _check(s["n_axis_pairs_survive_nnls_q05"] == 0, "Expected 0/7 axis pairs surviving NNLS q<0.05")
    _check(s["n_biopsy_tapestrip_genes"] == 56 and s["n_polarity_inverted_genes"] == 22, "Unexpected tape-strip inversion count")
    _check(s["n_trials_scored"] == 3, "Expected 3 longitudinal trials scored")


def test_103evf_pbmc_lambda_gc_and_uvb_scar_invariants() -> None:
    s = _load_strict_json(RES_103E / "103EvF_v4" / "103EvF_v4_summary.json")
    _check(s["gse152084_ad_lambda_gc_raw"] > 20.0, "Expected raw PBMC lambda_GC > 20")
    _check(s["gse152084_ad_lambda_gc_bg_pc"] < 2.2, "Expected BG-PC PBMC lambda_GC < 2.2")
    _check(s["gse152084_ad_q05_raw"] == 3036 and s["gse152084_ad_q05_bg_pc"] == 66, "Unexpected q<0.05 CpG collapse")
    _check(s["gse63315_total_uvb_reversed"] == 49 and s["gse63315_total_uvb_refractory"] == 138, "Unexpected NB-UVB counts")


def test_103evg_live_faers_true_ps_and_brainspan_deff() -> None:
    s = _load_strict_json(RES_103E / "103EvG_v4" / "103EvG_v4_summary.json")
    _check(s["openfda_live_strata_ok"] == 8, "Expected 8/8 live OpenFDA FAERS strata OK")
    _check(math.isclose(s["montelukast_ped_true_ps_np_share_pct"], 60.38, rel_tol=1e-3), "Unexpected Ped NP share")
    _check(math.isclose(s["montelukast_adult_true_ps_np_share_pct"], 6.38, rel_tol=1e-3), "Unexpected Adult NP share")
    _check(s["brainspan_raw_zip_live_status"] == "bot_MISS", "Expected typed bot_MISS for BrainSpan raw zip")
    _check(s["brainspan_gpr17_dl_icc05_p"] < 1e-9, "Expected BrainSpan GPR17 ICC=0.50 p < 1e-9")


def test_103e_sha256_manifest_58_files_verified_on_disk() -> None:
    man_path = RES_103E / "SHA256_MANIFEST_103E.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_103E.json")
    man = _load_strict_json(man_path)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Bad manifest schema")
    entries = man.get("entries", [])
    _check(len(entries) == 58, f"Expected 58 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == 58 and len(man.get("sha256", {})) == 58, "Dual-schema map mismatch")
    for ent in entries:
        fp = RES_103E / ent["path"]
        _check(fp.is_file(), f"Missing sealed file: {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")


def test_103e_scripts_ast_portability_allow_nan_and_no_import_mkdir() -> None:
    mods = sorted(PKG_103E.glob("*.py"))
    _check(len(mods) == 11, f"Expected 11 modules in suite_103e/, found {len(mods)}")
    for p in mods:
        src = p.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(p))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden hardcoded path {bad} in {p.name}")
        # Check no top-level mkdir calls
        for node in tree.body:
            if isinstance(node, ast.Expr) and isinstance(node.value, ast.Call):
                fn = node.value.func
                if isinstance(fn, ast.Attribute) and fn.attr == "mkdir":
                    raise AssertionError(f"Top-level import-time mkdir() in {p.name}")
        # Check all json.dump / json.dumps calls pass allow_nan=False
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr in ("dump", "dumps") and isinstance(node.func.value, ast.Name) and node.func.value.id == "json":
                    kw = {k.arg: k.value for k in node.keywords}
                    _check(
                        "allow_nan" in kw and isinstance(kw["allow_nan"], ast.Constant) and kw["allow_nan"].value is False,
                        f"json.{node.func.attr} missing allow_nan=False in {p.name}",
                    )


def test_103e_notebook_valid_and_portable() -> None:
    _check(NB_103E.is_file(), "Missing Programme_103E_7Studies.ipynb")
    nb = _load_strict_json(NB_103E)
    cells = nb.get("cells", [])
    _check(len(cells) == 18, f"Expected 18 notebook cells, got {len(cells)}")
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_103E_7Studies.ipynb#cell_{idx}")


def test_103e_cli_verify_and_summary() -> None:
    r_ver = subprocess.run([sys.executable, str(CLI_103E), "verify"], capture_output=True, text=True, check=False)
    _check(r_ver.returncode == 0, f"103E CLI verify failed: {r_ver.stderr}")
    _check("58/58 SHA-256" in r_ver.stdout and "7/7" in r_ver.stdout, f"Unexpected verify output: {r_ver.stdout}")
    r_sum = subprocess.run([sys.executable, str(CLI_103E), "summary"], capture_output=True, text=True, check=False)
    _check(r_sum.returncode == 0, f"103E CLI summary failed: {r_sum.stderr}")
    _check("103EvG_v4.0" in r_sum.stdout, "Missing 103EvG_v4.0 in CLI summary")


def test_103e_grader_v219_and_drift_29() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies
    _check(gver == "2.40.0", f"Expected grader v2.19.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1001, f"Expected 1001 studies, got {len(studies)}")
    s_103e = [s for s in studies if s.suite == "103E"]
    _check(len(s_103e) == 7, f"Expected 7 Suite 103E studies, got {len(s_103e)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_103e), "All 7 103E arms must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-29" in ids, "Missing DRIFT-29 in audit_legacy_drift")


def test_103e_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_103E_Master_Summary.md").is_file(), "Missing docs/Programme_103E_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_103E_v34.md").is_file(), "Missing docs/AUDIT_103E_v34.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("103E" in readme and "v34.0.0" in readme, "README.md missing v34.0.0 / 103E coverage")
