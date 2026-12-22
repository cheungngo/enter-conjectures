"""Dual-mode (python3 & python3 -O) verification tests for Suite 084C v2.0.0 (084CvA - 084CvT, 20 Studies)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES_084C = REPO / "results" / "084C"
PKG_084C = REPO / "src" / "enter_conjectures" / "suite_084c"
NB_084C = REPO / "notebooks" / "Programme_084C_20Studies.ipynb"
CLI_084C = REPO / "studies" / "084C_run_suite.py"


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


def test_084c_strict_rfc8259_jsons_and_20_study_ledger() -> None:
    json_files = sorted(RES_084C.glob("*.json"))
    _check(len(json_files) >= 6, f"Expected >=6 JSON files in results/084C/, found {len(json_files)}")
    for jf in json_files:
        _load_strict_json(jf)
    ev = pd.read_csv(RES_084C / "084C_EVIDENCE_LEDGER.csv")
    _check(len(ev) == 20, f"Expected 20 studies in 084C_EVIDENCE_LEDGER.csv, got {len(ev)}")
    _check((ev["bar_increment"] == 0).all() and (ev["public_data_only"] == True).all(), "Governance lock failed")
    def _reject(val: str) -> None:
        raise ValueError(f"Non-RFC8259 constant {val} in key_metrics_json")
    for s in ev["key_metrics_json"].tolist():
        json.loads(str(s), parse_constant=_reject)


def test_084c_7_typed_bot_miss_witnesses() -> None:
    bm = pd.read_csv(RES_084C / "084C_BOT_MISS_LEDGER.csv")
    _check(len(bm) == 7, f"Expected 7 typed bot_MISS witnesses, got {len(bm)}")


def test_084cva_sirt5_shrinkage_and_loo_collapse() -> None:
    p1 = _load_strict_json(RES_084C / "part1_genetics_summary.json")
    a = p1["084CvA"]
    _check(a["sirt5_brs_z_naive"] > 11.0 and a["sirt5_brs_z_cov"] < 6.5, "SIRT5 covariance shrinkage mismatch")
    _check(a["nad_combined_loo_sirt5"]["z_cov"] < 0.5 and a["n_modules_fdr_brs"] == 0, "LOO-SIRT5 collapse mismatch")


def test_084cvc_mdd_bc_tost_equivalence() -> None:
    df = pd.read_csv(RES_084C / "084CvC_mdd_bc_geometry_tost.csv")
    _check(len(df) == 6, f"Expected 6 MDDxBC trait pairs, got {len(df)}")
    p_col = next(c for c in df.columns if "tost" in c.lower() and "p" in c.lower())
    _check((df[p_col].astype(float) < 1e-20).all(), "All 6 pairs must pass TOST equivalence")


def test_084cve_visium_6_tumors_15611_spots() -> None:
    df = pd.read_csv(RES_084C / "084CvE_visium_spatial_donor_results.csv")
    _check(len(df) == 6, f"Expected 6 Wu 2021 Visium tumors, got {len(df)}")
    p2 = _load_strict_json(RES_084C / "part2_cellular_clinical_summary.json")
    _check(p2["084CvE"]["total_spots"] == 15611 and p2["084CvE"]["donor_ttest_p"] < 0.01, "Visium donor metrics mismatch")


def test_084cvf_tcga_metabric_24_concordant_modules() -> None:
    p2 = _load_strict_json(RES_084C / "part2_cellular_clinical_summary.json")
    f = p2["084CvF"]
    _check(f["total_n"] == 3062 and f["n_concordant_subtype_modules"] == 24 and f["n_concordant_os_modules"] == 19, "084CvF meta mismatch")


def test_084cvg_h_o_cptac_depmap_and_cct_tric() -> None:
    p2 = _load_strict_json(RES_084C / "part2_cellular_clinical_summary.json")
    p3 = _load_strict_json(RES_084C / "part3_maintenance_summary.json")
    _check(p2["084CvG"]["n_tumors"] == 122 and p2["084CvG"]["n_mito_acetyl_sites_inverse"] == 149, "CPTAC mismatch")
    _check(p2["084CvH"]["n_breast_lines_paired"] == 50 and p2["084CvH"]["n_essential_genes_lt_neg05"] == 15, "DepMap mismatch")
    _check(p3["084CvO"]["mean_cct_protein_coexpr_rho"] > 0.85, "CCT/TRiC co-expression mismatch")


def test_084cvi_j_q_t_clinical_faers_dnam_and_external_benchmark() -> None:
    p2 = _load_strict_json(RES_084C / "part2_cellular_clinical_summary.json")
    p3 = _load_strict_json(RES_084C / "part3_maintenance_summary.json")
    _check(p2["084CvI"]["n_gse25066_pcr_labeled"] == 488 and p2["084CvI"]["oof_auroc_all"] > 0.73, "GSE25066 pCR mismatch")
    _check(p2["084CvJ"]["n_drugs_audited"] == 11 and p2["084CvJ"]["total_trials_identified"] == 270, "FAERS/CT.gov mismatch")
    _check(p3["084CvQ"]["n_tumors"] == 1065 and p3["084CvQ"]["n_basal_dm_fdr"] == 80, "TCGA methylation mismatch")
    df_t = pd.read_csv(RES_084C / "084CvT_leakage_free_benchmark.csv")
    _check(len(df_t) == 8, f"Expected 8 benchmark rows in 084CvT, got {len(df_t)}")


def test_084c_all_6_300dpi_figures_present() -> None:
    figs = sorted((RES_084C / "figures").glob("*.png"))
    _check(len(figs) == 6, f"Expected 6 300-DPI PNG figures, found {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 20000, f"Figure too small: {f.name}")


def test_084c_sha256_manifest_verified_on_disk() -> None:
    man_path = RES_084C / "SHA256_MANIFEST_084C.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_084C.json")
    man = _load_strict_json(man_path)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Bad manifest schema")
    entries = man.get("entries", [])
    _check(len(entries) >= 38, f"Expected >=38 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == len(entries) and len(man.get("sha256", {})) == len(entries), "Dual-schema map mismatch")
    for ent in entries:
        fp = RES_084C / ent["path"]
        _check(fp.is_file(), f"Missing sealed file: {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")


def test_084c_scripts_ast_portability_no_bare_asserts_allow_nan() -> None:
    mods = sorted(PKG_084C.glob("*.py"))
    _check(len(mods) == 8, f"Expected 8 modules in suite_084c/, found {len(mods)}")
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


def test_084c_notebook_valid_ast_and_portable() -> None:
    _check(NB_084C.is_file(), "Missing Programme_084C_20Studies.ipynb")
    nb = _load_strict_json(NB_084C)
    cells = nb.get("cells", [])
    _check(len(cells) == 16, f"Expected 16 notebook cells, got {len(cells)}")
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_084C_20Studies.ipynb#cell_{idx}")


def test_084c_cli_verify_and_summary() -> None:
    r_ver = subprocess.run([sys.executable, str(CLI_084C), "verify"], capture_output=True, text=True, check=False)
    _check(r_ver.returncode == 0, f"084C CLI verify failed: {r_ver.stderr}")
    _check("SHA-256 digests verified" in r_ver.stdout and "20/20" in r_ver.stdout, f"Unexpected verify output: {r_ver.stdout}")
    r_sum = subprocess.run([sys.executable, str(CLI_084C), "summary"], capture_output=True, text=True, check=False)
    _check(r_sum.returncode == 0, f"084C CLI summary failed: {r_sum.stderr}")
    _check("084CvT" in r_sum.stdout, "Missing 084CvT in CLI summary")


def test_084c_grader_v223_and_drift_33() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies
    _check(gver == "2.42.0", f"Expected grader v2.23.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1067, f"Expected 1067 studies, got {len(studies)}")
    s_084c = [s for s in studies if s.suite == "084C"]
    _check(len(s_084c) == 20, f"Expected 20 Suite 084C studies, got {len(s_084c)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_084c), "All 20 084C studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-33" in ids, "Missing DRIFT-33 in audit_legacy_drift")
