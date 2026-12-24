"""Dual-mode (python3 and python3 -O) zero-bare-assert test suite for Programme EC-2026 Suite 086S vNext."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "086S"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_086s"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_086S_5Studies.ipynb"
CLI_PATH = REPO_ROOT / "studies" / "086S_run_suite.py"

WITNESS_FILES = {
    "086S": "086S_v4_EnterTWAS_witness.json",
    "086SvB": "086SvB_v6_xQTL_SMR_Coloc_witness.json",
    "086SvC": "086SvC_v7_Unified_NVU_Spatial_CGR_witness.json",
    "086SvD": "086SvD_v4_AgeingClocks_MultiAxis_FAERS_witness.json",
    "086SvE": "086SvE_v8_DenseLD_GReX_Extra3p21_witness.json",
}


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def test_01_all_five_witnesses_valid_and_sis44_compliant() -> None:
    for arm, wname in WITNESS_FILES.items():
        wf = RES_DIR / wname
        _check(wf.is_file(), f"Missing witness file: {wf}")
        w = json.loads(wf.read_text(encoding="utf-8"))
        _check(w.get("schema") == "ENTER-EXECUTION-WITNESS/1.0", f"{arm}: bad schema")
        _check(str(w.get("enter_sis_version")) == "4.4", f"{arm}: expected ENTER-SIS 4.4")
        locks = w.get("epistemic_locks", {})
        _check(locks.get("PUBLIC_DATA_ONLY") is True, f"{arm}: PUBLIC_DATA_ONLY must be True")
        _check(locks.get("BAR_INCREMENT") == 0, f"{arm}: BAR_INCREMENT must be 0")
        _check(locks.get("bot_MISS_neq_zero") is True, f"{arm}: bot_MISS_neq_zero must be True")


def test_02_arm_086s_v4_pan_psychiatric_invariants() -> None:
    w = json.loads((RES_DIR / WITNESS_FILES["086S"]).read_text(encoding="utf-8"))
    k = w["summary_metrics"]
    _check(k["n_traits_total"] == 37, f"Expected 37 traits, got {k['n_traits_total']}")
    _check(k["qc_counts"].get("PASS") == 32, f"Expected 32 PASS traits, got {k['qc_counts']}")
    _check(k["qc_counts"].get("MISSING") == 4, f"Expected 4 MISSING traits, got {k['qc_counts']}")
    _check(k["qc_counts"].get("QUARANTINED") == 1, f"Expected 1 QUARANTINED trait, got {k['qc_counts']}")
    _check(k["n_pathways_evaluated"] == 51, f"Expected 51 pathways, got {k['n_pathways_evaluated']}")
    _check(k["n_pathways_acat_fdr05"] == 3, f"Expected 3 ACAT FDR<0.05 pathways, got {k['n_pathways_acat_fdr05']}")
    _check(k["n_pathways_mean_PIP_ge_080"] == 4, f"Expected 4 PIP>=0.80 pathways, got {k['n_pathways_mean_PIP_ge_080']}")
    df_t = pd.read_csv(RES_DIR / "086S_v4_trait_qc_audit.csv")
    _check(len(df_t) == 37, f"Expected 37 rows in trait QC CSV, got {len(df_t)}")


def test_03_arm_086svb_v6_xqtl_smr_coloc_cd40_invariants() -> None:
    w = json.loads((RES_DIR / WITNESS_FILES["086SvB"]).read_text(encoding="utf-8"))
    k = w["summary_metrics"]
    _check(k["n_pairs_evaluated"] == 1140, f"Expected 1140 pairs, got {k['n_pairs_evaluated']}")
    _check(k["h2_promoted_genes"] == ["CD40"], f"Expected ['CD40'] sole H2 locus, got {k['h2_promoted_genes']}")
    _check(abs(float(k["cd40_max_pph4"]) - 0.986) < 0.002, f"Unexpected CD40 PP.H4: {k['cd40_max_pph4']}")
    _check(k["cd40_isoform_celltype_rows"] == 30, f"Expected 30 CD40 rows, got {k['cd40_isoform_celltype_rows']}")
    df_cd40 = pd.read_csv(RES_DIR / "086SvBp2_v5_CD40_deepdive_audited.csv")
    _check(len(df_cd40) == 30, f"Expected 30 CD40 deep-dive rows, got {len(df_cd40)}")


def test_04_arm_086svc_v7_bryois_vif_split_gates() -> None:
    w = json.loads((RES_DIR / WITNESS_FILES["086SvC"]).read_text(encoding="utf-8"))
    k = w["summary_metrics"]
    _check(k["n_bryois_eqtl_rows"] == 85, f"Expected 85 Bryois rows, got {k['n_bryois_eqtl_rows']}")
    _check(k["n_bryois_strong_iv_f10"] == 54, f"Expected 54 strong IVs, got {k['n_bryois_strong_iv_f10']}")
    _check(k["n_gates_supported"] == 3, f"Expected 3 SUPPORTED gates, got {k['n_gates_supported']}")
    _check(k["n_gates_not_supported"] == 1, f"Expected 1 NOT_SUPPORTED gate, got {k['n_gates_not_supported']}")
    df_g = pd.read_csv(RES_DIR / "086SvC_v7_split_gates_audited.csv")
    _check(len(df_g) == 5, f"Expected 5 split gates, got {len(df_g)}")


def test_05_arm_086svd_v4_ageing_clocks_pareto_live_faers() -> None:
    w = json.loads((RES_DIR / WITNESS_FILES["086SvD"]).read_text(encoding="utf-8"))
    k = w["summary_metrics"]
    _check(k["n_triangulation_pairs"] == 130, f"Expected 130 pairs, got {k['n_triangulation_pairs']}")
    _check(k["n_pairs_pearson_fdr05_v4"] == 0, f"Expected 0 BH-FDR<0.05 pairs, got {k['n_pairs_pearson_fdr05_v4']}")
    _check(k["n_pareto_compounds"] == 18, f"Expected 18 geroprotectors, got {k['n_pareto_compounds']}")
    _check(len(k["pareto_nondominated_compounds"]) == 4, f"Expected 4 Pareto-optimal drugs, got {k['pareto_nondominated_compounds']}")
    _check(k["live_faers_ok_count"] == 8, f"Expected 8 live OpenFDA FAERS OK, got {k['live_faers_ok_count']}")
    _check(k["live_faers_total_true_ps"] == 207, f"Expected 207 True-PS reports, got {k['live_faers_total_true_ps']}")
    df_f = pd.read_csv(RES_DIR / "086SvD_v4_openfda_true_ps_audit.csv")
    _check(len(df_f) == 8, f"Expected 8 OpenFDA FAERS rows, got {len(df_f)}")


def test_06_arm_086sve_v8_dense_ld_kriging_extra3p21() -> None:
    w = json.loads((RES_DIR / WITNESS_FILES["086SvE"]).read_text(encoding="utf-8"))
    k = w["summary_metrics"]
    _check(k["n_kriging_audits"] == 8, f"Expected 8 Kriging audits, got {k['n_kriging_audits']}")
    _check(k["n_dense_ld_genes"] == 34, f"Expected 34 dense-LD genes, got {k['n_dense_ld_genes']}")
    _check(len(k["tier1_causal_genes"]) == 4, f"Expected 4 TIER1 genes, got {k['tier1_causal_genes']}")
    _check(k["n_extra3p21_p3_cis_genes"] == 77, f"Expected 77 extra-3p21 cis-genes, got {k['n_extra3p21_p3_cis_genes']}")
    df_k = pd.read_csv(RES_DIR / "086SvE_v8_kriging_reduction_audited.csv")
    _check(len(df_k) == 8, f"Expected 8 rows in Kriging CSV, got {len(df_k)}")


def test_07_dual_schema_sha256_manifest_real_hash_verification() -> None:
    man_path = RES_DIR / "SHA256_MANIFEST_086S.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_086S.json")
    man = json.loads(man_path.read_text(encoding="utf-8"))
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Unexpected manifest schema")
    _check(man.get("n_files") == 32, f"Expected 32 hashed files, got {man.get('n_files')}")
    _check(man.get("n_figures") == 6, f"Expected 6 figures, got {man.get('n_figures')}")
    files_map = man.get("files", {})
    sha_map = man.get("sha256", {})
    _check(files_map == sha_map and len(files_map) == 32, "Dual-schema files/sha256 mismatch")
    for rel, expected in files_map.items():
        p = RES_DIR / rel
        _check(p.is_file(), f"Manifest target missing: {rel}")
        actual = _sha256(p)
        _check(actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}")


def test_08_package_portability_ast_and_strict_json() -> None:
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 9, f"Expected 9 python modules in suite_086s, got {len(py_files)}")
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        ast.parse(txt, filename=str(pyf))
        for bad in ("/tmp/", "/working_dir/", "/content/"):
            _check(bad not in txt, f"Hardcoded path {bad} found in {pyf.name}")
    rt_txt = (PKG_DIR / "enter_sis44_runtime.py").read_text(encoding="utf-8")
    _check("allow_nan=False" in rt_txt, "enter_sis44_runtime.py must enforce allow_nan=False")


def test_09_notebook_structure_ast_and_portability() -> None:
    _check(NB_PATH.is_file(), f"Missing notebook: {NB_PATH}")
    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    cells = nb.get("cells", [])
    _check(len(cells) == 15, f"Expected 15 notebook cells, got {len(cells)}")
    code_cells = [c for c in cells if c.get("cell_type") == "code"]
    _check(len(code_cells) == 7, f"Expected 7 code cells, got {len(code_cells)}")
    for idx, c in enumerate(code_cells):
        src = "".join(c.get("source", []))
        ast.parse(src, filename=f"cell_{idx}")
        for bad in ("/tmp/", "/working_dir/", "/content/"):
            _check(bad not in src, f"Hardcoded path {bad} found in notebook code cell {idx}")


def test_10_suite_cli_verify_and_summary() -> None:
    _check(CLI_PATH.is_file(), f"Missing CLI: {CLI_PATH}")
    for subcmd in ("verify", "summary"):
        res = subprocess.run(
            [sys.executable, str(CLI_PATH), subcmd],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        _check(res.returncode == 0, f"CLI {subcmd} failed: {res.stderr}\n{res.stdout}")


def test_11_integrated_grader_v217_covers_086s_and_drift27() -> None:
    grader_dir = REPO_ROOT / "results" / "grader"
    df_s = pd.read_csv(grader_dir / "study_grades_1541.csv")
    _check(len(df_s) == 1541, f"Expected 659 graded studies, got {len(df_s)}")
    s086 = df_s[df_s["suite"] == "086S"]
    _check(len(s086) == 5, f"Expected 5 Suite 086S studies in study_grades_1541.csv, got {len(s086)}")
    df_d = pd.read_csv(grader_dir / "legacy_drift_audit.csv")
    _check("DRIFT-27" in set(df_d["issue_id"]), "Expected DRIFT-27 in legacy_drift_audit.csv")


def test_12_docs_and_readme_presence() -> None:
    for rel in (
        "docs/Programme_086S_Master_Summary.md",
        "docs/AUDIT_086S_v32.md",
        "README.md",
    ):
        p = REPO_ROOT / rel
        _check(p.is_file() and p.stat().st_size > 500, f"Missing or empty doc: {rel}")
