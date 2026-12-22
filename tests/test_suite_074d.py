"""Dual-mode (python3 & python3 -O) verification tests for Suite 074D v5.0 (074DvB - 074DvF)."""
from __future__ import annotations

import ast
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES_074D = REPO / "results" / "074D"
PKG_074D = REPO / "src" / "enter_conjectures" / "suite_074d"
NB_074D = REPO / "notebooks" / "Programme_074D_5Studies.ipynb"
CLI_074D = REPO / "studies" / "074D_run_suite.py"

LEDGERS = {
    "074DvB": "074DvB_data/output_v5/074DvB_v5_synapse_ledger_export.json",
    "074DvC": "074DvC_data/output_v5/074DvC_v5_synapse_ledger_export.json",
    "074DvD": "074DvD_data/output_v5/074DvD_v5_synapse_ledger_export.json",
    "074DvE": "074DvE_data/output_v5/074DvE_v5_synapse_ledger_export.json",
    "074DvF": "074DvF_data/output_v5/074DvF_v5_synapse_ledger_export.json",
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


def test_074d_all_5_synapse_ledgers_and_two_axis_grader_s1_aplus() -> None:
    for arm_id, rel in LEDGERS.items():
        d = _load_strict_json(RES_074D / rel)
        _check(d.get("enter_sis_version") == "4.4", f"Bad ENTER-SIS version in {arm_id}")
        gov = d.get("governance", {})
        _check(gov.get("bar_increment") == 0, f"BAR_INCREMENT != 0 in {arm_id}")
        _check(gov.get("strict_rfc8259_json") is True, f"strict_rfc8259_json != True in {arm_id}")
        _check(gov.get("missing_as_zero") is False, f"missing_as_zero != False in {arm_id}")
        _check(d.get("two_axis_grade", {}).get("composite_grade") == "S1 / A+", f"Expected S1 / A+ in {arm_id}")
    gr = _load_strict_json(RES_074D / "074DvF_data/output_v5/074D_v5_TWO_AXIS_GRADER.json")
    _check(gr["n_arms_graded"] == 5 and gr["n_s1_aplus"] == 5, "Expected 5/5 S1/A+ in 074D_v5_TWO_AXIS_GRADER.json")


def test_074dvb_local_rg_paradox_coloc_and_3way_partition() -> None:
    d = _load_strict_json(RES_074D / LEDGERS["074DvB"])
    cad = next(r for r in d["local_rg_paradox"]["summary"] if r["comparison"] == "SCZ_vs_CAD_Aragam")
    _check(cad["var_ratio_enriched_vs_bg"] > 2.3 and cad["levene_p"] < 1e-20, "SCZ x CAD variance ratio mismatch")
    _check(cad["enter_core_cancellation_ratio"] > 0.99 and cad["enter_core_cancellation_detected"] is True, "CAD cancellation mismatch")
    _check(d["n_cad_coloc_ge_070"] == 4, f"Expected 4 CAD coloc >=0.70 hubs, got {d['n_cad_coloc_ge_070']}")


def test_074dvc_72344_cell_plaque_atlas_inversions_and_vsmc_lto() -> None:
    d = _load_strict_json(RES_074D / LEDGERS["074DvC"])
    _check(d["total_cells"] == 72344 and d["vsmc_cells"] == 21165, "Plaque cell count mismatch")
    _check(d["n_vsmc_dual_bed_concordant"] == 24, "Expected 24 dual-bed concordant VSMC genes")
    nrgn = next(r for r in d["top_vsmc_lto"] if r["gene"] == "NRGN")
    _check(nrgn["rho_HKSJ"] < -0.25 and nrgn["CR2_p"] < 1e-3, "NRGN VSMC LTO mismatch")


def test_074dvd_two_cohort_replication_comp_attenuation_and_slc7a11() -> None:
    d = _load_strict_json(RES_074D / LEDGERS["074DvD"])
    _check(math.isclose(d["two_cohort_spearman_rho"], 0.766, rel_tol=1e-2), "Two-cohort rho mismatch")
    _check(d["median_compositional_attenuation_pct"] > 65.0, "Compositional attenuation mismatch")
    _check(d["intrinsic_survivors"] == ["SLC7A11"], f"Expected sole intrinsic survivor SLC7A11, got {d['intrinsic_survivors']}")
    all35 = next(r for r in d["perm_enrichment"] if r["panel"] == "ALL_35_PANEL")
    _check(all35["collapses_after_compadj"] is True and all35["perm_10k_p_raw"] < 0.005 and all35["perm_10k_p_intrinsic"] > 0.2, "10k perm collapse mismatch")


def test_074dve_vascular_specificity_and_5ancestry_ldl_finemap() -> None:
    d = _load_strict_json(RES_074D / LEDGERS["074DvE"])
    _check(d["max_pph4_stroke"] < 0.15 and d["max_pph4_af"] < 0.15, "Stroke/AF null coloc mismatch")
    c4a = next(r for r in d["top_5anc_finemap"] if r["gene"] == "C4A")
    _check(c4a["cs95_5anc"] == 1 and c4a["max_PIP_5anc"] > 0.99, "C4A 5-ancestry LDL fine-mapping mismatch")


def test_074dvf_artery_clock_promoter_silencing_and_6arm_hubs() -> None:
    d = _load_strict_json(RES_074D / LEDGERS["074DvF"])
    _check(d["clock_audit"]["t_clock_Plaque_vs_Normal"] > 10.0 and d["clock_audit"]["p_clock_Plaque_vs_Normal"] < 1e-12, "Artery clock accel mismatch")
    _check(d["gw_promoter_silencing"]["n_genes"] == 17053 and d["gw_promoter_silencing"]["spearman_rho"] < -0.18, "GW promoter silencing mismatch")
    top3 = {r["gene"] for r in d["top_6arm_hubs"][:3]}
    _check(top3 == {"SPARCL1", "PTK2B", "NFKB1"}, f"Expected SPARCL1/PTK2B/NFKB1 top 3 hubs, got {top3}")


def test_074d_all_5_300dpi_figures_present() -> None:
    figs = sorted((RES_074D / "figures").glob("*.png"))
    _check(len(figs) == 5, f"Expected 5 300-DPI PNG figures, found {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 20000, f"Figure too small: {f.name}")


def test_074d_sha256_manifest_verified_on_disk() -> None:
    man_path = RES_074D / "SHA256_MANIFEST_074D.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_074D.json")
    man = _load_strict_json(man_path)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Bad manifest schema")
    entries = man.get("entries", [])
    _check(len(entries) >= 40, f"Expected >=40 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == len(entries) and len(man.get("sha256", {})) == len(entries), "Dual-schema map mismatch")
    for ent in entries:
        fp = RES_074D / ent["path"]
        _check(fp.is_file(), f"Missing sealed file: {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")


def test_074d_scripts_ast_portability_no_bare_asserts_allow_nan() -> None:
    mods = sorted(PKG_074D.glob("*.py"))
    _check(len(mods) == 7, f"Expected 7 modules in suite_074d/, found {len(mods)}")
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


def test_074d_notebook_valid_ast_and_portable() -> None:
    _check(NB_074D.is_file(), "Missing Programme_074D_5Studies.ipynb")
    nb = _load_strict_json(NB_074D)
    cells = nb.get("cells", [])
    _check(len(cells) == 14, f"Expected 14 notebook cells, got {len(cells)}")
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_074D_5Studies.ipynb#cell_{idx}")


def test_074d_cli_verify_and_summary() -> None:
    r_ver = subprocess.run([sys.executable, str(CLI_074D), "verify"], capture_output=True, text=True, check=False)
    _check(r_ver.returncode == 0, f"074D CLI verify failed: {r_ver.stderr}")
    _check("SHA-256 digests verified" in r_ver.stdout and "5/5" in r_ver.stdout, f"Unexpected verify output: {r_ver.stdout}")
    r_sum = subprocess.run([sys.executable, str(CLI_074D), "summary"], capture_output=True, text=True, check=False)
    _check(r_sum.returncode == 0, f"074D CLI summary failed: {r_sum.stderr}")
    _check("074DvF" in r_sum.stdout, "Missing 074DvF in CLI summary")


def test_074d_grader_v221_and_drift_31() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies
    _check(gver == "2.40.0", f"Expected grader v2.21.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1001, f"Expected 1001 studies, got {len(studies)}")
    s_074d = [s for s in studies if s.suite == "074D"]
    _check(len(s_074d) == 5, f"Expected 5 Suite 074D studies, got {len(s_074d)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_074d), "All 5 074D arms must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-31" in ids, "Missing DRIFT-31 in audit_legacy_drift")


def test_074d_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_074D_Master_Summary.md").is_file(), "Missing docs/Programme_074D_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_074D_v36.md").is_file(), "Missing docs/AUDIT_074D_v36.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("074D" in readme and "v36.0.0" in readme, "README.md missing v36.0.0 / 074D coverage")
