"""Zero-bare-assert dual-mode regression tests for Suite 107A vNext (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "107A"
PKG = REPO / "src" / "enter_conjectures" / "suite_107a"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _reject(val: str) -> None:
    raise ValueError(f"Non-RFC8259 constant: {val}")


def test_107a_package_imports_and_portability() -> None:
    mods = [
        "enter_conjectures.suite_107a",
        "enter_conjectures.suite_107a.governance",
        "enter_conjectures.suite_107a.arms_a_b_c",
        "enter_conjectures.suite_107a.arms_d_e_f",
        "enter_conjectures.suite_107a.figures",
        "enter_conjectures.suite_107a.pipeline_107a",
    ]
    for m in mods:
        importlib.import_module(m)
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 6, f"Expected 6 modules in suite_107a, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(p))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {p.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in txt, f"Hardcoded path {bad!r} in {p.name}")


def test_107a_manifest_and_strict_json() -> None:
    man_path = RES / "SHA256_MANIFEST_107A.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_107A.json")
    man = json.loads(man_path.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected ENTER-SHA256-MANIFEST/2.0")
    entries = man.get("entries", [])
    _check(len(entries) == 27, f"Expected 27 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == 27, "files dict count mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")
        if fp.suffix == ".json":
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject)


def test_107a_6_arms_master_manifest() -> None:
    master = json.loads((RES / "107A_vNext_master_manifest.json").read_text(encoding="utf-8"), parse_constant=_reject)
    arms = master.get("arms", {})
    expected = ["107AvA", "107AvB", "107AvC", "107AvD", "107AvE", "107AvF"]
    _check(sorted(arms.keys()) == expected, f"Arm keys mismatch: {sorted(arms.keys())}")
    _check(all(arms[k].get("status") == "PASS" for k in expected), "Not all 6 arms PASS")


def test_107a_empirical_invariants() -> None:
    sa = json.loads((RES / "107AvA_v8_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sa.get("n_valid_cis_signals") == 66, "Expected 66 valid cis-QTLs in 107AvA")
    _check(sa.get("n_strong_iv_f_ge_10_p_lt_1e3") == 17, "Expected 17 strong IVs in 107AvA")

    sb = json.loads((RES / "107AvB_v11_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sb.get("n_samples_total") == 205, "Expected 205 GSE53987 samples in 107AvB")

    sd = json.loads((RES / "107AvD_v6_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sd.get("n_nodes") == 95 and sd.get("n_edges") == 599, "Expected 95 nodes / 599 edges in 107AvD")
    _check("HDAC_Free_4Node_Mimetic" in sd.get("pareto_optimal_candidates", []), "Missing HDAC_Free_4Node_Mimetic on Pareto frontier")

    sf = json.loads((RES / "107AvF_v5_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sf.get("faers_total_f1549_reports") == 2258432, "Expected 2,258,432 FAERS F15-49 reports in 107AvF")


def test_107a_figures_and_ontology() -> None:
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 6, f"Expected 6 300-DPI figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10000, f"Figure too small: {f.name}")
    onto = json.loads((RES / "module_genes_107A.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(len(onto) == 7, f"Expected 7 modules in module_genes_107A.json, got {len(onto)}")


def test_107a_notebook_clean_and_ast_valid() -> None:
    nb_path = REPO / "notebooks" / "Programme_107A_6Studies.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_107A_6Studies.ipynb")
    nb = json.loads(nb_path.read_text(encoding="utf-8"), parse_constant=_reject)
    code_cells = 0
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_107A_6Studies.ipynb#cell_{idx}")
            code_cells += 1
    _check(code_cells == 3, f"Expected 3 AST-valid code cells, got {code_cells}")


def test_107a_cli_verify_and_summary() -> None:
    cli = REPO / "studies" / "107A_run_suite.py"
    for cmd in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(cli), cmd], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"CLI {cmd} failed: {res.stderr}")


def test_107a_grader_v2_26_0_integration() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies

    _check(gver == "2.52.0", f"Expected grader v2.26.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1232, f"Expected 1232 studies, got {len(studies)}")
    s_107a = [s for s in studies if s.suite == "107A"]
    _check(len(s_107a) == 6, f"Expected 6 Suite 107A studies, got {len(s_107a)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_107a), "All 6 107A studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-36" in ids, "Missing DRIFT-36 in audit_legacy_drift")


def test_107a_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_107A_Master_Summary.md").is_file(), "Missing docs/Programme_107A_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_107A_v41.md").is_file(), "Missing docs/AUDIT_107A_v41.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("107A" in readme and "v41.0.0" in readme, "README.md missing v41.0.0 / 107A coverage")
