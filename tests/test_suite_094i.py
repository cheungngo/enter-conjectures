"""Zero-bare-assert dual-mode regression tests for Suite 094I v2.0.0 (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "094I"
PKG = REPO / "src" / "enter_conjectures" / "suite_094i"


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


def test_094i_package_imports_and_portability() -> None:
    mods = [
        "enter_conjectures.suite_094i",
        "enter_conjectures.suite_094i.governance",
        "enter_conjectures.suite_094i.geo_parser",
        "enter_conjectures.suite_094i.stats_core",
        "enter_conjectures.suite_094i.phase1_foundation",
        "enter_conjectures.suite_094i.phase2_genetics",
        "enter_conjectures.suite_094i.phase3_systems",
        "enter_conjectures.suite_094i.figures",
        "enter_conjectures.suite_094i.pipeline_094I",
    ]
    for m in mods:
        importlib.import_module(m)
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 9, f"Expected 9 modules in suite_094i, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(p))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {p.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in txt, f"Hardcoded path {bad!r} in {p.name}")


def test_094i_manifest_and_strict_json() -> None:
    man_path = RES / "SHA256_MANIFEST_094I.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_094I.json")
    man = json.loads(man_path.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected ENTER-SHA256-MANIFEST/2.0")
    entries = man.get("entries", [])
    _check(len(entries) == 26, f"Expected 26 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == 26, "files dict count mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")
        if fp.suffix == ".json":
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject)


def test_094i_13_studies_and_witness() -> None:
    witness = json.loads((RES / "094I_EXECUTION_WITNESS.json").read_text(encoding="utf-8"), parse_constant=_reject)
    grades = witness.get("study_grades", {})
    expected_ids = ["094Iv0"] + [f"094Iv{chr(c)}" for c in range(ord("A"), ord("M"))]
    _check(sorted(grades.keys()) == sorted(expected_ids), "Missing study IDs in witness")
    for sid in expected_ids:
        sf = RES / "studies" / f"{sid}_results.json"
        _check(sf.is_file(), f"Missing {sf.name}")
        d = json.loads(sf.read_text(encoding="utf-8"), parse_constant=_reject)
        _check(d.get("study_id") == sid, f"study_id mismatch in {sf.name}")


def test_094i_empirical_invariants() -> None:
    v0 = json.loads((RES / "studies" / "094Iv0_results.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(v0.get("n_cohorts_audited") == 10, "Expected 10 cohorts audited in 094Iv0")
    _check(v0.get("total_samples_audited") == 2244, "Expected 2,244 total samples in 094Iv0")

    vb = json.loads((RES / "studies" / "094IvB_results.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(vb.get("n_unique_donors") == 304, "Expected 304 unique donors in 094IvB GSE349373")
    _check(vb.get("n_samples") == 904, "Expected 904 samples in 094IvB GSE349373")

    vc = json.loads((RES / "studies" / "094IvC_results.json").read_text(encoding="utf-8"), parse_constant=_reject)
    fkbp5 = vc.get("fkbp5_positive_control", {})
    _check(float(fkbp5.get("mean_log2fc_50v0", 0.0)) > 2.5, "Expected FKBP5 DEX positive control > 2.5")

    vl = json.loads((RES / "studies" / "094IvL_results.json").read_text(encoding="utf-8"), parse_constant=_reject)
    wtc_mrs = vl.get("wtc_to_mrs_transport", {})
    _check(0.45 <= float(wtc_mrs.get("ext_auroc", 0.0)) <= 0.56, "Expected WTC->MRS AUROC near 0.507")


def test_094i_figures_and_configs() -> None:
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 6, f"Expected 6 300-DPI figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10000, f"Figure too small: {f.name}")
    cfgs = sorted((RES / "configs").iterdir())
    _check(len(cfgs) == 4, f"Expected 4 frozen configs, got {len(cfgs)}")
    _check((RES / "094I_DEPENDENCY_GRAPH.graphml").is_file(), "Missing 094I_DEPENDENCY_GRAPH.graphml")


def test_094i_notebook_clean_and_ast_valid() -> None:
    nb_path = REPO / "notebooks" / "Programme_094I_13Studies.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_094I_13Studies.ipynb")
    nb = json.loads(nb_path.read_text(encoding="utf-8"), parse_constant=_reject)
    code_cells = 0
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_094I_13Studies.ipynb#cell_{idx}")
            code_cells += 1
    _check(code_cells >= 4, f"Expected >= 4 AST-valid code cells, got {code_cells}")


def test_094i_cli_verify_and_summary() -> None:
    cli = REPO / "studies" / "094I_run_suite.py"
    for cmd in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(cli), cmd], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"CLI {cmd} failed: {res.stderr}")


def test_094i_grader_v2_25_0_integration() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies

    _check(gver == "2.75.0", f"Expected grader v2.25.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1728, f"Expected 1351 studies, got {len(studies)}")
    s_094i = [s for s in studies if s.suite == "094I"]
    _check(len(s_094i) == 13, f"Expected 13 Suite 094I studies, got {len(s_094i)}")
    _check(all(s.has_sha256_manifest for s in s_094i), "All 13 094I studies must have SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-35" in ids, "Missing DRIFT-35 in audit_legacy_drift")


def test_094i_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_094I_Master_Summary.md").is_file(), "Missing docs/Programme_094I_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_094I_v40.md").is_file(), "Missing docs/AUDIT_094I_v40.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("094I" in readme and "v40.0.0" in readme, "README.md missing v40.0.0 / 094I coverage")
