"""Zero-bare-assert dual-mode regression tests for Suite 104C v2.0 (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "104C"
PKG = REPO / "src" / "enter_conjectures" / "suite_104c"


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


def test_104c_package_imports_and_portability() -> None:
    for m in [
        "enter_conjectures.suite_104c",
        "enter_conjectures.suite_104c.common",
        "enter_conjectures.suite_104c.study_track0",
        "enter_conjectures.suite_104c.study_track1_and_7core",
        "enter_conjectures.suite_104c.study_track2_3_4",
        "enter_conjectures.suite_104c.study_track5_6_7ext",
    ]:
        importlib.import_module(m)
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 modules in suite_104c, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(p))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {p.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in txt, f"Hardcoded path {bad!r} in {p.name}")


def test_104c_manifest_and_strict_json() -> None:
    man_path = RES / "SHA256_MANIFEST_104C.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_104C.json")
    man = json.loads(man_path.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected ENTER-SHA256-MANIFEST/2.0")
    entries = man.get("entries", [])
    _check(len(entries) >= 65, f"Expected >= 65 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == len(entries), "files dict count mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")
        if fp.suffix == ".json":
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject)


def test_104c_27_study_outputs_and_witnesses() -> None:
    ms = json.loads((RES / "104C_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(ms.get("n_studies_integrated") == 27, f"Expected 27 studies, got {ms.get('n_studies_integrated')}")
    _check(ms.get("total_bot_miss_entries") == 13, f"Expected 13 bot_MISS entries, got {ms.get('total_bot_miss_entries')}")
    expected_ids = ["104Cv0"] + [f"104Cv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    _check(len(expected_ids) == 27, "Expected 27 study IDs")
    for sid in expected_ids:
        rf = RES / sid / f"{sid}_results.json"
        wf = RES / sid / f"{sid}_witness.json"
        _check(rf.is_file() and wf.is_file(), f"Missing results/witness for {sid}")
        json.loads(rf.read_text(encoding="utf-8"), parse_constant=_reject)
        json.loads(wf.read_text(encoding="utf-8"), parse_constant=_reject)


def test_104c_ledgers_graphml_and_figures() -> None:
    for fn in (
        "104C_EVIDENCE_ATLAS.csv",
        "104C_BOT_MISS_LEDGER.csv",
        "104C_DATASET_DEPENDENCY_GRAPH.graphml",
        "104C_MODULE_OVERLAP.csv",
        "104C_PUBLIC_DATA_MANIFEST.csv",
        "104CvN_openfda_true_ps.csv",
        "104CvP_frs2_zero_refit_validation.csv",
        "104CvU_falsification_matrix.csv",
    ):
        _check((RES / fn).is_file(), f"Missing {fn}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 5, f"Expected 5 PNG figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10000, f"Figure too small: {f.name}")


def test_104c_notebook_clean_and_ast_valid() -> None:
    nb_path = REPO / "notebooks" / "Programme_104C_27Studies.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_104C_27Studies.ipynb")
    nb = json.loads(nb_path.read_text(encoding="utf-8"), parse_constant=_reject)
    code_cells = 0
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_104C_27Studies.ipynb#cell_{idx}")
            code_cells += 1
    _check(code_cells == 10, f"Expected 10 AST-valid code cells, got {code_cells}")


def test_104c_cli_verify_and_summary() -> None:
    cli = REPO / "studies" / "104C_run_suite.py"
    for cmd in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(cli), cmd], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"CLI {cmd} failed: {res.stderr}")


def test_104c_grader_v2_30_0_integration() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies

    _check(gver == "2.76.0", f"Expected grader v2.30.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1737, f"Expected 1351 studies, got {len(studies)}")
    s_104c = [s for s in studies if s.suite == "104C"]
    _check(len(s_104c) == 27, f"Expected 27 Suite 104C studies, got {len(s_104c)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_104c), "All 27 104C studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-40" in ids, "Missing DRIFT-40 in audit_legacy_drift")


def test_104c_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_104C_Master_Summary.md").is_file(), "Missing docs/Programme_104C_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_104C_v45.md").is_file(), "Missing docs/AUDIT_104C_v45.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("104C" in readme and "v45.0.0" in readme, "README.md missing v45.0.0 / 104C coverage")


def test_104c_frozen_modules_integrity() -> None:
    fm = json.loads((RES / "104Cv0_frozen_modules.json").read_text(encoding="utf-8"), parse_constant=_reject)
    mods = fm.get("canonical", fm)
    _check(len(mods) >= 20, f"Expected >= 20 frozen modules in 104Cv0_frozen_modules.json, got {len(mods)}")
