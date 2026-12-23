"""Zero-bare-assert dual-mode regression tests for Suite 104B v2.0 (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "104B"
PKG = REPO / "src" / "enter_conjectures" / "suite_104b"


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


def test_104b_package_imports_and_portability() -> None:
    mods = [
        "enter_conjectures.suite_104b",
        "enter_conjectures.suite_104b.config",
        "enter_conjectures.suite_104b.common",
        "enter_conjectures.suite_104b.geo_loader",
        "enter_conjectures.suite_104b.study_v0",
        "enter_conjectures.suite_104b.track1_genetics",
        "enter_conjectures.suite_104b.track2_fatigue",
        "enter_conjectures.suite_104b.track3_brain",
        "enter_conjectures.suite_104b.track4_pharma_clinical",
        "enter_conjectures.suite_104b.track5_cgr_mechanisms",
        "enter_conjectures.suite_104b.track6_integration",
        "enter_conjectures.suite_104b.figures",
    ]
    for m in mods:
        importlib.import_module(m)
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 12, f"Expected 12 modules in suite_104b, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(p))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {p.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in txt, f"Hardcoded path {bad!r} in {p.name}")


def test_104b_manifest_and_strict_json() -> None:
    man_path = RES / "SHA256_MANIFEST_104B.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_104B.json")
    man = json.loads(man_path.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected ENTER-SHA256-MANIFEST/2.0")
    entries = man.get("entries", [])
    _check(len(entries) >= 100, f"Expected >= 100 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == len(entries), "files dict count mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")
        if fp.suffix == ".json":
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject)


def test_104b_25_study_witnesses_and_master() -> None:
    ms = json.loads((RES / "104B_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(ms.get("studies_completed") == 25, f"Expected 25 studies_completed, got {ms.get('studies_completed')}")
    _check(ms.get("atlas_targets_graded") == 26, "Expected 26 atlas targets graded")
    _check(ms.get("bot_miss_count") == 20, "Expected 20 bot_MISS entries")
    expected_ids = ["104Bv0"] + [f"104Bv{chr(c)}" for c in range(ord("A"), ord("Y"))]
    for sid in expected_ids:
        wf = RES / sid / f"{sid}_EXECUTION_WITNESS.json"
        _check(wf.is_file(), f"Missing witness {wf}")
        w = json.loads(wf.read_text(encoding="utf-8"), parse_constant=_reject)
        _check(w.get("study_id") == sid, f"study_id mismatch in {wf}")


def test_104b_ledgers_and_figures() -> None:
    _check((RES / "104B_BOT_MISS_LEDGER.csv").is_file(), "Missing 104B_BOT_MISS_LEDGER.csv")
    _check((RES / "104B_EVIDENCE_ATLAS.csv").is_file(), "Missing 104B_EVIDENCE_ATLAS.csv")
    _check((RES / "104Bv0" / "104B_DATASET_DEPENDENCY_GRAPH.graphml").is_file(), "Missing GraphML")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 7, f"Expected 7 PNG figures (6 + contact sheet), got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10000, f"Figure too small: {f.name}")


def test_104b_notebook_clean_and_ast_valid() -> None:
    nb_path = REPO / "notebooks" / "Programme_104B_25Studies.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_104B_25Studies.ipynb")
    nb = json.loads(nb_path.read_text(encoding="utf-8"), parse_constant=_reject)
    code_cells = 0
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_104B_25Studies.ipynb#cell_{idx}")
            code_cells += 1
    _check(code_cells == 4, f"Expected 4 AST-valid code cells, got {code_cells}")


def test_104b_cli_verify_and_summary() -> None:
    cli = REPO / "studies" / "104B_run_suite.py"
    for cmd in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(cli), cmd], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"CLI {cmd} failed: {res.stderr}")


def test_104b_grader_v2_27_0_integration() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies

    _check(gver == "2.52.0", f"Expected grader v2.27.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1232, f"Expected 1232 studies, got {len(studies)}")
    s_104b = [s for s in studies if s.suite == "104B"]
    _check(len(s_104b) == 25, f"Expected 25 Suite 104B studies, got {len(s_104b)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_104b), "All 25 104B studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-37" in ids, "Missing DRIFT-37 in audit_legacy_drift")


def test_104b_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_104B_Master_Summary.md").is_file(), "Missing docs/Programme_104B_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_104B_v42.md").is_file(), "Missing docs/AUDIT_104B_v42.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("104B" in readme and "v42.0.0" in readme, "README.md missing v42.0.0 / 104B coverage")


def test_104b_biological_grade_distribution() -> None:
    ms = json.loads((RES / "104B_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    dist = ms.get("biological_grade_distribution", {})
    _check(dist.get("A") == 2 and dist.get("B") == 8 and dist.get("C") == 12 and dist.get("D") == 4, f"Unexpected atlas grade dist: {dist}")
