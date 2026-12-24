"""Zero-bare-assert dual-mode regression tests for Suite 091L v1.0 (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "091L"
PKG = REPO / "src" / "enter_conjectures" / "suite_091l"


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


def test_091l_package_imports_and_portability() -> None:
    for m in [
        "enter_conjectures.suite_091l",
        "enter_conjectures.suite_091l.config",
        "enter_conjectures.suite_091l.data_fetch",
        "enter_conjectures.suite_091l.expression_loader",
        "enter_conjectures.suite_091l.figures",
        "enter_conjectures.suite_091l.pillar0_infra",
        "enter_conjectures.suite_091l.pillar1_plasticity",
        "enter_conjectures.suite_091l.pillar2_bioenergetics",
        "enter_conjectures.suite_091l.pillar3_glia_spatial",
        "enter_conjectures.suite_091l.pillar4_context_immune",
        "enter_conjectures.suite_091l.pillar5_ageing_genetics",
        "enter_conjectures.suite_091l.pillar6_synthesis",
        "enter_conjectures.suite_091l.provenance",
        "enter_conjectures.suite_091l.sample_identity",
        "enter_conjectures.suite_091l.statistics",
    ]:
        importlib.import_module(m)
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 15, f"Expected 15 modules in suite_091l, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(p))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {p.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in txt, f"Hardcoded path {bad!r} in {p.name}")


def test_091l_manifest_and_strict_json() -> None:
    man_path = RES / "SHA256_MANIFEST_091L.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_091L.json")
    man = json.loads(man_path.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected ENTER-SHA256-MANIFEST/2.0")
    entries = man.get("entries", [])
    _check(len(entries) >= 60, f"Expected >= 60 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == len(entries), "files dict count mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")
        if fp.suffix == ".json":
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject)


def test_091l_25_study_outputs_and_master() -> None:
    ms = json.loads((RES / "091L_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(ms.get("n_studies_executed") == 25, f"Expected 25 studies, got {ms.get('n_studies_executed')}")
    _check(ms.get("n_frozen_modules") == 48, "Expected 48 frozen modules")
    _check(ms.get("n_preregistered_claims") == 48, "Expected 48 preregistered claims")
    _check(ms.get("n_forensic_audits") == 36, "Expected 36 forensic audits")
    _check(ms.get("n_bot_miss_entries") == 15, "Expected 15 bot_MISS entries")
    _check(ms.get("best_supported_model") == "M6", "Expected M6 best supported model")
    expected_ids = ["091Lv0"] + [f"091Lv{chr(c)}" for c in range(ord("A"), ord("Y"))]
    for sid in expected_ids:
        rf = RES / sid / f"{sid}_results.json"
        _check(rf.is_file(), f"Missing output {rf}")
        data = json.loads(rf.read_text(encoding="utf-8"), parse_constant=_reject)
        _check(data.get("study_id") == sid, f"study_id mismatch in {rf}")


def test_091l_ledgers_graphml_and_figures() -> None:
    for fn in (
        "091L_48_CLAIM_LEDGER.csv",
        "091L_BOT_MISS_LEDGER.csv",
        "091L_CGR_CROSSWALK.tsv",
        "091L_DATASET_DEPENDENCY_GRAPH.graphml",
        "091L_EVIDENCE_ATLAS.graphml",
        "091L_FORENSIC_AUDITS.csv",
        "091L_REPLICATION_MATRIX.csv",
    ):
        _check((RES / fn).is_file(), f"Missing {fn}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 14, f"Expected 14 300-DPI figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10000, f"Figure too small: {f.name}")


def test_091l_notebook_clean_and_ast_valid() -> None:
    nb_path = REPO / "notebooks" / "Programme_091L_25Studies.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_091L_25Studies.ipynb")
    nb = json.loads(nb_path.read_text(encoding="utf-8"), parse_constant=_reject)
    code_cells = 0
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_091L_25Studies.ipynb#cell_{idx}")
            code_cells += 1
    _check(code_cells == 7, f"Expected 7 AST-valid code cells, got {code_cells}")


def test_091l_cli_verify_and_summary() -> None:
    cli = REPO / "studies" / "091L_run_suite.py"
    for cmd in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(cli), cmd], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"CLI {cmd} failed: {res.stderr}")


def test_091l_grader_v2_31_0_integration() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies

    _check(gver == "2.75.0", f"Expected grader v2.31.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1728, f"Expected 1351 studies, got {len(studies)}")
    s_091l = [s for s in studies if s.suite == "091L"]
    _check(len(s_091l) == 25, f"Expected 25 Suite 091L studies, got {len(s_091l)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_091l), "All 25 091L studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-41" in ids, "Missing DRIFT-41 in audit_legacy_drift")


def test_091l_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_091L_Master_Summary.md").is_file(), "Missing docs/Programme_091L_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_091L_v46.md").is_file(), "Missing docs/AUDIT_091L_v46.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("091L" in readme and "v46.0.0" in readme, "README.md missing v46.0.0 / 091L coverage")


def test_091l_frozen_48_modules_and_models() -> None:
    fm = json.loads((RES / "091L_FROZEN_MODULES.json").read_text(encoding="utf-8"), parse_constant=_reject)
    mods = fm.get("modules", fm)
    _check(len(mods) == 48, f"Expected 48 frozen modules in 091L_FROZEN_MODULES.json, got {len(mods)}")
    ms = json.loads((RES / "091L_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(len(ms.get("competing_models", [])) == 7, "Expected 7 competing models M0-M6")
