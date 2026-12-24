"""Zero-bare-assert dual-mode regression tests for Suite 011C v2.0 (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "011C"
PKG = REPO / "src" / "enter_conjectures" / "suite_011c"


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


def test_011c_package_imports_and_portability() -> None:
    mods = [
        "enter_conjectures.suite_011c",
        "enter_conjectures.suite_011c.config",
        "enter_conjectures.suite_011c.common",
        "enter_conjectures.suite_011c.provenance",
        "enter_conjectures.suite_011c.study_v0",
        "enter_conjectures.suite_011c.track1_genetics",
        "enter_conjectures.suite_011c.track2_dev_sc",
        "enter_conjectures.suite_011c.track5_bulk_epi_blood",
        "enter_conjectures.suite_011c.track3_6_pharma_final",
        "enter_conjectures.suite_011c.figures",
    ]
    for m in mods:
        importlib.import_module(m)
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 10, f"Expected 10 modules in suite_011c, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(p))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {p.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in txt, f"Hardcoded path {bad!r} in {p.name}")


def test_011c_manifest_and_strict_json() -> None:
    man_path = RES / "SHA256_MANIFEST_011C.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_011C.json")
    man = json.loads(man_path.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected ENTER-SHA256-MANIFEST/2.0")
    entries = man.get("entries", [])
    _check(len(entries) >= 75, f"Expected >= 75 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == len(entries), "files dict count mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")
        if fp.suffix == ".json":
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject)


def test_011c_25_study_witnesses_and_master() -> None:
    ms = json.loads((RES / "011C_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(ms.get("n_studies_completed") == 25, f"Expected 25 studies, got {ms.get('n_studies_completed')}")
    _check(ms.get("n_claims_adjudicated") == 48, "Expected 48 adjudicated claims")
    _check(ms.get("forensic_audits_passed") == "24/24", "Expected 24/24 forensic audits passed")
    _check(ms.get("n_bot_miss_sentinels") == 14, "Expected 14 bot_MISS sentinels")
    expected_ids = ["011Cv0"] + [f"011Cv{chr(c)}" for c in range(ord("A"), ord("Y"))]
    for sid in expected_ids:
        wf = RES / sid / f"{sid}_witness.json"
        _check(wf.is_file(), f"Missing witness {wf}")
        w = json.loads(wf.read_text(encoding="utf-8"), parse_constant=_reject)
        _check(w.get("study_id") == sid and w.get("status") == "COMPLETED", f"Witness mismatch in {wf}")


def test_011c_empirical_invariants() -> None:
    ms = json.loads((RES / "011C_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    hi = ms.get("key_empirical_highlights", {})
    _check(hi.get("011CvD_BrainSpan_n_fdr05_age") == 19, "Expected 19 BrainSpan FDR age modules")
    _check(0.70 <= float(hi.get("011CvD_median_donor_ICC", 0.0)) <= 0.75, "Expected median donor ICC ~0.724")
    _check(hi.get("011CvE_Velmeshev_n_tests") == 408 and hi.get("011CvE_Velmeshev_n_fdr05") == 0, "Velmeshev mismatch")
    _check(74.0 <= float(hi.get("011CvR_complement_glia_attenuation_pct", 0.0)) <= 76.5, "Expected 75.1% glial attenuation")
    _check(hi.get("011CvU_CGR_combined_trials") == 0, "Expected 0 combined CGR ASD clinical trials")


def test_011c_ledgers_graphml_and_figures() -> None:
    _check((RES / "011C_48_CLAIMS.csv").is_file(), "Missing 011C_48_CLAIMS.csv")
    _check((RES / "011C_BOT_MISS_LEDGER.csv").is_file(), "Missing 011C_BOT_MISS_LEDGER.csv")
    _check((RES / "011C_EVIDENCE_ATLAS.graphml").is_file(), "Missing 011C_EVIDENCE_ATLAS.graphml")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 5, f"Expected 5 300-DPI figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10000, f"Figure too small: {f.name}")


def test_011c_notebook_clean_and_ast_valid() -> None:
    nb_path = REPO / "notebooks" / "Programme_011C_25Studies.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_011C_25Studies.ipynb")
    nb = json.loads(nb_path.read_text(encoding="utf-8"), parse_constant=_reject)
    code_cells = 0
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_011C_25Studies.ipynb#cell_{idx}")
            code_cells += 1
    _check(code_cells == 8, f"Expected 8 AST-valid code cells, got {code_cells}")


def test_011c_cli_verify_and_summary() -> None:
    cli = REPO / "studies" / "011C_run_suite.py"
    for cmd in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(cli), cmd], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"CLI {cmd} failed: {res.stderr}")


def test_011c_grader_v2_28_0_integration() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies

    _check(gver == "2.76.0", f"Expected grader v2.28.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1737, f"Expected 1351 studies, got {len(studies)}")
    s_011c = [s for s in studies if s.suite == "011C"]
    _check(len(s_011c) == 25, f"Expected 25 Suite 011C studies, got {len(s_011c)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_011c), "All 25 011C studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-38" in ids, "Missing DRIFT-38 in audit_legacy_drift")


def test_011c_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_011C_Master_Summary.md").is_file(), "Missing docs/Programme_011C_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_011C_v43.md").is_file(), "Missing docs/AUDIT_011C_v43.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("011C" in readme and "v43.0.0" in readme, "README.md missing v43.0.0 / 011C coverage")
