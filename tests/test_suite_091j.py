"""Zero-bare-assert dual-mode regression tests for Suite 091J v2.0 (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "091J"
PKG = REPO / "src" / "enter_conjectures" / "suite_091j"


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


def test_091j_package_imports_and_portability() -> None:
    for m in [
        "enter_conjectures.suite_091j",
        "enter_conjectures.suite_091j.config",
        "enter_conjectures.suite_091j.data_fetch",
        "enter_conjectures.suite_091j.expression_loader",
        "enter_conjectures.suite_091j.figures",
        "enter_conjectures.suite_091j.provenance",
        "enter_conjectures.suite_091j.sample_identity",
        "enter_conjectures.suite_091j.statistics",
        "enter_conjectures.suite_091j.study_v0",
        "enter_conjectures.suite_091j.study_vx",
    ]:
        importlib.import_module(m)
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 33, f"Expected 33 modules in suite_091j, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(p))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {p.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in txt, f"Hardcoded path {bad!r} in {p.name}")


def test_091j_manifest_and_strict_json() -> None:
    man_path = RES / "SHA256_MANIFEST_091J.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_091J.json")
    man = json.loads(man_path.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected ENTER-SHA256-MANIFEST/2.0")
    entries = man.get("entries", [])
    _check(len(entries) >= 70, f"Expected >= 70 sealed files, got {len(entries)}")
    _check(len(man.get("files", {})) == len(entries), "files dict count mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch for {ent['path']}")
        if fp.suffix == ".json":
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject)


def test_091j_25_study_outputs_and_master() -> None:
    ms = json.loads((RES / "091J_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(ms.get("n_studies_completed") == 25, f"Expected 25 studies, got {ms.get('n_studies_completed')}")
    _check(sum(ms.get("claim_classification_counts", {}).values()) == 48, "Expected 48 adjudicated claims")
    _check(sum(ms.get("forensic_audit_counts", {}).values()) == 24, "Expected 24 forensic audits")
    _check(ms.get("n_bot_miss_entries") == 21, "Expected 21 bot_MISS entries")
    expected_ids = ["091Jv0"] + [f"091Jv{chr(c)}" for c in range(ord("A"), ord("Y"))]
    for sid in expected_ids:
        fname = f"{sid}_manifest.json" if sid == "091Jv0" else f"{sid}_results.json"
        rf = RES / sid / fname
        _check(rf.is_file(), f"Missing output {rf}")
        data = json.loads(rf.read_text(encoding="utf-8"), parse_constant=_reject)
        _check(data.get("study_id") == sid, f"study_id mismatch in {rf}")
        _check(str(data.get("status", "")).startswith("EXECUTED_LIVE"), f"Unexpected status in {rf}")


def test_091j_empirical_invariants() -> None:
    ms = json.loads((RES / "091J_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    hi = ms.get("key_empirical_highlights", {})
    _check("36.41%" in str(hi.get("091JvB_GSE286904_1mo_TOST", "")), "Expected 36.41% TOST equivalence in 091JvB")
    _check("0/11" in str(hi.get("091JvD_GSE283929_pseudoreplication", "")), "Expected 0/11 animal-level in 091JvD")
    _check("13.93" in str(hi.get("091JvG_5disorder_genetics", "")), "Expected P01 LTP SCZ OR=13.93 in 091JvG")
    _check("0.7104" in str(hi.get("091JvP_human_iPSC_Schmidt2025", "")), "Expected rho=+0.7104 in 091JvP")
    _check("314 trials" in str(hi.get("091JvV_ClinicalTrials_v2", "")), "Expected 314 Psilocybin trials in 091JvV")
    _check(ms.get("evidence_atlas", {}).get("nodes") == 136, "Expected 136 atlas nodes")
    _check(ms.get("evidence_atlas", {}).get("edges") == 183, "Expected 183 atlas edges")


def test_091j_ledgers_configs_graphml_and_figures() -> None:
    _check((RES / "091J_48_CLAIMS.csv").is_file(), "Missing 091J_48_CLAIMS.csv")
    _check((RES / "091J_BOT_MISS_LEDGER.csv").is_file(), "Missing 091J_BOT_MISS_LEDGER.csv")
    _check((RES / "091J_EVIDENCE_ATLAS.graphml").is_file(), "Missing 091J_EVIDENCE_ATLAS.graphml")
    _check((REPO / "configs" / "091J" / "frozen_24_modules.json").is_file(), "Missing configs/091J/frozen_24_modules.json")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 8, f"Expected 8 300-DPI figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10000, f"Figure too small: {f.name}")


def test_091j_notebook_clean_and_ast_valid() -> None:
    nb_path = REPO / "notebooks" / "Programme_091J_25Studies.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_091J_25Studies.ipynb")
    nb = json.loads(nb_path.read_text(encoding="utf-8"), parse_constant=_reject)
    code_cells = 0
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_091J_25Studies.ipynb#cell_{idx}")
            code_cells += 1
    _check(code_cells == 7, f"Expected 7 AST-valid code cells, got {code_cells}")


def test_091j_cli_verify_and_summary() -> None:
    cli = REPO / "studies" / "091J_run_suite.py"
    for cmd in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(cli), cmd], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"CLI {cmd} failed: {res.stderr}")


def test_091j_grader_v2_29_0_integration() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies

    _check(gver == "2.61.0", f"Expected grader v2.29.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1488, f"Expected 1351 studies, got {len(studies)}")
    s_091j = [s for s in studies if s.suite == "091J"]
    _check(len(s_091j) == 25, f"Expected 25 Suite 091J studies, got {len(s_091j)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_091j), "All 25 091J studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-39" in ids, "Missing DRIFT-39 in audit_legacy_drift")


def test_091j_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_091J_Master_Summary.md").is_file(), "Missing docs/Programme_091J_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_091J_v44.md").is_file(), "Missing docs/AUDIT_091J_v44.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("091J" in readme and "v44.0.0" in readme, "README.md missing v44.0.0 / 091J coverage")
