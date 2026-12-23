"""Zero-bare-assert dual-mode regression tests for Suite 091K v2.0 (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "091K"
PKG = REPO / "src" / "enter_conjectures" / "suite_091k"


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


def test_091k_package_imports_and_portability() -> None:
    for m in [
        "enter_conjectures.suite_091k",
        "enter_conjectures.suite_091k.config",
        "enter_conjectures.suite_091k.data_fetch",
        "enter_conjectures.suite_091k.expression_loader",
        "enter_conjectures.suite_091k.figures",
        "enter_conjectures.suite_091k.provenance",
        "enter_conjectures.suite_091k.statistics",
        "enter_conjectures.suite_091k.study_v0",
        "enter_conjectures.suite_091k.study_vx",
    ]:
        importlib.import_module(m)
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 32, f"Expected 32 modules in suite_091k, got {len(py_files)}")
    for p in py_files:
        txt = p.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(p))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {p.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in txt, f"Hardcoded path {bad!r} in {p.name}")


def test_091k_manifest_and_strict_json() -> None:
    man_path = RES / "SHA256_MANIFEST_091K.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_091K.json")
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


def test_091k_25_study_outputs_and_master() -> None:
    ms = json.loads((RES / "091K_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(ms.get("studies_completed") == "25 / 25", f"Expected '25 / 25', got {ms.get('studies_completed')}")
    _check(ms.get("claims_adjudicated") == "48 / 48", "Expected 48 / 48 claims")
    _check(ms.get("total_bot_miss_sentinels") == 29, "Expected 29 bot_MISS sentinels")
    _check(ms.get("evidence_atlas", {}).get("nodes") == 123, "Expected 123 atlas nodes")
    _check(ms.get("evidence_atlas", {}).get("edges") == 122, "Expected 122 atlas edges")
    expected_ids = ["091Kv0"] + [f"091Kv{chr(c)}" for c in range(ord("A"), ord("Y"))]
    for sid in expected_ids:
        fname = f"{sid}_manifest.json" if sid == "091Kv0" else f"{sid}_results.json"
        rf = RES / sid / fname
        _check(rf.is_file(), f"Missing output {rf}")
        data = json.loads(rf.read_text(encoding="utf-8"), parse_constant=_reject)
        _check(data.get("study_id") == sid, f"study_id mismatch in {rf}")


def test_091k_ledgers_configs_graphml_and_figures() -> None:
    for fn in (
        "091K_48_CLAIMS.csv",
        "091K_BOT_MISS_LEDGER.csv",
        "091K_FORENSIC_AUDIT.csv",
        "091J_091K_EVIDENCE_ATLAS.graphml",
        "SHA512_MANIFEST_091K.json",
    ):
        _check((RES / fn).is_file(), f"Missing {fn}")
    _check((REPO / "configs" / "091K" / "candidate_19_genes.tsv").is_file(), "Missing configs/091K/candidate_19_genes.tsv")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 8, f"Expected 8 300-DPI figures, got {len(figs)}")
    for f in figs:
        _check(f.stat().st_size > 10000, f"Figure too small: {f.name}")


def test_091k_notebook_clean_and_ast_valid() -> None:
    nb_path = REPO / "notebooks" / "Programme_091K_25Studies.ipynb"
    _check(nb_path.is_file(), "Missing notebooks/Programme_091K_25Studies.ipynb")
    nb = json.loads(nb_path.read_text(encoding="utf-8"), parse_constant=_reject)
    code_cells = 0
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"Programme_091K_25Studies.ipynb#cell_{idx}")
            code_cells += 1
    _check(code_cells == 7, f"Expected 7 AST-valid code cells, got {code_cells}")


def test_091k_cli_verify_and_summary() -> None:
    cli = REPO / "studies" / "091K_run_suite.py"
    for cmd in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(cli), cmd], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"CLI {cmd} failed: {res.stderr}")


def test_091k_grader_v2_32_0_integration() -> None:
    from enter_conjectures_grader import __version__ as gver, audit_legacy_drift, extract_all_studies

    _check(gver == "2.60.0", f"Expected grader v2.32.0, got {gver}")
    studies = extract_all_studies(REPO)
    _check(len(studies) == 1475, f"Expected 1351 studies, got {len(studies)}")
    s_091k = [s for s in studies if s.suite == "091K"]
    _check(len(s_091k) == 25, f"Expected 25 Suite 091K studies, got {len(s_091k)}")
    _check(all(s.has_live_data and s.has_sha256_manifest for s in s_091k), "All 25 091K studies must have live data & SHA-256 manifest")
    drifts = audit_legacy_drift(REPO)
    ids = {d.issue_id for d in drifts}
    _check("DRIFT-42" in ids, "Missing DRIFT-42 in audit_legacy_drift")


def test_091k_docs_and_readme_presence() -> None:
    _check((REPO / "docs" / "Programme_091K_Master_Summary.md").is_file(), "Missing docs/Programme_091K_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_091K_v47.md").is_file(), "Missing docs/AUDIT_091K_v47.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("091K" in readme and "v47.0.0" in readme, "README.md missing v47.0.0 / 091K coverage")


def test_091k_frozen_36_modules_and_remediation_ledger() -> None:
    fm = json.loads((RES / "091Kv0" / "091Kv0_FROZEN_MODULES.json").read_text(encoding="utf-8"), parse_constant=_reject)
    mods_j = fm.get("modules_091j", {})
    mods_k = fm.get("modules_extension_k", {})
    _check(len(mods_j) == 24 and len(mods_k) == 12, f"Expected 24+12=36 frozen modules in 091Kv0_FROZEN_MODULES.json, got {len(mods_j)}+{len(mods_k)}")
    _check((RES / "091KvP" / "091KvP_091J_remediation_ledger.csv").is_file(), "Missing 091KvP remediation ledger")
