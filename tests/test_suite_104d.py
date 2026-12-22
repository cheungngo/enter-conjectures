"""Dual-mode (python3 & python3 -O) verification tests for Suite 104D v1.0 (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "104D"
PKG = REPO / "src" / "enter_conjectures" / "suite_104d"
NB = REPO / "notebooks" / "Programme_104D_27Studies.ipynb"
CLI = REPO / "studies" / "104D_run_suite.py"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _reject(val: str) -> None:
    raise ValueError(f"Non-RFC8259 constant: {val}")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def test_104d_27_study_witnesses_and_strict_json() -> None:
    ms = json.loads((RES / "104D_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(ms.get("suite") == "104D", "Wrong suite id")
    _check(ms.get("version") == "1.0.0", "Wrong suite version")
    _check(ms.get("total_studies_executed") == 27, f"Expected 27 studies, got {ms.get('total_studies_executed')}")
    expected_ids = ["104Dv0"] + [f"104Dv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    for sid in expected_ids:
        sf = RES / sid / f"{sid}_summary.json"
        _check(sf.is_file(), f"Missing study summary {sf}")
        d = json.loads(sf.read_text(encoding="utf-8"), parse_constant=_reject)
        _check(d.get("study_id") == sid, f"Mismatched study_id in {sf}")
        locks = d.get("epistemic_locks", {})
        _check(locks.get("BAR_INCREMENT") == 0, f"BAR_INCREMENT != 0 in {sid}")
        _check(locks.get("PUBLIC_DATA_ONLY") is True, f"PUBLIC_DATA_ONLY != True in {sid}")
    for jf in sorted(RES.rglob("*.json")):
        json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject)


def test_104d_dual_schema_sha256_manifest_and_figures() -> None:
    man_p = RES / "SHA256_MANIFEST_104D.json"
    _check(man_p.is_file(), "Missing SHA256_MANIFEST_104D.json")
    man = json.loads(man_p.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    entries = man.get("entries", [])
    _check(len(entries) >= 70, f"Expected >= 70 sealed files, got {len(entries)}")
    _check(man.get("files") == man.get("sha256"), "Dual-schema files/sha256 mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch on {ent['path']}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 6, f"Expected 6 PNG figures, got {len(figs)}")
    for fig in figs:
        _check(fig.stat().st_size > 20000, f"Figure too small: {fig.name}")


def test_104d_evidence_atlas_and_bot_miss_ledger() -> None:
    atlas_p = RES / "104D_EVIDENCE_ATLAS.csv"
    bm_p = RES / "104D_BOT_MISS_LEDGER.csv"
    _check(atlas_p.is_file() and bm_p.is_file(), "Missing atlas or bot_miss ledger")
    with atlas_p.open("r", encoding="utf-8") as f:
        atlas_rows = list(csv.DictReader(f))
    with bm_p.open("r", encoding="utf-8") as f:
        bm_rows = list(csv.DictReader(f))
    _check(len(atlas_rows) == 54, f"Expected 54 targets in 104D_EVIDENCE_ATLAS.csv, got {len(atlas_rows)}")
    _check(len(bm_rows) == 20, f"Expected 20 bot_MISS entries, got {len(bm_rows)}")


def test_104d_proxy_elimination_funnel_and_compartment_quarantine() -> None:
    funnel_p = RES / "104DvR" / "104DvR_proxy_elimination_funnel.csv"
    _check(funnel_p.is_file(), "Missing 104DvR_proxy_elimination_funnel.csv")
    with funnel_p.open("r", encoding="utf-8") as f:
        frows = list(csv.DictReader(f))
    _check(len(frows) >= 5, f"Expected >= 5 funnel stages, got {len(frows)}")
    s104g = json.loads((RES / "104DvG" / "104DvG_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(s104g["primary_metric"]["n_matched_donors"] == 17, "Expected 17 matched MECFS donors in 104DvG")


def test_104d_package_ast_portability_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 14, f"Expected 14 modules in suite_104d/, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {pf.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in {pf.name}")


def test_104d_notebook_ast_and_portability() -> None:
    _check(NB.is_file(), f"Missing notebook {NB}")
    nb = json.loads(NB.read_text(encoding="utf-8"), parse_constant=_reject)
    cells = nb.get("cells", [])
    _check(len(cells) == 13, f"Expected 13 cells, got {len(cells)}")
    code_n = 0
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"{NB.name}#cell_{idx}")
            code_n += 1
    _check(code_n == 7, f"Expected 7 AST-valid code cells, got {code_n}")


def test_104d_cli_verify_and_summary() -> None:
    for sub in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(CLI), sub], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"104D_run_suite.py {sub} failed: {res.stderr}")


def test_104d_grader_v233_and_drift43_integration() -> None:
    import enter_conjectures
    import enter_conjectures_grader
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(enter_conjectures.__version__ == "55.0.0", f"Expected repo 48.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.40.0", f"Expected grader 2.33.0, got {enter_conjectures_grader.__version__}")
    _check("104D" in enter_conjectures.__suites__, "104D missing from __suites__")
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_1001_studies.json").read_text(encoding="utf-8"), parse_constant=_reject)
    rows = fg["findings"] if isinstance(fg, dict) else fg
    _check(len(rows) == 1001, f"Expected 913 graded studies, got {len(rows)}")
    s104d = [r for r in rows if r.get("suite") == "104D"]
    _check(len(s104d) == 27, f"Expected 27 graded 104D studies, got {len(s104d)}")
    drifts = audit_legacy_drift(REPO)
    _check(len(drifts) >= 50, f"Expected >= 43 drift issues, got {len(drifts)}")
    _check(any(d.issue_id == "DRIFT-43" for d in drifts), "DRIFT-43 missing from legacy drift audit")


def test_104d_docs_and_readme_coverage() -> None:
    _check((REPO / "docs" / "Programme_104D_Master_Summary.md").is_file(), "Missing docs/Programme_104D_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_104D_v48.md").is_file(), "Missing docs/AUDIT_104D_v48.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("104D" in readme and "v48.0.0" in readme, "README.md missing v48.0.0 / 104D coverage")
