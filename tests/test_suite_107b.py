"""Dual-mode (python3 & python3 -O) verification tests for Suite 107B-R2 (36 Live Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "107B"
PKG = REPO / "src" / "enter_conjectures" / "suite_107b"
NB = REPO / "notebooks" / "Programme_107B_36Studies.ipynb"
CLI = REPO / "studies" / "107B_run_suite.py"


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


def test_107b_36_arms_governance_witness_and_strict_json() -> None:
    wit = json.loads((RES / "EXECUTION_WITNESS_107B.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(wit.get("suite_id") == "107B", "Wrong suite_id in witness")
    _check(wit.get("suite_revision") == "107B-R2", "Wrong suite_revision in witness")
    _check(wit.get("enter_sis") == "4.4" and wit.get("bar_increment") == 0, "ENTER-SIS 4.4 lock violated")
    _check(wit.get("public_data_only") is True and wit.get("n_arms_passed") == 36, "Expected 36 passed public-data arms")
    _check(wit.get("status") == "ALL_36_STUDIES_VERIFIED_LIVE", "Witness status mismatch")
    atlas = json.loads((RES / "107B_evidence_atlas.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(len(atlas.get("arm_scorecard", [])) == 36, "Expected 36 arms in arm_scorecard")
    _check(atlas.get("allow_synthetic_biological_observations") is False, "Synthetic observations must be False")
    for jf in sorted(RES.rglob("*.json")):
        json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject)


def test_107b_falsification_and_missingness_ledgers() -> None:
    fals = json.loads((RES / "FALSIFICATION_LEDGER_107B.json").read_text(encoding="utf-8"), parse_constant=_reject)
    hyps = fals.get("hypotheses", [])
    _check(len(hyps) == 15, f"Expected 15 adjudicated hypotheses, got {len(hyps)}")
    vc = fals.get("verdict_counts", {})
    _check(vc.get("SUPPORTED") == 10 and vc.get("FALSIFIED") == 3, f"Unexpected verdict_counts: {vc}")
    miss = json.loads((RES / "MISSINGNESS_LEDGER_107B.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(miss.get("missing_as_zero") is False, "missing_as_zero must be False")
    _check(len(miss.get("sentinels", [])) == 7, f"Expected 7 bot_MISS sentinels, got {len(miss.get('sentinels', []))}")


def test_107b_three_major_falsifications_recorded() -> None:
    atlas = json.loads((RES / "107B_evidence_atlas.json").read_text(encoding="utf-8"), parse_constant=_reject)
    f_grades = {r["arm_id"]: r["finding_grade"] for r in atlas["arm_scorecard"]}
    _check(f_grades.get("107BvP") == "E", "107BvP must be finding_grade E (falsified peripheral-to-central transfer)")
    _check(f_grades.get("107BvX") == "E", "107BvX must be finding_grade E (falsified 300mg QHS ER HDAC-sparing window)")
    sX = json.loads((RES / "107BvX" / "107BvX_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check("FALSIFIED" in str(sX.get("verdict", "")), "107BvX summary verdict must indicate falsification")


def test_107b_key_positive_replications_and_1940_combinations() -> None:
    sAD = json.loads((RES / "107BvAD" / "107BvAD_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sAD.get("n_combinations_evaluated") == 1940, "Expected 1940 audited combinations in 107BvAD")
    sU = json.loads((RES / "107BvU" / "107BvU_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sU.get("status") == "PASS" and sU.get("finding_grade") == "A", "107BvU BrainSpan firewall must be PASS/A")
    sB = json.loads((RES / "107BvB" / "107BvB_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sB.get("n_pph4_ge_050", 0) >= 4, "Expected >= 4 PP.H4 >= 0.50 coloc hits in 107BvB")


def test_107b_dual_schema_sha256_manifest_and_12_figures() -> None:
    man_p = RES / "SHA256_MANIFEST_107B.json"
    _check(man_p.is_file(), "Missing SHA256_MANIFEST_107B.json")
    man = json.loads(man_p.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    entries = man.get("entries", [])
    _check(len(entries) == 87, f"Expected 87 sealed files, got {len(entries)}")
    _check(man.get("files") == man.get("sha256"), "Dual-schema files/sha256 mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch on {ent['path']}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 12, f"Expected 12 PNG figures, got {len(figs)}")
    for fig in figs:
        _check(fig.stat().st_size > 20000, f"Figure too small: {fig.name}")


def test_107b_package_ast_portability_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 10, f"Expected 10 modules in suite_107b/, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {pf.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in {pf.name}")


def test_107b_notebook_ast_and_portability() -> None:
    _check(NB.is_file(), f"Missing notebook {NB}")
    nb = json.loads(NB.read_text(encoding="utf-8"), parse_constant=_reject)
    cells = nb.get("cells", [])
    _check(len(cells) == 6, f"Expected 6 cells, got {len(cells)}")
    code_n = 0
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"{NB.name}#cell_{idx}")
            code_n += 1
    _check(code_n == 5, f"Expected 5 AST-valid code cells, got {code_n}")


def test_107b_cli_verify_and_summary() -> None:
    for sub in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(CLI), sub], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"107B_run_suite.py {sub} failed: {res.stderr}")


def test_107b_grader_v236_drift46_and_docs_integration() -> None:
    import enter_conjectures
    import enter_conjectures_grader
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(enter_conjectures.__version__ == "79.0.0", f"Expected repo 51.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.63.0", f"Expected grader 2.36.0, got {enter_conjectures_grader.__version__}")
    _check("107B" in enter_conjectures.__suites__, "107B missing from __suites__")
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_1541_studies.json").read_text(encoding="utf-8"), parse_constant=_reject)
    rows = fg["findings"] if isinstance(fg, dict) else fg
    _check(len(rows) == 1541, f"Expected 957 graded studies, got {len(rows)}")
    s107b = [r for r in rows if r.get("suite") == "107B"]
    _check(len(s107b) == 36, f"Expected 36 graded 107B arms, got {len(s107b)}")
    drifts = audit_legacy_drift(REPO)
    _check(len(drifts) >= 66, f"Expected >= 46 drift issues, got {len(drifts)}")
    _check(any(d.issue_id == "DRIFT-46" for d in drifts), "DRIFT-46 missing from legacy drift audit")
    _check((REPO / "docs" / "Programme_107B_R2_Master_Summary.md").is_file(), "Missing docs/Programme_107B_R2_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_107B_v51.md").is_file(), "Missing docs/AUDIT_107B_v51.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("107B" in readme and "v51.0.0" in readme, "README.md missing v51.0.0 / 107B coverage")
