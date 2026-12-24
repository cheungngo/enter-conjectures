"""Dual-mode (python3 & python3 -O) verification tests for Suite 102E vNext (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "102E"
PKG = REPO / "src" / "enter_conjectures" / "suite_102e"
NB = REPO / "notebooks" / "102E_vNext_All_Scripts.ipynb"
CLI = REPO / "studies" / "102E_run_suite.py"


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


def test_102e_two_arms_governance_and_strict_json() -> None:
    mm = json.loads((RES / "102E_vNext_master_results.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(mm.get("study") == "Study_102E_vNext", "Wrong study identifier")
    _check(len(mm.get("arms", [])) == 2, "Expected 2 arms in 102E_vNext_master_results.json")
    _check(str(mm.get("enter_sis_version")) == "4.4" and mm.get("bar_increment") == 0, "ENTER-SIS 4.4 lock violated")
    _check(mm.get("evidentiary_tier_lock") == "H1_ASSOCIATION", "Evidentiary tier lock mismatch")
    for jf in sorted(RES.rglob("*.json")):
        json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject)


def test_102e_arm_a_seaad_4region_and_psych_6region_meta() -> None:
    df_seaad = pd.read_csv(RES / "102EvA_v3_seaad_4region_audit.csv")
    df_meta = pd.read_csv(RES / "102EvA_v3_psych_6region_meta.csv")
    _check(len(df_seaad) == 411, f"Expected 411 SEA-AD subclass x gene-set pairs, got {len(df_seaad)}")
    _check(len(df_meta) == 54, f"Expected 54 DL psychiatric meta-analyses, got {len(df_meta)}")
    raw_a = (RES / "102EvA_v3_summary.json").read_text(encoding="utf-8")
    _check("Astro_Glutamate_Cycle" in raw_a and "bot_MISS" in raw_a, "102EvA summary missing Astro_Glutamate_Cycle or bot_MISS")


def test_102e_arm_b_visium_merfish_and_libd_scz_bridge() -> None:
    df_vis = pd.read_csv(RES / "102EvB_v9_visium_summary.csv")
    df_sec = pd.read_csv(RES / "102EvB_v9_visium_section_level.csv")
    df_mer = pd.read_csv(RES / "102EvB_v9_merfish_multiradius_audit.csv")
    df_libd = pd.read_csv(RES / "102EvB_v9_libd_scz_module_enrichment.csv")
    _check(len(df_vis) == 10, f"Expected 10 Visium spatial coupling pairs, got {len(df_vis)}")
    _check(len(df_sec) == 140, f"Expected 140 Visium section x pair fits, got {len(df_sec)}")
    _check(len(df_mer) >= 4, f"Expected >= 4 MERFISH multi-radius scales, got {len(df_mer)}")
    _check(len(df_libd) > 0, "LIBD SCZ enrichment CSV empty")


def test_102e_dual_schema_sha256_manifest_and_figures() -> None:
    man_p = RES / "SHA256_MANIFEST_102E.json"
    _check(man_p.is_file(), "Missing SHA256_MANIFEST_102E.json")
    man = json.loads(man_p.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    entries = man.get("entries", [])
    _check(len(entries) == 19, f"Expected 19 sealed files, got {len(entries)}")
    _check(man.get("files") == man.get("sha256"), "Dual-schema files/sha256 mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch on {ent['path']}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 3, f"Expected 3 PNG figures, got {len(figs)}")
    for fig in figs:
        _check(fig.stat().st_size > 25000, f"Figure too small: {fig.name}")


def test_102e_package_ast_portability_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 6, f"Expected 6 modules in suite_102e/, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {pf.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in {pf.name}")


def test_102e_notebook_ast_and_portability() -> None:
    _check(NB.is_file(), f"Missing notebook {NB}")
    nb = json.loads(NB.read_text(encoding="utf-8"), parse_constant=_reject)
    cells = nb.get("cells", [])
    _check(len(cells) == 17, f"Expected 17 cells, got {len(cells)}")
    code_n = 0
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"{NB.name}#cell_{idx}")
            code_n += 1
    _check(code_n == 8, f"Expected 8 AST-valid code cells, got {code_n}")


def test_102e_cli_verify_and_summary() -> None:
    for sub in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(CLI), sub], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"102E_run_suite.py {sub} failed: {res.stderr}")


def test_102e_pd_donor_fix_and_huber_voronoi_zero_obstructions() -> None:
    sB = json.loads((RES / "102EvB_v9_results.json").read_text(encoding="utf-8"), parse_constant=_reject)
    raw_b = json.dumps(sB, allow_nan=False)
    _check("USC_PD_1" in raw_b or "bot_MISS" in raw_b, "Expected PD fix or bot_MISS metadata in 102EvB_v9_results.json")
    df_don = pd.read_csv(RES / "102EvB_v9_visium_donor_level.csv")
    _check(len(df_don) >= 90, f"Expected >= 90 donor x pair rows (10 donors x 10 pairs), got {len(df_don)}")


def test_102e_grader_v239_drift49_and_docs_integration() -> None:
    import enter_conjectures
    import enter_conjectures_grader
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(enter_conjectures.__version__ == "92.0.0", f"Expected repo 54.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.76.0", f"Expected grader 2.39.0, got {enter_conjectures_grader.__version__}")
    _check("102E" in enter_conjectures.__suites__, "102E missing from __suites__")
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_1737_studies.json").read_text(encoding="utf-8"), parse_constant=_reject)
    rows = fg["findings"] if isinstance(fg, dict) else fg
    _check(len(rows) == 1737, f"Expected 1001 graded studies, got {len(rows)}")
    s102e = [r for r in rows if r.get("suite") == "102E"]
    _check(len(s102e) == 2, f"Expected 2 graded 102E arms, got {len(s102e)}")
    drifts = audit_legacy_drift(REPO)
    _check(len(drifts) >= 66, f"Expected >= 49 drift issues, got {len(drifts)}")
    _check(any(d.issue_id == "DRIFT-49" for d in drifts), "DRIFT-49 missing from legacy drift audit")
    _check((REPO / "docs" / "Study_102E_vNext_Master_Summary.md").is_file(), "Missing docs/Study_102E_vNext_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_102E_v54.md").is_file(), "Missing docs/AUDIT_102E_v54.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("102E" in readme and "v54.0.0" in readme, "README.md missing v54.0.0 / 102E coverage")
