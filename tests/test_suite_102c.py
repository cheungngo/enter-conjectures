"""Dual-mode (python3 & python3 -O) verification tests for Suite 102C vNext (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "102C"
PKG = REPO / "src" / "enter_conjectures" / "suite_102c"
NB = REPO / "notebooks" / "102C_vNext_All_Scripts.ipynb"
CLI = REPO / "studies" / "102C_run_suite.py"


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


def test_102c_three_arms_governance_and_strict_json() -> None:
    mm = json.loads((RES / "102C_vNext_master.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(mm.get("study") == "Study 102C vNext", "Wrong study title")
    _check(len(mm.get("arms", {})) == 3, "Expected 3 arms in 102C_vNext_master.json")
    gov = mm.get("governance", {})
    _check(gov.get("framework") == "ENTER-SIS 4.4" and gov.get("BAR_INCREMENT") == 0, "ENTER-SIS 4.4 lock violated")
    _check(gov.get("PUBLIC_DATA_ONLY") is True and gov.get("SYNTHETIC_BIOLOGICAL_OBSERVATIONS") is False, "Data lock violated")
    for jf in sorted(RES.rglob("*.json")):
        json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject)


def test_102c_arm_d_insight_circuit_replication_and_split_control() -> None:
    sD = json.loads((RES / "102CvD_v5_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sD["cohorts"]["GSE53987"]["n_samples"] == 205, "GSE53987 sample count mismatch")
    _check(sD["cohorts"]["GSE80655"]["n_samples"] == 281, "GSE80655 sample count mismatch")
    _check(sD["n_locked_gene_sets"] == 26, "Expected 26 locked gene sets")
    s2 = sD["stage2_single_cell_census"]
    _check(s2.get("value") is None and "bot_MISS" in str(s2), "Stage-2 Census must be bot_MISS with null value")


def test_102c_arm_e_lincs_dysphoria_and_triple_stack_rescue() -> None:
    sE = json.loads((RES / "102CvE_v7_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(len(sE["ppd_anchored_pathways"]) == 40, "Expected 40 PPD-anchored pathways")
    df_drug = pd.read_csv(RES / "102CvE_drug_audit.csv")
    df_stack = pd.read_csv(RES / "102CvE_triple_stack_rescue.csv")
    _check(len(df_drug) >= 40, f"Expected >= 40 matched LINCS compounds, got {len(df_drug)}")
    _check(len(df_stack) >= 8, f"Expected >= 8 triple-stack simulations, got {len(df_stack)}")


def test_102c_arm_g_fep_methylation_confounder_collapse_and_dmrs() -> None:
    sG = json.loads((RES / "102CvG_v6_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sG["cohorts"]["GSE152026_EUGEI_EPIC"]["n_total"] == 934, "GSE152026 n_total mismatch")
    _check(sG["cohorts"]["GSE152027_IoPPN_450K"]["n_total"] == 800, "GSE152027 n_total mismatch")
    _check(sG["cohorts"]["shared_cpgs_meta_analyzed"] == 10564, "shared CpGs count mismatch")
    df_dmr = pd.read_csv(RES / "102CvG_spatial_dmrs.csv")
    df_top = pd.read_csv(RES / "102CvG_top_meta_cpgs.csv")
    _check(len(df_dmr) == 9, f"Expected 9 spatial DMRs, got {len(df_dmr)}")
    _check(len(df_top) >= 17, f"Expected >= 17 top meta CpGs, got {len(df_top)}")


def test_102c_dual_schema_sha256_manifest_and_figures() -> None:
    man_p = RES / "SHA256_MANIFEST_102C.json"
    _check(man_p.is_file(), "Missing SHA256_MANIFEST_102C.json")
    man = json.loads(man_p.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    entries = man.get("entries", [])
    _check(len(entries) == 15, f"Expected 15 sealed files, got {len(entries)}")
    _check(man.get("files") == man.get("sha256"), "Dual-schema files/sha256 mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch on {ent['path']}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 3, f"Expected 3 PNG figures, got {len(figs)}")
    for fig in figs:
        _check(fig.stat().st_size > 25000, f"Figure too small: {fig.name}")


def test_102c_package_ast_portability_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 modules in suite_102c/, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {pf.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in {pf.name}")


def test_102c_notebook_ast_and_portability() -> None:
    _check(NB.is_file(), f"Missing notebook {NB}")
    nb = json.loads(NB.read_text(encoding="utf-8"), parse_constant=_reject)
    cells = nb.get("cells", [])
    _check(len(cells) == 22, f"Expected 22 cells, got {len(cells)}")
    code_n = 0
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"{NB.name}#cell_{idx}")
            code_n += 1
    _check(code_n == 11, f"Expected 11 AST-valid code cells, got {code_n}")


def test_102c_cli_verify_and_summary() -> None:
    for sub in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(CLI), sub], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"102C_run_suite.py {sub} failed: {res.stderr}")


def test_102c_grader_v235_drift45_and_docs_integration() -> None:
    import enter_conjectures
    import enter_conjectures_grader
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(enter_conjectures.__version__ == "77.0.0", f"Expected repo 50.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.61.0", f"Expected grader 2.35.0, got {enter_conjectures_grader.__version__}")
    _check("102C" in enter_conjectures.__suites__, "102C missing from __suites__")
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_1488_studies.json").read_text(encoding="utf-8"), parse_constant=_reject)
    rows = fg["findings"] if isinstance(fg, dict) else fg
    _check(len(rows) == 1488, f"Expected 921 graded studies, got {len(rows)}")
    s102c = [r for r in rows if r.get("suite") == "102C"]
    _check(len(s102c) == 3, f"Expected 3 graded 102C arms, got {len(s102c)}")
    drifts = audit_legacy_drift(REPO)
    _check(len(drifts) >= 66, f"Expected >= 45 drift issues, got {len(drifts)}")
    _check(any(d.issue_id == "DRIFT-45" for d in drifts), "DRIFT-45 missing from legacy drift audit")
    _check((REPO / "docs" / "Study_102C_vNext_Master_Summary.md").is_file(), "Missing docs/Study_102C_vNext_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_102C_v50.md").is_file(), "Missing docs/AUDIT_102C_v50.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("102C" in readme and "v50.0.0" in readme, "README.md missing v50.0.0 / 102C coverage")
