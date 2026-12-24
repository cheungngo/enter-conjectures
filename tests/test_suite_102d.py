"""Dual-mode (python3 & python3 -O) verification tests for Suite 102D vNext (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "102D"
PKG = REPO / "src" / "enter_conjectures" / "suite_102d"
NB = REPO / "notebooks" / "102D_vNext_All_Scripts.ipynb"
CLI = REPO / "studies" / "102D_run_suite.py"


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


def test_102d_two_arms_governance_and_strict_json() -> None:
    mm = json.loads((RES / "102D_vNext_master.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(mm.get("study") == "Study 102D vNext", "Wrong study title")
    _check(len(mm.get("arms", {})) == 2, "Expected 2 arms in 102D_vNext_master.json")
    gov = mm.get("governance", {})
    _check(gov.get("framework") == "ENTER-SIS 4.4" and gov.get("BAR_INCREMENT") == 0, "ENTER-SIS 4.4 lock violated")
    _check(gov.get("PUBLIC_DATA_ONLY") is True and gov.get("SYNTHETIC_BIOLOGICAL_OBSERVATIONS") is False, "Data lock violated")
    for jf in sorted(RES.rglob("*.json")):
        json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject)


def test_102d_arm_c_lincs_crispr_and_cns_rnaseq() -> None:
    sC = json.loads((RES / "102DvC_v7_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    df_comp = pd.read_csv(RES / "102DvC_track1a_compounds.csv")
    df_ko = pd.read_csv(RES / "102DvC_track1a_crispr_ko.csv")
    df_cdp = pd.read_csv(RES / "102DvC_GSE299277_cdp_modules.csv")
    df_nr = pd.read_csv(RES / "102DvC_GSE225718_nr_modules.csv")
    _check(len(df_comp) >= 21, f"Expected >= 21 matched LINCS compounds, got {len(df_comp)}")
    _check(len(df_ko) == 9, f"Expected 9 matched CRISPR-KO signatures, got {len(df_ko)}")
    _check(len(df_cdp) >= 12 and len(df_nr) >= 12, "Expected >= 12 CNS RNA-seq modules in GSE299277 & GSE225718")
    _check("bot_MISS" in json.dumps(sC["track1b_cns_rnaseq"]), "GSE262303 must be explicitly encoded as bot_MISS")


def test_102d_arm_d_postmortem_6region_and_mito_pc_coupling() -> None:
    sD = json.loads((RES / "102DvD_v7_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sD.get("marker_cassette_overlap_count") == 0, "Expected 0 marker-cassette overlap")
    _check(sD["cohorts"]["GSE53987"]["n_samples"] == 205, "GSE53987 n_samples mismatch")
    _check(sD["cohorts"]["GSE80655"]["n_samples"] == 281, "GSE80655 n_samples mismatch")
    df_coup = pd.read_csv(RES / "102DvD_mito_pc_coupling.csv")
    df_stouff = pd.read_csv(RES / "102DvD_stouffer_meta.csv")
    _check(len(df_coup) >= 8, f"Expected >= 8 Mito-PC coupling axes, got {len(df_coup)}")
    _check(len(df_stouff) >= 22, f"Expected >= 22 Stouffer meta rows, got {len(df_stouff)}")


def test_102d_dual_schema_sha256_manifest_and_figures() -> None:
    man_p = RES / "SHA256_MANIFEST_102D.json"
    _check(man_p.is_file(), "Missing SHA256_MANIFEST_102D.json")
    man = json.loads(man_p.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    entries = man.get("entries", [])
    _check(len(entries) == 12, f"Expected 12 sealed files, got {len(entries)}")
    _check(man.get("files") == man.get("sha256"), "Dual-schema files/sha256 mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch on {ent['path']}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 2, f"Expected 2 PNG figures, got {len(figs)}")
    for fig in figs:
        _check(fig.stat().st_size > 25000, f"Figure too small: {fig.name}")


def test_102d_package_ast_portability_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 6, f"Expected 6 modules in suite_102d/, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {pf.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in {pf.name}")


def test_102d_notebook_ast_and_portability() -> None:
    _check(NB.is_file(), f"Missing notebook {NB}")
    nb = json.loads(NB.read_text(encoding="utf-8"), parse_constant=_reject)
    cells = nb.get("cells", [])
    _check(len(cells) == 18, f"Expected 18 cells, got {len(cells)}")
    code_n = 0
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"{NB.name}#cell_{idx}")
            code_n += 1
    _check(code_n == 9, f"Expected 9 AST-valid code cells, got {code_n}")


def test_102d_cli_verify_and_summary() -> None:
    for sub in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(CLI), sub], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"102D_run_suite.py {sub} failed: {res.stderr}")


def test_102d_negative_control_calibration_and_disease_reversal() -> None:
    sC = json.loads((RES / "102DvC_v7_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    cdp = sC["track1b_cns_rnaseq"]["GSE299277_CDP_Choline_iPSC_Neurons"]
    _check(float(cdp["abca7_baseline_reversal_top500"]["pearson_r"]) < -0.75, "GSE299277 ABCA7 top-500 reversal must be < -0.75")
    sD = json.loads((RES / "102DvD_v7_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    neg = sD.get("negative_control_calibration", {})
    _check(len(neg) >= 4, "Expected >= 4 negative-control calibration anchors")


def test_102d_grader_v237_drift47_and_docs_integration() -> None:
    import enter_conjectures
    import enter_conjectures_grader
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(enter_conjectures.__version__ == "92.0.0", f"Expected repo 52.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.76.0", f"Expected grader 2.37.0, got {enter_conjectures_grader.__version__}")
    _check("102D" in enter_conjectures.__suites__, "102D missing from __suites__")
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_1737_studies.json").read_text(encoding="utf-8"), parse_constant=_reject)
    rows = fg["findings"] if isinstance(fg, dict) else fg
    _check(len(rows) == 1737, f"Expected 959 graded studies, got {len(rows)}")
    s102d = [r for r in rows if r.get("suite") == "102D"]
    _check(len(s102d) == 2, f"Expected 2 graded 102D arms, got {len(s102d)}")
    drifts = audit_legacy_drift(REPO)
    _check(len(drifts) >= 66, f"Expected >= 47 drift issues, got {len(drifts)}")
    _check(any(d.issue_id == "DRIFT-47" for d in drifts), "DRIFT-47 missing from legacy drift audit")
    _check((REPO / "docs" / "Study_102D_vNext_Master_Summary.md").is_file(), "Missing docs/Study_102D_vNext_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_102D_v52.md").is_file(), "Missing docs/AUDIT_102D_v52.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("102D" in readme and "v52.0.0" in readme, "README.md missing v52.0.0 / 102D coverage")
