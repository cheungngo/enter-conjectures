"""Dual-mode (python3 & python3 -O) verification tests for Suite 084D-R2 (40 Live Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "084D"
PKG = REPO / "src" / "enter_conjectures" / "suite_084d"
NB = REPO / "notebooks" / "Programme_084D_40Studies.ipynb"
CLI = REPO / "studies" / "084D_run_suite.py"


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


def test_084d_40_studies_ledger_and_strict_json() -> None:
    df = pd.read_csv(RES / "084D_EVIDENCE_LEDGER.csv")
    _check(len(df) == 40, f"Expected 40 studies in 084D_EVIDENCE_LEDGER.csv, got {len(df)}")
    _check((df["status"] == "COMPLETED").sum() == 36, "Expected 36 COMPLETED studies")
    _check((df["status"] == "COMPLETED_WITH_TYPED_MISSINGNESS").sum() == 4, "Expected 4 COMPLETED_WITH_TYPED_MISSINGNESS studies")
    for jf in sorted(RES.rglob("*.json")):
        json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject)


def test_084d_missingness_ledger_and_regression_audit() -> None:
    miss = json.loads((RES / "MISSINGNESS_LEDGER_084D.json").read_text(encoding="utf-8"), parse_constant=_reject)
    raw = json.dumps(miss, allow_nan=False)
    for tok in (
        "bot_MISS[EBI_FTP_503_UNAVAILABLE]",
        "bot_MISS[GSE161529_RAW_TAR_2_2GB_EXCEEDS_VM_SCRATCH_BUDGET]",
        "bot_MISS[GDSC2_DOSE_RESPONSE_BULK_EXCEL_NOT_STAGED]",
        "bot_MISS[NCI_ALMANAC_COMBINATION_MATRIX_NOT_STAGED]",
    ):
        _check(tok in raw, f"Missing expected typed missingness token {tok}")
    reg = json.loads((RES / "084C_REGRESSION_AUDIT.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(isinstance(reg, dict) and len(reg) > 0, "084C_REGRESSION_AUDIT.json empty")


def test_084d_evidence_atlas_and_key_tracks() -> None:
    atlas = json.loads((RES / "084D_EVIDENCE_ATLAS.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(isinstance(atlas, dict) and len(atlas) > 0, "084D_EVIDENCE_ATLAS.json invalid")
    for track_json in (
        "track1_genetics_summary.json",
        "track2_sc_spatial_and_vY_summary.json",
        "track3_bulk_summary.json",
        "track4_proteogenomics_summary.json",
        "track5_ageing_abc_summary.json",
        "track6_clinical_summary.json",
        "track7_pharmacology_summary.json",
        "track8_safety_neuropsych_pareto_summary.json",
    ):
        p = RES / track_json
        _check(p.is_file(), f"Missing track summary {track_json}")
        json.loads(p.read_text(encoding="utf-8"), parse_constant=_reject)


def test_084d_dual_schema_sha256_manifest_and_14_figures() -> None:
    man_p = RES / "SHA256_MANIFEST_084D.json"
    _check(man_p.is_file(), "Missing SHA256_MANIFEST_084D.json")
    man = json.loads(man_p.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    entries = man.get("entries", [])
    _check(len(entries) == 123, f"Expected 123 sealed files, got {len(entries)}")
    _check(man.get("files") == man.get("sha256"), "Dual-schema files/sha256 mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch on {ent['path']}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 14, f"Expected 14 PNG figures, got {len(figs)}")
    for fig in figs:
        _check(fig.stat().st_size > 25000, f"Figure too small: {fig.name}")


def test_084d_package_ast_portability_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 12, f"Expected 12 modules in suite_084d/, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {pf.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in {pf.name}")


def test_084d_notebook_ast_and_portability() -> None:
    _check(NB.is_file(), f"Missing notebook {NB}")
    nb = json.loads(NB.read_text(encoding="utf-8"), parse_constant=_reject)
    cells = nb.get("cells", [])
    _check(len(cells) == 24, f"Expected 24 cells, got {len(cells)}")
    code_n = 0
    for idx, cell in enumerate(cells):
        src = "".join(cell.get("source", []))
        for bad in ("/tmp/", "/content/drive", "/working_dir/", "!pip", "%pip"):
            _check(bad not in src, f"Forbidden token {bad!r} in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            ast.parse(src, filename=f"{NB.name}#cell_{idx}")
            code_n += 1
    _check(code_n == 12, f"Expected 12 AST-valid code cells, got {code_n}")


def test_084d_cli_verify_and_summary() -> None:
    for sub in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(CLI), sub], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"084D_run_suite.py {sub} failed: {res.stderr}")


def test_084d_gene_module_freeze_and_falsification_matrix() -> None:
    gm = pd.read_csv(RES / "GENE_MODULE_MEMBERSHIP_FROZEN.tsv", sep="\t")
    _check(len(gm) > 0, "GENE_MODULE_MEMBERSHIP_FROZEN.tsv empty")
    ms = (RES / "Programme_084D_Master_Summary.md").read_text(encoding="utf-8")
    _check("H01" in ms and "H20" in ms and "40 / 40" in ms, "Master summary missing H01-H20 or 40/40 header")


def test_084d_grader_v238_drift48_and_docs_integration() -> None:
    import enter_conjectures
    import enter_conjectures_grader
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(enter_conjectures.__version__ == "68.0.0", f"Expected repo 53.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.52.0", f"Expected grader 2.38.0, got {enter_conjectures_grader.__version__}")
    _check("084D" in enter_conjectures.__suites__, "084D missing from __suites__")
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_1232_studies.json").read_text(encoding="utf-8"), parse_constant=_reject)
    rows = fg["findings"] if isinstance(fg, dict) else fg
    _check(len(rows) == 1232, f"Expected 999 graded studies, got {len(rows)}")
    s084d = [r for r in rows if r.get("suite") == "084D"]
    _check(len(s084d) == 40, f"Expected 40 graded 084D arms, got {len(s084d)}")
    drifts = audit_legacy_drift(REPO)
    _check(len(drifts) >= 62, f"Expected >= 48 drift issues, got {len(drifts)}")
    _check(any(d.issue_id == "DRIFT-48" for d in drifts), "DRIFT-48 missing from legacy drift audit")
    _check((REPO / "docs" / "Programme_084D_R2_Master_Summary.md").is_file(), "Missing docs/Programme_084D_R2_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_084D_v53.md").is_file(), "Missing docs/AUDIT_084D_v53.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("084D" in readme and "v53.0.0" in readme, "README.md missing v53.0.0 / 084D coverage")
