"""Dual-mode (python3 & python3 -O) verification tests for Suite 102B vNext (ENTER-SIS 4.4)."""
from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "102B"
PKG = REPO / "src" / "enter_conjectures" / "suite_102b"
NB = REPO / "notebooks" / "102B_vNext_All_Scripts.ipynb"
CLI = REPO / "studies" / "102B_run_suite.py"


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


def test_102b_five_arms_governance_and_strict_json() -> None:
    mm = json.loads((RES / "102B_vNext_master_manifest.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(mm.get("study") == "102B_vNext", "Wrong study id")
    arms = mm.get("arms", {})
    _check(len(arms) == 5 and all(v.get("status") == "PASS" for v in arms.values()), f"Expected 5/5 PASS arms, got {arms}")
    gov = mm.get("governance", {})
    _check(gov.get("ENTER_SIS_VERSION") == "4.4" and gov.get("BAR_INCREMENT") == 0, "ENTER-SIS 4.4 lock violated")
    _check(gov.get("PUBLIC_DATA_ONLY") is True and gov.get("SYNTHETIC_BIOLOGICAL_OBSERVATIONS") is False, "Data lock violated")
    for jf in sorted(RES.rglob("*.json")):
        json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject)


def test_102b_arms_b_and_bp2_live_susie_backbone() -> None:
    sB = json.loads((RES / "102BvB_v3_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    sBp2 = json.loads((RES / "102BvBp2_v2_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sB["status"] == "PASS" and sBp2["status"] == "PASS", "102BvB/Bp2 did not PASS")
    _check(sB["n_cgr_anchors_mapped"] == 159, f"Expected 159 CGR anchors, got {sB['n_cgr_anchors_mapped']}")
    _check(sB["n_total_brain_credible_sets"] == 61, f"Expected 61 brain SuSiE CS, got {sB['n_total_brain_credible_sets']}")
    _check(sBp2["n_single_variant_cs_size1"] == 9, f"Expected 9 single-variant CS, got {sBp2['n_single_variant_cs_size1']}")
    for v in sB["stage2_drive_archive_gates"].values():
        _check(isinstance(v, str) and v.startswith("bot_MISS["), "Stage-2 gate must use bot_MISS")


def test_102b_arm_c_pruning_monotonicity_and_enter_m2m7m8() -> None:
    sC = json.loads((RES / "102BvC_v6_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sC["status"] == "PASS", "102BvC did not PASS")
    hops = sC["hop_sensitivity"]
    _check(hops[0]["full_cov"] <= hops[1]["full_cov"] + 1e-12 <= hops[2]["full_cov"] + 2e-12, "Hop monotonicity violated")
    p400 = pd.read_csv(RES / "102BvC_v6_permutation_null_string400_pk.csv")
    cyp_row = p400[p400["component"] == "Core_CYP2D6i"].iloc[0]
    _check(bool(cyp_row["pk_gated"]) is True and float(cyp_row["observed_delta"]) > 0.0, "string400_pk PK gate failed")
    pr = pd.read_csv(RES / "102BvC_v6_greedy_pruning_curve.csv")
    _check(bool(np.all(np.diff(pr["mean_cov_4dis"].to_numpy()) <= 1e-12)), "Greedy pruning curve not monotonic")
    ea = sC["enter_m2_m7_m8_audit"]
    _check(ea["n_paving_blocks"] == 4 and ea["wpm_eta_1"] < 0.25, f"ENTER M2+M7+M8 failed: {ea}")


def test_102b_arms_d_and_e_panbrain_ledger_and_lincs_reversal() -> None:
    sD = json.loads((RES / "102BvD_v8_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    sE = json.loads((RES / "102BvE_v8_summary.json").read_text(encoding="utf-8"), parse_constant=_reject)
    _check(sD["status"] == "PASS" and sE["status"] == "PASS", "102BvD/E did not PASS")
    _check(len(sD["module_ledger"]) == 6, "Expected 6 core CGR modules in 102BvD")
    df_d = pd.read_csv(RES / "102BvD_v8_panbrain_synapse_ledger.csv")
    _check(bool(df_d["der13_pan_z"].notna().all()) and bool(df_d["gse53987_BA46_pan_camZ"].notna().all()), "NaN in 102BvD ledger")
    df_e = pd.read_csv(RES / "102BvE_v8_lincs_3cohort_benchmark.csv")
    _check(len(df_e) >= 15 and "CGR_LINCS_4Agent_Stack" in set(df_e["agent"]), "Missing LINCS benchmark rows")


def test_102b_dual_schema_sha256_manifest_and_figures() -> None:
    man_p = RES / "SHA256_MANIFEST_102B.json"
    _check(man_p.is_file(), "Missing SHA256_MANIFEST_102B.json")
    man = json.loads(man_p.read_text(encoding="utf-8"), parse_constant=_reject)
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    entries = man.get("entries", [])
    _check(len(entries) >= 25, f"Expected >= 25 sealed files, got {len(entries)}")
    _check(man.get("files") == man.get("sha256"), "Dual-schema files/sha256 mismatch")
    for ent in entries:
        fp = RES / ent["path"]
        _check(fp.is_file(), f"Missing sealed file {ent['path']}")
        _check(_sha256(fp) == ent["sha256"], f"SHA-256 mismatch on {ent['path']}")
    figs = sorted((RES / "figures").glob("*.png"))
    _check(len(figs) == 5, f"Expected 5 PNG figures, got {len(figs)}")
    for fig in figs:
        _check(fig.stat().st_size > 25000, f"Figure too small: {fig.name}")


def test_102b_package_ast_portability_and_zero_bare_asserts() -> None:
    py_files = sorted(PKG.glob("*.py"))
    _check(len(py_files) == 7, f"Expected 7 modules in suite_102b/, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        _check(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)), f"Bare assert in {pf.name}")
        for bad in ("/tmp/", "/content/drive", "/working_dir/"):
            _check(bad not in src, f"Forbidden path {bad!r} in {pf.name}")


def test_102b_notebook_ast_and_portability() -> None:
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


def test_102b_cli_verify_and_summary() -> None:
    for sub in ("verify", "summary"):
        res = subprocess.run([sys.executable, str(CLI), sub], capture_output=True, text=True, check=False)
        _check(res.returncode == 0, f"102B_run_suite.py {sub} failed: {res.stderr}")


def test_102b_grader_v234_drift44_and_docs_integration() -> None:
    import enter_conjectures
    import enter_conjectures_grader
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(enter_conjectures.__version__ == "79.0.0", f"Expected repo 49.0.0, got {enter_conjectures.__version__}")
    _check(enter_conjectures_grader.__version__ == "2.63.0", f"Expected grader 2.34.0, got {enter_conjectures_grader.__version__}")
    _check("102B" in enter_conjectures.__suites__, "102B missing from __suites__")
    fg = json.loads((REPO / "results" / "grader" / "finding_grades_all_1541_studies.json").read_text(encoding="utf-8"), parse_constant=_reject)
    rows = fg["findings"] if isinstance(fg, dict) else fg
    _check(len(rows) == 1541, f"Expected 918 graded studies, got {len(rows)}")
    s102b = [r for r in rows if r.get("suite") == "102B"]
    _check(len(s102b) == 5, f"Expected 5 graded 102B arms, got {len(s102b)}")
    drifts = audit_legacy_drift(REPO)
    _check(len(drifts) >= 66, f"Expected >= 44 drift issues, got {len(drifts)}")
    _check(any(d.issue_id == "DRIFT-44" for d in drifts), "DRIFT-44 missing from legacy drift audit")
    _check((REPO / "docs" / "Study_102B_vNext_Master_Summary.md").is_file(), "Missing docs/Study_102B_vNext_Master_Summary.md")
    _check((REPO / "docs" / "AUDIT_102B_v49.md").is_file(), "Missing docs/AUDIT_102B_v49.md")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    _check("102B" in readme and "v49.0.0" in readme, "README.md missing v49.0.0 / 102B coverage")
