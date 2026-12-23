"""Dual-mode (normal & python -O) integrity tests for Study 110EvM v2.0.0.

Zero bare `assert` statements: all checks raise explicit `AssertionError` so
`python3 -m pytest` and `python3 -O -m pytest` execute identically.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd

from enter_conjectures.suite_110e.study_110evm_v2.config import RESULTS_DIR
from enter_conjectures.suite_110e.study_110evm_v2.pipeline import verify_sha256_manifest


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_sha256_seal_integrity() -> None:
    ok, failed = verify_sha256_manifest(RESULTS_DIR)
    _check(ok == 19 and failed == 0, f"Expected 19 OK, 0 FAILED; got {ok} OK, {failed} FAILED")


def test_strict_rfc8259_json_no_nan() -> None:
    for fname in [
        "110EvM_v2_result.json",
        "FALSIFICATION_LEDGER_110EvM_v2.json",
        "MISSINGNESS_LEDGER_110EvM_v2.json",
        "SHA256_MANIFEST_110EvM_v2.json",
    ]:
        raw = (RESULTS_DIR / fname).read_text(encoding="utf-8")
        obj = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(AssertionError(f"Non-RFC8259 token {c} in {fname}")))
        _check(isinstance(obj, dict), f"{fname} must decode to dict")


def test_governance_and_enter_genomics_wiring() -> None:
    res = json.loads((RESULTS_DIR / "110EvM_v2_result.json").read_text(encoding="utf-8"))
    gov = res["governance"]
    _check(gov["public_data_only"] is True, "public_data_only must be True")
    _check(gov["synthetic_biological_observations"] is False, "synthetic_biological_observations must be False")
    _check(gov["bar_increment"] == 0, "bar_increment must be 0")
    versions = res["enter_genomics_wiring"]["versions"]
    for pkg in ("enter_core", "enter_cell", "cgr_enter"):
        _check(pkg in versions and versions[pkg] != "unknown", f"Missing live version for {pkg}")


def test_gse116622_signflip_forensics_proved() -> None:
    res = json.loads((RESULTS_DIR / "110EvM_v2_result.json").read_text(encoding="utf-8"))
    sf = {r["published_column"]: r for r in res["gse116622_summary"]["signflip_audit"]}
    _check(sf["ALShigh"]["alphabetical_contrast_inverted"] is True, "ALShigh must be flagged inverted")
    _check(sf["C9"]["alphabetical_contrast_inverted"] is True, "C9 must be flagged inverted")
    _check(sf["FTD"]["alphabetical_contrast_inverted"] is False, "FTD must not be flagged inverted")
    conc = pd.read_csv(RESULTS_DIR / "GSE116622_SIGNFLIP_CONCORDANCE_110EvM_v2.tsv", sep="\t")
    r_af = float(conc[(conc["group_a"] == "ALShigh") & (conc["group_b"] == "FTD")]["raw_spearman_rho_all"].iloc[0])
    _check(r_af > 0.70, f"Expected true raw ALShigh vs FTD rho > 0.70, got {r_af}")


def test_gse67196_full_resolution_and_pairing() -> None:
    res = json.loads((RESULTS_DIR / "110EvM_v2_result.json").read_text(encoding="utf-8"))
    s67 = res["gse67196_summary"]
    _check(s67["n_samples"] == 53, f"Expected 53 GSE67196 samples, got {s67['n_samples']}")
    _check(s67["n_fcx"] == 27 and s67["n_cer"] == 26, "Expected 27 FCX and 26 CER samples")
    _check(s67["n_paired_donors"] == 26, f"Expected 26 paired donors, got {s67['n_paired_donors']}")
    _check(s67["scale_audit"]["is_consistent"] is True, "GSE67196 scale audit must be consistent")
    n_pass = sum(1 for c in s67["gene_universe_certificates"] if c["coverage_adequate"])
    _check(n_pass == 32, f"Expected 32/32 module certificates passing, got {n_pass}")


def test_falsification_and_missingness_ledgers() -> None:
    fl = json.loads((RESULTS_DIR / "FALSIFICATION_LEDGER_110EvM_v2.json").read_text(encoding="utf-8"))
    ml = json.loads((RESULTS_DIR / "MISSINGNESS_LEDGER_110EvM_v2.json").read_text(encoding="utf-8"))
    _check(len(fl["hypotheses"]) == 12, f"Expected 12 hypotheses, got {len(fl['hypotheses'])}")
    h1 = [h for h in fl["hypotheses"] if h["id"] == "H110EvM_01"][0]
    _check(h1["verdict"] == "CONTRADICTED", "H110EvM_01 must be CONTRADICTED")
    h12 = [h for h in fl["hypotheses"] if h["id"] == "H110EvM_12"][0]
    _check(h12["verdict"] == "NOT_IDENTIFIABLE", "H110EvM_12 must be NOT_IDENTIFIABLE")
    _check(ml["zero_missing_as_zero_imputation"] is True, "zero_missing_as_zero_imputation must be True")
    _check(len(ml["witnesses"]) >= 4, "Expected >= 4 bot_MISS witnesses")


def test_six_figures_exist_and_nonempty() -> None:
    res = json.loads((RESULTS_DIR / "110EvM_v2_result.json").read_text(encoding="utf-8"))
    figs = res["figures_generated"]
    _check(len(figs) == 6, f"Expected 6 figures, got {len(figs)}")
    for rel in figs:
        p = RESULTS_DIR / rel
        _check(p.exists() and p.stat().st_size > 20_000, f"Figure missing or too small: {rel}")


def test_8_110evm_v2_portability_dual_manifest_and_grader_v248() -> None:
    import ast
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    root = Path(__file__).resolve().parents[1]
    _check(enter_conjectures.__version__ == "76.0.0", f"Expected v63.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.60.0", f"Expected grader v2.48.0, got {grader_version}")

    pkg_dir = root / "src" / "enter_conjectures" / "suite_110e" / "study_110evm_v2"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 8, f"Expected 8 study_110evm_v2 modules, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden path {bad!r} in {py.name}")

    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_110EvM_v2.json").read_text(encoding="utf-8"))
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Missing dual-schema tag")
    _check(man.get("n_files") == 19 and len(man.get("sha256", {})) == 19, "Dual-schema count mismatch")

    drifts = json.loads((root / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]
    _check("DRIFT-58" in {d["issue_id"] for d in drifts}, "DRIFT-58 missing from legacy_drift_audit.json")
    _check(len(drifts) >= 66, f"Expected >= 66 drift issues, got {len(drifts)}")
