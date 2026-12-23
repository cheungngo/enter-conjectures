"""Dual-mode (python3 -m pytest & python3 -O -m pytest) verification suite for Programme EC-2026 Suite 108J-R2.

Uses explicit `if not cond: raise AssertionError(...)` checks so all invariants are enforced
identically under both standard and `-O` optimized Python execution (ENTER-SIS 4.4).
"""
from __future__ import annotations

import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "108J"

STUDY_IDS = (
    ["108Jv0"]
    + [f"108Jv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
    + [f"108JvA{chr(c)}" for c in range(ord("A"), ord("F") + 1)]
)

ALLOWED_VERDICTS = {
    "SUPPORTED",
    "PARTIALLY_SUPPORTED",
    "CONTEXT_DEPENDENT",
    "CONTRADICTED",
    "EQUIVALENT_WITHIN_MARGIN",
    "INCONCLUSIVE",
    "NOT_IDENTIFIABLE",
    "MISSING_DATA",
}


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_all_33_study_summaries_exist_and_strict_json() -> None:
    _require(len(STUDY_IDS) == 33, f"Expected 33 study IDs, got {len(STUDY_IDS)}")
    for sid in STUDY_IDS:
        p = RES_DIR / sid / f"{sid}_summary.json"
        _require(p.exists(), f"Missing study summary: {p}")
        txt = p.read_text(encoding="utf-8")
        _require(
            not re.search(r'(?<!")\b(NaN|Infinity|-Infinity)\b(?!")', txt),
            f"Non-RFC8259 token found in {p}",
        )
        data = json.loads(txt)
        _require(data.get("study_id") == sid, f"study_id mismatch in {p}")
        _require(data.get("enter_sis") == "4.4", f"enter_sis mismatch in {p}")


def test_all_18_figures_exist_and_nonempty_png() -> None:
    fig_dir = RES_DIR / "figures"
    pngs = sorted(fig_dir.glob("Fig*.png"))
    _require(len(pngs) == 18, f"Expected 18 figures, found {len(pngs)}")
    for p in pngs:
        raw = p.read_bytes()
        _require(raw[:8] == b"\x89PNG\r\n\x1a\n", f"Invalid PNG header: {p}")
        _require(len(raw) > 10_000, f"Suspiciously small PNG ({len(raw)} bytes): {p}")


def test_required_top_level_ledgers_and_cardioledger_960_cells() -> None:
    required = [
        "PUBLIC_DATASET_MANIFEST_108J.json",
        "PRIOR_STUDY_INVENTORY_108J.tsv",
        "COHORT_OVERLAP_108J.tsv",
        "ASSAY_COVERAGE_108J.tsv",
        "SRL_EVIDENCE_LEDGER.json",
        "FOXRED2_EVIDENCE_LEDGER.json",
        "CARDIOLEDGER_48_TARGETS.tsv",
        "PARADOX_LEDGER_108J.tsv",
        "MISSINGNESS_LEDGER_108J.json",
        "FALSIFICATION_LEDGER_108J.json",
        "EXECUTION_WITNESS_108J.json",
        "108J_DEPENDENCY_GRAPH.graphml",
        "108J_MASTER_RESULTS.json",
        "SHA256_MANIFEST_108J.json",
    ]
    for fn in required:
        _require((RES_DIR / fn).exists(), f"Missing required artifact: {fn}")

    cl = pd.read_csv(RES_DIR / "CARDIOLEDGER_48_TARGETS.tsv", sep="\t")
    _require(cl.shape == (48, 20), f"CardioLedger must be 48x20, got {cl.shape}")


def test_falsification_ledger_36_hypotheses_and_verdict_taxonomy() -> None:
    fl = json.loads((RES_DIR / "FALSIFICATION_LEDGER_108J.json").read_text(encoding="utf-8"))
    hyps = fl.get("hypotheses", [])
    _require(len(hyps) == 36, f"Expected 36 hypotheses, got {len(hyps)}")
    seen = set()
    for h in hyps:
        hid = h["hypothesis_id"]
        _require(hid not in seen, f"Duplicate hypothesis ID: {hid}")
        seen.add(hid)
        _require(h["verdict"] in ALLOWED_VERDICTS, f"Invalid verdict {h['verdict']} for {hid}")


def test_governance_quarantines_and_bot_miss_invariants() -> None:
    master = json.loads((RES_DIR / "108J_MASTER_RESULTS.json").read_text(encoding="utf-8"))
    gov = master["governance"]
    _require(gov["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _require(gov["CONTROLLED_ACCESS_DATA"] is False, "CONTROLLED_ACCESS_DATA must be False")
    _require(gov["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _require(gov["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _require(gov["MISSING_AS_P_ONE"] is False, "MISSING_AS_P_ONE must be False")
    _require(gov["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")

    # GSE144413 excluded in 108JvO
    s_o = json.loads((RES_DIR / "108JvO" / "108JvO_summary.json").read_text(encoding="utf-8"))
    _require(s_o.get("gse144413_excluded_not_scd") is True, "GSE144413 must be excluded as non-SCD")

    # GSE157988 quarantined in 108JvX
    s_x = json.loads((RES_DIR / "108JvX" / "108JvX_summary.json").read_text(encoding="utf-8"))
    _require(
        s_x["nmn_skeletal_muscle_comparator"]["direct_cardiac_evidence"] is False,
        "GSE157988 must have direct_cardiac_evidence=False",
    )

    # Missingness ledger invariants
    ml = json.loads((RES_DIR / "MISSINGNESS_LEDGER_108J.json").read_text(encoding="utf-8"))
    _require(ml["n_entries"] >= 10, f"Expected >=10 bot_MISS entries, got {ml['n_entries']}")
    for e in ml["entries"]:
        _require(e["zero_imputed"] is False, "zero_imputed must be False")
        _require(e["p_one_imputed"] is False, "p_one_imputed must be False")
        _require(e["bar_increment"] == 0, "bar_increment must be 0")


def test_physionet_bidmc_benchmark_and_faers_true_ps() -> None:
    s_ae = json.loads((RES_DIR / "108JvAE" / "108JvAE_summary.json").read_text(encoding="utf-8"))
    _require(s_ae["n_participants"] == 12, f"Expected 12 BIDMC participants, got {s_ae['n_participants']}")
    _require(s_ae["n_pooled_30s_windows"] >= 100, "Expected >=100 pooled 30s windows")
    _require(s_ae["mean_ecg_ppg_plv"] > s_ae["mean_surrogate_null_plv"], "Observed PLV must exceed surrogate null")

    s_ad = json.loads((RES_DIR / "108JvAD" / "108JvAD_summary.json").read_text(encoding="utf-8"))
    _require(s_ad["total_faers_reports"] > 20_000_000, "FAERS total reports should exceed 20M")
    _require(len(s_ad["ici_myocarditis_signals"]) == 4, "Expected 4 ICI myocarditis signals")


def test_graphml_dag_and_sha256_manifest_integrity() -> None:
    tree = ET.parse(RES_DIR / "108J_DEPENDENCY_GRAPH.graphml")
    root = tree.getroot()
    ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
    nodes = root.findall(".//g:node", ns)
    _require(len(nodes) == 33, f"Expected 33 GraphML nodes, got {len(nodes)}")

    man = json.loads((RES_DIR / "SHA256_MANIFEST_108J.json").read_text(encoding="utf-8"))
    files = man["files"]
    _require(len(files) >= 60, f"Expected >=60 hashed artifacts, got {len(files)}")
    for rel, meta in files.items():
        p = RES_DIR / rel
        _require(p.exists(), f"Manifest file missing: {rel}")
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        _require(h == meta["sha256"], f"SHA-256 mismatch for {rel}")


def test_8_108j_portability_dual_manifest_and_cli() -> None:
    import ast

    src_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_108j"
    py_files = sorted(src_dir.glob("*.py"))
    if len(py_files) < 11:
        raise AssertionError(f"Expected >=11 suite_108j modules, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            if bad in txt:
                raise AssertionError(f"Forbidden path {bad!r} in {py.name}")
    nb_raw = (REPO_ROOT / "notebooks" / "Programme_108J_33Studies.ipynb").read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
        if bad in nb_raw:
            raise AssertionError(f"Forbidden path {bad!r} in 108J notebook")
    man = json.loads((RES_DIR / "SHA256_MANIFEST_108J.json").read_text(encoding="utf-8"))
    if man.get("schema") != "ENTER-SHA256-MANIFEST/2.0" or len(man.get("sha256", {})) != 84:
        raise AssertionError("Dual-schema SHA256_MANIFEST_108J.json verification failed")
    cli = REPO_ROOT / "studies" / "108J_run_suite.py"
    if not cli.is_file():
        raise AssertionError("Missing studies/108J_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))


def test_9_108j_grader_v242_and_drift52() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    if enter_conjectures.__version__ != "68.0.0":
        raise AssertionError(f"Expected repo v57.0.0, got {enter_conjectures.__version__}")
    if grader_version != "2.52.0":
        raise AssertionError(f"Expected grader v2.42.0, got {grader_version}")
    if "108J" not in enter_conjectures.__suites__ or len(enter_conjectures.__suites__) != 63:
        raise AssertionError("108J missing or suite count != 63")
    fg = json.loads((REPO_ROOT / "results" / "grader" / "finding_grades_all_1232_studies.json").read_text(encoding="utf-8"))
    findings = fg["findings"]
    if len(findings) != 1232:
        raise AssertionError(f"Expected 1232 graded studies, got {len(findings)}")
    s108j = [f for f in findings if f["suite"] == "108J"]
    if len(s108j) != 33:
        raise AssertionError(f"Expected 33 graded Suite 108J studies, got {len(s108j)}")
    drifts = json.loads((REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]
    if "DRIFT-52" not in {d["issue_id"] for d in drifts} or len(drifts) < 53:
        raise AssertionError("DRIFT-52 missing or drift count < 52")
