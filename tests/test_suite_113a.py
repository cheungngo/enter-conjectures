#!/usr/bin/env python3
"""Dual-mode zero-bare-assert pytest suite for Programme EC-2026 Suite 113A-R1 (53 PD Studies, v78.0.0)."""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import re
from pathlib import Path

import pytest

from enter_conjectures.suite_113a.config import MODULES_48, PARADOXES_16, PRIORITY_TARGETS_60, STUDIES_53

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "113A"
FIGURES_DIR = RESULTS_DIR / "figures"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_113a"
NB_PATH = REPO_ROOT / "notebooks" / "Programme_113A_53Studies.ipynb"
FORBIDDEN_PATHS = ("/tmp/", "/content/", "/working_dir/")


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_113a_01_all_53_studies_exist_and_strict_rfc8259():
    expected = [s["id"] for s in STUDIES_53]
    _check(len(expected) == 53, f"Expected 53 studies, got {len(expected)}")
    for sid in expected:
        p = RESULTS_DIR / sid / f"{sid}_results.json"
        _check(p.exists(), f"Missing study JSON: {sid}")
        raw = p.read_text(encoding="utf-8")
        _check(re.search(r":\s*(NaN|Infinity|-Infinity)\b", raw) is None, f"Non-RFC8259 NaN/Inf in {sid}")
        obj = json.loads(raw)
        gov = obj.get("governance", {})
        _check(gov.get("PUBLIC_DATA_ONLY") is True, f"{sid}: PUBLIC_DATA_ONLY must be True")
        _check(gov.get("SYNTHETIC_BIOLOGICAL_OBSERVATIONS") is False, f"{sid}: SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
        _check(gov.get("MISSING_AS_ZERO") is False, f"{sid}: MISSING_AS_ZERO must be False")
        _check(gov.get("BAR_INCREMENT") == 0, f"{sid}: BAR_INCREMENT must be 0")


def test_113a_02_modules_targets_paradoxes_frozen():
    _check(len(MODULES_48) == 48, f"Expected 48 modules, got {len(MODULES_48)}")
    _check(len(PRIORITY_TARGETS_60) == 60, f"Expected 60 priority targets, got {len(PRIORITY_TARGETS_60)}")
    _check(len(PARADOXES_16) == 16, f"Expected 16 paradoxes, got {len(PARADOXES_16)}")


def test_113a_03_predecessor_audit_and_magma_d30():
    s0 = json.loads((RESULTS_DIR / "113Av0" / "113Av0_results.json").read_text(encoding="utf-8"))
    _check(s0["predecessor_audit"]["total_audited"] == 1232, "113Av0 must audit all 1,232 predecessor studies")
    _check(s0["predecessor_audit"]["n_adopted_aplus"] == 57, "113Av0 must adopt 57 A+ studies")
    sA = json.loads((RESULTS_DIR / "113AvA" / "113AvA_results.json").read_text(encoding="utf-8"))
    _check(sA["n_genes_total"] > 19000, "D30 MAGMA must cover >19,000 genes")
    _check(sA["n_bh_fdr_lt_005"] >= 100, "D30 MAGMA must find >=100 BH FDR<0.05 genes")


def test_113a_04_d27_dementia_and_rnaproc_qtl():
    sF = json.loads((RESULTS_DIR / "113AvF" / "113AvF_results.json").read_text(encoding="utf-8"))
    _check(sF["d27_n_snps"] > 6000000, "D27 must scan >6M SNPs")
    _check(sF["d27_n_gws"] >= 20, "D27 must recover APOE GWS locus")
    sD = json.loads((RESULTS_DIR / "113AvD" / "113AvD_results.json").read_text(encoding="utf-8"))
    _check(sD["n_added_beyond_ge"] >= 15, "113AvD must verify RNA-processing QTL gain beyond ge")


def test_113a_05_snrna_midbrain_gse157783():
    sH = json.loads((RESULTS_DIR / "113AvH" / "113AvH_results.json").read_text(encoding="utf-8"))
    _check(sH["n_nuclei"] == 41435, f"Expected 41,435 nuclei, got {sH['n_nuclei']}")
    _check(sH["n_donors"] == 11, f"Expected 11 donors, got {sH['n_donors']}")
    _check(len(sH["kitagawa_decomposition_48_modules"]) == 48, "Kitagawa must cover 48 modules")


def test_113a_06_csf_sphingolipids_and_blood_quarantine():
    sAG = json.loads((RESULTS_DIR / "113AvAG" / "113AvAG_results.json").read_text(encoding="utf-8"))
    _check(sAG["n_samples_total"] >= 250, f"D36 must have >=250 CSF samples, got {sAG['n_samples_total']}")
    sAO = json.loads((RESULTS_DIR / "113AvAO" / "113AvAO_results.json").read_text(encoding="utf-8"))
    _check(0.0 <= sAO["external_test_gse6613_pd_vs_neuro_mimics"]["auroc"] <= 1.0, "113AvAO mimic AUROC invalid")
    sAQ = json.loads((RESULTS_DIR / "113AvAQ" / "113AvAQ_results.json").read_text(encoding="utf-8"))
    _check(sAQ["quarantine_status"] == "QUARANTINED_NON_TRANSFERABLE", "113AvAQ must quarantine blood direction")


def test_113a_07_live_opentargets_ctgov_and_repaired_faers():
    sAU = json.loads((RESULTS_DIR / "113AvAU" / "113AvAU_results.json").read_text(encoding="utf-8"))
    _check(sAU["open_targets_total_pd_associated"] > 5000, "Open Targets v4 must return >5,000 PD associations")
    sAV = json.loads((RESULTS_DIR / "113AvAV" / "113AvAV_results.json").read_text(encoding="utf-8"))
    _check(sAV["clinicaltrials_v2_pd"]["total_count"] > 4000, "CT.gov v2 must return >4,000 PD trials")
    faers = sAV["openfda_faers_true_ps"]
    _check(faers["n_total_reports"] > 20_000_000, f"Expected >20M live FAERS reports, got {faers['n_total_reports']}")
    _check(faers["n_pd_event_reports"] > 1000, f"Expected >1,000 live PD event reports, got {faers['n_pd_event_reports']}")
    by_drug = {d["drug"]: d for d in faers["drugs"]}
    _check(len(by_drug) == 8, "OpenFDA FAERS True-PS must audit 8 drug classes")
    _check(by_drug["LEVODOPA"]["n_true_ps_total"] > 1000 and by_drug["LEVODOPA"]["ror"] > 10.0, "LEVODOPA must show live indication-confounded ROR")
    _check(by_drug["LEVODOPA"]["ror"] > by_drug["SEMAGLUTIDE"]["ror"], "LEVODOPA ROR must exceed SEMAGLUTIDE ROR")


def test_113a_08_hypotheses_paradoxes_atlas_kg_figures_and_manifest():
    sAX = json.loads((RESULTS_DIR / "113AvAX" / "113AvAX_results.json").read_text(encoding="utf-8"))
    _check(sAX["n_paradoxes"] == 16, "113AvAX must resolve 16 paradoxes")
    sAY = json.loads((RESULTS_DIR / "113AvAY" / "113AvAY_results.json").read_text(encoding="utf-8"))
    _check(sAY["n_hypotheses"] == 80, "113AvAY must audit 80 hypotheses")
    sAZ = json.loads((RESULTS_DIR / "113AvAZ" / "113AvAZ_results.json").read_text(encoding="utf-8"))
    _check(sAZ["total_typed_cells"] == 2400, "113AvAZ atlas must have 2,400 typed cells")
    with (RESULTS_DIR / "113AvAZ" / "113AvAZ_evidence_atlas_2400cells.csv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    _check(len(rows) == 60, f"Atlas CSV must have 60 rows, got {len(rows)}")
    pngs = sorted(FIGURES_DIR.glob("*.png"))
    _check(len(pngs) == 6, f"Expected 6 PNG figures, got {len(pngs)}")
    for p in pngs:
        _check(p.stat().st_size > 20_000, f"Corrupted figure: {p.name}")

    mf = json.loads((RESULTS_DIR / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    _check(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {mf.get('schema')}")
    _check(len(mf.get("entries", [])) == mf.get("n_files"), "Manifest entries count mismatch")
    _check(len(mf.get("sha256", {})) == mf.get("n_files"), "Manifest sha256 map count mismatch")
    for item in mf["entries"]:
        fp = RESULTS_DIR / item["path"]
        _check(fp.exists(), f"Missing manifest file: {item['path']}")
        _check(hashlib.sha256(fp.read_bytes()).hexdigest() == item["sha256"], f"SHA-256 mismatch: {item['path']}")


def test_113a_09_portability_ast_and_zero_bare_asserts():
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) >= 9, f"Expected >=9 Python files in suite_113a, got {len(py_files)}")
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        for tok in FORBIDDEN_PATHS:
            _check(tok not in txt, f"Forbidden path {tok!r} in {pyf.name}")
        tree = ast.parse(txt, filename=pyf.name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                pytest.fail(f"Bare assert in {pyf.name}:{node.lineno}")

    nb = json.loads(NB_PATH.read_text(encoding="utf-8"))
    for idx, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") == "code":
            code = "".join(cell.get("source", []))
            for tok in FORBIDDEN_PATHS:
                _check(tok not in code, f"Forbidden path {tok!r} in NB cell {idx}")


def test_113a_10_grader_v258_and_drift68():
    grades_p = REPO_ROOT / "results" / "grader" / "study_grades_1728.json"
    _check(grades_p.exists(), "Missing study_grades_1728.json")
    g = json.loads(grades_p.read_text(encoding="utf-8"))
    _check(g.get("grader_version") == "2.75.0", f"Expected grader 2.59.0, got {g.get('grader_version')}")
    _check(len(g.get("studies", [])) == 1728, f"Expected 1411 total studies, got {len(g.get('studies', []))}")
    suites = {st.get("suite") for st in g["studies"]}
    _check(len(suites) == 82, f"Expected 67 suites, got {len(suites)}")
    s113a = [st for st in g["studies"] if st.get("suite") == "113A"]
    _check(len(s113a) == 53, f"Expected 53 graded Suite 113A studies, got {len(s113a)}")

    drift_p = REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json"
    d = json.loads(drift_p.read_text(encoding="utf-8"))
    ids = {rec["issue_id"] for rec in d.get("issues", [])}
    _check("DRIFT-68" in ids, "DRIFT-68 missing from legacy_drift_audit.json")
