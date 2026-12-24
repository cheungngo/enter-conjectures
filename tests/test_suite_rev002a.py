"""Dual-mode (normal and python3 -O) verification suite for Suite REV002A (REV002A-R1, v1.0.0).

Tests Open-Access Immunometabolic Biotype Genomics & Multi-Omics Atlas
(Lin, Liou, Chen et al., JPSYCHIATRRES-D-26-04027) under ENTER-SIS 4.4 + ENTER-KIS 1.1.
Zero bare `assert` statements so every check executes identically under `python3 -O`.
"""

from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "REV002A"
STUDIES_DIR = RESULTS_DIR / "studies"
PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_rev002a"
STUDY_IDS = (
    "REV002Av0", "REV002AvA", "REV002AvB", "REV002AvC", "REV002AvD",
    "REV002AvE", "REV002AvF", "REV002AvG", "REV002AvH",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_01_suite_rev002a_registered_and_versions() -> None:
    import enter_conjectures
    from enter_conjectures import suite_rev002a
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "92.0.0", f"Expected repo v91.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.76.0", f"Expected grader v2.70.0, got {grader_version}")
    _check("REV002A" in enter_conjectures.__suites__, "REV002A missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 83, f"Expected 77 suites, got {len(enter_conjectures.__suites__)}")
    _check(suite_rev002a.SUITE_ID == "REV002A", "Unexpected SUITE_ID")
    _check(suite_rev002a.STUDY_IDS == STUDY_IDS, "Unexpected STUDY_IDS tuple")


def test_02_dual_schema_sha256_manifest_integrity() -> None:
    for mname in ("SHA256_MANIFEST_REV002A.json", "sha256_manifest.json"):
        mp = RESULTS_DIR / mname
        _check(mp.is_file(), f"Missing manifest {mname}")
        m = json.loads(mp.read_text(encoding="utf-8"))
        _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Bad schema in {mname}")
        _check(len(m.get("files", [])) == 42, f"Expected 42 sealed files in {mname}, got {len(m.get('files', []))}")
        for entry in m["files"]:
            fp = RESULTS_DIR / entry["path"]
            _check(fp.is_file(), f"Missing sealed file {entry['path']}")
            digest = hashlib.sha256(fp.read_bytes()).hexdigest()
            _check(digest == entry["sha256"], f"SHA-256 mismatch for {entry['path']}")
            _check(digest == m["checksums"].get(entry["path"]), f"checksums mismatch for {entry['path']}")


def test_03_all_9_study_jsons_strict_rfc8259_and_verdicts() -> None:
    verdicts = {}
    bm_total = 0
    for sid in STUDY_IDS:
        sp = STUDIES_DIR / f"{sid}.json"
        _check(sp.is_file(), f"Missing study JSON {sid}")
        raw = sp.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC-8259 token in {sid}")
        d = json.loads(raw)
        json.dumps(d, allow_nan=False)
        verdicts[sid] = d.get("verdict")
        if sid != "REV002AvH":
            bm_total += int(d.get("bot_miss_count", 0))
    _check(sum(1 for v in verdicts.values() if v == "SUPPORTED") == 7, f"Expected 7 SUPPORTED, got {verdicts}")
    _check(sum(1 for v in verdicts.values() if v == "PARTIAL") == 2, f"Expected 2 PARTIAL, got {verdicts}")
    _check(bm_total == 24, f"Expected 24 total bot_MISS tokens, got {bm_total}")


def test_04_rev002av0_vA_vB_backbone_nhanes_and_gtex() -> None:
    v0 = json.loads((STUDIES_DIR / "REV002Av0.json").read_text(encoding="utf-8"))["master_record"]
    vA = json.loads((STUDIES_DIR / "REV002AvA.json").read_text(encoding="utf-8"))["master_record"]
    vB = json.loads((STUDIES_DIR / "REV002AvB.json").read_text(encoding="utf-8"))["master_record"]
    _check(int(v0["n_mapped_grch38"]) == 96, "Expected 96/96 GRCh38 genes mapped")
    _check(int(v0["n_mitocarta_oxphos"]) == 169, "Expected 169 MitoCarta 3.0 OXPHOS genes")
    _check(int(vA["nhanes_2017_2020_depressed_n"]) == 692, "Expected N=692 NHANES 2017-2020 depressed cohort")
    _check(int(vB["gavish_donoho_effective_rank"]) == 6, "Expected GD effective rank 6")


def test_05_rev002avC_vD_vE_coloc_blood_and_brain() -> None:
    vC = json.loads((STUDIES_DIR / "REV002AvC.json").read_text(encoding="utf-8"))["master_record"]
    vD = json.loads((STUDIES_DIR / "REV002AvD.json").read_text(encoding="utf-8"))["master_record"]
    vE = json.loads((STUDIES_DIR / "REV002AvE.json").read_text(encoding="utf-8"))["master_record"]
    _check(int(vC["n_pairs_pph4_ge_080"]) == 30, "Expected 30/33 cross-tissue coloc pairs PP.H4 >= 0.80")
    _check(int(vD["gse98793_mdd_n"]) == 128, "Expected N=128 GSE98793 MDD blood cohort")
    _check(int(vE["n_sig_modules_p005"]) == 5, "Expected 5/8 significant CGR-v2/OXPHOS modules in GSE53987")


def test_06_rev002avF_vG_vH_faers_cismr_and_kg() -> None:
    vF = json.loads((STUDIES_DIR / "REV002AvF.json").read_text(encoding="utf-8"))["master_record"]
    vG = json.loads((STUDIES_DIR / "REV002AvG.json").read_text(encoding="utf-8"))["master_record"]
    vH = json.loads((STUDIES_DIR / "REV002AvH.json").read_text(encoding="utf-8"))["master_record"]
    _check(int(vF["faers_drugs_audited"]) == 12, "Expected 12 FAERS drugs audited")
    _check(int(vF["opentargets_clinical_precedence_n"]) == 10, "Expected 10/17 Open Targets clinical precedence")
    _check(int(vG["n_mr_tests_completed"]) == 30, "Expected 30 cis-MR tests in Shorter 2025")
    _check(int(vG["n_eomdd_nominal_hits"]) == 0, "Expected 0/15 EO-MDD hits")
    _check(int(vG["n_lomdd_nominal_hits"]) == 2, "Expected 2 LO-MDD hits (IRS1, IL6ST)")
    _check(int(vH["kg_nodes"]) == 22 and int(vH["kg_edges"]) == 21, "Expected 22-node / 21-edge KG")


def test_07_bot_miss_ledger_and_claims_jsonl() -> None:
    bm = json.loads((RESULTS_DIR / "REV002A_bot_miss_ledger.json").read_text(encoding="utf-8"))
    _check(int(bm["count"]) == 24 and len(bm["tokens"]) == 24, "Expected 24 typed bot_MISS tokens")
    claims = [json.loads(l) for l in (RESULTS_DIR / "REV002A_claims.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    _check(len(claims) == 8, f"Expected 8 atomic claims, got {len(claims)}")
    kg = RESULTS_DIR / "REV002A_KG.graphml"
    _check(kg.is_file() and kg.stat().st_size > 1000, "Missing or empty REV002A_KG.graphml")


def test_08_hardened_package_portability_and_zero_bare_asserts() -> None:
    forbidden = ("/tmp/", "/content/", "/working_dir/", "drive/MyDrive")
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_rev002a, got {len(py_files)}")
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src)
        n_asserts = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_asserts == 0, f"Bare assert found in {pf.name}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path literal {tok!r} in {pf.name}")


def test_09_notebook_docs_and_cli_verifier() -> None:
    nb_p = REPO_ROOT / "notebooks" / "Programme_REV002A_9Studies.ipynb"
    ms_p = REPO_ROOT / "docs" / "Suite_REV002A_Master_Summary.md"
    au_p = REPO_ROOT / "docs" / "AUDIT_REV002A_v86.md"
    cli_p = REPO_ROOT / "studies" / "REV002A_run_suite.py"
    for p in (nb_p, ms_p, au_p, cli_p):
        _check(p.is_file(), f"Missing required artifact {p.name}")
    ms_txt = ms_p.read_text(encoding="utf-8")
    _check("www.google.com/search?q=" not in ms_txt, "Google search redirect URL found in Suite_REV002A_Master_Summary.md")
    nb_txt = nb_p.read_text(encoding="utf-8")
    for tok in ("/tmp/", "/content/", "/working_dir/", "drive/MyDrive"):
        _check(tok not in nb_txt, f"Forbidden path {tok!r} in Programme_REV002A_9Studies.ipynb")


def test_10_grader_v270_and_drift80_present() -> None:
    import pandas as pd

    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_1737.csv")
    r2 = df_s[df_s["suite"] == "REV002A"]
    _check(len(r2) == 9, f"Expected 9 REV002A rows in grader output, got {len(r2)}")
    drift = json.loads((REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))
    items = drift["issues"] if isinstance(drift, dict) else drift
    ids = {d["issue_id"] for d in items}
    _check("DRIFT-80" in ids, "DRIFT-80 missing from legacy_drift_audit.json")
    _check(len(items) == 86, f"Expected 80 drift records, got {len(items)}")
