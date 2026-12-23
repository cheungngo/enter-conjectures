"""Dual-mode pytest suite for Programme 112B-R3 (passes under both `pytest` and `python3 -O -m pytest`)."""
from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "112B"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_112b"
sys.path.insert(0, str(REPO_ROOT / "src"))

from enter_conjectures.suite_112b.common import sha256_file


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_01_governance_contract_and_acquisition():
    d = json.loads((RESULTS_DIR / "acquisition" / "112Bv0_contract_and_acquisition.json").read_text(encoding="utf-8"))
    c = d["contract"]
    _check(c["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(c["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _check(c["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(c["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")
    _check(d["n_compounds"] == 7, "Expected 7 primary compounds")
    _check(d["n_anchors_verified"] == 60, "Expected 60/60 Ensembl GRCh38 anchors verified")


def test_02_strict_rfc8259_json_all_results():
    json_files = list(RESULTS_DIR.rglob("*.json"))
    _check(len(json_files) >= 15, f"Expected >=15 JSON outputs, got {len(json_files)}")
    for jf in json_files:
        txt = jf.read_text(encoding="utf-8")
        _check("NaN" not in txt and "Infinity" not in txt, f"Non-RFC8259 token in {jf.name}")
        json.loads(txt)


def test_03_track1_enter_coloc_and_enter_mr_live():
    d = json.loads((RESULTS_DIR / "genetics" / "112BvA_H05_remediation.json").read_text(encoding="utf-8"))
    _check(d["n_loci_with_live_eqtl_catalogue"] >= 9, f"Expected >=9 live GTEx v8 eQTL loci, got {d['n_loci_with_live_eqtl_catalogue']}")
    _check(d["m02_mean_glycemic"] > d["m01_mean_glycemic"], "M02 glycemic mean should exceed M01")
    _check(d["m05_mean_glycemic"] > d["m01_mean_glycemic"], "M05 glycemic mean should exceed M01")
    c = json.loads((RESULTS_DIR / "genetics" / "112BvC_lipid_pleiotropy.json").read_text(encoding="utf-8"))
    _check(c["verdict_H27"] == "REFUTED", "H27 TAS1R lipid pleiotropy should be REFUTED")
    _check(c["tas1r_gwas_catalog_lipid_hits"] == 0, "Expected 0 TAS1R lipid GWAS hits")


def test_04_track1_cgr_v2_tissue_covariance_and_lodo():
    d = json.loads((RESULTS_DIR / "genetics" / "112BvD_pathway_enrichment.json").read_text(encoding="utf-8"))
    _check(d["n_empirical_permutations"] == 10000, "Expected 10,000 permutations")
    _check(d["cgr_v2_tissue_covariance_check"]["status"] == "PUBLIC_VERIFIED", "CGR-v2 tissue covariance check must be PUBLIC_VERIFIED")
    _check(d["mitocarta3_pathways_verified"] == 149, "Expected 149 Broad MitoCarta 3.0 pathways")


def test_05_track2_single_cell_and_full_gse50244_cr2():
    e = json.loads((RESULTS_DIR / "single_cell" / "112BvE_kidney_atlas.json").read_text(encoding="utf-8"))
    _check(e["verdict_H29"] == "SUPPORTED", "H29 must be SUPPORTED")
    _check(e["enrichment_fold_pt_renal_vs_sweet"] > 100.0, "PT renal vs sweet enrichment must exceed 100x")
    f = json.loads((RESULTS_DIR / "single_cell" / "112BvF_enteroendocrine_atlas.json").read_text(encoding="utf-8"))
    _check(f["verdict_H30"] == "SUPPORTED", "H30 must be SUPPORTED")
    h = json.loads((RESULTS_DIR / "single_cell" / "112BvH_sex_stratified.json").read_text(encoding="utf-8"))
    _check(h["gse50244_complete_sex_hba1c_donors"] >= 70, f"R3 must fix R2 n=9 bug; got n={h['gse50244_complete_sex_hba1c_donors']}")
    _check("CR2" in h["model_specification"], "112BvH must use enter_cell CR2 clustered OLS")


def test_06_track3_9structure_cryo_em_23atom_sucralose():
    d = json.loads((RESULTS_DIR / "structure" / "112BvI_structural_pocket_atlas.json").read_text(encoding="utf-8"))
    _check(len(d["structures"]) == 9, f"Expected 9 cryo-EM structures, got {len(d['structures'])}")
    by_pdb = {s["pdb_id"]: s for s in d["structures"]}
    _check(by_pdb["9NOV"]["resolved_ligand_atoms"] == 23, "9NOV sucralose must have all 23 heavy atoms (RRJ+RRY)")
    _check(by_pdb["9UTC"]["resolved_ligand_atoms"] == 23, "9UTC sucralose must have all 23 heavy atoms (RRJ+RRY)")
    _check(d["mann_whitney_tas1r_gt_sglt_polar_p"] < 0.05, "TAS1R vs SGLT pocket polarity divergence must be p<0.05")
    _check(d["verdict_H34"] == "SUPPORTED", "H34 must be SUPPORTED")


def test_07_track3_evolution_compara():
    j = json.loads((RESULTS_DIR / "evolution" / "112BvJ_comparative_evolution.json").read_text(encoding="utf-8"))
    _check(j["verdict_H35"] == "SUPPORTED", "H35 must be SUPPORTED")
    _check(j["tas1r2_vs_slc5a2_carnivore_retention"]["TAS1R2_carnivores_present"] == 3, "Expected TAS1R2 in 3/8 obligate carnivores")
    _check(j["tas1r2_vs_slc5a2_carnivore_retention"]["SLC5A2_carnivores_present"] == 7, "Expected SLC5A2 in 7/8 obligate carnivores")


def test_08_track4_tox21_coverage_gap_and_paired_hcc():
    l = json.loads((RESULTS_DIR / "toxicology" / "112BvL_toxicology_audit.json").read_text(encoding="utf-8"))
    _check(l["verdict_H37"] == "SUPPORTED", "H37 must be SUPPORTED")
    s6a = next(c for c in l["compounds"] if c["compound"] == "Sucralose-6-acetate")
    _check(s6a["coverage_status"] == "NOT_TESTED_COVERAGE_GAP", "Sucralose-6-acetate must be NOT_TESTED_COVERAGE_GAP")
    _check(s6a["active_rate_pct"] is None, "MISSING_AS_ZERO=False: Sucralose-6-acetate active_rate_pct must be None")
    m = json.loads((RESULTS_DIR / "oncology" / "112BvM_hcc_oncology_context.json").read_text(encoding="utf-8"))
    _check(m["gse76427_hcc_cohort"]["n_matched_pairs"] == 52, "Expected 52 matched HCC-adjacent donor pairs")
    _check(m["n_modules_altered_beyond_hepatocyte_diff_fdr_0_05"] >= 3, "Expected >=3 HCC modules altered beyond hepatocyte diff")
    _check("NOT_IDENTIFIABLE_FROM_TCGA" in m["iarc_group_2b_firewall"], "IARC 2B firewall must be explicit")


def test_09_track4_faers_identifiability_firewall():
    n = json.loads((RESULTS_DIR / "pharmacovigilance" / "112BvN_pharmacovigilance_audit.json").read_text(encoding="utf-8"))
    _check(n["verdict_H39"] == "REFUTED", "H39 must be REFUTED")
    _check(n["total_explicit_sglt2_glp1_sweetener_coreports"] < 50, "Explicit co-reports must be <50")
    _check(n["stage4_caers_food_events"]["total_caers_reports"] > 100000, "CAERS denominator must be verified")


def test_10_nnsledger_v3_and_12_figures():
    lpath = RESULTS_DIR / "ledger" / "112BvO_NNSLedger_v3_0.json.gz"
    _check(lpath.exists(), "NNSLedger v3.0 gz missing")
    with gzip.open(lpath, "rt", encoding="utf-8") as f:
        led = json.load(f)
    _check(led["dimensions"]["total_slots"] == 11760, "Expected 11,760 ledger slots")
    _check(len(led["paradox_atlas_prx01_prx10"]) == 10, "Expected 10 resolved paradoxes PRX-01..PRX-10")
    pngs = list((RESULTS_DIR / "figures").glob("Fig*.png"))
    svgs = list((RESULTS_DIR / "figures").glob("Fig*.svg"))
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}/{len(svgs)}")


def test_11_portability_no_hardcoded_container_paths():
    for py in SRC_DIR.glob("*.py"):
        txt = py.read_text(encoding="utf-8")
        _check("/working_dir/" not in txt, f"Hardcoded container path found in {py.name}")


def test_12_sha256_manifest_seal_integrity():
    mpath = RESULTS_DIR / "SHA256_MANIFEST_112B_R3.json"
    m = json.loads(mpath.read_text(encoding="utf-8"))
    _check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Expected ENTER-SHA256-MANIFEST/2.0")
    _check(m["total_files"] >= 40, f"Expected >=40 sealed files, got {m['total_files']}")
    for rel, meta in m["files"].items():
        fp = RESULTS_DIR / rel
        _check(fp.exists(), f"Sealed file missing: {rel}")
        _check(sha256_file(fp) == meta["sha256"], f"SHA256 mismatch: {rel}")


def test_13_notebook_ast_dual_manifest_and_grader_v250():
    import ast
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.extractors import _extract_112b
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(ec.__version__ == "76.0.0", f"Expected v65.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.60.0", f"Expected grader v2.50.0, got {ecg.__version__}")
    _check("112B" in ec.__suites__, "112B missing from __suites__")

    nb = json.loads((REPO_ROOT / "notebooks" / "Programme_112B_17Studies.ipynb").read_text(encoding="utf-8"))
    for i, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") == "code":
            s = "".join(cell.get("source", []))
            tree = ast.parse(s)
            _check(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in notebook cell {i}")

    mf = json.loads((RESULTS_DIR / "SHA256_MANIFEST_112B_R3.json").read_text(encoding="utf-8"))
    _check(mf.get("n_files") == 43 and len(mf.get("sha256", {})) == 43, "Dual-schema count mismatch")

    recs = _extract_112b(REPO_ROOT)
    _check(len(recs) == 17, f"Expected 17 Suite 112B-R3 records, got {len(recs)}")
    drifts = {d.issue_id for d in audit_legacy_drift(REPO_ROOT)}
    _check("DRIFT-60" in drifts, "DRIFT-60 missing from audit_legacy_drift")
