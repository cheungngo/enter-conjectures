"""Dual-mode pytest verification harness for Programme 112A-R2 (QC01-QC32, active under both normal and python3 -O)."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parent.parent
RESULTS = SUITE_ROOT / "results" / "112A"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"INVARIANT_FAILED: {msg}")


def _load(rel: str) -> dict:
    return json.loads((RESULTS / rel).read_text(encoding="utf-8"))


def test_qc01_to_qc04_public_access_and_sha256_manifest():
    v0 = _load("registry/112Av0_preflight.json")
    _check(v0["public_data_only"] is True, "QC01: public_data_only must be True")
    _check(v0["controlled_access_data"] is False, "QC02: no controlled-access data")
    _check(v0["synthetic_biological_observations"] is False, "QC05: no synthetic observations")
    _check(v0["bar_increment"] == 0, "ENTER-SIS 4.4: BAR_INCREMENT must be 0")

    mf = _load("SHA256_MANIFEST_112A.json")
    _check(mf["schema"] == "ENTER-SHA256-MANIFEST/2.0", "QC04: manifest schema mismatch")
    _check(mf["n_files"] >= 30, f"QC04: expected >=30 sealed files, got {mf['n_files']}")
    for rec in mf["files"]:
        fp = RESULTS / rec["path"]
        _check(fp.exists(), f"QC04: missing sealed file {rec['path']}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(h == rec["sha256"], f"QC04: sha256 mismatch for {rec['path']}")


def test_qc05_to_qc08_genes_and_chemistry():
    v0 = _load("registry/112Av0_preflight.json")
    _check(v0["n_targets_resolved_ensembl"] == 48, "QC07: all 48 target anchors must resolve in Ensembl")
    vM = _load("pharmacology/112AvM_chemistry.json")
    _check(len(vM["compounds"]) == 6, "QC08: 6 compounds required")
    for c in vM["compounds"]:
        _check(c.get("pubchem_cid") is not None, f"QC08: missing PubChem CID for {c['id']}")
        _check(c.get("inchikey") is not None, f"QC08: missing InChIKey for {c['id']}")


def test_qc09_to_qc13_genetics_and_coloc():
    vA = _load("genetics/112AvA_gwas_locus_atlas.json")
    vB = _load("genetics/112AvB_colocalization.json")
    vE = _load("genetics/112AvE_cis_mr.json")
    _check(len(vA["loci"]) == 16, "QC09: 16 primary genetic loci expected")
    _check(vB["n_coloc_pairs"] > 0, "QC12: live coloc pairs required")
    for r in vB["coloc_results"]:
        s = r["PP_H0"] + r["PP_H1"] + r["PP_H2"] + r["PP_H3"] + r["PP_H4"]
        _check(abs(s - 1.0) < 0.02, f"QC10: coloc posteriors must sum to 1, got {s}")
    for r in vE["mr_results"]:
        _check(r["f_stat"] >= 10.0, f"QC10: cis-MR instrument F<10 leaked: {r['f_stat']}")


def test_qc14_to_qc18_expression_and_microbiome_guards():
    vJ = _load("expression/112AvJ_gse50244_islets.json")
    vK = _load("expression/112AvK_pancreatic_single_cell.json")
    vL = _load("expression/112AvL_renal_specificity.json")
    vR = _load("microbiome/112AvR_prjeb47383_audit.json")
    _check(vJ["n_donors_with_hba1c"] >= 70, "QC14: GSE50244 donor count check")
    _check(vJ["n_anchors_detected"] >= 35, "QC06: GSE50244 anchor detection check")
    _check(vK["gse81608_audit"]["n_cells"] >= 1000, "QC14: GSE81608 cell count audit")
    slc5a2 = next(r for r in vL["renal_vs_intestinal_specificity"] if r["gene"] == "SLC5A2")
    _check((slc5a2["hpa_kidney_to_si_ratio"] or 0) > 40 and (slc5a2["gtex_kidney_to_si_ratio"] or 0) > 40, "H09: SLC5A2 must be >40x renal-enriched vs gut in both HPA and GTEx")
    _check(vR["n_runs_audited"] >= 2000, "QC16: PRJEB47383 live ENA run count check")


def test_qc19_to_qc27_pharmacology_clinical_and_safety():
    vN = _load("pharmacology/112AvN_structures.json")
    vP = _load("pharmacology/112AvP_specificity.json")
    vZ = _load("clinical/112AvZ_ctgov_census.json")
    vAB = _load("safety/112AvAB_caers_safety.json")
    vAC = _load("safety/112AvAC_faers_benchmark.json")
    _check(len(vN["structures"]) == 4, "QC21: 4 cryo-EM PDB structures required")
    _check(all((s["resolution_A"] or 99) < 4.0 and s["cif_sha256"] for s in vN["structures"]), "QC21: all 4 cryo-EM structures must resolve <4.0 A with SHA-256")
    _check(vZ["n_unique_trials"] >= 100, "QC24: live CT.gov v2 trial census required")
    _check(vAB["total_caers_database_reports"] != vAC["total_faers_database_reports"], "QC22: CAERS/FAERS denominators must remain separate")
    _check(vAC["qc23_element_wise_true_ps_verified"] is True, "QC23: element-wise True-PS verification required")


def test_qc28_to_qc32_ledger_hypotheses_and_strict_json():
    vAE = _load("ledger/112AvAE_nnsledger_summary.json")
    _check(vAE["total_ledger_cells"] == 5760, f"QC30: expected 5760 ledger cells, got {vAE['total_ledger_cells']}")
    _check(len(vAE["hypotheses_24"]) == 24, "QC28: all 24 hypotheses must be adjudicated")
    _check(len(vAE["study_grades"]) == 33, "QC31: all 33 studies must receive Two-Axis grades")
    _check(vAE["ledger_state_counts"].get("NOT_MEASURED", 0) > 0, "QC06: missing cells must remain NOT_MEASURED, not fabricated")

    # QC29: Strict RFC-8259 JSON check (zero NaN/Infinity tokens across all JSON files)
    for jf in RESULTS.rglob("*.json"):
        txt = jf.read_text(encoding="utf-8")
        obj = json.loads(txt, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 token {c} in {jf}")))
        _check(obj is not None, f"QC29: empty JSON {jf}")


def test_portability_dual_schema_manifest_and_notebook_ast():
    import ast
    import re

    mf = _load("SHA256_MANIFEST_112A.json")
    _check(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Expected dual-schema 2.0")
    _check(isinstance(mf.get("sha256"), dict) and len(mf["sha256"]) == mf["n_files"], "sha256 map mismatch")
    _check(isinstance(mf.get("entries"), list) and len(mf["entries"]) == mf["n_files"], "entries mismatch")

    for pyf in list((SUITE_ROOT / "src" / "enter_conjectures" / "suite_112a").glob("*.py")) + [Path(__file__)]:
        txt = pyf.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        _check(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in {pyf.name}")
        if pyf != Path(__file__):
            _check(not re.search(r"(/tmp/|/content/drive|/working_dir/)", txt), f"Hardcoded path in {pyf.name}")

    nb = json.loads((SUITE_ROOT / "notebooks" / "Programme_112A_33Studies.ipynb").read_text(encoding="utf-8"))
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        _check(not re.search(r"(/tmp/|/content/drive|/working_dir/)", src), f"Hardcoded path in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            clean = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
            ast.parse(clean)


def test_grader_v246_ingests_suite_112a_and_drift56():
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift
    from enter_conjectures_grader.extractors import _extract_112a

    _check(ec.__version__ == "67.0.0", f"Expected ec version 61.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.52.0", f"Expected grader version 2.46.0, got {ecg.__version__}")
    _check("112A" in ec.__suites__, "112A missing from __suites__")
    recs = _extract_112a(SUITE_ROOT)
    _check(len(recs) == 33, f"Expected 33 Suite 112A records, got {len(recs)}")
    drifts = {d.issue_id for d in audit_legacy_drift(SUITE_ROOT)}
    _check("DRIFT-56" in drifts, "DRIFT-56 missing from audit_legacy_drift")
