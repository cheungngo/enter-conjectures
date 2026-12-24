"""Dual-mode verification suite for Programme 112C-R1 (33 studies: 112Cv0 + 112CvA-112CvAF).

Strictly avoids bare `assert` statements so `python3 -O -m pytest -q` executes every check.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import pathlib

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
BASE_DIR = REPO_ROOT
RESULTS_DIR = REPO_ROOT / "results" / "112C"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _walk_no_nan_inf(obj, path: str = "$") -> None:
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise AssertionError(f"Non-RFC8259 float ({obj}) at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _walk_no_nan_inf(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            _walk_no_nan_inf(v, f"{path}[{idx}]")


def test_01_governance_and_crosswalk():
    gov = json.loads((RESULTS_DIR / "manifests/112Cv0_governance_summary.json").read_text(encoding="utf-8"))
    contract = gov["contract"]
    _check(contract["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(contract["CONTROLLED_ACCESS_DATA"] is False, "CONTROLLED_ACCESS_DATA must be False")
    _check(contract["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _check(contract["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(gov["crosswalk"]["total_audited"] == 834, f"Expected 834 audited IDs, got {gov['crosswalk']['total_audited']}")
    _check(gov["crosswalk"]["not_reviewed_count"] == 0, "not_reviewed_count must be 0")
    _check(gov["n_compounds_verified"] == 11, "Expected 11 PubChem-verified compounds")
    _check(gov["n_anchors_verified"] == 120, "Expected 120 Ensembl GRCh38-verified anchors")
    _check(gov["n_predecessor_discrepancies"] == 11, "Expected 11 predecessor discrepancies logged")
    _check(len(gov["enter_genomics"]) == 9, "Expected 9 enter-genomics packages wired")


def test_02_strict_rfc8259_json_everywhere():
    json_files = sorted(RESULTS_DIR.rglob("*.json"))
    _check(len(json_files) >= 30, f"Expected >=30 JSON result files, found {len(json_files)}")
    for fp in json_files:
        raw = fp.read_text(encoding="utf-8")
        data = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(AssertionError(f"Invalid JSON constant {c} in {fp}")))
        _walk_no_nan_inf(data, str(fp.relative_to(RESULTS_DIR)))


def test_03_live_exposure_and_neurogenomics():
    a = json.loads((RESULTS_DIR / "exposure/112CvA_aspartame_amygdala.json").read_text(encoding="utf-8"))
    _check(a["n_genes_total"] == 24982, "Expected 24,982 genes in GSE210561")
    _check(a["exact_perm_allocations"] == 70, "Expected 70 exact allocations for 4v4")
    _check(a["n_nominal_p_lt_0_05"] == 974, "Expected 974 nominal DE genes in GSE210561")
    _check(a["n_fdr_q_lt_0_05"] == 0, "Expected 0 FDR<0.05 genes in GSE210561")

    b = json.loads((RESULTS_DIR / "exposure/112CvB_hypothalamus_aspartame.json").read_text(encoding="utf-8"))
    _check(b["n_samples"] == 12 and b["n_probes"] == 29149, "Unexpected GSE100325 dimensions")
    _check(b["n_interaction_p_lt_0_05"] == 4395, "Expected 4,395 Asp*NMDA interaction probes")

    c = json.loads((RESULTS_DIR / "exposure/112CvC_adrenal_hpa_divergence.json").read_text(encoding="utf-8"))
    _check(c["shared_probes_hyp_vs_adr"] == 26195, "Expected 26,195 shared probes")
    _check(c["spearman_rho_hyp_vs_adr"] < 0, "Expected negative central vs peripheral correlation")

    f = json.loads((RESULTS_DIR / "neurogenomics/112CvF_drosophila_descriptive.json").read_text(encoding="utf-8"))
    _check(f["inferential_p_values_computed"] is False, "GSE73179 (n=1v1) must never compute inferential p-values")
    _check(f["verdict_H46"] == "UNDERPOWERED", "H46 must be UNDERPOWERED")


def test_04_islets_gut_and_genetics_reconciliation():
    k = json.loads((RESULTS_DIR / "islets/112CvK_islet_133donor_replication.json").read_text(encoding="utf-8"))
    _check(k["gse164416_audit"]["n_samples"] == 133, "Expected 133 samples in GSE164416")
    _check(k["t3cd_excluded_from_primary_t2d"] is True, "T3cD must be strictly separated from primary T2D")

    s = json.loads((RESULTS_DIR / "genetics/112CvS_ld_bystander_audit.json").read_text(encoding="utf-8"))
    _check(s["intergenic_distance_bp"] == 4181, f"Expected 4,181 bp gap, got {s['intergenic_distance_bp']}")
    _check(s["verdict_H59"] == "SUPPORTED", "H59 must be SUPPORTED")

    u = json.loads((RESULTS_DIR / "resilience/112CvU_mitocarta3_resilience.json").read_text(encoding="utf-8"))
    _check(u["gse50244_reconciled_donors"] == 77, f"Expected 77 reconciled GSE50244 donors, got {u['gse50244_reconciled_donors']}")

    x = json.loads((RESULTS_DIR / "resilience/112CvX_composition_collapse.json").read_text(encoding="utf-8"))
    _check(x["gse50244_reconciled_donors"] == 77, "112CvX must use all 77 reconciled donors")
    _check(x["classification"] == "CELL_INTRINSIC_SUPPORTED", "Unexpected 112CvX classification")
    _check(x["verdict_H64"] == "REFUTED", "H64 collapse hypothesis must be REFUTED")


def test_05_cryoem_and_matched_aid_tox21():
    y = json.loads((RESULTS_DIR / "pharmacology/112CvY_forensic_cryoem.json").read_text(encoding="utf-8"))
    _check(y["n_structures"] == 9, "Expected 9 cryo-EM structures")
    _check(y["tas1r_mean_polar"] > y["sglt_mean_polar"], "TAS1R pocket must be more polar than SGLT pocket")
    _check(y["sglt_mean_hydrophobic"] > y["tas1r_mean_hydrophobic"], "SGLT pocket must be more hydrophobic than TAS1R")

    z = json.loads((RESULTS_DIR / "pharmacology/112CvZ_matched_aid_tox.json").read_text(encoding="utf-8"))
    _check(z["n_shared_aids_primary3_and_rotenone"] == 498, "Expected 498 strictly shared AIDs")
    _check(z["shared_aid_rotenone_vs_sucralose_OR"] > 100.0, "Expected OR > 100 for Rotenone vs Sucralose")
    _check("NOT_MEASURED" in z["sucralose_6_acetate_status"], "Sucralose-6-acetate must remain NOT_MEASURED")


def test_06_ledger_v3_paradoxes_and_hypotheses():
    summary = json.loads((RESULTS_DIR / "ledger/112CvAE_ledger_v3_summary.json").read_text(encoding="utf-8"))
    _check(summary["total_slots"] == 47520, f"Expected 47,520 slots, got {summary['total_slots']}")
    _check(summary["n_hypotheses_graded"] == 32, "Expected 32 graded hypotheses (H41-H72)")

    with gzip.open(RESULTS_DIR / "ledger/NNSLedger_v3_0.json.gz", "rt", encoding="utf-8") as fh:
        ledger = json.load(fh)
    _check(ledger["schema"] == "NNSLedger/3.0", "Unexpected ledger schema")
    _check(ledger["n_slots"] == 47520 and len(ledger["slots"]) == 47520, "Slot count mismatch in NNSLedger_v3_0.json.gz")

    hyp_lines = (RESULTS_DIR / "ledger/HYPOTHESIS_VERDICTS_112C.tsv").read_text(encoding="utf-8").strip().splitlines()
    _check(len(hyp_lines) == 33, f"Expected header + 32 hypothesis rows, got {len(hyp_lines)}")

    prx_lines = (RESULTS_DIR / "ledger/PARADOX_LEDGER_112C.tsv").read_text(encoding="utf-8").strip().splitlines()
    _check(len(prx_lines) == 13, f"Expected header + 12 paradox rows, got {len(prx_lines)}")


def test_07_twenty_principal_figures_png_and_svg():
    fig_dir = RESULTS_DIR / "figures"
    pngs = sorted(fig_dir.glob("Fig*.png"))
    svgs = sorted(fig_dir.glob("Fig*.svg"))
    _check(len(pngs) == 20, f"Expected 20 PNG figures, found {len(pngs)}")
    _check(len(svgs) == 20, f"Expected 20 SVG figures, found {len(svgs)}")
    for p in pngs + svgs:
        _check(p.stat().st_size > 1000, f"Figure file too small: {p.name}")


def test_08_sha256_manifest_integrity():
    manifest = json.loads((RESULTS_DIR / "SHA256_MANIFEST_112C.json").read_text(encoding="utf-8"))
    _check(manifest["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Unexpected manifest schema")
    _check(manifest["total_sealed_files"] == len(manifest["files"]), "Manifest file count mismatch")
    _check(manifest["total_sealed_files"] >= 70, f"Expected >=70 sealed files, got {manifest['total_sealed_files']}")
    for entry in manifest["files"]:
        fp = RESULTS_DIR / entry["path"]
        _check(fp.exists(), f"Missing sealed file: {entry['path']}")
        digest = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(digest == entry["sha256"], f"SHA-256 mismatch for {entry['path']}")


def test_09_portability_dual_schema_manifest_and_notebook_ast():
    import ast
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_112c"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 8, f"Expected 8 files in suite_112c/ (__init__ + 7 modules), got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        _check(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in {py.name}")
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden path {bad!r} in {py.name}")

    nb = json.loads((REPO_ROOT / "notebooks" / "Programme_112C_33Studies.ipynb").read_text(encoding="utf-8"))
    for i, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") == "code":
            s = "".join(cell.get("source", []))
            tree = ast.parse(s)
            _check(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in notebook cell {i}")
            for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
                _check(bad not in s, f"Forbidden path {bad!r} in notebook cell {i}")

    mf = json.loads((RESULTS_DIR / "SHA256_MANIFEST_112C.json").read_text(encoding="utf-8"))
    _check(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Missing dual-schema tag")
    _check(
        mf.get("n_files") == 78 and len(mf.get("sha256", {})) == 78 and len(mf.get("entries", [])) == 78,
        "Dual-schema count mismatch",
    )


def test_10_grader_v251_and_drift61_ingestion():
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.extractors import _extract_112c
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _check(ec.__version__ == "79.0.0", f"Expected v66.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.63.0", f"Expected grader v2.51.0, got {ecg.__version__}")
    _check("112C" in ec.__suites__, "112C missing from __suites__")
    recs = _extract_112c(REPO_ROOT)
    _check(len(recs) == 33, f"Expected 33 Suite 112C records, got {len(recs)}")
    drifts = {d.issue_id for d in audit_legacy_drift(REPO_ROOT)}
    _check("DRIFT-61" in drifts, "DRIFT-61 missing from audit_legacy_drift")
