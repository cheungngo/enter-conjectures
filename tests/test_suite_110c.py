"""Dual-mode (python3 & python3 -O) verification test suite for Programme EC-2026 Suite 110C-R2."""
from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results" / "110C"


def _load_json(name: str) -> dict:
    p = RES / name
    if not p.exists():
        raise AssertionError(f"Missing JSON deliverable: {p}")
    txt = p.read_text(encoding="utf-8")
    # Strict RFC 8259 check: reject NaN/Infinity tokens
    for bad in ("NaN", "Infinity", "-Infinity"):
        if bad in txt:
            raise AssertionError(f"Non-RFC8259 token {bad} found in {name}")
    return json.loads(txt)


def test_01_all_13_ledgers_present_and_pass() -> None:
    expected = [f"110Cv{s}" for s in ["0", "A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L"]]
    for sid in expected:
        ld = _load_json(f"{sid}_ledger.json")
        if ld.get("study_id") != sid or ld.get("status") != "PASS":
            raise AssertionError(f"Study {sid} failed status check: {ld.get('status')}")


def test_02_c_audit_01_02_18_preflight_zero_google_links() -> None:
    ld0 = _load_json("110Cv0_ledger.json")
    if ld0["n_google_search_links"] != 0:
        raise AssertionError("Google search redirect links found in 110Cv0 registry")
    if ld0["n_audit_corrections_enforced"] != 18:
        raise AssertionError(f"Expected 18 audit corrections, got {ld0['n_audit_corrections_enforced']}")
    reg = pd.read_csv(RES / "110C_PUBLIC_DATA_REGISTRY.csv")
    if (reg["url_clean_no_google_redirect"] == False).any():
        raise AssertionError("Dirty URL in 110C_PUBLIC_DATA_REGISTRY.csv")


def test_03_c_audit_03_04_110cvb_within_patient_paired_and_tost() -> None:
    ldb = _load_json("110CvB_ledger.json")
    if ldb["primary_dataset"] != "GSE25453":
        raise AssertionError("110CvB primary dataset must be GSE25453 (C-AUDIT-03)")
    if ldb["n_paired_patients"] != 10:
        raise AssertionError(f"Expected 10 paired surgical patients, got {ldb['n_paired_patients']}")
    if ldb["paired_sign_flip"]["method"] != "exact_2^10=1024":
        raise AssertionError("Expected exact 2^10=1024 paired sign-flip test")
    if ldb["paired_tost_delta_0p5"]["tost_p"] is None:
        raise AssertionError("Missing cgr_enter paired TOST p-value")


def test_04_c_audit_05_06_110cvc_muscle_brain_separation() -> None:
    ldc = _load_json("110CvC_ledger.json")
    if ldc["gse167186_bulk_n_donors"] < 60:
        raise AssertionError(f"Expected >=60 bulk muscle donors, got {ldc['gse167186_bulk_n_donors']}")
    if ldc["gse125583_n_ad"] + ldc["gse125583_n_ctrl"] < 250:
        raise AssertionError("GSE125583 AD/CTRL sample count too low")
    if ldc["gse125583_gse95587_overlap_donors"] != 89:
        raise AssertionError("Must record 89-donor overlap with GSE95587")


def test_05_c_audit_07_08_110cvd_gwas_identity_and_abf() -> None:
    ldd = _load_json("110CvD_ledger.json")
    audit = {r["accession"]: r for r in ldd["gwas_trait_identity_audit"]}
    if audit["GCST006702"]["trait_identity_verified"] is not False:
        raise AssertionError("GCST006702 must be flagged as trait identity mismatch (C-AUDIT-07)")
    if audit["Zenodo:1302861"]["trait_identity_verified"] is not True:
        raise AssertionError("Zenodo:1302861 must be verified as Zenin healthspan")
    if abs(ldd["wakefield_abf_unit_sum_verified"] - 1.0) > 1e-9:
        raise AssertionError("Wakefield ABF posteriors must sum to 1.0")


def test_06_c_audit_09_110cve_controlled_raw_excluded() -> None:
    lde = _load_json("110CvE_ledger.json")
    codes = {b["code"] for b in lde["bot_miss"]}
    if "bot_MISS[CONTROLLED_RAW_DATA_EXCLUDED]" not in codes:
        raise AssertionError("Missing controlled raw exclusion witness in 110CvE")
    if lde["gse125583_acat_p"] is None or not (0.0 <= lde["gse125583_acat_p"] <= 1.0):
        raise AssertionError("Invalid ACAT p-value in 110CvE")


def test_07_c_audit_10_110cvf_exact_512_paired_sign_flip() -> None:
    ldf = _load_json("110CvF_ledger.json")
    if ldf["gse310344_n_donors"] != 9:
        raise AssertionError(f"Expected 9 repeated-measure donors in GSE310344, got {ldf['gse310344_n_donors']}")
    methods = {r["method"] for r in ldf["gse310344_paired_contrasts"]}
    if "exact_2^9=512" not in methods:
        raise AssertionError(f"Expected exact_2^9=512 method, got {methods}")


def test_08_c_audit_11_110cvg_expanded_mammals() -> None:
    ldg = _load_json("110CvG_ledger.json")
    if ldg["n_species_merged"] < 60:
        raise AssertionError(f"C-AUDIT-11 requires >=60 mammalian species, got {ldg['n_species_merged']}")
    if ldg["n_orders_represented"] < 10:
        raise AssertionError("Expected >=10 mammalian orders for clade adjustment")


def test_09_c_audit_12_110cvh_proteomics_and_proliferation_adj() -> None:
    ldh = _load_json("110CvH_ledger.json")
    rp = ldh["gse68719_rna_protein_concordance"]
    if rp["n_proteins_total"] != 3558:
        raise AssertionError(f"Expected 3558 MS3 proteins in GSE68719, got {rp['n_proteins_total']}")
    if rp["n_overlap_rna_protein"] < 3000:
        raise AssertionError("Expected >3000 overlapping RNA-protein pairs in GSE68719")
    if "P_prolif_adjusted" not in ldh["pan_cancer_vs_ad_gse125583"]:
        raise AssertionError("Missing proliferation-adjusted polarity in 110CvH")


def test_10_c_audit_13_110cvi_substring_fp_and_domain_stratification() -> None:
    ldi = _load_json("110CvI_ledger.json")
    if ldi["substudy_I1_free_text_false_positive_rate"] < 0.5:
        raise AssertionError("Expected high free-text substring FP rate in Porifera audit")
    ig_df = pd.read_csv(RES / "tables" / "110CvI_4_ig_biophysics_domain_stratified.csv")
    if "domain_class" not in ig_df.columns or ig_df["domain_class"].nunique() < 2:
        raise AssertionError("Missing domain_class stratification in 110CvI.4")


def test_11_c_audit_14_110cvj_par1_and_gse180240_reclassification() -> None:
    ldj = _load_json("110CvJ_ledger.json")
    ids = {r["full_ensembl_id"] for r in ldj["substudy_J1_linc03112_par1"]}
    if "ENSG00000289007.1" not in ids or "ENSG00000289007.1_PAR_Y" not in ids:
        raise AssertionError(f"Must preserve both ENSG00000289007.1 and _PAR_Y: {ids}")
    if ldj["substudy_J3_gse180240_reclassification"]["n_htseq_files"] != 24:
        raise AssertionError("Expected 24 cultured-neuron HTSeq files in GSE180240")


def test_12_c_audit_15_16_110cvk_23_participants_and_stream_separation() -> None:
    ldk = _load_json("110CvK_ledger.json")
    cr2_rows = ldk["substudy_K4_gse157988_nmn_cr2"]
    if not cr2_rows or cr2_rows[0]["n_participants"] != 23:
        raise AssertionError(f"C-AUDIT-15 requires 23 participants in GSE157988 CR2, got {cr2_rows}")
    codes = {b["code"] for b in ldk["bot_miss"]}
    if "bot_MISS[CLINICAL_EFFICACY_NOT_ESTABLISHED]" not in codes:
        raise AssertionError("Missing clinical efficacy ceiling in 110CvK")


def test_13_c_audit_17_110cvl_atlas_graphml_and_bot_miss_zero_imputed() -> None:
    ldl = _load_json("110CvL_ledger.json")
    if ldl["n_studies_passed"] != 13 or ldl["n_modules_atlas"] != 18:
        raise AssertionError("110CvL must adjudicate 13 studies and 18 modules (C01-C18)")
    bm = _load_json("110C_BOT_MISS_LEDGER.json")
    if bm["zero_imputed_count"] != 0:
        raise AssertionError("ZERO_IMPUTED violation in 110C_BOT_MISS_LEDGER.json")
    tree = ET.parse(RES / "110C_DATASET_DEPENDENCY_GRAPH.graphml")
    root = tree.getroot()
    if not root.tag.endswith("graphml"):
        raise AssertionError("Invalid GraphML root element")


def test_14_sha256_manifests_valid_and_no_empty_tables() -> None:
    m_in = _load_json("SHA256_INPUT_MANIFEST_110C.json")
    m_out = _load_json("SHA256_MANIFEST_110C.json")
    if m_in["n_files"] < 25 or m_out["n_files"] < 60:
        raise AssertionError(f"Unexpected manifest counts: in={m_in['n_files']}, out={m_out['n_files']}")
    empty = [p.name for p in (RES / "tables").glob("*.csv") if sum(1 for _ in p.open()) <= 1]
    if empty:
        raise AssertionError(f"Empty CSV tables detected: {empty}")


def test_15_all_8_figures_generated_nonempty() -> None:
    figs = list((RES / "figures").glob("*.png"))
    if len(figs) < 8:
        raise AssertionError(f"Expected 8 300-DPI PNG figures, got {len(figs)}")
    for fp in figs:
        if fp.stat().st_size < 20_000:
            raise AssertionError(f"Figure {fp.name} suspiciously small ({fp.stat().st_size} B)")


def test_16_suite_110c_package_and_notebook_portability() -> None:
    import ast
    pkg = ROOT / "src" / "enter_conjectures" / "suite_110c"
    py_files = sorted(pkg.glob("*.py"))
    if len(py_files) != 9:
        raise AssertionError(f"Expected 9 python modules in suite_110c, got {len(py_files)}")
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ("/content/drive", "MyDrive"):
            if bad in txt:
                raise AssertionError(f"Hardcoded path {bad} in {pf.name}")

    nb_path = ROOT / "notebooks" / "Programme_110C_13Studies.ipynb"
    if not nb_path.is_file():
        raise AssertionError("Missing Programme_110C_13Studies.ipynb")
    nb_raw = nb_path.read_text(encoding="utf-8")
    for bad in ("/content/drive", "MyDrive"):
        if bad in nb_raw:
            raise AssertionError(f"Hardcoded path {bad} in notebook")
    nb = json.loads(nb_raw)
    if len(nb["cells"]) != 23:
        raise AssertionError(f"Expected 23 cells in 110C notebook, got {len(nb['cells'])}")


def test_17_suite_110c_dual_schema_sha256_manifest() -> None:
    import hashlib
    mf = _load_json("SHA256_MANIFEST_110C.json")
    if "files" not in mf or "sha256" not in mf:
        raise AssertionError("SHA256_MANIFEST_110C.json must contain both files and sha256 maps")
    if mf["n_files"] < 72:
        raise AssertionError(f"Expected >= 73 sealed files, got {mf['n_files']}")
    for rel, meta in mf["files"].items():
        fp = RES / rel
        if not fp.is_file():
            raise AssertionError(f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != meta["sha256"]:
            raise AssertionError(f"SHA-256 mismatch for {rel}")
