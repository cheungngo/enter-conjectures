"""Dual-mode offline verification suite for Programme EC-2026 Suite 110D (zero bare asserts)."""

from __future__ import annotations

import json
import math
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import pytest

from enter_conjectures.suite_110d.governance import compute_adjudication_score, sha256_file

WORK_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = WORK_DIR / "results" / "110D"

STUDY_FILES = [
    "110Dv0_preflight_manifest.json",
    "110DvA_summary.json",
    "110DvB_summary.json",
    "110DvC_summary.json",
    "110DvD_summary.json",
    "110DvE_summary.json",
    "110DvF_summary.json",
    "110DvG_summary.json",
    "110DvH_summary.json",
    "110DvI_summary.json",
    "110DvJ_summary.json",
    "110DvK_summary.json",
    "110DvL_summary.json",
]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _walk_no_nan(obj: object, path: str = "$") -> None:
    if isinstance(obj, float):
        _check(math.isfinite(obj), f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _walk_no_nan(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _walk_no_nan(v, f"{path}[{i}]")


def test_all_13_study_jsons_exist_and_strict_rfc8259() -> None:
    for fname in STUDY_FILES:
        p = RESULTS_DIR / fname
        _check(p.exists(), f"Missing study JSON: {fname}")
        raw = p.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {fname}")
        data = json.loads(raw)
        _walk_no_nan(data, fname)
        gov = data.get("governance", {})
        _check(gov.get("PUBLIC_DATA_ONLY") is True, f"PUBLIC_DATA_ONLY not True in {fname}")
        _check(gov.get("CONTROLLED_ACCESS_DATA") is False, f"CONTROLLED_ACCESS_DATA not False in {fname}")
        _check(gov.get("SYNTHETIC_BIOLOGICAL_OBSERVATIONS") is False, f"SYNTHETIC_BIOLOGICAL_OBSERVATIONS not False in {fname}")
        _check(gov.get("MISSING_AS_ZERO") is False, f"MISSING_AS_ZERO not False in {fname}")
        _check(gov.get("BAR_INCREMENT") == 0, f"BAR_INCREMENT != 0 in {fname}")


def test_bot_miss_ledger_integrity() -> None:
    p = RESULTS_DIR / "110D_BOT_MISS_LEDGER.json"
    _check(p.exists(), "Missing 110D_BOT_MISS_LEDGER.json")
    data = json.loads(p.read_text(encoding="utf-8"))
    misses = data.get("bot_misses", [])
    _check(len(misses) >= 10, f"Expected >=10 explicit bot_MISS witnesses, found {len(misses)}")
    for m in misses:
        _check(m.get("imputed_as_zero") is False, f"bot_MISS imputed_as_zero violation: {m}")
        _check(m.get("evidence_eligible") is False, f"bot_MISS evidence_eligible violation: {m}")
        _check(str(m.get("sentinel", "")).startswith("bot_MISS["), f"Invalid sentinel format: {m}")


def test_claim_closure_and_adjudication_formula() -> None:
    p = RESULTS_DIR / "110D_075_CLAIM_CLOSURE.csv"
    _check(p.exists(), "Missing 110D_075_CLAIM_CLOSURE.csv")
    df = pd.read_csv(p)
    _check(len(df) == 14, f"Expected 14 adjudicated 075_MND claims, found {len(df)}")
    for _, row in df.iterrows():
        expected = compute_adjudication_score(
            float(row["D_directness"]),
            float(row["R_replication"]),
            float(row["Q_quality"]),
            float(row["C_causal"]),
            float(row["S_specificity"]),
        )
        _check(abs(float(row["E_score"]) - expected) < 0.05, f"Score mismatch for {row['claim_id']}: {row['E_score']} vs {expected}")


def test_two_axis_master_evidence_matrix() -> None:
    p = RESULTS_DIR / "110D_MASTER_EVIDENCE_MATRIX.csv"
    _check(p.exists(), "Missing 110D_MASTER_EVIDENCE_MATRIX.csv")
    df = pd.read_csv(p)
    _check(len(df) == 13, f"Expected 13 studies in master evidence matrix, found {len(df)}")
    _check(bool(df["public_data_only"].all()), "Not all studies marked public_data_only=True")
    _check(not bool(df["synthetic_obs"].any()), "Found synthetic_obs=True in master evidence matrix")


def test_dependency_graphml_valid_xml() -> None:
    p = RESULTS_DIR / "110D_DATASET_DEPENDENCY_GRAPH.graphml"
    _check(p.exists(), "Missing 110D_DATASET_DEPENDENCY_GRAPH.graphml")
    tree = ET.parse(p)
    root = tree.getroot()
    nodes = [el for el in root.iter() if el.tag.endswith("node")]
    edges = [el for el in root.iter() if el.tag.endswith("edge")]
    _check(len(nodes) >= 35, f"Expected >=35 GraphML nodes, found {len(nodes)}")
    _check(len(edges) >= 40, f"Expected >=40 GraphML edges, found {len(edges)}")


def test_figures_and_sha256_manifest() -> None:
    fig_dir = RESULTS_DIR / "figures"
    pngs = sorted(fig_dir.glob("*.png"))
    _check(len(pngs) >= 10, f"Expected >=10 300-DPI PNG figures, found {len(pngs)}")
    for f in pngs:
        _check(f.stat().st_size > 25_000, f"Figure too small/corrupt: {f.name}")

    mpath = RESULTS_DIR / "SHA256_MANIFEST_110D.json"
    _check(mpath.exists(), "Missing SHA256_MANIFEST_110D.json")
    mdata = json.loads(mpath.read_text(encoding="utf-8"))
    files = mdata.get("files", [])
    _check(len(files) >= 50, f"Expected >=50 sealed output files, found {len(files)}")
    for rec in files:
        fp = RESULTS_DIR / rec["relative_path"]
        _check(fp.exists(), f"Manifest file missing: {rec['relative_path']}")
        _check(sha256_file(fp) == rec["sha256"], f"SHA-256 mismatch for {rec['relative_path']}")


def test_key_empirical_invariants() -> None:
    # 110DvA reconciled 66 -> 64 donors
    dva = json.loads((RESULTS_DIR / "110DvA_summary.json").read_text(encoding="utf-8"))
    _check(dva["n_geo_records"] == 66 and dva["n_unique_donors_reconciled"] == 64, "110DvA donor reconciliation mismatch")
    # 110DvB modality separation sums to 255
    dvb = json.loads((RESULTS_DIR / "110DvB_summary.json").read_text(encoding="utf-8"))
    _check(sum(dvb["modality_breakdown"].values()) == 255, "110DvB modality breakdown does not sum to 255")
    # 110DvG zero-leakage subject overlap == 0 and mimics present
    dvg = json.loads((RESULTS_DIR / "110DvG_summary.json").read_text(encoding="utf-8"))
    _check(dvg["zero_leakage_ml_benchmark"]["subject_overlap_count"] == 0, "110DvG subject overlap != 0")
    _check(dvg["gse112680_counts"].get("MIM") == 75, "110DvG expected 75 ALS mimics in GSE112680")
    # 110DvJ raw counts used (DRIFT-16) and 11 NMN vs 12 Placebo
    dvj = json.loads((RESULTS_DIR / "110DvJ_summary.json").read_text(encoding="utf-8"))
    _check(dvj["drift_16_raw_counts_used_not_vst"] is True, "110DvJ DRIFT-16 flag violation")
    _check(dvj["nmn_paired_basal_subjects"] == {"NMN": 11, "Placebo": 12}, "110DvJ NMN participant count mismatch")


def test_110d_d10_1_zero_hardcoded_paths_and_strict_json_in_src() -> None:
    import ast
    src_dir = WORK_DIR / "src" / "enter_conjectures" / "suite_110d"
    py_files = sorted(src_dir.glob("*.py"))
    _check(len(py_files) == 10, f"Expected 10 modules in suite_110d, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        compile(txt, str(py), 'exec')
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden hardcoded path {bad!r} in {py.name}")
    trans_txt = (src_dir / "study_110dv_trans.py").read_text(encoding="utf-8")
    _check("allow_nan=False" in trans_txt, "Missing allow_nan=False in study_110dv_trans.py")


def test_110d_d10_2_portable_notebook_ast_and_dual_manifest() -> None:
    import ast
    nb_path = WORK_DIR / "notebooks" / "Programme_110D_12Studies.ipynb"
    _check(nb_path.is_file(), "Missing Programme_110D_12Studies.ipynb")
    raw = nb_path.read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/tmp/enter-genomics", "/content/drive", "MyDrive"]:
        _check(bad not in raw, f"Forbidden hardcoded path {bad!r} in 110D notebook")
    nb = json.loads(raw)
    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    _check(len(code_cells) >= 8, f"Expected >=8 code cells in 110D notebook, got {len(code_cells)}")
    for c in code_cells:
        ast.parse("".join(c.get("source", [])))
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_110D.json").read_text(encoding="utf-8"))
    _check(isinstance(man.get("sha256"), dict) and len(man["sha256"]) == len(man.get("files", [])), "Dual-schema sha256 map mismatch")


def test_110d_cli_runner_exists_and_valid() -> None:
    import ast
    cli = WORK_DIR / "studies" / "110D_run_suite.py"
    _check(cli.is_file(), "Missing studies/110D_run_suite.py")
    ast.parse(cli.read_text(encoding="utf-8"))


def test_110d_r3_zero_lifted_strings_in_all_csvs() -> None:
    tdir = RESULTS_DIR / "tables"
    for csv_p in sorted(tdir.glob("*.csv")):
        raw = csv_p.read_text(encoding="utf-8")
        _check("Lifted(" not in raw, f"Unwrapped Lifted(...) string found in {csv_p.name}")


def test_110d_r3_chembl_human_single_protein_and_faers_cis() -> None:
    ch = pd.read_csv(RESULTS_DIR / "tables" / "110DvK_chembl_target_tractability.csv")
    _check(len(ch) == 9, f"Expected 9 ChEMBL targets, got {len(ch)}")
    mapped = ch[ch["target_chembl_id"].notna()]
    _check(len(mapped) == 7, f"Expected 7 mapped human targets (NMNAT2/NMNAT3 unmapped), got {len(mapped)}")
    _check(bool((mapped["organism"] == "Homo sapiens").all()), "Non-human ChEMBL target detected!")
    _check(bool((mapped["target_type"] == "SINGLE PROTEIN").all()), "Non-SINGLE PROTEIN ChEMBL target detected!")
    tbk1 = mapped[mapped["gene"] == "TBK1"].iloc[0]
    _check(tbk1["target_chembl_id"] == "CHEMBL5408" and float(tbk1["n_bioactivities"]) > 10000, "TBK1 must be human CHEMBL5408 (>10k bioactivities)")
    sirt5 = mapped[mapped["gene"] == "SIRT5"].iloc[0]
    _check(sirt5["target_chembl_id"] == "CHEMBL2163183", "SIRT5 must be human mitochondrial sirtuin-5 CHEMBL2163183")
    unmapped_genes = set(ch[ch["target_chembl_id"].isna()]["gene"])
    _check(unmapped_genes == {"NMNAT2", "NMNAT3"}, f"Unexpected unmapped ChEMBL genes: {unmapped_genes}")

    fa = pd.read_csv(RESULTS_DIR / "tables" / "110DvK_openfda_faers_pharmacovigilance.csv")
    non_null_ror = fa[fa["ror"].notna()]
    _check(len(non_null_ror) >= 11, f"Expected >=11 non-null FAERS ROR rows, got {len(non_null_ror)}")
    _check(bool(non_null_ror["ror_ci95_low"].notna().all()), "Missing ror_ci95_low in FAERS table")
    _check(bool(non_null_ror["ror_ci95_high"].notna().all()), "Missing ror_ci95_high in FAERS table")
    _check(bool((non_null_ror["ror_ci95_low"] < non_null_ror["ror"]).all()), "FAERS ci95_low >= ror")
    _check(bool((non_null_ror["ror_ci95_high"] > non_null_ror["ror"]).all()), "FAERS ci95_high <= ror")


def test_110d_r3_gtex_v10_and_nmn_arm_verdict() -> None:
    gh = pd.read_csv(RESULTS_DIR / "tables" / "110DvH_GTEx_v10_muscle_spinal_ref.csv")
    _check(len(gh) >= 80, f"Expected >=80 genes in 110DvH GTEx v10 ref, got {len(gh)}")
    _check(bool(gh["tpm_Muscle_Skeletal"].notna().all()), "Missing tpm_Muscle_Skeletal in 110DvH GTEx v10 ref")
    _check(bool(gh["tpm_Spinal_Cord"].notna().all()), "Missing tpm_Spinal_Cord in 110DvH GTEx v10 ref")

    nmn = pd.read_csv(RESULTS_DIR / "tables" / "110DvJ_GSE157988_NMN_basal_paired.csv")
    _check(len(nmn) >= 200, f"Expected >=200 genes in 110DvJ NMN paired table, got {len(nmn)}")
    _check(bool(nmn["arm_verdict"].notna().all()) and bool((nmn["arm_verdict"].str.len() > 5).all()), "Empty arm_verdict in 110DvJ NMN table")


def test_110d_r3_expanded_cis_mr_and_stage2_dnam() -> None:
    dve = pd.read_csv(RESULTS_DIR / "tables" / "110DvE_cis_mr_results.csv")
    _check(dve["tissue"].nunique() == 6, f"Expected 6 GTEx v8 tissues in 110DvE, got {dve['tissue'].nunique()}")
    tested = dve[dve["beta_mr"].notna()]
    _check(len(tested) >= 20, f"Expected >=20 tested cis-MR gene-tissue pairs in 110DvE R3, got {len(tested)}")
    fdr_hits = tested[tested["classification"] == "GENETIC_SUPPORT"]
    _check(len(fdr_hits) >= 3, f"Expected >=3 FDR-significant cis-MR hits (SARM1, SIRT5, RAPGEF3), got {len(fdr_hits)}")

    dvg = json.loads((RESULTS_DIR / "110DvG_summary.json").read_text(encoding="utf-8"))
    dnam = dvg.get("gse239901_450k_dnam", {})
    _check(dnam.get("executed") is True, "Stage-2 GSE239901 450K DNAm did not execute live!")
    _check(dnam.get("n_als_beta_cols") == 61 and dnam.get("n_ctrl_beta_cols") == 61, "Expected 61 ALS vs 61 Ctrl in GSE239901 DNAm")
    _check((RESULTS_DIR / "tables" / "110DvG_GSE239901_450K_dnam_targeted.csv").is_file(), "Missing 110DvG_GSE239901_450K_dnam_targeted.csv")
    _check((RESULTS_DIR / "tables" / "110DvG_GSE239901_450K_dnam_modules.csv").is_file(), "Missing 110DvG_GSE239901_450K_dnam_modules.csv")


def test_110d_r3_grader_v240_and_drift50() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "57.0.0", f"Expected repo v55.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.42.0", f"Expected grader v2.40.0, got {grader_version}")
    drifts = json.loads((WORK_DIR / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]
    drift_ids = {d["issue_id"] for d in drifts}
    _check("DRIFT-50" in drift_ids, "DRIFT-50 missing from grader legacy_drift_audit.json")
    _check(len(drifts) >= 52, f"Expected >=50 drift issues, got {len(drifts)}")
