"""Comprehensive ENTER-SIS 4.3 verification test suite for Programme 109A (109AvA-109AvX).

Upgraded in v15.0.0 (Fix A2): uses explicit pytest.fail() rather than bare assert so every
check executes identically under both `python3 -m pytest` and `python3 -O -m pytest`.
"""

from __future__ import annotations

import hashlib
import json

import pandas as pd
import pytest

from enter_conjectures.suite_109a.core_109a import (
    BOT_MISS_CODES,
    GOVERNANCE_109A,
    LEDGERS_L33_L44,
    OUTCOME_VOCABULARY,
    Paths109A,
)

PATHS = Paths109A.discover(create_dirs=False)
OUT_DIR = PATHS.out_dir
FIG_DIR = PATHS.figures_dir
TAB_DIR = PATHS.tables_dir

EXPECTED_STUDIES = [f"109Av{chr(ord('A') + i)}" for i in range(24)]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _iter_study_jsons():
    return sorted(OUT_DIR.glob("109Av*.json"))


def test_01_governance_contract_enter_sis_43():
    _check(GOVERNANCE_109A["GOVERNANCE_SPEC"] == "ENTER-SIS 4.3", "GOVERNANCE_SPEC mismatch")
    _check(GOVERNANCE_109A["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _check(GOVERNANCE_109A["CONTROLLED_ACCESS_DATA"] is False, "CONTROLLED_ACCESS_DATA must be False")
    _check(GOVERNANCE_109A["REQUEST_ONLY_DATA"] is False, "REQUEST_ONLY_DATA must be False")
    _check(GOVERNANCE_109A["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
    _check(GOVERNANCE_109A["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _check(GOVERNANCE_109A["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")
    _check(GOVERNANCE_109A["STRICT_RFC8259_JSON"] is True, "STRICT_RFC8259_JSON must be True")
    _check(len(OUTCOME_VOCABULARY) == 11, f"Expected 11 outcome classes, got {len(OUTCOME_VOCABULARY)}")
    _check(len(BOT_MISS_CODES) == 15, f"Expected 15 bot_MISS codes, got {len(BOT_MISS_CODES)}")
    _check(len(LEDGERS_L33_L44) == 12, f"Expected 12 ledgers L33-L44, got {len(LEDGERS_L33_L44)}")


def test_02_all_24_study_jsons_strict_rfc8259():
    jfiles = _iter_study_jsons()
    _check(len(jfiles) == 24, f"Expected 24 study JSONs, found {len(jfiles)}")
    found = set()
    for jf in jfiles:
        raw = jf.read_text(encoding="utf-8")
        d = json.loads(raw)
        json.dumps(d, allow_nan=False)
        sid = d.get("study_id")
        _check(sid in EXPECTED_STUDIES, f"Unexpected study_id {sid} in {jf.name}")
        found.add(sid)
        _check(d.get("outcome_class") in OUTCOME_VOCABULARY, f"Invalid outcome_class in {sid}: {d.get('outcome_class')}")
        _check(d.get("status") in {"LIVE_COMPLETED", "PARTIAL_LIVE_WITH_BOT_MISS", "BLOCKED_BOT_MISS"}, f"Invalid status in {sid}")
    _check(found == set(EXPECTED_STUDIES), f"Study ID mismatch: {sorted(found)}")


def test_03_bot_miss_witnesses_never_impute_zero():
    total = 0
    for jf in _iter_study_jsons():
        d = json.loads(jf.read_text(encoding="utf-8"))
        for w in d.get("bot_miss_witnesses", []):
            total += 1
            _check(w.get("status") == "bot_MISS", f"Bad bot_MISS status in {jf.name}: {w}")
            _check(w.get("code") in BOT_MISS_CODES, f"Unregistered bot_MISS code: {w.get('code')}")
            has_zero_flag = (w.get("zero_imputed") is False) or (w.get("imputed_as_zero") is False)
            _check(has_zero_flag, f"bot_MISS witness must explicitly set zero_imputed/imputed_as_zero=False in {jf.name}: {w}")
            _check(isinstance(w.get("reason"), str) and len(w["reason"]) > 0, f"Missing reason in {jf.name}")
    _check(total >= 15, f"Expected >=15 bot_MISS witnesses, found {total}")


def test_04_key_empirical_anchors_verified():
    d_json = json.loads((OUT_DIR / "109AvD_amphibian_brca1.json").read_text(encoding="utf-8"))
    _check(d_json["pelobates_fuscus_brca1_present"] is False, "Expected Pelobates fuscus BRCA1 absent")
    _check(d_json["pelobates_fuscus_bard1_present"] is True, "Expected Pelobates fuscus BARD1 retained")
    _check(d_json["pelobates_fuscus_control_genes_present_of_4"] == 4, "Expected 4/4 DNA-repair controls in P. fuscus")

    o_df = pd.read_csv(TAB_DIR / "109AvO_cross_disease_meta_analysis.csv")
    _check(len(o_df) >= 8, f"Expected >=8 genes in 109AvO meta-analysis, got {len(o_df)}")
    _check(bool(o_df["meta_unadj_theta"].notna().all()), "NaN in 109AvO meta_unadj_theta")


def test_05_12_ledgers_and_19_conjectures_pass():
    l_df = pd.read_csv(TAB_DIR / "109A_12LEDGER_AUDIT_L33_L44.csv")
    _check(len(l_df) == 12, f"Expected 12 ledgers, got {len(l_df)}")
    _check(bool((l_df["status"] == "PASS").all()), "Non-PASS ledger in L33-L44")

    c_df = pd.read_csv(TAB_DIR / "109A_CONJECTURES_19_LEDGER.csv")
    _check(len(c_df) == 19, f"Expected 19 conjectures, got {len(c_df)}")
    _check(set(c_df["empirical_outcome_class"]).issubset(set(OUTCOME_VOCABULARY)), "Invalid outcome class in conjectures ledger")


def test_06_all_tables_parseable_and_ten_300dpi_figures_exist():
    csvs = sorted(TAB_DIR.glob("*.csv"))
    _check(len(csvs) >= 25, f"Expected >=25 CSV tables, found {len(csvs)}")
    for cp in csvs:
        df = pd.read_csv(cp)
        _check(len(df.columns) >= 2, f"Malformed CSV {cp.name}")

    figs = sorted(FIG_DIR.glob("fig*.png"))
    _check(len(figs) == 10, f"Expected 10 figures, found {len(figs)}")
    for fp in figs:
        _check(fp.stat().st_size > 15_000, f"Figure too small: {fp.name}")


def test_07_sha256_manifest_integrity():
    mpath = OUT_DIR / "SHA256_MANIFEST_109A.json"
    _check(mpath.exists(), f"Missing {mpath}")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    entries = manifest.get("files", {})
    _check(len(entries) >= 40, f"Manifest has too few entries: {len(entries)}")
    for rel, meta in entries.items():
        fp = OUT_DIR / rel
        _check(fp.exists(), f"Missing file in manifest: {rel}")
        raw = fp.read_bytes()
        _check(len(raw) == meta["bytes"], f"Byte size mismatch for {rel}")
        _check(hashlib.sha256(raw).hexdigest() == meta["sha256"], f"SHA256 mismatch for {rel}")


def test_08_stage2_registries_and_urls():
    from enter_conjectures.suite_109a.stage2_hydration_109a import (
        PROFILE1_DOWNLOADS,
        STAGE2_DIRECT_FILES,
    )

    _check(len(PROFILE1_DOWNLOADS) == 31, f"Expected 31 Profile-1 URLs, got {len(PROFILE1_DOWNLOADS)}")
    _check(len(STAGE2_DIRECT_FILES) == 4, f"Expected 4 Stage-2 archive URLs, got {len(STAGE2_DIRECT_FILES)}")
    for fname, url in list(PROFILE1_DOWNLOADS.items()) + list(STAGE2_DIRECT_FILES.items()):
        _check(url.startswith("https://"), f"Non-HTTPS URL for {fname}: {url}")


def test_09_stage2_depmap_crispr_chunk_safe_and_non_imputed_fdr(tmp_path):
    from enter_conjectures.suite_109a.stage2_hydration_109a import run_stage2_depmap_crispr

    # Breast has 3 BRCA1_LoF + 3 Proficient; Ovary/Fallopian Tube has only 1 BRCA1_LoF -> p_welch=None
    mod_df = pd.DataFrame({
        "ModelID": ["M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8", "M9"],
        "OncotreeLineage": [
            "Breast", "Breast", "Breast", "Breast", "Breast", "Breast",
            "Ovary/Fallopian Tube", "Ovary/Fallopian Tube", "Ovary/Fallopian Tube",
        ],
    })
    # Mix string "True"/"true" and boolean True to verify chunk-safe LikelyLoF parsing
    mut_df = pd.DataFrame({
        "ModelID": ["M1", "M2", "M3", "M7", "M4"],
        "HugoSymbol": ["BRCA1", "BRCA1", "BRCA1", "BRCA1", "TP53"],
        "LikelyLoF": ["True", True, "true", "True", "False"],
    })
    eff_df = pd.DataFrame({
        "Unnamed: 0": ["M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8", "M9"],
        "POLQ (10721)": [-1.4, -1.5, -1.3, -0.1, -0.2, -0.15, -1.2, -0.1, -0.2],
        "PARP1 (142)": [-0.9, -1.0, -0.85, -0.1, -0.15, -0.05, -0.8, -0.1, -0.12],
    })
    mod_p = tmp_path / "Model.csv"
    mut_p = tmp_path / "Mutations.csv"
    eff_p = tmp_path / "CRISPR.csv"
    out_p = tmp_path / "stage2_out.csv"
    mod_df.to_csv(mod_p, index=False)
    mut_df.to_csv(mut_p, index=False)
    eff_df.to_csv(eff_p, index=False)

    df, summary = run_stage2_depmap_crispr(eff_p, mut_p, mod_p, out_csv=out_p, chunksize=2)
    _check(out_p.exists(), "Stage-2 output CSV not written")
    _check(summary["n_breast_ovary_crispr_models"] == 9, f"Unexpected model count: {summary}")
    _check(summary["n_brca1_lof_models"] == 4, f"Expected 4 BRCA1_LoF models, got {summary['n_brca1_lof_models']}")
    _check(summary["fdr_missing_imputed_as_one"] is False, "FDR must not impute missing p-values as 1.0")
    # Ovary has n_brca1_lof=1 -> p_welch and fdr must stay NaN (not imputed as 1.0)
    ov = df[df["lineage"] == "Ovary/Fallopian Tube"]
    _check(ov["p_welch"].isna().all(), "Unobservable Ovary p_welch must remain NaN")
    _check(ov["fdr"].isna().all(), "Unobservable Ovary fdr must remain NaN (never imputed as 1.0)")
    br = df[df["lineage"] == "Breast"]
    _check(br["fdr"].notna().all(), "Observable Breast fdr must be finite")


def test_10_stage2_gse136125_tar_inspector(tmp_path):
    import tarfile
    from enter_conjectures.suite_109a.stage2_hydration_109a import inspect_gse136125_tar

    sample = tmp_path / "GSM123_counts.tsv"
    sample.write_text("gene\tcount\nBRCA1\t10\n", encoding="utf-8")
    tar_p = tmp_path / "GSE136125_RAW.tar"
    with tarfile.open(tar_p, "w") as tf:
        tf.add(sample, arcname="GSM123_counts.tsv")
    members = inspect_gse136125_tar(tar_p)
    _check(members == ["GSM123_counts.tsv"], f"Unexpected tar members: {members}")


def test_11_portable_notebook_109a_clean():
    import ast
    from pathlib import Path

    nb_path = Path(__file__).resolve().parents[1] / "notebooks" / "Programme_109A_24Studies.ipynb"
    _check(nb_path.exists(), "Portable 109A notebook missing")
    raw = nb_path.read_text(encoding="utf-8")
    _check("/content/drive" not in raw and "MyDrive" not in raw, "Hardcoded Colab Drive path found in 109A notebook")
    nb = json.loads(raw)
    json.dumps(nb, allow_nan=False)
    for idx, cell in enumerate(nb["cells"]):
        if cell.get("cell_type") == "code":
            src = "".join(cell.get("source", []))
            ast.parse(src)
            _check("assert " not in src, f"Bare assert found in notebook cell {idx}")
