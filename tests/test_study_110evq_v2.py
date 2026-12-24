"""Dual-mode (zero bare-assert) pytest suite for Study 110EvQ v2.0.0 (110E-R3)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
RESULTS_DIR = REPO_ROOT / "results" / "110E" / "110EvQ_v2"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enter_conjectures.suite_110e.study_110evq_v2.enter_genomics_bridge import wire_enter_genomics
from enter_conjectures.suite_110e.study_110evq_v2.pipeline import verify_artifacts


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_zero_bare_assert_in_test_file() -> None:
    """Verify this test module contains zero bare assert statements so python -O cannot strip checks."""
    text = Path(__file__).read_text(encoding="utf-8")
    for idx, line in enumerate(text.splitlines(), start=1):
        stripped = line.lstrip()
        if stripped.startswith("assert ") or stripped.startswith("assert("):
            raise AssertionError(f"Bare assert found at line {idx}: {stripped}")


def test_enter_genomics_live_bridge() -> None:
    eg = wire_enter_genomics()
    _require(eg["versions"]["enter_core"] == "2.1.0", f"Unexpected enter_core: {eg['versions']}")
    _require(eg["versions"]["enter_mr"] == "1.0.0", f"Unexpected enter_mr: {eg['versions']}")
    _require(eg["versions"]["enter_coloc"] == "3.1.0", f"Unexpected enter_coloc: {eg['versions']}")


def test_sha256_manifest_and_strict_rfc8259() -> None:
    v = verify_artifacts(RESULTS_DIR)
    _require(v["ok"] is True, f"Verification failed: {v}")
    _require(v["rfc8259_strict"] is True, "Strict RFC 8259 JSON failed")
    _require(v["bar_increment"] == 0, f"Expected BAR_INCREMENT=0, got {v['bar_increment']}")
    _require(v["files_verified"] >= 16, f"Expected >=16 verified files, got {v['files_verified']}")


def test_result_json_headline_invariants() -> None:
    res = json.loads((RESULTS_DIR / "110EvQ_v2_result.json").read_text(encoding="utf-8"))
    hm = res["headline_metrics"]
    _require(res["governance"]["public_data_only"] is True, "public_data_only must be True")
    _require(res["governance"]["synthetic_biological_observations"] is False, "No synthetic data allowed")
    _require(hm["n_datasets_total"] == 24, f"Expected 24 datasets, got {hm['n_datasets_total']}")
    _require(hm["n_panel_genes_queried"] == 228, f"Expected 228 panel genes, got {hm['n_panel_genes_queried']}")
    _require(hm["n_cns_sqtl_unique_cs"] >= 800, f"Expected >=800 CNS sQTL CS, got {hm['n_cns_sqtl_unique_cs']}")
    _require(hm["n_genes_with_cns_sqtl"] == 115, f"Expected 115 CNS sQTL genes, got {hm['n_genes_with_cns_sqtl']}")
    _require(hm["n_genes_sqtl_beyond_ge"] == 64, f"Expected 64 sQTL-beyond-eQTL genes, got {hm['n_genes_sqtl_beyond_ge']}")
    _require(hm["n_genes_cns_specific_sqtl"] == 85, f"Expected 85 CNS-specific sQTL genes, got {hm['n_genes_cns_specific_sqtl']}")
    _require(hm["n_genes_double_hit_110evm"] >= 70, f"Expected >=70 double-hit genes, got {hm['n_genes_double_hit_110evm']}")


def test_r2_baseline_and_v2_expansion() -> None:
    res = json.loads((RESULTS_DIR / "110EvQ_v2_result.json").read_text(encoding="utf-8"))
    r2 = res["baseline_r2_comparison"]["r2_9_datasets_35_targets"]
    v2 = res["baseline_r2_comparison"]["v2_15_datasets_35_targets"]
    _require(r2["n_targets_with_sqtl"] >= 14, f"R2 targets regressed: {r2['n_targets_with_sqtl']}")
    _require(v2["n_targets_with_sqtl"] > r2["n_targets_with_sqtl"], "v2 must exceed R2 target coverage")
    _require(v2["n_unique_cs"] > r2["n_unique_cs"], "v2 must exceed R2 CS yield")


def test_cns_vs_blood_polarity_exact_intron_concordance() -> None:
    res = json.loads((RESULTS_DIR / "110EvQ_v2_result.json").read_text(encoding="utf-8"))
    pol = res["cns_vs_blood_polarity_audit"]
    _require(pol["exact_intron_variant_pairs"] >= 100, f"Too few exact intron-variant pairs: {pol}")
    _require(pol["exact_concordance_rate"] == 1.0, f"Unexpected exact concordance rate: {pol}")
    _require(pol["exact_pearson_r"] > 0.90, f"Expected r > 0.90, got {pol['exact_pearson_r']}")


def test_mr_and_coloc_outputs_and_scope() -> None:
    mr_df = pd.read_csv(RESULTS_DIR / "cns_sqtl_mr_als.tsv", sep="\t")
    col_df = pd.read_csv(RESULTS_DIR / "cns_sqtl_coloc_cs_screen.tsv", sep="\t")
    _require(len(mr_df) >= 500, f"Expected >=500 MR CS rows, got {len(mr_df)}")
    _require((mr_df["bar_increment"] == 0).all(), "All MR rows must have bar_increment == 0")
    _require((mr_df["wald_fdr"] < 0.05).sum() >= 10, "Expected >=10 FDR<0.05 MR CS rows")
    _require(len(col_df) >= 500, f"Expected >=500 CS-coloc rows, got {len(col_df)}")
    _require((col_df["scope"] == "CS_SCOPED_ABF_SCREEN").all(), "All coloc rows must carry CS_SCOPED_ABF_SCREEN scope")
    _require((col_df["pp_h4"] >= 0.80).sum() >= 10, "Expected >=10 CS with PP.H4 >= 0.80")


def test_all_six_figures_exist_and_nonempty() -> None:
    expected = [
        "fig01_r2_vs_v2_expansion_and_datasets.png",
        "fig02_sqtl_vs_eqtl_and_blood_specificity.png",
        "fig03_cns_vs_blood_sqtl_polarity.png",
        "fig04_enter_mr_als_volcano_and_forest.png",
        "fig05_enter_coloc_cs_screen_and_modules.png",
        "fig06_double_hit_110evm_x_110evq_triangulation.png",
    ]
    for name in expected:
        fp = RESULTS_DIR / "figures" / name
        _require(fp.exists() and fp.stat().st_size > 20_000, f"Missing or tiny figure: {fp}")


def test_falsification_and_missingness_ledgers() -> None:
    res = json.loads((RESULTS_DIR / "110EvQ_v2_result.json").read_text(encoding="utf-8"))
    _require(len(res["falsification_ledger"]) == 12, "Expected 12 hypotheses in falsification ledger")
    _require(len(res["missingness_ledger"]) >= 4, "Expected >=4 bot_MISS entries in missingness ledger")
    tokens = [m["token"] for m in res["missingness_ledger"]]
    _require(all(t.startswith("bot_MISS[") for t in tokens), f"Invalid bot_MISS tokens: {tokens}")


def test_portability_dual_schema_manifest_and_zero_bare_assert() -> None:
    import ast
    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_110e" / "study_110evq_v2"
    py_files = sorted(pkg_dir.glob("*.py"))
    _require(len(py_files) == 8, f"Expected 8 py files in study_110evq_v2/, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        _require(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in {py.name}")
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _require(bad not in txt, f"Forbidden path {bad!r} in {py.name}")
    mf = json.loads((RESULTS_DIR / "sha256_manifest.json").read_text(encoding="utf-8"))
    _require(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Missing dual-schema tag")
    _require(
        mf.get("n_files") == 16 and len(mf.get("sha256", {})) == 16 and len(mf.get("entries", [])) == 16,
        "Dual-schema count mismatch",
    )


def test_grader_v252_and_drift62_ingestion() -> None:
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.extractors import _extract_110e
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _require(ec.__version__ == "91.0.0", f"Expected v67.0.0, got {ec.__version__}")
    _require(ecg.__version__ == "2.75.0", f"Expected grader v2.52.0, got {ecg.__version__}")
    recs = {r.study_id: r for r in _extract_110e(REPO_ROOT)}
    _require("110EvQ" in recs, "110EvQ missing from _extract_110e")
    _require("STUDY_110EVQ_V2_110E_R3_UPGRADED" in recs["110EvQ"].audit_flags, "110EvQ v2 flag missing")
    drifts = {d.issue_id for d in audit_legacy_drift(REPO_ROOT)}
    _require("DRIFT-62" in drifts, "DRIFT-62 missing from audit_legacy_drift")
