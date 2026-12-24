"""Dual-mode verification suite for Programme 112D-R2 (33 studies: 112Dv0 + 112DvA-112DvAF).
Must pass identically under both `python3 -m pytest -q` and `python3 -O -m pytest -q`.
Uses explicit `if not ...: pytest.fail(...)` assertions for -O safety.
"""
from __future__ import annotations

import gzip
import json
import pathlib
import sys

import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "112D"
from enter_conjectures.suite_112d.common import sha256_file


def _must(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _load(rel: str) -> dict:
    p = RESULTS_DIR / rel
    _must(p.exists(), f"Missing expected result artifact: {rel}")
    return json.loads(p.read_text(encoding="utf-8"))


def test_01_governance_contract_and_enter_genomics():
    gov = _load("manifests/112Dv0_governance_summary.json")
    c = gov["contract"]
    _must(c["PROGRAMME_ID"] == "112D-R2", "Wrong programme ID")
    _must(c["PUBLIC_DATA_ONLY"] is True, "PUBLIC_DATA_ONLY must be True")
    _must(c["SYNTHETIC_BIOLOGICAL_OBSERVATIONS"] is False, "Zero synthetic data required")
    _must(c["MISSING_AS_ZERO"] is False, "MISSING_AS_ZERO must be False")
    _must(c["STRICT_RFC8259_JSON"] is True, "Strict RFC8259 JSON required")
    _must(c["BAR_INCREMENT"] == 0, "BAR_INCREMENT must be 0")
    _must(gov["n_enter_genomics_loaded"] == 10, f"Expected 10/10 enter-genomics packages, got {gov['n_enter_genomics_loaded']}")


def test_02_upstream_crosswalk_1232_zero_unreviewed():
    gov = _load("manifests/112Dv0_governance_summary.json")
    cw = gov["upstream_crosswalk"]
    _must(cw["total_audited"] == 1232, f"Expected 1232 audited studies, got {cw['total_audited']}")
    _must(cw["not_reviewed_count"] == 0, f"Unreviewed count must be 0, got {cw['not_reviewed_count']}")


def test_03_compounds_and_240_anchors_verified():
    gov = _load("manifests/112Dv0_governance_summary.json")
    _must(gov["n_compounds_verified"] == 14, f"Expected 14/14 compounds, got {gov['n_compounds_verified']}")
    _must(gov["n_anchors_verified_grch38"] == 240, f"Expected 240/240 anchors, got {gov['n_anchors_verified_grch38']}")
    _must(gov["n_predecessor_reconciliations"] == 16, "Expected R01-R16 reconciliations")


def test_04_track1_gse285905_aspartame_and_enter_cell_cert():
    a = _load("intestinal/112DvA_aspartame_dose_response.json")
    d = _load("intestinal/112DvD_dna_vs_proliferation.json")
    f = _load("intestinal/112DvF_small_sample_stability.json")
    _must(a["n_genes_expressed"] >= 20000, "GSE285905 expressed gene count too low")
    _must(a["high_vs_ctrl_fdr_lt_0_05"] > 1000, "Expected strong high-dose DE signal")
    _must(a["gene_universe_certificate"]["passed"] is True, "Gene universe certificate must pass")
    _must(a["n_cgr_modules_evaluated"] == 32, "Expected all 32 CGR modules evaluated")
    _must(d["pearson_r_dna_vs_proliferation"] > 0.5, "DNA-proliferation correlation check failed")
    _must(f["exact_3v3_min_two_sided_p"] == 0.10, "Exact 3v3 permutation floor must be 0.10")
    _must(f["loro_min_spearman_rho"] > 0.90, "LORO stability check failed")


def test_05_track2_gse212589_paired_and_gse210561_orthologs():
    g = _load("neurogenomics/112DvG_acek_brain_regions.json")
    j = _load("neurogenomics/112DvJ_comparative_neuro.json")
    _must(g["ACB"]["n_samples"] == 32 and g["dHPC"]["n_samples"] == 32, "Expected 32 paired rats per region")
    _must(len(g["paired_within_rat_contrasts"]) >= 6, "Missing paired_donor_contrast results")
    _must(j["n_cgr_orthologs_matched"] >= 30, f"Expected >=30 live GSE210561 orthologs, got {j['n_cgr_orthologs_matched']}")
    _must(j["spearman_rho_acek_ACB_vs_asp_Amygdala"] is not None, "Missing live ACB vs Amygdala rho")
    _must(j["cross_species_raw_pooling"] is False, "Cross-species raw pooling must be False")


def test_06_track3_gse260936_sucralose():
    k = _load("host_transcriptomics/112DvK_sucralose_replication.json")
    l = _load("host_transcriptomics/112DvL_sc_composition_audit.json")
    _must(k["gse260936_bulk_genes"] >= 20000, "GSE260936 gene count too low")
    _must(k["gene_universe_certificate_coverage"] >= 0.7, "GSE260936 gene universe coverage too low")
    _must(l["sc_cellranger_archives_verified"] == 4, "Expected 4 pooled CellRanger archives")


def test_07_track4_prjna1032620_ena_and_dryad_honesty():
    n_res = _load("ageing/112DvN_prjna1032620_reopening.json")
    o_res = _load("ageing/112DvO_age_sex_skeletal_models.json")
    _must(n_res["ena_16s_runs_verified"] >= 30, f"Expected >=30 live ENA 16S runs, got {n_res['ena_16s_runs_verified']}")
    _must(len(n_res["dryad_api_v2_files_verified"]) == 2, "Expected 2 Dryad metadata files")
    _must(o_res["verdict_H87"] == "UNRESOLVED", "112DvO must stay honestly UNRESOLVED when 401-gated")


def test_08_track5_gse50244_live_cr2_and_s1_s4():
    q = _load("islets/112DvQ_betacell_oxphos_replication.json")
    u = _load("islets/112DvU_insulin_proteostasis_states.json")
    _must(q["discovery_cohort_live"]["n_complete_donors"] == 77, "Expected 77 complete GSE50244 donors")
    _must(q["discovery_cohort_live"]["nuclear_OXPHOS_D10"]["p_hba1c"] is not None, "Missing nuclear OXPHOS CR2 p-value")
    _must(u["datasets"]["GSE50244_n77_live"]["kruskal_hba1c_p"] is not None, "Missing S1-S4 Kruskal-Wallis p-value")


def test_09_track6_magic2026_and_gtex_v2_coloc_fieller():
    v = _load("genetics/112DvV_magic2026_finemapping.json")
    w = _load("genetics/112DvW_islet_regulatory_genetics.json")
    x = _load("genetics/112DvX_eqtl_sqtl_isoform_layers.json")
    _must(sum(1 for r in v["files_verified"].values() if r["status"] == "PUBLIC_VERIFIED") == 8, "Expected 8/8 MAGIC 2026 files")
    _must(w["n_genes_with_live_eqtl"] >= 10, "Expected >=10 live GTEx v2 eQTL genes")
    _must(w["n_fieller_bounded_instruments"] >= 10, "Expected >=10 Fieller-bounded instruments")
    _must(x["quantification_layers_verified"]["gtex_v8_singleTissueSqtl_genes"] >= 5, "Expected >=5 live GTEx v2 sQTL genes")


def test_10_track7_54tissue_covariance_and_neurovault():
    z = _load("human_behavior/112DvZ_comparative_endocrine.json")
    ab = _load("human_behavior/112DvAB_veldhuizen_mismatch.json")
    _must(len(z["cgr_v2_54tissue_gtex_covariance"]) == 15, "Expected 15 CGR-v2 54-tissue covariance pairs")
    _must(ab["neurovault_2570"]["ok"] is True and ab["neurovault_2588"]["ok"] is True, "NeuroVault 2570/2588 must be live-verified")


def test_11_paradoxes_and_32_hypotheses():
    prx = _load("paradoxes/112DvAD_paradox_atlas.json")
    _must(prx["n_paradoxes"] == 16, "Expected 16 paradoxes (PRX-17..PRX-32)")
    hv_lines = (RESULTS_DIR / "grader/HYPOTHESIS_VERDICTS_112D.tsv").read_text(encoding="utf-8").splitlines()
    _must(len(hv_lines) == 33, f"Expected header + 32 hypotheses (H73-H104), got {len(hv_lines)}")


def test_12_nnsledger_v4_1_and_enter_kis_graph():
    ls = _load("ledger/112DvAE_ledger_v4_1_summary.json")
    _must(ls["total_slots"] == 161280, "NNSLedger v4.1 must have exactly 161,280 slots")
    with gzip.open(RESULTS_DIR / "ledger/NNSLedger_v4_1.json.gz", "rt", encoding="utf-8") as fh:
        led = json.load(fh)
    _must(led["schema"] == "NNSLedger/4.1" and len(led["slots"]) == 161280, "Ledger gzip verification failed")
    kg = _load("connections/ENTER_KIS_112D_R2_GRAPH.json")
    _must(kg["causal_chaining_prohibited"] is True, "ENTER-KIS must prohibit causal chaining")


def test_13_32_figures_png_and_svg():
    fig_dir = RESULTS_DIR / "figures"
    pngs = sorted(fig_dir.glob("Fig*.png"))
    svgs = sorted(fig_dir.glob("Fig*.svg"))
    _must(len(pngs) == 32 and len(svgs) == 32, f"Expected 32 PNG + 32 SVG figures, got {len(pngs)} PNG / {len(svgs)} SVG")


def test_14_strict_rfc8259_json_and_sha256_manifest():
    m = _load("SHA256_MANIFEST_112D_R2.json")
    _must(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _must(m["total_sealed_files"] == len(m["files"]), "Manifest count mismatch")
    for entry in m["files"]:
        fp = RESULTS_DIR / entry["path"]
        _must(fp.exists(), f"Missing manifest file: {entry['path']}")
        _must(sha256_file(fp) == entry["sha256"], f"SHA-256 mismatch: {entry['path']}")
        if fp.suffix == ".json":
            raw = fp.read_text(encoding="utf-8")
            _must("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {entry['path']}")


def test_15_portability_dual_schema_manifest_and_notebook_ast():
    import ast

    pkg_dir = REPO_ROOT / "src" / "enter_conjectures" / "suite_112d"
    py_files = sorted(pkg_dir.glob("*.py"))
    _must(len(py_files) == 8, f"Expected 8 files in suite_112d/, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        _must(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in {py.name}")
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive", "/content/"]:
            _must(bad not in txt, f"Forbidden path {bad!r} in {py.name}")

    nb = json.loads((REPO_ROOT / "notebooks" / "Programme_112D_R2_33Studies.ipynb").read_text(encoding="utf-8"))
    for i, cell in enumerate(nb.get("cells", [])):
        if cell.get("cell_type") == "code":
            s = "".join(cell.get("source", []))
            tree = ast.parse(s)
            _must(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in notebook cell {i}")
            for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive", "/content/"]:
                _must(bad not in s, f"Forbidden path {bad!r} in notebook cell {i}")

    mf = _load("SHA256_MANIFEST_112D_R2.json")
    _must(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Missing dual-schema tag")
    _must(
        mf.get("n_files") == 104 and len(mf.get("sha256", {})) == 104 and len(mf.get("entries", [])) == 104,
        "Dual-schema count mismatch (expected 104)",
    )


def test_16_grader_v256_drift66_and_r2_upgrades():
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.extractors import _extract_112d
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift

    _must(ec.__version__ == "91.0.0", f"Expected v78.0.0, got {ec.__version__}")
    _must(ecg.__version__ == "2.75.0", f"Expected grader v2.59.0, got {ecg.__version__}")
    _must("112D" in ec.__suites__, "112D missing from __suites__")
    recs = _extract_112d(REPO_ROOT)
    _must(len(recs) == 33, f"Expected 33 Suite 112D-R2 records, got {len(recs)}")
    drifts = {d.issue_id for d in audit_legacy_drift(REPO_ROOT)}
    _must("DRIFT-66" in drifts, "DRIFT-66 missing from audit_legacy_drift")
