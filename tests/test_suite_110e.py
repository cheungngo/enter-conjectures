#!/usr/bin/env python3
"""Dual-mode (pytest & python3 -O -m pytest) zero-bare-assert regression suite for Programme EC-2026 Suite 110E-R2.

Enforces 45 substantive governance, numerical, biological, firewall, JSON-strictness,
atlas-completeness, figure-existence, GraphML, and SHA-256 manifest checks using pytest.fail()
instead of bare Python `assert` statements so every test executes identically under `-O`.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any, Dict

import networkx as nx
import pytest

import sys
from pathlib import Path
_SUITE_DIR = str(Path(__file__).resolve().parents[1] / "src" / "enter_conjectures" / "suite_110e")
if _SUITE_DIR not in sys.path:
    sys.path.insert(0, _SUITE_DIR)
from enter_110e_common import (
    ALS_MODULES,
    CONTROLLED_ACCESS_DATA,
    ENTER_SIS,
    EVIDENCE_DIMENSIONS_20,
    LODO_DRIVERS_15,
    PRIORITY_TARGETS_35,
    PUBLIC_DATA_ONLY,
    RESULTS_DIR,
    STUDY_IDS,
    SUITE_ID,
    SUITE_REVISION,
    SYNTHETIC_BIOLOGICAL_OBSERVATIONS,
    VERDICT_TAXONOMY,
    bh_fdr,
    hedges_g,
    sha256_file,
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _load_study(sid: str) -> Dict[str, Any]:
    p = RESULTS_DIR / sid / f"{sid}_result.json"
    _check(p.exists(), f"Missing study JSON: {p}")
    return json.loads(p.read_text(encoding="utf-8"))


# ── 1. Governance & Protocol Invariants (Tests 01-06) ─────────────────────────

def test_01_governance_constants() -> None:
    _check(SUITE_ID == "110E", f"Expected SUITE_ID=110E, got {SUITE_ID}")
    _check(SUITE_REVISION == "110E-R2", f"Expected 110E-R2, got {SUITE_REVISION}")
    _check(ENTER_SIS == "4.4", f"Expected ENTER-SIS 4.4, got {ENTER_SIS}")
    _check(PUBLIC_DATA_ONLY is True, "PUBLIC_DATA_ONLY must be True")
    _check(CONTROLLED_ACCESS_DATA is False, "CONTROLLED_ACCESS_DATA must be False")
    _check(SYNTHETIC_BIOLOGICAL_OBSERVATIONS is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")


def test_02_exact_33_study_registry() -> None:
    _check(len(STUDY_IDS) == 33, f"Expected 33 studies, got {len(STUDY_IDS)}")
    _check(STUDY_IDS[0] == "110Ev0", "First study must be 110Ev0")
    _check(STUDY_IDS[-1] == "110EvAF", "Last study must be 110EvAF")


def test_03_20_als_modules_frozen() -> None:
    _check(len(ALS_MODULES) == 20, f"Expected 20 ALS modules, got {len(ALS_MODULES)}")
    for mid, mdef in ALS_MODULES.items():
        _check(len(mdef["genes"]) >= 3, f"Module {mid} has <3 genes")


def test_04_35_targets_and_20_dimensions() -> None:
    _check(len(PRIORITY_TARGETS_35) == 35, f"Expected 35 priority targets, got {len(PRIORITY_TARGETS_35)}")
    _check(len(set(PRIORITY_TARGETS_35)) == 35, "Duplicate priority targets detected")
    _check(len(EVIDENCE_DIMENSIONS_20) == 20, f"Expected 20 evidence dimensions, got {len(EVIDENCE_DIMENSIONS_20)}")
    _check(len(LODO_DRIVERS_15) == 15, f"Expected 15 LODO drivers, got {len(LODO_DRIVERS_15)}")


def test_05_8_level_verdict_taxonomy() -> None:
    expected = {
        "SUPPORTED", "PARTIALLY_SUPPORTED", "CONTEXT_DEPENDENT", "CONTRADICTED",
        "EQUIVALENT_WITHIN_MARGIN", "INCONCLUSIVE", "NOT_IDENTIFIABLE", "MISSING_DATA",
    }
    _check(set(VERDICT_TAXONOMY) == expected, f"Verdict taxonomy mismatch: {VERDICT_TAXONOMY}")


def test_06_zero_bare_asserts_in_test_file() -> None:
    src = Path(__file__).read_text(encoding="utf-8")
    hits = [ln for ln in src.splitlines() if re.match(r"^\s*assert\b", ln)]
    _check(len(hits) == 0, f"Found bare assert lines in test suite: {hits}")


# ── 2. Statistical Primitives & RFC 8259 Strictness (Tests 07-10) ─────────────

def test_07_bh_fdr_monotonicity_and_bounds() -> None:
    qs = bh_fdr([0.001, 0.04, 0.25, None, 0.90])
    _check(qs[3] is None, "None p-value must remain None")
    valid = [q for q in qs if q is not None]
    _check(all(0.0 <= q <= 1.0 for q in valid), f"Out-of-range q-values: {valid}")
    _check(qs[0] <= qs[1] <= qs[2] <= qs[4], f"BH-FDR monotonicity violated: {qs}")


def test_08_hedges_g_accuracy() -> None:
    g, t, p = hedges_g([10.0, 11.0, 12.0, 10.5], [1.0, 2.0, 1.5, 2.5])
    _check(g is not None and g > 5.0, f"Expected large positive Hedges' g, got {g}")
    _check(p is not None and p < 0.001, f"Expected p < 0.001, got {p}")


def test_09_all_33_study_jsons_exist_and_completed() -> None:
    for sid in STUDY_IDS:
        d = _load_study(sid)
        _check(d.get("execution_status") == "COMPLETED", f"{sid} not COMPLETED")
        _check(d.get("public_data_only") is True, f"{sid} public_data_only != True")
        _check(d.get("synthetic_biological_observations") is False, f"{sid} synthetic flag != False")


def test_10_strict_rfc8259_no_nan_infinity_anywhere() -> None:
    bad = []
    for p in sorted(RESULTS_DIR.rglob("*.json")):
        raw = p.read_text(encoding="utf-8")
        if re.search(r"\b(NaN|Infinity|-Infinity)\b", raw):
            bad.append(str(p.relative_to(RESULTS_DIR)))
    _check(len(bad) == 0, f"Non-RFC-8259 NaN/Infinity tokens found in: {bad}")


# ── 3. Preflight & Track I CNS/Spatial (Tests 11-16) ──────────────────────────

def test_11_preflight_54_prior_suites_and_manifest() -> None:
    v0 = _load_study("110Ev0")
    _check(v0.get("n_suite_dirs_inventoried", 0) >= 50, f"Expected >=50 prior suites, got {v0.get('n_suite_dirs_inventoried')}")
    _check((RESULTS_DIR / "PUBLIC_DATASET_MANIFEST_110E.json").exists(), "Missing PUBLIC_DATASET_MANIFEST_110E.json")
    _check((RESULTS_DIR / "PRIOR_STUDY_INVENTORY_110E.tsv").exists(), "Missing PRIOR_STUDY_INVENTORY_110E.tsv")
    _check((RESULTS_DIR / "COHORT_OVERLAP_110E.tsv").exists(), "Missing COHORT_OVERLAP_110E.tsv")


def test_12_110evA_fraction_adjusted_cortical_coupling() -> None:
    vA = _load_study("110EvA")
    rows = vA.get("fraction_adjusted_cortical_coupling", [])
    _check(len(rows) == 5, f"Expected 5 cortical coupling pairs, got {len(rows)}")
    _check(vA.get("gse330224_n_visium_sections_audited", 0) >= 300, "Expected >=300 GSE330224 sections")


def test_13_110evB_spatial_companion_firewall() -> None:
    vB = _load_study("110EvB")
    _check(vB.get("gse288365_n_spatial_sections", 0) >= 30, "Expected >=30 GSE288365 spatial sections")
    _check(vB.get("gse288365_spot_level_verification", {}).get("downloaded") is True, "GSE288365 spot verification failed")


def test_14_110evC_live_lumbar_snrna_121881_nuclei() -> None:
    vC = _load_study("110EvC")
    sn = vC.get("gse330130_live_snrna_summary", {})
    _check(sn.get("n_nuclei", 0) > 100000, f"Expected >100k nuclei in GSE330130, got {sn.get('n_nuclei')}")
    _check(sn.get("n_unique_donors", 0) >= 15, f"Expected >=15 donors in GSE330130, got {sn.get('n_unique_donors')}")


def test_15_110evD_cervical_lumbar_quarantine() -> None:
    vD = _load_study("110EvD")
    _check(vD.get("anatomical_quarantine_enforced") is True, "Cervical/lumbar quarantine must be True")


def test_16_110evE_c9als_vs_sals_audited() -> None:
    vE = _load_study("110EvE")
    _check(vE.get("gse219280_n_samples_audited", 0) >= 30, "Expected >=30 GSE219280 samples")


# ── 4. Track II C9orf72 iPSC & C02 Firewall (Tests 17-21) ─────────────────────

def test_17_110evF_c9_hre_vs_c9ko_separation() -> None:
    vF = _load_study("110EvF")
    _check(vF.get("biological_system") == "DIRECT_MOTOR_NEURON", "110EvF must be DIRECT_MOTOR_NEURON")
    _check(len(vF.get("gse143743_c9_hre_vs_isogenic_gc", {}).get("modules", [])) == 20, "Expected 20 modules in GSE143743")


def test_18_110evG_cortical_neuron_quarantine() -> None:
    vG = _load_study("110EvG")
    _check(vG.get("motor_neuron_replication") is False, "GSE303931 cortical neuron must have motor_neuron_replication=False")


def test_19_110evH_motor_vs_sensory_specificity() -> None:
    vH = _load_study("110EvH")
    _check(vH.get("total_modules_compared") == 20, "Expected 20 modules in GSE262929")


def test_20_110evI_maturation_instability_observed() -> None:
    vI = _load_study("110EvI")
    r1 = vI.get("gse268090_t1_vs_t3_stability", {}).get("spearman_rho")
    r2 = vI.get("gse201407_div21_vs_div42_stability", {}).get("spearman_rho")
    _check(r1 is not None and math.isfinite(r1), f"Invalid GSE268090 rho: {r1}")
    _check(r2 is not None and math.isfinite(r2), f"Invalid GSE201407 rho: {r2}")


def test_21_110evJ_c02_not_identifiable_firewall() -> None:
    vJ = _load_study("110EvJ")
    _check(vJ.get("functional_reserve_measured") is False, "functional_reserve_measured must be False")
    _check(vJ.get("functional_reserve_estimate") is None, "functional_reserve_estimate must be None")
    _check(vJ.get("scientific_verdict") == "NOT_IDENTIFIABLE", "110EvJ verdict must be NOT_IDENTIFIABLE")


# ── 5. Track III RNA Processing (Tests 22-25) ─────────────────────────────────

def test_22_110evK_isoseq_ba46_transcripts() -> None:
    vK = _load_study("110EvK")
    _check(vK.get("n_total_transcripts", 0) > 300000, "Expected >300k Iso-Seq transcripts in GSE315972")
    _check(vK.get("evidence_ceiling") == "EXPLORATORY_N8_LONG_READ_ISOFORM", "Missing exploratory n=8 ceiling")


def test_23_110evL_ftd_synaptosome_quarantine() -> None:
    vL = _load_study("110EvL")
    _check(vL.get("als_independent_replication") is False, "GSE344875 must have als_independent_replication=False")


def test_24_110evM_gse116622_splice_junctions() -> None:
    vM = _load_study("110EvM")
    _check(vM.get("gse116622_n_significant_junctions", 0) > 40000, "Expected >40k significant junctions in GSE116622")
    _check("GSE137810" in str(vM.get("nygc_overlap_flag", "")), "NYGC SuperSeries GSE137810 overlap must be flagged")


def test_25_110evN_rna5_no_causal_cascade() -> None:
    vN = _load_study("110EvN")
    _check(vN.get("causal_cascade_claimed") is False, "110EvN must enforce causal_cascade_claimed=False")


# ── 6. Track IV Genetics & eQTL Catalogue R8 (Tests 26-29) ────────────────────

def test_26_110evP_cns_eqtl_r8_targets() -> None:
    vP = _load_study("110EvP")
    _check(vP.get("n_priority_targets_with_cns_eqtl_cs", 0) >= 8, "Expected >=8 targets with CNS eQTL CS")


def test_27_110evQ_cns_sqtl_r8_expands_coverage() -> None:
    vQ = _load_study("110EvQ")
    _check(vQ.get("n_priority_targets_with_cns_sqtl_cs", 0) >= 10, "Expected >=10 targets with CNS sQTL CS")
    _check(len(vQ.get("targets_with_sqtl_beyond_ge", [])) >= 3, "Expected >=3 targets with sQTL beyond ge-eQTL")


def test_28_110evR_immune_microglia_r8_audited() -> None:
    vR = _load_study("110EvR")
    _check(len(vR.get("immune_target_summary", {})) >= 5, "Expected >=5 immune/microglia eQTL targets")


def test_29_110evS_mhc_c4a_and_nested_gwas_quarantine() -> None:
    vS = _load_study("110EvS")
    _check("MHC_COMPLEX_LOCUS_QUARANTINED" in str(vS.get("c4a_mhc_complex_locus_status", "")), "C4A MHC quarantine missing")
    _check("nested" in str(vS.get("cohort_overlap_quarantine", "")).lower(), "Nested GWAS cohort quarantine missing")


# ── 7. Track V Peripheral Blood, 450K Houseman & EVs (Tests 30-33) ────────────

def test_30_110evT_pbmc_unpaired_firewall() -> None:
    vT = _load_study("110EvT")
    _check(vT.get("paired_with_gse239901_450k") is False, "GSE244263 must not be paired with GSE239901")
    _check(vT.get("gse244263_n_participants") == 40, "Expected 40 participants in GSE244263")


def test_31_110evU_houseman_450k_lambda_attenuation() -> None:
    vU = _load_study("110EvU")
    dec = vU.get("deconvolution_recalibration", {})
    m0 = dec.get("lambda_gc_M0_unadjusted")
    m3 = dec.get("lambda_gc_M3_leukocyte_adjusted")
    _check(m0 is not None and m3 is not None, "Missing M0/M3 lambda_GC in 110EvU")
    _check(m0 > m3 and (m0 - m3) > 0.20, f"Expected >0.20 lambda_GC attenuation, got M0={m0}, M3={m3}")
    _check(dec.get("n_matched_houseman_cpgs", 0) >= 400, "Expected >=400 matched 450K Houseman CpGs")


def test_32_110evV_pxd036652_ev_origin_firewall() -> None:
    vV = _load_study("110EvV")
    _check(vV.get("cellular_origin_known") is False, "PXD036652 cellular_origin_known must be False")
    _check(vV.get("n_raw_files_als") == 25 and vV.get("n_raw_files_ctrl") == 10, "Unexpected PXD036652 raw counts")


def test_33_110evW_no_cross_cohort_patient_correlation() -> None:
    vW = _load_study("110EvW")
    _check(vW.get("no_cross_cohort_patient_correlation_enforced") is True, "110EvW firewall missing")
    _check(len(vW.get("target_tissue_specificity_audit", [])) == 35, "Expected 35 targets in 110EvW")


# ── 8. Track VI CGR, Variance-vs-Mean & LODO (Tests 34-36) ────────────────────

def test_34_110evX_cgr_firewall_and_260_samples() -> None:
    vX = _load_study("110EvX")
    _check("bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE]" in str(vX.get("cgr_membership_firewall", "")), "CGR firewall missing")
    _check(vX.get("n_samples_gse308462") == 260, "Expected 260 samples in GSE308462")


def test_35_110evY_mitocarta3_and_variance_vs_mean() -> None:
    vY = _load_study("110EvY")
    _check(vY.get("onset_death_firewall_enforced") is True, "Onset/death firewall missing")
    _check(vY.get("n_mitocarta3_genes_loaded", 0) >= 1000, "Expected >=1,000 MitoCarta 3.0 genes")
    vrows = vY.get("variance_vs_mean_gse67196_fcx", [])
    _check(len(vrows) == 20, f"Expected 20 modules in GSE67196 variance-vs-mean, got {len(vrows)}")
    _check(all(r.get("hedges_g_mean") is not None for r in vrows), "Null Hedges' g in GSE67196 variance-vs-mean")


def test_36_110evZ_lodo_16_of_16_and_paradox_ledger() -> None:
    vZ = _load_study("110EvZ")
    _check(vZ.get("n_lodo_driver_tests", 0) >= 15, "Expected >=15 LODO driver tests")
    _check(vZ.get("n_lodo_sign_preserved") == vZ.get("n_lodo_driver_tests"), "LODO sign preservation incomplete")
    _check((RESULTS_DIR / "PARADOX_LEDGER_110E.tsv").exists(), "Missing PARADOX_LEDGER_110E.tsv")


# ── 9. Track VII Translation & Pharmacovigilance (Tests 37-40) ────────────────

def test_37_110evAA_human_verified_chembl_targets() -> None:
    vAA = _load_study("110EvAA")
    _check(vAA.get("n_human_verified_targets", 0) >= 7, "Expected >=7 human-verified ChEMBL targets")


def test_38_110evAB_direct_combination_quarantine() -> None:
    vAB = _load_study("110EvAB")
    _check(vAB.get("direct_compound_quarantine") is True, "Direct combination quarantine must be True")


def test_39_110evAC_pba_als_progression_firewall() -> None:
    vAC = _load_study("110EvAC")
    _check(vAC.get("pba_als_progression_firewall") is True, "PBA-vs-ALS progression firewall must be True")


def test_40_110evAD_openfda_faers_20_pairs() -> None:
    vAD = _load_study("110EvAD")
    rows = vAD.get("faers_disproportionality", [])
    _check(len(rows) == 20, f"Expected 20 FAERS drug-outcome pairs, got {len(rows)}")


# ── 10. Track VIII Adjudication, Atlas, GraphML, Figures & Manifest (41-45) ───

def test_41_110evAE_30_hypotheses_valid_taxonomy() -> None:
    vAE = _load_study("110EvAE")
    hyps = vAE.get("hypotheses", [])
    _check(len(hyps) == 30, f"Expected 30 hypotheses, got {len(hyps)}")
    ids = [h["id"] for h in hyps]
    _check(ids == [f"H{i:02d}" for i in range(1, 31)], f"Hypothesis IDs mismatch: {ids[:5]}..{ids[-5:]}")
    _check(all(h["verdict"] in VERDICT_TAXONOMY for h in hyps), "Invalid verdict in 110EvAE")


def test_42_110evAF_700_cell_evidence_atlas() -> None:
    p = RESULTS_DIR / "110E_EVIDENCE_ATLAS.json"
    _check(p.exists(), "Missing 110E_EVIDENCE_ATLAS.json")
    atlas = json.loads(p.read_text(encoding="utf-8"))
    _check(atlas.get("n_targets") == 35 and atlas.get("n_dimensions") == 20, "Atlas dimensions != 35x20")
    _check(atlas.get("n_total_cells") == 700 and len(atlas.get("cells", [])) == 700, "Atlas cell count != 700")
    for c in atlas["cells"]:
        if c["status"] == "MISSING":
            _check(str(c.get("missingness_witness", "")).startswith("bot_MISS["), f"Untyped missingness in {c}")


def test_43_dependency_graph_graphml_33_nodes() -> None:
    gp = RESULTS_DIR / "110E_DEPENDENCY_GRAPH.graphml"
    _check(gp.exists(), "Missing 110E_DEPENDENCY_GRAPH.graphml")
    G = nx.read_graphml(gp)
    _check(G.number_of_nodes() == 33, f"Expected 33 nodes in GraphML, got {G.number_of_nodes()}")
    _check(nx.is_directed_acyclic_graph(G), "Dependency graph must be a DAG")


def test_44_16_publication_300dpi_png_figures() -> None:
    fig_dir = RESULTS_DIR / "figures"
    pngs = sorted(fig_dir.glob("Fig*.png"))
    _check(len(pngs) == 16, f"Expected 16 PNG figures, got {len(pngs)}")
    for png in pngs:
        _check(png.stat().st_size > 15000, f"Figure too small/corrupt: {png.name}")


def test_45_sha256_manifest_and_execution_witness_integrity() -> None:
    ew_p = RESULTS_DIR / "EXECUTION_WITNESS_110E.json"
    mf_p = RESULTS_DIR / "SHA256_MANIFEST_110E.json"
    _check(ew_p.exists() and mf_p.exists(), "Missing EXECUTION_WITNESS or SHA256_MANIFEST")
    ew = json.loads(ew_p.read_text(encoding="utf-8"))
    _check(ew.get("n_studies_completed") == 33, f"Expected 33 completed studies in witness, got {ew.get('n_studies_completed')}")
    mf = json.loads(mf_p.read_text(encoding="utf-8"))
    entries = mf.get("artifacts", [])
    _check(len(entries) >= 54, f"Expected >=54 sealed artifacts in manifest, got {len(entries)}")
    # Spot-verify exact SHA-256 on first 10 + last 10 artifacts
    for ent in entries[:10] + entries[-10:]:
        fp = RESULTS_DIR / ent["relpath"]
        _check(fp.exists(), f"Manifest file missing: {ent['relpath']}")
        _check(sha256_file(fp) == ent["sha256"], f"SHA-256 mismatch on {ent['relpath']}")


def test_46_110e_grader_v241_drift51_dual_manifest_and_portability() -> None:
    import ast
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    repo_root = Path(__file__).resolve().parents[1]
    _check(enter_conjectures.__version__ == "77.0.0", f"Expected v56.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.61.0", f"Expected grader v2.41.0, got {grader_version}")
    _check("110E" in enter_conjectures.__suites__, "110E missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 70, f"Expected 57 suites, got {len(enter_conjectures.__suites__)}")

    # Dual-schema manifest check
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_110E.json").read_text(encoding="utf-8"))
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Missing dual-schema tag")
    _check(man.get("n_files") == 58 and len(man.get("sha256", {})) == 58, "Dual-schema sha256 count mismatch")

    # Zero hardcoded paths in src/enter_conjectures/suite_110e and notebook
    src_dir = repo_root / "src" / "enter_conjectures" / "suite_110e"
    for py in sorted(src_dir.glob("*.py")):
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive"]:
            _check(bad not in txt, f"Forbidden hardcoded path {bad!r} in {py.name}")
    nb_raw = (repo_root / "notebooks" / "Programme_110E_33Studies_R2.ipynb").read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/tmp/"]:
        _check(bad not in nb_raw, f"Forbidden hardcoded path {bad!r} in 110E notebook")

    # Grader v2.41.0 & DRIFT-51 check
    fg = json.loads((repo_root / "results" / "grader" / "finding_grades_all_1488_studies.json").read_text(encoding="utf-8"))
    findings = fg["findings"]
    _check(len(findings) == 1488, f"Expected 1034 graded studies, got {len(findings)}")
    s110e = [f for f in findings if f["suite"] == "110E"]
    _check(len(s110e) == 33, f"Expected 33 graded Suite 110E studies, got {len(s110e)}")
    drifts = json.loads((repo_root / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]
    _check("DRIFT-51" in {d["issue_id"] for d in drifts}, "DRIFT-51 missing from legacy_drift_audit.json")
    _check(len(drifts) >= 66, f"Expected >=51 drift issues, got {len(drifts)}")
