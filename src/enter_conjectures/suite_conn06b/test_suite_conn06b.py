#!/usr/bin/env python3
"""
Dual-mode pytest suite for Programme EC-2026 Suite CONN06B (ENTER-SIS 4.4 + ENTER-KIS 2.0).
Zero bare assert statements so `python3 -O -m pytest` enforces every check identically.
"""
import os
import json, hashlib
from pathlib import Path
import networkx as nx

OUT_DIR = Path(os.environ.get("CONN06B_RESULTS_DIR", Path(__file__).resolve().parents[3] / "results" / "CONN06B"))


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def test_01_all_nine_studies_strict_rfc8259_json():
    expected = [f"CONN06B{s}.json" for s in ("v0", "vA", "vB", "vC", "vD", "vE", "vF", "vG", "vH")]
    for fname in expected:
        p = OUT_DIR / "studies" / fname
        check(p.exists(), f"Missing study JSON: {fname}")
        raw = p.read_text(encoding="utf-8")
        obj = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 token {c}")))
        check(obj.get("study_id") == fname.replace(".json", ""), f"study_id mismatch in {fname}")


def test_02_firewall_and_ancestry_ld_gates():
    va = json.loads((OUT_DIR / "studies" / "CONN06BvA.json").read_text())
    vb = json.loads((OUT_DIR / "studies" / "CONN06BvB.json").read_text())
    check(va["n_loci_tested"] == 7, f"Expected 7 flagship loci in vA, got {va['n_loci_tested']}")
    check(va["n_prior_sensitive_downgraded"] >= 1, "Expected >=1 prior-sensitive locus downgraded (C4A)")
    check(vb["n_variants_tested"] == 5, f"Expected 5 lead variants in vB, got {vb['n_variants_tested']}")
    check(vb["n_afr_fragile"] >= 2, f"Expected >=2 AFR LD-fragile variants (OAS1, SRL), got {vb['n_afr_fragile']}")


def test_03_tens0014_and_tens0016_zero_missing_as_zero():
    vc = json.loads((OUT_DIR / "studies" / "CONN06BvC.json").read_text())
    vd = json.loads((OUT_DIR / "studies" / "CONN06BvD.json").read_text())
    check(vc["gtex_v8_striatal_to_cortical_ratio"] > 5.0, "GPR139 striatal/cortical ratio must exceed 5x")
    check(vc["gse53987_gpr139_array_status"] == "bot_MISS[GPL570_PROBE_ABSENT]", "GPL570 absence must be explicit bot_MISS")
    check(vd["gse68719_pd_ba9_pcg_audit"]["capture_token"] == "bot_MISS[LNCRNA_NOT_CAPTURED]", "LINC03112 must be bot_MISS[LNCRNA_NOT_CAPTURED]")
    check(vd["ensembl_grch38"]["ensembl_id"] == "ENSG00000292360", "LINC03112 Ensembl ID mismatch")


def test_04_metadata_healing_and_kis20_engine():
    ve = json.loads((OUT_DIR / "studies" / "CONN06BvE.json").read_text())
    vf = json.loads((OUT_DIR / "studies" / "CONN06BvF.json").read_text())
    check(ve["unknown_suite_healing"]["connections_residual_unknown"] == 0, "Residual silent UNKNOWN-suite tags must be 0")
    check(ve["unknown_suite_healing"]["connections_healed"] >= 90, "Expected >=90 UNKNOWN connections healed")
    check(vf["n_contradictions_tested"] >= 159, f"Expected >=159 contradictions tested, got {vf['n_contradictions_tested']}")
    check(vf["false_orthogonal_rate_post_kis20"] == 0.0, "False orthogonal rate must be 0.0")


def test_05_link19_benchmark_and_107_study_master_kg():
    vg = json.loads((OUT_DIR / "studies" / "CONN06BvG.json").read_text())
    vh = json.loads((OUT_DIR / "studies" / "CONN06BvH.json").read_text())
    check(vg["n_connections_empirically_tested"] >= 100, "Expected >=100 empirically matched connections")
    cv_auc = vg["score_discrimination"]["enter_connections_v2_5fold_cv"]["auroc"]
    pr_auc = vg["score_discrimination"]["priority_score"]["auroc"]
    check(cv_auc > pr_auc, f"v2 5-fold CV AUROC ({cv_auc}) must beat v1 priority_score AUROC ({pr_auc})")
    check(vh["programme_totals"]["n_total_studies"] == 107, "Master KG must span exactly 107 studies")
    G = nx.read_graphml(OUT_DIR / "CONN06B_107Study_Master_KG.graphml")
    check(G.number_of_nodes() >= 400 and G.number_of_edges() >= 400, "Master KG topology unexpectedly small")


def test_06_figures_and_dual_schema_sha256_manifest():
    figs_png = list((OUT_DIR / "figures").glob("Fig*.png"))
    figs_svg = list((OUT_DIR / "figures").glob("Fig*.svg"))
    check(len(figs_png) == 12 and len(figs_svg) == 12, f"Expected 12 PNG + 12 SVG, got {len(figs_png)}/{len(figs_svg)}")
    mpath = OUT_DIR / "SHA256_MANIFEST_CONN06B.json"
    check(mpath.exists(), "Missing SHA256_MANIFEST_CONN06B.json")
    m = json.loads(mpath.read_text(encoding="utf-8"))
    check(m["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    entries = m.get("entries") if isinstance(m.get("entries"), list) else m.get("files", [])
    check(len(entries) == len(m["files_by_path"]) == m["total_files"], "Dual-schema manifest mismatch")
    for entry in entries:
        fp = OUT_DIR / entry["path"]
        check(fp.exists(), f"Manifest file missing: {entry['path']}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        check(actual == entry["sha256"], f"SHA-256 mismatch for {entry['path']}")
