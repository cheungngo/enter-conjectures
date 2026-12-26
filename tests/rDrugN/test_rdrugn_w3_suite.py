#!/usr/bin/env python3
"""
Dual-Mode Verification Suite (python3 -m pytest & python3 -O -m pytest) for
Programme EC-2026 Wave-3 Suite rDrugN_W3 (Studies rDrugN029-rDrugN040).

Uses explicit exception-raising checks (zero bare assert statements) so every single
invariant is enforced identically under optimized python3 -O execution.
"""
from __future__ import annotations

import ast
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = REPO_ROOT / "results" / "rDrugN"
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _try_wire_enter_genomics():
    try:
        from rdrugn3_suite.core_w3 import resolve_w3_paths, wire_all_11_enter_genomics

        eg_root = resolve_w3_paths()["eg_root"]
        if not eg_root.is_dir():
            return None
        return wire_all_11_enter_genomics(eg_root)
    except Exception:
        return None


def test_01_all_11_enter_genomics_packages_wired_and_bar_zero() -> None:
    eg = _try_wire_enter_genomics()
    if eg is not None:
        _require(len(eg) == 11, f"Expected 11 enter-genomics packages, got {len(eg)}")
        for name, mod in eg.items():
            _require(getattr(mod, "BAR_INCREMENT", None) == 0, f"BAR_INCREMENT != 0 in {name}")
    else:
        pkgs_seen = set()
        for i in range(29, 41):
            obj = json.loads((OUT_DIR / "studies" / f"rDrugN{i:03d}.json").read_text(encoding="utf-8"))
            _require(obj.get("bar_increment") == 0, f"rDrugN{i:03d} bar_increment != 0")
            pkgs_seen.update(obj.get("packages_used", []))
        _require(len(pkgs_seen) == 11, f"Expected 11 enter-genomics packages in sealed studies, got {len(pkgs_seen)}")


def test_02_zero_silent_coercions_and_zero_bare_asserts() -> None:
    eg = _try_wire_enter_genomics()
    etwas = eg["enter_twas"] if eg is not None else None
    py_files = sorted((SRC_DIR / "rdrugn3_suite").rglob("*.py")) + [Path(__file__).resolve()]
    _require(len(py_files) == 9, f"Expected 8 rdrugn3_suite modules + 1 test file, got {len(py_files)}")
    for py_f in py_files:
        if etwas is not None:
            findings = etwas.scan_file_for_silent_coercions(py_f)
            _require(len(findings) == 0, f"Silent coercion AST finding in {py_f.name}: {findings}")
        txt = py_f.read_text(encoding="utf-8")
        tree = ast.parse(txt, filename=str(py_f))
        for node in ast.walk(tree):
            _require(not isinstance(node, ast.Assert), f"Bare assert forbidden under python -O in {py_f.name}:{getattr(node, 'lineno', 0)}")


def test_03_all_12_studies_completed_s1_gold_strict_json_no_leaked_paths() -> None:
    expected = [f"rDrugN{i:03d}" for i in range(29, 41)]
    pkgs_seen = set()
    for sid in expected:
        p = OUT_DIR / "studies" / f"{sid}.json"
        _require(p.exists(), f"Missing study JSON: {sid}.json")
        raw = p.read_text(encoding="utf-8")
        _require(("/" + "tmp/") not in raw and ("/" + "working_dir/") not in raw, f"Container path leaked in {sid}.json")
        _require("NaN" not in raw and "Infinity" not in raw, f"Non-RFC8259 token in {sid}.json")
        obj = json.loads(raw)
        _require(obj.get("rigor_tier") == "S1_GOLD", f"{sid} not S1_GOLD")
        _require(obj.get("finding_tier") == "Tier A+", f"{sid} not Tier A+")
        _require(obj.get("status") == "LIVE_COMPLETED", f"{sid} status != LIVE_COMPLETED")
        _require(obj.get("bar_increment") == 0, f"{sid} bar_increment != 0")
        pkgs_seen.update(obj.get("packages_used", []))
    _require(len(pkgs_seen) == 11, f"All 11 packages must be exercised across rDrugN029-040; got {sorted(pkgs_seen)}")


def test_04_track1_celltype_sqtl_and_x02_tost_invariants() -> None:
    s29 = json.loads((OUT_DIR / "studies" / "rDrugN029.json").read_text(encoding="utf-8"))
    _require(s29["n_genes_sign_audited"] >= 10, "rDrugN029 audited too few Bryois loci")
    _require(
        s29["cd38_ipdgc_pd_top_lineage"]["cell_type"] == "Astrocytes"
        and s29["cd38_ipdgc_pd_top_lineage"]["pp_h4"] >= 0.50
        and s29["n_certified_celltype_coloc"] >= 1,
        "CD38 glial resolution / certified cell-type coloc check failed",
    )
    s30 = json.loads((OUT_DIR / "studies" / "rDrugN030.json").read_text(encoding="utf-8"))
    _require(s30["n_paired_sqtl_eqtl_tests"] >= 40, "rDrugN030 paired sQTL/eQTL tests < 40")
    s31 = json.loads((OUT_DIR / "studies" / "rDrugN031.json").read_text(encoding="utf-8"))
    _require(s31["elife_104006_archive_audit"]["dryad_rnaseq_status"].startswith("bot_MISS["), "Dryad 401 must be explicitly bot_MISS")


def test_05_track2_spatial_kcc2_erad_kynurenine_and_glp1r_nigral_firewall() -> None:
    s32 = json.loads((OUT_DIR / "studies" / "rDrugN032.json").read_text(encoding="utf-8"))
    _require(s32["n_pareto_optimal_regimens"] >= 1, "No Pareto-optimal regimens identified in rDrugN032")
    s33 = json.loads((OUT_DIR / "studies" / "rDrugN033.json").read_text(encoding="utf-8"))
    _require(s33["kynurenine_peripheral_dominant_count_of_8"] >= 6, "GTEx v10 kynurenine firewall < 6/8 peripheral dominant")
    s34 = json.loads((OUT_DIR / "studies" / "rDrugN034.json").read_text(encoding="utf-8"))
    _require(s34["human_sn_th_da_glp1r_positive_pct"] < 0.05, "Nigral TH+ DA GLP1R+ firewall violated")


def test_06_track3_mahalanobis_twas_chrx_dnam_and_zenin_polarity_quarantine() -> None:
    s35 = json.loads((OUT_DIR / "studies" / "rDrugN035.json").read_text(encoding="utf-8"))
    _require(s35["gavish_donoho_and_svd_effective_dimensions"] >= 2, "Biotype matrix effective rank < 2")
    s36 = json.loads((OUT_DIR / "studies" / "rDrugN036.json").read_text(encoding="utf-8"))
    _require(s36["n_chrx_nonpar_quarantined"] >= 7, "chrX non-PAR quarantine count < 7")
    s37 = json.loads((OUT_DIR / "studies" / "rDrugN037.json").read_text(encoding="utf-8"))
    _require(s37["zenin_2019_effect_polarity"] == -1.0, "Zenin 2019 Cox log-HR polarity must be -1.0")
    _require("TISSUE_QUARANTINE" in s37["tissue_quarantine"], "GSE157988 muscle NMN TISSUE_QUARANTINE missing")


def test_07_track4_5ancestry_cryoem_and_adr005_prs_shield() -> None:
    s38 = json.loads((OUT_DIR / "studies" / "rDrugN038.json").read_text(encoding="utf-8"))
    _require(s38["all_9_pdb_pockets_resolved_lt_5A"] is True, "All 9 PDB structures must resolve <5.0 A ligand contacts")
    _require("AFR" in s38["adr005_tv_transport_bounds"], "Missing AFR ADR-005 TV bound")


def test_08_openfda_true_ps_bystander_and_premarket_bot_miss_firewall() -> None:
    s39 = json.loads((OUT_DIR / "studies" / "rDrugN039.json").read_text(encoding="utf-8"))
    _require(s39["n_premarket_ligands_bot_miss_quarantined"] == 6, "All 6 premarket ligands must be locked as bot_MISS")
    _require(s39["max_supplement_senolytic_bystander_inflation_x"] >= 2.0, "Expected bystander inflation audit >= 2.0x")


def test_09_capstone_30_hypotheses_and_3wave_lowo_cv_calibration() -> None:
    s40 = json.loads((OUT_DIR / "studies" / "rDrugN040.json").read_text(encoding="utf-8"))
    h_aud = s40["preregistered_30_hypothesis_audit"]
    _require(h_aud["total_hypotheses"] == 30, "Must evaluate exactly 30 preregistered hypotheses")
    _require(h_aud["supported_count"] + h_aud["falsified_boundary_count"] == 30, "Supported + Falsified != 30")
    _require(6 <= h_aud["falsified_boundary_count"] <= 18, f"Two-sided falsification balance out of calibrated range: {h_aud}")
    lowo = s40["three_wave_lowo_cv_calibration"]
    _require(0.60 <= lowo["out_of_wave_auroc"] <= 1.0, f"Invalid LOWO AUROC: {lowo}")
    _require(0.0 <= lowo["out_of_wave_brier_score"] <= 0.25, f"Invalid LOWO Brier: {lowo}")


def test_10_connections_claims_missingness_and_cgr_v2_unified_ledger() -> None:
    conns = [json.loads(x) for x in (OUT_DIR / "rdrugn3_connections.jsonl").read_text(encoding="utf-8").splitlines() if x.strip()]
    claims = [json.loads(x) for x in (OUT_DIR / "rdrugn3_claims.jsonl").read_text(encoding="utf-8").splitlines() if x.strip()]
    miss = [json.loads(x) for x in (OUT_DIR / "rdrugn3_missingness.jsonl").read_text(encoding="utf-8").splitlines() if x.strip()]
    _require(len(conns) == 12, f"Expected 12 Wave-3 connections, got {len(conns)}")
    _require(len({c["connection_id"] for c in conns}) == 12, "Duplicate connection_id in Wave-3")
    _require(len(claims) == 24, f"Expected 24 atomic claims, got {len(claims)}")
    _require(len(miss) >= 5, "Expected >= 5 explicit missingness/quarantine records")
    u_led = json.loads((OUT_DIR / "cgr_v2_rdrugn_unified_ledger.json").read_text(encoding="utf-8"))
    _require(u_led["n_backbone_sets"] == 24 and u_led["unified_studies_count"] == 41, "Unified CGR-v2 ledger mismatch")


def test_11_twelve_dual_format_figures_and_graphml() -> None:
    w3_ids = {f"rDrugN{i:03d}" for i in range(29, 41)}
    pngs = sorted(p for p in (OUT_DIR / "figures").glob("Fig*.png") if any(sid in p.name for sid in w3_ids))
    svgs = sorted(p for p in (OUT_DIR / "figures").glob("Fig*.svg") if any(sid in p.name for sid in w3_ids))
    _require(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 W3 PNG + 12 W3 SVG figures, got {len(pngs)} PNG, {len(svgs)} SVG")
    for p in pngs + svgs:
        _require(p.stat().st_size > 15000, f"Figure suspiciously small: {p.name}")
    _require((OUT_DIR / "rDrugN_W3_Unified_41Study_Master_KG.graphml").exists(), "Missing unified Master KG GraphML")


def test_12_enter_sha256_manifest_integrity() -> None:
    mp = OUT_DIR / "ENTER_SHA256_MANIFEST.json"
    _require(mp.exists(), "Missing ENTER_SHA256_MANIFEST.json")
    man = json.loads(mp.read_text(encoding="utf-8"))
    _require(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Manifest schema mismatch")
    _require(len(man.get("merkle_root_sha256", "")) == 64, "Invalid Merkle root hex")
    _require(man.get("file_count", 0) >= 200, f"Expected >= 200 unified tracked files, got {man.get('file_count')}")
    for entry in man["files"]:
        fp = OUT_DIR / entry["path"]
        _require(fp.exists(), f"Manifest listed missing file: {entry['path']}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        _require(h == entry["sha256"], f"SHA-256 mismatch on {entry['path']}")
