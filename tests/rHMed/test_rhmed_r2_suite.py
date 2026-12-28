"""Dual-mode (-O safe) verification tests for Suite rHMed (rHMed_ALL_R2, rHMed001-rHMed100)."""

from __future__ import annotations

import ast
import hashlib
import json
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = REPO_ROOT / "results" / "rHMed"
STUDIES_DIR = RES_DIR / "studies"
FIG_DIR = RES_DIR / "figures"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def test_01_r2_all_100_studies_s1_gold():
    files = sorted(p.name for p in STUDIES_DIR.glob("rHMed*.json"))
    _check(len(files) == 300, f"Expected 100 study JSONs, got {len(files)}")
    for i in range(1, 101):
        d = json.loads((STUDIES_DIR / f"rHMed{i:03d}.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(d.get("revision") in ("R2", "W1_R3", "W2_R2", "W3_R1", None) or d.get("wave") in ("W1_R3", "W2_R2", "W3_R1"), f"rHMed{i:03d} revision={d.get('revision', d.get('wave'))}")
        _check(d["grade"] == "S1_GOLD_A+", f"rHMed{i:03d} grade={d['grade']}")
        _check(d["public_data_only"] is True, f"rHMed{i:03d} public_data_only not True")
        _check(d["missing_as_zero"] is False, f"rHMed{i:03d} missing_as_zero not False")
        _check(d["bar_increment"] == 0, f"rHMed{i:03d} bar_increment={d['bar_increment']}")
        _check(len(d["enter_genomics_packages_invoked"]) == 11, f"rHMed{i:03d} pkg count != 11")


def test_02_r2_all_11_packages_on_all_100_studies():
    s = json.loads((RES_DIR / "rHMed_R2_suite_summary.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(s["all_11_pkgs_on_all_100_studies"] is True, "all_11_pkgs_on_all_100_studies not True")
    _check(s["n_packages_exercised"] == 11, f"n_packages_exercised={s['n_packages_exercised']}")


def test_03_r2_expanded_gtex_eqtls_and_sqtls():
    s = json.loads((RES_DIR / "rHMed_R2_suite_summary.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(s["total_live_gtex_eqtls"] >= 13200, f"total_live_gtex_eqtls={s['total_live_gtex_eqtls']}")
    _check(s["total_live_gtex_sqtls"] >= 1320, f"total_live_gtex_sqtls={s['total_live_gtex_sqtls']}")


def test_04_r2_opentargets_100pct_coverage():
    s = json.loads((RES_DIR / "rHMed_R2_suite_summary.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(s["opentargets_coverage"] == "136/136", f"opentargets_coverage={s['opentargets_coverage']}")


def test_05_r2_mitocarta3_enrichment_bh_significant():
    mc = json.loads((RES_DIR / "rHMed_R2_mitocarta3_enrichment.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(len(mc) > 0, "Empty MitoCarta3 enrichment list")
    _check(mc[0]["pathway"] == "NAD_biosynthesis_and_metabolism", f"Top pathway={mc[0]['pathway']}")
    _check(mc[0]["q_bh"] < 0.05, f"Top q_bh={mc[0]['q_bh']}")


def test_06_r2_pareto_frontier_nonempty():
    s = json.loads((RES_DIR / "rHMed_R2_suite_summary.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check("artemisinin" in s["pareto_optimal_phytochemicals"], "artemisinin missing from Pareto frontier")


def test_07_r2_loto_cv_calibration_logged():
    cv = json.loads((RES_DIR / "rHMed_R2_loto_cv_calibration.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(cv["n_studies"] == 100, f"n_studies={cv['n_studies']}")
    _check(0.0 <= cv["loto_cv_brier_score"] <= 1.0, f"brier={cv['loto_cv_brier_score']}")


def test_08_r2_zero_kg_collisions():
    kg = json.loads((RES_DIR / "rHMed_R2_kg_merge_edges.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(kg["n_edges"] == 100 and kg["upstream_ec_v113_edges"] == 468, "Unexpected KG edge counts")
    _check(all(e["collision_free"] is True for e in kg["edges"]), "KG collision detected")


def test_09_r2_uniprot_htr2a_species_divergence():
    s = json.loads((RES_DIR / "rHMed_R2_suite_summary.json").read_text(encoding="utf-8"), parse_constant=_reject_constant)
    _check(s["uniprot_htr2a_check"] == {"human": "S", "mouse": "A", "rat": "A"}, "Unexpected HTR2A check")


def test_10_r2_six_figures_generated():
    expected = [
        "fig1_r2_100_package_coverage.png",
        "fig2_r2_pharmacovigilance_true_ps.png",
        "fig3_r2_chembl_pareto_solvent.png",
        "fig4_r2_gtex_tissue_heatmap.png",
        "fig5_r2_gtex_eqtl_vs_sqtl.png",
        "fig6_r2_mitocarta_and_lotocv.png",
    ]
    for fn in expected:
        fp = FIG_DIR / fn
        _check(fp.is_file() and fp.stat().st_size > 20000, f"Figure missing or too small: {fn}")


def test_11_normalized_claims_and_tri_schema_manifest():
    claims_p = RES_DIR / "rHMed_enter_connections_claims.jsonl"
    _check(claims_p.is_file(), "Missing rHMed_enter_connections_claims.jsonl")
    rows = [json.loads(ln, parse_constant=_reject_constant) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(rows) == 300, f"Expected 100 normalized claims, got {len(rows)}")
    for r in rows:
        _check(r.get("suite_id") == "rHMed" and r.get("source_suite") == "rHMed" and r.get("kis_version") == "2.0", f"Unnormalized claim: {r.get('claim_id')}")

    for mname in ("SHA256_MANIFEST_rHMed.json", "sha256_manifest.json", "ENTER_SHA256_MANIFEST.json"):
        mp = RES_DIR / mname
        _check(mp.is_file(), f"Missing manifest {mname}")
        m = json.loads(mp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Bad schema in {mname}")
        _check(len(m["sha256_by_path"]) == 365, f"Expected 115 sealed files in {mname}, got {len(m['sha256_by_path'])}")
        for rel, exp in m["sha256_by_path"].items():
            actual = hashlib.sha256((RES_DIR / rel).read_bytes()).hexdigest()
            _check(actual == exp, f"SHA-256 mismatch on {rel}")


def test_12_src_rhmed_suite_ast_and_path_hygiene():
    pkg_dir = REPO_ROOT / "src" / "rhmed_suite"
    _check(pkg_dir.is_dir(), "Missing src/rhmed_suite/")
    forbidden = ["/content/", "/working_dir/", "/tmp/", "drive/MyDrive", "file:///"]
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in src/rhmed_suite/, got {len(py_files)}")
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        bare_asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(len(bare_asserts) == 0, f"Bare asserts in {pyf.name}: {bare_asserts}")
        for tok in forbidden:
            _check(tok not in txt, f"Forbidden path token {tok!r} in {pyf.name}")
