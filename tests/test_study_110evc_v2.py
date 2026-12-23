"""Dual-mode pytest suite for Study 110EvC v2.0 (zero bare assert statements; python3 -O safe)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_110e.study_110evc_v2.io_stream import sha256_file

RESULTS_DIR = ROOT / "results" / "110E" / "110EvC_v2"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_sha256_manifest_integrity() -> None:
    man_path = RESULTS_DIR / "SHA256_MANIFEST_110EvC_v2.json"
    _check(man_path.is_file(), "Missing SHA256_MANIFEST_110EvC_v2.json")
    man = json.loads(man_path.read_text(encoding="utf-8"))
    mapping = man.get("sha256", {})
    _check(len(mapping) >= 14, f"Expected >=14 sealed artifacts, got {len(mapping)}")
    for rel, expected in mapping.items():
        fp = RESULTS_DIR / rel
        _check(fp.is_file(), f"Sealed file missing: {rel}")
        actual = sha256_file(fp)
        _check(actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}")


def test_strict_rfc8259_json_no_nan_tokens() -> None:
    for jf in RESULTS_DIR.glob("*.json"):
        raw = jf.read_text(encoding="utf-8")
        for tok in ("NaN", "Infinity", "-Infinity"):
            _check(tok not in raw, f"Forbidden non-RFC8259 token {tok!r} in {jf.name}")
        json.loads(raw)


def test_enter_genomics_wired_and_governance_invariants() -> None:
    res = json.loads((RESULTS_DIR / "110EvC_v2_result.json").read_text(encoding="utf-8"))
    _check(res["enter_genomics_wiring"]["enter_genomics_wired"] is True, "enter-genomics must be wired")
    _check(res["governance"]["public_data_only"] is True, "public_data_only must be True")
    _check(res["governance"]["synthetic_biological_observations"] is False, "synthetic data forbidden")
    _check(res["governance"]["bar_increment"] == 0, "BAR_INCREMENT must be 0")
    _check(res["dataset_witness"]["n_nuclei"] == 121881, "Expected 121,881 lumbar nuclei")
    _check(res["dataset_witness"]["n_genes"] == 36601, "Expected 36,601 genes")
    _check(res["dataset_witness"]["sha256_matches_110e_r2"] is True, "h5ad SHA-256 must match 110E-R2")


def test_donor_diagnosis_resolution_and_motor_neuron_dominance_firewall() -> None:
    res = json.loads((RESULTS_DIR / "110EvC_v2_result.json").read_text(encoding="utf-8"))
    cov = res["covariate_balance"]
    _check(cov["n_donors_total"] == 20, "Expected 20 unique donors")
    _check(cov["n_als"] == 11 and cov["n_control"] == 9, "Expected 11 ALS and 9 Control donors")
    _check(cov["n_limb_als"] == 6 and cov["n_bulbar_als"] == 5, "Expected 6 Limb and 5 Bulbar ALS donors")
    mn = res["cell_type_dominance"]["Motor Neurons"]
    _check(mn["top_donor"] == "NY7149", f"Expected NY7149 top MN donor, got {mn['top_donor']}")
    _check(mn["donor_dominated_flag"] is True, "Motor Neurons must be flagged donor-dominated")
    _check(mn["top_donor_share"] > 0.70, "NY7149 must exceed 70% share of Motor Neurons")


def test_kitagawa_and_gene_universe_coverage() -> None:
    kit = pd.read_csv(RESULTS_DIR / "KITAGAWA_DECOMPOSITION_110EvC_v2.tsv", sep="\t")
    _check(len(kit) == 32, f"Expected 32 modules (ALS20 + CGR12) in Kitagawa table, got {len(kit)}")
    # Exact Kitagawa additivity check: intrinsic + composition + interaction ~= total_shift
    diff = (kit["intrinsic_state_effect"] + kit["composition_effect"] + kit["interaction_effect"] - kit["total_shift"]).abs()
    _check(float(diff.max()) < 1e-6, f"Kitagawa additivity violated: max diff={float(diff.max())}")
    res = json.loads((RESULTS_DIR / "110EvC_v2_result.json").read_text(encoding="utf-8"))
    certs = res["gene_universe_certificates"]
    _check(len(certs) == 32, "Expected 32 GeneUniverseCertificates")
    _check(all(c["coverage_adequate"] for c in certs), "All 32 ALS20+CGR12 modules should pass coverage >=0.50")


def test_compositional_and_pseudobulk_tables_populated() -> None:
    comp = pd.read_csv(RESULTS_DIR / "COMPOSITIONAL_SHIFTS_110EvC_v2.tsv", sep="\t")
    _check(len(comp) == 30, f"Expected 9 Cell_Types + 21 Cell_Subtypes = 30 rows, got {len(comp)}")
    pb = pd.read_csv(RESULTS_DIR / "PSEUDOBULK_MODULES_110EvC_v2.tsv", sep="\t")
    _check(len(pb) >= 32 * 6, f"Expected >=192 pseudobulk rows, got {len(pb)}")
    niche = pd.read_csv(RESULTS_DIR / "PAIRED_NICHE_CONTRASTS_110EvC_v2.tsv", sep="\t")
    _check(len(niche) == 17, f"Expected 17 paired niche contrasts, got {len(niche)}")
    t35 = pd.read_csv(RESULTS_DIR / "TARGET35_CELLTYPE_ATLAS_110EvC_v2.tsv", sep="\t")
    _check(t35["target_gene"].nunique() == 35, "Expected all 35 priority targets in atlas")


def test_falsification_ledger_and_figures() -> None:
    fl = json.loads((RESULTS_DIR / "FALSIFICATION_LEDGER_110EvC_v2.json").read_text(encoding="utf-8"))
    _check(len(fl["hypotheses"]) == 12, f"Expected 12 hypotheses, got {len(fl['hypotheses'])}")
    h02 = next(h for h in fl["hypotheses"] if h["id"] == "H110EvC_02")
    _check(h02["verdict"] == "CONTRADICTED", "H110EvC_02 (MN balance) must be CONTRADICTED")
    fig_dir = RESULTS_DIR / "figures"
    pngs = sorted(fig_dir.glob("Fig*.png"))
    _check(len(pngs) == 6, f"Expected 6 publication-grade PNG figures, got {len(pngs)}")
    for p in pngs:
        _check(p.stat().st_size > 20_000, f"Figure too small / corrupted: {p.name}")


def test_8_110evc_v2_portability_dual_manifest_and_grader_v243() -> None:
    import ast
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "77.0.0", f"Expected v58.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.61.0", f"Expected grader v2.43.0, got {grader_version}")

    pkg_dir = ROOT / "src" / "enter_conjectures" / "suite_110e" / "study_110evc_v2"
    py_files = sorted(pkg_dir.glob("*.py"))
    _check(len(py_files) == 8, f"Expected 8 study_110evc_v2 modules, got {len(py_files)}")
    for py in py_files:
        txt = py.read_text(encoding="utf-8")
        ast.parse(txt)
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden path {bad!r} in {py.name}")

    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_110EvC_v2.json").read_text(encoding="utf-8"))
    _check(man.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Missing dual-schema tag")
    _check(man.get("n_files") == 15 and len(man.get("sha256", {})) == 15, "Dual-schema count mismatch")

    drifts = json.loads((ROOT / "results" / "grader" / "legacy_drift_audit.json").read_text(encoding="utf-8"))["issues"]
    _check("DRIFT-53" in {d["issue_id"] for d in drifts}, "DRIFT-53 missing from legacy_drift_audit.json")
    _check(len(drifts) >= 66, f"Expected >= 66 drift issues, got {len(drifts)}")
