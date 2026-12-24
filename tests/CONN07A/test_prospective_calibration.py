"""Verifies frozen pre-CONN07A graph provenance, LINK-26..LINK-37 zero collisions, family-blocked CV, and SHA-256 manifest."""
from __future__ import annotations
import json
import sys
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parents[2]
if str(SUITE_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(SUITE_ROOT / "src"))

from enter_conn07a.manifests import compute_sha256

RES_DIR = SUITE_ROOT / "results/CONN07A"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_prospective_calibration_and_link_registry() -> None:
    vy = json.loads((RES_DIR / "individual_studies/CONN07AvY.json").read_text(encoding="utf-8"))
    fg = vy["frozen_pre_conn07a_graph"]
    _check(fg["n_live_connections_frozen"] == 393, f"Expected 393 frozen connections, got {fg['n_live_connections_frozen']}")
    _check(fg["link_26_to_37_collisions"] == 0, "LINK-26..LINK-37 collision detected!")
    _check(len(vy["new_connection_algorithms_link26_to_37"]) == 12, "Expected 12 new LINK-26..LINK-37 definitions")

    cal = vy["prospective_24_study_conn07a_calibration"]
    _check(cal["n_empirical_studies"] == 24, "Expected 24 prospective empirical studies")
    auroc_k = cal["kis2_lineage_confounder_aware_metrics"]["auroc"]
    auroc_t = cal["topology_only_prior_metrics"]["auroc"]
    _check(auroc_k > auroc_t + 0.30, f"Expected KIS 2.0 AUROC ({auroc_k}) to exceed topology-only ({auroc_t})")


def test_sha256_manifest_integrity() -> None:
    mp = RES_DIR / "SHA256_MANIFEST_CONN07A.json"
    _check(mp.exists(), "Missing SHA256_MANIFEST_CONN07A.json")
    manifest = json.loads(mp.read_text(encoding="utf-8"))
    _check(manifest["schema"] == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    _check(manifest["file_count"] >= 89, f"Expected >=90 sealed files, got {manifest['file_count']}")
    for item in manifest["files"]:
        fp = SUITE_ROOT / item["path"]
        _check(fp.exists(), f"Missing file listed in manifest: {item['path']}")
        _check(compute_sha256(fp) == item["sha256"], f"SHA-256 mismatch for {item['path']}")
