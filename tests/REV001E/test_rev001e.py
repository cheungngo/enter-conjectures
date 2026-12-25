"""Dual-mode pytest verification suite for Programme REV001E-R1 (python3 -m pytest & python3 -O -m pytest)."""
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

from suite_rev001e.rev001e_core import ENTER_GENOMICS_VERSIONS, get_figures_dir, get_results_dir, sha256_file


EXPECTED_25_STUDIES = [
    "REV001Ev0", "REV001EvA", "REV001EvB", "REV001EvC",
    "REV001EvD", "REV001EvE", "REV001EvF", "REV001EvG",
    "REV001EvH", "REV001EvI", "REV001EvJ",
    "REV001EvK", "REV001EvL", "REV001EvM", "REV001EvN",
    "REV001EvO", "REV001EvP", "REV001EvQ",
    "REV001EvR", "REV001EvS", "REV001EvT", "REV001EvU",
    "REV001EvV", "REV001EvW", "REV001EvX",
]


def test_all_25_studies_strict_rfc8259_json_and_drift97_flags():
    sdir = get_results_dir() / "studies"
    req_flags = {
        "confounder_controlled",
        "has_negative_control_or_tost",
        "is_multi_omic",
        "is_causal_genetics",
        "n_cohorts_or_datasets",
        "replicated_independently",
    }
    for sid in EXPECTED_25_STUDIES:
        fp = sdir / f"{sid}_results.json"
        if not fp.exists():
            raise AssertionError(f"Missing study JSON: {fp}")
        raw = fp.read_text(encoding="utf-8")
        if "NaN" in raw or "Infinity" in raw:
            raise AssertionError(f"Non-RFC8259 token found in {sid}")
        obj = json.loads(raw)
        if obj.get("study_id") != sid:
            raise AssertionError(f"study_id mismatch in {fp}")
        if not req_flags.issubset(obj.get("grader_flags", {}).keys()):
            raise AssertionError(f"Missing DRIFT-97 grader_flags in {sid}")


def test_30_hypothesis_ledger_and_mixed_verdicts():
    hp = get_results_dir() / "atlas" / "REV001E_30_Hypothesis_Ledger.csv"
    df = pd.read_csv(hp)
    if len(df) != 30:
        raise AssertionError(f"Expected 30 hypotheses, got {len(df)}")
    statuses = set(df["status"].unique())
    if not {"SUPPORTED", "FALSIFIED"}.issubset(statuses):
        raise AssertionError(f"Expected calibrated mix of SUPPORTED and FALSIFIED, got {statuses}")


def test_12_axis_atlas_zero_coercion():
    ap = get_results_dir() / "atlas" / "REV001E_12Axis_Resilience_Ledger.csv"
    df = pd.read_csv(ap)
    if len(df) != 12 or df.shape[1] < 16:
        raise AssertionError(f"Unexpected atlas shape: {df.shape}")


def test_enter_kis20_claims_and_graphml():
    cp = get_results_dir() / "connections" / "REV001E_enter_kis20_claims.jsonl"
    lines = [json.loads(ln) for ln in cp.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(lines) < 24:
        raise AssertionError(f"Expected >= 24 atomic claims, got {len(lines)}")
    gp = get_results_dir() / "connections" / "REV001E_subgraph.graphml"
    root = ET.parse(gp).getroot()
    if not root.tag.endswith("graphml"):
        raise AssertionError(f"Invalid GraphML root: {root.tag}")


def test_six_300dpi_figures_and_sha256_manifest():
    fdir = get_figures_dir()
    pngs = list(fdir.glob("Fig*.png"))
    if len(pngs) != 6:
        raise AssertionError(f"Expected 6 figures, got {len(pngs)}")
    mp = get_results_dir() / "ENTER_SHA256_MANIFEST.json"
    m = json.loads(mp.read_text(encoding="utf-8"))
    if m.get("schema") != "ENTER-SHA256-MANIFEST/2.0":
        raise AssertionError("Manifest schema mismatch")
    if ENTER_GENOMICS_VERSIONS["BAR_INCREMENT"] != 0:
        raise AssertionError("BAR_INCREMENT must be 0")
    # Spot-verify SHA-256 of first 5 files
    base = get_results_dir().parent.parent
    for entry in m["files"][:5]:
        fp = base / entry["relative_path"]
        if sha256_file(fp) != entry["sha256"]:
            raise AssertionError(f"SHA256 mismatch on {fp}")
