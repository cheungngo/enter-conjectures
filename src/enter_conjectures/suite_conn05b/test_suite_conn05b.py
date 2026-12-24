import os
import tempfile
#!/usr/bin/env python3
"""
Dual-Mode Verification Suite for Programme EC-2026 Suite CONN05B (CONN05B-R1).
Zero bare asserts: passes identically under `python3 -m pytest` and `python3 -O -m pytest`.
"""
import hashlib
import json
import math
from pathlib import Path
import networkx as nx
import pytest

RES = Path(os.environ.get("CONN05B_RESULTS_DIR", str(Path(tempfile.gettempdir()) / "conn05b_results")))
STUDY_IDS = ["CONN05Bv0", "CONN05BvA", "CONN05BvB", "CONN05BvC", "CONN05BvD", "CONN05BvE", "CONN05BvF", "CONN05BvG", "CONN05BvH"]

def check(cond, msg):
    if not cond:
        pytest.fail(msg)

def _walk_no_nan(obj, path="root"):
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            pytest.fail(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _walk_no_nan(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            _walk_no_nan(v, f"{path}[{idx}]")

def test_01_all_nine_studies_supported_and_rfc8259():
    for sid in STUDY_IDS:
        p = RES / "studies" / f"{sid}.json"
        check(p.exists(), f"Missing study JSON: {p}")
        data = json.loads(p.read_text(encoding="utf-8"))
        _walk_no_nan(data, sid)
        check(data.get("status") == "SUPPORTED", f"{sid} status != SUPPORTED")

def test_02_xci_and_tens0017_tens0035_gates():
    v0 = json.loads((RES / "studies" / "CONN05Bv0.json").read_text())
    check(v0["xci_all_chrX"] is True and v0["xci_proliferation_overlap_count"] == 0, "XCI registry gate failed")
    vD = json.loads((RES / "studies" / "CONN05BvD.json").read_text())
    check(vD["n_lineages_female_xci_enriched"] == 7, f"Expected 7/7 lineages XCI-enriched, got {vD['n_lineages_female_xci_enriched']}")
    vE = json.loads((RES / "studies" / "CONN05BvE.json").read_text())
    isg15 = [r for r in vE["records"] if r["gene_set"] == "Gene_ISG15"][0]
    check(isg15["p_age_prolif_adj"] < 0.001, "ISG15 proliferation-adjusted aging gate failed")

def test_03_faers_missing_as_zero_guard():
    vG = json.loads((RES / "studies" / "CONN05BvG.json").read_text())
    gsk = [d for d in vG["drugs_audited"] if d["drug_name"] == "GSK-J4"][0]
    check(isinstance(gsk["faers_true_ps_total"], str) and gsk["faers_true_ps_total"].startswith("bot_MISS"), "GSK-J4 must be bot_MISS")
    col = [d for d in vG["drugs_audited"] if d["drug_name"] == "COLCHICINE"][0]
    check(isinstance(col["faers_true_ps_total"], int) and col["faers_true_ps_total"] > 0, "Colchicine True-PS missing")

def test_04_twelve_dual_format_figures():
    pngs = sorted((RES / "figures").glob("Fig*.png"))
    svgs = sorted((RES / "figures").glob("Fig*.svg"))
    check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG+SVG pairs, got {len(pngs)}/{len(svgs)}")
    for f in pngs + svgs:
        check(f.stat().st_size > 1000, f"Figure too small: {f}")

def test_05_graphml_kg_and_claims():
    G = nx.read_graphml(RES / "CONN05B_SexBioenergetics_Vascular_KG.graphml")
    check(G.number_of_nodes() >= 15 and G.number_of_edges() >= 9, "KG too small")
    lines = [json.loads(ln) for ln in (RES / "CONN05B_claims.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    check(len(lines) == 8, f"Expected 8 claims, got {len(lines)}")

def test_06_dual_schema_sha256_manifest():
    m = json.loads((RES / "SHA256_MANIFEST_CONN05B.json").read_text(encoding="utf-8"))
    check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Wrong manifest schema")
    check(len(m["files"]) == len(m["entries"]) == m["n_files"], "Dual-schema count mismatch")
    for rel, expected_sha in m["files"].items():
        fp = RES / rel
        check(fp.exists(), f"Missing manifest file: {rel}")
        check(hashlib.sha256(fp.read_bytes()).hexdigest() == expected_sha, f"SHA-256 mismatch: {rel}")
