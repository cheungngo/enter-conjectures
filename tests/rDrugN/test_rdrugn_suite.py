#!/usr/bin/env python3
"""
Dual-Mode Verification Suite (python3 -m pytest & python3 -O -m pytest)
for Programme EC-2026 Suite rDrugN (rDrugN000 - rDrugN020, 21 Studies).
Enforces ENTER-SIS 4.4 + ENTER-KIS 2.0 with ZERO bare `assert` statements.
"""
from __future__ import annotations

import ast
import hashlib
import json
import os
from pathlib import Path
from typing import Any

import networkx as nx
import pandas as pd


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _results_root() -> Path:
    env_dir = os.environ.get("RDRUGN_OUT_DIR")
    if env_dir:
        return Path(env_dir).resolve()
    here = Path(__file__).resolve().parent
    if (here / "ENTER_SHA256_MANIFEST.json").exists():
        return here
    repo_res = Path(__file__).resolve().parents[2] / "results" / "rDrugN"
    if (repo_res / "ENTER_SHA256_MANIFEST.json").exists():
        return repo_res
    raise AssertionError("Cannot locate rDrugN_R1_Results directory; set RDRUGN_OUT_DIR.")


def _reject_non_rfc8259(const_str: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON token encountered: {const_str}")


def test_01_all_21_studies_present_and_s1_gold() -> None:
    root = _results_root()
    for i in range(21):
        sid = f"rDrugN{i:03d}"
        fp = root / "studies" / f"{sid}.json"
        _require(fp.is_file(), f"Missing study output JSON: {fp.name}")
        data = json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject_non_rfc8259)
        _require(data.get("study_id") == sid, f"Mismatched study_id in {fp.name}")
        _require(data.get("status") == "LIVE_COMPLETED", f"{sid} status != LIVE_COMPLETED")
        _require(data.get("rigor_tier") == "S1_GOLD", f"{sid} rigor_tier != S1_GOLD")
        _require(data.get("bar_increment") == 0, f"{sid} bar_increment != 0")
        _require(isinstance(data.get("verdict"), str) and len(data["verdict"]) > 40, f"{sid} empty verdict")


def test_02_strict_rfc8259_json_no_nan_or_inf() -> None:
    root = _results_root()
    json_files = list(root.rglob("*.json"))
    jsonl_files = list(root.rglob("*.jsonl"))
    _require(len(json_files) >= 23, f"Expected >=23 JSON files, found {len(json_files)}")
    _require(len(jsonl_files) >= 3, f"Expected >=3 JSONL files, found {len(jsonl_files)}")
    for jf in json_files:
        obj = json.loads(jf.read_text(encoding="utf-8"), parse_constant=_reject_non_rfc8259)
        _require(isinstance(obj, (dict, list)), f"Invalid top-level JSON in {jf.name}")
    for jlf in jsonl_files:
        lines = [ln for ln in jlf.read_text(encoding="utf-8").splitlines() if ln.strip()]
        _require(len(lines) >= 1, f"Empty JSONL file: {jlf.name}")
        for ln in lines:
            obj = json.loads(ln, parse_constant=_reject_non_rfc8259)
            _require(isinstance(obj, dict), f"Invalid JSONL row in {jlf.name}")


def test_03_all_11_enter_genomics_packages_applied() -> None:
    root = _results_root()
    ms = json.loads((root / "rDrugN_R1_Master_Summary.json").read_text(encoding="utf-8"))
    expected = {
        "enter_core", "cgr_enter", "enter_cell", "enter_spatial", "enter_coloc",
        "enter_mr", "enter_twas", "enter_ldsc", "enter_magma", "enter_fmap", "enter_prs",
    }
    observed = set()
    for i in range(21):
        st = json.loads((root / "studies" / f"rDrugN{i:03d}.json").read_text(encoding="utf-8"))
        observed.update(st.get("packages_used", []))
    _require(expected.issubset(observed), f"Missing enter-genomics packages: {expected - observed}")
    _require(ms.get("n_enter_genomics_packages_applied") == 11, "Master summary package count != 11")


def test_04_csv_tables_clean_no_lifted_string_leaks() -> None:
    root = _results_root()
    csvs = sorted((root / "tables").glob("*.csv"))
    _require(len(csvs) >= 25, f"Expected >=25 CSV tables, found {len(csvs)}")
    forbidden = ("Lifted(", "MissingSentinel(", "PValue(logp=")
    for cp in csvs:
        txt = cp.read_text(encoding="utf-8")
        for tok in forbidden:
            _require(tok not in txt, f"Wrapper string leak {tok!r} found in {cp.name}")
        df = pd.read_csv(cp)
        _require(len(df) >= 1, f"Empty table: {cp.name}")


def test_05_missingness_hygiene_zero_imputed_false() -> None:
    root = _results_root()
    miss_lines = [json.loads(l) for l in (root / "rdrugn_missingness.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    _require(len(miss_lines) >= 6, "Expected >=6 missingness ledger records")
    for rec in miss_lines:
        _require(rec.get("zero_imputed") is False, f"zero_imputed must be False in {rec}")

    faers = pd.read_csv(root / "tables" / "rDrugN020_openfda_faers_true_ps_ror_matrix.csv")
    premarket = {"ITI-333", "BASMISANIL", "2-BROMO-LSD", "LP-211"}
    sub_pre = faers[faers["drug"].isin(premarket)]
    _require(len(sub_pre) == 4, "Expected all 4 premarket drugs in FAERS table")
    for _, r in sub_pre.iterrows():
        _require(r["missingness_sentinel"] == "bot_MISS[PREMARKET_NO_FAERS]", f"Premarket sentinel violated for {r['drug']}")
        _require(pd.isna(r["true_ps_reports"]), f"Premarket drug {r['drug']} must not be zero-imputed!")


def test_06_enter_conjectures_schema_compliance() -> None:
    root = _results_root()
    claims = [json.loads(l) for l in (root / "rdrugn_claims.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    conns = [json.loads(l) for l in (root / "rdrugn_connections.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    miss = [json.loads(l) for l in (root / "rdrugn_missingness.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]

    _require(len(claims) == 21, f"Expected 21 claims, got {len(claims)}")
    _require(len(conns) == 9, f"Expected 9 prospective connections, got {len(conns)}")

    req_claim = {"claim_id", "source_study", "source_suite", "subject", "predicate", "object", "provenance"}
    for c in claims:
        _require(req_claim.issubset(c.keys()), f"Claim missing required keys: {req_claim - set(c.keys())}")
    req_conn = {"connection_id", "algorithm_id", "connection_type", "entities", "supporting_studies", "tier", "flags"}
    for c in conns:
        _require(req_conn.issubset(c.keys()), f"Connection missing required keys: {req_conn - set(c.keys())}")
    req_miss = {"missingness_id", "study_id", "suite", "bot_miss_count", "zero_imputed"}
    for m in miss:
        _require(req_miss.issubset(m.keys()), f"Missingness missing required keys: {req_miss - set(m.keys())}")


def test_07_openfda_faers_elementwise_true_ps_firewall() -> None:
    root = _results_root()
    faers = pd.read_csv(root / "tables" / "rDrugN020_openfda_faers_true_ps_ror_matrix.csv")
    obs = faers[faers["missingness_sentinel"] == "OBSERVED"]
    _require(len(obs) >= 20, f"Expected >=20 observed postmarket FAERS drugs, got {len(obs)}")
    for _, r in obs.iterrows():
        _require(float(r["true_ps_reports"]) <= float(r["sampled_reports"]), f"True-PS > sampled for {r['drug']}")
        _require(float(r["bystander_inflation_ratio"]) >= 1.0, f"Inflation ratio < 1.0 for {r['drug']}")
    valv_pos = obs[obs["drug"].isin(["CABERGOLINE", "PERGOLIDE"])]["true_ps_valvulopathy"].sum()
    _require(valv_pos >= 20, f"Expected >=20 True-PS valvulopathy events on cabergoline/pergolide, got {valv_pos}")


def test_08_singlecell_cr2_and_spatial_visium_firewalls() -> None:
    root = _results_root()
    s005 = json.loads((root / "studies" / "rDrugN005.json").read_text(encoding="utf-8"))
    pa = s005["gse283929_pseudoreplication_audit"]
    _require(pa["n_total_cells"] >= 39000, "GSE283929 cell count < 39,000")
    _require(pa["n_subtypes_naive_p_lt_005"] > pa["n_subtypes_animal_cr2_p_lt_005"], "CR2 firewall did not reduce naive pseudoreplication")

    s006 = json.loads((root / "studies" / "rDrugN006.json").read_text(encoding="utf-8"))
    _require(s006["visium_1hop_purinergic_oxphos_moran"] > 0.0 and s006["visium_1hop_p"] < 0.01, "Visium purinergic-OXPHOS spatial coupling failed")


def test_09_cross_species_s546a_and_human_sn_glp1r_walls() -> None:
    root = _results_root()
    s018 = json.loads((root / "studies" / "rDrugN018.json").read_text(encoding="utf-8"))
    align = s018["uniprot_htr2a_5_46_orthosteric_divergence"]
    _require(align["Homo_sapiens"]["residue_5_46"] == "S", "Human HTR2A 5.46 must be Ser (S242)")
    _require(align["Mus_musculus"]["residue_5_46"] == "A", "Mouse HTR2A 5.46 must be Ala (A242)")
    _require(align["Rattus_norvegicus"]["residue_5_46"] == "A", "Rat HTR2A 5.46 must be Ala (A242)")
    _require("7LD" in s018["pdb_6wgt_verified_ligand"], "6WGT live ligand audit must detect 7LD (LSD)")

    s017 = json.loads((root / "studies" / "rDrugN017.json").read_text(encoding="utf-8"))
    _require(s017["human_sn_da_neuron_glp1r_pct_positive"] < 0.02, "Human SN DA GLP1R+ rate exceeded 2% wall")
    _require(s017["rdn29_human_translation_classification"] == "SPECIES_OR_INDIRECT_CIRCUIT_CONFOUNDED", "Expected TENS-RDN-01 classification")


def test_10_figures_8_png_and_8_svg_valid() -> None:
    root = _results_root()
    pngs = sorted((root / "figures").glob("Fig*_Track*.png"))
    svgs = sorted((root / "figures").glob("Fig*_Track*.svg"))
    _require(len(pngs) == 8, f"Expected 8 PNG figures, found {len(pngs)}")
    _require(len(svgs) == 8, f"Expected 8 SVG figures, found {len(svgs)}")
    for p in pngs:
        raw = p.read_bytes()
        _require(len(raw) > 50_000 and raw[:8] == b"\x89PNG\r\n\x1a\n", f"Invalid or tiny PNG: {p.name}")
    for s in svgs:
        txt = s.read_text(encoding="utf-8")
        _require(len(txt) > 15_000 and "<svg" in txt, f"Invalid or tiny SVG: {s.name}")


def test_11_knowledge_graph_graphml_and_zero_collisions() -> None:
    root = _results_root()
    G = nx.read_graphml(root / "rdrugn_master_kg.graphml")
    _require(G.number_of_nodes() >= 35, f"Expected >=35 KG nodes, got {G.number_of_nodes()}")
    _require(G.number_of_edges() >= 50, f"Expected >=50 KG edges, got {G.number_of_edges()}")
    s020 = json.loads((root / "studies" / "rDrugN020.json").read_text(encoding="utf-8"))
    _require(s020["n_edge_collisions_with_frozen_kg"] == 0, "Detected collision with frozen enter-conjectures KG")


def test_12_sha256_manifest_and_ast_hygiene() -> None:
    root = _results_root()
    mf = json.loads((root / "ENTER_SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    _require(mf.get("schema") == "ENTER-SHA256-MANIFEST/2.0", "Invalid manifest schema version")
    entries = mf.get("entries", [])
    _require(len(entries) >= 75, f"Expected >=75 manifest entries, got {len(entries)}")
    for ent in entries:
        fp = root / ent["path"]
        _require(fp.is_file(), f"Manifest file missing: {ent['path']}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        _require(h == ent["sha256"], f"SHA-256 mismatch on {ent['path']}")
        _require(fp.stat().st_size == ent["bytes"], f"Byte size mismatch on {ent['path']}")

    # AST check: zero bare `assert` statements and zero hardcoded non-portable container paths in portable suite & test files
    src_dir = (root / "src" / "rdrugn_suite") if (root / "src" / "rdrugn_suite").is_dir() else (Path(__file__).resolve().parents[2] / "src" / "rdrugn_suite")
    py_files = [Path(__file__).resolve()] + sorted(src_dir.glob("*.py"))
    _require(len(py_files) >= 6, "Bundled src/rdrugn_suite/*.py missing from results bundle")
    wd_prefix = "/" + "working_dir" + "/"
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _require(not isinstance(node, ast.Assert), f"Bare assert statement prohibited in {pf.name}")
        _require(wd_prefix not in src, f"Non-portable container path found in {pf.name}")
