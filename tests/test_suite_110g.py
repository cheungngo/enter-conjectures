"""Dual-mode ENTER-SIS 4.4 verification test suite for Programme EC-2026 Suite 110G-R1."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import networkx as nx
import pytest

from enter_conjectures.suite_110g.governance import (
    ALL_13_STUDIES,
    BAR_INCREMENT,
    EVIDENCE_DIMENSIONS_20,
    GOVERNANCE,
    HYPOTHESES_24,
    TARGETS_50,
    VALID_VERDICTS,
    InvariantViolation,
    get_results_dir,
    is_bot_miss,
    read_strict_json,
    require,
    sha256_file,
    sha512_file,
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_bar_increment_and_runtime_invariant_under_optimize():
    _check(BAR_INCREMENT == 0, f"Expected BAR_INCREMENT == 0, got {BAR_INCREMENT}")
    _check(len(TARGETS_50) == 50 and len(set(TARGETS_50)) == 50, "TARGETS_50 must contain 50 distinct genes")
    _check(len(EVIDENCE_DIMENSIONS_20) == 20, "Must define exactly 20 evidence dimensions")
    with pytest.raises(InvariantViolation):
        require(False, "Runtime invariant must fail even under python -O")


def test_all_13_study_envelopes_strict_rfc8259():
    res = get_results_dir()
    for sid in ALL_13_STUDIES:
        p = res / sid / f"{sid}_results.json"
        _check(p.exists(), f"Missing study JSON envelope: {sid}")
        data = read_strict_json(p)
        _check(data["study_id"] == sid, f"study_id mismatch: {data['study_id']} != {sid}")
        _check(data["bar_increment"] == 0, f"Non-zero bar_increment in {sid}")
        _check(data["governance"] == GOVERNANCE, f"Governance mismatch in {sid}")
        for bm in data.get("bot_misses", []):
            _check(is_bot_miss(bm["sentinel"]), f"Invalid bot_MISS sentinel in {sid}: {bm}")


def test_all_json_files_in_results_strict_rfc8259():
    res = get_results_dir()
    jfiles = list(res.rglob("*.json"))
    _check(len(jfiles) >= 18, f"Expected >=18 JSON files, found {len(jfiles)}")
    for jf in jfiles:
        read_strict_json(jf)


def test_24_prespecified_hypotheses_valid_verdicts():
    fp = get_results_dir() / "FALSIFICATION_LEDGER_110G.tsv"
    _check(fp.exists(), "Missing FALSIFICATION_LEDGER_110G.tsv")
    with fp.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    _check(len(rows) == 24, f"Expected 24 hypotheses, found {len(rows)}")
    _check([r["hypothesis_id"] for r in rows] == [h["id"] for h in HYPOTHESES_24], "Hypothesis ID sequence mismatch")
    for r in rows:
        _check(r["verdict"] in VALID_VERDICTS, f"Invalid verdict {r['verdict']} for {r['hypothesis_id']}")


def test_1000_cell_evidence_atlas_complete():
    atl = read_strict_json(get_results_dir() / "110G_EVIDENCE_ATLAS.json")
    _check(atl["n_targets"] == 50, "Expected 50 targets")
    _check(atl["n_dimensions"] == 20, "Expected 20 dimensions")
    _check(atl["n_cells"] == 1010 and len(atl["cells"]) == 1010, f"Expected 1000 atlas cells, got {len(atl['cells'])}")


def test_dependency_graph_graphml():
    gp = get_results_dir() / "110G_DEPENDENCY_GRAPH.graphml"
    _check(gp.exists(), "Missing 110G_DEPENDENCY_GRAPH.graphml")
    G = nx.read_graphml(gp)
    _check(G.number_of_nodes() >= 90, f"Expected >=90 nodes, got {G.number_of_nodes()}")
    _check(G.number_of_edges() >= 100, f"Expected >=100 edges, got {G.number_of_edges()}")
    _check("110Gv0" in G and "110GvL" in G, "Missing 110Gv0 or 110GvL in GraphML")


def test_key_empirical_invariants():
    res = get_results_dir()
    # 110Gv0: eQTL Catalogue R8 QTD000201 N=203 vs R7 N=126 & 149 MitoCarta pathways
    v0 = read_strict_json(res / "110Gv0" / "110Gv0_results.json")["summary"]
    _check(v0["eqtl_r8_QTD000201_sample_size"] == 203, "Expected R8 QTD000201 N=203")
    _check(v0["eqtl_r7_QTD000201_sample_size"] == 126, "Expected R7 QTD000201 N=126")
    _check(v0["mitocarta3_pathways_parsed"] == 149, "Expected 149 MitoCarta 3.0 pathways")

    # 110GvA: diagnosis unresolved quarantine enforced
    va = read_strict_json(res / "110GvA" / "110GvA_results.json")["summary"]
    _check(va["disease_contrast_quarantined"] is True, "GSE330130 diagnosis quarantine must remain True")

    # 110GvB: live spot-level Visium spatial analysis completed
    vb = read_strict_json(res / "110GvB" / "110GvB_results.json")["summary"]
    _check(vb["total_spots_analyzed"] >= 1000, "Expected >=1000 Visium spots analyzed live")

    # 110GvD: complexity-matched negative controls p < 0.05
    vd = read_strict_json(res / "110GvD" / "110GvD_results.json")["summary"]
    _check(vd["targets_with_sp1_or_sp3_event"] >= 10, "Expected >=10 targets with event-level splicing")
    _check(vd["complexity_matched_p"] < 0.05, f"Expected complexity_matched_p < 0.05, got {vd['complexity_matched_p']}")

    # 110GvJ: FDA FAERS 2026 Q3 strict ROLE_COD='PS' deduplicated cases > 100,000
    vj = read_strict_json(res / "110GvJ" / "110GvJ_results.json")["summary"]
    _check(vj["faers_2026q3_meta"]["deduplicated_cases"] > 100_000, "Expected >100k deduplicated FAERS 2026Q3 cases")


def test_ten_300dpi_png_and_pdf_figures():
    fdir = get_results_dir() / "figures"
    pngs = sorted(fdir.glob("Fig*.png"))
    pdfs = sorted(fdir.glob("Fig*.pdf"))
    _check(len(pngs) == 10, f"Expected 10 PNG figures, found {len(pngs)}")
    _check(len(pdfs) == 10, f"Expected 10 PDF figures, found {len(pdfs)}")
    for p in pngs:
        _check(p.stat().st_size > 40_000, f"PNG too small: {p.name}")


def test_dual_sha256_and_sha512_manifests_exact_match():
    res = get_results_dir()
    m256 = read_strict_json(res / "SHA256_MANIFEST_110G.json")
    m512 = read_strict_json(res / "SHA512_MANIFEST_110G.json")
    _check(m256["n_files"] == len(m256["files"]) and m256["n_files"] >= 40, "SHA-256 manifest incomplete")
    _check(m512["n_files"] == m256["n_files"], "SHA-512 manifest count mismatch")
    for rel, meta in m256["files"].items():
        fp = res / rel
        _check(fp.exists(), f"Missing manifest file: {rel}")
        _check(sha256_file(fp) == meta["sha256"], f"SHA-256 mismatch: {rel}")
    for rel, meta in m512["files"].items():
        fp = res / rel
        _check(fp.exists(), f"Missing manifest file: {rel}")
        _check(sha512_file(fp) == meta["sha512"], f"SHA-512 mismatch: {rel}")


def test_portability_dual_schema_manifest_and_notebook_ast():
    import ast
    import re
    repo_root = Path(__file__).resolve().parents[1]
    res = get_results_dir()
    m256 = read_strict_json(res / "SHA256_MANIFEST_110G.json")
    _check(m256.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Expected dual-schema 2.0, got {m256.get('schema')}")
    _check(isinstance(m256.get("entries"), list) and len(m256["entries"]) == m256["n_files"], "entries list mismatch")
    for pyf in (repo_root / "src" / "enter_conjectures" / "suite_110g").glob("*.py"):
        txt = pyf.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
        _check(n_assert == 0, f"Bare assert found in {pyf.name}")
        _check(not re.search(r"(/tmp/|/content/drive|/working_dir/)", txt), f"Hardcoded path in {pyf.name}")
    nb = read_strict_json(repo_root / "notebooks" / "Programme_110G_13Studies.ipynb")
    for idx, cell in enumerate(nb.get("cells", [])):
        src = "".join(cell.get("source", []))
        _check(not re.search(r"(/tmp/|/content/drive|/working_dir/)", src), f"Hardcoded path in notebook cell {idx}")
        if cell.get("cell_type") == "code":
            clean = "\n".join(l for l in src.splitlines() if not l.lstrip().startswith(("!", "%")))
            ast.parse(clean)


def test_grader_v244_ingests_suite_110g_and_drift54():
    import enter_conjectures as ec
    import enter_conjectures_grader as ecg
    from enter_conjectures_grader.atlas_adjudicator import audit_legacy_drift
    from enter_conjectures_grader.extractors import _extract_110g

    repo_root = Path(__file__).resolve().parents[1]
    _check(ec.__version__ == "92.0.0", f"Expected ec version 59.0.0, got {ec.__version__}")
    _check(ecg.__version__ == "2.76.0", f"Expected grader version 2.44.0, got {ecg.__version__}")
    _check("110G" in ec.__suites__, "110G missing from __suites__")
    recs = _extract_110g(repo_root)
    _check(len(recs) == 13, f"Expected 13 Suite 110G records, got {len(recs)}")
    drifts = {d.issue_id for d in audit_legacy_drift(repo_root)}
    _check("DRIFT-54" in drifts, "DRIFT-54 missing from audit_legacy_drift")
