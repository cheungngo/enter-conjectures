"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN05C-R1 (v1.0.0, enter-conjectures v106.0.0).

Zero bare asserts: all checks use explicit RuntimeError guards via _check().
"""

from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import networkx as nx
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "CONN05C"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn05c"

EXPECTED_STUDIES = [f"CONN05Cv{s}" for s in ["0", "A", "B", "C", "D", "E", "F", "G", "H"]]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_conn05c_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "116.0.0", f"Expected repo v106.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.100.0", f"Expected grader v2.90.0, got {grader_version}")
    _check("CONN05C" in enter_conjectures.__suites__, "CONN05C missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 104, f"Expected 96 suites, got {len(enter_conjectures.__suites__)}")


def test_conn05c_all_9_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")


def test_conn05c_dual_schema_manifest_and_sha256() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_CONN05C.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN05C.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["hashes"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 43, f"Expected 43 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_conn05c_empirical_anchors_5ancestry_closures_link10_faers() -> None:
    v0 = _load_strict_json(RESULTS / "studies" / "CONN05Cv0.json")
    vA = _load_strict_json(RESULTS / "studies" / "CONN05CvA.json")
    vB = _load_strict_json(RESULTS / "studies" / "CONN05CvB.json")
    vC = _load_strict_json(RESULTS / "studies" / "CONN05CvC.json")
    vD = _load_strict_json(RESULTS / "studies" / "CONN05CvD.json")
    vE = _load_strict_json(RESULTS / "studies" / "CONN05CvE.json")
    vF = _load_strict_json(RESULTS / "studies" / "CONN05CvF.json")
    vG = _load_strict_json(RESULTS / "studies" / "CONN05CvG.json")

    _check(v0["n_gtex_v8_mapped"] == 16 and v0["n_bot_miss"] == 0, "Registry must map 16/16 genes with 0 bot_MISS")
    _check(set(vA["loci"].keys()) == {"OAS1", "SRL"}, "CONN05CvA must cover OAS1 and SRL")
    _check(vB["n_loci"] == 12 and vB["n_afr_decay_flagged"] == 5 and vB["n_portable_5pop"] == 6, "CONN05CvB 12-locus split mismatch")
    _check(set(vC["kis20_closures"].keys()) == {"HYP-EC-0038_SARM1", "HYP-EC-0027_C9orf72"}, "CONN05CvC closures mismatch")
    _check(set(vD["kis20_closures"].keys()) == {"HYP-EC-0022_ABAT", "HYP-EC-0033_HDAC1"}, "CONN05CvD closures mismatch")
    _check(vE["n_total_records"] == 552 and vE["kis02_zero_imputation_compliance_pct"] == 100.0, "CONN05CvE LINK-10 KIS-02 compliance mismatch")
    _check(vF["n_tissues"] == 54 and vF["n_genes"] == 16, "CONN05CvF 54-tissue x 16-gene atlas mismatch")
    _check(set(vG["openfda_faers_true_ps"].keys()) == {"VALPROIC ACID", "VIGABATRIN", "VORINOSTAT", "DSRM-3716"}, "CONN05CvG FAERS drugs mismatch")
    _check("bot_MISS" in json.dumps(vG["openfda_faers_true_ps"]["DSRM-3716"]), "DSRM-3716 must be preserved as explicit bot_MISS")


def test_conn05c_package_notebook_ast_portability_and_cli() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) == 4, f"Expected 4 modules in suite_conn05c, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    nb_txt = (REPO_ROOT / "notebooks" / "Programme_CONN05C_9Studies.ipynb").read_text(encoding="utf-8")
    for tok in forbidden:
        _check(tok not in nb_txt, f"Forbidden path token {tok!r} in Programme_CONN05C_9Studies.ipynb")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN05C_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN05C_run_suite.py failed: {res.stderr}")
    _check("Verified 9 studies and 43 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn05c_tables_figures_kg_claims_and_docs() -> None:
    tables = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    svgs = list((RESULTS / "figures").glob("*.svg"))
    _check(len(tables) == 7, f"Expected 7 CSV tables, got {len(tables)}")
    _check(len(pngs) == 12 and len(svgs) == 12, f"Expected 12 PNG + 12 SVG figures, got {len(pngs)}+{len(svgs)}")
    G = nx.read_graphml(RESULTS / "CONN05C_5Ancestry_TensionClosure_KG.graphml")
    _check(G.number_of_nodes() >= 10 and G.number_of_edges() >= 10, "KG must have >=10 nodes and edges")

    claims_p = RESULTS / "CONN05C_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 7, f"Expected 7 ENTER-KIS 2.0 claims, got {len(lines)}")
    _check(all(c.get("suite_id") == "CONN05C" and c.get("kis_version") == "2.0" for c in lines), "Claims missing ENTER-KIS 2.0 metadata")
    _check((REPO_ROOT / "docs" / "Suite_CONN05C_Master_Summary.md").is_file(), "Missing Suite_CONN05C_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN05C_v105.md").is_file(), "Missing AUDIT_CONN05C_v105.md")


def test_conn05c_grader_v289_drift99_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2306.csv")
    _check(len(df_s) == 2306, f"Expected 1960 studies, got {len(df_s)}")
    c5c = df_s[df_s["suite"] == "CONN05C"]
    _check(len(c5c) == 9, f"Expected 9 CONN05C graded studies, got {len(c5c)}")
    _check((c5c["rigor_tier"] == "S1_GOLD").all(), "All 9 CONN05C studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 110, f"Expected 100 drift records, got {len(items)}")
    d99 = [x for x in items if x.get("issue_id") == "DRIFT-99"]
    _check(len(d99) == 1 and d99[0].get("severity") == "RESOLVED", "DRIFT-99 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 116.0.0" in rm, "README.md YAML version != 106.0.0")
    _check("total_studies: 2306" in rm, "README.md YAML total_studies != 1960")
    _check("total_suites: 104" in rm, "README.md YAML total_suites != 96")
    _check("## Suite `CONN05C`" in rm, "README.md missing Suite CONN05C section")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2306 and prov["counts"]["suites"] == 104, "Connections snapshot counts mismatch")
