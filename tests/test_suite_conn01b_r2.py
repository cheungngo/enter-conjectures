"""Dual-mode (python3 & python3 -O) verification suite for Suite CONN01B-R2 (v2.0.0, enter-conjectures v100.0.0).

Zero bare asserts: all checks use explicit RuntimeError guards via _check().
"""

from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS = REPO_ROOT / "results" / "CONN01B_R2"
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_conn01b_r2"

EXPECTED_STUDIES = [
    "CONN01Bv0",
    "CONN01BvA",
    "CONN01BvB",
    "CONN01BvC",
    "CONN01BvD",
    "CONN01BvE",
    "CONN01BvF",
    "CONN01BvG",
    "CONN01BvH",
    "CONN01BvI",
    "CONN01BvJ",
    "CONN01BvK",
    "CONN01BvH_R2",
]


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _load_strict_json(path: Path):
    def _reject(val: str):
        raise ValueError(f"Non-RFC8259 constant {val!r} in {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def test_conn01b_r2_repo_versions_and_registry() -> None:
    import enter_conjectures
    from enter_conjectures_grader import __version__ as grader_version

    _check(enter_conjectures.__version__ == "116.0.0", f"Expected repo v100.0.0, got {enter_conjectures.__version__}")
    _check(grader_version == "2.100.0", f"Expected grader v2.84.0, got {grader_version}")
    _check("CONN01B" in enter_conjectures.__suites__, "CONN01B missing from __suites__")
    _check(len(enter_conjectures.__suites__) == 104, f"Expected 90 suites, got {len(enter_conjectures.__suites__)}")


def test_conn01b_r2_all_13_study_jsons_strict_rfc8259() -> None:
    for sid in EXPECTED_STUDIES:
        p = RESULTS / "studies" / f"{sid}.json"
        _check(p.is_file(), f"Missing study ledger: {p}")
        data = _load_strict_json(p)
        _check(data.get("study_id") == sid, f"study_id mismatch in {p}: {data.get('study_id')} != {sid}")
        _check(data.get("status") == "SUPPORTED", f"Unexpected status in {sid}: {data.get('status')}")


def test_conn01b_r2_sha256_manifest_dual_schema_and_file_integrity() -> None:
    m1 = _load_strict_json(RESULTS / "SHA256_MANIFEST_CONN01B_R2.json")
    m2 = _load_strict_json(RESULTS / "sha256_manifest.json")
    _check(m1 == m2, "SHA256_MANIFEST_CONN01B_R2.json and sha256_manifest.json differ")
    _check(m1.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m1.get('schema')}")
    _check(m1["sha256_by_path"] == m1["checksums"] == m1["files"], "Dual-schema checksum maps are not identical")
    _check(m1["file_count"] == 74, f"Expected 74 sealed artifacts, got {m1['file_count']}")
    for rel, expected_sha in m1["sha256_by_path"].items():
        fp = RESULTS / rel
        _check(fp.is_file(), f"Manifest references missing file: {rel}")
        actual_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
        _check(actual_sha == expected_sha, f"SHA-256 mismatch for {rel}")


def test_conn01b_r2_empirical_anchors_vI_vJ_vK() -> None:
    vi = _load_strict_json(RESULTS / "studies" / "CONN01BvI.json")
    ov = vi["gtex_v8_49tissue_overview"]
    _check(ov["n_independent_conditional_signals"] == 20, f"Expected 20 GTEx signals, got {ov['n_independent_conditional_signals']}")
    _check(len(ov["whole_blood_conditional_signals"]) == 2, "Expected 2 Whole_Blood ORAI1 eQTLs")
    _check(ov["pancreas_conditional_signals"][0]["snpId"] == "rs4760125", "Expected Pancreas rank-1 rs4760125")

    vj = _load_strict_json(RESULTS / "studies" / "CONN01BvJ.json")
    _check(vj.get("closed_bot_miss") == "bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]", "Missing closed_bot_miss declaration")
    sc = vj["gse155468_aorta_scrna"]
    _check(sc["n_donors"] == 11 and sc["total_qc_cells"] >= 48000, f"Unexpected GSE155468 counts: {sc}")
    _check(sc["pseudobulk_ccdc71l_orai1_celltype_adj_rho"] > 0.25, "Expected positive cell-type-adjusted rho")
    ox = vj["oxphos_10k_robustness_upgrade"]["summary"]
    _check(ox["n_permutations"] == 10000 and ox["oxphos_all_mann_whitney_p"] < 1e-15, "Unexpected OXPHOS 10k MW p-value")

    vk = _load_strict_json(RESULTS / "studies" / "CONN01BvK.json")
    by_drug = {r["drug_name"]: r for r in vk["faers_indication_matched_counts"]}
    for pre in ("ZEGOCRACTIN", "GC7"):
        val = by_drug[pre]["faers_true_ps_total"]
        _check(isinstance(val, str) and val.startswith("bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:"), f"Zero-imputation violation for {pre}: {val}")
    rors = {(r["test_drug"], r["endpoint"]): r for r in vk["faers_disproportionality_ror"]}
    _check(rors[("DEFERIPRONE", "CARDIOMYOPATHY")]["ror"] > 2.0, "Expected elevated Deferiprone Cardiomyopathy ROR")
    _check(rors[("CICLOPIROX", "CARDIAC FAILURE")]["ror"] > 2.0, "Expected elevated Ciclopirox Cardiac Failure ROR")


def test_conn01b_r2_package_ast_portability_and_cli() -> None:
    py_files = sorted(SRC_DIR.glob("*.py"))
    _check(len(py_files) == 8, f"Expected 8 modules in suite_conn01b_r2, got {len(py_files)}")
    forbidden = ["/tmp/", "/content/", "drive/MyDrive", "/working_dir/"]
    for pf in py_files:
        src = pf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pf))
        for node in ast.walk(tree):
            _check(not isinstance(node, ast.Assert), f"Bare assert found in {pf.name}:{getattr(node, 'lineno', 0)}")
        for tok in forbidden:
            _check(tok not in src, f"Forbidden path token {tok!r} in {pf.name}")

    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "studies" / "CONN01B_R2_run_suite.py"), "--verify", "--summary"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    _check(res.returncode == 0, f"CONN01B_R2_run_suite.py failed: {res.stderr}")
    _check("Verified 13 studies and 74 SHA-256 manifest entries" in res.stdout, f"Unexpected CLI output: {res.stdout}")


def test_conn01b_r2_tables_figures_claims_and_docs() -> None:
    tables = list((RESULTS / "tables").glob("*.csv"))
    pngs = list((RESULTS / "figures").glob("*.png"))
    svgs = list((RESULTS / "figures").glob("*.svg"))
    _check(len(tables) == 23, f"Expected 23 CSV tables, got {len(tables)}")
    _check(len(pngs) == 18 and len(svgs) == 18, f"Expected 18 PNG + 18 SVG figures, got {len(pngs)}+{len(svgs)}")
    _check((RESULTS / "CONN01B_R2_knowledge_graph.graphml").is_file(), "Missing CONN01B_R2_knowledge_graph.graphml")
    claims_p = RESULTS / "CONN01B_R2_enter_connections_claims.jsonl"
    lines = [json.loads(ln) for ln in claims_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    _check(len(lines) == 6, f"Expected 6 ENTER-KIS 1.1 claims, got {len(lines)}")
    _check((REPO_ROOT / "docs" / "Suite_CONN01B_R2_Master_Summary.md").is_file(), "Missing Suite_CONN01B_R2_Master_Summary.md")
    _check((REPO_ROOT / "docs" / "AUDIT_CONN01B_R2_v100.md").is_file(), "Missing AUDIT_CONN01B_R2_v100.md")


def test_conn01b_r2_grader_v284_drift94_and_connections() -> None:
    df_s = pd.read_csv(REPO_ROOT / "results" / "grader" / "study_grades_2306.csv")
    _check(len(df_s) == 2306, f"Expected 1906 studies, got {len(df_s)}")
    c1b = df_s[df_s["suite"] == "CONN01B"]
    _check(len(c1b) == 13, f"Expected 13 CONN01B graded studies (9 R1 + 4 R2), got {len(c1b)}")
    _check((c1b["rigor_tier"] == "S1_GOLD").all(), "All 13 CONN01B studies must be S1_GOLD")

    drift = _load_strict_json(REPO_ROOT / "results" / "grader" / "legacy_drift_audit.json")
    items = drift.get("issues", [])
    _check(len(items) == 110, f"Expected 94 drift records, got {len(items)}")
    d94 = [x for x in items if x.get("issue_id") == "DRIFT-94"]
    _check(len(d94) == 1 and d94[0].get("severity") == "RESOLVED", "DRIFT-94 missing or not RESOLVED")

    rm = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    _check("version: 116.0.0" in rm, "README.md YAML version != 100.0.0")
    _check("total_studies: 2306" in rm, "README.md YAML total_studies != 1906")
    _check("total_suites: 104" in rm, "README.md YAML total_suites != 90")
    _check("## Suite `CONN01B`" in rm, "README.md missing Suite CONN01B section")

    prov = _load_strict_json(REPO_ROOT / "connections" / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2306 and prov["counts"]["suites"] == 104, "Connections snapshot counts mismatch")
