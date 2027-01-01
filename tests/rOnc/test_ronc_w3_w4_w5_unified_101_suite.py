"""Dual-mode (-O safe) verification tests for Suite rOnc Waves 3-5 Unified 101-Study Century Atlas (v149.0.0, DRIFT-119)."""

from __future__ import annotations

import ast
import hashlib
import json
import sqlite3
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from enter_conjectures.suite_ronc import EXPECTED_STUDIES, verify_artifacts

RESULTS_DIR = REPO_ROOT / "results" / "rOnc"
PKG_DIR = REPO_ROOT / "src" / "ronc_suite"
NOTEBOOKS = [
    REPO_ROOT / "notebooks" / "rOnc041_rOnc060_EnterGenomics_Suite.ipynb",
    REPO_ROOT / "notebooks" / "rOnc061_rOnc080_EnterGenomics_Suite.ipynb",
    REPO_ROOT / "notebooks" / "rOnc081_rOnc100_EnterGenomics_Suite.ipynb",
]
DOCS = [
    REPO_ROOT / "docs" / "Suite_rOnc_W3_R1_Master_Summary.md",
    REPO_ROOT / "docs" / "Suite_rOnc_W4_R1_Master_Summary.md",
    REPO_ROOT / "docs" / "Suite_rOnc_W5_R1_Master_Summary.md",
    REPO_ROOT / "docs" / "AUDIT_rOnc_W3_W4_W5_v125.md",
]
LEAK_PATTERNS = (
    "/working" + "_dir/",
    "/content" + "/drive",
    "/tmp" + "/ronc_w4_build",
    "/tmp" + "/enter-conjectures",
    "ttl=63d" + "/intermediate/repo",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def test_ronc_unified_101_study_jsons_and_rfc8259():
    _check(len(EXPECTED_STUDIES) == 101, f"Expected 101 studies, got {len(EXPECTED_STUDIES)}")
    studies_dir = RESULTS_DIR / "studies"
    for sid in EXPECTED_STUDIES:
        p = studies_dir / f"{sid}.json"
        _check(p.is_file(), f"Missing study JSON: {p.name}")
        raw = p.read_text(encoding="utf-8")
        obj = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 {c} in {p.name}")))
        _check(obj.get("study_id") == sid, f"study_id mismatch in {p.name}")


def test_ronc_w3_w4_w5_master_summaries_and_kg():
    for w in ("W3", "W4", "W5"):
        p = RESULTS_DIR / f"rOnc_{w}_Master_Summary.json"
        _check(p.is_file(), f"Missing {p.name}")
        data = json.loads(p.read_text(encoding="utf-8"))
        _check(isinstance(data, dict) and len(data) > 0, f"Empty {p.name}")

    kg_sqlite = RESULTS_DIR / "ronc_w5_master_kg.sqlite"
    kg_graphml = RESULTS_DIR / "ronc_w5_master_kg.graphml"
    _check(kg_sqlite.is_file(), "Missing ronc_w5_master_kg.sqlite")
    _check(kg_graphml.is_file(), "Missing ronc_w5_master_kg.graphml")
    conn = sqlite3.connect(str(kg_sqlite))
    try:
        tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
        _check(len(tables) >= 4, f"Expected >=4 KG tables, got {tables}")
    finally:
        conn.close()


def test_ronc_tri_aliased_merkle_manifest_integrity():
    res = verify_artifacts(REPO_ROOT)
    _check(res["status"] == "VERIFIED", f"verify_artifacts failed: {res}")
    _check(res["n_studies"] == 101, f"Expected 101 studies, got {res['n_studies']}")
    _check(res["n_manifest_entries"] == 331, f"Expected 331 sealed entries, got {res['n_manifest_entries']}")

    manifest_path = RESULTS_DIR / "ENTER_SHA256_MANIFEST.json"
    m = json.loads(manifest_path.read_text(encoding="utf-8"))
    _check(m.get("bar_increment") == 0, f"bar_increment must be 0, got {m.get('bar_increment')}")
    _check(m.get("n_files") == 331 and m.get("file_count") == 331, "Manifest count mismatch")
    for alias in ("SHA256_MANIFEST_rOnc.json", "SHA256_MANIFEST_rOnc_W3.json", "SHA256_MANIFEST_rOnc_W4.json", "SHA256_MANIFEST_rOnc_W5.json"):
        ap = RESULTS_DIR / alias
        _check(ap.is_file(), f"Missing manifest alias {alias}")
        am = json.loads(ap.read_text(encoding="utf-8"))
        _check(am.get("merkle_root") == m.get("merkle_root"), f"Merkle mismatch in {alias}")

    # Spot-check W3, W4, W5 study hashes against manifest
    sha_map = m.get("sha256_by_path", {})
    for rel in ("studies/rOnc048.json", "studies/rOnc074.json", "studies/rOnc092.json", "rOnc_enter_connections_claims.jsonl"):
        _check(rel in sha_map, f"{rel} missing from manifest")
        _check(_sha256(RESULTS_DIR / rel) == sha_map[rel], f"SHA-256 mismatch for {rel}")


def test_ronc_claims_and_decoupled_grader_calibration():
    claims_p = RESULTS_DIR / "rOnc_enter_connections_claims.jsonl"
    claims = [json.loads(line) for line in claims_p.read_text(encoding="utf-8").splitlines() if line.strip()]
    _check(len(claims) == 101, f"Expected 101 normalized claims, got {len(claims)}")
    _check({c["source_study"] for c in claims} == set(EXPECTED_STUDIES), "Claim study_id coverage mismatch")

    g_dir = REPO_ROOT / "results" / "grader"
    s_raw = json.loads((g_dir / "study_grades_11743.json").read_text(encoding="utf-8"))
    f_raw = json.loads((g_dir / "finding_grades_all_11743_studies.json").read_text(encoding="utf-8"))
    d_raw = json.loads((g_dir / "legacy_drift_audit.json").read_text(encoding="utf-8"))

    studies = s_raw["studies"] if isinstance(s_raw, dict) else s_raw
    findings = f_raw["findings"] if isinstance(f_raw, dict) else f_raw
    drifts = d_raw if isinstance(d_raw, list) else next(v for v in d_raw.values() if isinstance(v, list))

    ronc_s = [s for s in studies if s["suite"] == "rOnc"]
    ronc_f = [f for f in findings if f["suite"] == "rOnc"]
    _check(len(ronc_s) == 101 and len(ronc_f) == 101, "Expected 101 graded rOnc studies/findings")
    _check(all(s["rigor_tier"] == "S1_GOLD" for s in ronc_s), "Expected 101/101 S1_GOLD")

    tier_counts = Counter(f["finding_tier"] for f in ronc_f)
    _check(tier_counts == {"A+": 90, "A": 4, "B": 1, "D": 6}, f"Unexpected rOnc finding tiers: {dict(tier_counts)}")

    f_by_id = {f["study_id"]: f["finding_tier"] for f in ronc_f}
    for d_sid in ("rOnc008", "rOnc013", "rOnc039", "rOnc059", "rOnc074", "rOnc092"):
        _check(f_by_id.get(d_sid) == "D", f"Expected falsification boundary {d_sid} at Tier D, got {f_by_id.get(d_sid)}")
    _check(any(d.get("issue_id") == "DRIFT-119" for d in drifts), "DRIFT-119 missing from drift ledger")


def test_ronc_zero_bare_asserts_and_zero_path_leaks():
    py_files = sorted(PKG_DIR.glob("*.py"))
    _check(len(py_files) >= 26, f"Expected >=26 modules in src/ronc_suite, got {len(py_files)}")
    for pyf in py_files:
        src = pyf.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(pyf))
        bare = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _check(not bare, f"Bare assert found in {pyf.name}: lines {bare}")
        for pat in LEAK_PATTERNS:
            _check(pat not in src, f"Path leak {pat!r} in {pyf.name}")

    for nb in NOTEBOOKS:
        _check(nb.is_file(), f"Missing notebook {nb.name}")
        raw = nb.read_text(encoding="utf-8")
        json.loads(raw)
        for pat in LEAK_PATTERNS:
            _check(pat not in raw, f"Path leak {pat!r} in {nb.name}")

    for doc in DOCS:
        _check(doc.is_file(), f"Missing doc {doc.name}")
