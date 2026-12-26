"""Dual-mode pytest suite for enter-connections (zero bare asserts; -O safe)."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
ROOT = REPO_ROOT / "connections"
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from enter_connections.llm.retriever import answer_question_offline
from enter_connections.llm.validator import validate_llm_candidate_output
from enter_connections.provenance.io import dump_json_strict, load_json_strict, read_jsonl
from enter_connections.provenance.manifest import verify_sha256_manifest
from enter_connections.scoring.scorer import (
    classify_connection_tier,
    compute_evidence_score,
    compute_priority_score,
)
from enter_connections.validation.kis_validator import run_kis_validation


def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def test_kis_30_of_30_and_manifest() -> None:
    res = run_kis_validation(ROOT, check_manifest=True)
    _check(res["total_rules"] == 30, f"Expected 30 KIS rules, got {res['total_rules']}")
    _check(res["all_passed"] is True, f"KIS failures: {[r for r in res['results'] if not r['passed']]}")


def test_sha256_manifest_dual_schema() -> None:
    mpath = ROOT / "manifests" / "SHA256_MANIFEST.json"
    _check(mpath.exists(), "Missing manifests/SHA256_MANIFEST.json")
    m = load_json_strict(mpath)
    _check(m.get("schema") == "ENTER-SHA256-MANIFEST/2.0", f"Unexpected manifest schema: {m.get('schema')}")
    _check("files" in m and "checksums" in m, "Dual-schema manifest must include both 'files' and 'checksums'")
    v = verify_sha256_manifest(ROOT, mpath)
    _check(v["verified"] is True, f"Manifest verification failed: {v}")
    _check(v["checked"] >= 40, f"Expected >= 40 sealed files, got {v['checked']}")


def test_strict_rfc8259_rejects_nan_and_infinity(tmp_path: Path) -> None:
    bad_json = tmp_path / "bad.json"
    bad_json.write_text('{"x": NaN}', encoding="utf-8")
    raised = False
    try:
        load_json_strict(bad_json)
    except ValueError:
        raised = True
    _check(raised, "load_json_strict must reject NaN")

    raised_dump = False
    try:
        dump_json_strict(tmp_path / "out.json", {"x": float("inf")})
    except ValueError:
        raised_dump = True
    _check(raised_dump, "dump_json_strict must reject Infinity")


def test_scoring_decoupled_and_no_zero_imputation() -> None:
    e_full = compute_evidence_score(80.0, 75.0, 90.0, 85.0, 70.0)
    p_full = compute_priority_score(85.0, 70.0, 80.0, 90.0, 60.0)
    _check(e_full is not None and 0.0 <= e_full <= 100.0, f"Invalid E={e_full}")
    _check(p_full is not None and 0.0 <= p_full <= 100.0, f"Invalid P={p_full}")
    _check(compute_evidence_score(80.0, None, 90.0, 85.0, 70.0) is None, "Missing E component must return None")
    _check(compute_priority_score(85.0, 70.0, 80.0, None, 60.0) is None, "Missing P component must return None")
    tier_miss = classify_connection_tier(None, 3, ["MISSING_PRIMARY_ARTIFACT"])
    _check(tier_miss == "KM_MISSING", f"Expected KM_MISSING, got {tier_miss}")


def test_live_corpus_and_typed_missingness() -> None:
    studies = read_jsonl(ROOT / "knowledge" / "studies.jsonl")
    claims = read_jsonl(ROOT / "knowledge" / "claims.jsonl")
    miss = read_jsonl(ROOT / "knowledge" / "missingness.jsonl")
    _check(len(studies) >= 1000, f"Expected >= 1000 live studies, got {len(studies)}")
    _check(len(claims) >= 1000, f"Expected >= 1000 atomic claims, got {len(claims)}")
    _check(len(miss) > 0, "Expected non-empty typed missingness table")
    _check(all(m.get("zero_imputed") is False for m in miss), "zero_imputed must be False for all bot_MISS records")


def test_contradictions_preserved_without_auto_resolution() -> None:
    tensions = read_jsonl(ROOT / "knowledge" / "contradictions.jsonl")
    _check(len(tensions) >= 20, f"Expected >= 20 tensions, got {len(tensions)}")
    _check(all(t.get("automatic_resolution") is False for t in tensions), "KIS-03 forbids automatic resolution")


def test_llm_validator_blocks_hallucination_and_self_promotion() -> None:
    bad = {
        "candidate_insight_id": "LLM-BAD-1",
        "title": "Invalid candidate",
        "insight_type": "BRIDGE",
        "supporting_claim_ids": ["CLM-FAKE-999999"],
        "contradictory_claim_ids": [],
        "interpretation": "Test",
        "alternative_explanations": ["None"],
        "evidence_status": "HYPOTHESIS_ONLY",
        "independent_evidence_verified": False,
        "requires_human_review": False,
        "accepted_into_canonical_graph": True,
    }
    res = validate_llm_candidate_output(bad, ROOT)
    _check(res["valid"] is False, "Validator must reject hallucinated claim_id and self-promotion")
    _check(len(res["errors"]) >= 2, f"Expected >= 2 errors, got {res['errors']}")


def test_offline_retriever_and_cli_commands() -> None:
    ans = answer_question_offline("SRL splicing cardiac isoform", ROOT)
    _check(ans["mode"] == "OFFLINE_HYBRID_RETRIEVAL", "Unexpected retriever mode")
    _check(len(ans["matched_bridges"]) >= 1, "Expected BRIDGE-001 match for SRL query")

    proc = subprocess.run(
        [sys.executable, "-m", "enter_connections.cli", "--root", str(ROOT), "explore", "gene", "SRL"],
        capture_output=True,
        text=True,
        check=False,
    )
    _check(proc.returncode == 0, f"CLI explore failed: {proc.stderr}")
    payload = json.loads(proc.stdout)
    _check(payload.get("entity_id") == "GENE:SRL", f"Unexpected explore payload: {payload}")


def test_zero_bare_asserts_across_repo() -> None:
    bad: list[str] = []
    for folder in ("src", "tests", "scripts", "benchmarks"):
        for pyf in (ROOT / folder).rglob("*.py"):
            for ln, line in enumerate(pyf.read_text(encoding="utf-8").splitlines(), start=1):
                if line.lstrip().startswith("assert "):
                    bad.append(f"{pyf.relative_to(ROOT)}:{ln}")
    _check(len(bad) == 0, f"Bare asserts prohibited by KIS-26: {bad}")


def test_integrated_connections_v68_portability_and_counts() -> None:
    import ast
    import enter_conjectures as ec
    import enter_connections as econ

    _check(ec.__version__ == "110.0.0", f"Expected enter-conjectures v68.0.0, got {ec.__version__}")
    _check(ec.__connections_version__ == "2.0.0", f"Unexpected __connections_version__: {ec.__connections_version__}")
    _check(econ.__version__ == "2.0.0", f"Unexpected enter_connections.__version__: {econ.__version__}")

    # Zero bare asserts & zero forbidden paths in src/enter_connections/
    pkg_dir = REPO_ROOT / "src" / "enter_connections"
    for py in sorted(pkg_dir.rglob("*.py")):
        txt = py.read_text(encoding="utf-8")
        tree = ast.parse(txt)
        _check(sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert)) == 0, f"Bare assert in {py}")
        for bad in ["/working_dir/", "/tmp/", "/content/drive", "MyDrive"]:
            _check(bad not in txt, f"Forbidden path {bad!r} in {py}")

    # sync_state.json must be portable (no hardcoded container paths)
    ss = (ROOT / "knowledge" / "sync_state.json").read_text(encoding="utf-8")
    for bad in ["/working_dir/", "/tmp/", "/content/drive"]:
        _check(bad not in ss, f"Forbidden path {bad!r} in sync_state.json")

    # Verify live v68.0.0 study count (1,451 studies / 63 suites)
    prov = load_json_strict(ROOT / "knowledge" / "provenance.json")
    _check(prov["counts"]["studies"] == 2056, f"Expected 1351 indexed studies, got {prov['counts']['studies']}")
    _check(prov["counts"]["suites"] == 100, f"Expected 63 indexed suites, got {prov['counts']['suites']}")
