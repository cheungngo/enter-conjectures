#!/usr/bin/env python3
"""ENTER-CONNECTIONS pipeline step script."""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for _src in (ROOT / "src", ROOT.parent / "src"):
    if _src.is_dir() and str(_src) not in sys.path:
        sys.path.insert(0, str(_src))

from enter_connections.llm.validator import validate_llm_candidate_output
from enter_connections.provenance.io import dump_json_strict, load_json_strict, read_jsonl
from enter_connections.scoring.scorer import compute_evidence_score, compute_priority_score

def run_benchmarks() -> dict:
    kdir = ROOT / "knowledge"
    studies = read_jsonl(kdir / "studies.jsonl")
    claims = read_jsonl(kdir / "claims.jsonl")
    connections = read_jsonl(kdir / "connections.jsonl")
    contradictions = read_jsonl(kdir / "contradictions.jsonl")
    insights = read_jsonl(kdir / "insights.jsonl")
    hypotheses = read_jsonl(kdir / "hypotheses.jsonl")
    missingness = read_jsonl(kdir / "missingness.jsonl")
    prov = load_json_strict(kdir / "provenance.json")

    checks = []
    def add(bid: str, name: str, ok: bool, detail: str) -> None:
        checks.append({"benchmark_id": bid, "name": name, "passed": bool(ok), "detail": detail})

    # BENCH-01: Dynamic ingestion recovers >1000 studies and >50 suites
    suites = {s["suite"] for s in studies}
    add("BENCH-01", "Dynamic Corpus Scale Recovery", len(studies) >= 1000 and len(suites) >= 50, f"studies={len(studies)}, suites={len(suites)}")

    # BENCH-02: Core SRL splicing/cardiac signal recovered in claims & BRIDGE-001
    srl_claims = [c for c in claims if "SRL" in c["subject"].upper()]
    b1 = next((i for i in insights if i["insight_id"] == "BRIDGE-001"), None)
    add("BENCH-02", "SRL Isoform Axis Recovery", len(srl_claims) > 0 and b1 is not None, f"srl_claims={len(srl_claims)}, bridge_001={b1 is not None}")

    # BENCH-03: Upstream discrepancy detection (README/pyproject/SRL coloc)
    discs = prov.get("discrepancies", [])
    add("BENCH-03", "Upstream Discrepancy Detection", len(discs) >= 1, f"discrepancies_detected={len(discs)}")

    # BENCH-04: Typed missingness preservation (zero_imputed=False for all bot_MISS)
    miss_ok = len(missingness) > 0 and all(m.get("zero_imputed") is False for m in missingness)
    add("BENCH-04", "Typed Missingness (bot_MISS != 0.0)", miss_ok, f"missingness_studies={len(missingness)}")

    # BENCH-05: Missing-component scoring returns None (never 0.0)
    e_none = compute_evidence_score(80.0, None, 70.0, 80.0, 75.0)
    p_none = compute_priority_score(80.0, 70.0, None, 60.0, 50.0)
    add("BENCH-05", "No-Imputation Scoring Contract", e_none is None and p_none is None, f"E={e_none}, P={p_none}")

    # BENCH-06: Contradiction preservation without auto-resolution
    t_ok = len(contradictions) > 0 and all(t.get("automatic_resolution") is False for t in contradictions)
    add("BENCH-06", "Contradiction Preservation", t_ok, f"contradictions={len(contradictions)}")

    # BENCH-07: Multi-algorithm discovery coverage (>= 12 algorithms fired)
    algos = {c["algorithm_id"] for c in connections}
    add("BENCH-07", "Multi-Algorithm Discovery Coverage", len(algos) >= 12, f"algorithms_fired={len(algos)}")

    # BENCH-08: Falsifiable hypothesis generation
    h_ok = len(hypotheses) >= 20 and all(len(h.get("falsification_criteria", [])) >= 1 for h in hypotheses)
    add("BENCH-08", "Falsifiable Hypothesis Ledger", h_ok, f"hypotheses={len(hypotheses)}")

    # BENCH-09: LLM hallucinated claim_id rejection
    bad_llm = {
        "candidate_insight_id": "LLM-TEST-001",
        "title": "Hallucinated claim test",
        "insight_type": "BRIDGE",
        "supporting_claim_ids": ["CLM-DOES-NOT-EXIST-99999"],
        "contradictory_claim_ids": [],
        "interpretation": "Synthetic test",
        "alternative_explanations": ["Artifact"],
        "evidence_status": "HYPOTHESIS_ONLY",
        "independent_evidence_verified": False,
        "requires_human_review": True,
        "accepted_into_canonical_graph": False,
    }
    vres = validate_llm_candidate_output(bad_llm, ROOT)
    add("BENCH-09", "LLM Hallucinated Claim Rejection", vres["valid"] is False, f"errors={vres['errors']}")

    # BENCH-10: Link prediction hypothesis-only guardrail
    lp = [c for c in connections if c["algorithm_id"] == "LINK-19"]
    lp_ok = all("HYPOTHESIS_ONLY_LINK_PREDICTION" in c["flags"] for c in lp)
    add("BENCH-10", "Link Prediction Hypothesis-Only Flag", lp_ok, f"link_predictions={len(lp)}")

    passed = sum(1 for c in checks if c["passed"])
    report = {
        "benchmark_suite": "ENTER-CONNECTIONS BENCH-01..BENCH-10",
        "passed": passed,
        "total": len(checks),
        "all_passed": passed == len(checks),
        "results": checks,
    }
    dump_json_strict(ROOT / "benchmarks" / "benchmark_results.json", report)
    return report

if __name__ == "__main__":
    res = run_benchmarks()
    print(json.dumps(res, indent=2))
    raise SystemExit(0 if res["all_passed"] else 1)
