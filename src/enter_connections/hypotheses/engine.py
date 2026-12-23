"""ENTER-HYP: Falsifiable, deduplicated hypothesis generator (KIS-16, KIS-17, KIS-21)."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any

from ..config import get_repo_root
from ..provenance.io import dump_json_strict, read_jsonl, write_jsonl


def generate_hypotheses(repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"

    connections = read_jsonl(kdir / "connections.jsonl")
    contradictions = read_jsonl(kdir / "contradictions.jsonl")
    insights = read_jsonl(kdir / "insights.jsonl")

    hypotheses: list[dict[str, Any]] = []
    seen_titles: set[str] = set()
    seq = 1

    def add_hyp(
        title: str,
        origin: str,
        supporting: list[str],
        alts: list[str],
        falsification: list[str],
        causal_status: str,
        evidence_tier: str,
        priority_score: float | None,
        status: str = "PROPOSED",
    ) -> None:
        nonlocal seq
        norm = title.strip().lower()
        if norm in seen_titles:
            return
        seen_titles.add(norm)
        hypotheses.append(
            {
                "hypothesis_id": f"HYP-EC-{seq:04d}",
                "title": title,
                "status": status,
                "origin": {"source_id": origin, "source_type": origin.split("-")[0]},
                "supporting_evidence": supporting[:15],
                "alternative_explanations": alts,
                "falsification_criteria": falsification,
                "causal_status": causal_status,
                "evidence_tier": evidence_tier,
                "priority_score": priority_score,
                "review_status": "UNREVIEWED_AUTO_GENERATED",
            }
        )
        seq += 1

    # 1. Hypotheses from Scientific Bridges
    for ins in insights:
        add_hyp(
            title=f"Test cross-suite mechanistic bridge: {ins['title']}",
            origin=ins["insight_id"],
            supporting=ins.get("supporting_studies", [])[:10],
            alts=ins.get("alternative_explanations", ["Cohort overlap or unmeasured confounding"]),
            falsification=[
                "Independent multi-ancestry replication shows null effect (95% CI spans null) after cell-type deconvolution",
                "Colocalization PP.H3 >= 0.80 with PP.H4 < 0.20 rules out shared causal variant",
            ],
            causal_status=ins.get("causal_ceiling", "L1_EXPLORATORY"),
            evidence_tier=ins.get("evidence_tier", "K4_SPECULATIVE_EXPLORATORY"),
            priority_score=ins.get("priority_score"),
            status="PRIORITIZED" if (ins.get("priority_score") or 0.0) >= 75.0 else "PROPOSED",
        )

    # 2. Hypotheses from Unresolved Contradictions
    for t in contradictions[:20]:
        add_hyp(
            title=f"Resolve {t['classification']} on {t['entity']}: {t['claim_a']} vs {t['claim_b']}",
            origin=t["tension_id"],
            supporting=[t["claim_a"], t["claim_b"]],
            alts=t.get("possible_explanations", ["Context-dependence or methodological divergence"]),
            falsification=[
                "Harmonized re-analysis under identical covariates/deconvolution eliminates effect divergence",
                "Primary artifact audit confirms metadata drift rather than biological contradiction",
            ],
            causal_status="L1_EXPLORATORY",
            evidence_tier="KX_CONFLICTING",
            priority_score=84.0 if t["classification"] in {"DIRECT_CONTRADICTION", "NUMERICAL_INCONSISTENCY"} else 72.0,
            status="PRIORITIZED",
        )

    # 3. Hypotheses from Adamic-Adar Link Predictions (LINK-19)
    for c in connections:
        if c["algorithm_id"] == "LINK-19":
            add_hyp(
                title=f"Investigate predicted unexplored link: {c['title']}",
                origin=c["connection_id"],
                supporting=c.get("supporting_studies", [])[:10],
                alts=[
                    "Graph topology artifact driven by high-degree study hubs",
                    "Entities co-occur via shared disease umbrella without direct molecular interaction",
                ],
                falsification=[
                    "Direct genetic/transcriptomic test in independent cohort yields null association (FDR > 0.20)",
                    "Negative-control permutation shows link score within null expectation",
                ],
                causal_status="L0_HYPOTHESIS_ONLY",
                evidence_tier="K4_SPECULATIVE_EXPLORATORY",
                priority_score=c.get("priority_score"),
                status="PROPOSED",
            )

    hypotheses.sort(key=lambda h: (-(h["priority_score"] or 0.0), h["hypothesis_id"]))
    write_jsonl(kdir / "hypotheses.jsonl", hypotheses)
    summary = {
        "total_hypotheses": len(hypotheses),
        "by_status": dict(sorted(Counter(h["status"] for h in hypotheses).items())),
        "by_tier": dict(sorted(Counter(h["evidence_tier"] for h in hypotheses).items())),
    }
    dump_json_strict(kdir / "hypotheses_summary.json", summary)
    return summary
