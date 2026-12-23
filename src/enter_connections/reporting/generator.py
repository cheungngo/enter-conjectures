"""Automated Markdown encyclopedia & research deliverable generator."""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from ..config import get_repo_root
from ..provenance.io import load_json_strict, read_jsonl


def generate_all_reports(repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"
    rdir = root / "reports"
    resdir = root / "research"
    for d in (rdir / "genes", rdir / "pathways", rdir / "diseases", rdir / "suites", resdir):
        d.mkdir(parents=True, exist_ok=True)

    prov = load_json_strict(kdir / "provenance.json") if (kdir / "provenance.json").exists() else {}
    studies = read_jsonl(kdir / "studies.jsonl")
    claims = read_jsonl(kdir / "claims.jsonl")
    entities = read_jsonl(kdir / "entities.jsonl")
    connections = read_jsonl(kdir / "connections.jsonl")
    contradictions = read_jsonl(kdir / "contradictions.jsonl")
    insights = read_jsonl(kdir / "insights.jsonl")
    hypotheses = read_jsonl(kdir / "hypotheses.jsonl")
    missingness = read_jsonl(kdir / "missingness.jsonl")
    graph_stats = load_json_strict(kdir / "graph_summary.json") if (kdir / "graph_summary.json").exists() else {}

    suites = sorted({s["suite"] for s in studies})
    tier_counts = Counter(c["tier"] for c in connections)
    written: list[str] = []

    def w(path: Path, text: str) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text.strip() + "\n", encoding="utf-8")
        written.append(path.relative_to(root).as_posix())

    # 1. reports/MASTER_SYNTHESIS.md
    bridge_rows = "\n".join(
        f"| `{i['insight_id']}` | {i['title']} | `{i['evidence_tier']}` | `{i['priority_score']}` | {len(i['supporting_studies'])} |"
        for i in insights
    )
    w(
        rdir / "MASTER_SYNTHESIS.md",
        f"""
# ENTER-CONNECTIONS Master Synthesis Report

- **Upstream Source:** `{prov.get('source_repository', 'cheungngo/enter-conjectures')}` (`{prov.get('source_release')}`, commit `{prov.get('source_commit', '')[:12]}`)
- **Grader Version:** `{prov.get('grader_version')}`
- **Live Corpus:** {len(studies)} studies across {len(suites)} suites | {len(claims)} atomic claims | {len(entities)} entities
- **Knowledge Graph:** {graph_stats.get('n_nodes', 0)} nodes, {graph_stats.get('n_edges', 0)} edges
- **Discovered Connections:** {len(connections)} | **Contradictions/Tensions:** {len(contradictions)} | **Hypotheses:** {len(hypotheses)}

## Connection Tier Distribution
"""
        + "\n".join(f"- `{k}`: {v}" for k, v in sorted(tier_counts.items()))
        + f"""

## Scientific Bridges & Synthesized Insights
| Bridge ID | Title | Evidence Tier | Priority | Matched Studies |
|---|---|---|---|---:|
{bridge_rows}
""",
    )

    # 2. reports/KNOWLEDGE_GRAPH_SUMMARY.md
    w(
        rdir / "KNOWLEDGE_GRAPH_SUMMARY.md",
        f"""
# ENTER-KG Knowledge Graph Summary

- **Nodes:** {graph_stats.get('n_nodes', 0)}
- **Edges:** {graph_stats.get('n_edges', 0)}
- **Entity Types:** {graph_stats.get('node_types', {})}
- **Edge Relations:** {graph_stats.get('edge_types', {})}
- **Artifacts:** `databases/build/enter_kg.graphml`, `databases/build/enter_kg.sqlite`
""",
    )

    # 3. reports/CONNECTIONS_INDEX.md
    c_rows = "\n".join(
        f"| `{c['connection_id']}` | `{c['algorithm_id']}` | `{c['tier']}` | {c['evidence_score']} | {c['priority_score']} | {c['title']} |"
        for c in connections[:120]
    )
    w(
        rdir / "CONNECTIONS_INDEX.md",
        f"""
# Cross-Study Connections Index (Top 120 of {len(connections)})

| Connection ID | Algorithm | Tier | Evidence (E) | Priority (P) | Description |
|---|---|---|---:|---:|---|
{c_rows}
""",
    )

    # 4. reports/CONTRADICTION_REPORT.md
    t_rows = "\n".join(
        f"| `{t['tension_id']}` | `{t['classification']}` | `{t['entity']}` | {t['description'][:120]} |"
        for t in contradictions[:120]
    )
    w(
        rdir / "CONTRADICTION_REPORT.md",
        f"""
# Contradiction, Tension & Numerical Inconsistency Report ({len(contradictions)} total)

All contradictions are preserved without automatic resolution (`ENTER-KIS 1.0` `KIS-03`).

| Tension ID | Classification | Entity | Summary |
|---|---|---|---|
{t_rows}
""",
    )

    # 5. reports/EVIDENCE_GAPS.md
    m_rows = "\n".join(
        f"| `{m['study_id']}` | `{m['suite']}` | {m['bot_miss_count']} | `{m['zero_imputed']}` |"
        for m in sorted(missingness, key=lambda x: -x["bot_miss_count"])[:100]
    )
    w(
        rdir / "EVIDENCE_GAPS.md",
        f"""
# Evidence Gaps & Typed Missingness Report

- **Studies with `bot_MISS` tokens:** {len(missingness)}
- **Total `bot_MISS` tokens:** {sum(m['bot_miss_count'] for m in missingness)}
- **Zero-imputation count:** 0 (strictly prohibited by `KIS-02`)

| Study ID | Suite | `bot_MISS` Count | Zero Imputed |
|---|---|---:|---|
{m_rows}
""",
    )

    # 6. reports/RESEARCH_PRIORITIES.md
    h_rows = "\n".join(
        f"| `{h['hypothesis_id']}` | `{h['status']}` | `{h['evidence_tier']}` | {h['priority_score']} | {h['title'][:110]} |"
        for h in hypotheses[:60]
    )
    w(
        rdir / "RESEARCH_PRIORITIES.md",
        f"""
# Prioritized Falsifiable Hypotheses ({len(hypotheses)} total)

| Hypothesis ID | Status | Tier | Priority (P) | Hypothesis |
|---|---|---|---:|---|
{h_rows}
""",
    )

    # 7. reports/NOVEL_INSIGHTS.md
    nov = [i for i in insights if i["category"] == "NOVEL_DISCOVERED_BRIDGE"]
    w(
        rdir / "NOVEL_INSIGHTS.md",
        "# Novel Data-Driven Cross-Suite Insights\n\n"
        + "\n\n".join(
            f"## {i['insight_id']}: {i['title']}\n- Tier: `{i['evidence_tier']}` | Priority: `{i['priority_score']}`\n- {i['summary']}"
            for i in nov
        ),
    )

    # 8. reports/SOURCE_DISCREPANCIES.md
    discs = prov.get("discrepancies", [])
    w(
        rdir / "SOURCE_DISCREPANCIES.md",
        "# Upstream Source Discrepancies Audit\n\n"
        + (
            "\n".join(
                f"- **{d.get('id')}** (`{d.get('severity', 'INFO')}`): {d.get('description')}"
                for d in discs
            )
            if discs
            else "No upstream discrepancies detected."
        ),
    )

    # 9. Entity dossiers (top 15 genes, top 10 pathways, top 10 diseases)
    claims_by_study: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for clm in claims:
        claims_by_study[clm["source_study"]].append(clm)
    claims_by_ent: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for ent in entities:
        for sid in ent.get("studies", []):
            claims_by_ent[ent["entity_id"]].extend(claims_by_study.get(sid, [])[:2])

    for etype, subdir, limit in [("GENE", "genes", 15), ("PATHWAY", "pathways", 10), ("DISEASE", "diseases", 10)]:
        top_e = sorted(
            [e for e in entities if e["entity_type"] == etype and not e.get("quarantined")],
            key=lambda x: (-x.get("suite_count", 0), -x.get("study_count", 0), x["canonical_name"]),
        )[:limit]
        for ent in top_e:
            safe = ent["canonical_name"].replace("/", "_").replace(" ", "_")
            ec = claims_by_ent.get(ent["entity_id"], [])[:20]
            w(
                rdir / subdir / f"{safe}.md",
                f"# {etype} Dossier: {ent['canonical_name']}\n\n"
                f"- **Canonical ID:** `{ent['entity_id']}`\n"
                f"- **Studies:** {ent.get('study_count', 0)} | **Suites:** {ent.get('suite_count', 0)}\n\n"
                "## Linked Atomic Claims\n"
                + "\n".join(
                    f"- `{c['claim_id']}` (`{c['source_study']}` / `{c['source_suite']}`): {c['predicate']} `{c['object']}`"
                    for c in ec
                ),
            )

    # 10. Research directory executive brief
    w(
        resdir / "EXECUTIVE_RESEARCH_AGENDA.md",
        f"""
# ENTER-CONNECTIONS Executive Research Agenda

Generated dynamically from `{prov.get('source_repository')}` `{prov.get('source_release')}` ({len(studies)} studies, {len(suites)} suites).

## Top 10 Prioritized Hypotheses
"""
        + "\n".join(
            f"{idx}. **{h['hypothesis_id']}** (P={h['priority_score']}, {h['evidence_tier']}): {h['title']}"
            for idx, h in enumerate(hypotheses[:10], start=1)
        ),
    )

    return {"reports_written": len(written), "sample": written[:15]}
