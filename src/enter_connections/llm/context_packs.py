"""ENTER-REASON: Generates offline Markdown + JSON/JSONL LLM context packs."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Any

from ..config import get_repo_root
from ..provenance.io import dump_json_strict, load_json_strict, read_jsonl


def export_llm_context_packs(repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"
    ldir = root / "llm_exports"
    for sub in ("genes", "pathways", "diseases", "suites", "bridges", "json"):
        (ldir / sub).mkdir(parents=True, exist_ok=True)

    prov = load_json_strict(kdir / "provenance.json") if (kdir / "provenance.json").exists() else {}
    studies = read_jsonl(kdir / "studies.jsonl")
    claims = read_jsonl(kdir / "claims.jsonl")
    entities = read_jsonl(kdir / "entities.jsonl")
    connections = read_jsonl(kdir / "connections.jsonl")
    contradictions = read_jsonl(kdir / "contradictions.jsonl")
    insights = read_jsonl(kdir / "insights.jsonl")
    hypotheses = read_jsonl(kdir / "hypotheses.jsonl")
    missingness = read_jsonl(kdir / "missingness.jsonl")

    files_written: list[str] = []

    def write_md(rel: str, text: str) -> None:
        p = ldir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text.strip() + "\n", encoding="utf-8")
        files_written.append(rel)

    # 1. FULL_PROGRAMME_OVERVIEW.md
    suites = sorted({s["suite"] for s in studies})
    write_md(
        "FULL_PROGRAMME_OVERVIEW.md",
        f"""
# ENTER-CONNECTIONS: Full Programme Overview Context Pack

- **Upstream Repository:** `{prov.get('source_repository', 'cheungngo/enter-conjectures')}`
- **Upstream Release:** `{prov.get('source_release', 'UNKNOWN')}`
- **Upstream Commit:** `{prov.get('source_commit', 'UNKNOWN')}`
- **Grader Version:** `{prov.get('grader_version', 'UNKNOWN')}`
- **Live Studies Indexed:** {len(studies)} across {len(suites)} suites
- **Atomic Claims:** {len(claims)}
- **Canonical Entities:** {len(entities)}
- **Discovered Connections:** {len(connections)}
- **Detected Contradictions/Tensions:** {len(contradictions)}
- **Scientific Bridges & Insights:** {len(insights)}
- **Falsifiable Hypotheses:** {len(hypotheses)}
- **Studies with Typed Missingness (`bot_MISS`):** {len(missingness)}

## Grounding Rules (ENTER-KIS 1.0)
1. Cite exact `study_id`, `claim_id`, `connection_id`, or `tension_id` for every factual statement.
2. Never claim causation above a claim's `causal_ceiling`.
3. Never treat `bot_MISS` or `null` as zero.
4. Always include alternative explanations and missing evidence.
""",
    )

    # 2. ALL_SCIENTIFIC_BRIDGES.md
    b_lines = ["# All Scientific Bridges Context Pack", ""]
    for ins in insights:
        b_lines.append(
            f"## {ins['insight_id']}: {ins['title']}\n"
            f"- Tier: `{ins['evidence_tier']}` | Priority: `{ins['priority_score']}` | Ceiling: `{ins['causal_ceiling']}`\n"
            f"- Summary: {ins['summary']}\n"
            f"- Studies ({len(ins['supporting_studies'])}): {', '.join(ins['supporting_studies'][:10])}\n"
            f"- Alternative explanations: {'; '.join(ins['alternative_explanations'])}\n"
        )
    write_md("ALL_SCIENTIFIC_BRIDGES.md", "\n".join(b_lines))

    # 3. ALL_UNRESOLVED_CONTRADICTIONS.md
    c_lines = ["# All Unresolved Contradictions & Tensions Context Pack", ""]
    for t in contradictions:
        c_lines.append(
            f"- **{t['tension_id']}** [`{t['classification']}`] ({t['entity']}): {t['description']} "
            f"(Claims: `{t['claim_a']}` vs `{t['claim_b']}`)"
        )
    write_md("ALL_UNRESOLVED_CONTRADICTIONS.md", "\n".join(c_lines))

    # 4. ALL_HIGH_PRIORITY_HYPOTHESES.md
    h_lines = ["# All High-Priority Hypotheses Context Pack", ""]
    for h in hypotheses[:40]:
        h_lines.append(
            f"### {h['hypothesis_id']}: {h['title']}\n"
            f"- Status: `{h['status']}` | Tier: `{h['evidence_tier']}` | Priority: `{h['priority_score']}` | Causal Status: `{h['causal_status']}`\n"
            f"- Falsification Criteria: {'; '.join(h['falsification_criteria'])}\n"
        )
    write_md("ALL_HIGH_PRIORITY_HYPOTHESES.md", "\n".join(h_lines))

    # 5. ALL_NEGATIVE_FINDINGS.md
    neg_studies = [s for s in studies if s.get("finding_tier") in {"D", "X"}]
    n_lines = [f"# All Negative & Refuted Findings Context Pack ({len(neg_studies)} studies)", ""]
    for s in neg_studies[:150]:
        n_lines.append(f"- `{s['study_id']}` ({s['suite']}, finding={s['finding_tier']}, rigor={s['rigor_tier']}): {s['title']}")
    write_md("ALL_NEGATIVE_FINDINGS.md", "\n".join(n_lines))

    # 6. ALL_MISSING_EVIDENCE.md
    m_lines = [f"# All Missing Evidence (`bot_MISS`) Context Pack ({len(missingness)} studies)", ""]
    for m in sorted(missingness, key=lambda x: -x["bot_miss_count"])[:150]:
        m_lines.append(
            f"- `{m['study_id']}` ({m['suite']}): `bot_miss_count={m['bot_miss_count']}`, `zero_imputed={m['zero_imputed']}`"
        )
    write_md("ALL_MISSING_EVIDENCE.md", "\n".join(m_lines))

    # 7. Per-gene & per-pathway packs (top 20 each)
    claims_by_study: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for clm in claims:
        claims_by_study[clm["source_study"]].append(clm)
    claims_by_ent: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for ent in entities:
        for sid in ent.get("studies", []):
            claims_by_ent[ent["entity_id"]].extend(claims_by_study.get(sid, [])[:2])

    top_genes = sorted(
        [e for e in entities if e["entity_type"] == "GENE" and not e.get("quarantined")],
        key=lambda x: (-x.get("suite_count", 0), -x.get("study_count", 0), x["canonical_name"]),
    )[:20]
    for g in top_genes:
        g_claims = claims_by_ent.get(g["entity_id"], [])[:25]
        g_lines = [
            f"# Gene Context Pack: {g['canonical_name']} (`{g['entity_id']}`)",
            f"- Studies: {g.get('study_count', 0)} | Suites: {g.get('suite_count', 0)}",
            "",
            "## Claims",
        ]
        for c in g_claims:
            g_lines.append(
                f"- `{c['claim_id']}` ({c['source_study']}/{c['source_suite']}): {c['predicate']} `{c['object']}` "
                f"[dir={c.get('effect_direction')}, grade={c.get('evidence_grade')}, ceiling={c.get('causal_ceiling')}]"
            )
        write_md(f"genes/{g['canonical_name']}.md", "\n".join(g_lines))

    top_pathways = sorted(
        [e for e in entities if e["entity_type"] == "PATHWAY" and not e.get("quarantined")],
        key=lambda x: (-x.get("suite_count", 0), -x.get("study_count", 0), x["canonical_name"]),
    )[:15]
    for pw in top_pathways:
        pw_claims = claims_by_ent.get(pw["entity_id"], [])[:25]
        p_lines = [
            f"# Pathway Context Pack: {pw['canonical_name']} (`{pw['entity_id']}`)",
            f"- Studies: {pw.get('study_count', 0)} | Suites: {pw.get('suite_count', 0)}",
            "",
            "## Claims",
        ]
        for c in pw_claims:
            p_lines.append(f"- `{c['claim_id']}` ({c['source_study']}/{c['source_suite']}): {c['predicate']} `{c['object']}`")
        safe_name = pw["canonical_name"].replace("/", "_").replace(" ", "_")
        write_md(f"pathways/{safe_name}.md", "\n".join(p_lines))

    # 8. Machine-readable JSON bundle
    dump_json_strict(
        ldir / "json" / "programme_context_bundle.json",
        {
            "provenance": prov,
            "counts": {
                "studies": len(studies),
                "claims": len(claims),
                "entities": len(entities),
                "connections": len(connections),
                "contradictions": len(contradictions),
                "insights": len(insights),
                "hypotheses": len(hypotheses),
            },
            "top_bridges": insights[:15],
            "top_contradictions": contradictions[:25],
            "top_hypotheses": hypotheses[:25],
        },
    )
    files_written.append("json/programme_context_bundle.json")
    return {"files_written": len(files_written), "sample_files": files_written[:15]}
