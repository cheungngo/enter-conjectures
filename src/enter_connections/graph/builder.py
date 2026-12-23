"""Engine 4: Heterogeneous directed signed context-aware ENTER-KG builder (NetworkX + SQLite FTS5 + GraphML)."""

from __future__ import annotations

import sqlite3
from pathlib import Path
from typing import Any

import networkx as nx

from enter_connections.provenance.io import dump_json_strict, read_jsonl, write_jsonl


def build_knowledge_graph(repo_root: Path) -> dict[str, Any]:
    root = Path(repo_root).resolve()
    know = root / "knowledge"
    db_dir = root / "databases" / "build"
    db_dir.mkdir(parents=True, exist_ok=True)

    studies = read_jsonl(know / "studies.jsonl")
    entities = read_jsonl(know / "entities.jsonl")
    claims = read_jsonl(know / "claims.jsonl")
    evidence = read_jsonl(know / "evidence.jsonl")

    ev_by_sid = {e["study_id"]: e for e in evidence}
    g = nx.MultiDiGraph()
    relationships: list[dict[str, Any]] = []

    # Add suite & study nodes
    suites_seen: set[str] = set()
    for s in studies:
        sid = s["study_id"]
        suite = s["suite"]
        if suite not in suites_seen:
            suites_seen.add(suite)
            g.add_node(f"SUITE:{suite}", node_type="SUITE", label=suite, cohort_wave=s.get("cohort_wave", ""))
        g.add_node(
            f"STUDY:{sid}",
            node_type="STUDY",
            label=sid,
            suite=suite,
            rigor_tier=s.get("rigor_tier", ""),
            rigor_score=float(s["rigor_score"]) if s.get("rigor_score") is not None else -1.0,
            finding_tier=s.get("finding_tier", "U"),
        )
        g.add_edge(f"STUDY:{sid}", f"SUITE:{suite}", rel_type="PART_OF")
        relationships.append({
            "source": f"STUDY:{sid}",
            "target": f"SUITE:{suite}",
            "rel_type": "PART_OF",
            "sign": "NEUTRAL",
            "provenance_study": sid,
        })

    # Add entity nodes and study->entity edges
    for ent in entities:
        eid = ent["entity_id"]
        g.add_node(
            eid,
            node_type=ent["entity_type"],
            label=ent["canonical_name"],
            study_count=ent["study_count"],
            suite_count=ent["suite_count"],
            quarantined=bool(ent.get("quarantined", False)),
        )
        rel_type = {
            "DATASET": "USES_DATASET",
            "COHORT": "USES_COHORT",
            "METHOD": "USES_METHOD",
            "CONFOUNDER": "IS_CONFOUNDED_BY",
        }.get(ent["entity_type"], "ASSOCIATED_WITH")

        for sid in ent.get("studies", []):
            ev = ev_by_sid.get(sid, {})
            tier = ev.get("finding_tier", "U")
            sign = "NEGATIVE" if tier in ("D", "X") else ("POSITIVE" if tier in ("A+", "A") else "CONTEXTUAL")
            g.add_edge(f"STUDY:{sid}", eid, rel_type=rel_type, sign=sign, finding_tier=tier)
            relationships.append({
                "source": f"STUDY:{sid}",
                "target": eid,
                "rel_type": rel_type,
                "sign": sign,
                "finding_tier": tier,
                "provenance_study": sid,
            })

    # Add dataset-overlap edges (SHARES_DATASET_WITH) between studies sharing a GEO/PXD accession
    dataset_entities = [e for e in entities if e["entity_type"] == "DATASET" and e["study_count"] >= 2]
    for dent in dataset_entities:
        slist = dent.get("studies", [])
        for i in range(len(slist)):
            for j in range(i + 1, len(slist)):
                a, b = slist[i], slist[j]
                g.add_edge(f"STUDY:{a}", f"STUDY:{b}", rel_type="SHARES_DATASET_WITH", dataset=dent["canonical_name"])
                relationships.append({
                    "source": f"STUDY:{a}",
                    "target": f"STUDY:{b}",
                    "rel_type": "SHARES_DATASET_WITH",
                    "dataset": dent["canonical_name"],
                    "sign": "CAUTION",
                    "provenance_study": a,
                })

    write_jsonl(know / "relationships.jsonl", relationships)

    # Export GraphML (scalar attributes only)
    graphml_path = db_dir / "enter_kg.graphml"
    nx.write_graphml(g, graphml_path)

    # Build local SQLite FTS5 analytical index for fast offline retrieval (`enter-connect ask`)
    sqlite_path = db_dir / "enter_kg.sqlite"
    if sqlite_path.exists():
        sqlite_path.unlink()
    conn = sqlite3.connect(sqlite_path)
    try:
        cur = conn.cursor()
        cur.execute("CREATE VIRTUAL TABLE claims_fts USING fts5(claim_id, source_study, source_suite, subject, predicate, body, evidence_grade)")
        cur.executemany(
            "INSERT INTO claims_fts VALUES (?, ?, ?, ?, ?, ?, ?)",
            [
                (
                    c["claim_id"],
                    c["source_study"],
                    c["source_suite"],
                    c["subject"],
                    c["predicate"],
                    str(c.get("object", "")),
                    str(c.get("evidence_grade", "")),
                )
                for c in claims
            ],
        )
        conn.commit()
    finally:
        conn.close()

    summary = {
        "n_nodes": g.number_of_nodes(),
        "n_edges": g.number_of_edges(),
        "n_relationships": len(relationships),
        "n_dataset_overlap_pairs": sum(1 for r in relationships if r["rel_type"] == "SHARES_DATASET_WITH"),
        "graphml_path": "databases/build/enter_kg.graphml",
        "sqlite_path": "databases/build/enter_kg.sqlite",
    }
    dump_json_strict(know / "graph_summary.json", summary)
    return summary


def load_knowledge_graph(repo_root: Path) -> nx.MultiDiGraph:
    p = Path(repo_root).resolve() / "databases" / "build" / "enter_kg.graphml"
    return nx.read_graphml(p)
