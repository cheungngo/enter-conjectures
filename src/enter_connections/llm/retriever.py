"""Hybrid offline SQLite FTS5 + knowledge-graph retriever for `enter-connect ask`."""

from __future__ import annotations

import re
import sqlite3
from pathlib import Path
from typing import Any

from ..config import get_repo_root
from ..provenance.io import read_jsonl


def answer_question_offline(question: str, repo_root: Path | None = None, limit: int = 8) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"
    db_path = root / "databases" / "build" / "enter_kg.sqlite"

    tokens = [t for t in re.findall(r"[A-Za-z0-9_+-]{2,}", question) if t.lower() not in {"the", "and", "for", "with", "what", "which", "how", "does", "connect", "between", "from", "that", "this"}]
    fts_hits: list[dict[str, Any]] = []

    if db_path.exists() and tokens:
        conn = sqlite3.connect(str(db_path))
        cur = conn.cursor()
        q_str = " OR ".join(f'"{t}"' for t in tokens[:8])
        try:
            rows = cur.execute(
                "SELECT source_suite, claim_id, subject, body FROM claims_fts WHERE claims_fts MATCH ? LIMIT ?",
                (q_str, limit),
            ).fetchall()
            for r in rows:
                fts_hits.append({"type": r[0], "id": r[1], "title": r[2], "snippet": r[3][:220]})
        except sqlite3.OperationalError:
            pass
        finally:
            conn.close()

    # Cross-check connections, bridges, contradictions, and hypotheses
    toks_u = {t.upper() for t in tokens}
    conns = read_jsonl(kdir / "connections.jsonl") if (kdir / "connections.jsonl").exists() else []
    insights = read_jsonl(kdir / "insights.jsonl") if (kdir / "insights.jsonl").exists() else []
    tensions = read_jsonl(kdir / "contradictions.jsonl") if (kdir / "contradictions.jsonl").exists() else []

    matched_conns = [
        c
        for c in conns
        if any(t in (c["title"] + " " + " ".join(c["entities"])).upper() for t in toks_u)
    ][:limit]
    matched_bridges = [
        i
        for i in insights
        if any(t in (i["title"] + " " + i["summary"]).upper() for t in toks_u)
    ][:limit]
    matched_tensions = [
        t
        for t in tensions
        if any(tok in (t["description"] + " " + t["entity"]).upper() for tok in toks_u)
    ][:limit]

    return {
        "question": question,
        "mode": "OFFLINE_HYBRID_RETRIEVAL",
        "fts_hits": fts_hits,
        "matched_connections": [
            {
                "connection_id": c["connection_id"],
                "algorithm_id": c["algorithm_id"],
                "tier": c["tier"],
                "title": c["title"],
                "evidence_score": c["evidence_score"],
            }
            for c in matched_conns
        ],
        "matched_bridges": [
            {"insight_id": i["insight_id"], "tier": i["evidence_tier"], "title": i["title"]}
            for i in matched_bridges
        ],
        "matched_contradictions": [
            {"tension_id": t["tension_id"], "classification": t["classification"], "description": t["description"]}
            for t in matched_tensions
        ],
    }
