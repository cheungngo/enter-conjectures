"""Command-line interface for `enter-connect`."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from .config import get_repo_root
from .contradictions.engine import detect_contradictions
from .discovery.engine import discover_connections
from .extraction.extractor import extract_all_knowledge
from .graph.builder import build_knowledge_graph
from .hypotheses.engine import generate_hypotheses
from .ingestion.sync import sync_upstream_source
from .llm.context_packs import export_llm_context_packs
from .llm.retriever import answer_question_offline
from .memory.ledger import update_memory_ledger
from .provenance.io import load_json_strict, read_jsonl
from .provenance.manifest import build_sha256_manifest, verify_sha256_manifest
from .reporting.generator import generate_all_reports
from .synthesis.engine import synthesize_bridges_and_insights
from .validation.kis_validator import run_kis_validation
from .visualization.dashboard import build_dashboard


def _pp(obj: Any) -> None:
    print(json.dumps(obj, indent=2, ensure_ascii=False))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="enter-connect", description="ENTER-CONNECTIONS Knowledge Discovery CLI")
    parser.add_argument("--root", type=Path, default=None, help="Repository root override")
    sub = parser.add_subparsers(dest="cmd", required=True)

    sub.add_parser("init", help="Verify repository layout and configs")

    p_sync = sub.add_parser("sync", help="Sync and audit upstream enter-conjectures")
    p_sync.add_argument("--source", type=Path, required=True, help="Path to local enter-conjectures clone")

    sub.add_parser("inventory", help="Print synced upstream inventory & discrepancies")
    sub.add_parser("extract", help="Extract studies, claims, entities, evidence, and missingness")
    sub.add_parser("graph", help="Build NetworkX GraphML and SQLite FTS5 knowledge graph")
    sub.add_parser("discover", help="Run ENTER-LINK (LINK-01..LINK-25), ENTER-TENSION, ENTER-SYNTH, ENTER-HYP")

    p_exp = sub.add_parser("explore", help="Explore a gene, pathway, disease, or suite")
    p_exp.add_argument("entity_type", choices=["gene", "pathway", "disease", "suite"])
    p_exp.add_argument("name", help="Canonical entity or suite name")

    p_cmp = sub.add_parser("compare", help="Compare two entities or suites")
    p_cmp.add_argument("item_a")
    p_cmp.add_argument("item_b")

    p_hyp = sub.add_parser("hypotheses", help="List top prioritized hypotheses")
    p_hyp.add_argument("--limit", type=int, default=15)

    sub.add_parser("llm", help="Export offline LLM context packs")

    p_ask = sub.add_parser("ask", help="Query the knowledge graph offline")
    p_ask.add_argument("question", help="Natural-language scientific query")

    p_ver = sub.add_parser("verify", help="Run ENTER-KIS 1.0 governance and SHA-256 verification")
    p_ver.add_argument("--all", action="store_true", help="Include SHA-256 manifest verification")

    p_upd = sub.add_parser("update", help="Run full incremental update pipeline against upstream source")
    p_upd.add_argument("--source", type=Path, required=True)

    args = parser.parse_args(argv)
    root = get_repo_root(args.root)

    if args.cmd == "init":
        _pp({"repo_root": str(root), "configs": sorted(p.name for p in (root / "configs").glob("*.yaml"))})
        return 0
    if args.cmd == "sync":
        _pp(sync_upstream_source(args.source, root))
        return 0
    if args.cmd == "inventory":
        _pp(load_json_strict(root / "knowledge" / "provenance.json"))
        return 0
    if args.cmd == "extract":
        _pp(extract_all_knowledge(root))
        return 0
    if args.cmd == "graph":
        _pp(build_knowledge_graph(root))
        return 0
    if args.cmd == "discover":
        _pp({
            "connections": discover_connections(root),
            "contradictions": detect_contradictions(root),
            "synthesis": synthesize_bridges_and_insights(root),
            "hypotheses": generate_hypotheses(root),
            "memory": update_memory_ledger(root),
        })
        return 0
    if args.cmd == "explore":
        kdir = root / "knowledge"
        key = args.name.strip().upper()
        if args.entity_type == "suite":
            sts = [s for s in read_jsonl(kdir / "studies.jsonl") if s["suite"].upper() == key]
            _pp({"suite": key, "study_count": len(sts), "studies": sts[:25]})
        else:
            eid = f"{args.entity_type.upper()}:{key}"
            ent_rec = next((e for e in read_jsonl(kdir / "entities.jsonl") if e["entity_id"].upper() == eid), None)
            st_set = set(ent_rec.get("studies", [])) if ent_rec else set()
            clms = [c for c in read_jsonl(kdir / "claims.jsonl") if c["source_study"] in st_set or str(c.get("subject","")).upper() == eid]
            conns = [c for c in read_jsonl(kdir / "connections.jsonl") if eid in [e.upper() for e in c["entities"]]]
            _pp({"entity_id": eid, "claims": len(clms), "connections": len(conns), "sample_connections": conns[:10]})
        return 0
    if args.cmd == "compare":
        kdir = root / "knowledge"
        a, b = args.item_a.upper(), args.item_b.upper()
        conns = [
            c for c in read_jsonl(kdir / "connections.jsonl")
            if a in (c["title"] + " " + " ".join(c["entities"])).upper()
            and b in (c["title"] + " " + " ".join(c["entities"])).upper()
        ]
        _pp({"item_a": a, "item_b": b, "shared_connections": len(conns), "matches": conns[:15]})
        return 0
    if args.cmd == "hypotheses":
        hyps = read_jsonl(root / "knowledge" / "hypotheses.jsonl")
        _pp(hyps[: args.limit])
        return 0
    if args.cmd == "llm":
        _pp(export_llm_context_packs(root))
        return 0
    if args.cmd == "ask":
        _pp(answer_question_offline(args.question, root))
        return 0
    if args.cmd == "verify":
        res = run_kis_validation(root, check_manifest=args.all)
        _pp(res)
        return 0 if res["all_passed"] else 1
    if args.cmd == "update":
        out = {
            "sync": sync_upstream_source(args.source, root),
            "extract": extract_all_knowledge(root),
            "graph": build_knowledge_graph(root),
            "discover": discover_connections(root),
            "contradictions": detect_contradictions(root),
            "synthesis": synthesize_bridges_and_insights(root),
            "hypotheses": generate_hypotheses(root),
            "memory": update_memory_ledger(root),
            "llm": export_llm_context_packs(root),
            "reports": generate_all_reports(root),
            "dashboard": build_dashboard(root),
        }
        seal_files = [
            *(root / "knowledge").glob("*.jsonl"),
            *(root / "knowledge").glob("*.json"),
            *(root / "reports").glob("*.md"),
            root / "dashboard" / "index.html",
        ]
        build_sha256_manifest(root, [p for p in seal_files if p.is_file()], root / "manifests" / "SHA256_MANIFEST.json")
        out["validation"] = run_kis_validation(root, check_manifest=True)
        _pp(out)
        return 0 if out["validation"]["all_passed"] else 1
    return 1


if __name__ == "__main__":
    sys.exit(main())
