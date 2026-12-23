#!/usr/bin/env python3
"""ENTER-CONNECTIONS pipeline step script."""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for _src in (ROOT / "src", ROOT.parent / "src"):
    if _src.is_dir() and str(_src) not in sys.path:
        sys.path.insert(0, str(_src))

from enter_connections.contradictions.engine import detect_contradictions
from enter_connections.discovery.engine import discover_connections
from enter_connections.extraction.extractor import extract_all_knowledge
from enter_connections.graph.builder import build_knowledge_graph
from enter_connections.hypotheses.engine import generate_hypotheses
from enter_connections.ingestion.sync import sync_upstream_source
from enter_connections.llm.context_packs import export_llm_context_packs
from enter_connections.memory.ledger import update_memory_ledger
from enter_connections.provenance.manifest import build_sha256_manifest
from enter_connections.reporting.generator import generate_all_reports
from enter_connections.synthesis.engine import synthesize_bridges_and_insights
from enter_connections.validation.kis_validator import run_kis_validation
from enter_connections.visualization.dashboard import build_dashboard

def main() -> int:
    ap = argparse.ArgumentParser(description="Run full ENTER-CONNECTIONS pipeline end-to-end.")
    ap.add_argument("--source", type=Path, required=True, help="Local path to cheungngo/enter-conjectures")
    args = ap.parse_args()

    summary = {}
    summary["01_sync"] = sync_upstream_source(args.source, ROOT)
    summary["03_extract"] = extract_all_knowledge(ROOT)
    summary["04_graph"] = build_knowledge_graph(ROOT)
    summary["05_discover"] = discover_connections(ROOT)
    summary["06_contradictions"] = detect_contradictions(ROOT)
    summary["07_synthesis"] = synthesize_bridges_and_insights(ROOT)
    summary["08_hypotheses"] = generate_hypotheses(ROOT)
    summary["09_memory"] = update_memory_ledger(ROOT)
    summary["10_llm_exports"] = export_llm_context_packs(ROOT)
    summary["11_reports"] = generate_all_reports(ROOT)
    summary["12_dashboard"] = build_dashboard(ROOT)

    # First validation pass (writes kis_validation_report.json)
    run_kis_validation(ROOT, check_manifest=False)

    # Seal SHA-256 manifest (excluding kis_validation_report.json so post-seal verification stays stable)
    files = [
        *(ROOT / "knowledge").glob("*.jsonl"),
        *(p for p in (ROOT / "knowledge").glob("*.json") if p.name != "kis_validation_report.json"),
        *(ROOT / "knowledge" / "scientific_bridges").glob("*.md"),
        *(ROOT / "reports").glob("*.md"),
        *(ROOT / "llm_exports").glob("*.md"),
        ROOT / "llm_exports" / "json" / "programme_context_bundle.json",
        ROOT / "dashboard" / "index.html",
    ]
    manifest = build_sha256_manifest(ROOT, [p for p in files if p.is_file()], ROOT / "manifests" / "SHA256_MANIFEST.json")
    summary["14_manifest"] = {"schema": manifest["schema"], "file_count": manifest["file_count"]}

    # Final verification pass including manifest integrity
    summary["13_validation"] = run_kis_validation(ROOT, check_manifest=True)
    print(json.dumps(summary, indent=2))
    return 0 if summary["13_validation"]["all_passed"] else 1

if __name__ == "__main__":
    raise SystemExit(main())
