"""ENTER-MEMORY: Longitudinal versioned knowledge & insight revision ledger."""

from __future__ import annotations

import datetime as dt
import hashlib
import json
from pathlib import Path
from typing import Any

from ..config import get_repo_root
from ..provenance.io import dump_json_strict, load_json_strict, read_jsonl


def _fingerprint(obj: Any) -> str:
    raw = json.dumps(obj, sort_keys=True, ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()[:16]


def update_memory_ledger(repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"
    ledger_path = kdir / "memory_ledger.json"

    prev: dict[str, Any] = load_json_strict(ledger_path) if ledger_path.exists() else {"snapshots": [], "items": {}}
    prov = load_json_strict(kdir / "provenance.json") if (kdir / "provenance.json").exists() else {}
    insights = read_jsonl(kdir / "insights.jsonl")
    hypotheses = read_jsonl(kdir / "hypotheses.jsonl")
    contradictions = read_jsonl(kdir / "contradictions.jsonl")

    now_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    items = dict(prev.get("items", {}))
    added, updated, unchanged = 0, 0, 0

    for group, records, id_key in [
        ("insight", insights, "insight_id"),
        ("hypothesis", hypotheses, "hypothesis_id"),
        ("contradiction", contradictions, "tension_id"),
    ]:
        for rec in records:
            rid = rec[id_key]
            fp = _fingerprint(rec)
            if rid not in items:
                items[rid] = {
                    "type": group,
                    "first_seen_utc": now_utc,
                    "last_updated_utc": now_utc,
                    "revision_count": 1,
                    "fingerprint": fp,
                    "history": [{"rev": 1, "utc": now_utc, "fingerprint": fp}],
                }
                added += 1
            elif items[rid]["fingerprint"] != fp:
                rev = items[rid]["revision_count"] + 1
                items[rid]["last_updated_utc"] = now_utc
                items[rid]["revision_count"] = rev
                items[rid]["fingerprint"] = fp
                items[rid]["history"].append({"rev": rev, "utc": now_utc, "fingerprint": fp})
                updated += 1
            else:
                unchanged += 1

    snapshot = {
        "timestamp_utc": now_utc,
        "source_release": prov.get("source_release", "UNKNOWN"),
        "source_commit": prov.get("source_commit", "UNKNOWN"),
        "added": added,
        "updated": updated,
        "unchanged": unchanged,
        "total_tracked": len(items),
    }
    snapshots = list(prev.get("snapshots", []))
    snapshots.append(snapshot)
    ledger = {"schema": "ENTER-MEMORY/1.0", "snapshots": snapshots, "items": items}
    dump_json_strict(ledger_path, ledger)
    return snapshot
