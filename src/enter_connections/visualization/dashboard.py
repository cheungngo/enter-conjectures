"""Generates self-contained static HTML dashboard in dashboard/index.html."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any

from ..config import get_repo_root
from ..provenance.io import load_json_strict, read_jsonl


def build_dashboard(repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"
    ddir = root / "dashboard"
    ddir.mkdir(parents=True, exist_ok=True)

    prov = load_json_strict(kdir / "provenance.json") if (kdir / "provenance.json").exists() else {}
    studies = read_jsonl(kdir / "studies.jsonl")
    claims = read_jsonl(kdir / "claims.jsonl")
    entities = read_jsonl(kdir / "entities.jsonl")
    connections = read_jsonl(kdir / "connections.jsonl")
    contradictions = read_jsonl(kdir / "contradictions.jsonl")
    insights = read_jsonl(kdir / "insights.jsonl")
    hypotheses = read_jsonl(kdir / "hypotheses.jsonl")

    bundle = {
        "release": prov.get("source_release", "UNKNOWN"),
        "commit": (prov.get("source_commit") or "")[:12],
        "counts": {
            "studies": len(studies),
            "suites": len({s["suite"] for s in studies}),
            "claims": len(claims),
            "entities": len(entities),
            "connections": len(connections),
            "contradictions": len(contradictions),
            "bridges": len(insights),
            "hypotheses": len(hypotheses),
        },
        "tier_counts": dict(sorted(Counter(c["tier"] for c in connections).items())),
        "top_connections": connections[:60],
        "bridges": insights[:20],
        "contradictions": contradictions[:40],
        "hypotheses": hypotheses[:40],
    }

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>ENTER-CONNECTIONS Knowledge Dashboard</title>
<style>
  :root {{
    --bg: #0f172a; --card: #1e293b; --text: #e2e8f0; --muted: #94a3b8;
    --accent: #38bdf8; --green: #22c55e; --amber: #f59e0b; --red: #ef4444; --purple: #a855f7;
  }}
  body {{ font-family: system-ui, -apple-system, sans-serif; background: var(--bg); color: var(--text); margin: 0; padding: 24px; }}
  h1, h2 {{ margin: 0 0 12px 0; }}
  .sub {{ color: var(--muted); margin-bottom: 20px; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 12px; margin-bottom: 24px; }}
  .kpi {{ background: var(--card); border-radius: 10px; padding: 14px; border: 1px solid #334155; }}
  .kpi .v {{ font-size: 26px; font-weight: 700; color: var(--accent); }}
  .kpi .l {{ font-size: 12px; color: var(--muted); text-transform: uppercase; letter-spacing: .04em; }}
  .tabs {{ display: flex; gap: 8px; margin-bottom: 16px; flex-wrap: wrap; }}
  .tab {{ background: var(--card); color: var(--text); border: 1px solid #334155; padding: 8px 14px; border-radius: 8px; cursor: pointer; }}
  .tab.active {{ background: var(--accent); color: #0f172a; font-weight: 600; }}
  input.search {{ width: 100%; max-width: 420px; padding: 8px 12px; border-radius: 8px; border: 1px solid #475569; background: #0b1220; color: var(--text); margin-bottom: 14px; }}
  table {{ width: 100%; border-collapse: collapse; background: var(--card); border-radius: 10px; overflow: hidden; }}
  th, td {{ text-align: left; padding: 10px 12px; border-bottom: 1px solid #334155; font-size: 13px; }}
  th {{ background: #0b1220; color: var(--muted); }}
  .badge {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11px; font-weight: 600; }}
  .K1 {{ background: rgba(34,197,94,.2); color: #4ade80; }}
  .K2 {{ background: rgba(56,189,248,.2); color: #7dd3fc; }}
  .KX, .KD {{ background: rgba(239,68,68,.2); color: #fca5a5; }}
  .K6, .KM {{ background: rgba(245,158,11,.2); color: #fcd34d; }}
  .K3, .K4, .K5 {{ background: rgba(168,85,247,.2); color: #d8b4fe; }}
</style>
</head>
<body>
  <h1>ENTER-CONNECTIONS Knowledge Discovery Dashboard</h1>
  <div class="sub">Upstream: cheungngo/enter-conjectures <strong>{bundle['release']}</strong> (commit <code>{bundle['commit']}</code>) | Governance: ENTER-KIS 1.0</div>
  <div class="grid" id="kpis"></div>
  <div class="tabs">
    <button class="tab active" onclick="showTab('connections', this)">Connections</button>
    <button class="tab" onclick="showTab('bridges', this)">Scientific Bridges</button>
    <button class="tab" onclick="showTab('contradictions', this)">Contradictions</button>
    <button class="tab" onclick="showTab('hypotheses', this)">Hypotheses</button>
  </div>
  <input class="search" id="q" placeholder="Filter by gene, suite, tier, or keyword..." oninput="render()" />
  <div id="tableWrap"></div>
<script>
const DATA = {json.dumps(bundle, ensure_ascii=False)};
let activeTab = 'connections';
const kpiEl = document.getElementById('kpis');
for (const [k, v] of Object.entries(DATA.counts)) {{
  kpiEl.innerHTML += `<div class="kpi"><div class="v">${{v}}</div><div class="l">${{k}}</div></div>`;
}}
function badge(tier) {{
  const cls = (tier || '').split('_')[0];
  return `<span class="badge ${{cls}}">${{tier}}</span>`;
}}
function showTab(t, btn) {{
  activeTab = t;
  document.querySelectorAll('.tab').forEach(b => b.classList.remove('active'));
  btn.classList.add('active');
  render();
}}
function render() {{
  const q = (document.getElementById('q').value || '').toLowerCase();
  let rows = '';
  if (activeTab === 'connections') {{
    const items = DATA.top_connections.filter(x => JSON.stringify(x).toLowerCase().includes(q));
    rows = `<table><thead><tr><th>ID</th><th>Algo</th><th>Tier</th><th>E</th><th>P</th><th>Title</th></tr></thead><tbody>` +
      items.map(c => `<tr><td><code>${{c.connection_id}}</code></td><td>${{c.algorithm_id}}</td><td>${{badge(c.tier)}}</td><td>${{c.evidence_score ?? 'null'}}</td><td>${{c.priority_score ?? 'null'}}</td><td>${{c.title}}</td></tr>`).join('') + `</tbody></table>`;
  }} else if (activeTab === 'bridges') {{
    const items = DATA.bridges.filter(x => JSON.stringify(x).toLowerCase().includes(q));
    rows = `<table><thead><tr><th>ID</th><th>Tier</th><th>Priority</th><th>Title</th><th>Summary</th></tr></thead><tbody>` +
      items.map(b => `<tr><td><code>${{b.insight_id}}</code></td><td>${{badge(b.evidence_tier)}}</td><td>${{b.priority_score ?? 'null'}}</td><td>${{b.title}}</td><td>${{b.summary}}</td></tr>`).join('') + `</tbody></table>`;
  }} else if (activeTab === 'contradictions') {{
    const items = DATA.contradictions.filter(x => JSON.stringify(x).toLowerCase().includes(q));
    rows = `<table><thead><tr><th>ID</th><th>Type</th><th>Entity</th><th>Description</th></tr></thead><tbody>` +
      items.map(t => `<tr><td><code>${{t.tension_id}}</code></td><td>${{t.classification}}</td><td><code>${{t.entity}}</code></td><td>${{t.description}}</td></tr>`).join('') + `</tbody></table>`;
  }} else {{
    const items = DATA.hypotheses.filter(x => JSON.stringify(x).toLowerCase().includes(q));
    rows = `<table><thead><tr><th>ID</th><th>Status</th><th>Tier</th><th>P</th><th>Hypothesis</th></tr></thead><tbody>` +
      items.map(h => `<tr><td><code>${{h.hypothesis_id}}</code></td><td>${{h.status}}</td><td>${{badge(h.evidence_tier)}}</td><td>${{h.priority_score ?? 'null'}}</td><td>${{h.title}}</td></tr>`).join('') + `</tbody></table>`;
  }}
  document.getElementById('tableWrap').innerHTML = rows;
}}
render();
</script>
</body>
</html>
"""
    out = ddir / "index.html"
    out.write_text(html, encoding="utf-8")
    return {"dashboard_path": out.relative_to(root).as_posix(), "bytes": out.stat().st_size}
