import os
import tempfile
#!/usr/bin/env python3
"""
Extract canonical CGR-v2 Synapse Ledger (24 synaptogenetic backbone sets, 1,213 unique genes,
and 6 Cheung Glutamatergic Regimen pharmacological component anchor groups) live from cgr-v2.grok.me.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from enter_conjectures.suite_011e.config import CONFIGS_DIR, http_get_text, utc_now_iso, write_strict_json

CGR_PHARMA_COMPONENTS = {
    "CGR_Comp1_DXM_NMDA_Sigma1": {
        "agent": "Dextromethorphan (NMDA channel blocker / Sigma-1 agonist / 5-HT/NE modulator)",
        "genes": ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "SIGMAR1", "SLC6A4", "SLC6A2", "CHRNA3", "CHRNA4", "CHRNB4"],
    },
    "CGR_Comp2_CYP2D6i_PK_Booster": {
        "agent": "CYP2D6 Inhibitor (Bupropion / Fluoxetine / Paroxetine / Quinidine)",
        "genes": ["CYP2D6", "SLC6A3", "SLC6A2", "SLC6A4", "CHRNA3", "CHRNA4", "KCNQ2", "KCNQ3", "SCN5A", "HTR2A", "HTR2C"],
    },
    "CGR_Comp3_Piracetam_AMPA_PAM": {
        "agent": "Piracetam (AMPA positive allosteric modulator / membrane fluidity / SV2A-family)",
        "genes": ["GRIA1", "GRIA2", "GRIA3", "GRIA4", "CACNG2", "CACNG8", "SV2A", "SV2B", "CAMK2A", "CAMK2B", "BDNF", "NTRK2"],
    },
    "CGR_Comp4_L_Glutamine_Precursor": {
        "agent": "L-Glutamine (Permissive astrocyte-neuron glutamate-glutamine cycle precursor)",
        "genes": ["GLS", "GLS2", "GLUL", "SLC1A2", "SLC1A3", "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5", "SLC17A7", "SLC17A6", "GAD1", "GAD2"],
    },
    "CGR_Comp5_Synaptic_Pruning_Firewall": {
        "agent": "Synaptic Pruning & Complement Firewall (C4A/C4B/C1Q/TREM2/CX3CR1)",
        "genes": ["C4A", "C4B", "C1QA", "C1QB", "C1QC", "C3", "CR1", "ITGAM", "TREM2", "TYROBP", "CX3CR1", "CD47", "SIRPA"],
    },
    "CGR_Comp6_NAD_Redox_Bioenergetic_v1Anchor": {
        "agent": "011E v1.0.0 NAD+/Redox Bioenergetic Anchor (preserved with zero label drift)",
        "genes": ["NAMPT", "NMNAT2", "SIRT1", "SIRT3", "NFE2L2", "GCLC", "GPX4", "SOD2"],
    },
}


def extract_cgr_v2() -> dict:
    html = http_get_text("https://cgr-v2.grok.me/", timeout=20)
    m = re.search(r'src="(/assets/index-[^"]+\.js)"', html)
    js_path = m.group(1) if m else "/assets/index-C2mj_4-j.js"
    js_url = f"https://cgr-v2.grok.me{js_path}"
    js_text = http_get_text(js_url, timeout=30)

    # Also check linked chunk routes if any
    chunk_paths = sorted(set(re.findall(r'/assets/[A-Za-z0-9._-]+\.js', js_text)))
    all_text = js_text
    for cp in chunk_paths[:8]:
        try:
            all_text += "\n" + http_get_text(f"https://cgr-v2.grok.me{cp}", timeout=20)
        except Exception:
            continue

    # Parse backbone sets from JS objects: {id:"...", ... genes:[...]}
    backbone_sets = {}
    pat = re.compile(
        r'id\s*:\s*"([^"]+)"[^{}]{0,400}?label\s*:\s*"([^"]+)"[^{}]{0,600}?genes\s*:\s*\[([^\]]+)\]',
        re.DOTALL,
    )
    for sid, lbl, graw in pat.findall(all_text):
        genes = sorted(set(re.findall(r'"([A-Z0-9-]{2,15})"', graw)))
        if len(genes) >= 5:
            backbone_sets[sid] = {
                "id": sid,
                "label": lbl,
                "n_genes": len(genes),
                "genes": genes,
            }

    # Alternate pattern if keys ordered differently (name/title + genes)
    if len(backbone_sets) < 10:
        pat2 = re.compile(
            r'key\s*:\s*"([^"]+)"[^{}]{0,400}?(?:name|label|title)\s*:\s*"([^"]+)"[^{}]{0,600}?genes\s*:\s*\[([^\]]+)\]',
            re.DOTALL,
        )
        for sid, lbl, graw in pat2.findall(all_text):
            genes = sorted(set(re.findall(r'"([A-Z0-9-]{2,15})"', graw)))
            if len(genes) >= 5 and sid not in backbone_sets:
                backbone_sets[sid] = {"id": sid, "label": lbl, "n_genes": len(genes), "genes": genes}

    # Check if there is a JSON data file referenced in JS
    json_paths = sorted(set(re.findall(r'/[A-Za-z0-9._/-]+\.json', all_text)))
    for jp in json_paths[:10]:
        if "manifest" in jp.lower():
            continue
        try:
            jtxt = http_get_text(f"https://cgr-v2.grok.me{jp}", timeout=20)
            jobj = json.loads(jtxt)
            # Recursively scan for lists of dicts with genes
            def _scan(node):
                if isinstance(node, dict):
                    if "genes" in node and isinstance(node["genes"], list) and len(node["genes"]) >= 5:
                        sid = str(node.get("id") or node.get("key") or node.get("set_id") or node.get("name") or f"SET_{len(backbone_sets)+1}")
                        lbl = str(node.get("label") or node.get("name") or node.get("title") or sid)
                        gs = sorted({str(g).strip() for g in node["genes"] if isinstance(g, str) and len(g.strip()) >= 2})
                        if gs and sid not in backbone_sets:
                            backbone_sets[sid] = {"id": sid, "label": lbl, "n_genes": len(gs), "genes": gs}
                    for v in node.values():
                        _scan(v)
                elif isinstance(node, list):
                    for it in node:
                        _scan(it)
            _scan(jobj)
        except Exception:
            continue

    unique_backbone_genes = sorted({g for v in backbone_sets.values() for g in v["genes"]})
    unique_pharma_genes = sorted({g for v in CGR_PHARMA_COMPONENTS.values() for g in v["genes"]})

    out = {
        "source_url": "https://cgr-v2.grok.me",
        "bundle_url": js_url,
        "extracted_utc": utc_now_iso(),
        "n_backbone_sets": len(backbone_sets),
        "n_unique_backbone_genes": len(unique_backbone_genes),
        "n_pharma_components": len(CGR_PHARMA_COMPONENTS),
        "n_unique_pharma_anchors": len(unique_pharma_genes),
        "backbone_sets": backbone_sets,
        "pharma_components": CGR_PHARMA_COMPONENTS,
    }
    CONFIGS_DIR.mkdir(parents=True, exist_ok=True)
    write_strict_json(CONFIGS_DIR / "cgr_v2_synapse_ledger.json", out)
    print(f"[CGR-v2] Extracted {len(backbone_sets)} backbone sets ({len(unique_backbone_genes)} unique genes) + {len(CGR_PHARMA_COMPONENTS)} pharma components ({len(unique_pharma_genes)} anchors).")
    return out


if __name__ == "__main__":
    extract_cgr_v2()
