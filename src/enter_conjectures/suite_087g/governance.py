"""ENTER-SIS 4.4 Governance, Strict RFC 8259 JSON, SHA-256 Manifest, BH-FDR, and GraphML utilities."""
import hashlib
import json
import math
import os
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from typing import Any, Dict, Iterable, List, Optional, Tuple
import numpy as np

PUBLIC_DATA_ONLY = True
CONTROLLED_ACCESS_DATA = False
SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
MISSING_AS_ZERO = False
SILENT_IMPUTATION = False
BAR_INCREMENT = 0


def bot_miss(reason: str, detail: str = "") -> str:
    """Return canonical ENTER-SIS 4.4 missing-value witness (never 0.0)."""
    clean = reason.strip().upper().replace(" ", "_")
    return f"bot_MISS[{clean}]" if not detail else f"bot_MISS[{clean}: {detail}]"


def sanitize_rfc8259(obj: Any) -> Any:
    """Recursively convert NaN/Infinity/numpy scalars into strict RFC 8259 JSON types."""
    if obj is None or isinstance(obj, bool):
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, str):
        return obj
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_rfc8259(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [sanitize_rfc8259(v) for v in obj.tolist()]
    return str(obj)


def write_strict_json(path: str, payload: Any) -> str:
    """Write strictly RFC 8259-compliant JSON (allow_nan=False) and return its SHA-256."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    clean = sanitize_rfc8259(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    with open(path, "w", encoding="utf-8") as fp:
        fp.write(text + "\n")
    return sha256_file(path)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def benjamini_hochberg(pvalues: Iterable[Optional[float]]) -> List[Optional[float]]:
    """Compute Benjamini-Hochberg FDR q-values preserving None/NaN positions."""
    p_list = list(pvalues)
    valid = [(i, float(p)) for i, p in enumerate(p_list) if p is not None and not math.isnan(float(p))]
    q_out: List[Optional[float]] = [None] * len(p_list)
    m = len(valid)
    if m == 0:
        return q_out
    valid.sort(key=lambda x: x[1])
    running_min = 1.0
    for rank_rev, (idx, pv) in enumerate(reversed(valid)):
        rank = m - rank_rev
        q = min(running_min, pv * m / rank)
        running_min = q
        q_out[idx] = min(1.0, max(0.0, q))
    return q_out


def write_dataset_dependency_graphml(path: str, nodes: List[Dict[str, str]], edges: List[Tuple[str, str, str]]) -> str:
    """Write a standard GraphML 1.0 XML file without requiring networkx."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    ns = "http://graphml.graphdrawing.org/xmlns"
    ET.register_namespace("", ns)
    root = ET.Element(f"{{{ns}}}graphml")
    for kid, attr_name, for_what in [
        ("d0", "node_type", "node"),
        ("d1", "label", "node"),
        ("d2", "status", "node"),
        ("d3", "relation", "edge"),
    ]:
        k = ET.SubElement(root, f"{{{ns}}}key", {"id": kid, "for": for_what, "attr.name": attr_name, "attr.type": "string"})
    graph = ET.SubElement(root, f"{{{ns}}}graph", {"id": "087G_Dependency_Graph", "edgedefault": "directed"})
    for nd in nodes:
        n_el = ET.SubElement(graph, f"{{{ns}}}node", {"id": nd["id"]})
        for kid, field in [("d0", "node_type"), ("d1", "label"), ("d2", "status")]:
            d = ET.SubElement(n_el, f"{{{ns}}}data", {"key": kid})
            d.text = str(nd.get(field, ""))
    for idx, (src, dst, rel) in enumerate(edges):
        e_el = ET.SubElement(graph, f"{{{ns}}}edge", {"id": f"e{idx}", "source": src, "target": dst})
        d = ET.SubElement(e_el, f"{{{ns}}}data", {"key": "d3"})
        d.text = rel
    tree = ET.ElementTree(root)
    ET.indent(tree, space="  ")
    tree.write(path, encoding="utf-8", xml_declaration=True)
    return sha256_file(path)


def build_sha256_manifest(root_dir: str, exclude_relpaths: Optional[set] = None) -> Dict[str, Any]:
    """Compute SHA-256 manifest for all files under root_dir."""
    exclude_relpaths = exclude_relpaths or set()
    entries = []
    for dirpath, dirnames, filenames in os.walk(root_dir):
        dirnames.sort()
        for fn in sorted(filenames):
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, root_dir)
            if rel in exclude_relpaths or "__pycache__" in rel:
                continue
            entries.append({
                "path": rel,
                "size_bytes": os.path.getsize(full),
                "sha256": sha256_file(full),
            })
    return {
        "suite": "087G",
        "version": "2.0.0",
        "standard": "ENTER-SIS 4.4",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "n_files": len(entries),
        "files": entries,
    }
