#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 011E v2.0.0 (011E-R2)
Central configuration, enter-genomics path wiring, strict RFC 8259 JSON, and HTTP helpers.
"""
from __future__ import annotations

import json
import math
import os
import tempfile
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, List, Sequence

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
RESULTS_DIR = REPO_ROOT / "results"
CONFIGS_DIR = REPO_ROOT / "configs"
USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

# Wire cheungngo/enter-genomics packages automatically if present
_EG_CANDIDATES = [
    Path(os.environ.get("ENTER_GENOMICS_DIR", "")),
    Path(os.environ.get("ENTER_GENOMICS_ROOT", "")) / "packages",
    Path(tempfile.gettempdir()) / "011E_v2_ref" / "ref_repos" / "enter-genomics" / "packages",
]
for _eg_root in _EG_CANDIDATES:
    if _eg_root and _eg_root.exists():
        for _pkg in sorted(_eg_root.iterdir()):
            _src = _pkg / "src"
            _cand = _src if _src.exists() else _pkg
            if str(_cand) not in sys.path:
                sys.path.insert(0, str(_cand))
        break


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def clean_json_obj(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): clean_json_obj(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json_obj(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if obj is None or isinstance(obj, str):
        return obj
    return str(obj)


def write_strict_json(path: Path, obj: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(clean_json_obj(obj), f, indent=2, allow_nan=False)


def http_get_text(url: str, timeout: int = 20) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def http_get_json(url: str, timeout: int = 20) -> Any:
    return json.loads(http_get_text(url, timeout=timeout))


def bh_adjust(pvals: Sequence[float]) -> List[float]:
    import enter_core
    p_clean = [min(max(float(p) if (p is not None and np.isfinite(p)) else 1.0, 1e-300), 1.0) for p in pvals]
    if not p_clean:
        return []
    res = enter_core.adjust_pvalues([enter_core.PValue.from_p(p) for p in p_clean])
    return [float(x.p) for x in res.value.adjusted]


def acat_combine(pvals: Sequence[float]) -> float:
    import enter_core
    valid = [min(max(float(p), 1e-300), 1.0 - 1e-15) for p in pvals if p is not None and np.isfinite(p)]
    if not valid:
        return 1.0
    if len(valid) == 1:
        return valid[0]
    res = enter_core.acat([enter_core.PValue.from_p(p) for p in valid])
    return float(res.value.pvalue.p)
