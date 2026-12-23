"""Strict RFC-8259 JSON and JSONL I/O (allow_nan=False, NaN/Infinity rejection)."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Iterable


def _reject_non_rfc8259(constant: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON token rejected: {constant}")


def _sanitize_check(obj: Any, path: str = "$") -> None:
    if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
        raise ValueError(f"Non-finite float at {path}: {obj}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _sanitize_check(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _sanitize_check(v, f"{path}[{i}]")


def load_json_strict(path: Path) -> Any:
    text = Path(path).read_text(encoding="utf-8")
    return json.loads(text, parse_constant=_reject_non_rfc8259)


def dump_json_strict(path: Path, data: Any, indent: int = 2) -> Path:
    _sanitize_check(data)
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(
        json.dumps(data, indent=indent, allow_nan=False, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return target


def write_jsonl(path: Path, records: Iterable[dict[str, Any]]) -> int:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with target.open("w", encoding="utf-8") as fh:
        for rec in records:
            _sanitize_check(rec)
            fh.write(json.dumps(rec, allow_nan=False, ensure_ascii=False) + "\n")
            count += 1
    return count


def read_jsonl(path: Path) -> list[dict[str, Any]]:
    target = Path(path)
    if not target.exists():
        return []
    rows: list[dict[str, Any]] = []
    with target.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s:
                rows.append(json.loads(s, parse_constant=_reject_non_rfc8259))
    return rows
