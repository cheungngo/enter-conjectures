"""Configuration and path resolution for enter-connections (zero hardcoded container paths)."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

import yaml


def get_repo_root(start: Path | None = None) -> Path:
    env_root = os.environ.get("ENTER_CONNECTIONS_ROOT")
    if env_root:
        return Path(env_root).resolve()
    here = (start or Path(__file__)).resolve()
    for parent in [here, *here.parents]:
        if (parent / "connections" / "configs").is_dir() and (parent / "connections" / "schemas").is_dir():
            return parent / "connections"
        if (parent / "configs" / "ontology.yaml").is_file() and (parent / "schemas").is_dir():
            return parent
    return Path.cwd().resolve()


def load_yaml_config(name: str, repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    cfg_path = root / "configs" / name
    if not cfg_path.exists():
        raise FileNotFoundError(f"Missing configuration file: {cfg_path}")
    data = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    return data if isinstance(data, dict) else {}
