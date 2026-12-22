"""Study 091JvE — Sex × Region × Opioid-History Epigenomic Architecture (GSE281878)."""
from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path
from typing import Any

from .config import get_cache_dir, get_results_dir
from .provenance import bot_miss, make_study_envelope, write_strict_json
from .sample_identity import parse_geo_soft_gz


def run_091jve() -> dict[str, Any]:
    res_dir = get_results_dir() / "091JvE"
    res_dir.mkdir(parents=True, exist_ok=True)
    cache = get_cache_dir()

    parsed = parse_geo_soft_gz(cache / "GSE281878_family.soft.gz")
    rows = []
    cell_counts: Counter[tuple[str, str, str]] = Counter()
    for s in parsed["samples"]:
        title = s["title"].strip()
        ch = s["characteristics"]
        # Format: "FC, VEH-VEH, Male, 1"
        parts = [p.strip() for p in title.split(",")]
        region = parts[0] if len(parts) >= 1 else ch.get("tissue", "UNKNOWN")
        group = parts[1] if len(parts) >= 2 else ch.get("treatment", "UNKNOWN")
        sex = parts[2] if len(parts) >= 3 else "UNKNOWN"
        rep = parts[3] if len(parts) >= 4 else "1"
        cell_counts[(region, sex, group)] += 1
        rows.append({
            "gsm": s["gsm"],
            "title": title,
            "region": region,
            "group": group,
            "sex": sex,
            "replicate": rep,
            "tissue": ch.get("tissue", ""),
            "cell_type": ch.get("cell type", ""),
        })

    design_csv = res_dir / "091JvE_gse281878_factorial_design.csv"
    with design_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    cell_table = [
        {"region": r, "sex": sx, "group": g, "n_samples": cnt}
        for (r, sx, g), cnt in sorted(cell_counts.items())
    ]
    min_cell = min(cell_counts.values()) if cell_counts else 0
    max_cell = max(cell_counts.values()) if cell_counts else 0

    bot_miss_entries = [
        {
            "study": "091JvE",
            "resource": "GSE281878_RAW.tar",
            "sentinel": bot_miss("INCOMPLETE_TIMEPOINT_COVERAGE"),
            "reason": "GSE281878_RAW.tar (~22.9 GB H3K27ac bedGraph archive) exceeds VM disk budget; exact 90-sample factorial design audited live in-VM, bedGraph peak quantification staged in Colab /tmp.",
        }
    ]

    summary = {
        "accession": "GSE281878",
        "n_gsm_total": len(rows),
        "n_factorial_cells": len(cell_table),
        "min_n_per_cell": min_cell,
        "max_n_per_cell": max_cell,
        "unequal_replication_detected": bool(min_cell != max_cell),
        "factorial_cell_counts": cell_table,
        "interaction_requirement": "Sex x Exposure and Opioid x Psilocybin interactions must be tested explicitly rather than comparing stratified p-values.",
        "claim_H09_status": "bot_MISS",
        "claim_H10_status": "bot_MISS",
    }

    env = make_study_envelope(
        study_id="091JvE",
        title="Sex × Region × Opioid-History Epigenomic Architecture",
        status="EXECUTED_LIVE_PARTIAL_RAW_ARCHIVE_DEFERRED_TO_COLAB",
        summary=summary,
        inputs=[{"accession": "GSE281878_family.soft.gz", "n_gsm": len(rows)}],
        outputs=[
            "results/091J/091JvE/091JvE_results.json",
            "results/091J/091JvE/091JvE_gse281878_factorial_design.csv",
        ],
        bot_miss_entries=bot_miss_entries,
        enter_genomics_methods=["ENTER-SIS-4.4_factorial_design_audit"],
        mechanistic_ceiling="Stratified significance in one sex does not establish a sex-by-exposure interaction; 22.9 GB H3K27ac bedGraphs require Colab /tmp streaming.",
    )
    write_strict_json(res_dir / "091JvE_results.json", env)
    return env
